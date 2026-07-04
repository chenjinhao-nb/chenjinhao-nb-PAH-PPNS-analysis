source(file.path("scripts", "00_setup", "utils_io.R"))

config <- read_config()
tables_dir <- path_from_config(config, "tables")
figures_dir <- path_from_config(config, "figures")
logs_dir <- path_from_config(config, "logs")
ensure_dir(tables_dir)
ensure_dir(figures_dir)
ensure_dir(logs_dir)

log_file <- file.path(logs_dir, "PPI_STRING_Tier1_Tier2_log.txt")
if (file.exists(log_file)) file.remove(log_file)
log_step <- function(...) log_message(paste(..., collapse = ""), log_file)

as_bool <- function(x) {
  tolower(trimws(as.character(x))) %in% c("true", "t", "1", "yes", "y")
}

write_placeholder_pdf <- function(path, title, lines = character()) {
  grDevices::pdf(path, width = 8, height = 6)
  on.exit(grDevices::dev.off(), add = TRUE)
  graphics::plot.new()
  graphics::text(0.5, 0.7, title, cex = 1.2)
  if (length(lines) > 0) {
    graphics::text(0.5, 0.52, paste(lines, collapse = "\n"), cex = 0.9)
  }
}

input_path <- file.path(tables_dir, "PPI_input_genes_Tier1_Tier2.csv")
if (!file.exists(input_path)) stop("Missing PPI input file: ", input_path, call. = FALSE)
ppi_input <- read_csv_if_exists(input_path)

needed <- c("gene", "gene_tier", "recommended_for_PPI", "mapping_failed")
missing <- setdiff(needed, names(ppi_input))
if (length(missing) > 0) stop("PPI input missing columns: ", paste(missing, collapse = ", "), call. = FALSE)

ppi_input$gene <- toupper(trimws(ppi_input$gene))
ppi_input <- ppi_input[ppi_input$gene_tier %in% c("Tier 1", "Tier 2") &
                         as_bool(ppi_input$recommended_for_PPI) &
                         !as_bool(ppi_input$mapping_failed) &
                         nzchar(ppi_input$gene), , drop = FALSE]
ppi_input <- ppi_input[!duplicated(ppi_input$gene), , drop = FALSE]
genes <- ppi_input$gene
tier1_genes <- ppi_input$gene[ppi_input$gene_tier == "Tier 1"]

log_step("STRING PPI Step 8A started.")
log_step("Input genes retained for STRING query: ", length(genes))

manual_template <- data.frame(
  gene = genes,
  query_database = "STRING",
  species = "Homo sapiens / 9606",
  query_url = "https://string-db.org/",
  query_status = "not_required_if_api_success",
  stringsAsFactors = FALSE
)

string_edges_raw <- data.frame()
api_status <- "not_attempted"
if (length(genes) > 0) {
  has_httr2 <- requireNamespace("httr2", quietly = TRUE)
  has_httr <- requireNamespace("httr", quietly = TRUE)
  endpoint <- "https://string-db.org/api/tsv/network"
  body <- list(
    identifiers = paste(genes, collapse = "\r"),
    species = "9606",
    required_score = "400",
    network_type = "functional",
    caller_identity = "PAH_human_perivascular_niche"
  )
  txt <- tryCatch({
    if (has_httr2) {
      req <- httr2::request(endpoint)
      req <- do.call(httr2::req_body_form, c(list(req), body))
      resp <- req |>
        httr2::req_timeout(90) |>
        httr2::req_perform()
      httr2::resp_body_string(resp)
    } else if (has_httr) {
      resp <- httr::POST(endpoint, body = body, encode = "form", httr::timeout(90))
      if (httr::http_error(resp)) stop("STRING API HTTP status: ", httr::status_code(resp), call. = FALSE)
      httr::content(resp, as = "text", encoding = "UTF-8")
    } else {
      stop("No httr2 or httr package available for STRING API.", call. = FALSE)
    }
  }, error = function(e) {
    log_step("WARNING: STRING API query failed: ", conditionMessage(e))
    NULL
  })
  if (!is.null(txt) && nzchar(txt)) {
    string_edges_raw <- tryCatch(
      utils::read.delim(text = txt, stringsAsFactors = FALSE, check.names = FALSE),
      error = function(e) {
        log_step("WARNING: STRING API TSV parse failed: ", conditionMessage(e))
        data.frame()
      }
    )
  }
  api_status <- if (nrow(string_edges_raw) > 0) "api_success" else "api_failed_or_no_edges_manual_query_required"
}

if (api_status != "api_success") {
  manual_template$query_status <- api_status
}
safe_write_csv(manual_template, file.path(tables_dir, "PPI_STRING_manual_query_template.csv"))

if (nrow(string_edges_raw) > 0) {
  from_col <- if ("preferredName_A" %in% names(string_edges_raw)) "preferredName_A" else names(string_edges_raw)[1]
  to_col <- if ("preferredName_B" %in% names(string_edges_raw)) "preferredName_B" else names(string_edges_raw)[2]
  score_col <- if ("score" %in% names(string_edges_raw)) "score" else NA_character_
  edges <- data.frame(
    from = toupper(trimws(string_edges_raw[[from_col]])),
    to = toupper(trimws(string_edges_raw[[to_col]])),
    combined_score = if (!is.na(score_col)) suppressWarnings(as.numeric(string_edges_raw[[score_col]])) else NA_real_,
    query_status = api_status,
    stringsAsFactors = FALSE
  )
  edges <- edges[edges$from %in% genes & edges$to %in% genes & edges$from != edges$to, , drop = FALSE]
  edges <- unique(edges)
} else {
  edges <- data.frame(
    from = character(),
    to = character(),
    combined_score = numeric(),
    query_status = character(),
    stringsAsFactors = FALSE
  )
}

safe_write_csv(edges, file.path(tables_dir, "PPI_STRING_edges_Tier1_Tier2.csv"))

nodes <- data.frame(
  gene = genes,
  gene_tier = ppi_input$gene_tier[match(genes, ppi_input$gene)],
  PPI_degree = 0,
  PPI_betweenness = 0,
  PPI_closeness = NA_real_,
  PPI_hub_rank = NA_integer_,
  PPI_hub_status = "no_STRING_edge_or_API_unavailable",
  query_status = api_status,
  stringsAsFactors = FALSE
)

module_summary <- data.frame(
  module = character(),
  n_genes = integer(),
  genes = character(),
  n_Tier1_genes = integer(),
  query_status = character(),
  stringsAsFactors = FALSE
)

if (nrow(edges) > 0 && requireNamespace("igraph", quietly = TRUE)) {
  graph <- igraph::graph_from_data_frame(edges[, c("from", "to")], directed = FALSE, vertices = nodes[, "gene", drop = FALSE])
  degree <- igraph::degree(graph)
  betw <- igraph::betweenness(graph, normalized = TRUE)
  close <- suppressWarnings(igraph::closeness(graph, normalized = TRUE))
  nodes$PPI_degree <- as.numeric(degree[nodes$gene])
  nodes$PPI_betweenness <- as.numeric(betw[nodes$gene])
  nodes$PPI_closeness <- as.numeric(close[nodes$gene])
  ord <- order(-nodes$PPI_degree, -nodes$PPI_betweenness, nodes$gene)
  nodes$PPI_hub_rank[ord] <- seq_along(ord)
  threshold <- stats::quantile(nodes$PPI_degree[nodes$PPI_degree > 0], probs = 0.9, na.rm = TRUE)
  if (!is.finite(threshold)) threshold <- max(nodes$PPI_degree, na.rm = TRUE)
  nodes$PPI_hub_status <- ifelse(nodes$PPI_degree == 0, "isolated_or_unmapped",
                                 ifelse(nodes$PPI_degree >= threshold, "hub_candidate", "connected_nonhub"))
  comps <- igraph::components(graph)$membership
  module_summary <- do.call(rbind, lapply(sort(unique(comps)), function(m) {
    member_genes <- names(comps)[comps == m]
    data.frame(
      module = paste0("module_", m),
      n_genes = length(member_genes),
      genes = paste(sort(member_genes), collapse = ";"),
      n_Tier1_genes = sum(member_genes %in% tier1_genes),
      query_status = api_status,
      stringsAsFactors = FALSE
    )
  }))
}

safe_write_csv(nodes, file.path(tables_dir, "PPI_STRING_nodes_Tier1_Tier2.csv"))

hub_ranking <- nodes[order(nodes$PPI_hub_rank, -nodes$PPI_degree, nodes$gene, na.last = TRUE), , drop = FALSE]
safe_write_csv(hub_ranking, file.path(tables_dir, "PPI_hub_gene_ranking.csv"))

tier1_centered <- edges[edges$from %in% tier1_genes | edges$to %in% tier1_genes, , drop = FALSE]
safe_write_csv(tier1_centered, file.path(tables_dir, "PPI_Tier1_centered_network.csv"))
safe_write_csv(module_summary, file.path(tables_dir, "PPI_network_module_summary.csv"))

network_pdf <- file.path(figures_dir, "PPI_STRING_Tier1_Tier2_network.pdf")
tier1_pdf <- file.path(figures_dir, "PPI_Tier1_centered_network.pdf")
bar_pdf <- file.path(figures_dir, "PPI_hub_gene_barplot.pdf")

if (nrow(edges) > 0 && requireNamespace("igraph", quietly = TRUE)) {
  graph <- igraph::graph_from_data_frame(edges[, c("from", "to")], directed = FALSE, vertices = nodes[, c("gene", "gene_tier")])
  grDevices::pdf(network_pdf, width = 9, height = 8)
  set.seed(8)
  graphics::plot(
    graph,
    vertex.label.cex = 0.55,
    vertex.size = pmax(4, 3 + nodes$PPI_degree[match(igraph::V(graph)$name, nodes$gene)]),
    vertex.color = ifelse(nodes$gene_tier[match(igraph::V(graph)$name, nodes$gene)] == "Tier 1", "#D95F02", "#1B9E77"),
    edge.color = "#999999",
    main = "STRING PPI network: Tier 1 and Tier 2 genes"
  )
  grDevices::dev.off()

  if (nrow(tier1_centered) > 0) {
    graph_t1 <- igraph::graph_from_data_frame(tier1_centered[, c("from", "to")], directed = FALSE)
    grDevices::pdf(tier1_pdf, width = 8, height = 7)
    set.seed(9)
    graphics::plot(
      graph_t1,
      vertex.label.cex = 0.65,
      vertex.size = 8,
      vertex.color = ifelse(igraph::V(graph_t1)$name %in% tier1_genes, "#D95F02", "#80CDC1"),
      edge.color = "#888888",
      main = "Tier 1-centered STRING network"
    )
    grDevices::dev.off()
  } else {
    write_placeholder_pdf(tier1_pdf, "No Tier 1-centered STRING edges", c("Manual STRING query template was exported if API coverage was incomplete."))
  }
} else {
  write_placeholder_pdf(network_pdf, "STRING PPI network unavailable", c(api_status, "Manual query template exported."))
  write_placeholder_pdf(tier1_pdf, "Tier 1-centered STRING network unavailable", c(api_status, "Manual query template exported."))
}

top_bar <- head(hub_ranking[order(-hub_ranking$PPI_degree, -hub_ranking$PPI_betweenness, hub_ranking$gene), ], 25)
grDevices::pdf(bar_pdf, width = 8, height = 6)
if (nrow(top_bar) > 0) {
  graphics::par(mar = c(9, 4, 3, 1))
  graphics::barplot(top_bar$PPI_degree, names.arg = top_bar$gene, las = 2, col = "#4C78A8",
                    ylab = "STRING degree", main = "Top PPI hub candidates")
} else {
  graphics::plot.new()
  graphics::text(0.5, 0.5, "No PPI hub ranking available")
}
grDevices::dev.off()

log_step("STRING API status: ", api_status)
log_step("PPI nodes mapped/exported: ", nrow(nodes))
log_step("PPI edges exported: ", nrow(edges))
log_step("Tier 1-centered edges exported: ", nrow(tier1_centered))
log_step("STRING PPI Step 8A completed.")

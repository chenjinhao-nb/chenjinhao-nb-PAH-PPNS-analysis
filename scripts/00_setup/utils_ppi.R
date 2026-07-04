source(file.path("scripts", "00_setup", "utils_io.R"))
source(file.path("scripts", "00_setup", "utils_plot.R"))

ppi_path <- function(config, key, name) file.path(project_root(), config$PPI[[key]], name)

load_ppi_config <- function() {
  config <- read_config()
  if (is.null(config$PPI)) stop("Missing PPI section in config/config.yaml.", call. = FALSE)
  config
}

ppi_gene_table <- function(df, source_name) {
  if (nrow(df) == 0) return(data.frame(gene = character(), source = character()))
  gene_col <- intersect(c("gene", "Gene", "symbol", "target_gene", "from", "to"), names(df))[1]
  if (is.na(gene_col)) return(data.frame(gene = character(), source = character()))
  genes <- toupper(trimws(as.character(df[[gene_col]])))
  genes <- genes[!is.na(genes) & nzchar(genes)]
  data.frame(gene = unique(genes), source = source_name, stringsAsFactors = FALSE)
}

merge_ppi_input_genes <- function(config, log_file) {
  specs <- list(
    source_PPNS = config$PPI$input_tables$PPNS_signature,
    source_communication = config$PPI$input_tables$communication_targets,
    source_NicheNet = config$PPI$input_tables$communication_targets,
    source_trajectory = config$PPI$input_tables$trajectory_genes,
    source_subtype_DEG = config$PPI$input_tables$subtype_DEG
  )
  rows <- list()
  for (src in names(specs)) {
    path <- file.path(project_root(), specs[[src]])
    if (!file.exists(path)) {
      log_message(paste("WARNING: missing PPI input table:", src, path), log_file)
      next
    }
    df <- read_csv_if_exists(path)
    if (src == "source_NicheNet" && "evidence_source" %in% names(df)) df <- df[grepl("NicheNet", df$evidence_source, ignore.case = TRUE), , drop = FALSE]
    rows[[src]] <- ppi_gene_table(df, src)
  }
  rows <- rows[vapply(rows, nrow, integer(1)) > 0]
  if (length(rows) == 0) return(data.frame(gene = character(), source = character()))
  do.call(rbind, rows)
}

build_ppi_source_matrix <- function(rows) {
  sources <- c("source_PPNS", "source_communication", "source_NicheNet", "source_trajectory", "source_subtype_DEG")
  if (nrow(rows) == 0) {
    out <- data.frame(gene = character())
    for (src in sources) out[[src]] <- logical(0)
    out$source_count <- integer(0)
    out$recommended_for_PPI <- logical(0)
    return(out)
  }
  out <- data.frame(gene = sort(unique(rows$gene)), stringsAsFactors = FALSE)
  for (src in sources) out[[src]] <- out$gene %in% rows$gene[rows$source == src]
  out$source_count <- rowSums(out[, sources, drop = FALSE])
  out$recommended_for_PPI <- out$source_count >= 1
  out[order(-out$source_count, out$gene), ]
}

empty_ppi_edges <- function() data.frame(from = character(), to = character(), combined_score = numeric())
empty_ppi_nodes <- function() data.frame(gene = character(), source_count = integer())

plot_network_overview <- function(edges, path) {
  if (nrow(edges) == 0 || !requireNamespace("igraph", quietly = TRUE)) return(invisible(NULL))
  graph <- igraph::graph_from_data_frame(edges[, c("from", "to")], directed = FALSE)
  p <- ggraph::ggraph(graph, layout = "fr") +
    ggraph::geom_edge_link(alpha = 0.25) +
    ggraph::geom_node_point(color = "#2B6CB0", size = 2) +
    ggraph::geom_node_text(ggplot2::aes(label = name), repel = TRUE, size = 2.4) +
    ggplot2::theme_void()
  save_ggplot(p, path, width = 8, height = 7)
}

save_ppi_log <- function(config, file_name, lines) {
  path <- file.path(project_root(), config$PPI$log_dir, file_name)
  ensure_dir(dirname(path))
  existing <- if (file.exists(path)) readLines(path, warn = FALSE) else character(0)
  writeLines(c(existing, "", lines, "", capture.output(sessionInfo())), path)
  path
}



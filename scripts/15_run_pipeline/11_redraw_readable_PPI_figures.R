source(file.path("scripts", "00_setup", "utils_io.R"))

required <- c("ggplot2", "dplyr", "igraph", "ggraph", "grid")
missing <- required[!vapply(required, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing) > 0) {
  stop("Missing required packages for readable PPI figure redraw: ", paste(missing, collapse = ", "), call. = FALSE)
}

suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(igraph)
  library(ggraph)
})

config <- read_config()
tables_dir <- path_from_config(config, "tables")
figures_dir <- path_from_config(config, "figures")
logs_dir <- path_from_config(config, "logs")
out_dir <- file.path(figures_dir, "PPI_readable")
source_dir <- file.path(figures_dir, "source_data_redrawn", "PPI_readable")
ensure_dir(out_dir)
ensure_dir(source_dir)
ensure_dir(logs_dir)

log_file <- file.path(logs_dir, "readable_PPI_figure_redraw_log.txt")
if (file.exists(log_file)) file.remove(log_file)
log_step <- function(...) log_message(paste(..., collapse = ""), log_file)

read_required <- function(name) {
  path <- file.path(tables_dir, name)
  if (!file.exists(path)) stop("Missing required PPI source table: ", path, call. = FALSE)
  read_csv_if_exists(path)
}

num <- function(x) suppressWarnings(as.numeric(x))

edges <- read_required("PPI_STRING_edges_Tier1_Tier2.csv")
nodes <- read_required("PPI_STRING_nodes_Tier1_Tier2.csv")
hubs <- read_required("PPI_hub_gene_ranking.csv")
modules <- read_required("PPI_network_module_summary.csv")
tier1_centered <- read_required("PPI_Tier1_centered_network.csv")

edges <- edges %>%
  transmute(
    from = toupper(trimws(as.character(from))),
    to = toupper(trimws(as.character(to))),
    combined_score = num(combined_score),
    query_status = as.character(query_status)
  ) %>%
  filter(nzchar(from), nzchar(to), from != to, is.finite(combined_score)) %>%
  distinct()

nodes <- nodes %>%
  transmute(
    gene = toupper(trimws(as.character(gene))),
    gene_tier = as.character(gene_tier),
    PPI_degree = num(PPI_degree),
    PPI_betweenness = num(PPI_betweenness),
    PPI_closeness = num(PPI_closeness),
    PPI_hub_rank = suppressWarnings(as.integer(PPI_hub_rank)),
    PPI_hub_status = as.character(PPI_hub_status),
    query_status = as.character(query_status)
  ) %>%
  distinct(gene, .keep_all = TRUE)

hubs <- hubs %>%
  mutate(
    gene = toupper(trimws(as.character(gene))),
    PPI_degree = num(PPI_degree),
    PPI_betweenness = num(PPI_betweenness),
    PPI_hub_rank = suppressWarnings(as.integer(PPI_hub_rank))
  ) %>%
  arrange(desc(PPI_degree), desc(PPI_betweenness), gene)

modules <- modules %>%
  mutate(
    n_genes = suppressWarnings(as.integer(n_genes)),
    n_Tier1_genes = suppressWarnings(as.integer(n_Tier1_genes))
  ) %>%
  arrange(desc(n_genes), desc(n_Tier1_genes), module)

tier1_centered <- tier1_centered %>%
  transmute(
    from = toupper(trimws(as.character(from))),
    to = toupper(trimws(as.character(to))),
    combined_score = num(combined_score),
    query_status = as.character(query_status)
  ) %>%
  filter(nzchar(from), nzchar(to), from != to, is.finite(combined_score)) %>%
  distinct()

node_attr <- nodes %>%
  mutate(
    gene_tier = ifelse(is.na(gene_tier) | !nzchar(gene_tier), "Not assigned", gene_tier),
    PPI_hub_status = ifelse(is.na(PPI_hub_status) | !nzchar(PPI_hub_status), "not assigned", PPI_hub_status),
    label_class = case_when(
      gene_tier == "Tier 1" ~ "Tier 1",
      PPI_hub_status == "hub_candidate" ~ "Hub",
      TRUE ~ "Other"
    )
  )

save_plot <- function(plot, base, width = 8, height = 6) {
  pdf_path <- file.path(out_dir, paste0(base, ".pdf"))
  png_path <- file.path(out_dir, paste0(base, ".png"))
  ggsave(pdf_path, plot, width = width, height = height, units = "in", device = cairo_pdf)
  ggsave(png_path, plot, width = width, height = height, units = "in", dpi = 320, bg = "white")
  data.frame(figure = base, pdf = normalizePath(pdf_path, winslash = "/", mustWork = FALSE),
             png = normalizePath(png_path, winslash = "/", mustWork = FALSE), stringsAsFactors = FALSE)
}

write_source <- function(df, name) {
  path <- file.path(source_dir, paste0(name, "_source_data.csv"))
  safe_write_csv(df, path)
  normalizePath(path, winslash = "/", mustWork = FALSE)
}

theme_pub <- function(base_size = 9) {
  theme_minimal(base_size = base_size) +
    theme(
      panel.grid.minor = element_blank(),
      plot.title = element_text(face = "bold", size = base_size + 2),
      plot.subtitle = element_text(color = "grey35", size = base_size),
      legend.position = "right",
      legend.title = element_text(face = "bold")
    )
}

ppi_palette <- c("Tier 1" = "#C44536", "Tier 2" = "#2A9D8F", "Not assigned" = "#7A869A")

edge_subset_for_nodes <- function(selected_nodes, max_edges = 70) {
  edges %>%
    filter(from %in% selected_nodes, to %in% selected_nodes) %>%
    arrange(desc(combined_score)) %>%
    head(max_edges)
}

plot_network <- function(edge_df, base, title, subtitle, width = 9, height = 7, label_mode = c("top", "all")) {
  label_mode <- match.arg(label_mode)
  if (nrow(edge_df) == 0) {
    p <- ggplot() +
      annotate("text", x = 0.5, y = 0.58, label = title, fontface = "bold", size = 5) +
      annotate("text", x = 0.5, y = 0.44, label = "No edges available in existing PPI table", size = 3.5, color = "grey35") +
      theme_void()
    src <- write_source(edge_df, base)
    return(cbind(save_plot(p, base, width, height), source_data = src))
  }

  selected_nodes <- sort(unique(c(edge_df$from, edge_df$to)))
  vertices <- node_attr %>%
    filter(gene %in% selected_nodes) %>%
    mutate(
      label = ifelse(
        label_mode == "all" | gene_tier == "Tier 1" | PPI_hub_status == "hub_candidate" | PPI_hub_rank <= 18,
        gene,
        ""
      ),
      PPI_degree = ifelse(is.finite(PPI_degree), PPI_degree, 0),
      PPI_betweenness = ifelse(is.finite(PPI_betweenness), PPI_betweenness, 0)
    )

  graph <- igraph::graph_from_data_frame(edge_df, directed = FALSE, vertices = vertices)
  set.seed(20260614)
  p <- ggraph(graph, layout = "fr") +
    geom_edge_link(aes(width = combined_score), color = "#8A97A6", alpha = 0.42, show.legend = TRUE) +
    scale_edge_width(range = c(0.25, 1.55), name = "STRING score") +
    geom_node_point(aes(size = PPI_degree, fill = gene_tier), shape = 21, color = "white", stroke = 0.45) +
    geom_node_text(aes(label = label), repel = TRUE, size = 2.8, color = "#1F2937", max.overlaps = Inf) +
    scale_fill_manual(values = ppi_palette, drop = FALSE, name = "Gene tier") +
    scale_size_continuous(range = c(3, 9), name = "Degree") +
    labs(title = title, subtitle = subtitle) +
    theme_void(base_size = 9) +
    theme(
      plot.title = element_text(face = "bold", size = 12, hjust = 0),
      plot.subtitle = element_text(color = "grey35", size = 9, hjust = 0),
      legend.position = "right",
      legend.title = element_text(face = "bold")
    )
  src <- write_source(edge_df, base)
  cbind(save_plot(p, base, width, height), source_data = src)
}

records <- list()

top_nodes <- hubs %>%
  filter(is.finite(PPI_degree), PPI_degree > 0) %>%
  slice_head(n = 24) %>%
  pull(gene)
top_tier1 <- node_attr %>%
  filter(gene_tier == "Tier 1", PPI_degree > 0) %>%
  pull(gene)
hub_nodes <- sort(unique(c(top_nodes, top_tier1)))
hub_edges <- edge_subset_for_nodes(hub_nodes, max_edges = 75)
records[[length(records) + 1]] <- plot_network(
  hub_edges,
  "PPI_readable_top_hub_subnetwork",
  "Readable STRING PPI subnetwork: top hub genes",
  "Top-degree/Tier 1 nodes only; edge width reflects STRING combined score.",
  width = 9.5,
  height = 7.2,
  label_mode = "all"
)

tier1_genes <- node_attr %>% filter(gene_tier == "Tier 1") %>% pull(gene)
tier1_neighbors <- tier1_centered %>%
  mutate(tier1_gene = ifelse(from %in% tier1_genes, from, to),
         neighbor = ifelse(from %in% tier1_genes, to, from)) %>%
  group_by(tier1_gene) %>%
  arrange(desc(combined_score), .by_group = TRUE) %>%
  slice_head(n = 4) %>%
  ungroup() %>%
  select(from, to, combined_score, query_status)
records[[length(records) + 1]] <- plot_network(
  tier1_neighbors,
  "PPI_readable_Tier1_first_neighbor_network",
  "Readable STRING PPI network: Tier 1 first neighbors",
  "For each Tier 1 gene, the strongest available STRING edges are shown.",
  width = 9.5,
  height = 7.2,
  label_mode = "all"
)

hub_dot <- hubs %>%
  filter(is.finite(PPI_degree), PPI_degree > 0) %>%
  slice_head(n = 28) %>%
  mutate(
    gene = factor(gene, levels = rev(gene)),
    gene_tier = factor(gene_tier, levels = c("Tier 1", "Tier 2")),
    PPI_hub_status = factor(PPI_hub_status, levels = c("hub_candidate", "connected_nonhub", "isolated_or_unmapped"))
  )
p_hub <- ggplot(hub_dot, aes(x = PPI_degree, y = gene)) +
  geom_segment(aes(x = 0, xend = PPI_degree, yend = gene), color = "#CBD5E1", linewidth = 0.55) +
  geom_point(aes(size = PPI_betweenness, fill = gene_tier), shape = 21, color = "white", stroke = 0.45) +
  scale_fill_manual(values = ppi_palette, drop = FALSE, name = "Gene tier") +
  scale_size_continuous(range = c(3, 9), name = "Betweenness") +
  labs(title = "PPI hub ranking", subtitle = "Top STRING-connected genes ranked by network degree.", x = "Degree", y = NULL) +
  theme_pub(9)
src <- write_source(hub_dot, "PPI_readable_hub_degree_betweenness_dotplot")
records[[length(records) + 1]] <- cbind(save_plot(p_hub, "PPI_readable_hub_degree_betweenness_dotplot", 7.8, 7.2), source_data = src)

module_plot <- modules %>%
  filter(is.finite(n_genes), n_genes > 1) %>%
  slice_head(n = 16) %>%
  mutate(module = factor(module, levels = rev(module)),
         Tier2_or_other = pmax(n_genes - n_Tier1_genes, 0))
module_long <- tidyr::pivot_longer(module_plot, c("n_Tier1_genes", "Tier2_or_other"), names_to = "component", values_to = "n")
module_long$component <- factor(module_long$component, levels = c("Tier2_or_other", "n_Tier1_genes"),
                                labels = c("Tier 2 / other", "Tier 1"))
p_mod <- ggplot(module_long, aes(x = n, y = module, fill = component)) +
  geom_col(width = 0.72) +
  scale_fill_manual(values = c("Tier 1" = "#C44536", "Tier 2 / other" = "#2A9D8F"), name = "Composition") +
  labs(title = "PPI connected-component overview", subtitle = "Largest STRING network modules from the existing PPI table.", x = "Number of genes", y = NULL) +
  theme_pub(9)
src <- write_source(module_long, "PPI_readable_module_overview")
records[[length(records) + 1]] <- cbind(save_plot(p_mod, "PPI_readable_module_overview", 7.5, 5.8), source_data = src)

top_edges <- edges %>%
  arrange(desc(combined_score), from, to) %>%
  slice_head(n = 34) %>%
  mutate(edge = paste(from, to, sep = " - "),
         edge = factor(edge, levels = rev(edge)))
p_edges <- ggplot(top_edges, aes(x = combined_score, y = edge)) +
  geom_segment(aes(x = 0.4, xend = combined_score, yend = edge), color = "#CBD5E1", linewidth = 0.55) +
  geom_point(color = "#344E77", size = 2.8) +
  coord_cartesian(xlim = c(0.4, 1.01)) +
  labs(title = "Top STRING confidence edges", subtitle = "Highest-confidence interactions among Tier 1/Tier 2 PPI inputs.", x = "STRING combined score", y = NULL) +
  theme_pub(8.5)
src <- write_source(top_edges, "PPI_readable_top_STRING_confidence_edges")
records[[length(records) + 1]] <- cbind(save_plot(p_edges, "PPI_readable_top_STRING_confidence_edges", 8.2, 8.2), source_data = src)

inventory <- bind_rows(records)
safe_write_csv(inventory, file.path(tables_dir, "readable_PPI_figure_inventory.csv"))

log_step("Readable PPI figure redraw completed.")
log_step("Source nodes: ", nrow(nodes))
log_step("Source edges: ", nrow(edges))
log_step("Readable figures generated: ", nrow(inventory))
log_step("Output directory: ", out_dir)

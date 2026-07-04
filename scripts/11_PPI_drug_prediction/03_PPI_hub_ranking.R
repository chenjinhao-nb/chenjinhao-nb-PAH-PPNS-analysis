source(file.path("scripts", "00_setup", "utils_io.R"))
source(file.path("scripts", "00_setup", "utils_ppi.R"))

config <- load_ppi_config()
require_package("ggplot2")
log_file <- ppi_path(config, "log_dir", "PPI_hub_ranking_log.txt")
graph_path <- ppi_path(config, "output_object_dir", "PPI_igraph_object.rds")
graph <- if (file.exists(graph_path)) readRDS(graph_path) else NULL

hub <- data.frame(gene = character(), Degree = numeric(), Betweenness = numeric(), Closeness = numeric(), PageRank = numeric(), total_hub_score = numeric(), hub_method_top_count = integer())
if (is.null(graph) || !requireNamespace("igraph", quietly = TRUE) || igraph::vcount(graph) == 0) {
  log_message("WARNING: PPI graph unavailable; hub ranking template generated.", log_file)
} else {
  genes <- igraph::V(graph)$name
  hub <- data.frame(
    gene = genes,
    Degree = igraph::degree(graph),
    Betweenness = igraph::betweenness(graph, normalized = TRUE),
    Closeness = igraph::closeness(graph, normalized = TRUE),
    PageRank = igraph::page_rank(graph)$vector,
    stringsAsFactors = FALSE
  )
  rank_cols <- c("Degree", "Betweenness", "Closeness", "PageRank")
  ranks <- sapply(rank_cols, function(col) rank(-hub[[col]], ties.method = "min"))
  hub$hub_method_top_count <- rowSums(ranks <= config$PPI$top_hub_n)
  hub$total_hub_score <- rowSums(scale(hub[, rank_cols, drop = FALSE]))
  hub <- hub[order(-hub$hub_method_top_count, -hub$total_hub_score, hub$gene), ]
}
top <- hub[hub$hub_method_top_count >= 2 | seq_len(nrow(hub)) <= config$PPI$top_hub_n, , drop = FALSE]
safe_write_csv(hub, ppi_path(config, "output_table_dir", "PPI_hub_rankings.csv"))
safe_write_csv(top, ppi_path(config, "output_table_dir", "PPI_top_hub_genes.csv"))
if (nrow(top) > 0) {
  p <- ggplot2::ggplot(head(top, config$PPI$top_hub_n), ggplot2::aes(reorder(gene, total_hub_score), total_hub_score)) + ggplot2::geom_col(fill = "#2B6CB0") + ggplot2::coord_flip() + theme_publication() + ggplot2::labs(title = "PPI hub ranking", x = "Gene", y = "Hub score")
  save_ggplot(p, ppi_path(config, "output_figure_dir", "PPI_hub_gene_barplot.pdf"), width = 7, height = 6)
  require_package("pheatmap")
  mat <- as.matrix(head(top[, c("Degree", "Betweenness", "Closeness", "PageRank"), drop = FALSE], config$PPI$top_hub_n))
  rownames(mat) <- head(top$gene, config$PPI$top_hub_n)
  pheatmap::pheatmap(mat, filename = ppi_path(config, "output_figure_dir", "PPI_hub_evidence_heatmap.pdf"), width = 7, height = 7)
}
save_ppi_log(config, "PPI_hub_ranking_log.txt", c("PPI hub ranking", paste("timestamp:", Sys.time()), paste("hub_rows:", nrow(hub))))

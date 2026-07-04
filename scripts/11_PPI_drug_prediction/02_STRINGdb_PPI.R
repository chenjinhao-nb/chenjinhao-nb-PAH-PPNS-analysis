source(file.path("scripts", "00_setup", "utils_io.R"))
source(file.path("scripts", "00_setup", "utils_ppi.R"))

config <- load_ppi_config()
log_file <- ppi_path(config, "log_dir", "STRINGdb_PPI_log.txt")
genes <- read_csv_if_exists(ppi_path(config, "output_table_dir", "PPI_input_genes.csv"))
genes <- genes[genes$recommended_for_PPI %in% c(TRUE, "TRUE", "true", "1"), , drop = FALSE]

edges <- empty_ppi_edges()
nodes <- if (nrow(genes) > 0) data.frame(gene = genes$gene, source_count = genes$source_count, stringsAsFactors = FALSE) else empty_ppi_nodes()
graph <- NULL

if (config$PPI$species != 9606) stop("PPI species must be human: 9606.", call. = FALSE)
if (!requireNamespace("STRINGdb", quietly = TRUE)) {
  log_message("WARNING: STRINGdb unavailable; PPI template files generated.", log_file)
} else if (nrow(genes) == 0) {
  log_message("WARNING: no PPI input genes available.", log_file)
} else {
  tryCatch({
    string_db <- STRINGdb::STRINGdb$new(version = "11.5", species = 9606, score_threshold = config$PPI$score_threshold, input_directory = "")
    mapped <- string_db$map(data.frame(gene = genes$gene), "gene", removeUnmappedRows = TRUE)
    interactions <- string_db$get_interactions(mapped$STRING_id)
    id_map <- mapped[, c("STRING_id", "gene"), drop = FALSE]
    edges <- merge(interactions, id_map, by.x = "from", by.y = "STRING_id")
    edges <- merge(edges, id_map, by.x = "to", by.y = "STRING_id", suffixes = c("_from", "_to"))
    edges <- data.frame(from = edges$gene_from, to = edges$gene_to, combined_score = edges$combined_score, stringsAsFactors = FALSE)
    if (requireNamespace("igraph", quietly = TRUE)) graph <- igraph::graph_from_data_frame(edges[, c("from", "to")], directed = FALSE, vertices = nodes)
  }, error = function(e) {
    log_message(paste("WARNING: STRINGdb query failed; template files generated:", e$message), log_file)
    edges <<- empty_ppi_edges()
    graph <<- NULL
  })
}
safe_write_csv(edges, ppi_path(config, "output_table_dir", "PPI_edges.csv"))
safe_write_csv(nodes, ppi_path(config, "output_table_dir", "PPI_nodes.csv"))
safe_write_rds(graph, ppi_path(config, "output_object_dir", "PPI_igraph_object.rds"))
plot_network_overview(edges, ppi_path(config, "output_figure_dir", "PPI_network_overview.pdf"))
save_ppi_log(config, "STRINGdb_PPI_log.txt", c("STRINGdb PPI", paste("timestamp:", Sys.time()), paste("STRINGdb_available:", requireNamespace("STRINGdb", quietly = TRUE)), paste("edges:", nrow(edges)), "PPI is computational network evidence only."))

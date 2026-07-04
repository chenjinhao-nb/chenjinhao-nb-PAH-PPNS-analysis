source(file.path("scripts", "00_setup", "utils_io.R"))
source(file.path("scripts", "00_setup", "utils_communication.R"))
source(file.path("scripts", "00_setup", "utils_nichenet.R"))

config <- read_config()
set.seed(config$communication$seed)
require_package("Seurat")
require_package("ggplot2")
log_file <- file.path(path_from_config(config, "logs"), "NicheNet_ligand_target_log.txt")
main_path <- file.path(path_from_config(config, "objects"), "communication_main_seurat.rds")
if (!file.exists(main_path)) stop("Missing input object: communication_main_seurat.rds. Run 01_prepare_communication_inputs.R first.", call. = FALSE)
obj <- readRDS(main_path)
resources <- load_nichenet_resources_safe(log_file)
targets <- define_receiver_target_genes(config)
if (length(targets) == 0) log_message("WARNING: no target genes found for NicheNet.", log_file)

activity_rows <- list()
for (sender in intersect(config$communication$priority_senders, unique(obj$communication_label))) {
  for (receiver in intersect(config$communication$priority_receivers, unique(obj$communication_label))) {
    activity <- run_nichenet_ligand_activity_safe(obj, sender, receiver, targets, resources, config, log_file)
    if (nrow(activity) > 0) activity_rows[[paste(sender, receiver, sep = "->")]] <- activity
  }
}
activity_all <- if (length(activity_rows) == 0) data.frame() else do.call(rbind, activity_rows)
safe_write_csv(activity_all, file.path(path_from_config(config, "tables"), "NicheNet_ligand_activity_all_pairs.csv"))

top <- if (nrow(activity_all) == 0) data.frame() else do.call(rbind, lapply(split(activity_all, activity_all$receiver), function(df) head(df[order(-df$aupr_corrected), ], config$communication$nichenet$top_ligands_n)))
safe_write_csv(top, file.path(path_from_config(config, "tables"), "NicheNet_top_ligands_by_receiver.csv"))

ltm <- if (!is.null(resources)) extract_ligand_target_matrix(activity_all, resources, config$communication$nichenet$top_ligands_n) else data.frame()
safe_write_csv(ltm, file.path(path_from_config(config, "tables"), "NicheNet_ligand_target_matrix.csv"))
edges <- if (!is.null(resources)) build_ligand_receptor_target_network(activity_all, resources$lr_network, ltm) else data.frame()
safe_write_csv(edges, file.path(path_from_config(config, "tables"), "NicheNet_ligand_receptor_target_edges.csv"))

ppns_path <- file.path(project_root(), config$communication$input_tables$ppns_signature)
ppns <- if (file.exists(ppns_path)) read_csv_if_exists(ppns_path) else data.frame(gene = character(0))
ppns_gene_col <- intersect(c("gene", "target_gene", "Gene", "symbol"), colnames(ppns))[1]
ppns_genes <- if (!is.na(ppns_gene_col)) toupper(ppns[[ppns_gene_col]]) else character(0)
overlap <- data.frame(gene = intersect(ppns_genes, toupper(targets)), source = "PPNS_signature_target")
safe_write_csv(overlap, file.path(path_from_config(config, "tables"), "NicheNet_PPNS_target_overlap.csv"))

plot_nichenet_ligand_activity(activity_all, file.path(path_from_config(config, "figures"), "NicheNet_ligand_activity_barplot.pdf"))
plot_ligand_target_heatmap(ltm, file.path(path_from_config(config, "figures"), "NicheNet_ligand_target_heatmap.pdf"))
if (nrow(edges) > 0) {
  require_package("igraph")
  require_package("ggraph")
  graph <- igraph::graph_from_data_frame(edges[, c("from", "to")], directed = TRUE)
  p <- ggraph::ggraph(graph, layout = "fr") + ggraph::geom_edge_link(alpha = 0.4) + ggraph::geom_node_point(size = 2) + ggraph::geom_node_text(ggplot2::aes(label = name), repel = TRUE, size = 2.5) + ggplot2::theme_void()
  ggplot2::ggsave(file.path(path_from_config(config, "figures"), "NicheNet_ligand_receptor_target_network.pdf"), p, width = 9, height = 7)
}
save_communication_log(config, "NicheNet_ligand_target_log.txt", c("NicheNet ligand-target analysis", paste("timestamp:", Sys.time()), paste("nichenetr_available:", requireNamespace("nichenetr", quietly = TRUE)), paste("ligand_activity_rows:", nrow(activity_all))))

source(file.path("scripts", "00_setup", "utils_io.R"))
source(file.path("scripts", "00_setup", "utils_plot.R"))

prepare_nichenet_sender_receiver <- function(seurat_obj, sender, receiver) {
  list(
    sender_cells = colnames(seurat_obj)[seurat_obj$communication_label == sender],
    receiver_cells = colnames(seurat_obj)[seurat_obj$communication_label == receiver]
  )
}

load_nichenet_resources_safe <- function(log_file) {
  if (!requireNamespace("nichenetr", quietly = TRUE)) {
    log_message("WARNING: nichenetr unavailable; skipping NicheNet.", log_file)
    return(NULL)
  }
  tryCatch({
    list(
      ligand_target_matrix = nichenetr::ligand_target_matrix,
      lr_network = nichenetr::lr_network,
      weighted_networks = nichenetr::weighted_networks
    )
  }, error = function(e) {
    log_message(paste("WARNING: NicheNet resources unavailable:", e$message), log_file)
    NULL
  })
}

define_receiver_target_genes <- function(config) {
  genes <- character(0)
  for (rel in config$communication$input_tables) {
    path <- file.path(project_root(), rel)
    if (!file.exists(path)) next
    df <- read_csv_if_exists(path)
    gene_col <- intersect(c("gene", "target", "target_gene", "gene_short_name", "Gene", "symbol"), colnames(df))[1]
    if (!is.na(gene_col)) genes <- c(genes, df[[gene_col]])
  }
  genes <- toupper(trimws(as.character(genes)))
  unique(genes[!is.na(genes) & nzchar(genes)])
}

run_nichenet_ligand_activity_safe <- function(seurat_obj, sender, receiver, target_genes, resources, config, log_file) {
  if (is.null(resources)) return(data.frame())
  if (!requireNamespace("nichenetr", quietly = TRUE)) return(data.frame())
  pair <- prepare_nichenet_sender_receiver(seurat_obj, sender, receiver)
  if (length(pair$sender_cells) < config$communication$min_cells_per_subtype || length(pair$receiver_cells) < config$communication$min_cells_per_subtype) return(data.frame())
  expr <- Seurat::GetAssayData(seurat_obj, slot = "data")
  expressed_receiver <- rownames(expr)[rowMeans(expr[, pair$receiver_cells, drop = FALSE] > 0) >= config$communication$nichenet$receiver_expression_pct_cutoff]
  expressed_sender <- rownames(expr)[rowMeans(expr[, pair$sender_cells, drop = FALSE] > 0) >= config$communication$nichenet$sender_expression_pct_cutoff]
  background <- intersect(expressed_receiver, rownames(resources$ligand_target_matrix))
  targets <- intersect(target_genes, background)
  if (length(targets) < 5) return(data.frame())
  ligands <- intersect(resources$lr_network$from, expressed_sender)
  ligands <- intersect(ligands, colnames(resources$ligand_target_matrix))
  if (length(ligands) == 0) return(data.frame())
  activity <- tryCatch(nichenetr::predict_ligand_activities(targets, background, resources$ligand_target_matrix, ligands), error = function(e) data.frame())
  if (nrow(activity) == 0) return(activity)
  activity$sender <- sender
  activity$receiver <- receiver
  activity
}

extract_ligand_target_matrix <- function(activity, resources, top_n = 30) {
  if (nrow(activity) == 0 || is.null(resources)) return(data.frame())
  ligands <- head(activity$test_ligand[order(-activity$aupr_corrected)], top_n)
  mat <- resources$ligand_target_matrix[, intersect(ligands, colnames(resources$ligand_target_matrix)), drop = FALSE]
  data.frame(target_gene = rownames(mat), mat, check.names = FALSE)
}

plot_nichenet_ligand_activity <- function(activity, path) {
  if (nrow(activity) == 0) return(invisible(NULL))
  top <- head(activity[order(-activity$aupr_corrected), ], 30)
  p <- ggplot2::ggplot(top, ggplot2::aes(reorder(test_ligand, aupr_corrected), aupr_corrected, fill = receiver)) +
    ggplot2::geom_col() + ggplot2::coord_flip() +
    ggplot2::labs(title = "NicheNet ligand activity", x = "Ligand", y = "AUPR corrected") +
    theme_publication()
  save_ggplot(p, path, width = 8, height = 6)
}

plot_ligand_target_heatmap <- function(mat_df, path) {
  if (nrow(mat_df) == 0) return(invisible(NULL))
  require_package("pheatmap")
  mat <- as.matrix(mat_df[, -1, drop = FALSE])
  rownames(mat) <- mat_df$target_gene
  mat <- mat[rowSums(mat) > 0, , drop = FALSE]
  mat <- mat[seq_len(min(100, nrow(mat))), , drop = FALSE]
  pheatmap::pheatmap(mat, filename = path, width = 8, height = 9)
}

build_ligand_receptor_target_network <- function(activity, lr_network, target_matrix) {
  if (nrow(activity) == 0) return(data.frame())
  ligands <- unique(activity$test_ligand)
  lr <- lr_network[lr_network$from %in% ligands, , drop = FALSE]
  lr_edges <- data.frame(edge_type = "ligand_receptor", from = lr$from, to = lr$to, stringsAsFactors = FALSE)
  if (nrow(target_matrix) == 0) return(lr_edges)
  value_cols <- setdiff(colnames(target_matrix), "target_gene")
  target_edges <- do.call(rbind, lapply(value_cols, function(ligand) {
    hits <- target_matrix[target_matrix[[ligand]] > 0, c("target_gene", ligand), drop = FALSE]
    if (nrow(hits) == 0) return(NULL)
    hits <- head(hits[order(-hits[[ligand]]), , drop = FALSE], 20)
    data.frame(edge_type = "ligand_target", from = ligand, to = hits$target_gene, weight = hits[[ligand]], stringsAsFactors = FALSE)
  }))
  if (is.null(target_edges)) return(lr_edges)
  lr_edges$weight <- NA_real_
  rbind(lr_edges[, c("edge_type", "from", "to", "weight")], target_edges[, c("edge_type", "from", "to", "weight")])
}

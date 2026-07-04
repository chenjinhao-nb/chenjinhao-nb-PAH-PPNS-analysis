source(file.path("scripts", "00_setup", "utils_io.R"))
source(file.path("scripts", "00_setup", "utils_plot.R"))
source(file.path("scripts", "00_setup", "utils_pseudotime_plots.R"))

trajectory_log <- function(config, name, lines) {
  path <- file.path(path_from_config(config, "logs"), name)
  ensure_dir(dirname(path))
  writeLines(c(lines, "", capture.output(sessionInfo())), path)
  path
}

load_subcluster_object <- function(config, major) {
  rel <- config$trajectory$input_objects[[major]]
  if (is.null(rel)) stop("No trajectory input object configured for ", major, call. = FALSE)
  path <- file.path(project_root(), rel)
  if (!file.exists(path)) stop("Missing input object: ", rel, call. = FALSE)
  readRDS(path)
}

check_trajectory_input <- function(obj, config, major, log_file) {
  ok <- ncol(obj) >= config$trajectory$min_cells_for_trajectory
  if (!ok) log_message(paste("WARNING:", major, "has insufficient cells for trajectory:", ncol(obj)), log_file)
  ok
}

active_ppns_col <- function(obj, config) {
  hit <- intersect(config$trajectory$ppns_column_priority, colnames(obj@meta.data))
  if (length(hit) == 0) return(NULL)
  hit[1]
}

convert_seurat_to_monocle3 <- function(obj) {
  require_package("monocle3")
  require_package("Seurat")
  require_package("SingleCellExperiment", bioc = TRUE)
  counts <- Seurat::GetAssayData(obj, slot = "counts")
  cell_metadata <- obj@meta.data
  gene_metadata <- data.frame(gene_short_name = rownames(counts), row.names = rownames(counts))
  cds <- monocle3::new_cell_data_set(counts, cell_metadata = cell_metadata, gene_metadata = gene_metadata)
  if ("umap" %in% names(obj@reductions)) {
    SingleCellExperiment::reducedDims(cds)$UMAP <- Seurat::Embeddings(obj, "umap")
  }
  cds
}

select_root_cells_by_subtype <- function(obj, root_subtypes) {
  if (!"pathological_subtype" %in% colnames(obj@meta.data)) return(character(0))
  colnames(obj)[obj$pathological_subtype %in% root_subtypes]
}

select_root_cells_by_marker_score <- function(obj, high_genes, low_genes, n = 200) {
  require_package("Seurat")
  expr <- Seurat::GetAssayData(obj, slot = "data")
  high <- intersect(high_genes, rownames(expr))
  low <- intersect(low_genes, rownames(expr))
  if (length(high) == 0) return(colnames(obj)[seq_len(min(n, ncol(obj)))])
  score <- colMeans(expr[high, , drop = FALSE])
  if (length(low) > 0) score <- score - colMeans(expr[low, , drop = FALSE])
  names(sort(score, decreasing = TRUE))[seq_len(min(n, length(score)))]
}

run_monocle3_trajectory <- function(obj, root_cells, config) {
  require_package("monocle3")
  cds <- convert_seurat_to_monocle3(obj)
  cds <- monocle3::preprocess_cds(cds, num_dim = config$trajectory$monocle3$preprocess_num_dim)
  cds <- monocle3::reduce_dimension(cds, reduction_method = config$trajectory$monocle3$reduction_method)
  cds <- monocle3::cluster_cells(cds, reduction_method = config$trajectory$monocle3$reduction_method)
  cds <- monocle3::learn_graph(cds)
  root_cells <- intersect(root_cells, colnames(cds))
  if (length(root_cells) > 0) {
    cds <- monocle3::order_cells(cds, root_cells = root_cells)
  } else {
    cds <- monocle3::order_cells(cds)
  }
  cds
}

extract_pseudotime_table <- function(cds, obj, major) {
  require_package("monocle3")
  pt <- monocle3::pseudotime(cds)
  emb <- SingleCellExperiment::reducedDims(cds)$UMAP
  df <- data.frame(cell_id = names(pt), pseudotime = as.numeric(pt), UMAP_1 = emb[names(pt), 1], UMAP_2 = emb[names(pt), 2])
  meta <- obj@meta.data[df$cell_id, , drop = FALSE]
  df$major_celltype <- major
  df$sample_id <- meta$sample_id
  df$dataset_id <- meta$dataset_id
  df$group <- meta$group
  df$pathological_subtype <- meta$pathological_subtype
  df
}

summarize_pseudotime_by_group <- function(pt) {
  aggregate(pseudotime ~ major_celltype + group, pt, function(x) c(n = length(x), median = stats::median(x, na.rm = TRUE), mean = mean(x, na.rm = TRUE)))
}

summarize_pseudotime_by_subtype <- function(pt) {
  aggregate(pseudotime ~ major_celltype + pathological_subtype, pt, function(x) c(n = length(x), median = stats::median(x, na.rm = TRUE), mean = mean(x, na.rm = TRUE)))
}

extract_scores_along_pseudotime <- function(obj, pt, score_cols) {
  meta <- obj@meta.data[pt$cell_id, , drop = FALSE]
  cols <- intersect(score_cols, colnames(meta))
  if (length(cols) == 0) return(data.frame())
  data.frame(pt[, c("cell_id", "major_celltype", "group", "pathological_subtype", "pseudotime")], meta[, cols, drop = FALSE])
}

extract_genes_along_pseudotime <- function(obj, pt, genes) {
  require_package("Seurat")
  expr <- Seurat::GetAssayData(obj, slot = "data")
  genes <- intersect(genes, rownames(expr))
  if (length(genes) == 0) return(data.frame())
  vals <- t(as.matrix(expr[genes, pt$cell_id, drop = FALSE]))
  data.frame(pt[, c("cell_id", "major_celltype", "group", "pathological_subtype", "pseudotime")], vals, check.names = FALSE)
}

run_slingshot_safe <- function(obj, pt_monocle, major, config, log_file) {
  if (!requireNamespace("slingshot", quietly = TRUE) || !requireNamespace("SingleCellExperiment", quietly = TRUE)) {
    log_message("WARNING: slingshot unavailable; skipping Slingshot validation.", log_file)
    return(NULL)
  }
  sce <- Seurat::as.SingleCellExperiment(obj)
  red <- config$trajectory$slingshot$use_reduction
  if (!red %in% names(SingleCellExperiment::reducedDims(sce))) {
    SingleCellExperiment::reducedDims(sce)[[red]] <- Seurat::Embeddings(obj, tolower(red))
  }
  labels <- if ("pathological_subtype" %in% colnames(obj@meta.data)) obj$pathological_subtype else obj$seurat_clusters
  sce <- slingshot::slingshot(sce, reducedDim = red, clusterLabels = labels)
  spt <- slingshot::slingPseudotime(sce)
  score <- rowMeans(spt, na.rm = TRUE)
  out <- data.frame(cell_id = rownames(spt), major_celltype = major, slingshot_pseudotime = score)
  merged <- merge(pt_monocle[, c("cell_id", "pseudotime")], out, by = "cell_id")
  rho <- if (nrow(merged) > 5) stats::cor(merged$pseudotime, merged$slingshot_pseudotime, method = "spearman", use = "pairwise.complete.obs") else NA_real_
  list(table = out, correlation = data.frame(major_celltype = major, spearman_rho = rho, n_cells = nrow(merged)))
}

save_trajectory_outputs <- function(prefix, obj, cds, pt, scores, genes, config) {
  safe_write_rds(cds, file.path(path_from_config(config, "objects"), paste0(prefix, "_monocle3_cds.rds")))
  safe_write_csv(pt, file.path(path_from_config(config, "tables"), paste0(prefix, "_pseudotime_by_cell.csv")))
  safe_write_csv(summarize_pseudotime_by_group(pt), file.path(path_from_config(config, "tables"), paste0(prefix, "_pseudotime_by_group.csv")))
  safe_write_csv(summarize_pseudotime_by_subtype(pt), file.path(path_from_config(config, "tables"), paste0(prefix, "_pseudotime_by_subtype.csv")))
  safe_write_csv(scores, file.path(path_from_config(config, "tables"), paste0(prefix, "_scores_along_pseudotime.csv")))
  safe_write_csv(genes, file.path(path_from_config(config, "tables"), paste0(prefix, "_genes_along_pseudotime.csv")))
}

run_celltype_monocle3 <- function(prefix, root_subtypes, high_root_genes, low_root_genes, score_cols, key_genes, config, log_name) {
  log_file <- file.path(path_from_config(config, "logs"), log_name)
  obj <- load_subcluster_object(config, prefix)
  if (!check_trajectory_input(obj, config, prefix, log_file)) {
    trajectory_log(config, log_name, c(paste("major_celltype:", prefix), "status: skipped_insufficient_cells", paste("cells:", ncol(obj))))
    return(invisible(FALSE))
  }
  ppns <- active_ppns_col(obj, config)
  if (!is.null(ppns)) obj$PPNS_trajectory <- obj@meta.data[[ppns]]
  root_cells <- select_root_cells_by_subtype(obj, root_subtypes)
  if (length(root_cells) < config$trajectory$min_cells_per_state) {
    root_cells <- select_root_cells_by_marker_score(obj, high_root_genes, low_root_genes)
  }
  cds <- run_monocle3_trajectory(obj, root_cells, config)
  pt <- extract_pseudotime_table(cds, obj, prefix)
  score_cols <- unique(c("PPNS_trajectory", score_cols))
  scores <- extract_scores_along_pseudotime(obj, pt, score_cols)
  genes <- extract_genes_along_pseudotime(obj, pt, key_genes)
  save_trajectory_outputs(prefix, obj, cds, pt, scores, genes, config)
  plot_pseudotime_umap(pt, file.path(path_from_config(config, "figures"), paste0(prefix, "_trajectory_pseudotime_UMAP.pdf")), paste(prefix, "pseudotime"))
  plot_group_on_trajectory(pt, file.path(path_from_config(config, "figures"), paste0(prefix, "_trajectory_group_UMAP.pdf")), paste(prefix, "group"))
  plot_subtype_on_trajectory(pt, file.path(path_from_config(config, "figures"), paste0(prefix, "_trajectory_subtype_UMAP.pdf")), paste(prefix, "subtype"))
  if (nrow(scores) > 0) {
    if ("PPNS_trajectory" %in% colnames(scores)) plot_score_along_pseudotime(scores, "PPNS_trajectory", file.path(path_from_config(config, "figures"), paste0(prefix, "_PPNS_along_pseudotime.pdf")), paste(prefix, "PPNS along pseudotime"))
    plot_score_along_pseudotime(scores, setdiff(colnames(scores), c("cell_id", "major_celltype", "group", "pathological_subtype", "pseudotime", "PPNS_trajectory")), file.path(path_from_config(config, "figures"), paste0(prefix, "_pathological_scores_along_pseudotime.pdf")), paste(prefix, "pathological scores"))
  }
  if (nrow(genes) > 0) plot_gene_along_pseudotime(genes, setdiff(colnames(genes), c("cell_id", "major_celltype", "group", "pathological_subtype", "pseudotime")), file.path(path_from_config(config, "figures"), paste0(prefix, "_key_genes_along_pseudotime.pdf")), paste(prefix, "key genes"))
  plot_pseudotime_density_by_group(pt, file.path(path_from_config(config, "figures"), paste0(prefix, "_pseudotime_density_by_group.pdf")), paste(prefix, "pseudotime density"))
  trajectory_log(config, log_name, c(paste("major_celltype:", prefix), "interpretation: pseudotime-inferred cellular-state transition only", paste("cells:", ncol(obj)), paste("root_cells:", length(root_cells))))
  TRUE
}

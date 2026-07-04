source(file.path("scripts", "00_setup", "utils_io.R"))
source(file.path("scripts", "00_setup", "utils_pathological_scores.R"))

config <- read_config()
set.seed(config$subcluster$seed)
require_package("ggplot2")
require_package("pheatmap")

prefixes <- c("EC", "SMC", "Fibroblast", "Macrophage")
cell_rows <- list()
subtype_rows <- list()
comparison_rows <- list()
warnings <- character(0)

for (prefix in prefixes) {
  path <- file.path(path_from_config(config, "objects"), paste0(prefix, "_subcluster.rds"))
  if (!file.exists(path)) {
    warnings <- c(warnings, paste("Missing object skipped:", prefix))
    next
  }
  obj <- readRDS(path)
  obj$major_celltype <- prefix
  scores_cell <- data.frame(major_celltype = prefix, cell_id = colnames(obj), obj@meta.data[, unique(c("sample_id", "dataset_id", "group", "pathological_subtype", score_columns(obj@meta.data))), drop = FALSE])
  scores_subtype <- summarize_scores_by_subtype(obj)
  if (nrow(scores_subtype) > 0) scores_subtype$major_celltype <- prefix
  comp <- compare_scores_by_group(obj, min_n = config$subcluster$min_cells_per_group_for_stat)
  if (nrow(comp) > 0) comp$major_celltype <- prefix
  cell_rows[[prefix]] <- scores_cell
  subtype_rows[[prefix]] <- scores_subtype
  comparison_rows[[prefix]] <- comp
}

if (length(cell_rows) == 0) stop("No pathological cell subcluster objects found. Run scripts 01-04 first.", call. = FALSE)
cell_scores <- do.call(rbind, cell_rows)
subtype_scores <- do.call(rbind, subtype_rows)
comparison <- do.call(rbind, comparison_rows)

safe_write_csv(cell_scores, file.path(path_from_config(config, "tables"), "pathological_cell_scores_by_cell.csv"))
safe_write_csv(subtype_scores, file.path(path_from_config(config, "tables"), "pathological_cell_scores_by_subtype.csv"))
safe_write_csv(comparison, file.path(path_from_config(config, "tables"), "pathological_cell_scores_group_comparison.csv"))

score_cols <- grep("^mean_", colnames(subtype_scores), value = TRUE)
if (length(score_cols) > 0) {
  mat <- as.matrix(subtype_scores[, score_cols, drop = FALSE])
  rownames(mat) <- paste(subtype_scores$major_celltype, subtype_scores$subtype, sep = ": ")
  colnames(mat) <- sub("^mean_", "", colnames(mat))
  pheatmap::pheatmap(mat, scale = "column", filename = file.path(path_from_config(config, "figures"), "pathological_cell_score_heatmap_all.pdf"), width = 11, height = 8)
  ppns_cols <- grep("PPNS", colnames(mat), value = TRUE)
  if (length(ppns_cols) > 0) {
    pheatmap::pheatmap(mat[, ppns_cols, drop = FALSE], scale = "column", filename = file.path(path_from_config(config, "figures"), "pathological_cell_PPNS_heatmap_all.pdf"), width = 6, height = 8)
  }
}

plot_cols <- grep("_score$|^PPNS_", colnames(cell_scores), value = TRUE)
if (length(plot_cols) > 0) {
  long <- do.call(rbind, lapply(plot_cols, function(col) {
    data.frame(major_celltype = cell_scores$major_celltype, subtype = cell_scores$pathological_subtype, score = col, value = cell_scores[[col]])
  }))
  p <- ggplot2::ggplot(long, ggplot2::aes(subtype, value, fill = subtype)) +
    ggplot2::geom_violin(scale = "width", show.legend = FALSE) +
    ggplot2::facet_grid(score ~ major_celltype, scales = "free_y") +
    ggplot2::labs(title = "Pathological cell scores", x = "Subtype", y = "Score") +
    theme_publication() +
    ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1))
  save_ggplot(p, file.path(path_from_config(config, "figures"), "pathological_cell_score_violin_all.pdf"), width = 14, height = 10)
}

writeLines(c("pathological cell scores log", paste("timestamp:", Sys.time()), warnings, capture.output(sessionInfo())), file.path(path_from_config(config, "logs"), "pathological_cell_scores_log.txt"))

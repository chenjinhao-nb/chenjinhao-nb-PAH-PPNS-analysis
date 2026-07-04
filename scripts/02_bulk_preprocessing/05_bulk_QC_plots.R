source(file.path("scripts", "00_setup", "utils_io.R"))
source(file.path("scripts", "00_setup", "utils_plot.R"))

config <- read_config()
set.seed(config$project$seed)
require_package("ggplot2")
require_package("pheatmap")

expr_path <- file.path(path_from_config(config, "tables"), "bulk_expression_clean.csv")
corrected_path <- file.path(path_from_config(config, "tables"), "bulk_expression_batch_corrected.csv")
meta <- read_csv_if_exists(file.path(path_from_config(config, "tables"), "bulk_metadata_clean.csv"))

load_expr <- function(path) {
  df <- read_csv_if_exists(path)
  mat <- as.matrix(df[, -1, drop = FALSE])
  rownames(mat) <- df[[1]]
  mat
}

plot_pca <- function(expr, meta, title, path) {
  pcs <- stats::prcomp(t(expr), scale. = TRUE)
  df <- data.frame(pcs$x[, 1:2, drop = FALSE], sample_id = rownames(pcs$x))
  df <- merge(df, meta, by = "sample_id", all.x = TRUE)
  p <- ggplot2::ggplot(df, ggplot2::aes(PC1, PC2, color = group, shape = dataset_id)) +
    ggplot2::geom_point(size = 3) +
    ggplot2::scale_color_manual(values = group_palette(), drop = FALSE) +
    ggplot2::labs(title = title) +
    theme_publication()
  save_ggplot(p, path)
}

expr <- load_expr(expr_path)
meta <- meta[match(colnames(expr), meta$sample_id), , drop = FALSE]

long_expr <- data.frame(sample_id = rep(colnames(expr), each = nrow(expr)), expression = as.vector(expr))
long_expr <- merge(long_expr, meta[, c("sample_id", "group", "dataset_id")], by = "sample_id", all.x = TRUE)

p_box <- ggplot2::ggplot(long_expr, ggplot2::aes(sample_id, expression, fill = group)) +
  ggplot2::geom_boxplot(outlier.size = 0.1) +
  ggplot2::scale_fill_manual(values = group_palette(), drop = FALSE) +
  ggplot2::theme(axis.text.x = ggplot2::element_blank(), axis.ticks.x = ggplot2::element_blank()) +
  ggplot2::labs(title = "Bulk expression distribution", x = "Samples", y = "Expression") +
  theme_publication()
save_ggplot(p_box, file.path(path_from_config(config, "figures"), "bulk_QC_boxplot.pdf"), width = 9, height = 4)

p_density <- ggplot2::ggplot(long_expr, ggplot2::aes(expression, color = group, group = sample_id)) +
  ggplot2::geom_density(alpha = 0.5) +
  ggplot2::scale_color_manual(values = group_palette(), drop = FALSE) +
  ggplot2::labs(title = "Bulk expression density", x = "Expression", y = "Density") +
  theme_publication()
save_ggplot(p_density, file.path(path_from_config(config, "figures"), "bulk_QC_density.pdf"), width = 7, height = 5)

plot_pca(expr, meta, "PCA before batch correction", file.path(path_from_config(config, "figures"), "bulk_PCA_before_batch.pdf"))

cor_mat <- stats::cor(expr, use = "pairwise.complete.obs")
pheatmap::pheatmap(cor_mat, filename = file.path(path_from_config(config, "figures"), "bulk_sample_clustering.pdf"), width = 8, height = 7)

if (file.exists(corrected_path)) {
  corrected <- load_expr(corrected_path)
  plot_pca(corrected, meta, "PCA after batch correction", file.path(path_from_config(config, "figures"), "bulk_PCA_after_batch.pdf"))
}

save_session_info(config, "05_bulk_QC_plots")

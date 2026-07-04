source(file.path("scripts", "00_setup", "utils_io.R"))
source(file.path("scripts", "00_setup", "utils_plot.R"))

config <- read_config()
set.seed(config$project$seed)
require_package("limma", bioc = TRUE)
require_package("ggplot2")
require_package("pheatmap")

expr_file <- file.path(path_from_config(config, "tables"), "bulk_expression_batch_corrected.csv")
if (!file.exists(expr_file)) {
  expr_file <- file.path(path_from_config(config, "tables"), "bulk_expression_clean.csv")
}
expr_df <- read_csv_if_exists(expr_file)
meta <- read_csv_if_exists(file.path(path_from_config(config, "tables"), "bulk_metadata_clean.csv"))

expr <- as.matrix(expr_df[, -1, drop = FALSE])
rownames(expr) <- expr_df[[1]]
meta <- meta[match(colnames(expr), meta$sample_id), , drop = FALSE]

if (!all(meta$group %in% c("PAH", "Control"))) {
  stop("Only PAH and Control samples should be present for limma DEG.", call. = FALSE)
}

meta$group <- factor(meta$group, levels = c("Control", "PAH"))
design <- stats::model.matrix(~ group, data = meta)
fit <- limma::lmFit(expr, design)
fit <- limma::eBayes(fit)
res <- limma::topTable(fit, coef = "groupPAH", number = Inf, sort.by = "P")
res$gene <- rownames(res)
res$comparison <- "PAH_vs_Control"
res$method <- "limma"
res$dataset_id <- paste(unique(meta$dataset_id), collapse = ";")
res$PAH_n <- sum(meta$group == "PAH")
res$Control_n <- sum(meta$group == "Control")

logfc_cutoff <- if (min(table(meta$group)) < 5) config$analysis$deg_logfc_small_n else config$analysis$deg_logfc_default
res$direction <- ifelse(res$adj.P.Val < config$analysis$deg_adj_p & res$logFC > logfc_cutoff, "up",
  ifelse(res$adj.P.Val < config$analysis$deg_adj_p & res$logFC < -logfc_cutoff, "down", "ns")
)

safe_write_csv(res, file.path(path_from_config(config, "tables"), "DEG_all.csv"))
safe_write_csv(res[res$direction == "up",], file.path(path_from_config(config, "tables"), "DEG_up.csv"))
safe_write_csv(res[res$direction == "down",], file.path(path_from_config(config, "tables"), "DEG_down.csv"))

volcano <- ggplot2::ggplot(res, ggplot2::aes(logFC, -log10(adj.P.Val), color = direction)) +
  ggplot2::geom_point(alpha = 0.75, size = 1.1) +
  ggplot2::scale_color_manual(values = c(up = "#B83232", down = "#2B6CB0", ns = "#A0AEC0")) +
  ggplot2::geom_vline(xintercept = c(-logfc_cutoff, logfc_cutoff), linetype = "dashed", linewidth = 0.3) +
  ggplot2::geom_hline(yintercept = -log10(config$analysis$deg_adj_p), linetype = "dashed", linewidth = 0.3) +
  ggplot2::labs(title = "Differential expression: PAH vs Control", x = "log2 fold-change", y = "-log10 adjusted P") +
  theme_publication()
save_ggplot(volcano, file.path(path_from_config(config, "figures"), "volcano_DEG.pdf"), width = 6, height = 5)

top_genes <- head(res$gene[order(res$adj.P.Val)], config$analysis$top_heatmap_genes)
top_genes <- intersect(top_genes, rownames(expr))
ann <- data.frame(group = meta$group, dataset_id = meta$dataset_id)
rownames(ann) <- meta$sample_id
pheatmap::pheatmap(
  expr[top_genes, , drop = FALSE],
  annotation_col = ann,
  scale = "row",
  show_colnames = FALSE,
  filename = file.path(path_from_config(config, "figures"), "DEG_heatmap.pdf"),
  width = 8,
  height = 8
)

save_session_info(config, "01_differential_expression_limma")

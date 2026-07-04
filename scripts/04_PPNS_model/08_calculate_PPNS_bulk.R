source(file.path("scripts", "00_setup", "utils_io.R"))
source(file.path("scripts", "00_setup", "utils_ml.R"))
source(file.path("scripts", "00_setup", "utils_signature_score.R"))

config <- read_config()
set.seed(config$project$seed)
require_package("ggplot2")
require_package("pheatmap")
require_package("pROC")

script_name <- "08_calculate_PPNS_bulk"
expr <- load_bulk_expression(config)
meta <- load_bulk_metadata(config)
aligned <- align_expression_metadata(expr, meta)
expr <- aligned$expr
meta <- aligned$meta
sig <- load_final_signature(config)
genes <- intersect(toupper(sig$gene), rownames(expr))
if (length(genes) < config$ppns_model$min_signature_genes) {
  stop("Too few final PPNS signature genes are present in bulk expression matrix.", call. = FALSE)
}

scores <- data.frame(sample_id = colnames(expr), stringsAsFactors = FALSE)
scores$PPNS_zscore <- calculate_zscore_signature(expr, genes)
scores$PPNS_ssGSEA <- calculate_ssgsea_signature(expr, genes)

lasso_path <- file.path(path_from_config(config, "tables"), "PPNS_LASSO_lambda_min_genes.csv")
if (file.exists(lasso_path)) {
  coef <- read_csv_if_exists(lasso_path)
  weighted <- calculate_weighted_signature(expr, coef)
  if (!is.null(weighted)) scores$PPNS_weighted <- weighted
}
scores <- merge(scores, meta, by = "sample_id", all.x = TRUE)
scores$binary_group <- group_to_binary(scores$group)
scores$PPNS_group <- ifelse(scores$PPNS_zscore >= stats::median(scores$PPNS_zscore, na.rm = TRUE), "PPNS_high", "PPNS_low")

safe_write_csv(scores, file.path(path_from_config(config, "tables"), "PPNS_bulk_scores.csv"))

p <- ggplot2::ggplot(scores, ggplot2::aes(group, PPNS_zscore, fill = group)) +
  ggplot2::geom_boxplot(width = 0.55, outlier.shape = NA, alpha = 0.8) +
  ggplot2::geom_jitter(width = 0.12, size = 2, alpha = 0.8) +
  ggplot2::scale_fill_manual(values = group_palette(), drop = FALSE) +
  ggplot2::labs(title = "Bulk PPNS score", x = "Group", y = "PPNS z-score") +
  theme_publication()
save_ggplot(p, file.path(path_from_config(config, "figures"), "PPNS_bulk_boxplot.pdf"), width = 5, height = 4)

roc_result <- plot_binary_roc(scores$binary_group, scores$PPNS_zscore, file.path(path_from_config(config, "figures"), "PPNS_bulk_ROC.pdf"), title = "Bulk PPNS ROC")

gsva_path <- file.path(path_from_config(config, "tables"), "GSVA_pathway_scores.csv")
if (file.exists(gsva_path)) {
  gsva <- read_csv_if_exists(gsva_path)
  pathway <- gsva[[1]]
  gsva_mat <- as.matrix(gsva[, -1, drop = FALSE])
  rownames(gsva_mat) <- pathway
  common <- intersect(colnames(gsva_mat), scores$sample_id)
  score_vec <- scores$PPNS_zscore[match(common, scores$sample_id)]
  cor_df <- do.call(rbind, lapply(rownames(gsva_mat), function(pw) {
    ct <- stats::cor.test(gsva_mat[pw, common], score_vec, method = "spearman")
    data.frame(pathway = pw, spearman_rho = unname(ct$estimate), p_value = ct$p.value, stringsAsFactors = FALSE)
  }))
  cor_df$adj_p <- stats::p.adjust(cor_df$p_value, method = "BH")
  safe_write_csv(cor_df, file.path(path_from_config(config, "tables"), "PPNS_pathway_correlations.csv"))

  diff_df <- do.call(rbind, lapply(rownames(gsva_mat), function(pw) {
    high <- gsva_mat[pw, common][scores$PPNS_group[match(common, scores$sample_id)] == "PPNS_high"]
    low <- gsva_mat[pw, common][scores$PPNS_group[match(common, scores$sample_id)] == "PPNS_low"]
    wt <- stats::wilcox.test(high, low)
    data.frame(pathway = pw, high_mean = mean(high), low_mean = mean(low), difference = mean(high) - mean(low), p_value = wt$p.value)
  }))
  diff_df$adj_p <- stats::p.adjust(diff_df$p_value, method = "BH")
  safe_write_csv(diff_df, file.path(path_from_config(config, "tables"), "PPNS_high_low_pathway_difference.csv"))

  top_cor <- head(cor_df[order(cor_df$p_value), "pathway"], 30)
  pheatmap::pheatmap(gsva_mat[top_cor, common, drop = FALSE], scale = "row", filename = file.path(path_from_config(config, "figures"), "PPNS_pathway_correlation_heatmap.pdf"), width = 8, height = 7)
  top_diff <- head(diff_df[order(diff_df$p_value), "pathway"], 30)
  pheatmap::pheatmap(gsva_mat[top_diff, common, drop = FALSE], scale = "row", filename = file.path(path_from_config(config, "figures"), "PPNS_high_low_GSVA_heatmap.pdf"), width = 8, height = 7)
} else {
  log_message("WARNING: GSVA_pathway_scores.csv missing; pathway correlation and high/low pathway analyses skipped.", file.path(path_from_config(config, "logs"), paste0(script_name, ".log")))
}

write_script_log(
  config, script_name,
  input_files = c("bulk_expression_batch_corrected.csv", "bulk_metadata_clean.csv", "PPNS_signature_final.csv"),
  output_files = c("PPNS_bulk_scores.csv", "PPNS_bulk_boxplot.pdf", "PPNS_bulk_ROC.pdf"),
  n_genes = length(genes),
  n_samples = nrow(scores),
  extra = c(paste("bulk_PPNS_AUC:", roc_result$auc))
)

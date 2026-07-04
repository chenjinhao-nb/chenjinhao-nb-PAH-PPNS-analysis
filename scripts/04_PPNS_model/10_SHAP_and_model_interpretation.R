source(file.path("scripts", "00_setup", "utils_io.R"))
source(file.path("scripts", "00_setup", "utils_ml.R"))

config <- read_config()
set.seed(config$project$seed)
require_package("xgboost")
require_package("ggplot2")

script_name <- "10_SHAP_and_model_interpretation"
model_path <- file.path(path_from_config(config, "objects"), "PPNS_XGBoost_model.rds")
if (!file.exists(model_path)) {
  stop("Missing input file: results/objects/PPNS_XGBoost_model.rds. Please run 05_XGBoost_model.R first.", call. = FALSE)
}
xgb_obj <- readRDS(model_path)
ml <- prepare_ml_matrix(config)
x <- as.matrix(scale(ml$x))
genes <- xgb_obj$genes[xgb_obj$genes %in% colnames(x)]
x <- x[, genes, drop = FALSE]
dmat <- xgboost::xgb.DMatrix(x)

if (nrow(x) < 20) {
  log_message("WARNING: small sample size; SHAP interpretation is exploratory.", file.path(path_from_config(config, "logs"), paste0(script_name, ".log")))
}

shap <- stats::predict(xgb_obj$model, dmat, predcontrib = TRUE)
shap_df <- as.data.frame(shap)
shap_df$sample_id <- rownames(x)
safe_write_csv(shap_df, file.path(path_from_config(config, "tables"), "PPNS_SHAP_values.csv"))

feature_cols <- setdiff(names(shap_df), c("sample_id", "BIAS"))
importance <- data.frame(
  gene = feature_cols,
  mean_abs_shap = vapply(feature_cols, function(g) mean(abs(shap_df[[g]]), na.rm = TRUE), numeric(1)),
  stringsAsFactors = FALSE
)
importance <- importance[order(-importance$mean_abs_shap), , drop = FALSE]
importance$rank <- seq_len(nrow(importance))
safe_write_csv(importance, file.path(path_from_config(config, "tables"), "PPNS_SHAP_importance.csv"))

top <- head(importance, 20)
p_bar <- ggplot2::ggplot(top, ggplot2::aes(reorder(gene, mean_abs_shap), mean_abs_shap)) +
  ggplot2::geom_col(fill = "#B83232") +
  ggplot2::coord_flip() +
  ggplot2::labs(title = "PPNS XGBoost SHAP importance", x = "Gene", y = "Mean absolute SHAP") +
  theme_publication()
save_ggplot(p_bar, file.path(path_from_config(config, "figures"), "PPNS_SHAP_barplot.pdf"), width = 7, height = 5)

top_genes <- top$gene
long <- do.call(rbind, lapply(top_genes, function(g) {
  data.frame(sample_id = rownames(x), gene = g, shap_value = shap_df[[g]], expression = x[, g], stringsAsFactors = FALSE)
}))
p_summary <- ggplot2::ggplot(long, ggplot2::aes(shap_value, reorder(gene, abs(shap_value), FUN = median), color = expression)) +
  ggplot2::geom_point(alpha = 0.75, size = 1.8) +
  ggplot2::scale_color_gradient2(low = "#2B6CB0", mid = "grey90", high = "#B83232") +
  ggplot2::labs(title = "PPNS SHAP summary", x = "SHAP value", y = "Gene", color = "Scaled expression") +
  theme_publication()
save_ggplot(p_summary, file.path(path_from_config(config, "figures"), "PPNS_SHAP_summary.pdf"), width = 7, height = 6)

write_script_log(
  config, script_name,
  input_files = c("PPNS_XGBoost_model.rds", "bulk_expression_batch_corrected.csv", "bulk_metadata_clean.csv"),
  output_files = c("PPNS_SHAP_values.csv", "PPNS_SHAP_importance.csv", "PPNS_SHAP_summary.pdf", "PPNS_SHAP_barplot.pdf"),
  n_genes = ncol(x),
  n_samples = nrow(x)
)

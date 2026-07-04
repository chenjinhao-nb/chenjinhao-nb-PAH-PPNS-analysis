source(file.path("scripts", "00_setup", "utils_plot.R"))

config <- read_config()
table_path <- file.path(path_from_config(config, "tables"), "PPNS_XGBoost_SHAP_values.csv")
if (!file.exists(table_path)) {
  stop("Missing input file: results/tables/PPNS_XGBoost_SHAP_values.csv", call. = FALSE)
}

shap <- read_csv_if_exists(table_path)
required <- c("gene", "mean_abs_SHAP")
missing <- setdiff(required, names(shap))
if (length(missing) > 0) {
  stop("PPNS_XGBoost_SHAP_values.csv is missing required columns: ", paste(missing, collapse = ", "), call. = FALSE)
}

baseline <- trimws(toupper(shap$gene)) %in% c("BIAS", "INTERCEPT", "(INTERCEPT)")
removed <- shap[baseline, , drop = FALSE]
shap <- shap[!baseline, , drop = FALSE]
shap$mean_abs_SHAP <- as.numeric(shap$mean_abs_SHAP)
shap <- shap[is.finite(shap$mean_abs_SHAP), , drop = FALSE]
shap <- shap[order(-shap$mean_abs_SHAP), , drop = FALSE]

safe_write_csv(shap, table_path)
if (nrow(removed) > 0) {
  safe_write_csv(removed, file.path(path_from_config(config, "tables"), "PPNS_XGBoost_SHAP_removed_baseline_terms.csv"))
}

require_package("ggplot2")
plot_df <- head(shap, 25)
p <- ggplot2::ggplot(plot_df, ggplot2::aes(x = stats::reorder(gene, mean_abs_SHAP), y = mean_abs_SHAP)) +
  ggplot2::geom_col(fill = "#805AD5") +
  ggplot2::coord_flip() +
  ggplot2::labs(
    title = "XGBoost SHAP gene feature contribution",
    x = NULL,
    y = "Mean absolute contribution"
  ) +
  theme_publication(base_size = 12)

fig_path <- file.path(path_from_config(config, "figures"), "PPNS_XGBoost_SHAP.pdf")
save_ggplot(p, fig_path, width = 7.5, height = 5.5)

log_file <- file.path(path_from_config(config, "logs"), "15_redraw_xgboost_shap_without_intercept.log")
log_message(paste("Redrew PPNS_XGBoost_SHAP without baseline/intercept terms. Removed rows:", nrow(removed)), log_file)
log_message(paste("Output:", fig_path), log_file)

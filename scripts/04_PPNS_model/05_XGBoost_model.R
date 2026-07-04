source(file.path("scripts", "00_setup", "utils_io.R"))
source(file.path("scripts", "00_setup", "utils_ml.R"))

config <- read_config()
set.seed(config$project$seed)
require_package("xgboost")
require_package("ggplot2")
require_package("pROC")

script_name <- "05_XGBoost_model"
log_file <- file.path(path_from_config(config, "logs"), paste0(script_name, ".log"))
ml <- prepare_ml_matrix(config)
x <- as.matrix(scale(ml$x))
y <- ml$y

params <- list(objective = "binary:logistic", eval_metric = "auc", max_depth = 3, eta = 0.05, subsample = 0.8, colsample_bytree = 0.8)

if (nrow(x) >= 20 && min(table(y)) >= 5) {
  test_n <- max(2, floor(nrow(x) * config$ppns_model$xgboost_test_fraction))
  test_idx <- unlist(tapply(seq_along(y), y, function(idx) sample(idx, max(1, floor(length(idx) * config$ppns_model$xgboost_test_fraction)))))
  train_idx <- setdiff(seq_len(nrow(x)), test_idx)
  dtrain <- xgboost::xgb.DMatrix(x[train_idx, , drop = FALSE], label = y[train_idx])
  dtest <- xgboost::xgb.DMatrix(x[test_idx, , drop = FALSE], label = y[test_idx])
  model <- xgboost::xgb.train(params, dtrain, nrounds = config$ppns_model$xgboost_max_rounds, watchlist = list(test = dtest), early_stopping_rounds = config$ppns_model$xgboost_early_stopping_rounds, verbose = 0)
  pred <- stats::predict(model, dtest)
  roc_y <- y[test_idx]
  roc_note <- "held-out test"
} else {
  log_message("Small sample size: fitting XGBoost on all samples; ROC is exploratory in-sample.", log_file)
  dtrain <- xgboost::xgb.DMatrix(x, label = y)
  model <- xgboost::xgb.train(params, dtrain, nrounds = min(100, config$ppns_model$xgboost_max_rounds), verbose = 0)
  pred <- stats::predict(model, dtrain)
  roc_y <- y
  roc_note <- "in-sample exploratory"
}

importance <- xgboost::xgb.importance(model = model, feature_names = colnames(x))
importance_df <- data.frame(gene = importance$Feature, importance, stringsAsFactors = FALSE)

safe_write_csv(importance_df, file.path(path_from_config(config, "tables"), "PPNS_XGBoost_importance_all.csv"))
safe_write_csv(top_gene_table(importance_df$gene, importance_df$Gain, 20), file.path(path_from_config(config, "tables"), "PPNS_XGBoost_top20_genes.csv"))
safe_write_csv(top_gene_table(importance_df$gene, importance_df$Gain, 30), file.path(path_from_config(config, "tables"), "PPNS_XGBoost_top30_genes.csv"))
safe_write_csv(top_gene_table(importance_df$gene, importance_df$Gain, 50), file.path(path_from_config(config, "tables"), "PPNS_XGBoost_top50_genes.csv"))
safe_write_rds(list(model = model, importance = importance_df, genes = colnames(x), roc_y = roc_y, pred = pred, roc_note = roc_note), file.path(path_from_config(config, "objects"), "PPNS_XGBoost_model.rds"))

top_plot <- head(importance_df, 20)
p <- ggplot2::ggplot(top_plot, ggplot2::aes(reorder(gene, Gain), Gain)) +
  ggplot2::geom_col(fill = "#B83232") +
  ggplot2::coord_flip() +
  ggplot2::labs(title = "XGBoost feature importance", x = "Gene", y = "Gain") +
  theme_publication()
save_ggplot(p, file.path(path_from_config(config, "figures"), "PPNS_XGBoost_importance_barplot.pdf"), width = 7, height = 5)
roc_result <- plot_binary_roc(roc_y, pred, file.path(path_from_config(config, "figures"), "PPNS_XGBoost_ROC.pdf"), title = paste("XGBoost ROC:", roc_note))

write_script_log(
  config, script_name,
  input_files = c("bulk_expression_batch_corrected.csv", "bulk_metadata_clean.csv", "PPNS_candidate_genes_annotated.csv"),
  output_files = c("PPNS_XGBoost_importance_all.csv", "PPNS_XGBoost_top20_genes.csv", "PPNS_XGBoost_model.rds"),
  n_genes = ncol(x),
  n_samples = nrow(x),
  extra = c(paste("ROC_note:", roc_note), paste("AUC:", roc_result$auc))
)

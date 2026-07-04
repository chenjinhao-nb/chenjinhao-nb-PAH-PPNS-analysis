source(file.path("scripts", "00_setup", "utils_io.R"))
source(file.path("scripts", "00_setup", "utils_ml.R"))

config <- read_config()
set.seed(config$project$seed)
require_package("randomForest")
require_package("ggplot2")

script_name <- "03_random_forest_model"
log_file <- file.path(path_from_config(config, "logs"), paste0(script_name, ".log"))
ml <- prepare_ml_matrix(config)
x <- as.data.frame(ml$x)
y <- factor(ifelse(ml$y == 1, "PAH", "Control"), levels = c("Control", "PAH"))

ntree <- if (nrow(x) < 20) {
  log_message("Small sample size: reducing random forest ntree and treating results as exploratory.", log_file)
  config$ppns_model$rf_ntree_small_n
} else {
  config$ppns_model$rf_ntree_default
}

rf <- randomForest::randomForest(x = x, y = y, ntree = ntree, importance = TRUE)
imp <- randomForest::importance(rf)
metric <- if ("MeanDecreaseGini" %in% colnames(imp)) "MeanDecreaseGini" else colnames(imp)[ncol(imp)]
importance <- data.frame(gene = rownames(imp), importance = imp[, metric], stringsAsFactors = FALSE)
importance <- importance[order(-importance$importance), , drop = FALSE]
importance$rank <- seq_len(nrow(importance))

safe_write_csv(importance, file.path(path_from_config(config, "tables"), "PPNS_RF_importance_all.csv"))
safe_write_csv(top_gene_table(importance$gene, importance$importance, 20), file.path(path_from_config(config, "tables"), "PPNS_RF_top20_genes.csv"))
safe_write_csv(top_gene_table(importance$gene, importance$importance, 30), file.path(path_from_config(config, "tables"), "PPNS_RF_top30_genes.csv"))
safe_write_csv(top_gene_table(importance$gene, importance$importance, 50), file.path(path_from_config(config, "tables"), "PPNS_RF_top50_genes.csv"))
safe_write_rds(list(model = rf, importance = importance, ntree = ntree), file.path(path_from_config(config, "objects"), "PPNS_RF_model.rds"))

top_plot <- head(importance, 20)
p <- ggplot2::ggplot(top_plot, ggplot2::aes(reorder(gene, importance), importance)) +
  ggplot2::geom_col(fill = "#2B6CB0") +
  ggplot2::coord_flip() +
  ggplot2::labs(title = "Random forest feature importance", x = "Gene", y = metric) +
  theme_publication()
save_ggplot(p, file.path(path_from_config(config, "figures"), "PPNS_RF_importance_barplot.pdf"), width = 7, height = 5)

oob <- tail(rf$err.rate[, "OOB"], 1)
write_script_log(
  config, script_name,
  input_files = c("bulk_expression_batch_corrected.csv", "bulk_metadata_clean.csv", "PPNS_candidate_genes_annotated.csv"),
  output_files = c("PPNS_RF_importance_all.csv", "PPNS_RF_top20_genes.csv", "PPNS_RF_model.rds"),
  n_genes = ncol(x),
  n_samples = nrow(x),
  extra = c(paste("ntree:", ntree), paste("OOB_error:", oob))
)

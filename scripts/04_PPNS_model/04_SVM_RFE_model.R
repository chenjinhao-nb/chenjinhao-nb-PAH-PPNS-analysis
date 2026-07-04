source(file.path("scripts", "00_setup", "utils_io.R"))
source(file.path("scripts", "00_setup", "utils_ml.R"))

config <- read_config()
set.seed(config$project$seed)
require_package("e1071")
require_package("ggplot2")

script_name <- "04_SVM_RFE_model"
log_file <- file.path(path_from_config(config, "logs"), paste0(script_name, ".log"))
ml <- prepare_ml_matrix(config, max_features = config$ppns_model$svm_rfe_max_features)
x <- scale(ml$x)
y <- factor(ifelse(ml$y == 1, "PAH", "Control"), levels = c("Control", "PAH"))

feature_rank <- function(x, y) {
  model <- e1071::svm(x = x, y = y, kernel = "linear", scale = FALSE, probability = TRUE)
  w <- as.vector(t(model$coefs) %*% model$SV)
  names(w) <- colnames(x)
  sort(abs(w), decreasing = TRUE)
}

ranked <- feature_rank(x, y)
sizes <- unique(config$ppns_model$svm_rfe_feature_sizes)
sizes <- sizes[sizes <= length(ranked)]
if (length(sizes) == 0) sizes <- min(5, length(ranked))

cv_folds <- choose_cv_folds(nrow(x), config, log_file)
fold_id <- if (cv_folds >= nrow(x)) seq_len(nrow(x)) else sample(rep(seq_len(cv_folds), length.out = nrow(x)))

evaluate_size <- function(size) {
  genes <- names(ranked)[seq_len(size)]
  preds <- rep(NA_character_, nrow(x))
  for (fold in unique(fold_id)) {
    train <- fold_id != fold
    test <- !train
    model <- e1071::svm(x = x[train, genes, drop = FALSE], y = y[train], kernel = "linear", scale = FALSE)
    preds[test] <- as.character(stats::predict(model, x[test, genes, drop = FALSE]))
  }
  data.frame(feature_size = size, accuracy = mean(preds == as.character(y), na.rm = TRUE), stringsAsFactors = FALSE)
}

results <- do.call(rbind, lapply(sizes, evaluate_size))
best_size <- results$feature_size[which.max(results$accuracy)]
best_genes <- names(ranked)[seq_len(best_size)]
final_model <- e1071::svm(x = x[, best_genes, drop = FALSE], y = y, kernel = "linear", scale = FALSE, probability = TRUE)

safe_write_csv(results, file.path(path_from_config(config, "tables"), "PPNS_SVM_RFE_results.csv"))
safe_write_csv(data.frame(gene = best_genes, rank = seq_along(best_genes)), file.path(path_from_config(config, "tables"), "PPNS_SVM_RFE_best_genes.csv"))
safe_write_rds(list(model = final_model, ranked_features = ranked, results = results, best_genes = best_genes), file.path(path_from_config(config, "objects"), "PPNS_SVM_RFE_model.rds"))

p <- ggplot2::ggplot(results, ggplot2::aes(feature_size, accuracy)) +
  ggplot2::geom_line(color = "#805AD5") +
  ggplot2::geom_point(size = 2, color = "#805AD5") +
  ggplot2::labs(title = "SVM-RFE performance", x = "Number of features", y = "Cross-validated accuracy") +
  theme_publication()
save_ggplot(p, file.path(path_from_config(config, "figures"), "PPNS_SVM_RFE_performance.pdf"), width = 6, height = 4)

write_script_log(
  config, script_name,
  input_files = c("bulk_expression_batch_corrected.csv", "bulk_metadata_clean.csv", "PPNS_candidate_genes_annotated.csv"),
  output_files = c("PPNS_SVM_RFE_results.csv", "PPNS_SVM_RFE_best_genes.csv", "PPNS_SVM_RFE_model.rds"),
  n_genes = ncol(x),
  n_samples = nrow(x),
  extra = c(paste("best_feature_size:", best_size), paste("cv_folds:", cv_folds))
)

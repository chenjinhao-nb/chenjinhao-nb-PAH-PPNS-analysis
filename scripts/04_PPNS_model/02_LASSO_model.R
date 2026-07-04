source(file.path("scripts", "00_setup", "utils_io.R"))
source(file.path("scripts", "00_setup", "utils_ml.R"))

config <- read_config()
set.seed(config$project$seed)
require_package("glmnet")

script_name <- "02_LASSO_model"
log_file <- file.path(path_from_config(config, "logs"), paste0(script_name, ".log"))
ml <- prepare_ml_matrix(config)
x <- scale(ml$x)
y <- ml$y
nfolds <- choose_cv_folds(nrow(x), config, log_file)

cvfit <- glmnet::cv.glmnet(x = x, y = y, family = "binomial", alpha = 1, nfolds = nfolds, standardize = TRUE)
fit <- glmnet::glmnet(x = x, y = y, family = "binomial", alpha = 1, standardize = TRUE)

extract_nonzero <- function(cvfit, s_value) {
  coefs <- as.matrix(stats::coef(cvfit, s = s_value))
  out <- data.frame(gene = rownames(coefs), coefficient = as.numeric(coefs[, 1]), stringsAsFactors = FALSE)
  out <- out[out$gene != "(Intercept)" & out$coefficient != 0, , drop = FALSE]
  out <- out[order(-abs(out$coefficient)), , drop = FALSE]
  out
}

lambda_min <- extract_nonzero(cvfit, "lambda.min")
lambda_1se <- extract_nonzero(cvfit, "lambda.1se")

safe_write_csv(lambda_min, file.path(path_from_config(config, "tables"), "PPNS_LASSO_lambda_min_genes.csv"))
safe_write_csv(lambda_1se, file.path(path_from_config(config, "tables"), "PPNS_LASSO_lambda_1se_genes.csv"))
safe_write_rds(list(cvfit = cvfit, fit = fit, genes = colnames(x), nfolds = nfolds), file.path(path_from_config(config, "objects"), "PPNS_LASSO_model.rds"))

pdf(file.path(path_from_config(config, "figures"), "PPNS_LASSO_cv_curve.pdf"), width = 6, height = 5)
plot(cvfit)
dev.off()

pdf(file.path(path_from_config(config, "figures"), "PPNS_LASSO_coefficient_path.pdf"), width = 7, height = 5)
plot(fit, xvar = "lambda", label = FALSE)
dev.off()

write_script_log(
  config, script_name,
  input_files = c("bulk_expression_batch_corrected.csv", "bulk_metadata_clean.csv", "PPNS_candidate_genes_annotated.csv"),
  output_files = c("PPNS_LASSO_lambda_min_genes.csv", "PPNS_LASSO_lambda_1se_genes.csv", "PPNS_LASSO_model.rds"),
  n_genes = ncol(x),
  n_samples = nrow(x),
  extra = c(paste("nfolds:", nfolds), paste("lambda.min:", cvfit$lambda.min), paste("lambda.1se:", cvfit$lambda.1se))
)

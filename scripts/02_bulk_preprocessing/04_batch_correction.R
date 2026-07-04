source(file.path("scripts", "00_setup", "utils_io.R"))

config <- read_config()
set.seed(config$project$seed)
require_package("limma", bioc = TRUE)
require_package("sva", bioc = TRUE)

expr_df <- read_csv_if_exists(file.path(path_from_config(config, "tables"), "bulk_expression_clean.csv"))
meta <- read_csv_if_exists(file.path(path_from_config(config, "tables"), "bulk_metadata_clean.csv"))
expr <- as.matrix(expr_df[, -1, drop = FALSE])
rownames(expr) <- expr_df[[1]]

meta <- meta[match(colnames(expr), meta$sample_id), , drop = FALSE]
if (!"dataset_id" %in% names(meta)) {
  stop("bulk_metadata_clean.csv must include dataset_id for batch correction.", call. = FALSE)
}

if (length(unique(meta$dataset_id)) > 1) {
  design <- stats::model.matrix(~ group, data = meta)
  corrected <- sva::ComBat(dat = expr, batch = meta$dataset_id, mod = design, par.prior = TRUE, prior.plots = FALSE)
} else {
  corrected <- expr
}

safe_write_csv(data.frame(gene = rownames(corrected), corrected, check.names = FALSE), file.path(path_from_config(config, "tables"), "bulk_expression_batch_corrected.csv"))
safe_write_rds(list(expression = corrected, metadata = meta), file.path(path_from_config(config, "objects"), "bulk_batch_corrected.rds"))
save_session_info(config, "04_batch_correction")

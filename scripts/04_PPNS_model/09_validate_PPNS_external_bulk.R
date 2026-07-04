source(file.path("scripts", "00_setup", "utils_io.R"))
source(file.path("scripts", "00_setup", "utils_ml.R"))
source(file.path("scripts", "00_setup", "utils_signature_score.R"))

config <- read_config()
set.seed(config$project$seed)
require_package("ggplot2")
require_package("pROC")

script_name <- "09_validate_PPNS_external_bulk"
sig <- load_final_signature(config)
signature_genes <- toupper(sig$gene)

config_expr <- config$external_validation$expression_matrix
config_meta <- config$external_validation$metadata
inventory_path <- file.path(path_from_config(config, "tables"), "usable_dataset_list.csv")
validation_sets <- data.frame(dataset_id = character(0), expression_path = character(0), metadata_path = character(0))

if (!is.null(config_expr) && nzchar(config_expr) && !is.null(config_meta) && nzchar(config_meta)) {
  validation_sets <- rbind(validation_sets, data.frame(dataset_id = "config_external", expression_path = file.path(project_root(), config_expr), metadata_path = file.path(project_root(), config_meta)))
}

if (file.exists(inventory_path)) {
  usable <- read_csv_if_exists(inventory_path)
  external <- usable[usable$recommended_usage == "bulk_validation", , drop = FALSE]
  if (nrow(external) > 0) {
    for (dataset_id in external$dataset_id) {
      expr_path <- file.path(path_from_config(config, "processed_data"), "bulk", paste0(dataset_id, "_microarray_gene_expression.csv"))
      meta_path <- file.path(path_from_config(config, "metadata"), paste0(dataset_id, "_bulk_metadata_clean.csv"))
      validation_sets <- rbind(validation_sets, data.frame(dataset_id = dataset_id, expression_path = expr_path, metadata_path = meta_path))
    }
  }
}

if (nrow(validation_sets) == 0) {
  stop("No external bulk validation cohort found. Provide recommended_usage = bulk_validation in usable_dataset_list.csv or config external_validation paths.", call. = FALSE)
}

all_scores <- list()
summary_rows <- list()

for (i in seq_len(nrow(validation_sets))) {
  ds <- validation_sets$dataset_id[i]
  expr_path <- validation_sets$expression_path[i]
  meta_path <- validation_sets$metadata_path[i]
  if (!file.exists(expr_path) || !file.exists(meta_path)) {
    stop("Missing external validation input for ", ds, ": ", expr_path, " or ", meta_path, call. = FALSE)
  }
  expr_df <- read_csv_if_exists(expr_path)
  expr <- as.matrix(expr_df[, -1, drop = FALSE])
  rownames(expr) <- toupper(expr_df[[1]])
  storage.mode(expr) <- "numeric"
  if (any(duplicated(rownames(expr)))) {
    expr <- expr[!duplicated(rownames(expr)), , drop = FALSE]
  }
  meta <- read_csv_if_exists(meta_path)
  aligned <- align_expression_metadata(expr, meta)
  expr <- aligned$expr
  meta <- aligned$meta
  genes <- intersect(signature_genes, rownames(expr))
  if (length(genes) < config$ppns_model$min_signature_genes) {
    stop("External validation dataset ", ds, " has too few PPNS signature genes.", call. = FALSE)
  }
  score <- data.frame(dataset_id = ds, sample_id = colnames(expr), PPNS_zscore = calculate_zscore_signature(expr, genes), PPNS_ssGSEA = calculate_ssgsea_signature(expr, genes))
  score <- merge(score, meta, by = "sample_id", all.x = TRUE)
  score$binary_group <- group_to_binary(score$group)
  roc <- plot_binary_roc(score$binary_group, score$PPNS_zscore, file.path(path_from_config(config, "figures"), paste0("PPNS_external_validation_ROC_", sanitize_filename(ds), ".pdf")), title = paste("External PPNS ROC:", ds))
  all_scores[[ds]] <- score
  summary_rows[[ds]] <- data.frame(dataset_id = ds, n_samples = nrow(score), n_signature_genes = length(genes), auc = roc$auc)
}

scores_all <- do.call(rbind, all_scores)
summary <- do.call(rbind, summary_rows)
safe_write_csv(scores_all, file.path(path_from_config(config, "tables"), "PPNS_external_validation_scores.csv"))
safe_write_csv(summary, file.path(path_from_config(config, "tables"), "PPNS_external_validation_summary.csv"))

p <- ggplot2::ggplot(scores_all, ggplot2::aes(group, PPNS_zscore, fill = group)) +
  ggplot2::geom_boxplot(outlier.shape = NA, alpha = 0.8) +
  ggplot2::geom_jitter(width = 0.12, size = 1.8, alpha = 0.8) +
  ggplot2::facet_wrap(~dataset_id, scales = "free_x") +
  ggplot2::scale_fill_manual(values = group_palette(), drop = FALSE) +
  ggplot2::labs(title = "External bulk PPNS validation", x = "Group", y = "PPNS z-score") +
  theme_publication()
save_ggplot(p, file.path(path_from_config(config, "figures"), "PPNS_external_validation_boxplot.pdf"), width = 8, height = 5)

write_script_log(
  config, script_name,
  input_files = c("PPNS_signature_final.csv", "usable_dataset_list.csv", "config external_validation paths"),
  output_files = c("PPNS_external_validation_scores.csv", "PPNS_external_validation_summary.csv"),
  n_genes = length(signature_genes),
  n_samples = nrow(scores_all),
  extra = paste("validated_datasets:", paste(summary$dataset_id, collapse = ";"))
)

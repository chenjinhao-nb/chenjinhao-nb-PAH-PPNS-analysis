source(file.path("scripts", "00_setup", "utils_io.R"))
source(file.path("scripts", "00_setup", "utils_plot.R"))

load_bulk_expression <- function(config, prefer_batch_corrected = TRUE) {
  path <- file.path(path_from_config(config, "tables"), "bulk_expression_batch_corrected.csv")
  if (!prefer_batch_corrected || !file.exists(path)) {
    path <- file.path(path_from_config(config, "tables"), "bulk_expression_clean.csv")
  }
  if (!file.exists(path)) {
    stop("Missing input file: results/tables/bulk_expression_batch_corrected.csv or bulk_expression_clean.csv. Please run bulk preprocessing first.", call. = FALSE)
  }
  df <- read_csv_if_exists(path)
  expr <- as.matrix(df[, -1, drop = FALSE])
  rownames(expr) <- toupper(trimws(df[[1]]))
  storage.mode(expr) <- "numeric"
  if (any(duplicated(rownames(expr)))) {
    expr <- expr[!duplicated(rownames(expr)), , drop = FALSE]
  }
  expr
}

load_bulk_metadata <- function(config) {
  path <- file.path(path_from_config(config, "tables"), "bulk_metadata_clean.csv")
  if (!file.exists(path)) {
    stop("Missing input file: results/tables/bulk_metadata_clean.csv. Please run bulk preprocessing first.", call. = FALSE)
  }
  meta <- read_csv_if_exists(path)
  required <- c("sample_id", "group")
  missing <- setdiff(required, names(meta))
  if (length(missing) > 0) {
    stop("bulk_metadata_clean.csv is missing required columns: ", paste(missing, collapse = ", "), call. = FALSE)
  }
  meta
}

align_expression_metadata <- function(expr, meta) {
  common <- intersect(colnames(expr), meta$sample_id)
  if (length(common) < 4) {
    stop("Too few matched samples between expression matrix and metadata.", call. = FALSE)
  }
  expr <- expr[, common, drop = FALSE]
  meta <- meta[match(common, meta$sample_id), , drop = FALSE]
  list(expr = expr, meta = meta)
}

group_to_binary <- function(group) {
  group_clean <- trimws(as.character(group))
  out <- rep(NA_integer_, length(group_clean))
  out[tolower(group_clean) == "control"] <- 0L
  out[group_clean %in% c("PAH", "IPAH", "PH")] <- 1L
  out[grepl("pulmonary arterial hypertension|pulmonary hypertension", group_clean, ignore.case = TRUE)] <- 1L
  out
}

prepare_ml_matrix <- function(config, candidate_path = file.path(path_from_config(config, "tables"), "PPNS_candidate_genes_annotated.csv"), max_features = NULL) {
  expr <- load_bulk_expression(config)
  meta <- load_bulk_metadata(config)
  aligned <- align_expression_metadata(expr, meta)
  expr <- aligned$expr
  meta <- aligned$meta

  candidates <- read_csv_if_exists(candidate_path)
  if (!"gene" %in% names(candidates)) {
    stop("Candidate gene table must include a gene column.", call. = FALSE)
  }
  candidates <- candidates[order(-candidates$source_count, candidates$gene), , drop = FALSE]
  genes <- intersect(candidates$gene, rownames(expr))
  if (!is.null(max_features) && length(genes) > max_features) {
    priority_genes <- candidates$gene[candidates$candidate_priority %in% c("high", "medium")]
    genes_priority <- intersect(priority_genes, rownames(expr))
    genes <- if (length(genes_priority) >= 10) head(genes_priority, max_features) else head(genes, max_features)
  }
  if (length(genes) < 2) {
    stop("Fewer than two candidate genes are present in the expression matrix.", call. = FALSE)
  }

  y <- group_to_binary(meta$group)
  keep <- !is.na(y)
  if (sum(keep) < 4 || length(unique(y[keep])) < 2) {
    stop("Need at least two groups and four labeled samples for PPNS modeling.", call. = FALSE)
  }

  x <- t(expr[genes, keep, drop = FALSE])
  meta <- meta[keep, , drop = FALSE]
  y <- y[keep]
  list(x = x, y = y, meta = meta, genes = genes, candidates = candidates, expr = expr[genes, keep, drop = FALSE])
}

choose_cv_folds <- function(n, config, log_file = NULL) {
  if (n >= config$ppns_model$lasso_min_samples_for_5fold) {
    return(5)
  }
  if (n >= config$ppns_model$lasso_min_samples_for_3fold) {
    log_message("Small sample size: using 3-fold CV.", log_file)
    return(3)
  }
  log_message("Very small sample size: using leave-one-out style CV.", log_file)
  n
}

write_script_log <- function(config, script_name, input_files, output_files, n_genes = NA, n_samples = NA, extra = character(0)) {
  log_file <- file.path(path_from_config(config, "logs"), paste0(script_name, ".log"))
  lines <- c(
    paste("script:", script_name),
    paste("timestamp:", Sys.time()),
    paste("input_files:", paste(input_files, collapse = "; ")),
    paste("output_files:", paste(output_files, collapse = "; ")),
    paste("number_of_genes_loaded:", n_genes),
    paste("number_of_samples_loaded:", n_samples),
    extra,
    "",
    capture.output(sessionInfo())
  )
  ensure_dir(dirname(log_file))
  writeLines(lines, log_file)
  log_file
}

plot_binary_roc <- function(y, score, path, title = "ROC") {
  require_package("pROC")
  require_package("ggplot2")
  roc_obj <- pROC::roc(response = y, predictor = score, quiet = TRUE)
  df <- data.frame(
    fpr = 1 - roc_obj$specificities,
    tpr = roc_obj$sensitivities
  )
  auc_value <- as.numeric(pROC::auc(roc_obj))
  p <- ggplot2::ggplot(df, ggplot2::aes(fpr, tpr)) +
    ggplot2::geom_line(color = "#B83232", linewidth = 1) +
    ggplot2::geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "grey60") +
    ggplot2::labs(title = title, subtitle = sprintf("AUC = %.3f", auc_value), x = "1 - Specificity", y = "Sensitivity") +
    theme_publication()
  save_ggplot(p, path, width = 5.5, height = 5)
  list(roc = roc_obj, auc = auc_value)
}

top_gene_table <- function(genes, metric = NULL, n = 20) {
  genes <- head(as.character(genes), n)
  out <- data.frame(gene = genes, rank = seq_along(genes), stringsAsFactors = FALSE)
  if (!is.null(metric)) out$metric <- metric[seq_along(genes)]
  out
}

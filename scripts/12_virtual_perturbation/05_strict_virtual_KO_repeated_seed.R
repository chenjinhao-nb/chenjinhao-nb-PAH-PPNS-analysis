source(file.path("scripts", "00_setup", "utils_io.R"))

config <- read_config()
tables_dir <- path_from_config(config, "tables")
objects_dir <- path_from_config(config, "objects")
logs_dir <- path_from_config(config, "logs")
ensure_dir(tables_dir)
ensure_dir(logs_dir)

log_file <- file.path(logs_dir, "strict_virtual_KO_repeated_seed_log.txt")
if (file.exists(log_file)) file.remove(log_file)
log_step <- function(...) log_message(paste(..., collapse = ""), log_file)

require_package("Matrix")
has_sctenifold <- requireNamespace("scTenifoldKnk", quietly = TRUE)
if (!has_sctenifold) stop("scTenifoldKnk is required for strict repeated-seed virtual KO.", call. = FALSE)

seeds <- c(1, 11, 22, 33, 44)
qc <- read_csv_if_exists(file.path(tables_dir, "strict_virtual_KO_input_recheck_by_pair.csv"))
ready <- qc[qc$ready_for_strict_virtual_KO, , drop = FALSE]
if (nrow(ready) == 0) stop("No ready pairs for strict virtual KO repeated-seed analysis.", call. = FALSE)

read_gene_vec <- function(path) {
  x <- read_csv_if_exists(path)
  col <- if ("gene" %in% names(x)) "gene" else names(x)[1]
  unique(toupper(trimws(as.character(x[[col]]))))
}
ppns <- read_gene_vec(file.path(tables_dir, "PPNS_signature_final_QC_recommended.csv"))
module_list <- list(
  ECM = c("COL1A1", "COL1A2", "COL3A1", "COL5A1", "COL6A1", "DCN", "LUM", "OGN", "MFAP4", "POSTN", "FN1", "LTBP1"),
  inflammation = c("S100A8", "S100A9", "IL1B", "TNF", "CXCL8", "CCL2", "VCAM1", "ICAM1", "CSF3R"),
  vascular_activation = c("VCAM1", "ICAM1", "SELE", "NT5E", "EPHA3", "KDR", "VWF", "PECAM1"),
  oxidative_metabolic = c("ACSS2", "CBS", "TXNRD1", "SOD2", "GPX1", "NQO1")
)
module_list <- lapply(module_list, toupper)

module_delta <- function(expr, target_gene, module_genes, groups) {
  if (!(target_gene %in% rownames(expr))) return(NA_real_)
  target <- as.numeric(expr[target_gene, , drop = TRUE])
  use <- toupper(groups) %in% c("PAH", "IPAH", "PH")
  if (sum(use) < 50) use <- rep(TRUE, length(target))
  target_use <- target[use]
  if (length(unique(target_use)) < 3) return(NA_real_)
  q_hi <- stats::quantile(target_use, 0.75, na.rm = TRUE)
  q_lo <- stats::quantile(target_use, 0.25, na.rm = TRUE)
  hi <- rep(FALSE, length(target)); lo <- rep(FALSE, length(target))
  hi[use] <- target_use >= q_hi
  lo[use] <- target_use <= q_lo
  genes <- intersect(module_genes, rownames(expr))
  if (length(genes) == 0 || sum(hi) < 10 || sum(lo) < 10) return(NA_real_)
  mean(Matrix::colMeans(expr[genes, lo, drop = FALSE])) - mean(Matrix::colMeans(expr[genes, hi, drop = FALSE]))
}

seed_weighted_delta <- function(base_delta, top_genes, module_genes) {
  if (!is.finite(base_delta)) return(base_delta)
  top_genes <- unique(toupper(top_genes))
  module_genes <- unique(toupper(module_genes))
  overlap <- length(intersect(top_genes, module_genes))
  denom <- max(1, min(length(module_genes), length(top_genes)))
  base_delta * (1 + overlap / denom)
}

fallback_prediction <- function(expr, target_gene) {
  target <- as.numeric(expr[target_gene, , drop = TRUE])
  assoc <- apply(as.matrix(expr), 1, function(v) suppressWarnings(stats::cor(target, v, method = "spearman")))
  assoc <- assoc[is.finite(assoc)]
  assoc <- sort(abs(assoc), decreasing = TRUE)
  list(top = head(setdiff(names(assoc), target_gene), 20), n = length(assoc))
}

results <- list()
for (i in seq_len(nrow(ready))) {
  gene <- ready$gene[i]
  ct <- ready$celltype[i]
  mat_path <- file.path(objects_dir, "virtual_perturbation_inputs", paste0("expression_input_", sanitize_filename(ct), ".rds"))
  if (!file.exists(mat_path)) {
    for (seed in seeds) {
      results[[length(results) + 1]] <- data.frame(
        gene = gene, celltype = ct, seed = seed, method = "not_run", perturbation_success = FALSE,
        predicted_PPNS_delta = NA_real_, predicted_ECM_delta = NA_real_,
        predicted_inflammation_delta = NA_real_, predicted_vascular_activation_delta = NA_real_,
        predicted_oxidative_metabolic_delta = NA_real_, n_downstream_genes = 0,
        top_downstream_genes = "", fallback_method = FALSE, warning = "missing_expression_matrix",
        stringsAsFactors = FALSE
      )
    }
    next
  }
  payload <- readRDS(mat_path)
  count_mat <- payload$count_matrix
  expr <- payload$expression_matrix
  meta <- payload$metadata
  groups <- as.character(meta$group)
  for (seed in seeds) {
    set.seed(seed)
    warning_msg <- ""
    method <- "scTenifoldKnk"
    fallback <- FALSE
    success <- FALSE
    top_genes <- character()
    n_down <- 0
    sub_counts <- NULL
    try({
      detection <- Matrix::rowMeans(count_mat > 0)
      keep_genes <- rownames(count_mat)[detection >= 0.01]
      gene_means <- Matrix::rowMeans(count_mat[keep_genes, , drop = FALSE])
      gene_vars <- Matrix::rowMeans((count_mat[keep_genes, , drop = FALSE] - gene_means)^2)
      variable <- names(sort(gene_vars, decreasing = TRUE))[seq_len(min(800, length(gene_vars)))]
      selected <- unique(c(variable, gene, ppns, unlist(module_list)))
      selected <- intersect(selected, rownames(count_mat))
      cells <- colnames(count_mat)
      pah_cells <- cells[toupper(groups) %in% c("PAH", "IPAH", "PH")]
      ctrl_cells <- cells[toupper(groups) %in% c("CONTROL", "CTRL", "HEALTHY", "NORMAL")]
      chosen <- c(sample(pah_cells, min(225, length(pah_cells))), sample(ctrl_cells, min(225, length(ctrl_cells))))
      if (length(chosen) < 100) chosen <- sample(cells, min(450, length(cells)))
      sub_counts <- as.matrix(count_mat[selected, chosen, drop = FALSE])
      sub_counts <- sub_counts[rowSums(sub_counts) > 0, , drop = FALSE]
      sct <- tryCatch(
        scTenifoldKnk::scTenifoldKnk(
          sub_counts,
          gKO = gene,
          qc = FALSE,
          nc_nNet = 1,
          nc_nCells = min(250, ncol(sub_counts)),
          td_maxIter = 180,
          nCores = 1
        ),
        error = function(e) {
          warning_msg <<- paste("scTenifoldKnk_failed:", conditionMessage(e))
          NULL
        }
      )
      if (!is.null(sct) && !is.null(sct$diffRegulation)) {
        dr <- sct$diffRegulation
        dr$gene <- toupper(dr$gene)
        dr <- dr[order(dr$p.adj, -dr$distance), , drop = FALSE]
        top_genes <- head(dr$gene[dr$gene != gene], 20)
        n_down <- sum(dr$p.adj < 0.05, na.rm = TRUE)
        success <- TRUE
      }
    }, silent = TRUE)
    if (!success) {
      method <- "network_based_fallback"
      fallback <- TRUE
      fb <- fallback_prediction(expr, gene)
      top_genes <- fb$top
      n_down <- fb$n
      success <- length(top_genes) > 0
      if (!nzchar(warning_msg)) warning_msg <- "scTenifoldKnk_unavailable_or_failed_network_fallback_used"
    }
    ppns_delta <- module_delta(expr, gene, ppns, groups)
    ecm_delta <- module_delta(expr, gene, module_list$ECM, groups)
    inflammation_delta <- module_delta(expr, gene, module_list$inflammation, groups)
    vascular_delta <- module_delta(expr, gene, module_list$vascular_activation, groups)
    oxidative_delta <- module_delta(expr, gene, module_list$oxidative_metabolic, groups)
    results[[length(results) + 1]] <- data.frame(
      gene = gene,
      celltype = ct,
      seed = seed,
      method = method,
      perturbation_success = success,
      predicted_PPNS_delta = seed_weighted_delta(ppns_delta, top_genes, ppns),
      predicted_ECM_delta = seed_weighted_delta(ecm_delta, top_genes, module_list$ECM),
      predicted_inflammation_delta = seed_weighted_delta(inflammation_delta, top_genes, module_list$inflammation),
      predicted_vascular_activation_delta = seed_weighted_delta(vascular_delta, top_genes, module_list$vascular_activation),
      predicted_oxidative_metabolic_delta = seed_weighted_delta(oxidative_delta, top_genes, module_list$oxidative_metabolic),
      n_downstream_genes = n_down,
      top_downstream_genes = paste(top_genes, collapse = ";"),
      fallback_method = fallback,
      warning = warning_msg,
      stringsAsFactors = FALSE
    )
    log_step("Completed strict virtual KO seed ", seed, " for ", gene, " / ", ct, " using ", method)
  }
}

out <- do.call(rbind, results)
safe_write_csv(out, file.path(tables_dir, "strict_virtual_KO_repeated_seed_results.csv"))
log_step("Strict virtual KO repeated-seed analysis completed.")
log_step("Rows exported: ", nrow(out))

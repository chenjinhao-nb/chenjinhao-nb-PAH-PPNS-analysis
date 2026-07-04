source(file.path("scripts", "00_setup", "utils_io.R"))

config <- read_config()
tables_dir <- path_from_config(config, "tables")
objects_dir <- path_from_config(config, "objects")
logs_dir <- path_from_config(config, "logs")
ensure_dir(tables_dir)
ensure_dir(logs_dir)

log_file <- file.path(logs_dir, "virtual_knockdown_prediction_log.txt")
if (file.exists(log_file)) file.remove(log_file)
log_step <- function(...) log_message(paste(..., collapse = ""), log_file)

as_bool <- function(x) tolower(trimws(as.character(x))) %in% c("true", "t", "1", "yes", "y")
module_list <- list(
  ECM = c("COL1A1", "COL1A2", "COL3A1", "COL5A1", "COL6A1", "DCN", "LUM", "OGN", "MFAP4", "POSTN", "FN1", "LTBP1"),
  inflammation = c("S100A8", "S100A9", "IL1B", "TNF", "CXCL8", "CCL2", "VCAM1", "ICAM1", "CSF3R"),
  vascular_activation = c("VCAM1", "ICAM1", "SELE", "NT5E", "EPHA3", "KDR", "VWF", "PECAM1"),
  oxidative_metabolic = c("ACSS2", "CBS", "TXNRD1", "SOD2", "GPX1", "NQO1")
)
module_list <- lapply(module_list, toupper)

ready_pairs <- read_csv_if_exists(file.path(tables_dir, "virtual_perturbation_ready_gene_celltype_pairs.csv"))
matrix_summary <- read_csv_if_exists(file.path(tables_dir, "virtual_perturbation_expression_matrix_summary.csv"))
signature <- read_csv_if_exists(file.path(tables_dir, "PPNS_signature_final_QC_recommended.csv"))
sig_col <- if ("gene" %in% names(signature)) "gene" else names(signature)[1]
ppns_genes <- unique(toupper(trimws(as.character(signature[[sig_col]]))))
ppns_genes <- ppns_genes[nzchar(ppns_genes)]

has_sctenifold <- requireNamespace("scTenifoldKnk", quietly = TRUE)
has_matrix <- requireNamespace("Matrix", quietly = TRUE)
if (!has_matrix) stop("Matrix package is required for virtual perturbation fallback.", call. = FALSE)

module_delta <- function(expr, target_gene, module_genes, groups) {
  target <- as.numeric(expr[target_gene, , drop = TRUE])
  use <- toupper(groups) %in% c("PAH", "IPAH", "PH")
  if (sum(use) < 50) use <- rep(TRUE, length(target))
  target_use <- target[use]
  if (length(unique(target_use)) < 3) return(NA_real_)
  hi <- use
  lo <- use
  q_hi <- stats::quantile(target_use, probs = 0.75, na.rm = TRUE)
  q_lo <- stats::quantile(target_use, probs = 0.25, na.rm = TRUE)
  hi[use] <- target_use >= q_hi
  lo[use] <- target_use <= q_lo
  genes <- intersect(module_genes, rownames(expr))
  if (length(genes) == 0 || sum(hi) < 10 || sum(lo) < 10) return(NA_real_)
  high_score <- Matrix::colMeans(expr[genes, hi, drop = FALSE])
  low_score <- Matrix::colMeans(expr[genes, lo, drop = FALSE])
  mean(low_score) - mean(high_score)
}

results <- list()
downstream <- list()
module_rows <- list()
score_change_rows <- list()

for (i in seq_len(nrow(ready_pairs))) {
  gene <- toupper(ready_pairs$gene[i])
  ct <- ready_pairs$celltype[i]
  mat_path <- matrix_summary$matrix_path[match(ct, matrix_summary$celltype)]
  warning_msg <- ""
  method <- "network_based_fallback"
  fallback <- TRUE
  perturb_success <- FALSE
  top_genes <- character()
  n_down <- 0
  sub_counts <- NULL
  if (!file.exists(mat_path)) {
    warning_msg <- "missing_celltype_matrix"
    count_mat <- NULL
    expr <- NULL
    meta <- data.frame()
  } else {
    payload <- readRDS(mat_path)
    count_mat <- payload$count_matrix
    expr <- payload$expression_matrix
    meta <- payload$metadata
  }

  if (!is.null(count_mat) && gene %in% rownames(count_mat)) {
    groups <- as.character(meta$group)
    detection <- Matrix::rowMeans(count_mat > 0)
    keep_genes <- rownames(count_mat)[detection >= 0.01]
    forced <- unique(c(gene, ppns_genes, unlist(module_list)))
    gene_means <- Matrix::rowMeans(count_mat[keep_genes, , drop = FALSE])
    gene_vars <- Matrix::rowMeans((count_mat[keep_genes, , drop = FALSE] - gene_means)^2)
    variable <- names(sort(gene_vars, decreasing = TRUE))[seq_len(min(900, length(gene_vars)))]
    selected <- unique(c(variable, forced))
    selected <- intersect(selected, rownames(count_mat))
    cells <- colnames(count_mat)
    set.seed(abs(sum(utf8ToInt(paste0(gene, ct)))))
    pah_cells <- cells[toupper(groups) %in% c("PAH", "IPAH", "PH")]
    ctrl_cells <- cells[toupper(groups) %in% c("CONTROL", "CTRL", "HEALTHY", "NORMAL")]
    chosen <- c(sample(pah_cells, min(250, length(pah_cells))), sample(ctrl_cells, min(250, length(ctrl_cells))))
    if (length(chosen) < 100) chosen <- sample(cells, min(500, length(cells)))
    sub_counts <- as.matrix(count_mat[selected, chosen, drop = FALSE])
    sub_counts <- sub_counts[rowSums(sub_counts) > 0, , drop = FALSE]
    if (has_sctenifold && nrow(sub_counts) >= 100 && ncol(sub_counts) >= 100) {
      sct <- tryCatch(
        scTenifoldKnk::scTenifoldKnk(
          sub_counts,
          gKO = gene,
          qc = FALSE,
          nc_nNet = 2,
          nc_nCells = min(300, ncol(sub_counts)),
          td_maxIter = 300,
          nCores = 1
        ),
        error = function(e) {
          warning_msg <<- paste("scTenifoldKnk_failed:", conditionMessage(e))
          NULL
        }
      )
      if (!is.null(sct) && !is.null(sct$diffRegulation)) {
        method <- "scTenifoldKnk"
        fallback <- FALSE
        perturb_success <- TRUE
        dr <- sct$diffRegulation
        dr$gene <- toupper(dr$gene)
        dr <- dr[order(dr$p.adj, -dr$distance), , drop = FALSE]
        top_genes <- head(dr$gene[dr$gene != gene], 20)
        n_down <- sum(dr$p.adj < 0.05, na.rm = TRUE)
        downstream[[length(downstream) + 1]] <- data.frame(
          target_gene = gene,
          celltype = ct,
          downstream_gene = dr$gene,
          distance = dr$distance,
          Z = dr$Z,
          FC = dr$FC,
          p_value = dr$p.value,
          p_adj = dr$p.adj,
          method = method,
          fallback_method = fallback,
          stringsAsFactors = FALSE
        )
      }
    }
    if (!perturb_success) {
      target <- as.numeric(expr[gene, , drop = TRUE])
      assoc <- apply(as.matrix(expr), 1, function(v) suppressWarnings(stats::cor(target, v, method = "spearman")))
      assoc <- assoc[is.finite(assoc)]
      assoc <- sort(abs(assoc), decreasing = TRUE)
      top_genes <- head(setdiff(names(assoc), gene), 20)
      n_down <- length(top_genes)
      perturb_success <- length(top_genes) > 0
      downstream[[length(downstream) + 1]] <- data.frame(
        target_gene = gene,
        celltype = ct,
        downstream_gene = names(assoc),
        distance = as.numeric(assoc),
        Z = NA_real_,
        FC = NA_real_,
        p_value = NA_real_,
        p_adj = NA_real_,
        method = "network_based_fallback",
        fallback_method = TRUE,
        stringsAsFactors = FALSE
      )
      if (!nzchar(warning_msg)) warning_msg <- "network_based_fallback_used_for_signed_module_prediction"
    }

    ppns_delta <- module_delta(expr, gene, ppns_genes, groups)
    ecm_delta <- module_delta(expr, gene, module_list$ECM, groups)
    inf_delta <- module_delta(expr, gene, module_list$inflammation, groups)
    vas_delta <- module_delta(expr, gene, module_list$vascular_activation, groups)
    ox_delta <- module_delta(expr, gene, module_list$oxidative_metabolic, groups)
  } else {
    ppns_delta <- ecm_delta <- inf_delta <- vas_delta <- ox_delta <- NA_real_
    if (!nzchar(warning_msg)) warning_msg <- "target_gene_absent_from_matrix"
  }

  reversal <- sum(pmax(0, -c(ppns_delta, ecm_delta, inf_delta, vas_delta, ox_delta)), na.rm = TRUE)
  score_change_rows[[length(score_change_rows) + 1]] <- data.frame(
    target_gene = gene,
    celltype = ct,
    PPNS_delta = ppns_delta,
    ECM_delta = ecm_delta,
    inflammation_delta = inf_delta,
    vascular_activation_delta = vas_delta,
    oxidative_metabolic_delta = ox_delta,
    module_direction_summary = paste(names(which(c(PPNS = ppns_delta, ECM = ecm_delta, inflammation = inf_delta, vascular_activation = vas_delta, oxidative_metabolic = ox_delta) < 0)), collapse = ";"),
    potential_reversal_score = reversal,
    stringsAsFactors = FALSE
  )
  module_rows[[length(module_rows) + 1]] <- data.frame(
    target_gene = gene,
    celltype = ct,
    predicted_PPNS_delta = ppns_delta,
    predicted_ECM_module_delta = ecm_delta,
    predicted_inflammation_module_delta = inf_delta,
    predicted_vascular_remodeling_delta = vas_delta,
    predicted_oxidative_metabolic_delta = ox_delta,
    potential_reversal_score = reversal,
    stringsAsFactors = FALSE
  )
  results[[length(results) + 1]] <- data.frame(
    target_gene = gene,
    celltype = ct,
    method = method,
    n_cells_used = ifelse(!is.null(sub_counts), ncol(sub_counts), NA_integer_),
    n_genes_used = ifelse(!is.null(sub_counts), nrow(sub_counts), NA_integer_),
    perturbation_success = perturb_success,
    predicted_PPNS_delta = ppns_delta,
    predicted_ECM_module_delta = ecm_delta,
    predicted_inflammation_module_delta = inf_delta,
    predicted_vascular_remodeling_delta = vas_delta,
    n_downstream_genes = n_down,
    top_downstream_genes = paste(top_genes, collapse = ";"),
    fallback_method = fallback,
    warning = warning_msg,
    interpretation_boundary = "computational virtual perturbation prediction only; no real knockdown or knockout was performed",
    stringsAsFactors = FALSE
  )
  log_step("Completed virtual perturbation prediction for ", gene, " / ", ct, " using ", method)
  if (exists("sub_counts")) rm(sub_counts)
}

prediction <- do.call(rbind, results)
downstream_df <- do.call(rbind, downstream)
module_effects <- do.call(rbind, module_rows)
score_changes <- do.call(rbind, score_change_rows)

safe_write_csv(prediction, file.path(tables_dir, "virtual_knockdown_prediction_results.csv"))
safe_write_csv(downstream_df, file.path(tables_dir, "virtual_knockdown_downstream_genes.csv"))
safe_write_csv(module_effects, file.path(tables_dir, "virtual_knockdown_module_effects.csv"))
safe_write_csv(score_changes, file.path(tables_dir, "virtual_knockdown_module_score_changes.csv"))

log_step("Virtual knockdown prediction completed.")
log_step("Successful predictions: ", sum(prediction$perturbation_success))
log_step("Fallback predictions: ", sum(prediction$fallback_method))

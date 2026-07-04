source(file.path("scripts", "00_setup", "utils_io.R"))
source(file.path("scripts", "00_setup", "utils_plot.R"))

config <- read_config()
tables_dir <- path_from_config(config, "tables")
figures_dir <- path_from_config(config, "figures")
logs_dir <- path_from_config(config, "logs")
ensure_dir(tables_dir)
ensure_dir(figures_dir)
ensure_dir(logs_dir)

set.seed(config$project$seed)
log_file <- file.path(logs_dir, "PPNS_signature_QC_log.txt")
if (file.exists(log_file)) file.remove(log_file)
warnings_seen <- character()

log_step <- function(x) log_message(x, log_file)
add_warning <- function(x) {
  warnings_seen <<- unique(c(warnings_seen, x))
  log_step(paste0("WARNING: ", x))
}

need_pkg <- function(pkg) {
  ok <- requireNamespace(pkg, quietly = TRUE)
  if (!ok) add_warning(paste("Package unavailable:", pkg))
  ok
}

read_required_csv <- function(file) {
  path <- file.path(tables_dir, file)
  if (!file.exists(path)) stop("Missing required input: ", file, call. = FALSE)
  utils::read.csv(path, stringsAsFactors = FALSE, check.names = FALSE)
}

read_optional_csv <- function(file) {
  path <- file.path(tables_dir, file)
  if (!file.exists(path)) {
    add_warning(paste("Missing optional input:", file))
    return(data.frame())
  }
  utils::read.csv(path, stringsAsFactors = FALSE, check.names = FALSE)
}

write_csv <- function(x, file) safe_write_csv(x, file.path(tables_dir, file))

read_expr <- function(file) {
  df <- read_required_csv(file)
  expr <- as.matrix(df[, -1, drop = FALSE])
  rownames(expr) <- toupper(trimws(as.character(df[[1]])))
  storage.mode(expr) <- "numeric"
  expr <- expr[!is.na(rownames(expr)) & nzchar(rownames(expr)), , drop = FALSE]
  if (any(duplicated(rownames(expr)))) {
    vars <- apply(expr, 1, stats::var, na.rm = TRUE)
    ord <- order(rownames(expr), -vars)
    expr <- expr[ord, , drop = FALSE]
    expr <- expr[!duplicated(rownames(expr)), , drop = FALSE]
  }
  expr
}

read_meta <- function(file) {
  meta <- read_required_csv(file)
  if (!"sample_id" %in% names(meta) || !"group" %in% names(meta)) {
    stop("Metadata must contain sample_id and group: ", file, call. = FALSE)
  }
  meta
}

align_expr_meta <- function(expr, meta, groups = c("Control", "PAH")) {
  meta <- meta[meta$group %in% groups, , drop = FALSE]
  common <- intersect(colnames(expr), meta$sample_id)
  expr <- expr[, common, drop = FALSE]
  meta <- meta[match(common, meta$sample_id), , drop = FALSE]
  meta$group <- factor(meta$group, levels = groups)
  list(expr = expr, meta = meta)
}

auc_value <- function(labels, score) {
  if (!need_pkg("pROC")) return(NA_real_)
  labels <- factor(labels, levels = c("Control", "PAH"))
  ok <- !is.na(score) & !is.na(labels)
  if (length(unique(labels[ok])) < 2) return(NA_real_)
  roc <- pROC::roc(labels[ok], as.numeric(score[ok]), levels = c("Control", "PAH"), direction = "<", quiet = TRUE)
  as.numeric(pROC::auc(roc))
}

calc_ppns <- function(expr, meta, signature, dataset_id, version) {
  genes <- intersect(signature$gene, rownames(expr))
  coverage <- length(genes) / max(1, nrow(signature))
  common <- intersect(colnames(expr), meta$sample_id)
  meta <- meta[match(common, meta$sample_id), , drop = FALSE]
  if (length(genes) == 0 || nrow(meta) == 0) {
    return(list(
      scores = data.frame(),
      summary = data.frame(dataset_id = dataset_id, signature_version = version,
        signature_gene_count = nrow(signature), mapped_gene_count = length(genes),
        mapped_gene_coverage = coverage, PAH_mean = NA_real_, Control_mean = NA_real_,
        delta = NA_real_, p_value = NA_real_, AUC = NA_real_, validation_limited = TRUE,
        notes = "no_signature_genes_mapped", stringsAsFactors = FALSE)
    ))
  }
  expr <- expr[genes, meta$sample_id, drop = FALSE]
  z <- t(scale(t(expr)))
  z[!is.finite(z)] <- 0
  weights <- ifelse(signature$direction[match(genes, signature$gene)] == "up", 1, -1)
  score <- colMeans(z * weights, na.rm = TRUE)
  out <- data.frame(dataset_id = dataset_id, signature_version = version, sample_id = colnames(expr),
    PPNS_zscore = score, signature_gene_count = nrow(signature), mapped_gene_count = length(genes),
    mapped_gene_coverage = coverage, stringsAsFactors = FALSE)
  out <- merge(out, meta, by = "sample_id", all.x = TRUE)
  if ("dataset_id.x" %in% names(out)) {
    out$dataset_id <- out$dataset_id.x
    out$dataset_id.x <- NULL
  }
  if ("dataset_id.y" %in% names(out)) out$dataset_id.y <- NULL
  auc <- auc_value(out$group, out$PPNS_zscore)
  p <- if (length(unique(out$group)) == 2) {
    tryCatch(stats::wilcox.test(PPNS_zscore ~ group, data = out)$p.value, error = function(e) NA_real_)
  } else NA_real_
  pah_mean <- mean(out$PPNS_zscore[out$group == "PAH"], na.rm = TRUE)
  ctl_mean <- mean(out$PPNS_zscore[out$group == "Control"], na.rm = TRUE)
  limited <- coverage < 0.60
  notes <- ifelse(limited, "signature_coverage_below_60_percent", "")
  list(
    scores = out,
    summary = data.frame(dataset_id = dataset_id, signature_version = version,
      signature_gene_count = nrow(signature), mapped_gene_count = length(genes),
      mapped_gene_coverage = coverage, PAH_mean = pah_mean, Control_mean = ctl_mean,
      delta = pah_mean - ctl_mean, p_value = p, AUC = auc, validation_limited = limited,
      notes = notes, stringsAsFactors = FALSE)
  )
}

save_roc_multi <- function(scores, file, title) {
  if (!need_pkg("pROC") || nrow(scores) == 0) {
    return(invisible(FALSE))
  }
  grDevices::pdf(file.path(figures_dir, file), width = 7, height = 6)
  plotted <- FALSE
  cols <- grDevices::rainbow(length(unique(scores$dataset_id)))
  i <- 1
  for (ds in unique(scores$dataset_id)) {
    d <- scores[scores$dataset_id == ds & scores$group %in% c("Control", "PAH"), , drop = FALSE]
    if (length(unique(d$group)) < 2) next
    roc <- pROC::roc(factor(d$group, levels = c("Control", "PAH")), d$PPNS_zscore,
      levels = c("Control", "PAH"), direction = "<", quiet = TRUE)
    label <- paste0(ds, " AUC=", round(as.numeric(pROC::auc(roc)), 3))
    if (!plotted) {
      plot(roc, col = cols[i], lwd = 2, main = title)
      plotted <- TRUE
    } else {
      lines(roc, col = cols[i], lwd = 2)
    }
    i <- i + 1
  }
  graphics::abline(0, 1, lty = 2, col = "grey60")
  grDevices::dev.off()
  invisible(TRUE)
}

log_step("Starting PPNS signature QC. No scRNA integration or downstream modules will be run.")

sig <- read_required_csv("PPNS_signature_final.csv")
model_input <- read_required_csv("PPNS_model_input_genes.csv")
model_summary <- read_required_csv("PPNS_model_summary.csv")
bulk_scores <- read_required_csv("PPNS_bulk_scores_GSE117261.csv")
external_scores <- read_required_csv("PPNS_external_validation_scores.csv")
external_auc <- read_required_csv("PPNS_external_validation_AUC.csv")
coverage_existing <- read_required_csv("PPNS_signature_gene_coverage_by_dataset.csv")

sig$gene <- toupper(trimws(sig$gene))
sig$direction <- ifelse(sig$direction %in% c("up", "down"), sig$direction,
  ifelse(sig$logFC_discovery >= 0, "up", "down"))

rbc <- c("HBB", "HBA1", "HBA2", "HBD", "HBG1", "HBG2", "ALAS2")
myeloid <- c("S100A8", "S100A9", "S100A12", "CSF3R", "CXCR1", "CXCR2", "FCGR3B", "MPO", "ELANE", "LTF", "RNASE2", "SAA1", "SAA2")
inflam <- c("S100A8", "S100A9", "S100A12", "CSF3R", "RNASE2", "SAA1", "SAA2", "VCAM1")
ecm <- c("LTBP1", "MFAP4", "POSTN", "LUM", "OGN", "VCAN")
endo <- c("VCAM1", "NT5E", "EPHA3")
metab <- c("ACSS2", "CBS", "TXNRD1", "AKR1C1")

ann <- sig
ann$RBC_or_hemoglobin_flag <- ann$gene %in% rbc
ann$myeloid_neutrophil_flag <- ann$gene %in% myeloid
ann$inflammation_flag <- ann$gene %in% inflam
ann$ECM_fibroblast_flag <- ann$gene %in% ecm | grepl("^COL", ann$gene)
ann$endothelial_activation_flag <- ann$gene %in% endo
ann$metabolism_redox_flag <- ann$gene %in% metab
ann$unknown_or_LOC_flag <- grepl("^LOC", ann$gene)
ann$low_annotation_confidence_flag <- ann$unknown_or_LOC_flag | ann$gene %in% c("GGTA1")
ann$gene_class <- ifelse(ann$RBC_or_hemoglobin_flag, "RBC_hemoglobin",
  ifelse(ann$myeloid_neutrophil_flag, "myeloid_neutrophil",
    ifelse(ann$ECM_fibroblast_flag, "ECM_fibroblast",
      ifelse(ann$endothelial_activation_flag, "endothelial_activation",
        ifelse(ann$metabolism_redox_flag, "metabolism_redox",
          ifelse(ann$unknown_or_LOC_flag, "unknown_LOC", "other"))))))
ann$possible_biological_source <- ifelse(ann$RBC_or_hemoglobin_flag, "RBC or hemoglobin signal",
  ifelse(ann$myeloid_neutrophil_flag, "myeloid/neutrophil inflammation",
    ifelse(ann$ECM_fibroblast_flag, "fibroblast/ECM remodeling",
      ifelse(ann$endothelial_activation_flag, "endothelial activation",
        ifelse(ann$metabolism_redox_flag, "metabolism/redox stress",
          ifelse(ann$unknown_or_LOC_flag, "annotation uncertain", "mixed or unclear bulk signal"))))))
ann$keep_in_primary_PPNS <- !(ann$RBC_or_hemoglobin_flag | ann$unknown_or_LOC_flag)
ann$caution_reason_QC <- vapply(seq_len(nrow(ann)), function(i) {
  reasons <- character()
  if (ann$RBC_or_hemoglobin_flag[i]) reasons <- c(reasons, "RBC_or_hemoglobin_signal")
  if (ann$unknown_or_LOC_flag[i]) reasons <- c(reasons, "LOC_or_annotation_uncertain")
  if (ann$myeloid_neutrophil_flag[i]) reasons <- c(reasons, "myeloid_neutrophil_signal")
  if (ann$caution_flag[i]) reasons <- c(reasons, ann$caution_reason[i])
  paste(unique(reasons[nzchar(reasons)]), collapse = ";")
}, character(1))
ann$caution_reason <- ann$caution_reason_QC
write_csv(ann[, c("gene", "gene_class", "possible_biological_source", "RBC_or_hemoglobin_flag",
  "myeloid_neutrophil_flag", "inflammation_flag", "ECM_fibroblast_flag",
  "endothelial_activation_flag", "metabolism_redox_flag", "unknown_or_LOC_flag",
  "low_annotation_confidence_flag", "keep_in_primary_PPNS", "caution_reason")],
  "PPNS_signature_QC_annotation.csv")

non_rbc <- ann[!ann$RBC_or_hemoglobin_flag, , drop = FALSE]
non_rbc_non_loc <- ann[!ann$RBC_or_hemoglobin_flag & !ann$unknown_or_LOC_flag, , drop = FALSE]
non_rbc_non_myeloid <- ann[!ann$RBC_or_hemoglobin_flag & !ann$myeloid_neutrophil_flag, , drop = FALSE]

non_myeloid_pool <- non_rbc_non_loc[!non_rbc_non_loc$myeloid_neutrophil_flag, , drop = FALSE]
non_myeloid_pool <- non_myeloid_pool[order(-non_myeloid_pool$validation_support_count,
  -non_myeloid_pool$selected_model_count, non_myeloid_pool$FDR_discovery), , drop = FALSE]
myeloid_pool <- non_rbc_non_loc[non_rbc_non_loc$myeloid_neutrophil_flag, , drop = FALSE]
myeloid_pool$myeloid_score <- myeloid_pool$validation_support_count +
  as.integer(myeloid_pool$source_WGCNA_key_module) + myeloid_pool$selected_model_count / 10
myeloid_pool <- myeloid_pool[order(-myeloid_pool$myeloid_score, myeloid_pool$FDR_discovery), , drop = FALSE]
myeloid_pool$myeloid_score <- NULL
balanced <- unique(rbind(head(non_myeloid_pool, 13), head(myeloid_pool[, names(non_myeloid_pool), drop = FALSE], 2)))
balanced <- balanced[order(balanced$final_signature_rank), , drop = FALSE]

versions <- list(
  PPNS_v1_full = ann,
  PPNS_v2_no_RBC = non_rbc,
  PPNS_v3_no_RBC_no_LOC = non_rbc_non_loc,
  PPNS_v4_no_RBC_no_myeloid = non_rbc_non_myeloid,
  PPNS_v5_balanced = balanced
)

version_def <- do.call(rbind, lapply(names(versions), function(v) {
  s <- versions[[v]]
  data.frame(signature_version = v, n_genes = nrow(s), genes = paste(s$gene, collapse = ";"),
    n_RBC = sum(s$RBC_or_hemoglobin_flag), n_LOC = sum(s$unknown_or_LOC_flag),
    n_myeloid = sum(s$myeloid_neutrophil_flag),
    myeloid_fraction = sum(s$myeloid_neutrophil_flag) / max(1, nrow(s)), stringsAsFactors = FALSE)
}))
write_csv(version_def, "PPNS_signature_version_definitions.csv")

datasets <- list()
for (ds in c("GSE117261", "GSE113439", "GSE53408", "GSE15197")) {
  expr_file <- paste0(ds, "_expression_clean.csv")
  meta_file <- paste0(ds, "_bulk_metadata_clean.csv")
  if (!file.exists(file.path(tables_dir, expr_file)) || !file.exists(file.path(tables_dir, meta_file))) {
    add_warning(paste("Validation expression or metadata missing for", ds))
    next
  }
  aligned <- align_expr_meta(read_expr(expr_file), read_meta(meta_file), c("Control", "PAH"))
  datasets[[ds]] <- aligned
}

sensitivity_scores <- list()
sensitivity_summary <- list()
for (v in names(versions)) {
  for (ds in names(datasets)) {
    res <- calc_ppns(datasets[[ds]]$expr, datasets[[ds]]$meta, versions[[v]], ds, v)
    sensitivity_scores[[paste(ds, v, sep = "__")]] <- res$scores
    sensitivity_summary[[paste(ds, v, sep = "__")]] <- res$summary
  }
}
scores_all <- do.call(rbind, sensitivity_scores)
summary_all <- do.call(rbind, sensitivity_summary)
write_csv(summary_all, "PPNS_signature_sensitivity_AUC.csv")
write_csv(summary_all, "PPNS_signature_sensitivity_group_comparison.csv")

vsummary <- function(version, dataset, field) {
  x <- summary_all[summary_all$signature_version == version & summary_all$dataset_id == dataset, field]
  if (length(x) == 0) NA_real_ else x[1]
}
v1_auc_117 <- vsummary("PPNS_v1_full", "GSE117261", "AUC")
v2_auc_117 <- vsummary("PPNS_v2_no_RBC", "GSE117261", "AUC")
v1_auc_113 <- vsummary("PPNS_v1_full", "GSE113439", "AUC")
v2_auc_113 <- vsummary("PPNS_v2_no_RBC", "GSE113439", "AUC")
v4_auc_117 <- vsummary("PPNS_v4_no_RBC_no_myeloid", "GSE117261", "AUC")
v4_auc_113 <- vsummary("PPNS_v4_no_RBC_no_myeloid", "GSE113439", "AUC")

v2_dir_ok <- all(summary_all$delta[summary_all$signature_version == "PPNS_v2_no_RBC" &
  summary_all$dataset_id %in% c("GSE117261", "GSE113439", "GSE53408")] > 0, na.rm = TRUE)
v4_dir_ok <- all(summary_all$delta[summary_all$signature_version == "PPNS_v4_no_RBC_no_myeloid" &
  summary_all$dataset_id %in% c("GSE117261", "GSE113439", "GSE53408")] > 0, na.rm = TRUE)
rbc_dependency <- (is.finite(v1_auc_117) && is.finite(v2_auc_117) && (v1_auc_117 - v2_auc_117) > 0.15) ||
  (is.finite(v1_auc_113) && is.finite(v2_auc_113) && (v1_auc_113 - v2_auc_113) > 0.15) ||
  !v2_dir_ok
myeloid_risk <- (is.finite(v1_auc_117) && is.finite(v4_auc_117) && (v1_auc_117 - v4_auc_117) > 0.15) ||
  (is.finite(v1_auc_113) && is.finite(v4_auc_113) && (v1_auc_113 - v4_auc_113) > 0.15) ||
  !v4_dir_ok

v3_ok <- all(summary_all$delta[summary_all$signature_version == "PPNS_v3_no_RBC_no_LOC" &
  summary_all$dataset_id %in% c("GSE117261", "GSE113439")] > 0, na.rm = TRUE) &&
  vsummary("PPNS_v3_no_RBC_no_LOC", "GSE117261", "AUC") >= 0.70 &&
  vsummary("PPNS_v3_no_RBC_no_LOC", "GSE113439", "AUC") >= 0.70 &&
  vsummary("PPNS_v3_no_RBC_no_LOC", "GSE113439", "mapped_gene_coverage") >= 0.60
v5_ok <- all(summary_all$delta[summary_all$signature_version == "PPNS_v5_balanced" &
  summary_all$dataset_id %in% c("GSE117261", "GSE113439")] > 0, na.rm = TRUE) &&
  vsummary("PPNS_v5_balanced", "GSE117261", "AUC") >= 0.70 &&
  vsummary("PPNS_v5_balanced", "GSE113439", "AUC") >= 0.70 &&
  vsummary("PPNS_v5_balanced", "GSE113439", "mapped_gene_coverage") >= 0.60
recommended_version <- if (v5_ok) "PPNS_v5_balanced" else if (v3_ok) "PPNS_v3_no_RBC_no_LOC" else "PPNS_v1_full_sensitivity_only"

recommended_genes <- versions[[if (recommended_version == "PPNS_v5_balanced") "PPNS_v5_balanced" else if (recommended_version == "PPNS_v3_no_RBC_no_LOC") "PPNS_v3_no_RBC_no_LOC" else "PPNS_v1_full"]]
rec <- ann
rec$include_in_sensitivity_full_signature <- TRUE
rec$include_in_primary_QC_signature <- rec$gene %in% recommended_genes$gene
rec$final_recommendation <- ifelse(rec$include_in_primary_QC_signature, "include_primary_QC_signature",
  ifelse(rec$RBC_or_hemoglobin_flag, "exclude_primary_RBC_keep_sensitivity",
    ifelse(rec$unknown_or_LOC_flag, "exclude_primary_LOC_keep_sensitivity", "exclude_primary_keep_sensitivity")))
write_csv(rec[, c("gene", "include_in_primary_QC_signature", "include_in_sensitivity_full_signature",
  "gene_class", "selected_model_count", "logFC_discovery", "FDR_discovery", "validation_support_count",
  "RBC_or_hemoglobin_flag", "myeloid_neutrophil_flag", "unknown_or_LOC_flag",
  "caution_flag", "caution_reason", "final_recommendation")],
  "PPNS_signature_final_QC_recommended.csv")

qc_sig <- rec[rec$include_in_primary_QC_signature, , drop = FALSE]
qc_scores <- list()
qc_auc <- list()
for (ds in names(datasets)) {
  res <- calc_ppns(datasets[[ds]]$expr, datasets[[ds]]$meta, qc_sig, ds, "primary_QC_signature")
  qc_scores[[ds]] <- res$scores
  qc_auc[[ds]] <- res$summary
}
qc_scores_all <- do.call(rbind, qc_scores)
qc_auc_all <- do.call(rbind, qc_auc)
write_csv(qc_scores[["GSE117261"]], "PPNS_bulk_scores_GSE117261_QC_signature.csv")
write_csv(qc_scores_all[qc_scores_all$dataset_id != "GSE117261", , drop = FALSE],
  "PPNS_external_validation_scores_QC_signature.csv")
write_csv(qc_auc_all, "PPNS_external_validation_AUC_QC_signature.csv")

class_counts <- aggregate(gene ~ gene_class, ann, length)
names(class_counts)[2] <- "n_genes"
p_class <- ggplot2::ggplot(class_counts, ggplot2::aes(stats::reorder(gene_class, n_genes), n_genes, fill = gene_class)) +
  ggplot2::geom_col(show.legend = FALSE) +
  ggplot2::coord_flip() +
  ggplot2::labs(title = "PPNS signature gene classes", x = NULL, y = "Genes") +
  theme_publication()
save_ggplot(p_class, file.path(figures_dir, "PPNS_signature_gene_class_barplot.pdf"), 6, 4)

p_auc <- ggplot2::ggplot(summary_all[summary_all$dataset_id %in% c("GSE117261", "GSE113439", "GSE53408"), ],
  ggplot2::aes(signature_version, AUC, fill = dataset_id)) +
  ggplot2::geom_col(position = "dodge") +
  ggplot2::coord_flip() +
  ggplot2::labs(title = "PPNS signature sensitivity AUC", x = NULL, y = "AUC") +
  theme_publication()
save_ggplot(p_auc, file.path(figures_dir, "PPNS_signature_sensitivity_AUC_comparison.pdf"), 8, 5)

p_box <- ggplot2::ggplot(qc_scores[["GSE117261"]], ggplot2::aes(group, PPNS_zscore, fill = group)) +
  ggplot2::geom_boxplot(outlier.shape = NA, alpha = 0.8) +
  ggplot2::geom_jitter(width = 0.12, size = 1.8, alpha = 0.8) +
  ggplot2::scale_fill_manual(values = group_palette()) +
  ggplot2::labs(title = "GSE117261 QC PPNS signature", x = NULL, y = "PPNS z-score") +
  theme_publication()
save_ggplot(p_box, file.path(figures_dir, "PPNS_QC_signature_boxplot_GSE117261.pdf"), 5, 4)
save_roc_multi(qc_scores_all[qc_scores_all$dataset_id != "GSE117261", , drop = FALSE],
  "PPNS_QC_signature_external_validation_ROC.pdf", "QC PPNS external validation ROC")

summary <- data.frame(
  n_full_signature_genes = nrow(ann),
  n_RBC_genes = sum(ann$RBC_or_hemoglobin_flag),
  n_myeloid_neutrophil_genes = sum(ann$myeloid_neutrophil_flag),
  n_LOC_or_unknown_genes = sum(ann$unknown_or_LOC_flag),
  n_primary_QC_signature_genes = nrow(qc_sig),
  full_signature_training_AUC = vsummary("PPNS_v1_full", "GSE117261", "AUC"),
  QC_signature_training_AUC = qc_auc_all$AUC[qc_auc_all$dataset_id == "GSE117261"],
  full_signature_GSE113439_AUC = vsummary("PPNS_v1_full", "GSE113439", "AUC"),
  QC_signature_GSE113439_AUC = qc_auc_all$AUC[qc_auc_all$dataset_id == "GSE113439"],
  full_signature_GSE53408_AUC = vsummary("PPNS_v1_full", "GSE53408", "AUC"),
  QC_signature_GSE53408_AUC = qc_auc_all$AUC[qc_auc_all$dataset_id == "GSE53408"],
  RBC_dependency_risk = rbc_dependency,
  myeloid_dominance_risk = myeloid_risk,
  remove_LOC_from_primary_signature = any(ann$unknown_or_LOC_flag),
  recommended_primary_signature_version = recommended_version,
  warnings = paste(warnings_seen, collapse = " | "),
  next_action = "Use the QC-cleaned PPNS signature as primary for scRNA projection; retain the full 20-gene signature as sensitivity.",
  stringsAsFactors = FALSE
)
write_csv(summary, "PPNS_signature_QC_summary.csv")

log_step("Interpretation boundaries:")
log_step("The full 20-gene PPNS signature should be retained as a sensitivity signature.")
log_step("The primary PPNS signature is recommended as a QC-cleaned version.")
log_step("HBB/HBA2 may reflect RBC/hemoglobin signal and should not be primary pathological niche markers.")
log_step("S100A9/CSF3R and related myeloid genes may reflect inflammatory burden, but PPNS should not be fully myeloid-proportion driven.")
log_step("Current PPNS remains a bulk-derived transcriptomic disease-state score requiring scRNA projection for cell-source localization.")
log_step("PPNS signature QC completed without running scRNA or downstream modules.")
save_session_info(config, "04b_review_PPNS_signature_QC")

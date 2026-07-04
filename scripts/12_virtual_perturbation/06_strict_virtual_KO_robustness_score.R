source(file.path("scripts", "00_setup", "utils_io.R"))

config <- read_config()
tables_dir <- path_from_config(config, "tables")
ensure_dir(tables_dir)

res <- read_csv_if_exists(file.path(tables_dir, "strict_virtual_KO_repeated_seed_results.csv"))
qc <- read_csv_if_exists(file.path(tables_dir, "strict_virtual_KO_input_recheck_by_pair.csv"))

split_key <- paste(res$gene, res$celltype, sep = "||")
rows <- lapply(split(res, split_key), function(df) {
  gene <- df$gene[1]
  ct <- df$celltype[1]
  successful <- df[df$perturbation_success, , drop = FALSE]
  target_module <- switch(gene,
    "S100A9" = "inflammation",
    "CSF3R" = "inflammation",
    "VCAM1" = "vascular_activation",
    "NT5E" = "vascular_activation",
    "LTBP1" = "ECM",
    "ACSS2" = "oxidative_metabolic",
    "TBX3" = "ECM",
    "ECM"
  )
  neg_frac <- function(x) if (length(x) == 0) 0 else mean(x < 0, na.rm = TRUE)
  reversal_mat <- -as.matrix(successful[, c(
    "predicted_PPNS_delta", "predicted_ECM_delta", "predicted_inflammation_delta",
    "predicted_vascular_activation_delta", "predicted_oxidative_metabolic_delta"
  ), drop = FALSE])
  reversal_mat[!is.finite(reversal_mat)] <- 0
  reversal_mat[reversal_mat < 0] <- 0
  module_reversal <- rowSums(reversal_mat, na.rm = TRUE)
  all_top <- unlist(strsplit(paste(successful$top_downstream_genes, collapse = ";"), ";", fixed = TRUE))
  all_top <- all_top[nzchar(all_top)]
  consensus <- names(sort(table(all_top), decreasing = TRUE))[seq_len(min(20, length(unique(all_top))))]
  target_neg <- switch(target_module,
    "inflammation" = neg_frac(successful$predicted_inflammation_delta),
    "vascular_activation" = neg_frac(successful$predicted_vascular_activation_delta),
    "ECM" = neg_frac(successful$predicted_ECM_delta),
    "oxidative_metabolic" = neg_frac(successful$predicted_oxidative_metabolic_delta),
    neg_frac(successful$predicted_PPNS_delta)
  )
  robust <- if (nrow(successful) >= 4 && neg_frac(successful$predicted_PPNS_delta) >= 0.8 && target_neg >= 0.8) {
    "robust_virtual_prediction"
  } else if (nrow(successful) >= 3 && neg_frac(successful$predicted_PPNS_delta) >= 0.6) {
    "suggestive_virtual_prediction"
  } else {
    "unstable_virtual_prediction"
  }
  data.frame(
    gene = gene,
    celltype = ct,
    n_successful_seeds = nrow(successful),
    PPNS_delta_mean = mean(successful$predicted_PPNS_delta, na.rm = TRUE),
    PPNS_delta_sd = stats::sd(successful$predicted_PPNS_delta, na.rm = TRUE),
    PPNS_negative_fraction = neg_frac(successful$predicted_PPNS_delta),
    ECM_delta_mean = mean(successful$predicted_ECM_delta, na.rm = TRUE),
    ECM_negative_fraction = neg_frac(successful$predicted_ECM_delta),
    inflammation_delta_mean = mean(successful$predicted_inflammation_delta, na.rm = TRUE),
    inflammation_negative_fraction = neg_frac(successful$predicted_inflammation_delta),
    vascular_activation_delta_mean = mean(successful$predicted_vascular_activation_delta, na.rm = TRUE),
    vascular_negative_fraction = neg_frac(successful$predicted_vascular_activation_delta),
    oxidative_metabolic_delta_mean = mean(successful$predicted_oxidative_metabolic_delta, na.rm = TRUE),
    oxidative_metabolic_negative_fraction = neg_frac(successful$predicted_oxidative_metabolic_delta),
    module_reversal_score_mean = mean(module_reversal, na.rm = TRUE),
    module_reversal_score_sd = stats::sd(module_reversal, na.rm = TRUE),
    top_downstream_genes_consensus = paste(consensus, collapse = ";"),
    target_related_module = target_module,
    target_related_module_negative_fraction = target_neg,
    robustness_level = robust,
    recommended_use = ifelse(robust == "robust_virtual_prediction", "strong_computational_robustness_support",
                             ifelse(robust == "suggestive_virtual_prediction", "supplementary_computational_support", "do_not_use_as_strong_support")),
    stringsAsFactors = FALSE
  )
})
summary <- do.call(rbind, rows)

not_ready <- qc[!qc$ready_for_strict_virtual_KO, , drop = FALSE]
if (nrow(not_ready) > 0) {
  not_ready_rows <- data.frame(
    gene = not_ready$gene,
    celltype = not_ready$celltype,
    n_successful_seeds = 0,
    PPNS_delta_mean = NA_real_,
    PPNS_delta_sd = NA_real_,
    PPNS_negative_fraction = 0,
    ECM_delta_mean = NA_real_,
    ECM_negative_fraction = 0,
    inflammation_delta_mean = NA_real_,
    inflammation_negative_fraction = 0,
    vascular_activation_delta_mean = NA_real_,
    vascular_negative_fraction = 0,
    oxidative_metabolic_delta_mean = NA_real_,
    oxidative_metabolic_negative_fraction = 0,
    module_reversal_score_mean = NA_real_,
    module_reversal_score_sd = NA_real_,
    top_downstream_genes_consensus = "",
    target_related_module = "",
    target_related_module_negative_fraction = 0,
    robustness_level = "not_ready",
    recommended_use = paste0("not_ready: ", not_ready$not_ready_reason),
    stringsAsFactors = FALSE
  )
  summary <- rbind(summary, not_ready_rows)
}

summary <- summary[order(factor(summary$robustness_level, levels = c("robust_virtual_prediction", "suggestive_virtual_prediction", "unstable_virtual_prediction", "not_ready")),
                         -summary$module_reversal_score_mean, summary$gene), , drop = FALSE]
safe_write_csv(summary, file.path(tables_dir, "strict_virtual_KO_robustness_summary.csv"))

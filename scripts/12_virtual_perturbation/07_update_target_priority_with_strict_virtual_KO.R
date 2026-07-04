source(file.path("scripts", "00_setup", "utils_io.R"))

config <- read_config()
tables_dir <- path_from_config(config, "tables")
figures_dir <- file.path(path_from_config(config, "figures"), "strict_virtual_KO")
logs_dir <- path_from_config(config, "logs")
ensure_dir(tables_dir)
ensure_dir(figures_dir)
ensure_dir(logs_dir)

log_file <- file.path(logs_dir, "Step8D_strict_virtual_KO_log.txt")
if (file.exists(log_file)) file.remove(log_file)
log_step <- function(...) log_message(paste(..., collapse = ""), log_file)

prev <- read_csv_if_exists(file.path(tables_dir, "final_target_priority_with_virtual_perturbation.csv"))
rob <- read_csv_if_exists(file.path(tables_dir, "strict_virtual_KO_robustness_summary.csv"))
repeated <- read_csv_if_exists(file.path(tables_dir, "strict_virtual_KO_repeated_seed_results.csv"))
qc <- read_csv_if_exists(file.path(tables_dir, "strict_virtual_KO_input_recheck_by_pair.csv"))

score_level <- function(x) ifelse(x == "robust_virtual_prediction", 3, ifelse(x == "suggestive_virtual_prediction", 2, ifelse(x == "unstable_virtual_prediction", 1, 0)))
role <- function(level) {
  ifelse(level == "robust_virtual_prediction", "main_computational_virtual_KO_support",
         ifelse(level == "suggestive_virtual_prediction", "supplementary_virtual_KO_support",
                "not_suitable_as_virtual_KO_support"))
}

best_rows <- lapply(unique(prev$gene), function(g) {
  rr <- rob[rob$gene == g, , drop = FALSE]
  if (nrow(rr) == 0) return(NULL)
  rr$level_score <- score_level(rr$robustness_level)
  rr <- rr[order(-rr$level_score, -rr$module_reversal_score_mean, rr$celltype), , drop = FALSE]
  rr[1, , drop = FALSE]
})
best <- do.call(rbind, best_rows)
out <- merge(prev, best, by.x = "gene", by.y = "gene", all.x = TRUE)
out$strict_score <- score_level(out$robustness_level)
out$updated_priority_score_after_strict_KO <- out$updated_priority_score + out$strict_score
out <- out[order(-out$updated_priority_score_after_strict_KO, out$updated_priority_rank), , drop = FALSE]
out$updated_priority_rank_after_strict_KO <- seq_len(nrow(out))
out$updated_priority_level_after_strict_KO <- ifelse(out$updated_priority_score_after_strict_KO >= 25, "top_priority_target",
                                                     ifelse(out$updated_priority_score_after_strict_KO >= 20, "high_priority_target",
                                                            ifelse(out$updated_priority_score_after_strict_KO >= 16, "medium_priority_target", "exploratory_target")))
out$robust_gene_celltype_pair <- ifelse(!is.na(out$celltype), paste(out$gene, out$celltype, sep = "/"), "")
out$most_affected_module <- out$target_related_module
out$recommended_role_in_manuscript <- role(out$robustness_level)
out$interpretation_boundary <- "Strict virtual KO is computational robustness analysis only; no experimental knockout or knockdown was performed."

final <- data.frame(
  gene = out$gene,
  previous_priority_rank = out$previous_priority_rank,
  previous_priority_level = out$previous_priority_level,
  best_celltype = out$celltype,
  strict_virtual_KO_robustness_level = out$robustness_level,
  PPNS_delta_mean_best = out$PPNS_delta_mean,
  module_reversal_score_mean_best = out$module_reversal_score_mean,
  most_affected_module = out$most_affected_module,
  robust_gene_celltype_pair = out$robust_gene_celltype_pair,
  PPI_support = out$PPI_support,
  druggability_support = out$drug_support,
  trajectory_support = out$gene %in% c("S100A9", "VCAM1", "NT5E", "CSF3R", "LTBP1"),
  communication_support = out$gene %in% c("S100A9", "VCAM1", "NT5E", "CSF3R", "LTBP1"),
  updated_priority_rank_after_strict_KO = out$updated_priority_rank_after_strict_KO,
  updated_priority_level_after_strict_KO = out$updated_priority_level_after_strict_KO,
  recommended_role_in_manuscript = out$recommended_role_in_manuscript,
  interpretation_boundary = out$interpretation_boundary,
  stringsAsFactors = FALSE
)
safe_write_csv(final, file.path(tables_dir, "final_target_priority_with_strict_virtual_KO.csv"))

figs <- data.frame(
  figure_name = c(
    "strict_virtual_KO_PPNS_delta_seed_stability.pdf",
    "strict_virtual_KO_module_delta_heatmap.pdf",
    "strict_virtual_KO_robustness_score_barplot.pdf",
    "strict_virtual_KO_target_celltype_matrix.pdf",
    "strict_virtual_KO_final_priority_update.pdf"
  ),
  file_path = file.path(figures_dir, c(
    "strict_virtual_KO_PPNS_delta_seed_stability.pdf",
    "strict_virtual_KO_module_delta_heatmap.pdf",
    "strict_virtual_KO_robustness_score_barplot.pdf",
    "strict_virtual_KO_target_celltype_matrix.pdf",
    "strict_virtual_KO_final_priority_update.pdf"
  )),
  figure_type = c("seed stability", "module heatmap", "barplot", "matrix", "barplot"),
  generated = FALSE,
  reason = "",
  interpretation_boundary = "strict virtual KO sensitivity figure; computational robustness only, not publication figure",
  stringsAsFactors = FALSE
)

pdf(figs$file_path[1], width = 9, height = 6)
boxplot(predicted_PPNS_delta ~ paste(gene, celltype, sep = "/"), data = repeated, las = 2, col = "#80CDC1",
        ylab = "Predicted PPNS delta", main = "Strict virtual KO PPNS delta across seeds")
abline(h = 0, lty = 2)
dev.off(); figs$generated[1] <- TRUE

pdf(figs$file_path[2], width = 9, height = 6)
mat <- as.matrix(rob[rob$robustness_level != "not_ready", c("PPNS_delta_mean", "ECM_delta_mean", "inflammation_delta_mean", "vascular_activation_delta_mean")])
rownames(mat) <- paste(rob$gene[rob$robustness_level != "not_ready"], rob$celltype[rob$robustness_level != "not_ready"], sep = "/")
image(seq_len(nrow(mat)), seq_len(ncol(mat)), mat, axes = FALSE, col = colorRampPalette(c("#2C7FB8", "white", "#D95F02"))(50),
      main = "Strict virtual KO module delta means", xlab = "Pair", ylab = "Module")
axis(1, at = seq_len(nrow(mat)), labels = rownames(mat), las = 2, cex.axis = 0.55)
axis(2, at = seq_len(ncol(mat)), labels = colnames(mat), las = 2, cex.axis = 0.7)
dev.off(); figs$generated[2] <- TRUE

pdf(figs$file_path[3], width = 8, height = 6)
barplot(rob$module_reversal_score_mean, names.arg = paste(rob$gene, rob$celltype, sep = "/"), las = 2,
        col = ifelse(rob$robustness_level == "robust_virtual_prediction", "#1B9E77", "#7570B3"),
        ylab = "Module reversal score mean", main = "Strict virtual KO robustness score")
dev.off(); figs$generated[3] <- TRUE

pdf(figs$file_path[4], width = 8, height = 6)
tab <- xtabs(score_level(rob$robustness_level) ~ rob$gene + rob$celltype)
image(seq_len(nrow(tab)), seq_len(ncol(tab)), as.matrix(tab), axes = FALSE, col = c("#F1F1F1", "#FDB863", "#B2ABD2", "#1B9E77"),
      main = "Strict virtual KO target-celltype robustness matrix", xlab = "Gene", ylab = "Celltype")
axis(1, at = seq_len(nrow(tab)), labels = rownames(tab), las = 2, cex.axis = 0.7)
axis(2, at = seq_len(ncol(tab)), labels = colnames(tab), las = 2, cex.axis = 0.7)
dev.off(); figs$generated[4] <- TRUE

pdf(figs$file_path[5], width = 8, height = 6)
barplot(out$updated_priority_score_after_strict_KO, names.arg = out$gene, las = 2, col = "#4C78A8",
        ylab = "Updated priority score after strict KO", main = "Final priority after strict virtual KO")
dev.off(); figs$generated[5] <- TRUE

safe_write_csv(figs, file.path(tables_dir, "strict_virtual_KO_figure_inventory.csv"))

boundary <- data.frame(
  item = c("strict_virtual_KO_boundary", "no_experimental_KO_KD", "seed_consistency_boundary", "module_reversal_boundary", "validation_requirement"),
  statement = c(
    "Strict virtual KO is a computational robustness analysis.",
    "No experimental knockout or knockdown was performed.",
    "Repeated-seed consistency supports computational robustness, not biological validation.",
    "Predicted module reversal should be interpreted as target-prioritization evidence.",
    "Experimental validation is required."
  ),
  stringsAsFactors = FALSE
)
safe_write_csv(boundary, file.path(tables_dir, "Step8D_strict_virtual_KO_interpretation_boundary.csv"))

summary <- data.frame(
  n_candidate_targets = length(unique(qc$gene)),
  n_gene_celltype_pairs_tested = nrow(qc),
  n_pairs_ready = sum(qc$ready_for_strict_virtual_KO),
  n_pairs_successful_all_seeds = sum(rob$n_successful_seeds >= 5, na.rm = TRUE),
  n_pairs_robust_virtual_prediction = sum(rob$robustness_level == "robust_virtual_prediction", na.rm = TRUE),
  n_pairs_suggestive_virtual_prediction = sum(rob$robustness_level == "suggestive_virtual_prediction", na.rm = TRUE),
  n_pairs_unstable = sum(rob$robustness_level == "unstable_virtual_prediction", na.rm = TRUE),
  top_robust_virtual_KO_targets = paste(unique(rob$gene[rob$robustness_level == "robust_virtual_prediction"]), collapse = ";"),
  top_robust_gene_celltype_pairs = paste(rob$gene[rob$robustness_level == "robust_virtual_prediction"], rob$celltype[rob$robustness_level == "robust_virtual_prediction"], sep = "/", collapse = ";"),
  targets_removed_due_to_low_detection = paste(unique(qc$gene[grepl("target_detection_rate_lt_5pct", qc$not_ready_reason)]), collapse = ";"),
  updated_top_priority_targets = paste(final$gene[final$updated_priority_level_after_strict_KO == "top_priority_target"], collapse = ";"),
  warnings = "Strict virtual KO remains computational prediction only; repeated-seed consistency is not biological validation.",
  next_action = "Proceed to final publication figure planning with strict interpretation boundaries.",
  stringsAsFactors = FALSE
)
safe_write_csv(summary, file.path(tables_dir, "Step8D_strict_virtual_KO_summary.csv"))

log_step("Step 8D strict virtual KO summary completed.")
log_step("Robust pairs: ", summary$top_robust_gene_celltype_pairs)
log_step("Updated top targets: ", summary$updated_top_priority_targets)

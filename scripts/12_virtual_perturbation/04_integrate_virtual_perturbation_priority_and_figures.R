source(file.path("scripts", "00_setup", "utils_io.R"))

config <- read_config()
tables_dir <- path_from_config(config, "tables")
figures_dir <- file.path(path_from_config(config, "figures"), "virtual_perturbation")
logs_dir <- path_from_config(config, "logs")
ensure_dir(tables_dir)
ensure_dir(figures_dir)
ensure_dir(logs_dir)

log_file <- file.path(logs_dir, "Step8B_virtual_perturbation_log.txt")
if (file.exists(log_file)) file.remove(log_file)
log_step <- function(...) log_message(paste(..., collapse = ""), log_file)

as_bool <- function(x) tolower(trimws(as.character(x))) %in% c("true", "t", "1", "yes", "y")
num0 <- function(x) { y <- suppressWarnings(as.numeric(x)); y[is.na(y)] <- 0; y }

ranking <- read_csv_if_exists(file.path(tables_dir, "final_bulk_anchored_target_priority_ranking.csv"))
qc <- read_csv_if_exists(file.path(tables_dir, "virtual_perturbation_input_QC_by_gene_celltype.csv"))
ready_pairs <- read_csv_if_exists(file.path(tables_dir, "virtual_perturbation_ready_gene_celltype_pairs.csv"))
prediction <- read_csv_if_exists(file.path(tables_dir, "virtual_knockdown_prediction_results.csv"))
module_changes <- read_csv_if_exists(file.path(tables_dir, "virtual_knockdown_module_score_changes.csv"))

ranking$gene <- toupper(ranking$gene)
prediction$target_gene <- toupper(prediction$target_gene)
module_changes$target_gene <- toupper(module_changes$target_gene)

best_rows <- list()
for (gene in unique(ranking$gene[ranking$final_priority_level %in% c("top_priority_target", "medium_priority_target")])) {
  rows <- prediction[prediction$target_gene == gene, , drop = FALSE]
  if (nrow(rows) == 0) next
  rows$score <- num0(rows$predicted_PPNS_delta) * -1 +
    num0(rows$predicted_ECM_module_delta) * -0.5 +
    num0(rows$predicted_inflammation_module_delta) * -0.5 +
    num0(rows$predicted_vascular_remodeling_delta) * -0.5
  rows <- rows[order(-rows$score, rows$celltype), , drop = FALSE]
  best_rows[[length(best_rows) + 1]] <- rows[1, , drop = FALSE]
}
best <- if (length(best_rows) > 0) do.call(rbind, best_rows) else data.frame()

out_rows <- list()
for (i in seq_len(nrow(best))) {
  gene <- best$target_gene[i]
  base <- ranking[match(gene, ranking$gene), , drop = FALSE]
  module_vals <- c(
    PPNS = best$predicted_PPNS_delta[i],
    ECM = best$predicted_ECM_module_delta[i],
    inflammation = best$predicted_inflammation_module_delta[i],
    vascular_activation = best$predicted_vascular_remodeling_delta[i]
  )
  top_module <- names(module_vals)[which.min(module_vals)]
  reversal <- sum(pmax(0, -num0(module_vals)))
  updated_score <- num0(base$integrated_target_priority_score) + min(4, reversal * 2) + ifelse(as_bool(best$perturbation_success[i]), 1, -1)
  out_rows[[length(out_rows) + 1]] <- data.frame(
    gene = gene,
    previous_priority_rank = base$final_target_priority_rank,
    previous_priority_level = base$final_priority_level,
    best_perturbation_celltype = best$celltype[i],
    virtual_perturbation_success = as_bool(best$perturbation_success[i]),
    predicted_PPNS_delta_best = best$predicted_PPNS_delta[i],
    predicted_module_reversal_score = reversal,
    top_affected_module = top_module,
    PPI_support = suppressWarnings(as.numeric(base$PPI_degree)) > 0,
    drug_support = as_bool(base$drug_interaction_found),
    scRNA_cell_source_support = as_bool(base$scRNA_cell_source_support),
    updated_priority_score = updated_score,
    updated_priority_level = ifelse(base$final_priority_level == "top_priority_target" & updated_score >= 20,
                                    "top_priority_target",
                                    ifelse(updated_score >= 16, "medium_priority_target", "exploratory_target")),
    recommended_for_followup = updated_score >= 16 & as_bool(best$perturbation_success[i]),
    interpretation_boundary = "computational virtual perturbation prediction only; not experimental validation",
    stringsAsFactors = FALSE
  )
}
integrated <- if (length(out_rows) > 0) do.call(rbind, out_rows) else data.frame()
integrated <- integrated[order(-integrated$updated_priority_score, integrated$gene), , drop = FALSE]
integrated$updated_priority_rank <- seq_len(nrow(integrated))
integrated <- integrated[, c(setdiff(names(integrated), "updated_priority_rank"), "updated_priority_rank")]
safe_write_csv(integrated, file.path(tables_dir, "final_target_priority_with_virtual_perturbation.csv"))

boundary <- data.frame(
  item = c("virtual_perturbation_boundary", "no_experimental_KD_KO", "module_reversal_boundary", "PPI_DGIdb_boundary", "validation_requirement"),
  statement = c(
    "Virtual perturbation is computational prediction only.",
    "No experimental knockdown or knockout was performed.",
    "Predicted reversal of PPNS or disease-related modules should be interpreted as target prioritization evidence, not mechanism proof.",
    "PPI and DGIdb results are computational annotations.",
    "Any prioritized target requires experimental validation."
  ),
  stringsAsFactors = FALSE
)
safe_write_csv(boundary, file.path(tables_dir, "Step8B_virtual_perturbation_interpretation_boundary.csv"))

figure_inventory <- data.frame(
  figure_name = c(
    "virtual_perturbation_ready_targets_heatmap.pdf",
    "virtual_knockdown_PPNS_delta_barplot.pdf",
    "virtual_knockdown_module_delta_heatmap.pdf",
    "top_target_virtual_perturbation_network_summary.pdf",
    "final_target_priority_with_virtual_perturbation_barplot.pdf"
  ),
  file_path = file.path(figures_dir, c(
    "virtual_perturbation_ready_targets_heatmap.pdf",
    "virtual_knockdown_PPNS_delta_barplot.pdf",
    "virtual_knockdown_module_delta_heatmap.pdf",
    "top_target_virtual_perturbation_network_summary.pdf",
    "final_target_priority_with_virtual_perturbation_barplot.pdf"
  )),
  figure_type = c("QC heatmap", "barplot", "module heatmap", "network summary", "barplot"),
  generated = FALSE,
  reason = "",
  interpretation_boundary = "exploratory computational virtual perturbation figure; not a publication figure",
  stringsAsFactors = FALSE
)

make_pdf <- function(path, expr) {
  grDevices::pdf(path, width = 9, height = 6)
  on.exit(grDevices::dev.off(), add = TRUE)
  force(expr)
}

make_pdf(figure_inventory$file_path[1], {
  tab <- xtabs(as.integer(qc$ready_for_virtual_perturbation) ~ qc$gene + qc$celltype)
  graphics::image(seq_len(nrow(tab)), seq_len(ncol(tab)), as.matrix(tab), axes = FALSE, col = c("#F1F1F1", "#2C7FB8"),
                  xlab = "Gene", ylab = "Celltype", main = "Virtual perturbation ready gene-celltype pairs")
  graphics::axis(1, at = seq_len(nrow(tab)), labels = rownames(tab), las = 2, cex.axis = 0.7)
  graphics::axis(2, at = seq_len(ncol(tab)), labels = colnames(tab), las = 2, cex.axis = 0.7)
})
figure_inventory$generated[1] <- TRUE

make_pdf(figure_inventory$file_path[2], {
  ord <- order(prediction$predicted_PPNS_delta, na.last = TRUE)
  vals <- prediction$predicted_PPNS_delta[ord]
  labs <- paste(prediction$target_gene[ord], prediction$celltype[ord], sep = " / ")
  graphics::par(mar = c(10, 5, 3, 1))
  graphics::barplot(vals, names.arg = labs, las = 2, col = ifelse(vals < 0, "#2C7FB8", "#D95F02"),
                    ylab = "Predicted PPNS delta", main = "Computational virtual knockdown PPNS delta")
})
figure_inventory$generated[2] <- TRUE

make_pdf(figure_inventory$file_path[3], {
  mat <- as.matrix(module_changes[, c("PPNS_delta", "ECM_delta", "inflammation_delta", "vascular_activation_delta", "oxidative_metabolic_delta")])
  rownames(mat) <- paste(module_changes$target_gene, module_changes$celltype, sep = " / ")
  graphics::image(seq_len(nrow(mat)), seq_len(ncol(mat)), mat, axes = FALSE, col = grDevices::colorRampPalette(c("#2C7FB8", "white", "#D95F02"))(50),
                  xlab = "Pair", ylab = "Module", main = "Predicted module delta heatmap")
  graphics::axis(1, at = seq_len(nrow(mat)), labels = rownames(mat), las = 2, cex.axis = 0.45)
  graphics::axis(2, at = seq_len(ncol(mat)), labels = colnames(mat), las = 2, cex.axis = 0.7)
})
figure_inventory$generated[3] <- TRUE

downstream_path <- file.path(tables_dir, "virtual_knockdown_downstream_genes.csv")
if (file.exists(downstream_path) && nrow(integrated) > 0) {
  downstream <- utils::read.csv(downstream_path, stringsAsFactors = FALSE, check.names = FALSE)
  top_gene <- integrated$gene[1]
  ds <- head(downstream[downstream$target_gene == top_gene, ], 20)
  make_pdf(figure_inventory$file_path[4], {
    graphics::plot.new()
    graphics::text(0.05, 0.95, paste("Top target:", top_gene), adj = 0, cex = 1.2)
    graphics::text(0.05, 0.85, "Predicted downstream affected genes:", adj = 0)
    graphics::text(0.05, 0.78, paste(ds$downstream_gene, collapse = ", "), adj = 0, cex = 0.75)
  })
  figure_inventory$generated[4] <- TRUE
} else {
  figure_inventory$reason[4] <- "downstream_gene_table_missing_or_empty"
}

make_pdf(figure_inventory$file_path[5], {
  graphics::par(mar = c(8, 5, 3, 1))
  graphics::barplot(integrated$updated_priority_score, names.arg = integrated$gene, las = 2, col = "#4C78A8",
                    ylab = "Updated priority score", main = "Final target priority with virtual perturbation")
})
figure_inventory$generated[5] <- TRUE
safe_write_csv(figure_inventory, file.path(tables_dir, "virtual_perturbation_figure_inventory.csv"))

best_celltype <- paste(paste(integrated$gene, integrated$best_perturbation_celltype, sep = ":"), collapse = ";")
summary <- data.frame(
  n_candidate_targets = length(unique(qc$gene)),
  n_ready_gene_celltype_pairs = nrow(ready_pairs),
  n_successful_virtual_perturbations = sum(as_bool(prediction$perturbation_success)),
  n_failed_virtual_perturbations = sum(!as_bool(prediction$perturbation_success)),
  top_targets_by_predicted_PPNS_reduction = paste(head(integrated$gene[order(integrated$predicted_PPNS_delta_best)], 10), collapse = ";"),
  top_targets_by_module_reversal = paste(head(integrated$gene[order(-integrated$predicted_module_reversal_score)], 10), collapse = ";"),
  targets_not_suitable_due_to_low_expression = paste(unique(qc$gene[grepl("target_detection_rate_lt_5pct|target_mean_expression", qc$not_ready_reason)]), collapse = ";"),
  best_celltype_for_each_target = best_celltype,
  updated_top_priority_targets = paste(integrated$gene[integrated$updated_priority_level == "top_priority_target"], collapse = ";"),
  warnings = "All results are computational virtual perturbation predictions; fallback network method may be used where scTenifoldKnk is not applicable.",
  next_action = "Proceed to final results organization after reviewing interpretation boundaries.",
  stringsAsFactors = FALSE
)
safe_write_csv(summary, file.path(tables_dir, "Step8B_virtual_perturbation_summary.csv"))

log_step("Step 8B integration and exploratory figures completed.")
log_step("Updated top priority targets: ", summary$updated_top_priority_targets)
log_step("Figures generated: ", sum(figure_inventory$generated))

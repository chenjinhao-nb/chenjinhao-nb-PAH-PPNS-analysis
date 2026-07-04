args <- commandArgs(trailingOnly = TRUE)
stage <- "help"
if (length(args) >= 2 && args[1] == "--stage") stage <- args[2]
if (length(args) == 1 && grepl("^--stage=", args[1])) stage <- sub("^--stage=", "", args[1])

run_script <- function(path) {
  if (!file.exists(path)) stop("Missing script: ", path, call. = FALSE)
  message("\n>>> Running ", path)
  status <- system2(file.path(R.home("bin"), "Rscript"), path)
  if (!identical(status, 0L)) stop("Script failed: ", path, call. = FALSE)
}

stages <- list(
  environment = c(
    "scripts/00_setup/00_create_directories.R",
    "scripts/15_run_pipeline/00_check_environment.R"
  ),
  dataset = c(
    "scripts/00_setup/00_create_directories.R",
    "scripts/01_dataset_search_and_metadata/01_build_dataset_inventory.R",
    "scripts/01_dataset_search_and_metadata/02_validate_human_only.R",
    "scripts/01_dataset_search_and_metadata/03_export_dataset_summary.R"
  ),
  bulk_ppns = c(
    "scripts/15_run_pipeline/01_run_bulk_to_PPNS.R",
    "scripts/15_run_pipeline/04b_review_PPNS_signature_QC.R"
  ),
  scrna = c(
    "scripts/15_run_pipeline/02_run_scRNA_to_trajectory.R"
  ),
  trajectory = c(
    "scripts/07_trajectory/00_exploratory_trajectory_input_QC.R",
    "scripts/07_trajectory/04_exploratory_major_celltype_trajectory.R"
  ),
  communication = c(
    "scripts/09_cell_communication/00_exploratory_communication_input_QC.R",
    "scripts/09_cell_communication/02_exploratory_major_celltype_communication.R",
    "scripts/09_cell_communication/03_exploratory_communication_robustness_check.R"
  ),
  ppi_drug = c(
    "scripts/11_PPI_drug_prediction/01_prepare_PPI_input_genes.R",
    "scripts/11_PPI_drug_prediction/02_STRINGdb_PPI.R",
    "scripts/11_PPI_drug_prediction/03_PPI_hub_ranking.R",
    "scripts/11_PPI_drug_prediction/04_drug_prediction_DGIdb_CMap.R",
    "scripts/11_PPI_drug_prediction/05_PPI_drug_summary_report.R"
  ),
  virtual_ko = c(
    "scripts/12_virtual_perturbation/00_prepare_virtual_perturbation_inputs_after_priority.R",
    "scripts/12_virtual_perturbation/04_strict_virtual_KO_input_recheck.R",
    "scripts/12_virtual_perturbation/05_strict_virtual_KO_repeated_seed.R",
    "scripts/12_virtual_perturbation/06_strict_virtual_KO_robustness_score.R",
    "scripts/12_virtual_perturbation/07_update_target_priority_with_strict_virtual_KO.R"
  ),
  figures = c(
    "scripts/15_run_pipeline/08_step9C_panel_table_completion.R",
    "scripts/15_run_pipeline/09_redraw_virtual_KO_and_communication_figures.R",
    "scripts/15_run_pipeline/10_build_all_figures_article_logic_index.R",
    "scripts/15_run_pipeline/11_redraw_readable_PPI_figures.R",
    "scripts/15_run_pipeline/12_build_deduplicated_figure_index_with_meanings.R",
    "scripts/15_run_pipeline/13_redraw_wgcna_module_trait_heatmap.R",
    "scripts/15_run_pipeline/14_redraw_gsva_heatmap_readable.R",
    "scripts/15_run_pipeline/15_redraw_xgboost_shap_without_intercept.R",
    "scripts/15_run_pipeline/19_reorganize_strict_virtual_KO_figure6_panels.R",
    "scripts/15_run_pipeline/20_build_virtual_KO_composable_panels_no_letters.R",
    "scripts/15_run_pipeline/21_redraw_figure5B_5E_druggability_classes.R",
    "scripts/15_run_pipeline/22_draw_figure5B2_dgidb_drug_target_links.R",
    "scripts/15_run_pipeline/23_add_figure2_original_output_previews.R",
    "scripts/15_run_pipeline/25_draw_reference_style_pseudotime_trajectory.R",
    "scripts/15_run_pipeline/26_draw_fibroblast_reference_style_pseudotime_trajectory.R"
  )
)

if (stage == "all") {
  order <- c("environment", "dataset", "bulk_ppns", "scrna", "trajectory", "communication", "ppi_drug", "virtual_ko", "figures")
  for (s in order) for (script in stages[[s]]) run_script(script)
} else if (stage %in% names(stages)) {
  for (script in stages[[stage]]) run_script(script)
} else {
  cat("Usage: Rscript scripts/run_main_workflow.R --stage <stage>\n\n")
  cat("Stages:\n")
  cat(paste0("  - ", c(names(stages), "all"), collapse = "\n"), "\n")
  quit(status = ifelse(stage == "help", 0, 1))
}

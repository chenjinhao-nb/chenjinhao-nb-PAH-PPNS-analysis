source(file.path("scripts", "00_setup", "utils_io.R"))
config <- read_config(); log_file <- file.path(path_from_config(config, "logs"), "run_scRNA_to_trajectory_log.txt")
scripts <- c(
  sprintf("scripts/05_scRNA_processing/%02d_%s", 1:8, c("download_or_import_scRNA.R", "create_Seurat_objects.R", "scRNA_QC_doublet_removal.R", "scRNA_integration_Harmony.R", "scRNA_annotation.R", "scRNA_cell_proportion.R", "calculate_PPNS_scRNA.R", "scRNA_summary_report.R")),
  sprintf("scripts/06_scRNA_subcluster_pathological_cells/%02d_%s", 1:7, c("subcluster_endothelial_cells.R", "subcluster_smooth_muscle_cells.R", "subcluster_fibroblasts.R", "subcluster_monocyte_macrophages.R", "module_scores_all_key_cells.R", "DEG_GSEA_by_subtype.R", "pathological_cell_summary_report.R")),
  sprintf("scripts/07_trajectory/%02d_%s", 1:7, c("monocle3_endothelial_trajectory.R", "monocle3_SMC_trajectory.R", "monocle3_macrophage_trajectory.R", "slingshot_validation.R", "pseudotime_score_dynamics.R", "trajectory_gene_dynamics.R", "trajectory_summary_report.R"))
)
for (script in scripts) {
  if (!file.exists(script)) { log_message(paste("WARNING: missing script:", script), log_file); next }
  log_message(paste("Running:", script), log_file)
  tryCatch(source(script), error = function(e) log_message(paste("WARNING: failed:", script, e$message), log_file))
}
save_session_info(config, "run_scRNA_to_trajectory")

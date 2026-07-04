source(file.path("scripts", "00_setup", "utils_io.R"))
source(file.path("scripts", "00_setup", "utils_virtual_perturbation.R"))
source(file.path("scripts", "00_setup", "utils_scTenifoldKnk.R"))

config <- load_virtual_config()
log_file <- vp_path(config, "log_dir", "scTenifoldKnk_input_preparation_log.txt")
targets <- if (file.exists(vp_path(config, "output_table_dir", "virtual_KO_selected_targets.csv"))) read_csv_if_exists(vp_path(config, "output_table_dir", "virtual_KO_selected_targets.csv")) else data.frame(gene = character())
obj_path <- file.path(project_root(), config$virtual_perturbation$input_objects$main_scRNA)
out_dir <- vp_path(config, "output_object_dir", "scTenifoldKnk_inputs")
ensure_dir(out_dir)
summary_rows <- list()
if (!file.exists(obj_path) || !requireNamespace("Seurat", quietly = TRUE)) {
  log_message("WARNING: main Seurat object or Seurat package unavailable; scTenifoldKnk input templates generated.", log_file)
  for (g in targets$gene) summary_rows[[g]] <- make_sctenifold_input_template(g, FALSE, "Seurat object unavailable")
} else {
  obj <- readRDS(obj_path)
  expr <- Seurat::GetAssayData(obj, slot = "data")
  for (g in targets$gene) {
    expressed <- g %in% rownames(expr)
    path <- file.path(out_dir, paste0(sanitize_filename(g), "_scTenifoldKnk_input.rds"))
    if (expressed && ncol(expr) >= config$virtual_perturbation$min_cells_per_analysis) safe_write_rds(list(target = g, expression = expr, metadata = obj@meta.data), path)
    summary_rows[[g]] <- data.frame(target_gene = g, expressed_in_matrix = expressed, input_object_path = ifelse(expressed, path, ""), notes = ifelse(expressed, "Prepared input object.", "Target not expressed or insufficient cells."))
  }
}
summary <- if (length(summary_rows) == 0) data.frame(target_gene = character(), expressed_in_matrix = logical(), input_object_path = character(), notes = character()) else do.call(rbind, summary_rows)
safe_write_csv(summary, vp_path(config, "output_table_dir", "scTenifoldKnk_input_summary.csv"))
save_virtual_log(config, "scTenifoldKnk_input_preparation_log.txt", c("scTenifoldKnk input preparation", paste("timestamp:", Sys.time()), paste("targets:", nrow(summary))))

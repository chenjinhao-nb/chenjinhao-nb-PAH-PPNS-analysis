source(file.path("scripts", "00_setup", "utils_io.R"))
source(file.path("scripts", "00_setup", "utils_virtual_perturbation.R"))
source(file.path("scripts", "00_setup", "utils_scTenifoldKnk.R"))

config <- load_virtual_config()
log_file <- vp_path(config, "log_dir", "scTenifoldKnk_targets_log.txt")
inputs <- if (file.exists(vp_path(config, "output_table_dir", "scTenifoldKnk_input_summary.csv"))) read_csv_if_exists(vp_path(config, "output_table_dir", "scTenifoldKnk_input_summary.csv")) else data.frame()
result_dir <- vp_path(config, "output_object_dir", "scTenifoldKnk_results")
ensure_dir(result_dir)
available <- check_scTenifoldKnk_available(log_file)
rows <- list()
for (i in seq_len(nrow(inputs))) {
  target <- inputs$target_gene[i]
  if (!available || !nzchar(inputs$input_object_path[i])) {
    rows[[target]] <- data.frame(target_gene = target, virtual_KO_available = FALSE, effect_size = NA_real_, adjusted_p = NA_real_, notes = "Template only; scTenifoldKnk package or input object unavailable.")
  } else {
    rows[[target]] <- data.frame(target_gene = target, virtual_KO_available = TRUE, effect_size = NA_real_, adjusted_p = NA_real_, notes = "Run scTenifoldKnk locally for target-specific network perturbation.")
  }
}
out <- if (length(rows) == 0) data.frame(target_gene = character(), virtual_KO_available = logical(), effect_size = numeric(), adjusted_p = numeric(), notes = character()) else do.call(rbind, rows)
safe_write_csv(out, vp_path(config, "output_table_dir", "scTenifoldKnk_results_all.csv"))
safe_write_csv(out, vp_path(config, "output_table_dir", "scTenifoldKnk_target_effect_summary.csv"))
save_virtual_log(config, "scTenifoldKnk_targets_log.txt", c("scTenifoldKnk target run", paste("timestamp:", Sys.time()), paste("scTenifoldKnk_available:", available), "Virtual knockout is computational perturbation only."))

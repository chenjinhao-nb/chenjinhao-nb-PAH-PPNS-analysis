source(file.path("scripts", "00_setup", "utils_io.R"))
source(file.path("scripts", "00_setup", "utils_virtual_perturbation.R"))

config <- load_virtual_config()
read_opt <- function(name) { path <- vp_path(config, "output_table_dir", name); if (file.exists(path)) read_csv_if_exists(path) else data.frame() }
targets <- read_opt("virtual_KO_selected_targets.csv")
rank <- read_opt("virtual_KO_reversibility_rank.csv")
summary <- data.frame(selected_targets = nrow(targets), ranked_targets = nrow(rank), interpretation = "Virtual perturbation is computational evidence only.")
reversible <- if (nrow(rank) > 0) rank else data.frame(target_gene = character(), reversibility_score = numeric())
safe_write_csv(summary, vp_path(config, "output_table_dir", "virtual_perturbation_summary.csv"))
safe_write_csv(reversible, vp_path(config, "output_table_dir", "virtual_reversible_targets.csv"))
save_virtual_log(config, "virtual_perturbation_summary_report.txt", c("virtual perturbation summary", paste("timestamp:", Sys.time()), capture.output(print(summary))))

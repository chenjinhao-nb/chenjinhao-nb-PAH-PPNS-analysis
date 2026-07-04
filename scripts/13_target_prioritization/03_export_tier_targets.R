source(file.path("scripts", "00_setup", "utils_io.R"))
source(file.path("scripts", "00_setup", "utils_target_prioritization.R"))

config <- load_target_config()
score <- read_csv_if_exists(tp_path(config, "output_table_dir", "final_target_priority_score.csv"))
safe_write_csv(score[score$tier == "Tier1", , drop = FALSE], tp_path(config, "output_table_dir", "Tier1_reversible_targets.csv"))
safe_write_csv(score[score$tier == "Tier2", , drop = FALSE], tp_path(config, "output_table_dir", "Tier2_candidate_targets.csv"))
safe_write_csv(score[score$tier == "Tier3", , drop = FALSE], tp_path(config, "output_table_dir", "Tier3_association_targets.csv"))
save_target_log(config, "target_tier_export_log.txt", c("target tier export", paste("timestamp:", Sys.time()), paste("Tier1:", sum(score$tier == "Tier1")), paste("Tier2:", sum(score$tier == "Tier2")), paste("Tier3:", sum(score$tier == "Tier3"))))

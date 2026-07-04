source(file.path("scripts", "00_setup", "utils_io.R"))
source(file.path("scripts", "00_setup", "utils_target_prioritization.R"))

config <- load_target_config()
score <- if (file.exists(tp_path(config, "output_table_dir", "final_target_priority_score.csv"))) read_csv_if_exists(tp_path(config, "output_table_dir", "final_target_priority_score.csv")) else data.frame(tier = character())
summary <- data.frame(total_targets = nrow(score), Tier1 = sum(score$tier == "Tier1"), Tier2 = sum(score$tier == "Tier2"), Tier3 = sum(score$tier == "Tier3"), interpretation = "Final targets are computationally prioritized reversible niche hypotheses.")
safe_write_csv(summary, tp_path(config, "output_table_dir", "target_prioritization_summary.csv"))
save_target_log(config, "target_prioritization_summary_report.txt", c("target prioritization summary", paste("timestamp:", Sys.time()), capture.output(print(summary))))

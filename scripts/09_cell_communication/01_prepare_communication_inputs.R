source(file.path("scripts", "00_setup", "utils_io.R"))
source(file.path("scripts", "00_setup", "utils_communication.R"))

config <- read_config()
set.seed(config$communication$seed)
require_package("Seurat")
require_package("ggplot2")

log_file <- file.path(path_from_config(config, "logs"), "communication_input_preparation_log.txt")
objects <- load_communication_objects(config)
main <- if ("main_scRNA" %in% names(objects)) objects$main_scRNA else if ("annotated_scRNA" %in% names(objects)) objects$annotated_scRNA else NULL
if (is.null(main)) stop("Missing communication input: scRNA_PPNS_scored_seurat.rds or scRNA_annotated_seurat.rds.", call. = FALSE)

merged <- merge_pathological_subtypes_into_main_object(main, objects, config)
main <- merged$object
main <- filter_small_communication_groups(main, config, log_file)
split <- create_control_and_PAH_objects(main, config)
main <- split$main
control <- split$control
pah <- split$pah

counts <- summarize_cells_for_communication(main)
summary <- data.frame(
  total_cells = ncol(main),
  control_cells = ncol(control),
  PAH_cells = ncol(pah),
  communication_labels = length(unique(main$communication_label)),
  control_samples = length(unique(control$sample_id)),
  PAH_samples = length(unique(pah$sample_id))
)
if (summary$control_samples < config$communication$min_samples_per_group_for_stat || summary$PAH_samples < config$communication$min_samples_per_group_for_stat) {
  log_message("WARNING: insufficient samples for formal communication statistics; descriptive analysis only.", log_file)
}

safe_write_rds(main, file.path(path_from_config(config, "objects"), "communication_main_seurat.rds"))
safe_write_rds(control, file.path(path_from_config(config, "objects"), "communication_control_seurat.rds"))
safe_write_rds(pah, file.path(path_from_config(config, "objects"), "communication_PAH_seurat.rds"))
safe_write_csv(counts, file.path(path_from_config(config, "tables"), "communication_cell_counts.csv"))
safe_write_csv(merged$mapping, file.path(path_from_config(config, "tables"), "communication_label_mapping.csv"))
safe_write_csv(summary, file.path(path_from_config(config, "tables"), "communication_input_summary.csv"))

p <- ggplot2::ggplot(counts, ggplot2::aes(reorder(communication_label, cell_count), cell_count, fill = group)) +
  ggplot2::geom_col(position = "dodge") +
  ggplot2::coord_flip() +
  ggplot2::labs(title = "Communication cell counts", x = "Communication label", y = "Cells") +
  theme_publication()
save_ggplot(p, file.path(path_from_config(config, "figures"), "communication_cell_counts_barplot.pdf"), width = 9, height = 7)

save_communication_log(config, "communication_input_preparation_log.txt", c("communication input preparation", paste("timestamp:", Sys.time()), paste("cells:", ncol(main)), paste("labels:", summary$communication_labels)))

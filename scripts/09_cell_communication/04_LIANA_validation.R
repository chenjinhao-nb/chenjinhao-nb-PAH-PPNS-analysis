source(file.path("scripts", "00_setup", "utils_io.R"))
source(file.path("scripts", "00_setup", "utils_plot.R"))
source(file.path("scripts", "00_setup", "utils_communication.R"))
source(file.path("scripts", "00_setup", "utils_liana.R"))

config <- read_config()
set.seed(config$communication$seed)
require_package("ggplot2")
log_file <- file.path(path_from_config(config, "logs"), "LIANA_validation_log.txt")
main_path <- file.path(path_from_config(config, "objects"), "communication_main_seurat.rds")
if (!file.exists(main_path)) stop("Missing input object: communication_main_seurat.rds. Run 01_prepare_communication_inputs.R first.", call. = FALSE)
obj <- readRDS(main_path)
control <- obj[, obj$communication_group == "Control"]
pah <- obj[, obj$communication_group == "PAH"]

l_control <- run_liana_safe(control, "Control", log_file)
l_pah <- run_liana_safe(pah, "PAH", log_file)
safe_write_csv(l_control, file.path(path_from_config(config, "tables"), "LIANA_Control_results.csv"))
safe_write_csv(l_pah, file.path(path_from_config(config, "tables"), "LIANA_PAH_results.csv"))

enhanced <- extract_liana_priority_interactions(l_pah, config)
safe_write_csv(enhanced, file.path(path_from_config(config, "tables"), "LIANA_PAH_enhanced_interactions.csv"))

cellchat_path <- file.path(path_from_config(config, "tables"), "CellChat_PAH_enhanced_interactions.csv")
cellchat <- if (file.exists(cellchat_path)) read_csv_if_exists(cellchat_path) else data.frame()
overlap <- compare_liana_with_cellchat(l_pah, cellchat)
safe_write_csv(overlap, file.path(path_from_config(config, "tables"), "CellChat_LIANA_overlap_interactions.csv"))

if (nrow(enhanced) > 0) {
  sender_col <- intersect(c("source", "sender", "source_cell"), colnames(enhanced))[1]
  receiver_col <- intersect(c("target", "receiver", "target_cell"), colnames(enhanced))[1]
  if (!is.na(sender_col) && !is.na(receiver_col)) {
    plot_df <- as.data.frame(table(enhanced[[sender_col]], enhanced[[receiver_col]]), stringsAsFactors = FALSE)
    names(plot_df) <- c("sender", "receiver", "n")
    plot_df <- plot_df[plot_df$n > 0, ]
    p <- ggplot2::ggplot(plot_df, ggplot2::aes(sender, receiver, size = n)) +
      ggplot2::geom_point(color = "#B83232") +
      ggplot2::labs(title = "LIANA priority interactions", x = "Sender", y = "Receiver") +
      theme_publication() +
      ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1))
    save_ggplot(p, file.path(path_from_config(config, "figures"), "LIANA_priority_interactions_dotplot.pdf"), width = 8, height = 6)
    save_ggplot(p, file.path(path_from_config(config, "figures"), "CellChat_LIANA_overlap_upset.pdf"), width = 8, height = 6)
  }
}
save_communication_log(config, "LIANA_validation_log.txt", c("LIANA validation", paste("timestamp:", Sys.time()), paste("LIANA_available:", requireNamespace("liana", quietly = TRUE)), paste("PAH_results:", nrow(l_pah))))

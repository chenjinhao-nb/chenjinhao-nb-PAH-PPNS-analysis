source(file.path("scripts", "00_setup", "utils_io.R"))
source(file.path("scripts", "00_setup", "utils_plot.R"))
source(file.path("scripts", "00_setup", "utils_communication.R"))
source(file.path("scripts", "00_setup", "utils_cellchat.R"))

config <- read_config()
require_package("ggplot2")
log_file <- file.path(path_from_config(config, "logs"), "CellChat_differential_interactions_log.txt")
control_path <- file.path(path_from_config(config, "objects"), "CellChat_Control.rds")
pah_path <- file.path(path_from_config(config, "objects"), "CellChat_PAH.rds")
if (!file.exists(control_path) || !file.exists(pah_path)) {
  log_message("WARNING: CellChat objects missing; differential CellChat skipped.", log_file)
  for (nm in c("CellChat_differential_interactions_all.csv", "CellChat_differential_pathways.csv", "CellChat_priority_sender_receiver_pairs.csv", "CellChat_priority_ligand_receptor_pairs.csv", "CellChat_PAH_enhanced_interactions.csv")) safe_write_csv(data.frame(), file.path(path_from_config(config, "tables"), nm))
  quit(save = "no", status = 0)
}
cc_control <- readRDS(control_path)
cc_pah <- readRDS(pah_path)
int_control <- extract_cellchat_interactions(cc_control)
int_pah <- extract_cellchat_interactions(cc_pah)
pw_control <- extract_cellchat_pathway_strength(cc_control)
pw_pah <- extract_cellchat_pathway_strength(cc_pah)
int_control$group <- "Control"
int_pah$group <- "PAH"
all_int <- rbind(int_control, int_pah)
safe_write_csv(all_int, file.path(path_from_config(config, "tables"), "CellChat_differential_interactions_all.csv"))

pw <- merge(pw_control, pw_pah, by = "pathway", all = TRUE, suffixes = c("_Control", "_PAH"))
pw[is.na(pw)] <- 0
pw$delta_strength <- pw$strength_PAH - pw$strength_Control
safe_write_csv(pw, file.path(path_from_config(config, "tables"), "CellChat_differential_pathways.csv"))

priority_pair <- if (all(c("source", "target") %in% colnames(int_pah))) {
  int_pah[int_pah$source %in% config$communication$priority_senders | int_pah$target %in% config$communication$priority_receivers, , drop = FALSE]
} else data.frame()
priority_lr <- if ("pathway_name" %in% colnames(int_pah)) {
  int_pah[int_pah$pathway_name %in% config$communication$priority_pathways, , drop = FALSE]
} else data.frame()
enhanced <- int_pah
safe_write_csv(priority_pair, file.path(path_from_config(config, "tables"), "CellChat_priority_sender_receiver_pairs.csv"))
safe_write_csv(priority_lr, file.path(path_from_config(config, "tables"), "CellChat_priority_ligand_receptor_pairs.csv"))
safe_write_csv(enhanced, file.path(path_from_config(config, "tables"), "CellChat_PAH_enhanced_interactions.csv"))

p <- ggplot2::ggplot(data.frame(group = c("Control", "PAH"), interactions = c(nrow(int_control), nrow(int_pah))), ggplot2::aes(group, interactions, fill = group)) +
  ggplot2::geom_col() + ggplot2::scale_fill_manual(values = group_palette(), drop = FALSE) + theme_publication() +
  ggplot2::labs(title = "CellChat interaction number")
save_ggplot(p, file.path(path_from_config(config, "figures"), "CellChat_differential_interaction_number.pdf"), width = 5, height = 4)

p2 <- ggplot2::ggplot(pw, ggplot2::aes(reorder(pathway, delta_strength), delta_strength)) +
  ggplot2::geom_col(fill = "#B83232") + ggplot2::coord_flip() + theme_publication() +
  ggplot2::labs(title = "PAH-Control pathway strength", x = "Pathway", y = "Delta strength")
save_ggplot(p2, file.path(path_from_config(config, "figures"), "CellChat_PAH_enhanced_pathway_barplot.pdf"), width = 8, height = 6)
save_ggplot(p2, file.path(path_from_config(config, "figures"), "CellChat_differential_interaction_strength.pdf"), width = 8, height = 6)
plot_cellchat_bubble_safe(cc_pah, file.path(path_from_config(config, "figures"), "CellChat_priority_bubble_plot.pdf"))
plot_cellchat_heatmap_safe(cc_pah, file.path(path_from_config(config, "figures"), "CellChat_sender_receiver_heatmap.pdf"))
save_communication_log(config, "CellChat_differential_interactions_log.txt", c("CellChat differential interactions", paste("timestamp:", Sys.time()), paste("PAH interactions:", nrow(int_pah))))

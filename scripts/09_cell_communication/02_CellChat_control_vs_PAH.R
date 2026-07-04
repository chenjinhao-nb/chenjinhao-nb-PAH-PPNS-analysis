source(file.path("scripts", "00_setup", "utils_io.R"))
source(file.path("scripts", "00_setup", "utils_communication.R"))
source(file.path("scripts", "00_setup", "utils_cellchat.R"))

config <- read_config()
set.seed(config$communication$seed)
log_file <- file.path(path_from_config(config, "logs"), "CellChat_control_vs_PAH_log.txt")
control_path <- file.path(path_from_config(config, "objects"), "communication_control_seurat.rds")
pah_path <- file.path(path_from_config(config, "objects"), "communication_PAH_seurat.rds")
if (!file.exists(control_path) || !file.exists(pah_path)) stop("Missing communication Control/PAH Seurat objects. Run 01_prepare_communication_inputs.R first.", call. = FALSE)
control <- readRDS(control_path)
pah <- readRDS(pah_path)

cc_control <- run_cellchat_safe(control, config, "Control", log_file)
cc_pah <- run_cellchat_safe(pah, config, "PAH", log_file)
if (!is.null(cc_control)) safe_write_rds(cc_control, file.path(path_from_config(config, "objects"), "CellChat_Control.rds"))
if (!is.null(cc_pah)) safe_write_rds(cc_pah, file.path(path_from_config(config, "objects"), "CellChat_PAH.rds"))

int_control <- extract_cellchat_interactions(cc_control)
int_pah <- extract_cellchat_interactions(cc_pah)
pw_control <- extract_cellchat_pathway_strength(cc_control)
pw_pah <- extract_cellchat_pathway_strength(cc_pah)
safe_write_csv(int_control, file.path(path_from_config(config, "tables"), "CellChat_Control_interactions.csv"))
safe_write_csv(int_pah, file.path(path_from_config(config, "tables"), "CellChat_PAH_interactions.csv"))
safe_write_csv(pw_control, file.path(path_from_config(config, "tables"), "CellChat_Control_pathway_strength.csv"))
safe_write_csv(pw_pah, file.path(path_from_config(config, "tables"), "CellChat_PAH_pathway_strength.csv"))

priority_control <- if (nrow(pw_control) > 0 && "pathway" %in% names(pw_control)) pw_control[pw_control$pathway %in% config$communication$priority_pathways, , drop = FALSE] else data.frame()
priority_pah <- if (nrow(pw_pah) > 0 && "pathway" %in% names(pw_pah)) pw_pah[pw_pah$pathway %in% config$communication$priority_pathways, , drop = FALSE] else data.frame()
add_group <- function(df, group) {
  if (nrow(df) == 0) return(data.frame())
  data.frame(group = group, df, check.names = FALSE)
}
priority_rows <- list(add_group(priority_control, "Control"), add_group(priority_pah, "PAH"))
priority_rows <- priority_rows[vapply(priority_rows, nrow, integer(1)) > 0]
priority <- if (length(priority_rows) == 0) data.frame(group = character(), pathway = character(), strength = numeric()) else do.call(rbind, priority_rows)
safe_write_csv(priority, file.path(path_from_config(config, "tables"), "CellChat_priority_pathway_summary.csv"))

plot_cellchat_overall_network(cc_control, file.path(path_from_config(config, "figures"), "CellChat_Control_overall_network.pdf"))
plot_cellchat_overall_network(cc_pah, file.path(path_from_config(config, "figures"), "CellChat_PAH_overall_network.pdf"))
plot_cellchat_heatmap_safe(cc_control, file.path(path_from_config(config, "figures"), "CellChat_Control_pathway_heatmap.pdf"))
plot_cellchat_heatmap_safe(cc_pah, file.path(path_from_config(config, "figures"), "CellChat_PAH_pathway_heatmap.pdf"))

save_communication_log(config, "CellChat_control_vs_PAH_log.txt", c("CellChat Control vs PAH", paste("timestamp:", Sys.time()), paste("CellChat_Control_available:", !is.null(cc_control)), paste("CellChat_PAH_available:", !is.null(cc_pah))))

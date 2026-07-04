source(file.path("scripts", "00_setup", "utils_io.R"))

config <- read_config()
read_optional <- function(name) {
  path <- file.path(path_from_config(config, "tables"), name)
  if (file.exists(path)) read_csv_if_exists(path) else data.frame()
}
counts <- read_optional("communication_cell_counts.csv")
pw <- read_optional("CellChat_differential_pathways.csv")
cc <- read_optional("CellChat_PAH_enhanced_interactions.csv")
liana <- read_optional("LIANA_PAH_enhanced_interactions.csv")
nn <- read_optional("NicheNet_ligand_activity_all_pairs.csv")
candidates <- read_optional("communication_candidate_targets.csv")

safe_top <- function(x, n = 10) {
  x <- unique(as.character(x[!is.na(x) & nzchar(as.character(x))]))
  paste(head(x, n), collapse = ";")
}
top_pathways <- if (nrow(pw) > 0 && all(c("pathway", "delta_strength") %in% names(pw))) paste(head(pw$pathway[order(-pw$delta_strength)], 10), collapse = ";") else ""
top_senders <- if (nrow(cc) > 0 && "source" %in% names(cc)) paste(names(sort(table(cc$source), decreasing = TRUE))[1:min(10, length(unique(cc$source)))], collapse = ";") else ""
top_receivers <- if (nrow(cc) > 0 && "target" %in% names(cc)) paste(names(sort(table(cc$target), decreasing = TRUE))[1:min(10, length(unique(cc$target)))], collapse = ";") else ""
top_ligands <- if (nrow(candidates) > 0 && all(c("gene", "role") %in% names(candidates))) safe_top(candidates$gene[grepl("ligand", candidates$role, ignore.case = TRUE)]) else ""
top_receptors <- if (nrow(candidates) > 0 && all(c("gene", "role") %in% names(candidates))) safe_top(candidates$gene[grepl("receptor", candidates$role, ignore.case = TRUE)]) else ""
top_nn <- if (nrow(nn) > 0 && all(c("test_ligand", "aupr_corrected") %in% names(nn))) paste(head(nn$test_ligand[order(-nn$aupr_corrected)], 10), collapse = ";") else ""
communication_labels <- if (nrow(counts) > 0 && "communication_label" %in% names(counts)) length(unique(counts$communication_label)) else 0
control_cells <- if (nrow(counts) > 0 && all(c("cell_count", "group") %in% names(counts))) sum(counts$cell_count[counts$group == "Control"], na.rm = TRUE) else 0
pah_cells <- if (nrow(counts) > 0 && all(c("cell_count", "group") %in% names(counts))) sum(counts$cell_count[counts$group == "PAH"], na.rm = TRUE) else 0

summary <- data.frame(
  analysis_available_CellChat = nrow(cc) > 0,
  analysis_available_LIANA = nrow(liana) > 0,
  analysis_available_NicheNet = nrow(nn) > 0,
  number_of_communication_labels = communication_labels,
  number_of_Control_cells = control_cells,
  number_of_PAH_cells = pah_cells,
  top_PAH_enhanced_pathways = top_pathways,
  top_sender_celltypes = top_senders,
  top_receiver_celltypes = top_receivers,
  top_ligands = top_ligands,
  top_receptors = top_receptors,
  top_NicheNet_ligands = top_nn,
  top_PPNS_targeted_ligands = top_nn,
  number_of_candidate_targets_for_followup = nrow(candidates),
  number_of_candidate_targets_for_virtual_KO = nrow(candidates),
  warnings = "Results are computationally inferred cell-cell communication only; independent biological validation is required.",
  stringsAsFactors = FALSE
)
safe_write_csv(summary, file.path(path_from_config(config, "tables"), "communication_analysis_summary.csv"))
report <- c("communication summary report", paste("Generated at:", Sys.time()), "", "Interpretation rule: computationally inferred cell-cell communication only.", "Spatial interpretation requires appropriate spatial data.", "", capture.output(print(summary)), "", capture.output(sessionInfo()))
writeLines(report, file.path(path_from_config(config, "logs"), "communication_summary_report.txt"))

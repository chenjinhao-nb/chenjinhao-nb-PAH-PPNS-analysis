source(file.path("scripts", "00_setup", "utils_io.R"))

config <- read_config()
tables_dir <- path_from_config(config, "tables")
logs_dir <- path_from_config(config, "logs")
ensure_dir(tables_dir)
ensure_dir(logs_dir)

interactions <- read_csv_if_exists(file.path(tables_dir, "exploratory_cellchat_major_celltype_interactions.csv"))
sample_scores <- read_csv_if_exists(file.path(tables_dir, "exploratory_communication_sample_level_scores.csv"))

rows <- lapply(seq_len(nrow(interactions)), function(i) {
  key <- interactions[i, ]
  ss <- sample_scores[
    sample_scores$pathway == key$pathway &
      sample_scores$ligand == key$ligand &
      sample_scores$receptor == key$receptor &
      sample_scores$sender_celltype == key$sender_celltype &
      sample_scores$receiver_celltype == key$receiver_celltype,
    , drop = FALSE
  ]
  total <- sum(ss$sample_score, na.rm = TRUE)
  sample_dom <- if (nrow(ss) > 0 && total > 0) max(ss$sample_score, na.rm = TRUE) / total else NA_real_
  ds <- aggregate(sample_score ~ dataset_id, ss, sum, na.rm = TRUE)
  dataset_dom <- if (nrow(ds) > 0 && sum(ds$sample_score) > 0) max(ds$sample_score) / sum(ds$sample_score) else NA_real_
  direction <- sign(key$delta_PAH_minus_Control)
  consistency <- NA_real_
  if (nrow(ss) >= 4 && length(unique(ss$group)) == 2) {
    ctl_med <- stats::median(ss$sample_score[toupper(ss$group) %in% c("CONTROL", "CTRL", "HEALTHY", "NORMAL")], na.rm = TRUE)
    pah_scores <- ss$sample_score[toupper(ss$group) %in% c("PAH", "IPAH", "PH")]
    consistency <- if (direction >= 0) mean(pah_scores >= ctl_med, na.rm = TRUE) else mean(pah_scores <= ctl_med, na.rm = TRUE)
  }
  robust <- ifelse(!is.na(dataset_dom) && dataset_dom > 0.80, "dataset_dominated",
                   ifelse(!is.na(sample_dom) && sample_dom > 0.50, "sample_dominated",
                          ifelse(!is.na(consistency) && consistency >= 0.65 && !is.na(key$FDR) && key$FDR < 0.10, "robust",
                                 ifelse(!is.na(consistency) && consistency >= 0.55, "suggestive", "not_robust"))))
  data.frame(
    pathway = key$pathway,
    ligand = key$ligand,
    receptor = key$receptor,
    sender_celltype = key$sender_celltype,
    receiver_celltype = key$receiver_celltype,
    dataset_dominance = dataset_dom,
    sample_dominance = sample_dom,
    sample_level_direction_consistency = consistency,
    robustness_level = robust,
    recommended_use = ifelse(robust %in% c("robust", "suggestive"), "supplementary_support_only", "do_not_use_as_support"),
    stringsAsFactors = FALSE
  )
})
robustness <- do.call(rbind, rows)
safe_write_csv(robustness, file.path(tables_dir, "exploratory_communication_robustness_check.csv"))

target_axes <- interactions[interactions$target_gene %in% c("S100A9", "VCAM1", "NT5E", "CSF3R", "LTBP1"), , drop = FALSE]
target_robust <- merge(target_axes, robustness, by = c("pathway", "ligand", "receptor", "sender_celltype", "receiver_celltype"), all.x = TRUE)

traj_assoc <- read_csv_if_exists(file.path(tables_dir, "exploratory_trajectory_module_association.csv"))
comm_summary <- read_csv_if_exists(file.path(tables_dir, "exploratory_communication_PAH_vs_Control_summary.csv"))

trajectory_support_targets <- unique(c(
  if (any(traj_assoc$PPNS_pseudotime_correlation > 0.10, na.rm = TRUE)) c("NT5E", "S100A9", "VCAM1", "CSF3R", "LTBP1") else character(),
  if (any(traj_assoc$ECM_pseudotime_correlation > 0.10, na.rm = TRUE)) c("LTBP1") else character(),
  if (any(traj_assoc$inflammation_pseudotime_correlation > 0.10, na.rm = TRUE)) c("S100A9", "CSF3R", "VCAM1") else character(),
  if (any(traj_assoc$vascular_activation_pseudotime_correlation > 0.10, na.rm = TRUE)) c("VCAM1", "NT5E") else character()
))
comm_supported <- unique(target_robust$target_gene[target_robust$recommended_use == "supplementary_support_only"])

expl_summary <- rbind(
  data.frame(
    analysis_type = "trajectory",
    celltype_or_sender_receiver = traj_assoc$celltype,
    main_signal = paste0("PPNS_cor=", round(traj_assoc$PPNS_pseudotime_correlation, 3),
                         ";ECM_cor=", round(traj_assoc$ECM_pseudotime_correlation, 3),
                         ";inflam_cor=", round(traj_assoc$inflammation_pseudotime_correlation, 3),
                         ";vascular_cor=", round(traj_assoc$vascular_activation_pseudotime_correlation, 3)),
    related_target_genes = paste(trajectory_support_targets, collapse = ";"),
    support_level = "exploratory_sensitivity",
    can_be_used_as_main = FALSE,
    can_be_used_as_supplement = TRUE,
    interpretation_boundary = "exploratory major-celltype transcriptional gradient only; not confirmed trajectory",
    stringsAsFactors = FALSE
  ),
  data.frame(
    analysis_type = "communication",
    celltype_or_sender_receiver = paste(comm_summary$sender_celltype, comm_summary$receiver_celltype, sep = "->"),
    main_signal = paste0(comm_summary$direction, ";delta=", round(comm_summary$delta_PAH_minus_Control, 3)),
    related_target_genes = paste(comm_supported, collapse = ";"),
    support_level = "exploratory_major_celltype_LR_inference",
    can_be_used_as_main = FALSE,
    can_be_used_as_supplement = comm_summary$direction != "no_change",
    interpretation_boundary = "exploratory ligand-receptor inference only; not experimentally validated communication",
    stringsAsFactors = FALSE
  )
)
safe_write_csv(expl_summary, file.path(tables_dir, "exploratory_trajectory_communication_summary.csv"))

boundary <- data.frame(
  item = c("pathological_subcluster_boundary", "trajectory_boundary", "communication_boundary", "interpretation_boundary", "LR_validation_boundary", "final_priority_boundary"),
  statement = c(
    "No robust pathological subcluster was identified, so trajectory and communication were not used as primary mechanism evidence.",
    "Trajectory was performed only as exploratory major-celltype-level transcriptional gradient analysis.",
    "Cell-cell communication was performed only as exploratory major-celltype-level ligand-receptor inference.",
    "Results do not prove cell transition or experimentally validated intercellular signaling.",
    "Any target-related LR axis requires experimental validation.",
    "Final target prioritization remains anchored to PPNS, PPI, druggability and computational virtual perturbation."
  ),
  stringsAsFactors = FALSE
)
safe_write_csv(boundary, file.path(tables_dir, "Step8C_trajectory_communication_interpretation_boundary.csv"))

step8c_log <- file.path(logs_dir, "Step8C_exploratory_trajectory_communication_log.txt")
if (file.exists(step8c_log)) file.remove(step8c_log)
log8c <- function(...) log_message(paste(..., collapse = ""), step8c_log)

summary <- data.frame(
  n_celltypes_ready_for_trajectory = nrow(traj_assoc),
  trajectory_celltypes_completed = paste(traj_assoc$celltype, collapse = ";"),
  n_sender_receiver_pairs_ready = length(unique(paste(comm_summary$sender_celltype, comm_summary$receiver_celltype, sep = "->"))),
  n_communication_pairs_detected = nrow(interactions),
  n_target_related_LR_axes = nrow(target_axes),
  robust_target_related_axes = paste(unique(target_robust$target_gene[target_robust$robustness_level == "robust"]), collapse = ";"),
  dataset_dominated_axes = sum(robustness$robustness_level == "dataset_dominated", na.rm = TRUE),
  sample_dominated_axes = sum(robustness$robustness_level == "sample_dominated", na.rm = TRUE),
  targets_supported_by_exploratory_communication = paste(comm_supported, collapse = ";"),
  targets_supported_by_exploratory_trajectory = paste(trajectory_support_targets, collapse = ";"),
  warnings = "Because no robust PAH-enriched PPNS-high pathological subcluster was identified after strict robustness checks, trajectory and communication analyses were performed only at the major-celltype level as exploratory sensitivity analyses.",
  next_action = "Proceed to final publication figure planning without treating trajectory or communication as primary mechanism evidence.",
  stringsAsFactors = FALSE
)
safe_write_csv(summary, file.path(tables_dir, "Step8C_exploratory_trajectory_communication_summary.csv"))

log8c("Step 8C exploratory trajectory and communication summary completed.")
log8c("Trajectory celltypes: ", summary$trajectory_celltypes_completed)
log8c("Communication target support: ", summary$targets_supported_by_exploratory_communication)
log8c("Boundary: trajectory and communication do not change final top priority targets.")

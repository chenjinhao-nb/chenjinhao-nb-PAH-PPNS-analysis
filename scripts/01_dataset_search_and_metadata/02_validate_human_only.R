source(file.path("scripts", "00_setup", "utils_io.R"))

config <- read_config()
log_file <- file.path(path_from_config(config, "logs"), "human_only_filtering_log.txt")
inventory_path <- file.path(path_from_config(config, "tables"), "dataset_inventory.csv")
inventory <- read_csv_if_exists(inventory_path)

required_cols <- c(
  "dataset_id", "data_type", "organism_status", "sample_source_tier",
  "disease_group_available", "control_group_available", "PAH_n", "PH_n",
  "IPAH_n", "Control_n", "total_samples", "usage_level", "recommended_usage",
  "primary_or_validation", "manual_review_required", "mixed_organism_warning",
  "human_only_pass", "exclude_reason"
)
missing_cols <- setdiff(required_cols, names(inventory))
if (length(missing_cols) > 0) {
  stop("dataset_inventory.csv is missing required columns: ", paste(missing_cols, collapse = ", "), call. = FALSE)
}

usable_status <- !inventory$recommended_usage %in% c(
  "not_usable_until_metadata_resolved",
  "not_usable_until_data_type_resolved",
  "parent_series_not_directly_usable",
  "exclude"
)
usable <- inventory[
  inventory$human_only_pass == TRUE &
    inventory$manual_review_required != TRUE &
    usable_status,
  ,
  drop = FALSE
]

excluded <- inventory[!(inventory$dataset_id %in% usable$dataset_id), , drop = FALSE]
excluded$exclude_reason <- ifelse(
  nzchar(excluded$exclude_reason),
  excluded$exclude_reason,
  "manual review required or not recommended for direct analysis"
)
excluded$exclusion_reason <- excluded$exclude_reason

bulk_summary <- aggregate(
  dataset_id ~ recommended_usage,
  data = inventory[grepl("^bulk", inventory$recommended_usage), , drop = FALSE],
  FUN = function(x) paste(x, collapse = ";")
)
if (nrow(bulk_summary) == 0) {
  bulk_summary <- data.frame(recommended_usage = character(), dataset_id = character())
}
bulk_summary$dataset_n <- vapply(strsplit(as.character(bulk_summary$dataset_id), ";", fixed = TRUE), length, integer(1))

scrna_summary <- aggregate(
  cbind(PAH_n, Control_n) ~ recommended_usage,
  data = inventory[grepl("^single_cell", inventory$recommended_usage), , drop = FALSE],
  FUN = sum
)
if (nrow(scrna_summary) == 0) {
  scrna_summary <- data.frame(recommended_usage = character(), PAH_n = integer(), Control_n = integer())
}
scrna_summary$dataset_ids <- vapply(scrna_summary$recommended_usage, function(tier) {
  paste(inventory$dataset_id[inventory$recommended_usage == tier], collapse = ";")
}, character(1))

req <- config$dataset_requirements
sc_req <- config$scRNA_dataset_requirements
bulk_discovery <- usable[usable$recommended_usage == "bulk_discovery_priority", , drop = FALSE]
bulk_validation <- usable[usable$recommended_usage %in% c("bulk_validation_candidate", "bulk_celltype_specific_validation", "bulk_PH_sensitivity_validation"), , drop = FALSE]
lung_vascular_sc <- usable[usable$recommended_usage %in% c("single_cell_primary_atlas", "single_cell_vascular_validation", "single_cell_vascular_sensitivity_validation"), , drop = FALSE]
immune_sc <- usable[usable$recommended_usage == "single_cell_immune_validation", , drop = FALSE]
primary_atlas <- usable[usable$recommended_usage == "single_cell_primary_atlas", , drop = FALSE]

checks <- data.frame(
  requirement = c(
    "bulk_discovery_dataset_count",
    "bulk_validation_dataset_count",
    "bulk_discovery_PAH_samples",
    "bulk_discovery_control_samples",
    "primary_atlas_PAH_samples",
    "primary_atlas_control_samples",
    "lung_or_vascular_scRNA_total_PAH_samples",
    "lung_or_vascular_scRNA_total_control_samples",
    "immune_validation_PAH_samples",
    "immune_validation_control_samples"
  ),
  available_n = c(
    nrow(bulk_discovery),
    nrow(bulk_validation),
    sum(bulk_discovery$PAH_n),
    sum(bulk_discovery$Control_n),
    sum(primary_atlas$PAH_n),
    sum(primary_atlas$Control_n),
    sum(lung_vascular_sc$PAH_n),
    sum(lung_vascular_sc$Control_n),
    sum(immune_sc$PAH_n),
    sum(immune_sc$Control_n)
  ),
  required_n = c(
    req$bulk_discovery_min_datasets,
    req$bulk_validation_min_datasets,
    req$bulk_discovery_min_PAH_samples,
    req$bulk_discovery_min_control_samples,
    sc_req$primary_atlas_min_PAH_samples,
    sc_req$primary_atlas_min_control_samples,
    sc_req$lung_or_vascular_scRNA_total_min_PAH_samples,
    sc_req$lung_or_vascular_scRNA_total_min_control_samples,
    sc_req$immune_validation_min_PAH_samples,
    sc_req$immune_validation_min_control_samples
  )
)
checks$pass <- checks$available_n >= checks$required_n

writeLines(
  c(
    "Human-only filtering log",
    paste("Generated at:", Sys.time()),
    "",
    "Included datasets:",
    if (nrow(usable) == 0) "None" else paste(usable$dataset_id, usable$recommended_usage, sep = " -> "),
    "",
    "Excluded or manual-review datasets:",
    if (nrow(excluded) == 0) "None" else paste(excluded$dataset_id, excluded$exclude_reason, sep = " -> "),
    "",
    "Minimum requirement checks:",
    paste(checks$requirement, checks$available_n, "/", checks$required_n, "pass=", checks$pass)
  ),
  log_file
)

safe_write_csv(usable, file.path(path_from_config(config, "tables"), "usable_dataset_list.csv"))
safe_write_csv(excluded, file.path(path_from_config(config, "tables"), "excluded_dataset_list.csv"))
safe_write_csv(checks, file.path(path_from_config(config, "tables"), "minimum_dataset_requirements.csv"))
safe_write_csv(bulk_summary, file.path(path_from_config(config, "tables"), "bulk_dataset_tier_summary.csv"))
safe_write_csv(scrna_summary, file.path(path_from_config(config, "tables"), "scRNA_dataset_tier_summary.csv"))

if (!all(checks$pass)) {
  log_message("Minimum dataset requirements are not fully met. Stop before PPNS construction.", log_file)
} else {
  log_message("Minimum dataset requirements are met. Bulk preprocessing may proceed with strict stratification.", log_file)
}

save_session_info(config, "02_validate_human_only")

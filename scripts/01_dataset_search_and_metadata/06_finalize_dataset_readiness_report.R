source(file.path("scripts", "00_setup", "utils_io.R"))

config <- read_config()
ensure_config_dirs(config)

log_file <- file.path(path_from_config(config, "logs"), "06_finalize_dataset_readiness_report.log")
tables_dir <- path_from_config(config, "tables")

inventory <- read_csv_if_exists(file.path(tables_dir, "dataset_inventory.csv"))
download_status <- read_csv_if_exists(file.path(tables_dir, "dataset_download_status.csv"))
sample_metadata <- read_csv_if_exists(file.path(tables_dir, "dataset_sample_metadata_all.csv"))

has_status <- function(dataset_id, file_type_pattern, status_pattern = NULL, readable_required = FALSE) {
  rows <- download_status[download_status$dataset_id == dataset_id & grepl(file_type_pattern, download_status$file_type), , drop = FALSE]
  if (nrow(rows) == 0) return(FALSE)
  if (!is.null(status_pattern)) rows <- rows[grepl(status_pattern, rows$download_status), , drop = FALSE]
  if (readable_required) rows <- rows[rows$readable == TRUE, , drop = FALSE]
  nrow(rows) > 0
}

has_processed_file <- function(dataset_id) {
  rows <- download_status[download_status$dataset_id == dataset_id & grepl("processed_supplementary", download_status$file_type), , drop = FALSE]
  if (nrow(rows) == 0) return(FALSE)
  rows <- rows[grepl("cached_existing|downloaded|verified_readable", rows$download_status), , drop = FALSE]
  rows <- rows[grepl("\\.(h5|h5ad|rds|rdata|mtx\\.gz|tar|tar\\.gz)$", rows$file_path, ignore.case = TRUE), , drop = FALSE]
  nrow(rows) > 0
}

dataset_counts <- function(dataset_id) {
  rows <- sample_metadata[sample_metadata$dataset_id == dataset_id & sample_metadata$include_sample == TRUE, , drop = FALSE]
  data.frame(
    PAH_n = sum(rows$mapped_group == "PAH"),
    PH_n = sum(rows$mapped_group %in% c("PH", "PH_LHD", "PH_PF")),
    Control_n = sum(rows$mapped_group == "Control"),
    total_included_samples = nrow(rows),
    group_mapping_pass = nrow(rows) > 0 && (sum(rows$mapped_group %in% c("PAH", "PH", "PH_LHD", "PH_PF")) > 0) && sum(rows$mapped_group == "Control") > 0,
    stringsAsFactors = FALSE
  )
}

readiness_rows <- lapply(seq_len(nrow(inventory)), function(i) {
  row <- inventory[i, , drop = FALSE]
  dataset_id <- row$dataset_id
  counts <- dataset_counts(dataset_id)
  metadata_readable <- has_status(dataset_id, "series_matrix_readability", "verified_readable", TRUE)
  series_available <- has_status(dataset_id, "series_matrix", "cached_existing|downloaded", FALSE) || metadata_readable
  processed_available <- has_processed_file(dataset_id)
  group_pass <- counts$group_mapping_pass
  human_pass <- row$human_only_pass == TRUE
  is_bulk <- row$data_type %in% c("bulk_microarray", "bulk_RNAseq")
  is_scrna <- grepl("scRNA|snRNA", row$data_type, ignore.case = TRUE)
  is_parent <- row$recommended_usage == "parent_series_not_directly_usable"
  unresolved_mixed <- row$mixed_organism_warning == TRUE && !human_pass

  ready_for_bulk <- human_pass && group_pass && (counts$PAH_n + counts$PH_n > 0) &&
    counts$Control_n > 0 && series_available && is_bulk && !unresolved_mixed &&
    !row$recommended_usage %in% c("bulk_celltype_specific_validation", "bulk_PH_sensitivity_validation")

  ready_for_scRNA <- human_pass && group_pass && (counts$PAH_n + counts$PH_n > 0) &&
    counts$Control_n > 0 && is_scrna && !is_parent && !unresolved_mixed &&
    processed_available

  validation_only <- row$recommended_usage %in% c(
    "bulk_celltype_specific_validation",
    "bulk_PH_sensitivity_validation",
    "single_cell_vascular_sensitivity_validation",
    "single_cell_immune_validation"
  )
  validation_file_available <- ifelse(is_scrna, processed_available, series_available)
  ready_for_validation_only <- validation_only && human_pass && group_pass && validation_file_available

  manual_review <- row$manual_review_required == TRUE || is_parent ||
    row$recommended_usage %in% c("not_usable_until_data_type_resolved", "not_usable_until_metadata_resolved")
  blocking <- ""
  next_action <- "ready for assigned downstream step"
  if (!human_pass) {
    blocking <- "human-only filtering failed or unresolved"
    next_action <- "resolve organism labels before analysis"
  } else if (!metadata_readable) {
    blocking <- "series matrix metadata unreadable"
    next_action <- "redownload or manually provide metadata"
  } else if (!group_pass) {
    blocking <- "sample group mapping incomplete"
    next_action <- "manual group mapping required"
  } else if (is_parent) {
    blocking <- "parent superseries not directly usable"
    next_action <- "use human-only subseries or explicit subset"
  } else if (row$recommended_usage == "not_usable_until_data_type_resolved") {
    blocking <- "data type or control group unresolved"
    next_action <- "manual file-level verification required"
  } else if (is_scrna && !processed_available) {
    blocking <- "processed single-cell file not cached"
    next_action <- "review supplementary listing and manually approve/download processed matrix"
  }

  data.frame(
    dataset_id = dataset_id,
    data_type = row$data_type,
    recommended_usage = row$recommended_usage,
    primary_or_validation = row$primary_or_validation,
    PAH_n = counts$PAH_n,
    PH_n = counts$PH_n,
    Control_n = counts$Control_n,
    total_included_samples = counts$total_included_samples,
    human_only_pass = human_pass,
    group_mapping_pass = group_pass,
    file_download_pass = series_available,
    metadata_readable = metadata_readable,
    expression_or_processed_file_available = ifelse(is_scrna, processed_available, series_available),
    ready_for_bulk = ready_for_bulk,
    ready_for_scRNA = ready_for_scRNA,
    ready_for_validation_only = ready_for_validation_only,
    manual_review_required = manual_review || nzchar(blocking),
    blocking_issue = blocking,
    next_action = next_action,
    stringsAsFactors = FALSE
  )
})

readiness <- do.call(rbind, readiness_rows)
safe_write_csv(readiness, file.path(tables_dir, "dataset_readiness_summary.csv"))

usable <- inventory[inventory$dataset_id %in% readiness$dataset_id[
  readiness$human_only_pass == TRUE &
    readiness$group_mapping_pass == TRUE &
    !readiness$recommended_usage %in% c("not_usable_until_data_type_resolved", "not_usable_until_metadata_resolved", "parent_series_not_directly_usable")
], , drop = FALSE]
excluded <- inventory[!(inventory$dataset_id %in% usable$dataset_id), , drop = FALSE]
excluded$exclude_reason <- readiness$blocking_issue[match(excluded$dataset_id, readiness$dataset_id)]
excluded$exclude_reason <- ifelse(nzchar(excluded$exclude_reason), excluded$exclude_reason, excluded$exclusion_reason)
excluded$exclusion_reason <- excluded$exclude_reason

bulk_summary <- aggregate(
  dataset_id ~ recommended_usage,
  data = usable[grepl("^bulk", usable$recommended_usage), , drop = FALSE],
  FUN = function(x) paste(x, collapse = ";")
)
if (nrow(bulk_summary) == 0) bulk_summary <- data.frame(recommended_usage = character(), dataset_id = character())
bulk_summary$dataset_n <- if (nrow(bulk_summary) > 0) vapply(strsplit(as.character(bulk_summary$dataset_id), ";", fixed = TRUE), length, integer(1)) else integer()

scrna_usable <- usable[grepl("^single_cell", usable$recommended_usage), , drop = FALSE]
if (nrow(scrna_usable) > 0) {
  scrna_counts <- readiness[readiness$dataset_id %in% scrna_usable$dataset_id, , drop = FALSE]
  scrna_counts$recommended_usage <- scrna_usable$recommended_usage[match(scrna_counts$dataset_id, scrna_usable$dataset_id)]
  scrna_summary <- aggregate(cbind(PAH_n, Control_n) ~ recommended_usage, data = scrna_counts, FUN = sum)
  scrna_summary$dataset_ids <- vapply(scrna_summary$recommended_usage, function(tier) {
    paste(scrna_counts$dataset_id[scrna_counts$recommended_usage == tier], collapse = ";")
  }, character(1))
} else {
  scrna_summary <- data.frame(recommended_usage = character(), PAH_n = integer(), Control_n = integer(), dataset_ids = character())
}

req <- config$dataset_requirements
sc_req <- config$scRNA_dataset_requirements
bulk_discovery <- readiness[readiness$recommended_usage == "bulk_discovery_priority" & readiness$ready_for_bulk == TRUE, , drop = FALSE]
bulk_validation <- readiness[readiness$recommended_usage %in% c("bulk_validation_candidate", "bulk_celltype_specific_validation", "bulk_PH_sensitivity_validation") &
  (readiness$ready_for_bulk == TRUE | readiness$ready_for_validation_only == TRUE), , drop = FALSE]
primary_atlas <- readiness[readiness$recommended_usage == "single_cell_primary_atlas" & readiness$ready_for_scRNA == TRUE, , drop = FALSE]
lung_vascular_sc <- readiness[readiness$recommended_usage %in% c("single_cell_primary_atlas", "single_cell_vascular_validation", "single_cell_vascular_sensitivity_validation") &
  (readiness$ready_for_scRNA == TRUE | readiness$ready_for_validation_only == TRUE), , drop = FALSE]
immune_sc <- readiness[readiness$recommended_usage == "single_cell_immune_validation" & readiness$ready_for_validation_only == TRUE, , drop = FALSE]

checks <- data.frame(
  requirement = c(
    "bulk_discovery_dataset_count",
    "bulk_validation_dataset_count",
    "bulk_discovery_PAH_samples",
    "bulk_discovery_control_samples",
    "single_cell_primary_atlas_dataset_count",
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
    nrow(primary_atlas),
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
    1,
    sc_req$lung_or_vascular_scRNA_total_min_PAH_samples,
    sc_req$lung_or_vascular_scRNA_total_min_control_samples,
    sc_req$immune_validation_min_PAH_samples,
    sc_req$immune_validation_min_control_samples
  ),
  stringsAsFactors = FALSE
)
checks$pass <- checks$available_n >= checks$required_n

excluded_samples <- sample_metadata[!sample_metadata$include_sample, c("dataset_id", "gsm_id", "sample_title", "organism", "exclude_sample_reason"), drop = FALSE]
names(excluded_samples) <- c("dataset_id", "sample_id", "title", "organism", "exclusion_reason")

safe_write_csv(usable, file.path(tables_dir, "usable_dataset_list.csv"))
safe_write_csv(excluded, file.path(tables_dir, "excluded_dataset_list.csv"))
safe_write_csv(excluded_samples, file.path(tables_dir, "excluded_sample_list.csv"))
safe_write_csv(bulk_summary, file.path(tables_dir, "bulk_dataset_tier_summary.csv"))
safe_write_csv(scrna_summary, file.path(tables_dir, "scRNA_dataset_tier_summary.csv"))
safe_write_csv(checks, file.path(tables_dir, "minimum_dataset_requirements.csv"))

writeLines(
  c(
    "Dataset readiness report",
    paste("Generated at:", Sys.time()),
    "",
    "Ready datasets:",
    paste(readiness$dataset_id[readiness$ready_for_bulk | readiness$ready_for_scRNA | readiness$ready_for_validation_only], collapse = ", "),
    "",
    "Manual review or blocking datasets:",
    paste(readiness$dataset_id[nzchar(readiness$blocking_issue)], readiness$blocking_issue[nzchar(readiness$blocking_issue)], sep = " -> "),
    "",
    "Minimum requirement checks:",
    paste(checks$requirement, checks$available_n, "/", checks$required_n, "pass=", checks$pass)
  ),
  log_file
)

log_message("Dataset readiness finalization completed.", log_file)
save_session_info(config, "06_finalize_dataset_readiness_report")

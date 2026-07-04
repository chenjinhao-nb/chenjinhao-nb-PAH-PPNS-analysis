source(file.path("scripts", "00_setup", "utils_io.R"))

config <- read_config()
require_package("openxlsx")

table_path <- function(name) file.path(path_from_config(config, "tables"), name)

inventory <- read_csv_if_exists(table_path("dataset_inventory.csv"))
usable <- if (file.exists(table_path("usable_dataset_list.csv"))) read_csv_if_exists(table_path("usable_dataset_list.csv")) else data.frame()
excluded <- if (file.exists(table_path("excluded_dataset_list.csv"))) read_csv_if_exists(table_path("excluded_dataset_list.csv")) else data.frame()
excluded_samples <- if (file.exists(table_path("excluded_sample_list.csv"))) read_csv_if_exists(table_path("excluded_sample_list.csv")) else data.frame()
bulk_tiers <- if (file.exists(table_path("bulk_dataset_tier_summary.csv"))) read_csv_if_exists(table_path("bulk_dataset_tier_summary.csv")) else data.frame()
scrna_tiers <- if (file.exists(table_path("scRNA_dataset_tier_summary.csv"))) read_csv_if_exists(table_path("scRNA_dataset_tier_summary.csv")) else data.frame()
checks <- if (file.exists(table_path("minimum_dataset_requirements.csv"))) read_csv_if_exists(table_path("minimum_dataset_requirements.csv")) else data.frame()

summary <- data.frame(
  metric = c(
    "total_seed_datasets",
    "usable_datasets",
    "bulk_discovery_priority",
    "bulk_validation_candidate",
    "bulk_celltype_specific_validation",
    "bulk_PH_sensitivity_validation",
    "single_cell_primary_atlas",
    "single_cell_vascular_validation",
    "single_cell_vascular_sensitivity_validation",
    "single_cell_immune_validation",
    "parent_series_not_directly_usable",
    "manual_review_required"
  ),
  value = c(
    nrow(inventory),
    nrow(usable),
    sum(usable$recommended_usage == "bulk_discovery_priority"),
    sum(usable$recommended_usage == "bulk_validation_candidate"),
    sum(usable$recommended_usage == "bulk_celltype_specific_validation"),
    sum(usable$recommended_usage == "bulk_PH_sensitivity_validation"),
    sum(usable$recommended_usage == "single_cell_primary_atlas"),
    sum(usable$recommended_usage == "single_cell_vascular_validation"),
    sum(usable$recommended_usage == "single_cell_vascular_sensitivity_validation"),
    sum(usable$recommended_usage == "single_cell_immune_validation"),
    sum(inventory$recommended_usage == "parent_series_not_directly_usable"),
    sum(inventory$manual_review_required == TRUE)
  )
)

safe_write_csv(summary, table_path("dataset_summary.csv"))
openxlsx::write.xlsx(
  list(
    inventory = inventory,
    usable = usable,
    excluded = excluded,
    excluded_samples = excluded_samples,
    bulk_tiers = bulk_tiers,
    scRNA_tiers = scrna_tiers,
    minimum_requirements = checks,
    summary = summary
  ),
  table_path("dataset_inventory_summary.xlsx"),
  overwrite = TRUE
)
save_session_info(config, "03_export_dataset_summary")

source(file.path("scripts", "00_setup", "utils_io.R"))

config <- read_config()
ensure_config_dirs(config)

subdirs <- c(
  "data/raw/GEO",
  "data/raw/SRA",  "data/processed/bulk",
  "data/processed/scRNA",
  "data/processed/spatial",
  "results/figures/bulk_QC",
  "results/figures/DEG",
  "results/figures/WGCNA",
  "results/figures/enrichment",
  "results/figures/PPNS",
  "results/figures/scRNA",
  "results/figures/trajectory",
  "results/figures/cell_communication",  "results/figures/PPI",
  "results/figures/virtual_perturbation"
)

invisible(lapply(file.path(project_root(), subdirs), ensure_dir))
log_message("Project directories are ready.", file.path(path_from_config(config, "logs"), "setup.log"))
save_session_info(config, "00_create_directories")


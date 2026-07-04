source(file.path("scripts", "00_setup", "utils_io.R"))

config <- read_config()
set.seed(config$project$seed)
require_package("GEOquery", bioc = TRUE)
require_package("Biobase", bioc = TRUE)

log_file <- file.path(path_from_config(config, "logs"), "01_download_GEO_bulk.log")
usable <- read_csv_if_exists(file.path(path_from_config(config, "tables"), "usable_dataset_list.csv"))
bulk <- usable[usable$database == "GEO" & grepl("bulk", usable$recommended_usage),]

if (nrow(bulk) == 0) {
  stop("No usable GEO bulk datasets found. Run metadata validation first.", call. = FALSE)
}

for (dataset_id in bulk$dataset_id) {
  log_message(paste("Downloading GEO series matrix for", dataset_id), log_file)
  gse <- GEOquery::getGEO(dataset_id, GSEMatrix = TRUE, getGPL = TRUE)
  if (is.list(gse)) {
    for (i in seq_along(gse)) {
      out <- file.path(path_from_config(config, "objects"), paste0(dataset_id, "_", i, "_eset.rds"))
      safe_write_rds(gse[[i]], out)
      log_message(paste("Saved", out), log_file)
    }
  } else {
    out <- file.path(path_from_config(config, "objects"), paste0(dataset_id, "_1_eset.rds"))
    safe_write_rds(gse, out)
    log_message(paste("Saved", out), log_file)
  }
}

save_session_info(config, "01_download_GEO_bulk")

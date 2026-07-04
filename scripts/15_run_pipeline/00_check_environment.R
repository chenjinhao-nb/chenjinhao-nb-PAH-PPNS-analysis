source(file.path("scripts", "00_setup", "utils_io.R"))

config <- read_config()
log_file <- file.path(path_from_config(config, "logs"), "environment_check.txt")
packages <- c("yaml", "dplyr", "tidyr", "data.table", "ggplot2", "openxlsx", "Seurat", "STRINGdb", "igraph", "ggraph", "tidygraph", "scTenifoldKnk", "patchwork", "cowplot", "ComplexHeatmap", "pheatmap", "httr", "httr2", "jsonlite")
availability <- data.frame(package = packages, available = vapply(packages, requireNamespace, logical(1), quietly = TRUE), stringsAsFactors = FALSE)
has_httr <- requireNamespace("httr", quietly = TRUE)
has_httr2 <- requireNamespace("httr2", quietly = TRUE)
has_jsonlite <- requireNamespace("jsonlite", quietly = TRUE)
dgidb_api_client_available <- (has_httr || has_httr2) && has_jsonlite
availability <- rbind(
  availability,
  data.frame(package = "DGIdb_API_client_available", available = dgidb_api_client_available, stringsAsFactors = FALSE)
)
ensure_config_dirs(config)
safe_write_csv(availability, file.path(path_from_config(config, "tables"), "package_availability.csv"))
internet <- tryCatch({ utils::download.file("https://www.google.com", tempfile(), quiet = TRUE); TRUE }, error = function(e) FALSE)
writeLines(c(
  "Environment check",
  paste("Generated at:", Sys.time()),
  paste("R version:", R.version.string),
  paste("Rscript path:", Sys.getenv("_")),
  paste("config exists:", file.exists(file.path(project_root(), "config", "config.yaml"))),
  paste("internet_available_probe:", internet),
  "",
  capture.output(print(availability)),
  "",
  capture.output(sessionInfo())
), log_file)


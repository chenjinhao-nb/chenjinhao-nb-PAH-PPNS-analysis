source(file.path("scripts", "00_setup", "utils_io.R"))
source(file.path("scripts", "00_setup", "utils_subcluster.R"))
source(file.path("scripts", "00_setup", "utils_subtype_annotation.R"))

config <- read_config()
set.seed(config$subcluster$seed)
run_major_subcluster(
  prefix = "Fibroblast",
  cell_patterns = c("Fibroblasts", "Fibroblast", "Stromal cells"),
  marker_list = get_fibroblast_subtype_markers(),
  score_names = c("ECM", "collagen", "myofibroblast", "inflammatory_fibroblast", "TGFb_response"),
  config = config,
  log_name = "Fibroblast_subcluster_log.txt"
)

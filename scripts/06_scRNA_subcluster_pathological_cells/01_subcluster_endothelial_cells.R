source(file.path("scripts", "00_setup", "utils_io.R"))
source(file.path("scripts", "00_setup", "utils_subcluster.R"))
source(file.path("scripts", "00_setup", "utils_subtype_annotation.R"))

config <- read_config()
set.seed(config$subcluster$seed)
run_major_subcluster(
  prefix = "EC",
  cell_patterns = c("^Endothelial cells$", "Endothelial", "\\bEC\\b"),
  marker_list = get_endothelial_subtype_markers(),
  score_names = c("endothelial_activation", "EndMT", "angiogenesis", "hypoxia", "glycolysis"),
  config = config,
  log_name = "EC_subcluster_log.txt"
)

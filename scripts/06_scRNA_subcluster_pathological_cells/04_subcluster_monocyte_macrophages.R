source(file.path("scripts", "00_setup", "utils_io.R"))
source(file.path("scripts", "00_setup", "utils_subcluster.R"))
source(file.path("scripts", "00_setup", "utils_subtype_annotation.R"))

config <- read_config()
set.seed(config$subcluster$seed)
run_major_subcluster(
  prefix = "Macrophage",
  cell_patterns = c("Macrophages/Monocytes", "Macrophages", "Macrophage", "Monocytes", "Monocyte", "Myeloid cells"),
  marker_list = get_macrophage_subtype_markers(),
  score_names = c("inflammatory_macrophage", "SPP1_macrophage", "MIF_macrophage", "antigen_presentation", "remodeling_macrophage"),
  config = config,
  log_name = "Macrophage_subcluster_log.txt"
)

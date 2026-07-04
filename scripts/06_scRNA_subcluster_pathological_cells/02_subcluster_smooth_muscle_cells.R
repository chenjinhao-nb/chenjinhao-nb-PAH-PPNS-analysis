source(file.path("scripts", "00_setup", "utils_io.R"))
source(file.path("scripts", "00_setup", "utils_subcluster.R"))
source(file.path("scripts", "00_setup", "utils_subtype_annotation.R"))

config <- read_config()
set.seed(config$subcluster$seed)
run_major_subcluster(
  prefix = "SMC",
  cell_patterns = c("Smooth muscle cells", "Smooth muscle", "\\bSMC\\b", "Vascular smooth muscle cells"),
  marker_list = get_smooth_muscle_subtype_markers(),
  score_names = c("contractile_SMC", "synthetic_SMC", "proliferative_SMC", "ECM_producing_SMC"),
  config = config,
  log_name = "SMC_subcluster_log.txt"
)

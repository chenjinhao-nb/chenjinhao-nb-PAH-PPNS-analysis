source(file.path("scripts", "00_setup", "utils_io.R"))
source(file.path("scripts", "00_setup", "utils_trajectory.R"))

config <- read_config()
set.seed(config$trajectory$seed)
run_celltype_monocle3(
  prefix = "EC",
  root_subtypes = c("Normal EC", "Capillary EC", "Arterial EC", "Venous EC"),
  high_root_genes = c("PECAM1", "VWF", "EMCN", "KDR"),
  low_root_genes = c("ICAM1", "VCAM1", "VIM", "FN1", "COL1A1"),
  score_cols = c("endothelial_activation_score", "EndMT_score", "angiogenesis_score", "hypoxia_score", "glycolysis_score"),
  key_genes = config$trajectory$key_genes$EC,
  config = config,
  log_name = "EC_monocle3_trajectory_log.txt"
)

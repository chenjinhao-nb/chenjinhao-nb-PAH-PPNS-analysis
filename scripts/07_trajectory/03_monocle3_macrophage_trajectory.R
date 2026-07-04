source(file.path("scripts", "00_setup", "utils_io.R"))
source(file.path("scripts", "00_setup", "utils_trajectory.R"))

config <- read_config()
set.seed(config$trajectory$seed)
run_celltype_monocle3(
  prefix = "Macrophage",
  root_subtypes = c("Classical monocyte", "Non-classical monocyte"),
  high_root_genes = c("S100A8", "S100A9", "FCN1", "VCAN", "LST1"),
  low_root_genes = c("SPP1", "LGALS3", "MMP9", "TGFB1"),
  score_cols = c("inflammatory_macrophage_score", "SPP1_macrophage_score", "MIF_macrophage_score", "antigen_presentation_score", "remodeling_macrophage_score"),
  key_genes = config$trajectory$key_genes$Macrophage,
  config = config,
  log_name = "Macrophage_monocle3_trajectory_log.txt"
)

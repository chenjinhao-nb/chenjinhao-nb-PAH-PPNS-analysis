source(file.path("scripts", "00_setup", "utils_io.R"))
source(file.path("scripts", "00_setup", "utils_trajectory.R"))

config <- read_config()
set.seed(config$trajectory$seed)
run_celltype_monocle3(
  prefix = "SMC",
  root_subtypes = c("Contractile SMC"),
  high_root_genes = c("ACTA2", "MYH11", "TAGLN", "CNN1"),
  low_root_genes = c("COL1A1", "FN1", "MKI67", "TOP2A", "POSTN"),
  score_cols = c("contractile_SMC_score", "synthetic_SMC_score", "proliferative_SMC_score", "ECM_producing_SMC_score"),
  key_genes = config$trajectory$key_genes$SMC,
  config = config,
  log_name = "SMC_monocle3_trajectory_log.txt"
)

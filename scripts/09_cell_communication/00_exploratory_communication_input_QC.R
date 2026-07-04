source(file.path("scripts", "00_setup", "utils_io.R"))

config <- read_config()
tables_dir <- path_from_config(config, "tables")
objects_dir <- path_from_config(config, "objects")
logs_dir <- path_from_config(config, "logs")
ensure_dir(tables_dir)
ensure_dir(logs_dir)

log_file <- file.path(logs_dir, "exploratory_communication_input_QC_log.txt")
if (file.exists(log_file)) file.remove(log_file)
log_step <- function(...) log_message(paste(..., collapse = ""), log_file)

require_package("Seurat")
suppressPackageStartupMessages(library(Seurat))

obj <- readRDS(file.path(objects_dir, "STEP5_primary_scRNA_atlas.rds"))
meta <- obj@meta.data
major <- c("Fibroblasts", "Smooth muscle cells", "Macrophages/Monocytes", "Endothelial cells")

rows <- list()
for (sender in major) {
  for (receiver in major) {
    if (sender == receiver) next
    s_cells <- rownames(meta)[meta$celltype == sender]
    r_cells <- rownames(meta)[meta$celltype == receiver]
    s_group <- toupper(as.character(meta[s_cells, "group"]))
    r_group <- toupper(as.character(meta[r_cells, "group"]))
    samples_sender <- unique(meta[s_cells, "sample_id"])
    samples_receiver <- unique(meta[r_cells, "sample_id"])
    datasets_sender <- unique(meta[s_cells, "dataset_id"])
    datasets_receiver <- unique(meta[r_cells, "dataset_id"])
    not_ready <- c()
    if (sum(s_group %in% c("PAH", "IPAH", "PH")) < 100) not_ready <- c(not_ready, "sender_PAH_cells_lt_100")
    if (sum(s_group %in% c("CONTROL", "CTRL", "HEALTHY", "NORMAL")) < 100) not_ready <- c(not_ready, "sender_Control_cells_lt_100")
    if (sum(r_group %in% c("PAH", "IPAH", "PH")) < 100) not_ready <- c(not_ready, "receiver_PAH_cells_lt_100")
    if (sum(r_group %in% c("CONTROL", "CTRL", "HEALTHY", "NORMAL")) < 100) not_ready <- c(not_ready, "receiver_Control_cells_lt_100")
    if (length(intersect(samples_sender, samples_receiver)) < 2) not_ready <- c(not_ready, "biological_samples_lt_2")
    if (length(intersect(datasets_sender, datasets_receiver)) < 2) not_ready <- c(not_ready, "datasets_lt_2")
    rows[[length(rows) + 1]] <- data.frame(
      sender_celltype = sender,
      receiver_celltype = receiver,
      n_sender_PAH = sum(s_group %in% c("PAH", "IPAH", "PH")),
      n_sender_Control = sum(s_group %in% c("CONTROL", "CTRL", "HEALTHY", "NORMAL")),
      n_receiver_PAH = sum(r_group %in% c("PAH", "IPAH", "PH")),
      n_receiver_Control = sum(r_group %in% c("CONTROL", "CTRL", "HEALTHY", "NORMAL")),
      n_samples_supported = length(intersect(samples_sender, samples_receiver)),
      n_datasets_supported = length(intersect(datasets_sender, datasets_receiver)),
      ready_for_communication = length(not_ready) == 0,
      not_ready_reason = ifelse(length(not_ready) == 0, "", paste(not_ready, collapse = ";")),
      stringsAsFactors = FALSE
    )
  }
}
qc <- do.call(rbind, rows)
safe_write_csv(qc, file.path(tables_dir, "exploratory_communication_input_QC.csv"))

log_step("Exploratory communication input QC completed.")
log_step("Ready sender-receiver pairs: ", sum(qc$ready_for_communication))
log_step("Boundary: major-celltype communication sensitivity only; no mechanistic communication inference.")

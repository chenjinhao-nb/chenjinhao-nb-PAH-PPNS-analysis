source(file.path("scripts", "00_setup", "utils_io.R"))

config <- read_config()
tables_dir <- path_from_config(config, "tables")
objects_dir <- path_from_config(config, "objects")
logs_dir <- path_from_config(config, "logs")
ensure_dir(tables_dir)
ensure_dir(logs_dir)

log_file <- file.path(logs_dir, "exploratory_trajectory_input_QC_log.txt")
if (file.exists(log_file)) file.remove(log_file)
log_step <- function(...) log_message(paste(..., collapse = ""), log_file)

require_package("Seurat")
suppressPackageStartupMessages(library(Seurat))

atlas_path <- file.path(objects_dir, "STEP5_primary_scRNA_atlas.rds")
if (!file.exists(atlas_path)) stop("Missing scRNA atlas: ", atlas_path, call. = FALSE)
obj <- readRDS(atlas_path)
meta <- obj@meta.data

required_meta <- c("celltype", "group", "dataset_id", "sample_id")
missing_meta <- setdiff(required_meta, colnames(meta))
if (length(missing_meta) > 0) stop("Missing metadata columns: ", paste(missing_meta, collapse = ", "), call. = FALSE)

celltypes <- c("Fibroblasts", "Smooth muscle cells", "Macrophages/Monocytes", "Endothelial cells", "Epithelial cells")
assay <- DefaultAssay(obj)
counts <- tryCatch(SeuratObject::GetAssayData(obj, assay = assay, layer = "counts"), error = function(e) NULL)
if (is.null(counts)) counts <- tryCatch(SeuratObject::GetAssayData(obj, assay = assay, slot = "counts"), error = function(e) NULL)
if (is.null(counts)) stop("Could not read RNA counts.", call. = FALSE)

sig_path <- file.path(tables_dir, "PPNS_signature_final_QC_recommended.csv")
if (!file.exists(sig_path)) sig_path <- file.path(tables_dir, "PPNS_signature_final.csv")
signature <- read_csv_if_exists(sig_path)
sig_col <- if ("gene" %in% names(signature)) "gene" else names(signature)[1]
ppns_genes <- unique(toupper(trimws(as.character(signature[[sig_col]]))))
ppns_genes <- ppns_genes[nzchar(ppns_genes)]
ppns_coverage <- mean(ppns_genes %in% toupper(rownames(counts)))

rows <- lapply(celltypes, function(ct) {
  cells <- rownames(meta)[meta$celltype == ct]
  groups <- toupper(as.character(meta[cells, "group"]))
  n_total <- length(cells)
  n_pah <- sum(groups %in% c("PAH", "IPAH", "PH"))
  n_control <- sum(groups %in% c("CONTROL", "CTRL", "HEALTHY", "NORMAL"))
  datasets <- as.character(meta[cells, "dataset_id"])
  samples <- as.character(meta[cells, "sample_id"])
  n_datasets <- length(unique(datasets))
  n_samples <- length(unique(samples))
  dataset_max <- if (n_total > 0) max(table(datasets)) / n_total else NA_real_
  sample_max <- if (n_total > 0) max(table(samples)) / n_total else NA_real_
  traj_genes <- if (n_total > 0) {
    detection <- Matrix::rowMeans(counts[, cells, drop = FALSE] > 0)
    sum(detection >= 0.05)
  } else 0
  not_ready <- c()
  if (n_total < 500) not_ready <- c(not_ready, "celltype_total_cells_lt_500")
  if (n_pah < 100) not_ready <- c(not_ready, "PAH_cells_lt_100")
  if (n_control < 100) not_ready <- c(not_ready, "Control_cells_lt_100")
  if (n_datasets < 2) not_ready <- c(not_ready, "datasets_lt_2")
  if (ppns_coverage < 0.70) not_ready <- c(not_ready, "PPNS_signature_coverage_lt_70pct")
  if (traj_genes < 200) not_ready <- c(not_ready, "trajectory_detected_genes_lt_200")
  data.frame(
    celltype = ct,
    n_cells_total = n_total,
    n_cells_PAH = n_pah,
    n_cells_Control = n_control,
    n_samples = n_samples,
    n_datasets = n_datasets,
    PPNS_signature_coverage = round(ppns_coverage, 4),
    dataset_dominance_warning = ifelse(!is.na(dataset_max) && dataset_max > 0.80, "dataset_dominated", ""),
    sample_dominance_warning = ifelse(!is.na(sample_max) && sample_max > 0.50, "sample_dominated", ""),
    ready_for_exploratory_trajectory = length(not_ready) == 0,
    not_ready_reason = ifelse(length(not_ready) == 0, "", paste(not_ready, collapse = ";")),
    sensitivity_level = ifelse(ct == "Epithelial cells", "optional_sensitivity", "major_celltype"),
    stringsAsFactors = FALSE
  )
})
qc <- do.call(rbind, rows)
safe_write_csv(qc, file.path(tables_dir, "trajectory_input_QC_major_celltypes.csv"))

log_step("Exploratory trajectory input QC completed.")
log_step("Ready celltypes: ", paste(qc$celltype[qc$ready_for_exploratory_trajectory], collapse = ";"))
log_step("Boundary: Because no robust PAH-enriched PPNS-high pathological subcluster was identified after strict robustness checks, trajectory analyses are exploratory major-celltype-level sensitivity analyses.")

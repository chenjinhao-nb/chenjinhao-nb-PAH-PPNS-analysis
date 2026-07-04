source(file.path("scripts", "00_setup", "utils_io.R"))

config <- read_config()
tables_dir <- path_from_config(config, "tables")
objects_dir <- path_from_config(config, "objects")
logs_dir <- path_from_config(config, "logs")
ensure_dir(tables_dir)
ensure_dir(logs_dir)

log_file <- file.path(logs_dir, "strict_virtual_KO_input_recheck_log.txt")
if (file.exists(log_file)) file.remove(log_file)
log_step <- function(...) log_message(paste(..., collapse = ""), log_file)

require_package("Seurat")
suppressPackageStartupMessages(library(Seurat))

primary_pairs <- data.frame(
  gene = c("S100A9", "VCAM1", "NT5E", "CSF3R", "LTBP1", "ACSS2", "TBX3"),
  celltype = c("Macrophages/Monocytes", "Endothelial cells", "Fibroblasts", "Macrophages/Monocytes", "Fibroblasts", "Smooth muscle cells", "Fibroblasts"),
  pair_role = c(rep("priority_recheck", 6), "medium_exploratory_recheck"),
  stringsAsFactors = FALSE
)
sensitivity_pairs <- data.frame(
  gene = c("S100A9", "S100A9", "LTBP1", "NT5E", "TBX3", "TBX3"),
  celltype = c("Fibroblasts", "Smooth muscle cells", "Smooth muscle cells", "Endothelial cells", "Smooth muscle cells", "Endothelial cells"),
  pair_role = "optional_sensitivity",
  stringsAsFactors = FALSE
)
low_detection_checks <- data.frame(
  gene = c("EPHA3", "PDE7B"),
  celltype = c("Fibroblasts", "Endothelial cells"),
  pair_role = "low_detection_recheck_only",
  stringsAsFactors = FALSE
)
pairs <- unique(rbind(primary_pairs, sensitivity_pairs, low_detection_checks))
pairs$gene <- toupper(pairs$gene)

atlas_path <- file.path(objects_dir, "STEP5_primary_scRNA_atlas.rds")
if (!file.exists(atlas_path)) stop("Missing scRNA atlas: ", atlas_path, call. = FALSE)
obj <- readRDS(atlas_path)
meta <- obj@meta.data
assay <- DefaultAssay(obj)
counts <- tryCatch(SeuratObject::GetAssayData(obj, assay = assay, layer = "counts"), error = function(e) NULL)
if (is.null(counts)) counts <- tryCatch(SeuratObject::GetAssayData(obj, assay = assay, slot = "counts"), error = function(e) NULL)
if (is.null(counts)) stop("Could not read RNA counts.", call. = FALSE)

read_gene_vec <- function(path) {
  x <- read_csv_if_exists(path)
  col <- if ("gene" %in% names(x)) "gene" else names(x)[1]
  unique(toupper(trimws(as.character(x[[col]]))))
}
ppns <- read_gene_vec(file.path(tables_dir, "PPNS_signature_final_QC_recommended.csv"))
module_genes <- list(
  ECM = c("COL1A1", "COL1A2", "COL3A1", "COL5A1", "COL6A1", "DCN", "LUM", "OGN", "MFAP4", "POSTN", "FN1", "LTBP1"),
  inflammation = c("S100A8", "S100A9", "IL1B", "TNF", "CXCL8", "CCL2", "VCAM1", "ICAM1", "CSF3R"),
  vascular_activation = c("VCAM1", "ICAM1", "SELE", "NT5E", "EPHA3", "KDR", "VWF", "PECAM1"),
  oxidative_metabolic = c("ACSS2", "CBS", "TXNRD1", "SOD2", "GPX1", "NQO1")
)
module_genes <- lapply(module_genes, toupper)
rn <- toupper(rownames(counts))

coverage <- function(genes) mean(toupper(genes) %in% rn)

rows <- lapply(seq_len(nrow(pairs)), function(i) {
  gene <- pairs$gene[i]
  ct <- pairs$celltype[i]
  cells <- rownames(meta)[meta$celltype == ct]
  groups <- toupper(as.character(meta[cells, "group"]))
  n_total <- length(cells)
  n_pah <- sum(groups %in% c("PAH", "IPAH", "PH"))
  n_control <- sum(groups %in% c("CONTROL", "CTRL", "HEALTHY", "NORMAL"))
  datasets <- as.character(meta[cells, "dataset_id"])
  samples <- as.character(meta[cells, "sample_id"])
  dataset_max <- if (n_total > 0) max(table(datasets)) / n_total else NA_real_
  sample_max <- if (n_total > 0) max(table(samples)) / n_total else NA_real_
  gene_idx <- match(gene, rn)
  if (!is.na(gene_idx) && n_total > 0) {
    expr <- counts[gene_idx, cells, drop = TRUE]
    det <- mean(expr > 0)
    mean_expr <- mean(expr)
  } else {
    det <- 0
    mean_expr <- 0
  }
  not_ready <- c()
  if (n_total < 500) not_ready <- c(not_ready, "n_cells_total_lt_500")
  if (n_pah < 100) not_ready <- c(not_ready, "n_cells_PAH_lt_100")
  if (n_control < 100) not_ready <- c(not_ready, "n_cells_Control_lt_100")
  if (det < 0.05) not_ready <- c(not_ready, "target_detection_rate_lt_5pct")
  if (coverage(ppns) < 0.70) not_ready <- c(not_ready, "PPNS_gene_coverage_lt_70pct")
  data.frame(
    gene = gene,
    celltype = ct,
    pair_role = pairs$pair_role[i],
    n_cells_total = n_total,
    n_cells_PAH = n_pah,
    n_cells_Control = n_control,
    target_detection_rate = round(det, 4),
    target_mean_expression = round(mean_expr, 6),
    PPNS_gene_coverage = round(coverage(ppns), 4),
    ECM_gene_coverage = round(coverage(module_genes$ECM), 4),
    inflammation_gene_coverage = round(coverage(module_genes$inflammation), 4),
    vascular_activation_gene_coverage = round(coverage(module_genes$vascular_activation), 4),
    oxidative_metabolic_gene_coverage = round(coverage(module_genes$oxidative_metabolic), 4),
    dataset_dominance_warning = ifelse(!is.na(dataset_max) && dataset_max > 0.80, "dataset_dominated", ""),
    sample_dominance_warning = ifelse(!is.na(sample_max) && sample_max > 0.50, "sample_dominated", ""),
    ready_for_strict_virtual_KO = length(not_ready) == 0,
    not_ready_reason = ifelse(length(not_ready) == 0, "", paste(not_ready, collapse = ";")),
    stringsAsFactors = FALSE
  )
})
out <- do.call(rbind, rows)
safe_write_csv(out, file.path(tables_dir, "strict_virtual_KO_input_recheck_by_pair.csv"))

log_step("Strict virtual KO input recheck completed.")
log_step("Pairs checked: ", nrow(out))
log_step("Ready pairs: ", sum(out$ready_for_strict_virtual_KO))
log_step("Not-ready pairs: ", paste(out$gene[!out$ready_for_strict_virtual_KO], out$celltype[!out$ready_for_strict_virtual_KO], sep = "/", collapse = ";"))
log_step("Boundary: strict virtual KO is computational prediction only; no experimental knockout or knockdown was performed.")

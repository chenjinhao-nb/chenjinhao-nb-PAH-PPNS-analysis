source(file.path("scripts", "00_setup", "utils_io.R"))

config <- read_config()
tables_dir <- path_from_config(config, "tables")
objects_dir <- path_from_config(config, "objects")
logs_dir <- path_from_config(config, "logs")
out_dir <- file.path(objects_dir, "virtual_perturbation_inputs")
ensure_dir(out_dir)
ensure_dir(tables_dir)
ensure_dir(logs_dir)

log_file <- file.path(logs_dir, "virtual_perturbation_expression_matrix_log.txt")
if (file.exists(log_file)) file.remove(log_file)
log_step <- function(...) log_message(paste(..., collapse = ""), log_file)

module_genes <- unique(toupper(c(
  "COL1A1", "COL1A2", "COL3A1", "COL5A1", "COL6A1", "DCN", "LUM", "OGN", "MFAP4", "POSTN", "FN1", "LTBP1",
  "S100A8", "S100A9", "IL1B", "TNF", "CXCL8", "CCL2", "VCAM1", "ICAM1", "CSF3R",
  "SELE", "NT5E", "EPHA3", "KDR", "VWF", "PECAM1",
  "ACSS2", "CBS", "TXNRD1", "SOD2", "GPX1", "NQO1"
)))

ready_pairs <- read_csv_if_exists(file.path(tables_dir, "virtual_perturbation_ready_gene_celltype_pairs.csv"))
signature <- read_csv_if_exists(file.path(tables_dir, "PPNS_signature_final_QC_recommended.csv"))
atlas_path <- file.path(objects_dir, "STEP5_primary_scRNA_atlas.rds")
if (!file.exists(atlas_path)) stop("Missing scRNA atlas: ", atlas_path, call. = FALSE)

sig_col <- if ("gene" %in% names(signature)) "gene" else names(signature)[1]
ppns_genes <- unique(toupper(trimws(as.character(signature[[sig_col]]))))
ppns_genes <- ppns_genes[nzchar(ppns_genes)]

require_package("Seurat")
suppressPackageStartupMessages(library(Seurat))
obj <- readRDS(atlas_path)
meta <- obj@meta.data
assay <- Seurat::DefaultAssay(obj)
counts <- tryCatch(SeuratObject::GetAssayData(obj, assay = assay, layer = "counts"), error = function(e) NULL)
if (is.null(counts)) counts <- tryCatch(SeuratObject::GetAssayData(obj, assay = assay, slot = "counts"), error = function(e) NULL)
if (is.null(counts)) stop("Could not read RNA counts from scRNA atlas.", call. = FALSE)

data_mat <- tryCatch(SeuratObject::GetAssayData(obj, assay = assay, layer = "data"), error = function(e) NULL)
if (is.null(data_mat)) data_mat <- tryCatch(SeuratObject::GetAssayData(obj, assay = assay, slot = "data"), error = function(e) NULL)

rows <- list()
for (ct in unique(ready_pairs$celltype)) {
  cells <- rownames(meta)[meta$celltype == ct]
  groups <- toupper(as.character(meta[cells, "group"]))
  keep_cells <- cells[groups %in% c("PAH", "IPAH", "PH", "CONTROL", "CTRL", "HEALTHY", "NORMAL")]
  if (length(keep_cells) == 0) keep_cells <- cells

  ct_counts_all <- counts[, keep_cells, drop = FALSE]
  detection <- Matrix::rowMeans(ct_counts_all > 0)
  keep_genes <- rownames(ct_counts_all)[detection >= 0.01]
  gene_means <- Matrix::rowMeans(ct_counts_all[keep_genes, , drop = FALSE])
  gene_vars <- Matrix::rowMeans((ct_counts_all[keep_genes, , drop = FALSE] - gene_means)^2)
  variable_genes <- names(sort(gene_vars, decreasing = TRUE))[seq_len(min(1200, length(gene_vars)))]
  forced_genes <- unique(c(ppns_genes, module_genes, ready_pairs$gene[ready_pairs$celltype == ct]))
  selected_genes <- unique(c(variable_genes, forced_genes))
  selected_genes <- intersect(selected_genes, rownames(ct_counts_all))
  ct_counts <- ct_counts_all[selected_genes, , drop = FALSE]
  ct_data <- if (!is.null(data_mat)) data_mat[selected_genes, keep_cells, drop = FALSE] else log1p(ct_counts)
  ct_meta <- meta[keep_cells, c("celltype", "group", "dataset_id", "sample_id"), drop = FALSE]

  safe_ct <- sanitize_filename(ct)
  matrix_path <- file.path(out_dir, paste0("expression_input_", safe_ct, ".rds"))
  saveRDS(list(
    celltype = ct,
    count_matrix = ct_counts,
    expression_matrix = ct_data,
    metadata = ct_meta,
    selected_genes = selected_genes,
    ppns_genes = ppns_genes,
    module_genes = module_genes,
    interpretation_boundary = "celltype expression input only; virtual perturbation prepared in this step"
  ), matrix_path)

  rows[[length(rows) + 1]] <- data.frame(
    celltype = ct,
    n_cells = ncol(ct_counts),
    n_genes = nrow(ct_counts),
    n_PAH_cells = sum(toupper(ct_meta$group) %in% c("PAH", "IPAH", "PH")),
    n_Control_cells = sum(toupper(ct_meta$group) %in% c("CONTROL", "CTRL", "HEALTHY", "NORMAL")),
    matrix_path = matrix_path,
    ready_for_network_analysis = ncol(ct_counts) >= 500 && nrow(ct_counts) >= 300,
    warning = ifelse(ncol(ct_counts) >= 500 && nrow(ct_counts) >= 300, "", "too_few_cells_or_genes_after_filtering"),
    stringsAsFactors = FALSE
  )
}

summary <- if (length(rows) > 0) do.call(rbind, rows) else data.frame()
safe_write_csv(summary, file.path(tables_dir, "virtual_perturbation_expression_matrix_summary.csv"))

log_step("Celltype expression matrix preparation completed.")
log_step("Celltype matrices exported: ", nrow(summary))

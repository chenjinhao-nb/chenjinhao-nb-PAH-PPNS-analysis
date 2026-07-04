source(file.path("scripts", "00_setup", "utils_io.R"))

config <- read_config()
tables_dir <- path_from_config(config, "tables")
objects_dir <- path_from_config(config, "objects")
logs_dir <- path_from_config(config, "logs")
ensure_dir(tables_dir)
ensure_dir(logs_dir)

log_file <- file.path(logs_dir, "virtual_perturbation_input_QC_log.txt")
if (file.exists(log_file)) file.remove(log_file)
log_step <- function(...) log_message(paste(..., collapse = ""), log_file)

as_bool <- function(x) tolower(trimws(as.character(x))) %in% c("true", "t", "1", "yes", "y")

major_celltypes <- c("Fibroblasts", "Smooth muscle cells", "Macrophages/Monocytes", "Endothelial cells")
candidate_priority <- c("NT5E", "S100A9", "VCAM1", "CSF3R", "EPHA3", "ACSS2", "PDE7B", "LTBP1", "TBX3")

ranking <- read_csv_if_exists(file.path(tables_dir, "final_bulk_anchored_target_priority_ranking.csv"))
ready_targets <- read_csv_if_exists(file.path(tables_dir, "virtual_perturbation_ready_targets_after_priority.csv"))
signature <- read_csv_if_exists(file.path(tables_dir, "PPNS_signature_final_QC_recommended.csv"))
atlas_path <- file.path(objects_dir, "STEP5_primary_scRNA_atlas.rds")
if (!file.exists(atlas_path)) stop("Missing scRNA atlas: ", atlas_path, call. = FALSE)

ranking$gene <- toupper(trimws(ranking$gene))
ready_targets$gene <- toupper(trimws(ready_targets$gene))
candidate_genes <- intersect(candidate_priority, ready_targets$gene[as_bool(ready_targets$ready_for_virtual_perturbation)])
candidate_genes <- intersect(candidate_genes, ranking$gene[ranking$final_priority_level %in% c("top_priority_target", "medium_priority_target")])
if (length(candidate_genes) == 0) stop("No Step 8B candidate genes passed Step 8A readiness.", call. = FALSE)

require_package("Seurat")
suppressPackageStartupMessages(library(Seurat))
obj <- readRDS(atlas_path)
meta <- obj@meta.data
required_meta <- c("celltype", "group", "dataset_id", "sample_id")
missing_meta <- setdiff(required_meta, colnames(meta))
ppns_cols <- grep("PPNS.*score|PPNS.*AddModuleScore|PPNS.*UCell|PPNS.*AUCell", colnames(meta), value = TRUE, ignore.case = TRUE)
if (length(missing_meta) > 0) stop("scRNA metadata missing columns: ", paste(missing_meta, collapse = ", "), call. = FALSE)
if (length(ppns_cols) == 0) stop("scRNA metadata has no PPNS score column.", call. = FALSE)

assay <- Seurat::DefaultAssay(obj)
counts <- tryCatch(SeuratObject::GetAssayData(obj, assay = assay, layer = "counts"), error = function(e) NULL)
if (is.null(counts)) counts <- tryCatch(SeuratObject::GetAssayData(obj, assay = assay, slot = "counts"), error = function(e) NULL)
if (is.null(counts)) stop("Could not read RNA counts from scRNA atlas.", call. = FALSE)

sig_col <- if ("gene" %in% names(signature)) "gene" else names(signature)[1]
ppns_genes <- unique(toupper(trimws(as.character(signature[[sig_col]]))))
ppns_genes <- ppns_genes[nzchar(ppns_genes)]
ppns_gene_coverage <- mean(ppns_genes %in% toupper(rownames(counts)))

rows <- list()
for (gene in candidate_genes) {
  gene_present <- gene %in% rownames(counts)
  for (ct in major_celltypes) {
    cells <- rownames(meta)[meta$celltype == ct]
    groups <- as.character(meta[cells, "group"])
    n_total <- length(cells)
    n_pah <- sum(toupper(groups) %in% c("PAH", "IPAH", "PH"))
    n_control <- sum(toupper(groups) %in% c("CONTROL", "CTRL", "HEALTHY", "NORMAL"))
    if (gene_present && n_total > 0) {
      expr <- counts[gene, cells, drop = TRUE]
      det <- mean(expr > 0)
      mean_expr <- mean(expr)
    } else {
      det <- 0
      mean_expr <- 0
    }
    not_ready <- c()
    if (!gene_present) not_ready <- c(not_ready, "target_gene_absent_from_scRNA_matrix")
    if (n_total < 500) not_ready <- c(not_ready, "celltype_total_cells_lt_500")
    if (n_pah < 100) not_ready <- c(not_ready, "PAH_cells_lt_100")
    if (n_control < 100) not_ready <- c(not_ready, "Control_cells_lt_100")
    if (det < 0.05) not_ready <- c(not_ready, "target_detection_rate_lt_5pct")
    if (mean_expr <= 0) not_ready <- c(not_ready, "target_mean_expression_not_positive")
    if (ppns_gene_coverage < 0.70) not_ready <- c(not_ready, "PPNS_signature_gene_coverage_lt_70pct")
    rows[[length(rows) + 1]] <- data.frame(
      gene = gene,
      celltype = ct,
      n_cells_total = n_total,
      n_cells_PAH = n_pah,
      n_cells_Control = n_control,
      target_detection_rate = round(det, 4),
      target_mean_expression = round(mean_expr, 6),
      PPNS_gene_coverage = round(ppns_gene_coverage, 4),
      ready_for_virtual_perturbation = length(not_ready) == 0,
      not_ready_reason = ifelse(length(not_ready) == 0, "", paste(not_ready, collapse = ";")),
      stringsAsFactors = FALSE
    )
  }
}

qc <- do.call(rbind, rows)
safe_write_csv(qc, file.path(tables_dir, "virtual_perturbation_input_QC_by_gene_celltype.csv"))
ready_pairs <- qc[qc$ready_for_virtual_perturbation, , drop = FALSE]
safe_write_csv(ready_pairs, file.path(tables_dir, "virtual_perturbation_ready_gene_celltype_pairs.csv"))

log_step("Step 8B input QC completed.")
log_step("Candidate targets checked: ", paste(candidate_genes, collapse = ";"))
log_step("Ready gene-celltype pairs: ", nrow(ready_pairs))
log_step("PPNS signature gene coverage: ", round(ppns_gene_coverage, 4))
log_step("PPNS score columns detected: ", paste(ppns_cols, collapse = ";"))

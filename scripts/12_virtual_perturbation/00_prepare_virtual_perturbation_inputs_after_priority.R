source(file.path("scripts", "00_setup", "utils_io.R"))

config <- read_config()
tables_dir <- path_from_config(config, "tables")
logs_dir <- path_from_config(config, "logs")
objects_dir <- path_from_config(config, "objects")
ensure_dir(tables_dir)
ensure_dir(logs_dir)

log_file <- file.path(logs_dir, "virtual_perturbation_input_preparation_log.txt")
if (file.exists(log_file)) file.remove(log_file)
log_step <- function(...) log_message(paste(..., collapse = ""), log_file)

as_bool <- function(x) {
  tolower(trimws(as.character(x))) %in% c("true", "t", "1", "yes", "y")
}

ranking_path <- file.path(tables_dir, "final_bulk_anchored_target_priority_ranking.csv")
conditional_path <- file.path(tables_dir, "virtual_perturbation_candidate_genes_conditional.csv")
atlas_path <- file.path(objects_dir, "STEP5_primary_scRNA_atlas.rds")
if (!file.exists(ranking_path)) stop("Missing final target ranking file: ", ranking_path, call. = FALSE)
if (!file.exists(conditional_path)) stop("Missing conditional virtual perturbation candidate file: ", conditional_path, call. = FALSE)

ranking <- read_csv_if_exists(ranking_path)
conditional <- read_csv_if_exists(conditional_path)
ranking$gene <- toupper(trimws(ranking$gene))
conditional$gene <- toupper(trimws(conditional$gene))

map_celltype <- function(x) {
  y <- tolower(trimws(as.character(x)))
  if (grepl("fibro", y)) return("fibroblast")
  if (grepl("smooth|smc|muscle", y)) return("SMC")
  if (grepl("macro|mono|myeloid", y)) return("macrophage_monocyte")
  if (grepl("endo", y)) return("endothelial")
  "needs_celltype_review"
}

candidate <- ranking[
  ranking$gene_tier == "Tier 1" &
    ranking$final_priority_level %in% c("top_priority_target", "medium_priority_target") &
    as_bool(ranking$scRNA_cell_source_support) &
    ranking$gene %in% conditional$gene,
  , drop = FALSE
]

candidate$recommended_celltype_for_perturbation <- vapply(candidate$top_scRNA_celltype, map_celltype, character(1))
candidate$PPI_support <- suppressWarnings(as.numeric(candidate$PPI_degree)) > 0
candidate$drug_support <- as_bool(candidate$drug_interaction_found)
candidate$bulk_support_summary <- paste0(
  "DEG=", candidate$DEG_support,
  ";WGCNA=", candidate$WGCNA_support,
  ";validation_count=", candidate$validation_support_count
)
candidate$ready_for_virtual_perturbation <- candidate$recommended_celltype_for_perturbation != "needs_celltype_review" &
  file.exists(atlas_path)
candidate$reason <- ifelse(!file.exists(atlas_path), "STEP5_primary_scRNA_atlas.rds_missing",
                           ifelse(candidate$recommended_celltype_for_perturbation == "needs_celltype_review",
                                  "celltype_requires_manual_review",
                                  "ready_input_only_virtual_KO_not_run"))

ready <- data.frame(
  gene = candidate$gene,
  final_priority_level = candidate$final_priority_level,
  scRNA_expression_coverage = candidate$scRNA_cell_source_support,
  top_celltype_source = candidate$top_scRNA_celltype,
  recommended_celltype_for_perturbation = candidate$recommended_celltype_for_perturbation,
  PPI_support = candidate$PPI_support,
  drug_support = candidate$drug_support,
  bulk_support_summary = candidate$bulk_support_summary,
  ready_for_virtual_perturbation = candidate$ready_for_virtual_perturbation,
  reason = candidate$reason,
  stringsAsFactors = FALSE
)

safe_write_csv(ready, file.path(tables_dir, "virtual_perturbation_ready_targets_after_priority.csv"))

celltypes <- c("fibroblast", "SMC", "macrophage_monocyte", "endothelial")
matrix_rows <- do.call(rbind, lapply(seq_len(nrow(ready)), function(i) {
  data.frame(
    gene = ready$gene[i],
    celltype = celltypes,
    recommended = celltypes == ready$recommended_celltype_for_perturbation[i] & ready$ready_for_virtual_perturbation[i],
    final_priority_level = ready$final_priority_level[i],
    reason = ready$reason[i],
    stringsAsFactors = FALSE
  )
}))
if (is.null(matrix_rows)) {
  matrix_rows <- data.frame(gene = character(), celltype = character(), recommended = logical(),
                            final_priority_level = character(), reason = character(), stringsAsFactors = FALSE)
}
safe_write_csv(matrix_rows, file.path(tables_dir, "virtual_perturbation_celltype_target_matrix.csv"))

log_step("Virtual perturbation input preparation only; formal virtual KO is prepared separately.")
log_step("scRNA atlas exists: ", file.exists(atlas_path))
log_step("Ready targets exported: ", sum(ready$ready_for_virtual_perturbation))
log_step("Ready target genes: ", paste(ready$gene[ready$ready_for_virtual_perturbation], collapse = ";"))
log_step("Virtual perturbation input preparation completed.")




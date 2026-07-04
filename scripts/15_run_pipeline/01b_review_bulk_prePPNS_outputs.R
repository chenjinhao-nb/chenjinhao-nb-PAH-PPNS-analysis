source(file.path("scripts", "00_setup", "utils_io.R"))

config <- read_config()
tables_dir <- path_from_config(config, "tables")
logs_dir <- path_from_config(config, "logs")
ensure_dir(tables_dir)
ensure_dir(logs_dir)

log_file <- file.path(logs_dir, "bulk_prePPNS_review_log.txt")
if (file.exists(log_file)) file.remove(log_file)
warnings_seen <- character()

log_step <- function(x) log_message(x, log_file)
add_warning <- function(x) {
  warnings_seen <<- unique(c(warnings_seen, x))
  log_step(paste0("WARNING: ", x))
}

read_optional_csv <- function(file, required_cols = character()) {
  path <- file.path(tables_dir, file)
  if (!file.exists(path)) {
    add_warning(paste("Missing input file:", file))
    return(data.frame())
  }
  x <- tryCatch(utils::read.csv(path, stringsAsFactors = FALSE, check.names = FALSE),
    error = function(e) {
      add_warning(paste("Could not read", file, e$message))
      data.frame()
    })
  missing_cols <- setdiff(required_cols, names(x))
  if (length(missing_cols) > 0) {
    add_warning(paste("Input file missing columns:", file, paste(missing_cols, collapse = ",")))
  }
  x
}

bool <- function(x) ifelse(is.na(x), FALSE, x)
paste_nonempty <- function(x) paste(unique(x[nzchar(x) & !is.na(x)]), collapse = ";")
split_semicolon <- function(x) unique(unlist(strsplit(paste(x, collapse = ";"), ";", fixed = TRUE)))

log_step("Starting bulk prePPNS review. This script only reads bulk outputs and writes review tables.")
log_step("Only the current review step is run in this script.")

summary0 <- read_optional_csv("bulk_analysis_summary.csv")
cand <- read_optional_csv("bulk_candidate_gene_pool_prePPNS.csv", c("gene", "source"))
deg_all <- read_optional_csv("GSE117261_DEG_all.csv", c("gene", "logFC", "P.Value", "adj.P.Val", "direction"))
deg_up <- read_optional_csv("GSE117261_DEG_up.csv", c("gene"))
deg_down <- read_optional_csv("GSE117261_DEG_down.csv", c("gene"))
wgcna_cor <- read_optional_csv("GSE117261_WGCNA_module_trait_correlation.csv", c("module", "cor", "p_value"))
wgcna_hub <- read_optional_csv("GSE117261_WGCNA_hub_genes.csv", c("gene", "module"))
wgcna_modules <- read_optional_csv("GSE117261_WGCNA_module_genes.csv", c("gene", "module"))
val_overlap <- read_optional_csv("bulk_validation_DEG_overlap_summary.csv", c("dataset_id", "same_direction_rate"))
val_dir <- read_optional_csv("bulk_validation_direction_consistency.csv", c("gene", "same_direction", "dataset_id"))
fib_module <- read_optional_csv("GSE144932_ECM_module_validation.csv")
fib_deg <- read_optional_csv("GSE144932_fibroblast_validation_DEG_all.csv", c("gene", "direction"))
ph_module <- read_optional_csv("GSE236251_PH_sensitivity_module_validation.csv")
ph_deg <- read_optional_csv("GSE236251_PH_sensitivity_DEG_all.csv", c("gene", "direction"))
go <- read_optional_csv("GSE117261_GO_BP_enrichment.csv")
kegg <- read_optional_csv("GSE117261_KEGG_enrichment.csv")
reactome <- read_optional_csv("GSE117261_Reactome_enrichment.csv")
hallmark <- read_optional_csv("GSE117261_Hallmark_GSEA.csv")
reactome_gsea <- read_optional_csv("GSE117261_Reactome_GSEA.csv")
log_text <- if (file.exists(file.path(logs_dir, "bulk_only_prePPNS_log.txt"))) {
  paste(readLines(file.path(logs_dir, "bulk_only_prePPNS_log.txt"), warn = FALSE), collapse = "\n")
} else {
  add_warning("Missing bulk_only_prePPNS_log.txt")
  ""
}

if (nrow(cand) == 0) stop("No candidate genes available for review.", call. = FALSE)

if (nrow(deg_all) > 0) {
  needed_deg <- c("gene", "logFC", "P.Value", "adj.P.Val")
  if (all(needed_deg %in% names(deg_all))) {
    log_step("GSE117261 DEG contains gene, logFC, P.Value, and adj.P.Val columns.")
  }
  dup_deg <- unique(deg_all$gene[duplicated(deg_all$gene)])
  if (length(dup_deg) > 0) add_warning(paste("Duplicated gene symbols in GSE117261_DEG_all:", length(dup_deg)))
}
dup_cand <- unique(cand$gene[duplicated(cand$gene)])
if (length(dup_cand) > 0) add_warning(paste("Duplicated genes in bulk candidate pool:", length(dup_cand)))

strict_deg <- deg_all[deg_all$direction %in% c("up", "down"), , drop = FALSE]
relaxed_deg <- deg_all[!"direction" %in% names(deg_all) | deg_all$direction == "ns", , drop = FALSE]
if ("relaxed_direction" %in% names(deg_all)) {
  relaxed_deg <- deg_all[deg_all$direction == "ns" & deg_all$relaxed_direction %in% c("up", "down"), , drop = FALSE]
}

key_module <- ""
module_trait_cor <- NA_real_
if (nrow(wgcna_cor) > 0) {
  idx <- which.max(abs(wgcna_cor$cor))
  key_module <- sub("^ME", "", wgcna_cor$module[idx])
  module_trait_cor <- wgcna_cor$cor[idx]
}
key_module_genes <- unique(c(
  wgcna_hub$gene[wgcna_hub$module == key_module],
  wgcna_modules$gene[wgcna_modules$module == key_module]
))

extract_pathway_genes <- function(df, source_name) {
  out <- data.frame(gene = character(), pathway_source = character(), stringsAsFactors = FALSE)
  if (nrow(df) == 0) return(out)
  if ("geneID" %in% names(df)) {
    genes <- unique(unlist(strsplit(paste(df$geneID, collapse = "/"), "/", fixed = TRUE)))
    out <- rbind(out, data.frame(gene = genes, pathway_source = source_name, stringsAsFactors = FALSE))
  }
  if ("core_enrichment" %in% names(df)) {
    genes <- unique(unlist(strsplit(paste(df$core_enrichment, collapse = "/"), "/", fixed = TRUE)))
    out <- rbind(out, data.frame(gene = genes, pathway_source = source_name, stringsAsFactors = FALSE))
  }
  out[!is.na(out$gene) & nzchar(out$gene), , drop = FALSE]
}
pathway_genes <- do.call(rbind, list(
  extract_pathway_genes(go, "GO_BP"),
  extract_pathway_genes(kegg, "KEGG"),
  extract_pathway_genes(reactome, "Reactome_ORA"),
  extract_pathway_genes(hallmark, "Hallmark_GSEA_or_local_fallback"),
  extract_pathway_genes(reactome_gsea, "Reactome_GSEA")
))
if (nrow(pathway_genes) == 0) add_warning("No pathway gene membership could be extracted from enrichment/GSEA tables.")

if (nrow(val_overlap) > 0 && any(is.na(val_overlap$same_direction_rate) | val_overlap$overlapping_genes == 0)) {
  add_warning("GSE15197 validation consistency is incomplete because cross-platform gene-symbol overlap is unavailable or zero.")
}
if (nrow(fib_module) > 0 && "delta" %in% names(fib_module) && any(!is.na(fib_module$delta) & fib_module$delta < 0)) {
  add_warning("GSE144932 ECM module direction is lower in IPAH than donor; record as direction-inconsistent celltype-specific validation.")
}
if (nrow(ph_module) > 0 && "p_value" %in% names(ph_module) && any(is.na(ph_module$p_value) | ph_module$p_value > 0.05)) {
  add_warning("GSE236251 vascular remodeling module is not significant and is PH sensitivity only.")
}
if (grepl("MSigDB Hallmark download failed|LOCAL", log_text) ||
    (nrow(hallmark) > 0 && "Description" %in% names(hallmark) && any(grepl("LOCAL", hallmark$Description)))) {
  add_warning("Hallmark GSEA used local fallback gene sets because MSigDB/Zenodo was unavailable.")
}

val_true <- val_dir[val_dir$same_direction %in% c(TRUE, "TRUE", "True", "true"), , drop = FALSE]
val_count <- if (nrow(val_true) > 0) {
  aggregate(dataset_id ~ gene, val_true, function(x) length(unique(x)))
} else {
  data.frame(gene = character(), dataset_id = integer())
}
names(val_count) <- c("gene", "validation_support_count")

review <- data.frame(gene = unique(cand$gene), stringsAsFactors = FALSE)
review$source_discovery_DEG <- review$gene %in% strict_deg$gene | grepl("GSE117261_primary_DEG", cand$source[match(review$gene, cand$gene)])
review$source_WGCNA_key_module <- review$gene %in% key_module_genes | grepl("WGCNA_key_module", cand$source[match(review$gene, cand$gene)])
review$source_pathway <- review$gene %in% pathway_genes$gene
review$source_validation_consistent <- review$gene %in% val_true$gene | grepl("validation_same_direction", cand$source[match(review$gene, cand$gene)])
review$source_fibroblast_validation <- review$gene %in% fib_deg$gene | grepl("GSE144932", cand$source[match(review$gene, cand$gene)])
review$source_PH_sensitivity <- review$gene %in% ph_deg$gene | grepl("GSE236251", cand$source[match(review$gene, cand$gene)])

deg_map <- deg_all[!duplicated(deg_all$gene), , drop = FALSE]
review$logFC_discovery <- deg_map$logFC[match(review$gene, deg_map$gene)]
review$FDR_discovery <- deg_map$adj.P.Val[match(review$gene, deg_map$gene)]
review$WGCNA_module <- ifelse(review$gene %in% wgcna_modules$gene,
  wgcna_modules$module[match(review$gene, wgcna_modules$gene)], "")
review$module_trait_cor <- ifelse(nzchar(review$WGCNA_module),
  wgcna_cor$cor[match(paste0("ME", review$WGCNA_module), wgcna_cor$module)], NA_real_)
review$validation_support_count <- val_count$validation_support_count[match(review$gene, val_count$gene)]
review$validation_support_count[is.na(review$validation_support_count)] <- 0

fib_map <- fib_deg[!duplicated(fib_deg$gene), , drop = FALSE]
ph_map <- ph_deg[!duplicated(ph_deg$gene), , drop = FALSE]
review$fibroblast_validation_direction <- fib_map$direction[match(review$gene, fib_map$gene)]
review$PH_sensitivity_direction <- ph_map$direction[match(review$gene, ph_map$gene)]

primary_sources <- c("source_discovery_DEG", "source_WGCNA_key_module", "source_pathway", "source_validation_consistent")
review$primary_evidence_count <- rowSums(review[, primary_sources, drop = FALSE])
review$support_level <- ifelse(review$primary_evidence_count >= 3, "high",
  ifelse(review$primary_evidence_count == 2, "medium",
    ifelse(review$primary_evidence_count == 1, "low", "peripheral_only")))
review$recommended_for_PPNS <- (
  (review$source_discovery_DEG & review$source_validation_consistent) |
    (review$source_discovery_DEG & review$source_WGCNA_key_module) |
    (review$source_WGCNA_key_module & review$source_pathway) |
    (review$source_discovery_DEG & review$source_pathway)
)

only_ph <- review$source_PH_sensitivity & rowSums(review[, setdiff(c(primary_sources, "source_fibroblast_validation"), character()), drop = FALSE]) == 0
only_fib <- review$source_fibroblast_validation & rowSums(review[, setdiff(c(primary_sources, "source_PH_sensitivity"), character()), drop = FALSE]) == 0
validation_inconsistent <- review$source_discovery_DEG & !review$source_validation_consistent
annotation_uncertain <- !grepl("^[A-Z0-9][A-Z0-9._-]*$", review$gene)
only_relaxed <- review$gene %in% relaxed_deg$gene & !review$gene %in% strict_deg$gene
local_hallmark_only <- review$source_pathway &
  !review$gene %in% pathway_genes$gene[pathway_genes$pathway_source %in% c("GO_BP", "KEGG", "Reactome_ORA", "Reactome_GSEA")] &
  review$gene %in% pathway_genes$gene[grepl("Hallmark", pathway_genes$pathway_source)]

review$caution_flag <- only_ph | only_fib | validation_inconsistent | annotation_uncertain | only_relaxed | local_hallmark_only
review$caution_reason <- vapply(seq_len(nrow(review)), function(i) {
  reasons <- character()
  if (only_ph[i]) reasons <- c(reasons, "only_PH_sensitivity")
  if (only_fib[i]) reasons <- c(reasons, "only_GSE144932_fibroblast_validation")
  if (validation_inconsistent[i]) reasons <- c(reasons, "no_same_direction_validation_support")
  if (annotation_uncertain[i]) reasons <- c(reasons, "gene_symbol_annotation_uncertain")
  if (only_relaxed[i]) reasons <- c(reasons, "only_relaxed_DEG")
  if (local_hallmark_only[i]) reasons <- c(reasons, "only_local_fallback_Hallmark_support")
  paste(unique(reasons), collapse = ";")
}, character(1))

review <- review[order(!review$recommended_for_PPNS, review$caution_flag, -review$primary_evidence_count,
  -review$validation_support_count, review$FDR_discovery, review$gene), , drop = FALSE]
safe_write_csv(review, file.path(tables_dir, "bulk_candidate_gene_pool_prePPNS_reviewed.csv"))

fib_only_genes <- review$gene[only_fib]
ph_only_genes <- review$gene[only_ph]
top_recommended <- head(review$gene[review$recommended_for_PPNS & !review$caution_flag], 30)
if (length(top_recommended) < 30) {
  top_recommended <- head(review$gene[review$recommended_for_PPNS], 30)
}
top_caution <- head(review$gene[review$caution_flag], 30)

summary <- data.frame(
  n_total_candidate_genes = nrow(review),
  n_recommended_for_PPNS = sum(review$recommended_for_PPNS),
  n_caution_flag = sum(review$caution_flag),
  n_primary_DEG_supported = sum(review$source_discovery_DEG),
  n_WGCNA_supported = sum(review$source_WGCNA_key_module),
  n_validation_consistent = sum(review$source_validation_consistent),
  n_fibroblast_only = length(fib_only_genes),
  n_PH_sensitivity_only = length(ph_only_genes),
  top_30_recommended_genes = paste(top_recommended, collapse = ";"),
  top_30_caution_genes = paste(top_caution, collapse = ";"),
  warnings = paste(warnings_seen, collapse = " | "),
  next_action = "Proceed to PPNS model construction only after reviewing caution flags and evidence tiers.",
  stringsAsFactors = FALSE
)
safe_write_csv(summary, file.path(tables_dir, "bulk_prePPNS_review_summary.csv"))

log_step("Interpretation notes:")
log_step("GSE117261 is the primary human PAH bulk discovery dataset.")
log_step("GSE113439 and GSE53408 provide partial direction validation.")
log_step("GSE15197 validation consistency is incomplete because of cross-platform annotation/overlap limitations.")
log_step("GSE144932 is fibroblast-specific validation; its ECM score direction is inconsistent and is not whole-lung ECM support.")
log_step("GSE236251 is PH sensitivity validation and is not PAH discovery evidence.")
log_step("WGCNA lightcyan is PAH-trait associated; direction depends on trait coding and module eigengene orientation.")
log_step("These outputs are bulk transcriptomic evidence only, not single-cell mechanism or treatment target proof.")
log_step("Bulk prePPNS review completed.")
save_session_info(config, "01b_review_bulk_prePPNS_outputs")

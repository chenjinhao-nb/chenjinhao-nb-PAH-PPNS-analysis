source(file.path("scripts", "00_setup", "utils_io.R"))

config <- read_config()
tables_dir <- path_from_config(config, "tables")
logs_dir <- path_from_config(config, "logs")
objects_dir <- path_from_config(config, "objects")
ensure_dir(tables_dir)
ensure_dir(logs_dir)

log_file <- file.path(logs_dir, "bulk_anchored_target_prioritization_input_log.txt")
writeLines(c(
  paste("Bulk-anchored target prioritization input preparation started at:", Sys.time()),
  "Scope: route reconstruction and input table preparation only.",
  "Only the current input-preparation step is run in this script.",
  "Main line: bulk-derived PPNS/candidate genes -> PPI/druggability/perturbation prioritization -> scRNA cell-source annotation."
), log_file)

log_i <- function(x) log_message(x, log_file)

read_optional <- function(rel, required = FALSE) {
  path <- file.path(project_root(), rel)
  if (!file.exists(path)) {
    msg <- paste("Missing", ifelse(required, "required", "optional"), "input:", rel)
    if (required) stop(msg, call. = FALSE)
    log_i(paste("WARNING:", msg))
    return(data.frame())
  }
  read_csv_if_exists(path)
}

as_bool <- function(x) {
  if (is.logical(x)) return(x)
  tolower(trimws(as.character(x))) %in% c("true", "t", "1", "yes", "y")
}

norm_gene <- function(x) unique(toupper(trimws(as.character(x[nzchar(as.character(x))]))))

pick_col <- function(df, candidates, default = NA) {
  hit <- intersect(candidates, names(df))
  if (length(hit) == 0) return(rep(default, nrow(df)))
  df[[hit[1]]]
}

collapse_sources <- function(...) {
  vals <- unlist(list(...), use.names = FALSE)
  vals <- vals[nzchar(vals) & !is.na(vals)]
  paste(unique(vals), collapse = ";")
}

ppns_qc <- read_optional("results/tables/PPNS_signature_final_QC_recommended.csv", required = TRUE)
ppns_full <- read_optional("results/tables/PPNS_signature_final.csv", required = TRUE)
model_input <- read_optional("results/tables/PPNS_model_input_genes.csv")
preppns <- read_optional("results/tables/bulk_candidate_gene_pool_prePPNS_reviewed.csv")
deg <- read_optional("results/tables/GSE117261_DEG_all.csv")
wgcna <- read_optional("results/tables/GSE117261_WGCNA_hub_genes.csv")
validation <- read_optional("results/tables/bulk_validation_direction_consistency.csv")
coverage <- read_optional("results/tables/scRNA_integrated_PPNS_signature_gene_coverage.csv")
ppns_by_celltype <- read_optional("results/tables/scRNA_integrated_PPNS_by_celltype.csv")
gene_expr_by_celltype <- read_optional("results/tables/scRNA_PPNS_signature_gene_expression_by_celltype.csv")
strict_sub <- read_optional("results/tables/pathological_subcluster_strict_recheck_summary.csv", required = TRUE)
robust_summary <- read_optional("results/tables/subcluster_robustness_recheck_summary.csv", required = TRUE)

primary_genes <- if ("include_in_primary_QC_signature" %in% names(ppns_qc)) {
  norm_gene(ppns_qc$gene[as_bool(ppns_qc$include_in_primary_QC_signature)])
} else if ("final_recommendation" %in% names(ppns_qc)) {
  norm_gene(ppns_qc$gene[grepl("include_primary", ppns_qc$final_recommendation, ignore.case = TRUE)])
} else {
  norm_gene(ppns_qc$gene)
}
full_genes <- norm_gene(ppns_full$gene)
model_genes <- if (nrow(model_input) > 0) norm_gene(model_input$gene) else character(0)
preppns_genes <- if (nrow(preppns) > 0) norm_gene(preppns$gene) else character(0)
deg_genes <- character(0)
if (nrow(deg) > 0 && all(c("gene", "adj.P.Val") %in% names(deg))) {
  deg_genes <- norm_gene(deg$gene[is.finite(deg$adj.P.Val) & deg$adj.P.Val < 0.05])
} else if (nrow(deg) > 0) {
  deg_genes <- norm_gene(deg$gene)
}
wgcna_genes <- if (nrow(wgcna) > 0) norm_gene(wgcna$gene) else character(0)
validation_genes <- if (nrow(validation) > 0) norm_gene(validation$gene) else character(0)

all_genes <- sort(unique(c(primary_genes, full_genes, model_genes, preppns_genes, deg_genes, wgcna_genes, validation_genes)))
log_i(paste("Candidate gene universe size after bulk-anchored filtering:", length(all_genes)))
out <- data.frame(gene = all_genes, stringsAsFactors = FALSE)

lookup_first <- function(df, gene_col = "gene", value_col, genes = out$gene, fun = function(x) x[1], default = NA) {
  if (nrow(df) == 0 || !all(c(gene_col, value_col) %in% names(df))) return(rep(default, length(genes)))
  d <- df
  d$gene_norm <- toupper(trimws(d[[gene_col]]))
  split_vals <- split(d[[value_col]], d$gene_norm)
  vapply(genes, function(g) {
    x <- split_vals[[g]]
    if (is.null(x)) return(default)
    y <- fun(x)
    if (length(y) == 0 || is.na(y)) default else y
  }, FUN.VALUE = default)
}

lookup_bool_any <- function(df, value_col, genes = out$gene, gene_col = "gene") {
  if (nrow(df) == 0 || !all(c(gene_col, value_col) %in% names(df))) return(rep(FALSE, length(genes)))
  d <- df
  d$gene_norm <- toupper(trimws(d[[gene_col]]))
  vals <- split(as_bool(d[[value_col]]), d$gene_norm)
  vapply(genes, function(g) any(vals[[g]], na.rm = TRUE), logical(1))
}

out$in_primary_PPNS_signature <- out$gene %in% primary_genes
out$in_full_PPNS_signature <- out$gene %in% full_genes
out$in_prePPNS_candidate_pool <- out$gene %in% preppns_genes

if (nrow(deg) > 0) {
  deg$gene_norm <- toupper(trimws(deg$gene))
  deg_sig <- deg[is.finite(deg$adj.P.Val) & deg$adj.P.Val < 0.05, , drop = FALSE]
  out$is_DEG_GSE117261 <- out$gene %in% unique(deg_sig$gene_norm)
  out$logFC_discovery <- lookup_first(deg, value_col = "logFC", fun = function(x) x[which.max(abs(x))], default = NA_real_)
  out$FDR_discovery <- lookup_first(deg, value_col = "adj.P.Val", fun = function(x) min(x, na.rm = TRUE), default = NA_real_)
} else {
  out$is_DEG_GSE117261 <- FALSE
  out$logFC_discovery <- NA_real_
  out$FDR_discovery <- NA_real_
}

out$WGCNA_key_module_support <- out$gene %in% wgcna_genes |
  lookup_bool_any(preppns, "source_WGCNA_key_module") |
  lookup_bool_any(model_input, "source_WGCNA_key_module") |
  lookup_bool_any(ppns_full, "source_WGCNA_key_module")

validation_same <- if (nrow(validation) > 0 && "same_direction" %in% names(validation)) {
  validation$gene_norm <- toupper(trimws(validation$gene))
  split(as_bool(validation$same_direction), validation$gene_norm)
} else {
  list()
}
validation_counts <- vapply(out$gene, function(g) sum(validation_same[[g]], na.rm = TRUE), numeric(1))
validation_support_existing <- pmax(
  suppressWarnings(as.numeric(lookup_first(ppns_qc, value_col = "validation_support_count", default = 0))),
  suppressWarnings(as.numeric(lookup_first(ppns_full, value_col = "validation_support_count", default = 0))),
  suppressWarnings(as.numeric(lookup_first(model_input, value_col = "validation_support_count", default = 0))),
  suppressWarnings(as.numeric(lookup_first(preppns, value_col = "validation_support_count", default = 0))),
  na.rm = TRUE
)
out$validation_support_count <- pmax(validation_counts, validation_support_existing, na.rm = TRUE)
out$validation_consistent_support <- out$validation_support_count > 0 |
  lookup_bool_any(ppns_full, "source_validation_consistent") |
  lookup_bool_any(model_input, "source_validation_consistent") |
  lookup_bool_any(preppns, "source_validation_consistent")

out$gene_source <- vapply(out$gene, function(g) {
  collapse_sources(
    if (g %in% primary_genes) "primary_PPNS_signature",
    if (g %in% full_genes) "full_PPNS_signature",
    if (g %in% model_genes) "PPNS_model_input",
    if (g %in% preppns_genes) "prePPNS_candidate_pool",
    if (g %in% deg_genes) "GSE117261_DEG_table",
    if (g %in% wgcna_genes) "GSE117261_WGCNA_hub",
    if (g %in% validation_genes) "bulk_validation"
  )
}, character(1))

qc_caution <- rep(FALSE, nrow(out))
qc_reason <- rep("", nrow(out))
if (nrow(ppns_qc) > 0) {
  ppns_qc$gene_norm <- toupper(trimws(ppns_qc$gene))
  qc_caution <- out$gene %in% ppns_qc$gene_norm[as_bool(pick_col(ppns_qc, c("caution_flag"), FALSE))]
  rbcs <- ppns_qc$gene_norm[as_bool(pick_col(ppns_qc, c("RBC_or_hemoglobin_flag"), FALSE))]
  unknown <- ppns_qc$gene_norm[as_bool(pick_col(ppns_qc, c("unknown_or_LOC_flag"), FALSE))]
  myeloid <- ppns_qc$gene_norm[as_bool(pick_col(ppns_qc, c("myeloid_neutrophil_flag"), FALSE))]
  qc_reason <- vapply(out$gene, function(g) {
    collapse_sources(
      if (g %in% rbcs) "RBC_or_hemoglobin_contamination_risk",
      if (g %in% unknown) "gene_annotation_uncertain",
      if (g %in% myeloid) "myeloid_neutrophil_signal_interpret_cautiously"
    )
  }, character(1))
}
full_caution <- lookup_bool_any(ppns_full, "caution_flag")
model_caution <- lookup_bool_any(model_input, "caution_flag")
pre_caution <- lookup_bool_any(preppns, "caution_flag")
out$caution_flag <- qc_caution | full_caution | model_caution | pre_caution
extra_reason <- vapply(seq_len(nrow(out)), function(i) {
  collapse_sources(
    qc_reason[i],
    lookup_first(ppns_qc, value_col = "caution_reason", default = "")[i],
    lookup_first(ppns_full, value_col = "caution_reason", default = "")[i],
    lookup_first(model_input, value_col = "caution_reason", default = "")[i],
    lookup_first(preppns, value_col = "caution_reason", default = "")[i]
  )
}, character(1))
out$caution_reason <- extra_reason

mapped_primary <- character(0)
mapped_full <- character(0)
if (nrow(coverage) > 0) {
  mapped_primary <- norm_gene(unlist(strsplit(paste(coverage$primary_mapped_genes, collapse = ";"), ";", fixed = TRUE)))
  mapped_full <- norm_gene(unlist(strsplit(paste(coverage$full_mapped_genes, collapse = ";"), ";", fixed = TRUE)))
}

out$scRNA_gene_coverage <- out$gene %in% unique(c(mapped_primary, mapped_full))
out$top_scRNA_celltype_source <- ""
out$fibroblast_expression_support <- FALSE
out$SMC_expression_support <- FALSE
out$macrophage_expression_support <- FALSE
out$endothelial_expression_support <- FALSE

if (nrow(gene_expr_by_celltype) > 0 && all(c("gene", "celltype", "mean_expression") %in% names(gene_expr_by_celltype))) {
  log_i("Using precomputed scRNA gene-by-celltype expression table for cell-source support.")
  expr <- gene_expr_by_celltype
  expr$gene_norm <- toupper(trimws(expr$gene))
  expr$celltype <- as.character(expr$celltype)
  expr <- expr[expr$gene_norm %in% out$gene & is.finite(expr$mean_expression), , drop = FALSE]
  if (nrow(expr) > 0) {
    expr_sum <- aggregate(mean_expression ~ gene_norm + celltype, expr, mean, na.rm = TRUE)
    target_celltypes <- c("Fibroblasts", "Smooth muscle cells", "Macrophages/Monocytes", "Endothelial cells")
    present <- intersect(out$gene, unique(expr_sum$gene_norm))
    out$scRNA_gene_coverage <- out$gene %in% present | out$scRNA_gene_coverage
    for (g in present) {
      idx <- match(g, out$gene)
      gdat <- expr_sum[expr_sum$gene_norm == g, , drop = FALSE]
      gdat_target <- gdat[gdat$celltype %in% target_celltypes, , drop = FALSE]
      best_source <- if (nrow(gdat_target) > 0) {
        gdat_target$celltype[which.max(gdat_target$mean_expression)]
      } else if (nrow(gdat) > 0) {
        gdat$celltype[which.max(gdat$mean_expression)]
      } else {
        ""
      }
      out$top_scRNA_celltype_source[idx] <- best_source
      out$fibroblast_expression_support[idx] <- any(gdat$celltype == "Fibroblasts" & gdat$mean_expression > 0, na.rm = TRUE)
      out$SMC_expression_support[idx] <- any(gdat$celltype == "Smooth muscle cells" & gdat$mean_expression > 0, na.rm = TRUE)
      out$macrophage_expression_support[idx] <- any(gdat$celltype == "Macrophages/Monocytes" & gdat$mean_expression > 0, na.rm = TRUE)
      out$endothelial_expression_support[idx] <- any(gdat$celltype == "Endothelial cells" & gdat$mean_expression > 0, na.rm = TRUE)
    }
  }
} else {
  log_i("WARNING: Precomputed gene-by-celltype expression table unavailable; gene-level scRNA support limited to signature coverage.")
}

if (nrow(ppns_by_celltype) > 0 && any(!nzchar(out$top_scRNA_celltype_source))) {
  top_ppns <- aggregate(PPNS_primary_score ~ celltype, ppns_by_celltype, mean)
  top_ppns <- top_ppns[order(-top_ppns$PPNS_primary_score), , drop = FALSE]
  fallback_ct <- if (nrow(top_ppns) > 0) top_ppns$celltype[1] else ""
  out$top_scRNA_celltype_source[!nzchar(out$top_scRNA_celltype_source) & out$scRNA_gene_coverage] <- fallback_ct
}

sens_sub <- strict_sub[strict_sub$strict_recheck_decision == "keep_for_downstream_sensitivity", , drop = FALSE]
primary_sub <- strict_sub[strict_sub$strict_recheck_decision == "keep_for_downstream_primary", , drop = FALSE]
sub_note <- if (nrow(primary_sub) > 0) {
  paste(paste(primary_sub$celltype, primary_sub$subcluster_id, primary_sub$annotation, sep = ":"), collapse = ";")
} else if (nrow(sens_sub) > 0) {
  paste("sensitivity_only:", paste(paste(sens_sub$celltype, sens_sub$subcluster_id, sens_sub$annotation, sep = ":"), collapse = ";"))
} else {
  "no_subcluster_support"
}
out$subcluster_support_level <- ifelse(nrow(primary_sub) > 0, "primary_available", ifelse(nrow(sens_sub) > 0, "sensitivity_only", "not_supported"))
out$subcluster_support_note <- sub_note

bulk_support_count <- as.integer(out$is_DEG_GSE117261) + as.integer(out$WGCNA_key_module_support) + as.integer(out$validation_consistent_support)
out$gene_priority_level <- "low"
out$gene_priority_level[out$in_full_PPNS_signature | (out$in_prePPNS_candidate_pool & (out$is_DEG_GSE117261 | out$validation_consistent_support))] <- "medium"
out$gene_priority_level[out$in_primary_PPNS_signature & bulk_support_count >= 2] <- "high"
out$gene_priority_level[out$caution_flag & !out$in_primary_PPNS_signature] <- "exclude_or_caution"
out$gene_priority_level[grepl("RBC_or_hemoglobin|gene_annotation_uncertain", out$caution_reason)] <- "exclude_or_caution"

out$recommended_for_PPI <- out$gene_priority_level %in% c("high", "medium") & !grepl("gene_annotation_uncertain", out$caution_reason)
out$recommended_for_drug_prediction <- out$gene_priority_level %in% c("high", "medium") & !grepl("RBC_or_hemoglobin|gene_annotation_uncertain", out$caution_reason)
out$recommended_for_virtual_perturbation <- out$gene_priority_level == "high" & out$scRNA_gene_coverage &
  (out$fibroblast_expression_support | out$SMC_expression_support | out$macrophage_expression_support | out$endothelial_expression_support) &
  !grepl("RBC_or_hemoglobin|gene_annotation_uncertain", out$caution_reason)

out <- out[, c(
  "gene",
  "gene_source",
  "gene_priority_level",
  "in_primary_PPNS_signature",
  "in_full_PPNS_signature",
  "in_prePPNS_candidate_pool",
  "is_DEG_GSE117261",
  "logFC_discovery",
  "FDR_discovery",
  "WGCNA_key_module_support",
  "validation_consistent_support",
  "validation_support_count",
  "scRNA_gene_coverage",
  "top_scRNA_celltype_source",
  "fibroblast_expression_support",
  "SMC_expression_support",
  "macrophage_expression_support",
  "endothelial_expression_support",
  "subcluster_support_level",
  "subcluster_support_note",
  "recommended_for_PPI",
  "recommended_for_drug_prediction",
  "recommended_for_virtual_perturbation",
  "caution_flag",
  "caution_reason"
)]
out <- out[order(match(out$gene_priority_level, c("high", "medium", "low", "exclude_or_caution")), out$caution_flag, out$gene), , drop = FALSE]
safe_write_csv(out, file.path(tables_dir, "bulk_anchored_target_prioritization_input_genes.csv"))

boundary <- data.frame(
  item = c(
    "robust_pathological_subcluster",
    "scRNA_subcluster_mechanistic_chain",
    "fibroblast_subcluster_3_4",
    "trajectory_primary",
    "communication_primary",
    "scRNA_role",
    "downstream_anchor"
  ),
  conclusion = c(
    "No robust PAH-enriched / PPNS-high pathological subcluster was identified after strict dataset/sample/resolution recheck.",
    "scRNA subcluster evidence should not be used as the main mechanistic chain.",
    "Fibroblast subcluster 3 / 4 can be retained only as exploratory or sensitivity evidence.",
    "Trajectory should not be performed as primary analysis based on current subcluster evidence.",
    "Communication should not be performed as primary analysis based on current subcluster evidence.",
    "scRNA results support cell-source localization and stromal/immune heterogeneity, not definitive disease-driving cell states.",
    "Downstream target prioritization should be anchored to bulk-derived PPNS genes and candidate genes, not unstable scRNA subclusters."
  ),
  stringsAsFactors = FALSE
)
safe_write_csv(boundary, file.path(tables_dir, "STEP6_final_interpretation_boundary.csv"))
writeLines(c(
  paste("STEP6 final interpretation boundary generated at:", Sys.time()),
  capture.output(print(boundary)),
  "",
  "Counts from strict recheck:",
  capture.output(print(robust_summary))
), file.path(logs_dir, "STEP6_final_interpretation_boundary_log.txt"))

revised_plan <- data.frame(
  module = c("trajectory", "communication", "PPI_network", "drug_prediction", "virtual_perturbation", "publication_figure"),
  workflow_status = c("SENSITIVITY_ONLY", "SENSITIVITY_ONLY", "GO_BULK_ANCHORED", "GO_BULK_ANCHORED", "CONDITIONAL", "WAIT"),
  input = c(
    "optional sensitivity only: Fibroblast subcluster 3 / 4",
    "optional sensitivity only: fibroblast-centered if required",
    "PPNS signature + high-priority bulk candidate genes",
    "prioritized PPNS / DEG / WGCNA / validation / PPI genes",
    "only genes with strong bulk support and sufficient scRNA expression coverage",
    "wait until PPI / prioritization results are complete"
  ),
  reason = c(
    "Primary scRNA subcluster support was limited after robustness checks.",
    "Sender/receiver subcluster support was limited after robustness checks.",
    "Bulk-anchored network evidence can use PPNS/candidate genes.",
    "Drug prediction is optional computational repurposing from prioritized bulk-anchored genes.",
    "Do not base virtual perturbation on unstable subclusters alone.",
    "Publication figures should reflect completed evidence modules only."
  ),
  interpretation_boundary = c(
    "Not primary mechanistic evidence; sensitivity/exploratory only.",
    "Not primary mechanistic evidence; sensitivity/exploratory only.",
    "Computational network evidence only.",
    "Computational drug repurposing hypothesis only.",
    "Virtual perturbation evidence only, not real knockout.",
    "No final mechanism figure until downstream evidence is complete."
  ),
  stringsAsFactors = FALSE
)
safe_write_csv(revised_plan, file.path(tables_dir, "revised_downstream_plan.csv"))

route <- data.frame(
  step_order = 1:6,
  revised_main_line = c(
    "Bulk discovery and PPNS construction",
    "External bulk validation",
    "Integrated scRNA projection for cell-source localization",
    "Strict subcluster robustness recheck",
    "Bulk-anchored target prioritization",
    "Optional exploratory fibroblast sensitivity analysis"
  ),
  role = c(
    "primary discovery",
    "validation",
    "cell-source annotation",
    "boundary setting",
    "main downstream prioritization",
    "sensitivity only"
  ),
  stringsAsFactors = FALSE
)
safe_write_csv(route, file.path(tables_dir, "revised_pipeline_main_line.csv"))

log_i(paste("Wrote bulk_anchored_target_prioritization_input_genes.csv with genes:", nrow(out)))
log_i(paste("High-priority genes:", paste(out$gene[out$gene_priority_level == "high"], collapse = ";")))
write(c("", capture.output(sessionInfo())), log_file, append = TRUE)

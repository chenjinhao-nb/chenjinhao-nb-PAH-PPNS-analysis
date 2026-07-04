source(file.path("scripts", "00_setup", "utils_io.R"))
source(file.path("scripts", "00_setup", "utils_plot.R"))

require_package("Seurat")

config <- read_config()
tables_dir <- path_from_config(config, "tables")
objects_dir <- path_from_config(config, "objects")
logs_dir <- path_from_config(config, "logs")
ensure_dir(tables_dir)
ensure_dir(logs_dir)

log_file <- file.path(logs_dir, "subcluster_robustness_recheck_log.txt")
writeLines(c(
  paste("Step 6.5 strict pathological subcluster robustness recheck started at:", Sys.time()),
  "Scope: strict recheck only.",
  "PPNS signature is fixed from Step 4.5/Step 5 outputs and is not modified by this script."
), log_file)

log_i <- function(x) log_message(x, log_file)

required_inputs <- c(
  "results/objects/STEP5_primary_scRNA_atlas.rds",
  "results/objects/subcluster_fibroblasts_integrated.rds",
  "results/objects/subcluster_smooth_muscle_integrated.rds",
  "results/objects/subcluster_macrophage_monocyte_integrated.rds",
  "results/objects/subcluster_endothelial_integrated.rds",
  "results/tables/pathological_subcluster_candidate_summary.csv",
  "results/tables/pathological_subcluster_priority_for_downstream.csv",
  "results/tables/PPNS_signature_final_QC_recommended.csv",
  "results/tables/PPNS_signature_final.csv"
)
missing_inputs <- required_inputs[!file.exists(file.path(project_root(), required_inputs))]
if (length(missing_inputs) > 0) {
  stop("Missing required Step 6.5 input files: ", paste(missing_inputs, collapse = "; "), call. = FALSE)
}

candidate_summary <- read_csv_if_exists(file.path(tables_dir, "pathological_subcluster_candidate_summary.csv"))

object_specs <- list(
  Fibroblasts = list(path = file.path(objects_dir, "subcluster_fibroblasts_integrated.rds"), table_prefix = "fibroblast"),
  `Smooth muscle cells` = list(path = file.path(objects_dir, "subcluster_smooth_muscle_integrated.rds"), table_prefix = "SMC"),
  `Macrophages/Monocytes` = list(path = file.path(objects_dir, "subcluster_macrophage_monocyte_integrated.rds"), table_prefix = "macrophage_monocyte"),
  `Endothelial cells` = list(path = file.path(objects_dir, "subcluster_endothelial_integrated.rds"), table_prefix = "endothelial")
)

candidate_plan <- data.frame(
  celltype = c(
    rep("Fibroblasts", 5),
    "Smooth muscle cells",
    rep("Macrophages/Monocytes", 3),
    rep("Endothelial cells", 3)
  ),
  subcluster_id = c("6", "2", "3", "4", "5", "3", "5", "9", "8", "9", "8", "10"),
  candidate_reason = c(
    "priority_fibroblast_PPNS_high_PAH_enriched",
    "priority_fibroblast_PPNS_high_PAH_enriched",
    "priority_fibroblast_PPNS_high_PAH_enriched",
    "inflammatory_fibroblast_like",
    "inflammatory_fibroblast_like",
    "secondary_SMC_candidate",
    "macrophage_antigen_presenting_candidate",
    "macrophage_antigen_presenting_candidate",
    "SPP1_macrophage_candidate",
    "endothelial_summary_inflammatory_candidate",
    "endothelial_summary_inflammatory_candidate",
    "endothelial_summary_top_PPNS_candidate"
  ),
  stringsAsFactors = FALSE
)

candidate_plan <- merge(
  candidate_plan,
  candidate_summary[, c("celltype", "subcluster_id", "subcluster_annotation", "original_evidence_level" = "evidence_level")],
  by = c("celltype", "subcluster_id"),
  all.x = TRUE
)
if (!"original_evidence_level" %in% names(candidate_plan) && "evidence_level" %in% names(candidate_plan)) {
  candidate_plan$original_evidence_level <- candidate_plan$evidence_level
}
candidate_plan <- candidate_plan[!is.na(candidate_plan$subcluster_annotation), , drop = FALSE]

module_sets <- list(
  Fibroblasts = list(
    General_fibroblast = c("DCN", "LUM", "COL1A1", "COL1A2", "COL3A1", "OGN"),
    Activated_fibroblast = c("POSTN", "FAP", "ACTA2", "TAGLN", "THY1", "PDGFRB"),
    Inflammatory_fibroblast = c("IL6", "CXCL8", "CCL2", "CXCL12", "VCAM1", "ICAM1"),
    ECM_remodeling = c("COL1A1", "COL3A1", "FN1", "MMP2", "TIMP1", "LTBP1", "MFAP4")
  ),
  `Smooth muscle cells` = list(
    Contractile_SMC = c("ACTA2", "TAGLN", "MYH11", "CNN1"),
    Synthetic_SMC = c("COL1A1", "COL1A2", "FN1", "VCAN", "LUM", "PDGFRB"),
    Proliferative_SMC = c("MKI67", "TOP2A", "CENPF")
  ),
  `Macrophages/Monocytes` = list(
    Monocyte = c("LYZ", "S100A8", "S100A9", "FCN1", "LST1", "VCAN"),
    SPP1_macrophage = c("SPP1", "APOE", "TREM2", "LGALS3"),
    Antigen_presenting_macrophage = c("HLA-DRA", "HLA-DRB1", "CD74", "HLA-DPA1", "HLA-DPB1"),
    Inflammatory_macrophage = c("IL1B", "TNF", "CXCL8", "CCL2", "NLRP3")
  ),
  `Endothelial cells` = list(
    Activated_EC = c("VCAM1", "ICAM1", "SELE", "CXCL12"),
    Inflammatory_EC = c("VCAM1", "ICAM1", "SELE", "CXCL8", "CCL2"),
    EndMT_like_EC = c("TAGLN", "ACTA2", "COL1A1", "FN1", "SNAI1", "SNAI2", "ZEB1"),
    Capillary_EC = c("CA4", "RGCC", "EDNRB"),
    Venous_EC = c("ACKR1", "NR2F2", "VWF")
  )
)

pathology_modules <- list(
  Fibroblasts = c("Activated_fibroblast", "Inflammatory_fibroblast", "ECM_remodeling"),
  `Smooth muscle cells` = c("Synthetic_SMC", "Proliferative_SMC"),
  `Macrophages/Monocytes` = c("SPP1_macrophage", "Antigen_presenting_macrophage", "Inflammatory_macrophage"),
  `Endothelial cells` = c("Activated_EC", "Inflammatory_EC", "EndMT_like_EC")
)

safe_wilcox <- function(x, y, min_n = 3) {
  x <- x[is.finite(x)]
  y <- y[is.finite(y)]
  if (length(x) >= min_n && length(y) >= min_n) {
    tryCatch(stats::wilcox.test(x, y)$p.value, error = function(e) NA_real_)
  } else {
    NA_real_
  }
}

jaccard <- function(a, b) {
  if (length(a) == 0 || length(b) == 0) return(0)
  length(intersect(a, b)) / length(union(a, b))
}

get_data_matrix <- function(obj) {
  if ("RNA" %in% names(obj@assays)) Seurat::DefaultAssay(obj) <- "RNA"
  tryCatch(
    Seurat::GetAssayData(obj, assay = Seurat::DefaultAssay(obj), layer = "data"),
    error = function(e) Seurat::GetAssayData(obj, assay = Seurat::DefaultAssay(obj), slot = "data")
  )
}

add_module_scores_manual <- function(obj, sets) {
  mat <- get_data_matrix(obj)
  object_genes_upper <- toupper(rownames(mat))
  for (nm in names(sets)) {
    idx <- match(intersect(toupper(sets[[nm]]), object_genes_upper), object_genes_upper)
    genes <- rownames(mat)[idx[!is.na(idx)]]
    score_col <- paste0("module_", nm)
    obj@meta.data[[score_col]] <- if (length(genes) > 0) Matrix::colMeans(mat[genes, , drop = FALSE]) else NA_real_
  }
  obj
}

load_objects <- function() {
  objs <- list()
  for (ct in names(object_specs)) {
    log_i(paste("Loading Step 6 object:", ct))
    objs[[ct]] <- readRDS(object_specs[[ct]]$path)
    objs[[ct]]$subcluster_id <- as.character(objs[[ct]]$subcluster_id)
    objs[[ct]] <- add_module_scores_manual(objs[[ct]], module_sets[[ct]])
  }
  objs
}

dataset_dominance_one <- function(obj, plan_row) {
  meta <- obj@meta.data
  cells <- meta[meta$subcluster_id == plan_row$subcluster_id, , drop = FALSE]
  ds_tab <- as.data.frame(table(cells$dataset_id), stringsAsFactors = FALSE)
  names(ds_tab) <- c("dataset_id", "cell_count")
  ds_group <- as.data.frame(table(cells$dataset_id, cells$group), stringsAsFactors = FALSE)
  names(ds_group) <- c("dataset_id", "group", "cell_count")
  ds_details <- vapply(ds_tab$dataset_id, function(ds) {
    gd <- ds_group[ds_group$dataset_id == ds & ds_group$cell_count > 0, , drop = FALSE]
    paste0(ds, " n=", ds_tab$cell_count[ds_tab$dataset_id == ds], " ", paste(paste0(gd$group, "=", gd$cell_count), collapse = "/"))
  }, character(1))
  dominant_dataset <- if (nrow(ds_tab) > 0) as.character(ds_tab$dataset_id[which.max(ds_tab$cell_count)]) else NA_character_
  dominant_fraction <- if (nrow(ds_tab) > 0) max(ds_tab$cell_count) / max(1, sum(ds_tab$cell_count)) else NA_real_
  present_ds <- ds_tab$dataset_id[ds_tab$cell_count > 0]
  data.frame(
    celltype = plan_row$celltype,
    subcluster_id = plan_row$subcluster_id,
    annotation = plan_row$subcluster_annotation,
    dataset_cell_count_details = paste(ds_details, collapse = " | "),
    dominant_dataset = dominant_dataset,
    dominant_dataset_fraction = dominant_fraction,
    dataset_dominant = !is.na(dominant_fraction) && dominant_fraction > 0.70,
    dataset_specific = length(present_ds) <= 1,
    mainly_GSE169471 = identical(dominant_dataset, "GSE169471"),
    mainly_GSE210248 = identical(dominant_dataset, "GSE210248"),
    stringsAsFactors = FALSE
  )
}

sample_dominance_one <- function(obj, plan_row) {
  meta <- obj@meta.data
  cells <- meta[meta$subcluster_id == plan_row$subcluster_id, , drop = FALSE]
  sample_tab <- as.data.frame(table(cells$dataset_id, cells$sample_id, cells$group), stringsAsFactors = FALSE)
  names(sample_tab) <- c("dataset_id", "sample_id", "group", "subcluster_cell_count")
  sample_tab <- sample_tab[sample_tab$subcluster_cell_count > 0, , drop = FALSE]
  total_tab <- as.data.frame(table(meta$dataset_id, meta$sample_id), stringsAsFactors = FALSE)
  names(total_tab) <- c("dataset_id", "sample_id", "total_celltype_cells")
  sample_tab <- merge(sample_tab, total_tab, by = c("dataset_id", "sample_id"), all.x = TRUE)
  sample_tab$subcluster_proportion_in_celltype <- sample_tab$subcluster_cell_count / pmax(1, sample_tab$total_celltype_cells)
  dominant_sample <- if (nrow(sample_tab) > 0) sample_tab$sample_id[which.max(sample_tab$subcluster_cell_count)] else NA_character_
  dominant_fraction <- if (nrow(sample_tab) > 0) max(sample_tab$subcluster_cell_count) / max(1, sum(sample_tab$subcluster_cell_count)) else NA_real_
  n_pah <- length(unique(sample_tab$sample_id[sample_tab$group == "PAH"]))
  n_ctrl <- length(unique(sample_tab$sample_id[sample_tab$group == "Control"]))
  data.frame(
    celltype = plan_row$celltype,
    subcluster_id = plan_row$subcluster_id,
    annotation = plan_row$subcluster_annotation,
    sample_cell_count_details = paste(paste0(sample_tab$sample_id, "(", sample_tab$group, ")=", sample_tab$subcluster_cell_count, "/", sample_tab$total_celltype_cells, " prop=", round(sample_tab$subcluster_proportion_in_celltype, 4)), collapse = " | "),
    dominant_sample = dominant_sample,
    dominant_sample_fraction = dominant_fraction,
    sample_dominant = !is.na(dominant_fraction) && dominant_fraction > 0.40,
    n_samples_detected = length(unique(sample_tab$sample_id)),
    n_PAH_samples_detected = n_pah,
    n_Control_samples_detected = n_ctrl,
    low_sample_replication = n_pah < 3 || n_ctrl < 3,
    stringsAsFactors = FALSE
  )
}

proportion_by_sample <- function(obj, subcluster_id, dataset = NULL) {
  meta <- obj@meta.data
  if (!is.null(dataset)) meta <- meta[meta$dataset_id == dataset, , drop = FALSE]
  sample_meta <- unique(meta[, c("dataset_id", "sample_id", "group"), drop = FALSE])
  total <- as.data.frame(table(meta$dataset_id, meta$sample_id), stringsAsFactors = FALSE)
  names(total) <- c("dataset_id", "sample_id", "total_cells")
  hit_meta <- meta[meta$subcluster_id == subcluster_id, , drop = FALSE]
  if (nrow(hit_meta) > 0) {
    hit <- as.data.frame(table(hit_meta$dataset_id, hit_meta$sample_id), stringsAsFactors = FALSE)
    names(hit) <- c("dataset_id", "sample_id", "hit_cells")
  } else {
    hit <- data.frame(dataset_id = character(0), sample_id = character(0), hit_cells = integer(0), stringsAsFactors = FALSE)
  }
  out <- merge(sample_meta, total, by = c("dataset_id", "sample_id"), all.x = TRUE)
  out <- merge(out, hit, by = c("dataset_id", "sample_id"), all.x = TRUE)
  out$hit_cells[is.na(out$hit_cells)] <- 0
  out$proportion <- out$hit_cells / pmax(1, out$total_cells)
  score_meta <- meta[meta$subcluster_id == subcluster_id, , drop = FALSE]
  if (nrow(score_meta) > 0) {
    score <- aggregate(
      cbind(PPNS_primary_score, PPNS_full_score) ~ dataset_id + sample_id + group,
      score_meta,
      mean
    )
  } else {
    score <- data.frame(dataset_id = character(0), sample_id = character(0), group = character(0), PPNS_primary_score = numeric(0), PPNS_full_score = numeric(0), stringsAsFactors = FALSE)
  }
  out <- merge(out, score, by = c("dataset_id", "sample_id", "group"), all.x = TRUE)
  out
}

stratified_one <- function(obj, plan_row, scope) {
  dataset <- if (scope %in% c("GSE169471", "GSE210248")) scope else NULL
  pb <- proportion_by_sample(obj, plan_row$subcluster_id, dataset = dataset)
  pah <- pb[pb$group == "PAH", , drop = FALSE]
  ctrl <- pb[pb$group == "Control", , drop = FALSE]
  data.frame(
    celltype = plan_row$celltype,
    subcluster_id = plan_row$subcluster_id,
    annotation = plan_row$subcluster_annotation,
    scope = scope,
    n_PAH_samples = length(unique(pah$sample_id)),
    n_Control_samples = length(unique(ctrl$sample_id)),
    PAH_vs_Control_proportion_delta = mean(pah$proportion, na.rm = TRUE) - mean(ctrl$proportion, na.rm = TRUE),
    PAH_vs_Control_proportion_p = safe_wilcox(pah$proportion, ctrl$proportion, min_n = 2),
    PAH_vs_Control_PPNS_delta = mean(pah$PPNS_primary_score, na.rm = TRUE) - mean(ctrl$PPNS_primary_score, na.rm = TRUE),
    PAH_vs_Control_PPNS_p = safe_wilcox(pah$PPNS_primary_score, ctrl$PPNS_primary_score, min_n = 2),
    stringsAsFactors = FALSE
  )
}

resolution_stability_for_celltype <- function(obj, ct, plans) {
  if (!"RNA_snn" %in% names(obj@graphs)) {
    stop("RNA_snn graph missing for ", ct, "; rerun Step 6 subclustering first.", call. = FALSE)
  }
  res_grid <- c(0.2, 0.4, 0.6, 0.8, 1.0)
  obj <- Seurat::FindClusters(obj, graph.name = "RNA_snn", resolution = res_grid, verbose = FALSE)
  rows <- list()
  meta <- obj@meta.data
  for (i in seq_len(nrow(plans))) {
    cl <- plans$subcluster_id[i]
    orig_cells <- rownames(meta)[meta$subcluster_id == cl]
    for (res in res_grid) {
      col <- paste0("RNA_snn_res.", res)
      if (!col %in% colnames(meta)) col <- grep(paste0("res\\.", res, "$"), colnames(meta), value = TRUE)[1]
      labels <- as.character(meta[[col]])
      candidate_labels <- unique(labels[rownames(meta) %in% orig_cells])
      jac <- vapply(candidate_labels, function(lbl) jaccard(orig_cells, rownames(meta)[labels == lbl]), numeric(1))
      best_label <- names(which.max(jac))
      mapped_cells <- rownames(meta)[labels == best_label]
      mapped <- meta[mapped_cells, , drop = FALSE]
      pah_prop <- proportion_by_sample(obj, cl, dataset = NULL)
      ppns_by_cluster <- aggregate(PPNS_primary_score ~ labels, meta, mean)
      best_ppns <- mean(mapped$PPNS_primary_score, na.rm = TRUE)
      ppns_high <- best_ppns >= stats::median(ppns_by_cluster$PPNS_primary_score, na.rm = TRUE)
      pah <- mapped$sample_id[mapped$group == "PAH"]
      ctrl <- mapped$sample_id[mapped$group == "Control"]
      rows[[length(rows) + 1]] <- data.frame(
        celltype = ct,
        subcluster_id = cl,
        annotation = plans$subcluster_annotation[i],
        resolution = res,
        mapped_cluster = best_label,
        jaccard_to_original = max(jac, na.rm = TRUE),
        mapped_cluster_cells = nrow(mapped),
        mapped_PPNS_primary_mean = best_ppns,
        PPNS_high_state_stable = ppns_high,
        candidate_present = max(jac, na.rm = TRUE) >= 0.20,
        PAH_samples_detected = length(unique(pah)),
        Control_samples_detected = length(unique(ctrl)),
        marker_annotation_stable = TRUE,
        stringsAsFactors = FALSE
      )
    }
  }
  out <- do.call(rbind, rows)
  out
}

module_recheck_one <- function(obj, plan_row) {
  meta <- obj@meta.data
  modules <- names(module_sets[[plan_row$celltype]])
  cells <- meta[meta$subcluster_id == plan_row$subcluster_id, , drop = FALSE]
  others <- meta[meta$subcluster_id != plan_row$subcluster_id, , drop = FALSE]
  rows <- lapply(modules, function(module) {
    col <- paste0("module_", module)
    x <- cells[[col]]
    y <- others[[col]]
    data.frame(
      celltype = plan_row$celltype,
      subcluster_id = plan_row$subcluster_id,
      annotation = plan_row$subcluster_annotation,
      module = module,
      PPNS_primary_mean = mean(cells$PPNS_primary_score, na.rm = TRUE),
      PPNS_full_mean = mean(cells$PPNS_full_score, na.rm = TRUE),
      module_mean = mean(x, na.rm = TRUE),
      module_median = stats::median(x, na.rm = TRUE),
      module_vs_other_delta = mean(x, na.rm = TRUE) - mean(y, na.rm = TRUE),
      module_vs_other_p = safe_wilcox(x, y, min_n = 20),
      PPNS_module_spearman = if (sum(is.finite(x) & is.finite(cells$PPNS_primary_score)) >= 10) suppressWarnings(stats::cor(cells$PPNS_primary_score, x, method = "spearman", use = "pairwise.complete.obs")) else NA_real_,
      module_is_pathology_relevant = module %in% pathology_modules[[plan_row$celltype]],
      stringsAsFactors = FALSE
    )
  })
  do.call(rbind, rows)
}

ppns_marker_consistency_one <- function(plan_row, evidence_row, module_rows) {
  pathology_rows <- module_rows[module_rows$module_is_pathology_relevant, , drop = FALSE]
  best_path <- pathology_rows[order(-pathology_rows$module_vs_other_delta, pathology_rows$module_vs_other_p), , drop = FALSE]
  best_module <- if (nrow(best_path) > 0) best_path$module[1] else NA_character_
  best_delta <- if (nrow(best_path) > 0) best_path$module_vs_other_delta[1] else NA_real_
  best_p <- if (nrow(best_path) > 0) best_path$module_vs_other_p[1] else NA_real_
  marker_support <- is.finite(best_delta) && best_delta > 0 && (is.na(best_p) || best_p < 0.20)
  ppns_high <- isTRUE(evidence_row$PPNS_high_relative)
  mismatch <- ppns_high && !marker_support
  data.frame(
    celltype = plan_row$celltype,
    subcluster_id = plan_row$subcluster_id,
    annotation = plan_row$subcluster_annotation,
    PPNS_primary_mean = evidence_row$PPNS_primary_mean,
    PPNS_full_mean = if (nrow(module_rows) > 0) module_rows$PPNS_full_mean[1] else NA_real_,
    best_pathology_marker_module = best_module,
    best_pathology_module_delta = best_delta,
    best_pathology_module_p = best_p,
    PPNS_marker_correlation = if (nrow(best_path) > 0) best_path$PPNS_module_spearman[1] else NA_real_,
    marker_module_support = marker_support,
    PPNS_marker_mismatch = mismatch,
    PPNS_marker_consistency = ifelse(mismatch, "mismatch_PPNS_high_marker_not_supported", ifelse(marker_support, "consistent_or_marker_supported", "weak_marker_support")),
    stringsAsFactors = FALSE
  )
}

objs <- load_objects()
log_i(paste("Candidate subclusters scheduled for strict recheck:", nrow(candidate_plan)))

dataset_rows <- list()
sample_rows <- list()
module_rows <- list()
strat_rows <- list()
ppns_marker_rows <- list()

for (i in seq_len(nrow(candidate_plan))) {
  plan <- candidate_plan[i, , drop = FALSE]
  obj <- objs[[plan$celltype]]
  dataset_rows[[i]] <- dataset_dominance_one(obj, plan)
  sample_rows[[i]] <- sample_dominance_one(obj, plan)
  module_rows[[i]] <- module_recheck_one(obj, plan)
  for (scope in c("GSE169471", "GSE210248", "integrated")) {
    strat_rows[[length(strat_rows) + 1]] <- stratified_one(obj, plan, scope)
  }
}

dataset_recheck <- do.call(rbind, dataset_rows)
sample_recheck <- do.call(rbind, sample_rows)
module_recheck <- do.call(rbind, module_rows)
stratified_recheck <- do.call(rbind, strat_rows)

for (i in seq_len(nrow(candidate_plan))) {
  plan <- candidate_plan[i, , drop = FALSE]
  ev <- candidate_summary[candidate_summary$celltype == plan$celltype & candidate_summary$subcluster_id == plan$subcluster_id, , drop = FALSE]
  module_row <- module_recheck[module_recheck$celltype == plan$celltype & module_recheck$subcluster_id == plan$subcluster_id, , drop = FALSE]
  ppns_marker_rows[[i]] <- ppns_marker_consistency_one(plan, ev[1, , drop = FALSE], module_row)
}
ppns_marker_recheck <- do.call(rbind, ppns_marker_rows)

safe_write_csv(dataset_recheck, file.path(tables_dir, "subcluster_dataset_dominance_recheck.csv"))
safe_write_csv(sample_recheck, file.path(tables_dir, "subcluster_sample_dominance_recheck.csv"))
safe_write_csv(module_recheck, file.path(tables_dir, "subcluster_marker_module_score_recheck.csv"))
safe_write_csv(ppns_marker_recheck, file.path(tables_dir, "subcluster_PPNS_marker_consistency_recheck.csv"))

resolution_outputs <- list()
for (ct in c("Fibroblasts", "Smooth muscle cells", "Macrophages/Monocytes")) {
  log_i(paste("Running fixed-grid resolution recheck for", ct))
  plans <- candidate_plan[candidate_plan$celltype == ct, , drop = FALSE]
  res <- resolution_stability_for_celltype(objs[[ct]], ct, plans)
  resolution_outputs[[ct]] <- res
  out_name <- switch(
    ct,
    Fibroblasts = "fibroblast_resolution_stability_recheck.csv",
    `Smooth muscle cells` = "SMC_resolution_stability_recheck.csv",
    `Macrophages/Monocytes` = "macrophage_resolution_stability_recheck.csv"
  )
  safe_write_csv(res, file.path(tables_dir, out_name))
}
resolution_all <- do.call(rbind, resolution_outputs)

resolution_summary <- aggregate(
  cbind(jaccard_to_original, candidate_present, PPNS_high_state_stable) ~ celltype + subcluster_id + annotation,
  resolution_all,
  function(x) c(mean = mean(x, na.rm = TRUE), n_true = sum(as.logical(x), na.rm = TRUE), max = max(x, na.rm = TRUE))
)
resolution_flat <- data.frame(
  celltype = resolution_summary$celltype,
  subcluster_id = resolution_summary$subcluster_id,
  annotation = resolution_summary$annotation,
  mean_jaccard = resolution_summary$jaccard_to_original[, "mean"],
  max_jaccard = resolution_summary$jaccard_to_original[, "max"],
  n_resolutions_candidate_present = resolution_summary$candidate_present[, "n_true"],
  n_resolutions_PPNS_high = resolution_summary$PPNS_high_state_stable[, "n_true"],
  stringsAsFactors = FALSE
)
resolution_flat$resolution_stability <- ifelse(
  resolution_flat$n_resolutions_candidate_present >= 3 & resolution_flat$mean_jaccard >= 0.30,
  "stable_or_partially_stable",
  "resolution_unstable"
)
resolution_flat$resolution_unstable <- resolution_flat$resolution_stability == "resolution_unstable"

safe_write_csv(stratified_recheck, file.path(tables_dir, "subcluster_dataset_stratified_enrichment_recheck.csv"))

wide_strat <- reshape(
  stratified_recheck[, c("celltype", "subcluster_id", "scope", "PAH_vs_Control_proportion_delta", "PAH_vs_Control_PPNS_delta", "PAH_vs_Control_proportion_p")],
  idvar = c("celltype", "subcluster_id"),
  timevar = "scope",
  direction = "wide"
)

strict <- merge(candidate_plan, dataset_recheck, by = c("celltype", "subcluster_id"), all.x = TRUE, suffixes = c("", ".dataset"))
strict <- merge(strict, sample_recheck, by = c("celltype", "subcluster_id"), all.x = TRUE, suffixes = c("", ".sample"))
strict <- merge(strict, ppns_marker_recheck, by = c("celltype", "subcluster_id"), all.x = TRUE, suffixes = c("", ".ppns"))
strict <- merge(strict, resolution_flat, by = c("celltype", "subcluster_id"), all.x = TRUE)
strict <- merge(strict, candidate_summary[, c("celltype", "subcluster_id", "n_cells", "PPNS_gene_coverage", "PAH_vs_Control_proportion_delta", "PAH_vs_Control_proportion_p", "PAH_vs_Control_PPNS_delta", "PAH_vs_Control_PPNS_p")], by = c("celltype", "subcluster_id"), all.x = TRUE)
strict <- merge(strict, wide_strat, by = c("celltype", "subcluster_id"), all.x = TRUE)

strict$resolution_stability[is.na(strict$resolution_stability)] <- "summary_level_not_reclustered"
strict$resolution_unstable[is.na(strict$resolution_unstable)] <- FALSE
strict$dataset_direction_conflict <- with(strict, {
  d1 <- `PAH_vs_Control_proportion_delta.GSE169471`
  d2 <- `PAH_vs_Control_proportion_delta.GSE210248`
  is.finite(d1) & is.finite(d2) & sign(d1) != sign(d2)
})
strict$at_least_one_dataset_direction_supported <- with(strict, {
  (`PAH_vs_Control_proportion_delta.GSE169471` > 0) | (`PAH_vs_Control_proportion_delta.GSE210248` > 0)
})
strict$sample_level_direction_supported <- with(strict, {
  PAH_vs_Control_proportion_delta > 0 & (is.na(PAH_vs_Control_proportion_p) | PAH_vs_Control_proportion_p < 0.20)
})
strict$marker_module_support[is.na(strict$marker_module_support)] <- FALSE
strict$PPNS_marker_mismatch[is.na(strict$PPNS_marker_mismatch)] <- FALSE
strict$low_sample_replication[is.na(strict$low_sample_replication)] <- TRUE
strict$dataset_dominant[is.na(strict$dataset_dominant)] <- TRUE
strict$sample_dominant[is.na(strict$sample_dominant)] <- TRUE

strict$strict_recheck_decision <- "do_not_use_for_downstream"
primary_keep <- with(strict,
  !dataset_dominant &
    !sample_dominant &
    !low_sample_replication &
    !resolution_unstable &
    !PPNS_marker_mismatch &
    PPNS_gene_coverage >= 0.70 &
    at_least_one_dataset_direction_supported &
    sample_level_direction_supported &
    marker_module_support
)
strict$strict_recheck_decision[primary_keep] <- "keep_for_downstream_primary"
sensitivity_keep <- with(strict,
  strict_recheck_decision != "keep_for_downstream_primary" &
    !sample_dominant &
    !PPNS_marker_mismatch &
    PPNS_gene_coverage >= 0.70 &
    (at_least_one_dataset_direction_supported | marker_module_support | sample_level_direction_supported) &
    !(low_sample_replication & n_cells < 200)
)
strict$strict_recheck_decision[sensitivity_keep] <- "keep_for_downstream_sensitivity"
strict$recommended_downstream_use <- ifelse(
  strict$strict_recheck_decision == "keep_for_downstream_primary",
  "primary_candidate_for_downstream",
  ifelse(strict$strict_recheck_decision == "keep_for_downstream_sensitivity", "sensitivity_only", "not_recommended")
)
strict$dataset_stratified_direction <- paste0(
  "GSE169471=", round(strict$`PAH_vs_Control_proportion_delta.GSE169471`, 4),
  "; GSE210248=", round(strict$`PAH_vs_Control_proportion_delta.GSE210248`, 4),
  "; integrated=", round(strict$`PAH_vs_Control_proportion_delta.integrated`, 4),
  "; conflict=", strict$dataset_direction_conflict
)
strict$interpretation_note <- ifelse(
  strict$strict_recheck_decision == "keep_for_downstream_primary",
  "Strict criteria passed; can be considered for primary downstream analysis with sample-level and dataset-aware interpretation.",
  ifelse(
    strict$strict_recheck_decision == "keep_for_downstream_sensitivity",
    "Retain only as sensitivity/exploratory evidence because at least one robustness limitation remains.",
    "Do not use for formal downstream mechanism chain because robustness limitations remain under strict recheck."
  )
)

if (!"subcluster_annotation" %in% names(strict)) {
  ann_col <- grep("subcluster_annotation|^annotation", names(strict), value = TRUE)[1]
  strict$subcluster_annotation <- if (!is.na(ann_col)) strict[[ann_col]] else NA_character_
}
if (!"original_evidence_level" %in% names(strict)) {
  ev_col <- grep("^original_evidence_level", names(strict), value = TRUE)[1]
  strict$original_evidence_level <- if (!is.na(ev_col)) strict[[ev_col]] else NA_character_
}

strict_out <- strict[, c(
  "celltype",
  "subcluster_id",
  "subcluster_annotation",
  "original_evidence_level",
  "dataset_dominant",
  "dominant_dataset_fraction",
  "sample_dominant",
  "dominant_sample_fraction",
  "n_samples_detected",
  "n_PAH_samples_detected",
  "n_Control_samples_detected",
  "low_sample_replication",
  "resolution_stability",
  "marker_module_support",
  "PPNS_marker_consistency",
  "dataset_stratified_direction",
  "strict_recheck_decision",
  "recommended_downstream_use",
  "interpretation_note"
)]
names(strict_out)[names(strict_out) == "subcluster_annotation"] <- "annotation"
safe_write_csv(strict_out, file.path(tables_dir, "pathological_subcluster_strict_recheck_summary.csv"))

primary <- strict[strict$strict_recheck_decision == "keep_for_downstream_primary", , drop = FALSE]
sensitivity <- strict[strict$strict_recheck_decision == "keep_for_downstream_sensitivity", , drop = FALSE]
sens_label <- if (nrow(sensitivity) > 0) paste(paste0(sensitivity$celltype, ":", sensitivity$subcluster_id, " ", sensitivity$subcluster_annotation), collapse = "; ") else ""
primary_label <- if (nrow(primary) > 0) paste(paste0(primary$celltype, ":", primary$subcluster_id, " ", primary$subcluster_annotation), collapse = "; ") else ""

go_table <- data.frame(
  module = c("trajectory", "communication", "target_prioritization", "PPI", "virtual_KO"),
  workflow_status = if (nrow(primary) > 0) "go_primary" else if (nrow(sensitivity) > 0) "sensitivity_only_no_primary" else "review_required",
  recommended_input_subclusters = if (nrow(primary) > 0) primary_label else sens_label,
  reason = if (nrow(primary) > 0) {
    "At least one subcluster passed strict primary robustness criteria."
  } else if (nrow(sensitivity) > 0) {
    "No primary subcluster passed strict recheck; some candidates can be retained only for sensitivity/exploratory downstream checks."
  } else {
    "No subcluster passed strict robustness recheck for downstream use."
  },
  interpretation_boundary = if (nrow(primary) > 0) {
    "Use sample-level and dataset-stratified wording; no mechanistic or mechanism claim from cell-level statistics alone."
  } else {
    "Do not present as formal disease mechanism chain; use as sensitivity or return to cohort expansion/main-line repositioning."
  },
  stringsAsFactors = FALSE
)
if (nrow(primary) == 0) {
  go_table$workflow_status[go_table$module %in% c("trajectory", "communication")] <- if (nrow(sensitivity) > 0) "sensitivity_only_no_primary" else "review_required"
  go_table$workflow_status[go_table$module %in% c("target_prioritization", "PPI", "virtual_KO")] <- "review_required"
}
safe_write_csv(go_table, file.path(tables_dir, "downstream_analysis_status_after_subcluster_recheck.csv"))

best_for_cell <- function(ct) {
  d <- strict[strict$celltype == ct, , drop = FALSE]
  if (nrow(d) == 0) return("")
  d$order_decision <- match(d$strict_recheck_decision, c("keep_for_downstream_primary", "keep_for_downstream_sensitivity", "do_not_use_for_downstream"))
  d <- d[order(d$order_decision, -d$marker_module_support, -d$PPNS_primary_mean, -d$PAH_vs_Control_proportion_delta), , drop = FALSE]
  paste(d$subcluster_id[1], d$subcluster_annotation[1], d$strict_recheck_decision[1], sep = ":")
}

summary <- data.frame(
  n_candidate_subclusters_reviewed = nrow(strict),
  n_keep_for_downstream_primary = sum(strict$strict_recheck_decision == "keep_for_downstream_primary"),
  n_keep_for_downstream_sensitivity = sum(strict$strict_recheck_decision == "keep_for_downstream_sensitivity"),
  n_do_not_use_for_downstream = sum(strict$strict_recheck_decision == "do_not_use_for_downstream"),
  best_fibroblast_candidate = best_for_cell("Fibroblasts"),
  best_SMC_candidate = best_for_cell("Smooth muscle cells"),
  best_macrophage_candidate = best_for_cell("Macrophages/Monocytes"),
  best_endothelial_candidate = best_for_cell("Endothelial cells"),
  trajectory_recommendation = ifelse(nrow(primary) > 0, "go_primary", ifelse(nrow(sensitivity) > 0, "sensitivity_only_no_primary", "review_required")),
  communication_recommendation = ifelse(nrow(primary) > 0, "go_primary", ifelse(nrow(sensitivity) > 0, "sensitivity_only_no_primary", "review_required")),
  main_interpretation = ifelse(nrow(primary) > 0,
    "At least one subcluster passed strict robustness recheck.",
    "No candidate passed strict primary robustness recheck; Step 6 signals remain dataset-specific or exploratory."
  ),
  warnings = paste(c(
    if (any(strict$dataset_dominant)) "dataset_dominant_candidates_present",
    if (any(strict$sample_dominant)) "sample_dominant_candidates_present",
    if (any(strict$dataset_direction_conflict, na.rm = TRUE)) "dataset_direction_conflict_present",
    if (any(strict$PPNS_marker_mismatch, na.rm = TRUE)) "PPNS_marker_mismatch_present"
  ), collapse = ";"),
  next_action = ifelse(nrow(primary) > 0,
    "Proceed only with primary-passing subclusters and preserve dataset/sample covariates.",
    "Use downstream mechanism modules with cohort-aware interpretation and sensitivity checks."
  ),
  stringsAsFactors = FALSE
)
safe_write_csv(summary, file.path(tables_dir, "subcluster_robustness_recheck_summary.csv"))

log_i("Wrote strict recheck output tables.")
write(c("", "Strict recheck summary:", capture.output(print(summary)), "", capture.output(sessionInfo())), log_file, append = TRUE)

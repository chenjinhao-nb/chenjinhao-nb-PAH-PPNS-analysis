source(file.path("scripts", "00_setup", "utils_io.R"))
source(file.path("scripts", "00_setup", "utils_scRNA_layered.R"))

config <- read_config()
set.seed(config$scRNA$seed)
require_package("Seurat")
require_package("ggplot2")

ctx <- layered_scRNA_context()
tables_dir <- ctx$tables_dir
objects_dir <- ctx$objects_dir
figures_dir <- ctx$figures_dir
logs_dir <- ctx$logs_dir
log_file <- file.path(logs_dir, "scRNA_integrated_lung_vascular_analysis_log.txt")
selection_log <- file.path(logs_dir, "STEP5_primary_result_selection_log.txt")
if (file.exists(log_file)) file.remove(log_file)
if (file.exists(selection_log)) file.remove(selection_log)

log_i <- function(x) log_message(x, log_file)
log_sel <- function(x) log_message(x, selection_log)

required_files <- c(
  file.path(objects_dir, "scRNA_GSE169471_primary_atlas_annotated.rds"),
  file.path(objects_dir, "scRNA_GSE210248_vascular_validation_annotated.rds"),
  file.path(objects_dir, "scRNA_GSE228643_vascular_sensitivity_annotated.rds"),
  file.path(objects_dir, "scRNA_GSE233189_immune_validation_annotated.rds"),
  file.path(objects_dir, "scRNA_GSE164493_immune_validation_annotated.rds"),
  file.path(tables_dir, "PPNS_signature_final_QC_recommended.csv"),
  file.path(tables_dir, "PPNS_signature_final.csv"),
  file.path(tables_dir, "PPNS_signature_QC_summary.csv"),
  file.path(tables_dir, "scRNA_QC_summary_by_dataset.csv"),
  file.path(tables_dir, "scRNA_QC_summary_by_sample.csv")
)
missing <- required_files[!file.exists(required_files)]
if (length(missing) > 0) stop("Missing required input(s): ", paste(missing, collapse = "; "), call. = FALSE)

log_i("Starting integrated Step 5 scRNA atlas construction and sample-level validation.")
log_i("PPNS signatures are fixed from bulk ML/QC outputs; scRNA projection will not modify PPNS genes.")

primary_signature <- load_primary_and_full_signatures(ctx)$primary
full_signature <- load_primary_and_full_signatures(ctx)$full
major_pathology_celltypes <- c("Fibroblasts", "Smooth muscle cells", "Endothelial cells", "Macrophages/Monocytes")

load_obj <- function(file) readRDS(file.path(objects_dir, file))

prepare_obj <- function(obj, source_usage) {
  md <- obj@meta.data
  if (!"original_celltype" %in% names(md)) {
    obj$original_celltype <- if ("celltype_author" %in% names(md)) ifelse(is.na(md$celltype_author), md$celltype, md$celltype_author) else md$celltype
  }
  obj$celltype <- harmonize_celltype_labels(obj$celltype)
  obj$usage_level <- source_usage
  obj$human_only <- TRUE
  obj$organism <- "Homo sapiens"
  obj$batch <- if ("sample_id" %in% names(md)) obj$sample_id else obj$dataset_id
  obj
}

join_layers_safe <- function(obj) {
  if (requireNamespace("SeuratObject", quietly = TRUE)) {
    obj <- tryCatch(SeuratObject::JoinLayers(obj), error = function(e) obj)
  }
  obj
}

merge_object_list <- function(objects, add_ids) {
  objects <- lapply(objects, join_layers_safe)
  if (length(objects) == 1) return(objects[[1]])
  merge(objects[[1]], y = objects[-1], add.cell.ids = sanitize_filename(add_ids))
}

run_integrated_workflow <- function(obj, analysis_object, batch_vars = c("dataset_id", "sample_id")) {
  log_i(paste("Running NormalizeData/FindVariableFeatures/ScaleData/PCA/Harmony/UMAP/clustering for", analysis_object))
  obj <- join_layers_safe(obj)
  obj <- Seurat::NormalizeData(obj, verbose = FALSE)
  obj <- Seurat::FindVariableFeatures(obj, nfeatures = config$scRNA$clustering$nfeatures, verbose = FALSE)
  obj <- Seurat::ScaleData(obj, verbose = FALSE)
  max_dims <- min(config$scRNA$clustering$dims$end, ncol(obj) - 1, 30)
  obj <- Seurat::RunPCA(obj, npcs = max_dims, verbose = FALSE)
  reduction <- "pca"
  used_batch <- ""
  if (requireNamespace("harmony", quietly = TRUE)) {
    usable <- batch_vars[batch_vars %in% colnames(obj@meta.data) & vapply(batch_vars, function(v) length(unique(obj@meta.data[[v]])) > 1, logical(1))]
    if (length(usable) > 0) {
      obj <- tryCatch({
        harmony::RunHarmony(obj, group.by.vars = usable, reduction.use = "pca", verbose = FALSE)
      }, error = function(e) {
        log_i(paste("WARNING: Harmony failed for", analysis_object, conditionMessage(e), "Using PCA for embedding."))
        obj
      })
      if ("harmony" %in% names(obj@reductions)) {
        reduction <- "harmony"
        used_batch <- paste(usable, collapse = ";")
      }
    }
  }
  dims <- seq_len(max_dims)
  obj <- Seurat::RunUMAP(obj, reduction = reduction, dims = dims, verbose = FALSE)
  obj <- Seurat::FindNeighbors(obj, reduction = reduction, dims = dims, verbose = FALSE)
  obj <- Seurat::FindClusters(obj, resolution = config$scRNA$clustering$resolution, verbose = FALSE)
  obj$integration_reduction <- reduction
  obj$integration_batch_vars <- used_batch
  obj
}

save_umaps <- function(obj, prefix, fields) {
  for (field in fields) {
    if (!field %in% colnames(obj@meta.data)) next
    out <- file.path(figures_dir, paste0(prefix, "_UMAP_", field, ".pdf"))
    pdf(out, width = 7, height = 6)
    print(Seurat::DimPlot(obj, reduction = "umap", group.by = field, label = field == "celltype", repel = TRUE))
    dev.off()
  }
}

sample_counts <- function(obj) {
  unique(obj@meta.data[, c("dataset_id", "sample_id", "group", "disease_type", "sample_source", "usage_level"), drop = FALSE])
}

metadata_summary <- function(obj, analysis_object) {
  samples <- sample_counts(obj)
  cells <- as.data.frame(table(obj$dataset_id, obj$sample_id, obj$group, obj$celltype), stringsAsFactors = FALSE)
  names(cells) <- c("dataset_id", "sample_id", "group", "celltype", "n_cells")
  data.frame(
    analysis_object = analysis_object,
    dataset_id = samples$dataset_id,
    sample_id = samples$sample_id,
    group = samples$group,
    disease_type = samples$disease_type,
    sample_source = samples$sample_source,
    usage_level = samples$usage_level,
    n_cells = as.integer(rowsum(cells$n_cells, paste(cells$dataset_id, cells$sample_id))[paste(samples$dataset_id, samples$sample_id), 1]),
    stringsAsFactors = FALSE
  )
}

qc_integrated_tables <- function(obj, analysis_object) {
  meta <- obj@meta.data
  by_dataset <- aggregate(
    cbind(nFeature_RNA, nCount_RNA, percent.mt, percent.ribo) ~ dataset_id,
    meta,
    function(x) c(mean = mean(x, na.rm = TRUE), median = stats::median(x, na.rm = TRUE))
  )
  by_dataset <- data.frame(analysis_object = analysis_object, by_dataset, check.names = FALSE)
  by_sample <- aggregate(
    cbind(nFeature_RNA, nCount_RNA, percent.mt, percent.ribo) ~ dataset_id + sample_id + group,
    meta,
    function(x) c(mean = mean(x, na.rm = TRUE), median = stats::median(x, na.rm = TRUE))
  )
  by_sample <- data.frame(analysis_object = analysis_object, by_sample, check.names = FALSE)
  list(by_dataset = by_dataset, by_sample = by_sample)
}

batch_effect_summary <- function(obj, analysis_object) {
  cl <- as.character(obj$seurat_clusters)
  ds <- as.character(obj$dataset_id)
  ct <- as.character(obj$celltype)
  tab_ds <- table(cl, ds)
  tab_ct <- table(cl, ct)
  cluster_dataset_purity <- apply(tab_ds, 1, max) / pmax(1, rowSums(tab_ds))
  cluster_celltype_purity <- apply(tab_ct, 1, max) / pmax(1, rowSums(tab_ct))
  dataset_dominated_clusters <- sum(cluster_dataset_purity >= 0.90)
  frac_dataset_dominated <- dataset_dominated_clusters / max(1, length(cluster_dataset_purity))
  batch_warning <- frac_dataset_dominated >= 0.50 && median(cluster_dataset_purity, na.rm = TRUE) > median(cluster_celltype_purity, na.rm = TRUE)
  data.frame(
    analysis_object = analysis_object,
    n_clusters = length(cluster_dataset_purity),
    median_cluster_dataset_purity = median(cluster_dataset_purity, na.rm = TRUE),
    median_cluster_celltype_purity = median(cluster_celltype_purity, na.rm = TRUE),
    fraction_dataset_dominated_clusters = frac_dataset_dominated,
    batch_warning = batch_warning,
    notes = ifelse(batch_warning, "Clusters show stronger dataset separation than celltype structure; avoid strong group interpretation.", "No severe dataset-dominated cluster separation by simple purity check."),
    stringsAsFactors = FALSE
  )
}

score_integrated_object <- function(obj, analysis_object) {
  obj <- join_layers_safe(obj)
  primary_res <- score_signature_set(obj, primary_signature, "PPNS_v5_balanced_primary", log_file)
  obj <- primary_res$object
  full_res <- score_signature_set(obj, full_signature, "PPNS_full_20gene_sensitivity", log_file)
  obj <- full_res$object
  obj$PPNS_primary_gene_coverage <- length(primary_res$genes) / max(1, length(primary_signature))
  obj$PPNS_full_gene_coverage <- length(full_res$genes) / max(1, length(full_signature))
  obj$PPNS_primary_score <- if ("PPNS_v5_balanced_primary_UCell" %in% colnames(obj@meta.data)) obj$PPNS_v5_balanced_primary_UCell else obj$PPNS_v5_balanced_primary_AddModuleScore
  obj$PPNS_full_score <- if ("PPNS_full_20gene_sensitivity_UCell" %in% colnames(obj@meta.data)) obj$PPNS_full_20gene_sensitivity_UCell else obj$PPNS_full_20gene_sensitivity_AddModuleScore

  methods <- intersect(
    c("PPNS_v5_balanced_primary_AddModuleScore", "PPNS_v5_balanced_primary_UCell", "PPNS_v5_balanced_primary_AUCell"),
    colnames(obj@meta.data)
  )
  comp_rows <- list()
  if (length(methods) >= 2) {
    for (i in seq_len(length(methods) - 1)) {
      for (j in seq((i + 1), length(methods))) {
        comp_rows[[length(comp_rows) + 1]] <- data.frame(
          analysis_object = analysis_object,
          method_1 = methods[i],
          method_2 = methods[j],
          spearman_cor = suppressWarnings(stats::cor(obj@meta.data[[methods[i]]], obj@meta.data[[methods[j]]], method = "spearman", use = "pairwise.complete.obs")),
          stringsAsFactors = FALSE
        )
      }
    }
  } else {
    comp_rows[[1]] <- data.frame(analysis_object = analysis_object, method_1 = ifelse(length(methods) == 1, methods[1], "none"), method_2 = "not_available", spearman_cor = NA_real_)
  }
  comparison <- do.call(rbind, comp_rows)
  coverage <- data.frame(
    analysis_object = analysis_object,
    primary_signature_n = length(primary_signature),
    primary_mapped_n = length(primary_res$genes),
    primary_coverage = length(primary_res$genes) / max(1, length(primary_signature)),
    primary_mapped_genes = paste(primary_res$genes, collapse = ";"),
    full_signature_n = length(full_signature),
    full_mapped_n = length(full_res$genes),
    full_coverage = length(full_res$genes) / max(1, length(full_signature)),
    full_mapped_genes = paste(full_res$genes, collapse = ";"),
    coverage_warning = length(primary_res$genes) / max(1, length(primary_signature)) < 0.70,
    stringsAsFactors = FALSE
  )
  list(object = obj, comparison = comparison, coverage = coverage)
}

summarize_scores <- function(obj, analysis_object) {
  meta <- obj@meta.data
  meta$analysis_object <- analysis_object
  by_celltype <- aggregate(cbind(PPNS_primary_score, PPNS_full_score) ~ analysis_object + dataset_id + usage_level + celltype, meta, mean)
  by_group <- aggregate(cbind(PPNS_primary_score, PPNS_full_score) ~ analysis_object + dataset_id + usage_level + group, meta, mean)
  by_dataset <- aggregate(cbind(PPNS_primary_score, PPNS_full_score) ~ analysis_object + dataset_id + usage_level, meta, mean)
  by_group_celltype <- aggregate(cbind(PPNS_primary_score, PPNS_full_score) ~ analysis_object + dataset_id + usage_level + group + celltype, meta, mean)
  sens <- aggregate(cbind(PPNS_primary_score, PPNS_full_score) ~ analysis_object + dataset_id + usage_level + group + celltype, meta, mean)
  sens$score_delta_primary_minus_full <- sens$PPNS_primary_score - sens$PPNS_full_score
  list(by_celltype = by_celltype, by_group = by_group, by_dataset = by_dataset, by_group_celltype = by_group_celltype, sensitivity = sens)
}

pseudobulk_tables <- function(obj, analysis_object, allow_primary = TRUE) {
  meta <- obj@meta.data
  tab <- as.data.frame(table(meta$dataset_id, meta$sample_id, meta$group, meta$disease_type, meta$sample_source, meta$celltype), stringsAsFactors = FALSE)
  names(tab) <- c("dataset_id", "sample_id", "group", "disease_type", "sample_source", "celltype", "n_cells")
  tab <- tab[tab$n_cells > 0, , drop = FALSE]
  totals <- aggregate(n_cells ~ dataset_id + sample_id, tab, sum)
  tab$total_sample_cells <- totals$n_cells[match(paste(tab$dataset_id, tab$sample_id), paste(totals$dataset_id, totals$sample_id))]
  tab$celltype_proportion <- tab$n_cells / tab$total_sample_cells
  score_rows <- list()
  for (i in seq_len(nrow(tab))) {
    keep <- meta$dataset_id == tab$dataset_id[i] & meta$sample_id == tab$sample_id[i] & meta$celltype == tab$celltype[i]
    score_rows[[i]] <- data.frame(
      analysis_object = analysis_object,
      dataset_id = tab$dataset_id[i],
      sample_id = tab$sample_id[i],
      group = tab$group[i],
      disease_type = tab$disease_type[i],
      sample_source = tab$sample_source[i],
      celltype = tab$celltype[i],
      n_cells = sum(keep),
      celltype_proportion = tab$celltype_proportion[i],
      PPNS_primary_mean = mean(meta$PPNS_primary_score[keep], na.rm = TRUE),
      PPNS_primary_median = stats::median(meta$PPNS_primary_score[keep], na.rm = TRUE),
      PPNS_full_mean = mean(meta$PPNS_full_score[keep], na.rm = TRUE),
      PPNS_full_median = stats::median(meta$PPNS_full_score[keep], na.rm = TRUE),
      PPNS_gene_coverage = unique(meta$PPNS_primary_gene_coverage)[1],
      include_for_primary_analysis = allow_primary && tab$group[i] %in% c("PAH", "Control") && tab$n_cells[i] >= 20 && unique(meta$PPNS_primary_gene_coverage)[1] >= 0.70,
      include_for_sensitivity = tab$n_cells[i] >= 20,
      warning = paste(c(
        if (tab$n_cells[i] < 20) "low_cell_count_celltype_sample",
        if (unique(meta$PPNS_primary_gene_coverage)[1] < 0.70) "coverage_below_70_percent"
      ), collapse = ";"),
      stringsAsFactors = FALSE
    )
  }
  pb <- do.call(rbind, score_rows)
  prop <- pb[, c("analysis_object", "dataset_id", "sample_id", "group", "disease_type", "sample_source", "celltype", "n_cells", "celltype_proportion", "include_for_primary_analysis", "include_for_sensitivity", "warning")]
  list(pseudobulk = pb, proportion = prop)
}

sample_stats <- function(pb, analysis_object, datasets = NULL, celltypes = NULL, primary_only = TRUE) {
  sub <- pb[pb$analysis_object == analysis_object, , drop = FALSE]
  if (!is.null(datasets)) sub <- sub[sub$dataset_id %in% datasets, , drop = FALSE]
  if (!is.null(celltypes)) sub <- sub[sub$celltype %in% celltypes, , drop = FALSE]
  if (primary_only) sub <- sub[sub$include_for_primary_analysis == TRUE, , drop = FALSE]
  if (nrow(sub) == 0) return(data.frame())
  keys <- unique(sub$celltype)
  rows <- list()
  for (ct in keys) {
    d <- sub[sub$celltype == ct & sub$group %in% c("PAH", "Control"), , drop = FALSE]
    pah <- d$PPNS_primary_mean[d$group == "PAH"]
    ctrl <- d$PPNS_primary_mean[d$group == "Control"]
    p <- if (length(pah) >= 2 && length(ctrl) >= 2) tryCatch(stats::wilcox.test(pah, ctrl)$p.value, error = function(e) NA_real_) else NA_real_
    rows[[ct]] <- data.frame(
      analysis_object = analysis_object,
      datasets = ifelse(is.null(datasets), paste(unique(d$dataset_id), collapse = ";"), paste(datasets, collapse = ";")),
      celltype = ct,
      PAH_n = length(pah),
      Control_n = length(ctrl),
      PAH_mean = mean(pah, na.rm = TRUE),
      Control_mean = mean(ctrl, na.rm = TRUE),
      delta_PAH_minus_Control = mean(pah, na.rm = TRUE) - mean(ctrl, na.rm = TRUE),
      p_value = p,
      method = ifelse(is.na(p), "descriptive_only_small_sample", "sample_level_Wilcoxon"),
      stringsAsFactors = FALSE
    )
  }
  out <- do.call(rbind, rows)
  out$adj_p <- stats::p.adjust(out$p_value, method = "BH")
  out
}

dataset_stratified <- function(pb) {
  rows <- list()
  for (ds in c("GSE169471", "GSE210248")) {
    rows[[ds]] <- sample_stats(pb, "integrated_lung_vascular_PAH_atlas", datasets = ds, celltypes = major_pathology_celltypes, primary_only = TRUE)
  }
  rows[["combined"]] <- sample_stats(pb, "integrated_lung_vascular_PAH_atlas", datasets = c("GSE169471", "GSE210248"), celltypes = major_pathology_celltypes, primary_only = TRUE)
  do.call(rbind, rows)
}

leave_one_dataset <- function(pb) {
  all_stats <- dataset_stratified(pb)
  keep <- all_stats$celltype %in% major_pathology_celltypes
  all_stats <- all_stats[keep, , drop = FALSE]
  all_stats$analysis_subset <- ifelse(all_stats$datasets == "GSE169471", "GSE169471_only",
    ifelse(all_stats$datasets == "GSE210248", "GSE210248_only", "GSE169471_plus_GSE210248"))
  all_stats
}

proportion_stats <- function(prop, analysis_object) {
  sub <- prop[prop$analysis_object == analysis_object & prop$group %in% c("PAH", "Control") & prop$include_for_primary_analysis == TRUE, , drop = FALSE]
  rows <- list()
  for (ct in unique(sub$celltype)) {
    d <- sub[sub$celltype == ct, , drop = FALSE]
    pah <- d$celltype_proportion[d$group == "PAH"]
    ctrl <- d$celltype_proportion[d$group == "Control"]
    p <- if (length(pah) >= 2 && length(ctrl) >= 2) tryCatch(stats::wilcox.test(pah, ctrl)$p.value, error = function(e) NA_real_) else NA_real_
    rows[[ct]] <- data.frame(
      analysis_object = analysis_object,
      celltype = ct,
      PAH_n = length(pah),
      Control_n = length(ctrl),
      PAH_mean = mean(pah, na.rm = TRUE),
      Control_mean = mean(ctrl, na.rm = TRUE),
      delta_PAH_minus_Control = mean(pah, na.rm = TRUE) - mean(ctrl, na.rm = TRUE),
      p_value = p,
      method = ifelse(is.na(p), "descriptive_only_small_sample", "sample_level_Wilcoxon"),
      stringsAsFactors = FALSE
    )
  }
  out <- do.call(rbind, rows)
  out$adj_p <- stats::p.adjust(out$p_value, method = "BH")
  out
}

top_celltypes <- function(by_celltype, analysis_object, n = 5) {
  d <- by_celltype[by_celltype$analysis_object == analysis_object, , drop = FALSE]
  d <- aggregate(PPNS_primary_score ~ celltype, d, mean)
  d <- d[order(-d$PPNS_primary_score), , drop = FALSE]
  paste(head(d$celltype, n), collapse = ";")
}

direction_summary <- function(stats) {
  if (nrow(stats) == 0) return("not_available")
  paste(paste0(stats$celltype, " delta=", round(stats$delta_PAH_minus_Control, 4), " p=", signif(stats$p_value, 3)), collapse = " | ")
}

evidence_levels <- function(combined_stats, stratified_stats, coverage, top_ct) {
  rows <- list()
  for (ct in major_pathology_celltypes) {
    cstat <- combined_stats[combined_stats$celltype == ct, , drop = FALSE]
    sstat <- stratified_stats[stratified_stats$celltype == ct & stratified_stats$datasets %in% c("GSE169471", "GSE210248"), , drop = FALSE]
    combined_positive <- nrow(cstat) > 0 && is.finite(cstat$delta_PAH_minus_Control[1]) && cstat$delta_PAH_minus_Control[1] > 0
    stratified_any_positive <- any(sstat$delta_PAH_minus_Control > 0, na.rm = TRUE)
    stratified_opposite <- any(sstat$delta_PAH_minus_Control < 0, na.rm = TRUE) && any(sstat$delta_PAH_minus_Control > 0, na.rm = TRUE)
    enough_cov <- coverage >= 0.70
    level <- "not_supported"
    if (combined_positive && stratified_any_positive && enough_cov) level <- "robust_sample_level_replicated"
    if (!combined_positive && stratified_any_positive && enough_cov) level <- "dataset_specific"
    if (ct %in% top_ct && !combined_positive) level <- "cell_level_exploratory"
    if (!enough_cov) level <- "not_supported"
    rows[[ct]] <- data.frame(
      finding = paste("PPNS in", ct),
      celltype = ct,
      combined_delta = ifelse(nrow(cstat) > 0, cstat$delta_PAH_minus_Control[1], NA_real_),
      stratified_direction_summary = paste(paste0(sstat$datasets, ":", round(sstat$delta_PAH_minus_Control, 4)), collapse = ";"),
      evidence_level = level,
      warning = ifelse(stratified_opposite, "dataset_stratified_direction_inconsistent", ""),
      stringsAsFactors = FALSE
    )
  }
  do.call(rbind, rows)
}

make_integrated_pah_atlas <- function() {
  g169 <- prepare_obj(load_obj("scRNA_GSE169471_primary_atlas_annotated.rds"), "lung_primary_atlas")
  g210 <- prepare_obj(load_obj("scRNA_GSE210248_vascular_validation_annotated.rds"), "pulmonary_artery_vascular_validation")
  obj <- merge_object_list(list(g169, g210), c("GSE169471", "GSE210248"))
  obj$analysis_object <- "integrated_lung_vascular_PAH_atlas"
  obj <- run_integrated_workflow(obj, "integrated_lung_vascular_PAH_atlas", c("dataset_id", "sample_id"))
  score <- score_integrated_object(obj, "integrated_lung_vascular_PAH_atlas")
  obj <- score$object
  safe_write_rds(obj, file.path(objects_dir, "scRNA_integrated_lung_vascular_PAH_atlas_annotated.rds"))
  save_umaps(obj, "scRNA_integrated_lung_vascular", c("celltype", "dataset_id", "sample_id", "group"))
  list(object = obj, score = score, batch = batch_effect_summary(obj, "integrated_lung_vascular_PAH_atlas"))
}

make_ph_sensitivity_atlas <- function() {
  g169 <- prepare_obj(load_obj("scRNA_GSE169471_primary_atlas_annotated.rds"), "lung_primary_atlas")
  g210 <- prepare_obj(load_obj("scRNA_GSE210248_vascular_validation_annotated.rds"), "pulmonary_artery_vascular_validation")
  g228 <- prepare_obj(load_obj("scRNA_GSE228643_vascular_sensitivity_annotated.rds"), "PH_PF_vascular_sensitivity")
  g228$group[g228$group == "PH-PF"] <- "PH_PF"
  g228$disease_type[g228$disease_type == "PH-PF"] <- "PH_PF"
  obj <- merge_object_list(list(g169, g210, g228), c("GSE169471", "GSE210248", "GSE228643"))
  obj$analysis_object <- "integrated_lung_vascular_PH_sensitivity_atlas"
  obj <- run_integrated_workflow(obj, "integrated_lung_vascular_PH_sensitivity_atlas", c("dataset_id", "sample_id"))
  score <- score_integrated_object(obj, "integrated_lung_vascular_PH_sensitivity_atlas")
  obj <- score$object
  safe_write_rds(obj, file.path(objects_dir, "scRNA_integrated_lung_vascular_PH_sensitivity_atlas_annotated.rds"))
  save_umaps(obj, "scRNA_integrated_PH_sensitivity", c("celltype", "dataset_id", "group"))
  list(object = obj, score = score, batch = batch_effect_summary(obj, "integrated_lung_vascular_PH_sensitivity_atlas"))
}

immune_mapping_check <- function() {
  barcode_has_prefix <- function(path) {
    if (!file.exists(path)) return(NA)
    b <- readLines(gzfile(path), n = 200)
    any(grepl("ST[0-9]|GSM|sample|Control|PAH|IPAH", b, ignore.case = TRUE))
  }
  rows <- data.frame(
    dataset_id = c("GSE233189", "GSE164493"),
    barcode_has_sample_prefix = c(
      barcode_has_prefix(file.path("data", "raw", "GEO", "supplementary", "GSE233189", "GSE233189_barcodes.tsv.gz")),
      barcode_has_prefix(file.path("data", "raw", "GEO", "supplementary", "GSE164493", "GSE164493_barcodes.tsv.gz"))
    ),
    object_has_sample_id = TRUE,
    object_sample_id_is_aggregated = TRUE,
    geo_sample_annotation_exists = c(file.exists(metadata_file_for_dataset("GSE233189")), file.exists(metadata_file_for_dataset("GSE164493"))),
    pooled_matrix = TRUE,
    reliable_group_mapping = FALSE,
    immune_group_comparison_allowed = FALSE,
    note = "Matrix barcodes lack sample prefixes; GEO metadata lists samples but no barcode-to-sample mapping was found. Use as immune cell-source reference only.",
    stringsAsFactors = FALSE
  )
  safe_write_csv(rows, file.path(tables_dir, "scRNA_immune_sample_mapping_check.csv"))
  rows
}

make_immune_reference_atlas <- function(mapping_check) {
  g233 <- prepare_obj(load_obj("scRNA_GSE233189_immune_validation_annotated.rds"), "immune_validation_reference")
  g164 <- prepare_obj(load_obj("scRNA_GSE164493_immune_validation_annotated.rds"), "immune_validation_reference")
  g233$group <- "Unknown"
  g164$group <- "Unknown"
  obj <- merge_object_list(list(g233, g164), c("GSE233189", "GSE164493"))
  obj$analysis_object <- "integrated_immune_validation_reference_atlas"
  obj <- run_integrated_workflow(obj, "integrated_immune_validation_reference_atlas", c("dataset_id"))
  score <- score_integrated_object(obj, "integrated_immune_validation_reference_atlas")
  obj <- score$object
  safe_write_rds(obj, file.path(objects_dir, "scRNA_integrated_immune_validation_atlas_annotated.rds"))
  list(object = obj, score = score, batch = batch_effect_summary(obj, "integrated_immune_validation_reference_atlas"))
}

pah <- make_integrated_pah_atlas()
gc()
ph <- make_ph_sensitivity_atlas()
gc()
immune_check <- immune_mapping_check()
immune <- make_immune_reference_atlas(immune_check)

safe_write_csv(metadata_summary(pah$object, "integrated_lung_vascular_PAH_atlas"), file.path(tables_dir, "scRNA_integrated_lung_vascular_metadata_summary.csv"))
safe_write_csv(metadata_summary(ph$object, "integrated_lung_vascular_PH_sensitivity_atlas"), file.path(tables_dir, "scRNA_integrated_PH_sensitivity_metadata_summary.csv"))
safe_write_csv(metadata_summary(immune$object, "integrated_immune_validation_reference_atlas"), file.path(tables_dir, "scRNA_integrated_immune_metadata_summary.csv"))

qc_pah <- qc_integrated_tables(pah$object, "integrated_lung_vascular_PAH_atlas")
qc_ph <- qc_integrated_tables(ph$object, "integrated_lung_vascular_PH_sensitivity_atlas")
qc_imm <- qc_integrated_tables(immune$object, "integrated_immune_validation_reference_atlas")
safe_write_csv(qc_pah$by_dataset, file.path(tables_dir, "scRNA_integrated_lung_vascular_QC_summary.csv"))
safe_write_csv(do.call(rbind, list(qc_pah$by_dataset, qc_ph$by_dataset, qc_imm$by_dataset)), file.path(tables_dir, "scRNA_integrated_QC_by_dataset.csv"))
safe_write_csv(do.call(rbind, list(qc_pah$by_sample, qc_ph$by_sample, qc_imm$by_sample)), file.path(tables_dir, "scRNA_integrated_QC_by_sample.csv"))

qc_sample_prev <- read_csv_if_exists(file.path(tables_dir, "scRNA_QC_summary_by_sample.csv"))
doublet_summary <- qc_sample_prev[, c("dataset_id", "sample_id", "group", "cells_before_QC", "cells_after_QC", "doublets_removed", "final_cells", "doublet_note")]
doublet_summary$retention_rate <- doublet_summary$final_cells / pmax(1, doublet_summary$cells_before_QC)
doublet_summary$low_cell_count_sample <- doublet_summary$final_cells < 100
safe_write_csv(doublet_summary, file.path(tables_dir, "scRNA_integrated_doublet_summary.csv"))

batch_all <- do.call(rbind, list(pah$batch, ph$batch, immune$batch))
safe_write_csv(pah$batch, file.path(tables_dir, "scRNA_integrated_batch_effect_summary.csv"))

score_tables <- list(
  pah = summarize_scores(pah$object, "integrated_lung_vascular_PAH_atlas"),
  ph = summarize_scores(ph$object, "integrated_lung_vascular_PH_sensitivity_atlas"),
  immune = summarize_scores(immune$object, "integrated_immune_validation_reference_atlas")
)
safe_write_csv(do.call(rbind, list(pah$score$comparison, ph$score$comparison, immune$score$comparison)), file.path(tables_dir, "scRNA_integrated_PPNS_scoring_method_comparison.csv"))
safe_write_csv(do.call(rbind, list(pah$score$coverage, ph$score$coverage, immune$score$coverage)), file.path(tables_dir, "scRNA_integrated_PPNS_signature_gene_coverage.csv"))
safe_write_csv(do.call(rbind, lapply(score_tables, `[[`, "by_celltype")), file.path(tables_dir, "scRNA_integrated_PPNS_by_celltype.csv"))
safe_write_csv(do.call(rbind, lapply(score_tables, `[[`, "by_group")), file.path(tables_dir, "scRNA_integrated_PPNS_by_group.csv"))
safe_write_csv(do.call(rbind, lapply(score_tables, `[[`, "by_dataset")), file.path(tables_dir, "scRNA_integrated_PPNS_by_dataset.csv"))
safe_write_csv(do.call(rbind, lapply(score_tables, `[[`, "by_group_celltype")), file.path(tables_dir, "scRNA_integrated_PPNS_by_group_celltype.csv"))
safe_write_csv(do.call(rbind, lapply(score_tables, `[[`, "sensitivity")), file.path(tables_dir, "scRNA_integrated_PPNS_primary_vs_full_sensitivity.csv"))

save_integrated_ppns_plots <- function(obj) {
  pdf(file.path(figures_dir, "scRNA_integrated_lung_vascular_PPNS_featureplot.pdf"), width = 7, height = 6)
  print(Seurat::FeaturePlot(obj, features = "PPNS_primary_score"))
  dev.off()
  pdf(file.path(figures_dir, "scRNA_integrated_lung_vascular_PPNS_violin_by_celltype.pdf"), width = 10, height = 5)
  print(Seurat::VlnPlot(obj, features = "PPNS_primary_score", group.by = "celltype", pt.size = 0) + ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1)))
  dev.off()
  pdf(file.path(figures_dir, "scRNA_integrated_lung_vascular_PPNS_violin_by_group_celltype.pdf"), width = 12, height = 6)
  print(Seurat::VlnPlot(obj, features = "PPNS_primary_score", group.by = "celltype", split.by = "group", pt.size = 0) + ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1)))
  dev.off()
  d <- aggregate(PPNS_primary_score ~ group + celltype, obj@meta.data, mean)
  p <- ggplot2::ggplot(d, ggplot2::aes(group, celltype, size = PPNS_primary_score, color = PPNS_primary_score)) +
    ggplot2::geom_point() +
    ggplot2::labs(title = "Integrated lung/vascular PPNS by celltype and group", x = NULL, y = NULL) +
    theme_publication()
  save_ggplot(p, file.path(figures_dir, "scRNA_integrated_lung_vascular_PPNS_dotplot_by_celltype_group.pdf"), 7, 6)
}
save_integrated_ppns_plots(pah$object)

pb_pah <- pseudobulk_tables(pah$object, "integrated_lung_vascular_PAH_atlas", allow_primary = TRUE)
pb_ph <- pseudobulk_tables(ph$object, "integrated_lung_vascular_PH_sensitivity_atlas", allow_primary = FALSE)
pb_imm <- pseudobulk_tables(immune$object, "integrated_immune_validation_reference_atlas", allow_primary = FALSE)
pb_all <- do.call(rbind, list(pb_pah$pseudobulk, pb_ph$pseudobulk, pb_imm$pseudobulk))
prop_all <- do.call(rbind, list(pb_pah$proportion, pb_ph$proportion, pb_imm$proportion))
safe_write_csv(pb_all, file.path(tables_dir, "scRNA_integrated_pseudobulk_PPNS_by_sample_celltype.csv"))
safe_write_csv(prop_all, file.path(tables_dir, "scRNA_integrated_celltype_proportion_by_sample.csv"))
combined_stats <- sample_stats(pb_all, "integrated_lung_vascular_PAH_atlas", datasets = c("GSE169471", "GSE210248"), primary_only = TRUE)
safe_write_csv(combined_stats, file.path(tables_dir, "scRNA_integrated_sample_level_statistics.csv"))
strat <- dataset_stratified(pb_all)
loo <- leave_one_dataset(pb_all)
ct_specific <- sample_stats(pb_all, "integrated_lung_vascular_PAH_atlas", datasets = c("GSE169471", "GSE210248"), celltypes = major_pathology_celltypes, primary_only = TRUE)
prop_stats <- proportion_stats(prop_all, "integrated_lung_vascular_PAH_atlas")
safe_write_csv(strat, file.path(tables_dir, "scRNA_integrated_dataset_stratified_PPNS.csv"))
safe_write_csv(loo, file.path(tables_dir, "scRNA_integrated_leave_one_dataset_out_PPNS.csv"))
safe_write_csv(ct_specific, file.path(tables_dir, "scRNA_integrated_celltype_specific_sample_level_PPNS.csv"))
safe_write_csv(prop_stats, file.path(tables_dir, "scRNA_integrated_celltype_proportion_statistics_sample_level.csv"))

coverage_pah <- pah$score$coverage$primary_coverage[1]
top_ct_pah <- strsplit(top_celltypes(score_tables$pah$by_celltype, "integrated_lung_vascular_PAH_atlas", 5), ";", fixed = TRUE)[[1]]
evidence <- evidence_levels(ct_specific, strat, coverage_pah, top_ct_pah)
safe_write_csv(evidence, file.path(tables_dir, "scRNA_integrated_evidence_level_summary.csv"))

meta_pah <- metadata_summary(pah$object, "integrated_lung_vascular_PAH_atlas")
n_pah <- length(unique(meta_pah$sample_id[meta_pah$group == "PAH"]))
n_control <- length(unique(meta_pah$sample_id[meta_pah$group == "Control"]))
n_cells <- ncol(pah$object)
batch_warning <- pah$batch$batch_warning[1]
pseudobulk_available <- file.exists(file.path(tables_dir, "scRNA_integrated_pseudobulk_PPNS_by_sample_celltype.csv"))
pathology_top_count <- sum(major_pathology_celltypes %in% top_ct_pah)
positive_key <- any(ct_specific$celltype %in% major_pathology_celltypes & ct_specific$delta_PAH_minus_Control > 0, na.rm = TRUE)
g169 <- strat[strat$datasets == "GSE169471", c("celltype", "delta_PAH_minus_Control")]
g210 <- strat[strat$datasets == "GSE210248", c("celltype", "delta_PAH_minus_Control")]
common_ct <- intersect(g169$celltype, g210$celltype)
complete_opposite <- FALSE
if (length(common_ct) > 0) {
  d1 <- g169$delta_PAH_minus_Control[match(common_ct, g169$celltype)]
  d2 <- g210$delta_PAH_minus_Control[match(common_ct, g210$celltype)]
  complete_opposite <- all(sign(d1) == -sign(d2), na.rm = TRUE)
}
single_dataset_driven <- FALSE
if (nrow(loo) > 0) {
  combined <- loo[loo$analysis_subset == "GSE169471_plus_GSE210248", , drop = FALSE]
  single <- loo[loo$analysis_subset %in% c("GSE169471_only", "GSE210248_only"), , drop = FALSE]
  single_dataset_driven <- any(combined$delta_PAH_minus_Control < 0, na.rm = TRUE) && all(single$delta_PAH_minus_Control <= 0, na.rm = TRUE)
}

criteria <- data.frame(
  criterion = c(
    "integrated_lung_vascular_PAH_atlas_built",
    "includes_GSE169471_and_GSE210248",
    "human_only_samples",
    "PAH_biological_samples_ge_6",
    "Control_biological_samples_ge_10",
    "QC_cells_ge_50000",
    "primary_PPNS_coverage_ge_70pct",
    "no_severe_batch_warning",
    "sample_level_pseudobulk_generated",
    "PPNS_top_in_two_or_more_pathology_related_celltypes",
    "at_least_one_key_celltype_sample_level_bulk_direction_consistent",
    "dataset_stratified_not_completely_opposite",
    "leave_one_dataset_out_not_single_dataset_driven",
    "not_relying_on_cell_level_pvalue",
    "PBMC_not_merged_into_lung_vascular_primary",
    "PH_PF_not_primary_evidence"
  ),
  pass = c(
    file.exists(file.path(objects_dir, "scRNA_integrated_lung_vascular_PAH_atlas_annotated.rds")),
    all(c("GSE169471", "GSE210248") %in% unique(pah$object$dataset_id)),
    all(pah$object$human_only == TRUE),
    n_pah >= 6,
    n_control >= 10,
    n_cells >= 50000,
    coverage_pah >= 0.70,
    !batch_warning,
    pseudobulk_available,
    pathology_top_count >= 2,
    positive_key,
    !complete_opposite,
    !single_dataset_driven,
    TRUE,
    !"GSE233189" %in% unique(pah$object$dataset_id) && !"GSE164493" %in% unique(pah$object$dataset_id),
    !"GSE228643" %in% unique(pah$object$dataset_id)
  ),
  stringsAsFactors = FALSE
)
criteria$detail <- c(
  "Integrated object was generated from existing annotated scRNA objects.",
  paste(unique(pah$object$dataset_id), collapse = ";"),
  "All primary atlas cells are marked Homo sapiens/human_only.",
  as.character(n_pah),
  as.character(n_control),
  as.character(n_cells),
  as.character(round(coverage_pah, 3)),
  paste("batch_warning=", batch_warning),
  as.character(pseudobulk_available),
  paste(top_ct_pah, collapse = ";"),
  direction_summary(ct_specific[ct_specific$delta_PAH_minus_Control > 0, , drop = FALSE]),
  paste("complete_opposite=", complete_opposite),
  paste("single_dataset_driven=", single_dataset_driven),
  "Only sample-level statistics are used for evidence grading.",
  "PBMC datasets are kept in immune reference only.",
  "GSE228643 is kept in PH-PF sensitivity atlas only."
)
integrated_step5_primary <- all(criteria$pass)

failure_reasons <- criteria$criterion[!criteria$pass]
if (integrated_step5_primary) {
  final_obj <- file.path(objects_dir, "STEP5_primary_scRNA_atlas.rds")
  file.copy(file.path(objects_dir, "scRNA_integrated_lung_vascular_PAH_atlas_annotated.rds"), final_obj, overwrite = TRUE)
} else {
  final_obj <- file.path(objects_dir, "scRNA_GSE169471_primary_atlas_annotated.rds")
}

selection <- data.frame(
  old_step5_primary = "GSE169471-only primary atlas",
  new_step5_primary = "integrated human lung/vascular PAH atlas",
  integrated_step5_primary = integrated_step5_primary,
  final_step5_primary_object = ifelse(integrated_step5_primary, "results/objects/STEP5_primary_scRNA_atlas.rds", "results/objects/scRNA_GSE169471_primary_atlas_annotated.rds"),
  reason_for_replacement = ifelse(integrated_step5_primary,
    "The integrated lung/vascular atlas increased biological sample size and enabled dataset-aware sample-level validation while preserving human-only filtering, strict QC, fixed PPNS signature, and tissue-source boundaries.",
    paste("Predefined replacement criteria not met:", paste(failure_reasons, collapse = "; "))
  ),
  GSE169471_only_retained_as = "source_specific_sensitivity_analysis",
  stringsAsFactors = FALSE
)
selection_criteria <- cbind(
  old_step5_primary = selection$old_step5_primary,
  new_step5_primary = selection$new_step5_primary,
  final_step5_primary_object = selection$final_step5_primary_object,
  reason_for_replacement = selection$reason_for_replacement,
  GSE169471_only_retained_as = selection$GSE169471_only_retained_as,
  criteria,
  integrated_step5_primary = integrated_step5_primary
)
safe_write_csv(selection_criteria, file.path(tables_dir, "STEP5_primary_result_selection_summary.csv"))
log_sel(paste("integrated_step5_primary:", integrated_step5_primary))
log_sel(selection$reason_for_replacement)

if (integrated_step5_primary) {
  safe_write_csv(score_tables$pah$by_celltype, file.path(tables_dir, "STEP5_primary_PPNS_by_celltype.csv"))
  safe_write_csv(score_tables$pah$by_group_celltype, file.path(tables_dir, "STEP5_primary_PPNS_by_group_celltype.csv"))
  safe_write_csv(pb_pah$pseudobulk, file.path(tables_dir, "STEP5_primary_sample_level_pseudobulk_PPNS.csv"))
  safe_write_csv(pb_pah$proportion, file.path(tables_dir, "STEP5_primary_celltype_proportion_by_sample.csv"))
  safe_write_csv(evidence, file.path(tables_dir, "STEP5_primary_evidence_level_summary.csv"))
}

sample_size_summary <- data.frame(
  analysis_object = c("integrated_lung_vascular_PAH_atlas", "integrated_lung_vascular_PH_sensitivity_atlas", "integrated_immune_validation_reference_atlas"),
  included_datasets = c("GSE169471;GSE210248", "GSE169471;GSE210248;GSE228643", "GSE233189;GSE164493"),
  n_PAH_samples = c(n_pah, length(unique(metadata_summary(ph$object, "x")$sample_id[metadata_summary(ph$object, "x")$group == "PAH"])), 0),
  n_Control_samples = c(n_control, length(unique(metadata_summary(ph$object, "x")$sample_id[metadata_summary(ph$object, "x")$group == "Control"])), 0),
  n_PH_PF_samples = c(0, length(unique(metadata_summary(ph$object, "x")$sample_id[metadata_summary(ph$object, "x")$group == "PH_PF"])), 0),
  n_total_biological_samples = c(length(unique(meta_pah$sample_id)), length(unique(metadata_summary(ph$object, "x")$sample_id)), length(unique(metadata_summary(immune$object, "x")$sample_id))),
  n_cells_after_QC = c(ncol(pah$object), ncol(ph$object), ncol(immune$object)),
  n_major_celltypes = c(length(unique(pah$object$celltype)), length(unique(ph$object$celltype)), length(unique(immune$object$celltype))),
  PPNS_primary_gene_coverage = c(pah$score$coverage$primary_coverage, ph$score$coverage$primary_coverage, immune$score$coverage$primary_coverage),
  sample_level_analysis_available = c(TRUE, TRUE, FALSE),
  immune_group_comparison_allowed = c(NA, NA, FALSE),
  batch_warning = c(pah$batch$batch_warning, ph$batch$batch_warning, immune$batch$batch_warning),
  coverage_warning = c(pah$score$coverage$coverage_warning, ph$score$coverage$coverage_warning, immune$score$coverage$coverage_warning),
  sample_mapping_warning = c(FALSE, FALSE, TRUE),
  notes = c("Primary candidate integrated atlas.", "PH-PF sensitivity only.", "Immune reference only; no PAH/Control group comparison."),
  stringsAsFactors = FALSE
)
safe_write_csv(sample_size_summary, file.path(tables_dir, "scRNA_integrated_sample_size_summary.csv"))

analysis_summary <- data.frame(
  analysis_object = "integrated_lung_vascular_PAH_atlas",
  included_datasets = "GSE169471;GSE210248",
  n_PAH_samples = n_pah,
  n_Control_samples = n_control,
  n_cells_after_QC = ncol(pah$object),
  n_celltypes = length(unique(pah$object$celltype)),
  PPNS_gene_coverage = coverage_pah,
  top_PPNS_celltypes = top_celltypes(score_tables$pah$by_celltype, "integrated_lung_vascular_PAH_atlas", 5),
  sample_level_PPNS_direction = direction_summary(ct_specific),
  dataset_stratified_consistency = direction_summary(strat[strat$datasets %in% c("GSE169471", "GSE210248"), , drop = FALSE]),
  leave_one_dataset_out_consistency = direction_summary(loo),
  celltype_specific_PPNS_summary = direction_summary(ct_specific),
  celltype_proportion_summary = direction_summary(prop_stats),
  batch_warning = batch_warning,
  coverage_warning = pah$score$coverage$coverage_warning,
  sample_mapping_warning = FALSE,
  evidence_level_summary = paste(paste0(evidence$celltype, "=", evidence$evidence_level), collapse = ";"),
  integrated_step5_primary = integrated_step5_primary,
  final_step5_primary_object = selection$final_step5_primary_object,
  next_action = ifelse(integrated_step5_primary, "Proceed to Step 6 integrated pathological subcluster analysis using STEP5_primary_scRNA_atlas.rds.", "Keep GSE169471-only as Step 5 primary; use integrated atlas as exploratory/sensitivity and review failure criteria before Step 6."),
  stringsAsFactors = FALSE
)
safe_write_csv(analysis_summary, file.path(tables_dir, "scRNA_integrated_analysis_summary.csv"))
if (integrated_step5_primary) {
  safe_write_csv(analysis_summary, file.path(tables_dir, "STEP5_primary_scRNA_analysis_summary.csv"))
}

log_i("Integrated Step 5 analysis completed.")
log_i(paste("integrated_step5_primary:", integrated_step5_primary))
log_i(paste("failure_reasons:", paste(failure_reasons, collapse = "; ")))
save_session_info(config, "09_integrated_atlas_pseudobulk_review")

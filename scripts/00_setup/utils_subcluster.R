source(file.path("scripts", "00_setup", "utils_io.R"))
source(file.path("scripts", "00_setup", "utils_plot.R"))
source(file.path("scripts", "00_setup", "utils_scoring_scRNA.R"))
source(file.path("scripts", "00_setup", "utils_pathological_scores.R"))

`%||%` <- function(x, y) if (is.null(x)) y else x

subcluster_dims <- function(config) seq(config$subcluster$clustering$dims$start, config$subcluster$clustering$dims$end)

subcluster_output_spec <- function(prefix) {
  specs <- list(
    EC = list(
      celltype = "Endothelial cells",
      slug = "endothelial",
      table_prefix = "endothelial",
      figure_prefix = "endothelial",
      object_file = "subcluster_endothelial_integrated.rds",
      legacy_object_file = "EC_subcluster.rds",
      evidence_file = "endothelial_pathological_subcluster_evidence_summary.csv",
      display = "Endothelial"
    ),
    SMC = list(
      celltype = "Smooth muscle cells",
      slug = "smooth_muscle",
      table_prefix = "SMC",
      figure_prefix = "SMC",
      object_file = "subcluster_smooth_muscle_integrated.rds",
      legacy_object_file = "SMC_subcluster.rds",
      evidence_file = "SMC_pathological_subcluster_evidence_summary.csv",
      display = "Smooth muscle"
    ),
    Fibroblast = list(
      celltype = "Fibroblasts",
      slug = "fibroblast",
      table_prefix = "fibroblast",
      figure_prefix = "fibroblast",
      object_file = "subcluster_fibroblasts_integrated.rds",
      legacy_object_file = "Fibroblast_subcluster.rds",
      evidence_file = "fibroblast_pathological_subcluster_evidence_summary.csv",
      display = "Fibroblast"
    ),
    Macrophage = list(
      celltype = "Macrophages/Monocytes",
      slug = "macrophage_monocyte",
      table_prefix = "macrophage_monocyte",
      figure_prefix = "macrophage_monocyte",
      object_file = "subcluster_macrophage_monocyte_integrated.rds",
      legacy_object_file = "Macrophage_subcluster.rds",
      evidence_file = "macrophage_monocyte_pathological_subcluster_evidence_summary.csv",
      display = "Macrophage/Monocyte"
    )
  )
  if (!prefix %in% names(specs)) stop("Unknown subcluster prefix: ", prefix, call. = FALSE)
  specs[[prefix]]
}

load_scRNA_for_subcluster <- function(config) {
  checked <- character(0)
  for (rel in config$subcluster$input_object_priority) {
    path <- file.path(project_root(), rel)
    checked <- c(checked, rel)
    if (file.exists(path)) return(readRDS(path))
  }
  stop("Missing scRNA input object. Checked: ", paste(checked, collapse = "; "), call. = FALSE)
}

check_step5_inputs <- function(config, log_file) {
  rels <- c(
    "results/objects/STEP5_primary_scRNA_atlas.rds",
    "results/tables/STEP5_primary_scRNA_analysis_summary.csv",
    "results/tables/STEP5_primary_PPNS_by_celltype.csv",
    "results/tables/STEP5_primary_PPNS_by_group_celltype.csv",
    "results/tables/STEP5_primary_sample_level_pseudobulk_PPNS.csv",
    "results/tables/STEP5_primary_celltype_proportion_by_sample.csv",
    "results/tables/STEP5_primary_evidence_level_summary.csv",
    "results/tables/PPNS_signature_final_QC_recommended.csv",
    "results/tables/PPNS_signature_final.csv"
  )
  exists <- file.exists(file.path(project_root(), rels))
  if (any(!exists)) {
    log_message(paste("WARNING: Missing optional Step 5 context files:", paste(rels[!exists], collapse = "; ")), log_file)
  }
  data.frame(input_file = rels, exists = exists, stringsAsFactors = FALSE)
}

detect_celltype_column <- function(obj) {
  cols <- c("celltype", "cell_type", "major_celltype", "annotation")
  hit <- intersect(cols, colnames(obj@meta.data))
  if (length(hit) == 0) stop("No major cell type column found in scRNA metadata.", call. = FALSE)
  hit[1]
}

subset_major_celltype <- function(obj, patterns) {
  col <- detect_celltype_column(obj)
  labels <- as.character(obj@meta.data[[col]])
  keep <- Reduce(`|`, lapply(patterns, function(p) grepl(p, labels, ignore.case = TRUE)))
  obj[, keep]
}

check_min_cells <- function(obj, min_cells, cell_label, log_file) {
  if (ncol(obj) < min_cells) {
    msg <- paste("WARNING:", cell_label, "has", ncol(obj), "cells; minimum is", min_cells, ". Skipping.")
    log_message(msg, log_file)
    return(FALSE)
  }
  TRUE
}

join_layers_safe <- function(obj) {
  if (requireNamespace("SeuratObject", quietly = TRUE) && "JoinLayers" %in% getNamespaceExports("SeuratObject")) {
    obj <- tryCatch(SeuratObject::JoinLayers(obj), error = function(e) obj)
  }
  obj
}

as_logical_safe <- function(x) {
  if (is.logical(x)) return(x)
  tolower(as.character(x)) %in% c("true", "t", "1", "yes")
}

map_signature_genes <- function(genes, object_genes) {
  object_upper <- toupper(object_genes)
  unique(object_genes[match(intersect(toupper(genes), object_upper), object_upper)])
}

load_fixed_ppns_signatures <- function() {
  qc_path <- file.path(project_root(), "results", "tables", "PPNS_signature_final_QC_recommended.csv")
  full_path <- file.path(project_root(), "results", "tables", "PPNS_signature_final.csv")
  qc <- read_csv_if_exists(qc_path)
  full <- read_csv_if_exists(full_path)
  if (!"gene" %in% names(qc) || !"gene" %in% names(full)) {
    stop("PPNS signature files must include a gene column.", call. = FALSE)
  }
  if ("include_in_primary_QC_signature" %in% names(qc)) {
    primary <- qc$gene[as_logical_safe(qc$include_in_primary_QC_signature)]
  } else if ("final_recommendation" %in% names(qc)) {
    primary <- qc$gene[grepl("include_primary", qc$final_recommendation, ignore.case = TRUE)]
  } else {
    primary <- qc$gene
  }
  list(
    primary = unique(toupper(trimws(primary))),
    full = unique(toupper(trimws(full$gene)))
  )
}

ensure_metadata_fields <- function(obj) {
  meta <- obj@meta.data
  fallback <- function(col, value) {
    if (!col %in% colnames(meta)) obj@meta.data[[col]] <<- value
  }
  fallback("dataset_id", obj$orig.ident %||% "unknown_dataset")
  fallback("sample_id", obj$orig.ident %||% colnames(obj))
  fallback("group", "Unknown")
  fallback("disease_type", obj@meta.data$group)
  fallback("sample_source", obj@meta.data$dataset_id)
  fallback("usage_level", "subcluster_analysis")
  obj@meta.data$group <- ifelse(obj@meta.data$group %in% c("IPAH", "PAH"), "PAH", obj@meta.data$group)
  obj
}

ensure_ppns <- function(obj, config, log_file) {
  sig <- load_fixed_ppns_signatures()
  primary_genes <- map_signature_genes(sig$primary, rownames(obj))
  full_genes <- map_signature_genes(sig$full, rownames(obj))
  primary_coverage <- length(primary_genes) / max(1, length(sig$primary))
  full_coverage <- length(full_genes) / max(1, length(sig$full))

  if (!"PPNS_primary_score" %in% colnames(obj@meta.data)) {
    if ("PPNS_v5_balanced_primary_UCell" %in% colnames(obj@meta.data)) {
      obj$PPNS_primary_score <- obj$PPNS_v5_balanced_primary_UCell
    } else if ("PPNS_v5_balanced_primary_AddModuleScore" %in% colnames(obj@meta.data)) {
      obj$PPNS_primary_score <- obj$PPNS_v5_balanced_primary_AddModuleScore
    } else {
      log_message("PPNS_primary_score missing; recalculating fixed PPNS_v5_balanced_primary AddModuleScore.", log_file)
      obj <- score_AddModuleScore_safe(obj, primary_genes, "PPNS_v5_balanced_primary_AddModuleScore")
      obj$PPNS_primary_score <- obj$PPNS_v5_balanced_primary_AddModuleScore
    }
  }

  if (!"PPNS_full_score" %in% colnames(obj@meta.data)) {
    if ("PPNS_full_20gene_sensitivity_UCell" %in% colnames(obj@meta.data)) {
      obj$PPNS_full_score <- obj$PPNS_full_20gene_sensitivity_UCell
    } else if ("PPNS_full_20gene_sensitivity_AddModuleScore" %in% colnames(obj@meta.data)) {
      obj$PPNS_full_score <- obj$PPNS_full_20gene_sensitivity_AddModuleScore
    } else {
      log_message("PPNS_full_score missing; recalculating fixed PPNS_full_20gene_sensitivity AddModuleScore.", log_file)
      obj <- score_AddModuleScore_safe(obj, full_genes, "PPNS_full_20gene_sensitivity_AddModuleScore")
      obj$PPNS_full_score <- obj$PPNS_full_20gene_sensitivity_AddModuleScore
    }
  }

  obj$PPNS_active <- obj$PPNS_primary_score
  obj$PPNS_primary_gene_coverage <- primary_coverage
  obj$PPNS_full_gene_coverage <- full_coverage
  attr(obj, "ppns_primary_genes_mapped") <- primary_genes
  attr(obj, "ppns_full_genes_mapped") <- full_genes
  obj
}

run_subcluster_pipeline <- function(obj, config, log_file = NULL) {
  require_package("Seurat")
  obj <- join_layers_safe(obj)
  if ("RNA" %in% names(obj@assays)) Seurat::DefaultAssay(obj) <- "RNA"
  obj <- Seurat::NormalizeData(obj, verbose = FALSE)
  obj <- Seurat::FindVariableFeatures(obj, nfeatures = config$subcluster$clustering$nfeatures, verbose = FALSE)
  obj <- Seurat::ScaleData(obj, verbose = FALSE)
  obj <- Seurat::RunPCA(obj, npcs = config$subcluster$clustering$dims$end, verbose = FALSE)
  dims <- subcluster_dims(config)
  reduction <- "pca"
  batch_vars <- character(0)
  if (identical(config$subcluster$integration_method, "Harmony") && requireNamespace("harmony", quietly = TRUE)) {
    if ("dataset_id" %in% colnames(obj@meta.data) && length(unique(obj$dataset_id)) > 1) batch_vars <- c(batch_vars, "dataset_id")
    if ("sample_source" %in% colnames(obj@meta.data) && length(unique(obj$sample_source)) > 1 && !"sample_source" %in% batch_vars) {
      batch_vars <- c(batch_vars, "sample_source")
    }
    if (length(batch_vars) > 0) {
      log_message(paste("Running Harmony with batch variables:", paste(batch_vars, collapse = ",")), log_file)
      obj <- harmony::RunHarmony(obj, group.by.vars = batch_vars, reduction.use = "pca", verbose = FALSE)
      reduction <- "harmony"
    }
  }
  obj <- Seurat::RunUMAP(obj, reduction = reduction, dims = dims, verbose = FALSE)
  obj <- Seurat::FindNeighbors(obj, reduction = reduction, dims = dims, verbose = FALSE)
  obj <- Seurat::FindClusters(obj, resolution = config$subcluster$clustering$resolution, verbose = FALSE)
  obj$subcluster_id <- as.character(obj$seurat_clusters)
  obj$subcluster_reduction <- reduction
  obj$subcluster_batch_vars <- paste(batch_vars, collapse = ";")
  obj
}

find_subcluster_markers <- function(obj, config, log_file = NULL) {
  require_package("Seurat")
  markers <- tryCatch({
    Seurat::Idents(obj) <- "seurat_clusters"
    Seurat::FindAllMarkers(
      obj,
      only.pos = TRUE,
      min.pct = config$subcluster$DEG$min_pct,
      logfc.threshold = config$subcluster$DEG$logfc_threshold,
      test.use = config$subcluster$DEG$test_use,
      verbose = FALSE
    )
  }, error = function(e) {
    log_message(paste("WARNING: FindAllMarkers failed:", conditionMessage(e)), log_file)
    data.frame()
  })
  if (nrow(markers) > 0) markers$subcluster_id <- as.character(markers$cluster)
  markers
}

pathological_marker_labels <- function(annotation) {
  pathological <- grepl(
    "Activated|Inflammatory|EndMT|Synthetic|Proliferative|ECM|Myofibroblast|TGF|SPP1|Antigen|Remodeling|Glycolytic|Angiogenic",
    annotation,
    ignore.case = TRUE
  )
  ifelse(pathological, "pathology_state_marker_supported", "lineage_or_homeostatic_marker")
}

build_subcluster_annotation <- function(obj, subtype_annotation, marker_list, spec) {
  meta <- obj@meta.data
  clusters <- sort(unique(as.character(meta$subcluster_id)))
  rows <- lapply(clusters, function(cl) {
    ann <- subtype_annotation[subtype_annotation$cluster == cl, , drop = FALSE]
    subtype <- if (nrow(ann) > 0) ann$pathological_subtype[1] else "Unassigned"
    genes <- intersect(marker_list[[subtype]] %||% character(0), rownames(obj))
    data.frame(
      celltype = spec$celltype,
      subcluster_id = cl,
      subcluster_annotation = subtype,
      n_cells = sum(meta$subcluster_id == cl),
      marker_score = if (nrow(ann) > 0) ann$marker_score[1] else NA_real_,
      marker_genes_evaluated = paste(genes, collapse = ";"),
      marker_evidence = pathological_marker_labels(subtype),
      stringsAsFactors = FALSE
    )
  })
  do.call(rbind, rows)
}

safe_wilcox <- function(x, y, min_n = 3) {
  x <- x[is.finite(x)]
  y <- y[is.finite(y)]
  if (length(x) >= min_n && length(y) >= min_n) {
    return(tryCatch(stats::wilcox.test(x, y)$p.value, error = function(e) NA_real_))
  }
  NA_real_
}

sample_table <- function(meta) {
  cols <- c("dataset_id", "sample_id", "group", "disease_type", "sample_source", "usage_level")
  unique(meta[, cols, drop = FALSE])
}

subcluster_proportions_by_sample <- function(obj, annotation) {
  meta <- obj@meta.data
  meta$cell <- 1L
  samples <- sample_table(meta)
  clusters <- annotation[, c("subcluster_id", "subcluster_annotation"), drop = FALSE]
  grid <- merge(samples, clusters, by = NULL)
  counts <- aggregate(cell ~ dataset_id + sample_id + group + disease_type + sample_source + usage_level + subcluster_id, meta, sum)
  names(counts)[names(counts) == "cell"] <- "cell_count"
  out <- merge(grid, counts, all.x = TRUE)
  out$cell_count[is.na(out$cell_count)] <- 0L
  totals <- aggregate(cell ~ dataset_id + sample_id, meta, sum)
  names(totals)[names(totals) == "cell"] <- "total_major_celltype_cells"
  out <- merge(out, totals, by = c("dataset_id", "sample_id"), all.x = TRUE)
  out$subcluster_proportion <- out$cell_count / pmax(1, out$total_major_celltype_cells)
  out
}

subcluster_ppns_by_sample <- function(obj, annotation) {
  meta <- obj@meta.data
  rows <- lapply(split(meta, interaction(meta$dataset_id, meta$sample_id, meta$subcluster_id, drop = TRUE)), function(df) {
    data.frame(
      dataset_id = df$dataset_id[1],
      sample_id = df$sample_id[1],
      group = df$group[1],
      disease_type = df$disease_type[1],
      sample_source = df$sample_source[1],
      usage_level = df$usage_level[1],
      subcluster_id = df$subcluster_id[1],
      subcluster_annotation = df$pathological_subtype[1],
      n_cells = nrow(df),
      PPNS_primary_mean = mean(df$PPNS_primary_score, na.rm = TRUE),
      PPNS_primary_median = stats::median(df$PPNS_primary_score, na.rm = TRUE),
      PPNS_full_mean = mean(df$PPNS_full_score, na.rm = TRUE),
      PPNS_full_median = stats::median(df$PPNS_full_score, na.rm = TRUE),
      PPNS_gene_coverage = unique(df$PPNS_primary_gene_coverage)[1],
      stringsAsFactors = FALSE
    )
  })
  out <- do.call(rbind, rows)
  out <- merge(out, annotation[, c("subcluster_id", "subcluster_annotation")], by = c("subcluster_id", "subcluster_annotation"), all.x = TRUE)
  out
}

dataset_direction_summary <- function(prop, subcluster_id, min_n = 2) {
  datasets <- sort(unique(prop$dataset_id))
  parts <- vapply(datasets, function(ds) {
    d <- prop[prop$dataset_id == ds & prop$subcluster_id == subcluster_id & prop$group %in% c("PAH", "Control"), , drop = FALSE]
    pah <- d$subcluster_proportion[d$group == "PAH"]
    ctrl <- d$subcluster_proportion[d$group == "Control"]
    delta <- mean(pah, na.rm = TRUE) - mean(ctrl, na.rm = TRUE)
    p <- safe_wilcox(pah, ctrl, min_n = min_n)
    paste0(ds, ":delta=", round(delta, 4), ",p=", ifelse(is.na(p), "NA", signif(p, 3)))
  }, character(1))
  paste(parts, collapse = " | ")
}

subcluster_enrichment_statistics <- function(obj, annotation, proportions, ppns_by_sample, config) {
  meta <- obj@meta.data
  min_n <- config$subcluster$min_cells_per_group_for_stat %||% 3
  rows <- lapply(annotation$subcluster_id, function(cl) {
    prop_d <- proportions[proportions$subcluster_id == cl & proportions$group %in% c("PAH", "Control"), , drop = FALSE]
    ppns_d <- ppns_by_sample[ppns_by_sample$subcluster_id == cl & ppns_by_sample$group %in% c("PAH", "Control"), , drop = FALSE]
    pah_prop <- prop_d$subcluster_proportion[prop_d$group == "PAH"]
    ctrl_prop <- prop_d$subcluster_proportion[prop_d$group == "Control"]
    pah_ppns <- ppns_d$PPNS_primary_mean[ppns_d$group == "PAH"]
    ctrl_ppns <- ppns_d$PPNS_primary_mean[ppns_d$group == "Control"]
    cl_cells <- meta[meta$subcluster_id == cl, , drop = FALSE]
    other_cells <- meta[meta$subcluster_id != cl, , drop = FALSE]
    data.frame(
      subcluster_id = cl,
      subcluster_annotation = annotation$subcluster_annotation[match(cl, annotation$subcluster_id)],
      PAH_samples_for_proportion = length(unique(prop_d$sample_id[prop_d$group == "PAH"])),
      Control_samples_for_proportion = length(unique(prop_d$sample_id[prop_d$group == "Control"])),
      PAH_vs_Control_proportion_delta = mean(pah_prop, na.rm = TRUE) - mean(ctrl_prop, na.rm = TRUE),
      PAH_vs_Control_proportion_p = safe_wilcox(pah_prop, ctrl_prop, min_n = min_n),
      PAH_vs_Control_PPNS_delta = mean(pah_ppns, na.rm = TRUE) - mean(ctrl_ppns, na.rm = TRUE),
      PAH_vs_Control_PPNS_p = safe_wilcox(pah_ppns, ctrl_ppns, min_n = min_n),
      PPNS_vs_other_subclusters_p = safe_wilcox(cl_cells$PPNS_primary_score, other_cells$PPNS_primary_score, min_n = 20),
      dataset_stratified_consistency = dataset_direction_summary(proportions, cl, min_n = 2),
      stringsAsFactors = FALSE
    )
  })
  out <- do.call(rbind, rows)
  out$PAH_vs_Control_proportion_adj_p <- stats::p.adjust(out$PAH_vs_Control_proportion_p, method = "BH")
  out$PAH_vs_Control_PPNS_adj_p <- stats::p.adjust(out$PAH_vs_Control_PPNS_p, method = "BH")
  out
}

dominance_metrics <- function(meta, subcluster_id) {
  d <- meta[meta$subcluster_id == subcluster_id, , drop = FALSE]
  by_dataset <- sort(table(d$dataset_id), decreasing = TRUE)
  by_sample <- sort(table(d$sample_id), decreasing = TRUE)
  data.frame(
    dominant_dataset = names(by_dataset)[1] %||% NA_character_,
    dominant_dataset_fraction = as.numeric(by_dataset[1]) / max(1, nrow(d)),
    dominant_sample = names(by_sample)[1] %||% NA_character_,
    dominant_sample_fraction = as.numeric(by_sample[1]) / max(1, nrow(d)),
    stringsAsFactors = FALSE
  )
}

marker_support_flag <- function(annotation) {
  pathological_marker_labels(annotation) == "pathology_state_marker_supported"
}

evidence_level_for_row <- function(row) {
  if (!isTRUE(row$coverage_supported) || !isTRUE(row$PPNS_high_relative)) return("not_supported")
  if (!isTRUE(row$not_dominated_by_dataset_or_sample) && row$pathological_evidence_score >= 3) return("dataset_specific_subcluster")
  if (
    row$pathological_evidence_score >= 6 &&
      isTRUE(row$PAH_enriched_by_sample_proportion) &&
      isTRUE(row$sample_level_trend_supported) &&
      isTRUE(row$marker_supported) &&
      isTRUE(row$dataset_direction_supported)
  ) {
    return("high_confidence_pathological_subcluster")
  }
  if (row$pathological_evidence_score >= 4 && isTRUE(row$marker_supported) &&
      (isTRUE(row$PAH_enriched_by_sample_proportion) || isTRUE(row$sample_level_trend_supported))) {
    return("moderate_confidence_pathological_subcluster")
  }
  if (isTRUE(row$marker_supported) || isTRUE(row$PPNS_high_relative)) return("exploratory_subcluster")
  "not_supported"
}

interpretation_note_for <- function(celltype, annotation, level, prop_delta, ppns_delta) {
  base <- paste(celltype, annotation, "is graded as", level, "using fixed PPNS projection and sample-level summaries.")
  if (celltype == "Macrophages/Monocytes" && !is.na(prop_delta) && prop_delta <= 0) {
    return(paste(base, "Overall PAH enrichment is not supported; interpret as state heterogeneity rather than macrophage expansion."))
  }
  if (celltype == "Endothelial cells" && !is.na(ppns_delta) && ppns_delta <= 0) {
    return(paste(base, "Step 5 showed lower endothelial PPNS in PAH, so this remains validation/sensitivity evidence unless a PAH-enriched activated/EndMT-like state is supported."))
  }
  base
}

build_pathological_evidence_summary <- function(obj, spec, annotation, enrichment) {
  meta <- obj@meta.data
  subtype_means <- aggregate(
    cbind(PPNS_primary_score, PPNS_full_score) ~ subcluster_id + pathological_subtype,
    meta,
    function(x) c(mean = mean(x, na.rm = TRUE), median = stats::median(x, na.rm = TRUE))
  )
  flatten <- data.frame(
    subcluster_id = subtype_means$subcluster_id,
    subcluster_annotation = subtype_means$pathological_subtype,
    PPNS_primary_mean = subtype_means$PPNS_primary_score[, "mean"],
    PPNS_primary_median = subtype_means$PPNS_primary_score[, "median"],
    PPNS_full_mean = subtype_means$PPNS_full_score[, "mean"],
    PPNS_full_median = subtype_means$PPNS_full_score[, "median"],
    stringsAsFactors = FALSE
  )
  rows <- lapply(annotation$subcluster_id, function(cl) {
    d <- meta[meta$subcluster_id == cl, , drop = FALSE]
    dom <- dominance_metrics(meta, cl)
    enr <- enrichment[enrichment$subcluster_id == cl, , drop = FALSE]
    f <- flatten[flatten$subcluster_id == cl, , drop = FALSE]
    ann <- annotation[annotation$subcluster_id == cl, , drop = FALSE]
    data.frame(
      celltype = spec$celltype,
      subcluster_id = cl,
      subcluster_annotation = ann$subcluster_annotation[1],
      n_cells = nrow(d),
      n_samples_detected = length(unique(d$sample_id)),
      n_PAH_samples_detected = length(unique(d$sample_id[d$group == "PAH"])),
      n_Control_samples_detected = length(unique(d$sample_id[d$group == "Control"])),
      PPNS_primary_mean = f$PPNS_primary_mean[1],
      PPNS_primary_median = f$PPNS_primary_median[1],
      PPNS_vs_other_subclusters_p = enr$PPNS_vs_other_subclusters_p[1],
      PAH_vs_Control_proportion_delta = enr$PAH_vs_Control_proportion_delta[1],
      PAH_vs_Control_proportion_p = enr$PAH_vs_Control_proportion_p[1],
      PAH_vs_Control_PPNS_delta = enr$PAH_vs_Control_PPNS_delta[1],
      PAH_vs_Control_PPNS_p = enr$PAH_vs_Control_PPNS_p[1],
      dataset_stratified_consistency = enr$dataset_stratified_consistency[1],
      dominant_dataset = dom$dominant_dataset,
      dominant_sample = dom$dominant_sample,
      dominant_dataset_fraction = dom$dominant_dataset_fraction,
      dominant_sample_fraction = dom$dominant_sample_fraction,
      marker_evidence = ann$marker_evidence[1],
      PPNS_gene_coverage = unique(d$PPNS_primary_gene_coverage)[1],
      stringsAsFactors = FALSE
    )
  })
  out <- do.call(rbind, rows)
  ppns_cut <- stats::median(out$PPNS_primary_mean, na.rm = TRUE)
  out$PPNS_high_relative <- out$PPNS_primary_mean >= ppns_cut
  out$PAH_enriched_by_sample_proportion <- out$PAH_vs_Control_proportion_delta > 0
  out$sample_level_trend_supported <- (out$PAH_vs_Control_proportion_delta > 0 & (is.na(out$PAH_vs_Control_proportion_p) | out$PAH_vs_Control_proportion_p < 0.20)) |
    (out$PAH_vs_Control_PPNS_delta > 0 & (is.na(out$PAH_vs_Control_PPNS_p) | out$PAH_vs_Control_PPNS_p < 0.20))
  out$marker_supported <- marker_support_flag(out$subcluster_annotation)
  out$dataset_direction_supported <- grepl("delta=0\\.|delta=[1-9]", out$dataset_stratified_consistency)
  out$not_dominated_by_dataset_or_sample <- out$dominant_dataset_fraction <= 0.85 & out$dominant_sample_fraction <= 0.50
  out$coverage_supported <- out$PPNS_gene_coverage >= 0.70
  criteria <- c(
    "PPNS_high_relative",
    "PAH_enriched_by_sample_proportion",
    "sample_level_trend_supported",
    "marker_supported",
    "dataset_direction_supported",
    "not_dominated_by_dataset_or_sample",
    "coverage_supported"
  )
  out$pathological_evidence_score <- rowSums(out[, criteria, drop = FALSE], na.rm = TRUE)
  out$evidence_level <- vapply(seq_len(nrow(out)), function(i) evidence_level_for_row(out[i, , drop = FALSE]), character(1))
  out$recommended_for_trajectory <- out$evidence_level %in% c("high_confidence_pathological_subcluster", "moderate_confidence_pathological_subcluster") &
    out$celltype %in% c("Fibroblasts", "Smooth muscle cells", "Endothelial cells")
  out$recommended_for_communication <- out$evidence_level %in% c("high_confidence_pathological_subcluster", "moderate_confidence_pathological_subcluster", "exploratory_subcluster") &
    out$marker_supported
  out$recommended_for_target_prioritization <- out$evidence_level %in% c("high_confidence_pathological_subcluster", "moderate_confidence_pathological_subcluster")
  out$interpretation_note <- vapply(seq_len(nrow(out)), function(i) {
    interpretation_note_for(
      out$celltype[i],
      out$subcluster_annotation[i],
      out$evidence_level[i],
      out$PAH_vs_Control_proportion_delta[i],
      out$PAH_vs_Control_PPNS_delta[i]
    )
  }, character(1))
  out
}

plot_subcluster_umap <- function(obj, spec, config) {
  require_package("Seurat")
  pdf(file.path(path_from_config(config, "figures"), paste0(spec$figure_prefix, "_subcluster_UMAP.pdf")), width = 7, height = 6)
  print(Seurat::DimPlot(obj, reduction = "umap", group.by = "pathological_subtype", label = TRUE, repel = TRUE))
  dev.off()
}

plot_subcluster_group_umap <- function(obj, spec, config) {
  require_package("Seurat")
  pdf(file.path(path_from_config(config, "figures"), paste0(spec$figure_prefix, "_subcluster_UMAP_group.pdf")), width = 7, height = 6)
  print(Seurat::DimPlot(obj, reduction = "umap", group.by = "group"))
  dev.off()
}

plot_subcluster_marker_dotplot <- function(obj, marker_list, spec, config) {
  require_package("Seurat")
  genes <- unique(intersect(unlist(marker_list), rownames(obj)))
  if (length(genes) == 0) return(invisible(NULL))
  pdf(file.path(path_from_config(config, "figures"), paste0(spec$figure_prefix, "_subcluster_marker_dotplot.pdf")), width = 11, height = 5)
  print(Seurat::DotPlot(obj, features = genes, group.by = "pathological_subtype") + ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1)))
  dev.off()
}

plot_subcluster_PPNS <- function(obj, spec, config) {
  require_package("Seurat")
  pdf(file.path(path_from_config(config, "figures"), paste0(spec$figure_prefix, "_subcluster_PPNS_featureplot.pdf")), width = 7, height = 6)
  print(Seurat::FeaturePlot(obj, features = "PPNS_primary_score", reduction = "umap"))
  dev.off()
  pdf(file.path(path_from_config(config, "figures"), paste0(spec$figure_prefix, "_subcluster_PPNS_violin.pdf")), width = 9, height = 5)
  print(Seurat::VlnPlot(obj, features = "PPNS_primary_score", group.by = "pathological_subtype", split.by = "group", pt.size = 0) +
    ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1)))
  dev.off()
}

plot_subtype_proportion <- function(proportions, spec, config) {
  require_package("ggplot2")
  p <- ggplot2::ggplot(proportions, ggplot2::aes(sample_id, subcluster_proportion, fill = subcluster_annotation)) +
    ggplot2::geom_col() +
    ggplot2::facet_grid(. ~ group, scales = "free_x", space = "free_x") +
    ggplot2::labs(title = paste(spec$display, "subcluster proportions"), x = "Sample", y = "Proportion") +
    theme_publication() +
    ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1))
  save_ggplot(p, file.path(path_from_config(config, "figures"), paste0(spec$figure_prefix, "_subcluster_proportion_by_sample.pdf")), width = 10, height = 5)
}

priority_module_for_row <- function(row) {
  if (row$evidence_level %in% c("not_supported", "dataset_specific_subcluster")) return(ifelse(row$evidence_level == "dataset_specific_subcluster", "sensitivity_only", "not_recommended"))
  if (row$celltype == "Macrophages/Monocytes" && isTRUE(row$recommended_for_communication)) return("communication")
  if (isTRUE(row$recommended_for_trajectory)) return("trajectory")
  if (isTRUE(row$recommended_for_communication)) return("communication")
  if (isTRUE(row$recommended_for_target_prioritization)) return("target_prioritization")
  "sensitivity_only"
}

write_global_pathological_summaries <- function(config) {
  specs <- lapply(c("Fibroblast", "SMC", "Macrophage", "EC"), subcluster_output_spec)
  evidence_paths <- file.path(path_from_config(config, "tables"), vapply(specs, `[[`, character(1), "evidence_file"))
  available <- file.exists(evidence_paths)
  evidence <- do.call(rbind, lapply(evidence_paths[available], read_csv_if_exists))
  if (is.null(evidence) || nrow(evidence) == 0) return(invisible(FALSE))

  safe_write_csv(evidence, file.path(path_from_config(config, "tables"), "pathological_subcluster_candidate_summary.csv"))

  summary <- aggregate(
    cbind(n_cells, pathological_evidence_score) ~ celltype,
    evidence,
    function(x) c(total = sum(x, na.rm = TRUE), max = max(x, na.rm = TRUE))
  )
  summary_out <- data.frame(
    celltype = summary$celltype,
    total_cells_across_subclusters = summary$n_cells[, "total"],
    max_pathological_evidence_score = summary$pathological_evidence_score[, "max"],
    n_subclusters = as.numeric(table(evidence$celltype)[summary$celltype]),
    n_high_confidence = vapply(summary$celltype, function(ct) sum(evidence$celltype == ct & evidence$evidence_level == "high_confidence_pathological_subcluster"), numeric(1)),
    n_moderate_confidence = vapply(summary$celltype, function(ct) sum(evidence$celltype == ct & evidence$evidence_level == "moderate_confidence_pathological_subcluster"), numeric(1)),
    n_exploratory = vapply(summary$celltype, function(ct) sum(evidence$celltype == ct & evidence$evidence_level == "exploratory_subcluster"), numeric(1)),
    best_subcluster = vapply(summary$celltype, function(ct) {
      d <- evidence[evidence$celltype == ct, , drop = FALSE]
      d <- d[order(-d$pathological_evidence_score, -d$PPNS_primary_mean, -d$PAH_vs_Control_proportion_delta), , drop = FALSE]
      paste(d$subcluster_id[1], d$subcluster_annotation[1], sep = ": ")
    }, character(1)),
    stringsAsFactors = FALSE
  )
  safe_write_csv(summary_out, file.path(path_from_config(config, "tables"), "subcluster_analysis_summary.csv"))

  priority <- evidence[order(-evidence$pathological_evidence_score, -evidence$PPNS_primary_mean, -evidence$PAH_vs_Control_proportion_delta), , drop = FALSE]
  priority$priority_rank <- seq_len(nrow(priority))
  priority$recommended_next_module <- vapply(seq_len(nrow(priority)), function(i) priority_module_for_row(priority[i, , drop = FALSE]), character(1))
  priority$reason <- paste0(
    priority$evidence_level,
    "; score=", priority$pathological_evidence_score,
    "; PPNS_mean=", round(priority$PPNS_primary_mean, 4),
    "; proportion_delta=", round(priority$PAH_vs_Control_proportion_delta, 4)
  )
  priority_out <- priority[, c("celltype", "subcluster_id", "subcluster_annotation", "priority_rank", "recommended_next_module", "reason")]
  safe_write_csv(priority_out, file.path(path_from_config(config, "tables"), "pathological_subcluster_priority_for_downstream.csv"))

  log_file <- file.path(path_from_config(config, "logs"), "pathological_subcluster_analysis_log.txt")
  writeLines(c(
    paste("Step 6 pathological subcluster analysis summary generated at:", Sys.time()),
    "Scope: integrated lung/vascular pathological subcluster analysis only.",
    "Only the current robustness recheck is run in this script.",
    paste("Evidence tables combined:", paste(basename(evidence_paths[available]), collapse = "; ")),
    "",
    capture.output(print(summary_out)),
    "",
    capture.output(sessionInfo())
  ), log_file)
  invisible(TRUE)
}

save_subcluster_outputs <- function(obj, spec, config, markers, annotation, ppns_by_sample, proportions, enrichment, evidence) {
  obj_dir <- path_from_config(config, "objects")
  table_dir <- path_from_config(config, "tables")
  safe_write_rds(obj, file.path(obj_dir, spec$object_file))
  safe_write_rds(obj, file.path(obj_dir, spec$legacy_object_file))
  safe_write_csv(markers, file.path(table_dir, paste0(spec$table_prefix, "_subcluster_markers.csv")))
  safe_write_csv(annotation, file.path(table_dir, paste0(spec$table_prefix, "_subcluster_annotation.csv")))
  safe_write_csv(ppns_by_sample, file.path(table_dir, paste0(spec$table_prefix, "_subcluster_PPNS_by_sample.csv")))
  safe_write_csv(proportions, file.path(table_dir, paste0(spec$table_prefix, "_subcluster_proportion_by_sample.csv")))
  safe_write_csv(enrichment, file.path(table_dir, paste0(spec$table_prefix, "_subcluster_PAH_enrichment_statistics.csv")))
  safe_write_csv(evidence, file.path(table_dir, spec$evidence_file))
}

run_major_subcluster <- function(prefix, cell_patterns, marker_list, score_names, config, log_name) {
  require_package("Seurat")
  spec <- subcluster_output_spec(prefix)
  log_file <- file.path(path_from_config(config, "logs"), log_name)
  global_log <- file.path(path_from_config(config, "logs"), "pathological_subcluster_analysis_log.txt")
  ensure_dir(dirname(log_file))
  ensure_dir(dirname(global_log))
  log_message(paste("Starting Step 6 subcluster analysis for", spec$celltype), log_file)
  log_message(paste("Starting Step 6 subcluster analysis for", spec$celltype), global_log)
  check_step5_inputs(config, log_file)

  obj <- load_scRNA_for_subcluster(config)
  obj <- ensure_metadata_fields(obj)
  sub <- subset_major_celltype(obj, cell_patterns)
  if (!check_min_cells(sub, config$subcluster$min_cells_per_major_type, spec$celltype, log_file)) {
    writeLines(c(
      paste("script:", log_name),
      paste("timestamp:", Sys.time()),
      paste("major_celltype:", spec$celltype),
      paste("cells:", ncol(sub)),
      "status: skipped_insufficient_cells",
      capture.output(sessionInfo())
    ), log_file, useBytes = TRUE)
    return(invisible(FALSE))
  }

  sub <- ensure_metadata_fields(sub)
  sub <- ensure_ppns(sub, config, log_file)
  log_message(paste("Cells retained:", ncol(sub), "primary_PPNS_coverage:", round(unique(sub$PPNS_primary_gene_coverage)[1], 3)), log_file)

  sub <- run_subcluster_pipeline(sub, config, log_file)
  markers <- find_subcluster_markers(sub, config, log_file)
  subtype_annotation <- assign_subtype_by_markers(sub, marker_list)
  cluster_map <- setNames(subtype_annotation$pathological_subtype, subtype_annotation$cluster)
  sub$pathological_subtype <- harmonize_subtype_labels(cluster_map[as.character(sub$seurat_clusters)])
  sub$subcluster_id <- as.character(sub$seurat_clusters)
  sub <- calculate_pathological_scores(sub, score_names)

  annotation <- build_subcluster_annotation(sub, subtype_annotation, marker_list, spec)
  proportions <- subcluster_proportions_by_sample(sub, annotation)
  ppns_by_sample <- subcluster_ppns_by_sample(sub, annotation)
  enrichment <- subcluster_enrichment_statistics(sub, annotation, proportions, ppns_by_sample, config)
  evidence <- build_pathological_evidence_summary(sub, spec, annotation, enrichment)

  save_subcluster_outputs(sub, spec, config, markers, annotation, ppns_by_sample, proportions, enrichment, evidence)
  plot_subcluster_umap(sub, spec, config)
  plot_subcluster_group_umap(sub, spec, config)
  plot_subcluster_PPNS(sub, spec, config)
  plot_subcluster_marker_dotplot(sub, marker_list, spec, config)
  plot_subtype_proportion(proportions, spec, config)

  write_global_pathological_summaries(config)
  writeLines(c(
    paste("script:", log_name),
    paste("timestamp:", Sys.time()),
    paste("major_celltype:", spec$celltype),
    paste("cells:", ncol(sub)),
    paste("subclusters:", paste(sort(unique(sub$subcluster_id)), collapse = ";")),
    paste("primary_PPNS_coverage:", unique(sub$PPNS_primary_gene_coverage)[1]),
    "status: completed",
    "",
    capture.output(sessionInfo())
  ), log_file)
  log_message(paste("Completed Step 6 subcluster analysis for", spec$celltype), global_log)
  TRUE
}

refresh_major_subcluster_outputs <- function(prefix, marker_list, score_names, config, log_name = NULL) {
  require_package("Seurat")
  spec <- subcluster_output_spec(prefix)
  log_file <- file.path(path_from_config(config, "logs"), log_name %||% paste0(spec$table_prefix, "_subcluster_refresh_log.txt"))
  object_path <- file.path(path_from_config(config, "objects"), spec$object_file)
  if (!file.exists(object_path)) stop("Missing completed subcluster object: ", object_path, call. = FALSE)
  log_message(paste("Refreshing Step 6 annotations and evidence for", spec$celltype), log_file)

  sub <- readRDS(object_path)
  sub <- ensure_metadata_fields(sub)
  sub <- ensure_ppns(sub, config, log_file)
  subtype_annotation <- assign_subtype_by_markers(sub, marker_list)
  cluster_map <- setNames(subtype_annotation$pathological_subtype, subtype_annotation$cluster)
  sub$pathological_subtype <- harmonize_subtype_labels(cluster_map[as.character(sub$seurat_clusters)])
  sub$subcluster_id <- as.character(sub$seurat_clusters)
  sub <- calculate_pathological_scores(sub, score_names)

  marker_path <- file.path(path_from_config(config, "tables"), paste0(spec$table_prefix, "_subcluster_markers.csv"))
  markers <- if (file.exists(marker_path)) read_csv_if_exists(marker_path) else find_subcluster_markers(sub, config, log_file)
  annotation <- build_subcluster_annotation(sub, subtype_annotation, marker_list, spec)
  proportions <- subcluster_proportions_by_sample(sub, annotation)
  ppns_by_sample <- subcluster_ppns_by_sample(sub, annotation)
  enrichment <- subcluster_enrichment_statistics(sub, annotation, proportions, ppns_by_sample, config)
  evidence <- build_pathological_evidence_summary(sub, spec, annotation, enrichment)

  save_subcluster_outputs(sub, spec, config, markers, annotation, ppns_by_sample, proportions, enrichment, evidence)
  plot_subcluster_umap(sub, spec, config)
  plot_subcluster_group_umap(sub, spec, config)
  plot_subcluster_PPNS(sub, spec, config)
  plot_subcluster_marker_dotplot(sub, marker_list, spec, config)
  plot_subtype_proportion(proportions, spec, config)
  write_global_pathological_summaries(config)
  log_message(paste("Completed Step 6 refresh for", spec$celltype), log_file)
  invisible(TRUE)
}

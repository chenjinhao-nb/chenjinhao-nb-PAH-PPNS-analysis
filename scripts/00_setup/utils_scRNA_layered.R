source(file.path("scripts", "00_setup", "utils_io.R"))
source(file.path("scripts", "00_setup", "utils_scRNA.R"))
source(file.path("scripts", "00_setup", "utils_annotation.R"))
source(file.path("scripts", "00_setup", "utils_scoring_scRNA.R"))

layered_scRNA_context <- function() {
  config <- read_config()
  list(
    config = config,
    tables_dir = path_from_config(config, "tables"),
    figures_dir = path_from_config(config, "figures"),
    objects_dir = path_from_config(config, "objects"),
    logs_dir = path_from_config(config, "logs"),
    sc_processed_dir = scRNA_path(config, "processed_dir"),
    log_file = file.path(path_from_config(config, "logs"), "scRNA_processing_PPNS_projection_log.txt"),
    qc_log_file = file.path(path_from_config(config, "logs"), "scRNA_QC_log.txt")
  )
}

layered_dataset_plan <- function() {
  data.frame(
    dataset_id = c("GSE169471", "GSE210248", "GSE228643", "GSE233189", "GSE164493"),
    usage_level = c(
      "single_cell_primary_atlas",
      "single_cell_vascular_validation",
      "single_cell_vascular_sensitivity_validation",
      "single_cell_immune_validation",
      "single_cell_immune_validation"
    ),
    sample_source = c("whole lung", "pulmonary artery", "pulmonary artery PH-PF", "PBMC/monocyte", "PBMC/dendritic cell"),
    primary_object = c(
      "scRNA_GSE169471_primary_atlas_annotated.rds",
      "scRNA_GSE210248_vascular_validation_annotated.rds",
      "scRNA_GSE228643_vascular_sensitivity_annotated.rds",
      "scRNA_GSE233189_immune_validation_annotated.rds",
      "scRNA_GSE164493_immune_validation_annotated.rds"
    ),
    stringsAsFactors = FALSE
  )
}

layered_log <- function(ctx, text) {
  log_message(text, ctx$log_file)
}

layered_qc_log <- function(ctx, text) {
  log_message(text, ctx$qc_log_file)
}

copy_if_needed <- function(from, to) {
  ensure_dir(dirname(to))
  if (!file.exists(to)) {
    ok <- file.copy(from, to, overwrite = TRUE)
    if (!ok) stop("Failed to copy ", from, " to ", to, call. = FALSE)
  }
  invisible(to)
}

untar_if_needed <- function(archive, exdir) {
  ensure_dir(exdir)
  marker <- file.path(exdir, ".extract_complete")
  if (!file.exists(marker)) {
    utils::untar(archive, exdir = exdir)
    writeLines(as.character(Sys.time()), marker)
  }
  invisible(exdir)
}

safe_read_csv_layered <- function(path) {
  if (!file.exists(path)) return(data.frame())
  utils::read.csv(path, stringsAsFactors = FALSE, check.names = FALSE)
}

metadata_file_for_dataset <- function(dataset_id) {
  candidates <- c(
    file.path("data", "raw", "GEO", "metadata", dataset_id, paste0(dataset_id, "_sample_metadata.csv")),
    file.path("data", "metadata", paste0(dataset_id, "_sample_metadata.csv"))
  )
  hit <- candidates[file.exists(candidates)]
  if (length(hit) == 0) "" else hit[1]
}

metadata_text <- function(row) {
  paste(as.character(row), collapse = " | ")
}

group_from_text <- function(text) {
  lower <- tolower(text)
  if (grepl("disease state: *control|disease status: *control", lower)) return("Control")
  if (grepl("disease state: *phpf|disease status: *phpf|disease state: *ph-pf", lower)) return("PH-PF")
  if (grepl("disease state: *ipah|genotype: *ipah", lower)) return("PAH")
  if (grepl("disease state: *pah|pah patient|pulmonary arterial hypertension", lower)) return("PAH")
  if (grepl("ph-pf|phpf", lower)) return("PH-PF")
  if (grepl("ipah", lower)) return("PAH")
  if (grepl("\\bpah\\b", lower)) return("PAH")
  if (grepl("healthy control|control subject|control|unused donor", lower)) return("Control")
  "Unknown"
}

disease_from_group <- function(group) {
  if (group == "Control") return("Control")
  if (group == "PH-PF") return("PH-PF")
  if (group == "PAH") return("PAH")
  "Unknown"
}

metadata_for_sample <- function(dataset_id, sample_token) {
  md <- safe_read_csv_layered(metadata_file_for_dataset(dataset_id))
  if (nrow(md) == 0) {
    return(list(group = "Unknown", disease_type = "Unknown", source = "", organism = "Homo sapiens", title = sample_token))
  }
  hit <- rep(FALSE, nrow(md))
  for (col in intersect(c("geo_accession", "title", "supplementary_file_1", "supplementary_file_2", "supplementary_file_3"), names(md))) {
    hit <- hit | grepl(sample_token, md[[col]], fixed = TRUE)
  }
  if (!any(hit) && grepl("^GSM", sample_token)) {
    hit <- md$geo_accession == sub("_.*$", "", sample_token)
  }
  row <- md[if (any(hit)) which(hit)[1] else 1, , drop = FALSE]
  text <- metadata_text(row)
  group <- group_from_text(text)
  list(
    group = group,
    disease_type = disease_from_group(group),
    source = if ("source_name_ch1" %in% names(row)) row$source_name_ch1[1] else "",
    organism = if ("organism_ch1" %in% names(row)) row$organism_ch1[1] else "Homo sapiens",
    title = if ("title" %in% names(row)) row$title[1] else sample_token
  )
}

build_gse228643_sample_folders <- function(ctx) {
  root <- file.path(ctx$sc_processed_dir, "GSE228643")
  files <- list.files(root, full.names = TRUE)
  mtx <- files[grepl("_matrix\\.mtx\\.gz$", basename(files))]
  for (m in mtx) {
    prefix <- sub("_matrix\\.mtx\\.gz$", "", basename(m))
    subdir <- file.path(root, prefix)
    ensure_dir(subdir)
    copy_if_needed(m, file.path(subdir, "matrix.mtx.gz"))
    f <- file.path(root, paste0(prefix, "_features.tsv.gz"))
    b <- file.path(root, paste0(prefix, "_barcodes.tsv.gz"))
    if (file.exists(f)) copy_if_needed(f, file.path(subdir, "features.tsv.gz"))
    if (file.exists(b)) copy_if_needed(b, file.path(subdir, "barcodes.tsv.gz"))
  }
}

run_scRNA_import_layered <- function() {
  ctx <- layered_scRNA_context()
  ensure_dir(ctx$sc_processed_dir)
  ensure_dir(ctx$tables_dir)
  ensure_dir(ctx$logs_dir)
  if (file.exists(ctx$log_file)) file.remove(ctx$log_file)
  if (file.exists(ctx$qc_log_file)) file.remove(ctx$qc_log_file)
  layered_log(ctx, "Starting layered scRNA import. No downstream pathological subclustering or trajectory modules will be run.")

  required_inputs <- c(
    file.path(ctx$tables_dir, "dataset_readiness_summary.csv"),
    file.path(ctx$tables_dir, "dataset_download_status.csv"),
    file.path(ctx$tables_dir, "dataset_sample_metadata_all.csv"),
    file.path(ctx$tables_dir, "PPNS_signature_final_QC_recommended.csv"),
    file.path(ctx$tables_dir, "PPNS_signature_final.csv"),
    file.path(ctx$tables_dir, "PPNS_signature_QC_summary.csv")
  )
  missing_inputs <- required_inputs[!file.exists(required_inputs)]
  if (length(missing_inputs) > 0) stop("Missing required input file(s): ", paste(missing_inputs, collapse = "; "), call. = FALSE)

  archives <- list(
    GSE169471 = file.path("data", "raw", "GEO", "supplementary", "GSE169471", "GSE169471_RAW.tar"),
    GSE210248 = file.path("data", "raw", "GEO", "supplementary", "GSE210248", "GSE210248_Human_PA_Integrated.tar.gz"),
    GSE228643 = file.path("data", "raw", "GEO", "supplementary", "GSE228643", "GSE228643_RAW.tar")
  )
  for (ds in names(archives)) {
    if (file.exists(archives[[ds]])) {
      untar_if_needed(archives[[ds]], file.path(ctx$sc_processed_dir, ds))
      layered_log(ctx, paste("Extracted/verified", ds, "cache into", file.path(ctx$sc_processed_dir, ds)))
    } else {
      layered_log(ctx, paste("WARNING: missing archive for", ds, archives[[ds]]))
    }
  }

  copy_if_needed(file.path("data", "raw", "GEO", "supplementary", "GSE233189", "GSE233189_barcodes.tsv.gz"), file.path(ctx$sc_processed_dir, "GSE233189", "barcodes.tsv.gz"))
  copy_if_needed(file.path("data", "raw", "GEO", "supplementary", "GSE233189", "GSE233189_features.tsv.gz"), file.path(ctx$sc_processed_dir, "GSE233189", "features.tsv.gz"))
  copy_if_needed(file.path("data", "raw", "GEO", "supplementary", "GSE233189", "GSE233189_matrix.mtx.gz"), file.path(ctx$sc_processed_dir, "GSE233189", "matrix.mtx.gz"))
  copy_if_needed(file.path("data", "raw", "GEO", "supplementary", "GSE164493", "GSE164493_barcodes.tsv.gz"), file.path(ctx$sc_processed_dir, "GSE164493", "barcodes.tsv.gz"))
  copy_if_needed(file.path("data", "raw", "GEO", "supplementary", "GSE164493", "GSE164493_genes.tsv.gz"), file.path(ctx$sc_processed_dir, "GSE164493", "features.tsv.gz"))
  copy_if_needed(file.path("data", "raw", "GEO", "supplementary", "GSE164493", "GSE164493_matrix.mtx.gz"), file.path(ctx$sc_processed_dir, "GSE164493", "matrix.mtx.gz"))
  build_gse228643_sample_folders(ctx)

  plan <- layered_dataset_plan()
  rows <- list()
  add_row <- function(dataset_id, sample_id, file_path, file_format, integrated = FALSE, warning = "") {
    idx <- match(dataset_id, plan$dataset_id)
    meta <- metadata_for_sample(dataset_id, sample_id)
    rows[[length(rows) + 1]] <<- data.frame(
      dataset_id = dataset_id,
      sample_id = sample_id,
      file_path = normalizePath(file_path, winslash = "/", mustWork = FALSE),
      file_format = file_format,
      organism = meta$organism,
      group = meta$group,
      disease_type = meta$disease_type,
      sample_source = plan$sample_source[idx],
      usage_level = plan$usage_level[idx],
      integrated_matrix = integrated,
      human_only_pass = grepl("Homo sapiens|human", paste(meta$organism, plan$sample_source[idx]), ignore.case = TRUE),
      warning = warning,
      stringsAsFactors = FALSE
    )
  }

  for (h5 in list.files(file.path(ctx$sc_processed_dir, "GSE169471"), pattern = "\\.h5$", full.names = TRUE)) {
    add_row("GSE169471", sub("_raw_feature_bc_matrix\\.h5$", "", basename(h5)), h5, "h5", FALSE)
  }
  g210 <- file.path(ctx$sc_processed_dir, "GSE210248", "Human_PA_Integrated")
  if (dir.exists(g210)) add_row("GSE210248", "GSE210248_Human_PA_Integrated", g210, "10x_folder", TRUE)
  for (subdir in list.dirs(file.path(ctx$sc_processed_dir, "GSE228643"), recursive = FALSE, full.names = TRUE)) {
    if (file.exists(file.path(subdir, "matrix.mtx.gz"))) add_row("GSE228643", basename(subdir), subdir, "10x_folder", FALSE)
  }
  add_row("GSE233189", "GSE233189_aggregated_PBMC", file.path(ctx$sc_processed_dir, "GSE233189"), "10x_folder", TRUE, "Aggregated matrix has no sample-resolved barcode metadata; group-level inference limited.")
  add_row("GSE164493", "GSE164493_aggregated_DC", file.path(ctx$sc_processed_dir, "GSE164493"), "10x_folder", TRUE, "Aggregated matrix has no sample-resolved barcode metadata; group-level inference limited.")

  dataset_list <- if (length(rows) == 0) data.frame() else do.call(rbind, rows)
  dataset_list$group[dataset_list$dataset_id %in% c("GSE210248", "GSE233189", "GSE164493")] <- "Unknown"
  dataset_list$disease_type[dataset_list$dataset_id %in% c("GSE210248", "GSE233189", "GSE164493")] <- "Unknown"
  dataset_list$usable_for_scRNA <- file.exists(dataset_list$file_path) | dir.exists(dataset_list$file_path)
  safe_write_csv(dataset_list, file.path(ctx$tables_dir, "scRNA_dataset_list.csv"))
  layered_log(ctx, paste("Wrote scRNA_dataset_list.csv with", nrow(dataset_list), "entries."))
}

read_count_matrix_layered <- function(path, format) {
  require_package("Seurat")
  if (format == "h5") return(Seurat::Read10X_h5(path))
  if (format == "10x_folder") return(Seurat::Read10X(path))
  stop("Unsupported layered scRNA file format: ", format, call. = FALSE)
}

make_cell_ids_unique <- function(obj, sample_id) {
  colnames(obj) <- paste(sanitize_filename(sample_id), colnames(obj), sep = "_")
  obj
}

apply_dataset_cell_metadata <- function(obj, dataset_id, sample_id, group, disease_type, usage_level, sample_source) {
  obj$dataset_id <- dataset_id
  obj$sample_id <- sample_id
  obj$group <- group
  obj$disease_type <- disease_type
  obj$sample_source <- sample_source
  obj$usage_level <- usage_level
  obj$batch <- sample_id
  obj
}

read_gse210248_cell_metadata <- function() {
  path <- file.path("data", "raw", "GEO", "supplementary", "GSE210248", "GSE210248_Human_PA_Metadata.csv.gz")
  if (!file.exists(path)) return(data.frame())
  md <- utils::read.csv2(gzfile(path), row.names = 1, stringsAsFactors = FALSE, check.names = FALSE)
  md$cell_barcode_original <- rownames(md)
  md
}

apply_gse210248_cell_metadata <- function(obj, sample_prefix) {
  md <- read_gse210248_cell_metadata()
  if (nrow(md) == 0) return(obj)
  original <- sub(paste0("^", sanitize_filename(sample_prefix), "_"), "", colnames(obj))
  hit <- match(original, md$cell_barcode_original)
  mapped <- !is.na(hit)
  obj$celltype_author <- NA_character_
  obj$compartment_author <- NA_character_
  obj$sample_id[mapped] <- md$orig.ident[hit[mapped]]
  obj$batch[mapped] <- md$orig.ident[hit[mapped]]
  obj$group[mapped] <- ifelse(toupper(md$disease[hit[mapped]]) == "PAH", "PAH", "Control")
  obj$disease_type[mapped] <- obj$group[mapped]
  if ("Cell_annotation" %in% names(md)) obj$celltype_author[mapped] <- md$Cell_annotation[hit[mapped]]
  if ("Compartments" %in% names(md)) obj$compartment_author[mapped] <- md$Compartments[hit[mapped]]
  obj$metadata_mapping_status <- ifelse(mapped, "GSE210248_cell_metadata_mapped", "GSE210248_cell_metadata_unmapped")
  obj
}

run_scRNA_create_objects_layered <- function() {
  ctx <- layered_scRNA_context()
  require_package("Seurat")
  input <- file.path(ctx$tables_dir, "scRNA_dataset_list.csv")
  if (!file.exists(input)) stop("Missing input file: results/tables/scRNA_dataset_list.csv", call. = FALSE)
  ds <- read_csv_if_exists(input)
  ds <- ds[ds$usable_for_scRNA == TRUE & ds$human_only_pass == TRUE, , drop = FALSE]
  raw_dir <- file.path(ctx$objects_dir, "scRNA_raw_layered_objects")
  ensure_dir(raw_dir)
  rows <- list()
  for (i in seq_len(nrow(ds))) {
    row <- ds[i, , drop = FALSE]
    object_path <- file.path(raw_dir, paste0(sanitize_filename(row$sample_id), ".rds"))
    status <- "created"
    error <- ""
    cells_raw <- NA_integer_
    tryCatch({
      if (file.exists(object_path)) {
        obj <- load_seurat_object(object_path)
      } else {
        mat <- read_count_matrix_layered(row$file_path, row$file_format)
        if (is.list(mat)) mat <- mat[[1]]
        obj <- Seurat::CreateSeuratObject(counts = mat, project = row$dataset_id, min.cells = ctx$config$scRNA$qc$min_cells_per_gene)
        obj <- make_cell_ids_unique(obj, row$sample_id)
        obj <- apply_dataset_cell_metadata(obj, row$dataset_id, row$sample_id, row$group, row$disease_type, row$usage_level, row$sample_source)
        if (row$dataset_id == "GSE210248") {
          obj <- apply_gse210248_cell_metadata(obj, row$sample_id)
        }
        save_seurat_object(obj, object_path)
      }
      cells_raw <- ncol(obj)
    }, error = function(e) {
      status <<- "failed"
      error <<- conditionMessage(e)
      object_path <<- ""
      layered_log(ctx, paste("WARNING: failed to create raw object for", row$sample_id, error))
    })
    rows[[length(rows) + 1]] <- data.frame(row, object_path = object_path, cells_raw = cells_raw, create_status = status, create_error = error, stringsAsFactors = FALSE)
  }
  meta <- do.call(rbind, rows)
  safe_write_csv(meta, file.path(ctx$tables_dir, "scRNA_sample_metadata_clean.csv"))
  layered_log(ctx, paste("Created raw layered Seurat objects:", sum(meta$create_status == "created"), "of", nrow(meta)))
}

qc_threshold_for_dataset <- function(config, dataset_id) {
  base <- config$scRNA$qc
  if (dataset_id %in% c("GSE233189", "GSE164493")) {
    return(list(min_features = 100, max_features = 6500, max_percent_mt = base$relaxed_max_percent_mt))
  }
  list(min_features = base$min_features, max_features = base$max_features, max_percent_mt = base$max_percent_mt)
}

run_qc_one <- function(obj, config) {
  obj <- calculate_percent_mito(obj)
  dataset_id <- unique(obj$dataset_id)[1]
  thr <- qc_threshold_for_dataset(config, dataset_id)
  before <- ncol(obj)
  keep <- obj$nFeature_RNA > thr$min_features & obj$nFeature_RNA < thr$max_features & obj$percent.mt < thr$max_percent_mt
  filtered <- obj[, keep]
  list(object = filtered, before = before, after = ncol(filtered), threshold = thr)
}

run_scRNA_QC_layered <- function() {
  ctx <- layered_scRNA_context()
  require_package("Seurat")
  require_package("ggplot2")
  input <- file.path(ctx$tables_dir, "scRNA_sample_metadata_clean.csv")
  if (!file.exists(input)) stop("Missing input file: results/tables/scRNA_sample_metadata_clean.csv", call. = FALSE)
  meta <- read_csv_if_exists(input)
  meta <- meta[meta$create_status == "created" & nzchar(meta$object_path), , drop = FALSE]
  qc_dir <- file.path(ctx$objects_dir, "scRNA_qc_layered_objects")
  ensure_dir(qc_dir)
  rows <- list()
  for (i in seq_len(nrow(meta))) {
    obj <- load_seurat_object(meta$object_path[i])
    qc <- run_qc_one(obj, ctx$config)
    obj_after_qc <- qc$object
    removed_doublets <- 0
    doublet_note <- "doublet removal skipped"
    if (requireNamespace("scDblFinder", quietly = TRUE) && requireNamespace("SingleCellExperiment", quietly = TRUE)) {
      tryCatch({
        sce <- Seurat::as.SingleCellExperiment(qc$object)
        sce <- scDblFinder::scDblFinder(sce, dbr = ctx$config$scRNA$doublet$expected_doublet_rate)
        qc$object$doublet_class <- sce$scDblFinder.class
        before_doublet <- ncol(qc$object)
        qc$object <- qc$object[, qc$object$doublet_class != "doublet"]
        removed_doublets <- before_doublet - ncol(qc$object)
        doublet_note <- "scDblFinder"
      }, error = function(e) {
        doublet_note <<- paste("doublet warning:", conditionMessage(e))
        layered_qc_log(ctx, paste("WARNING:", meta$sample_id[i], doublet_note))
      })
    } else {
      layered_qc_log(ctx, paste("WARNING:", meta$sample_id[i], "scDblFinder unavailable; doublet removal skipped."))
    }
    out <- file.path(qc_dir, paste0(sanitize_filename(meta$sample_id[i]), ".rds"))
    save_seurat_object(qc$object, out)
    sample_keys <- unique(paste(qc$object$sample_id, qc$object$group, sep = "||"))
    if (length(sample_keys) == 0) sample_keys <- paste(meta$sample_id[i], meta$group[i], sep = "||")
    for (key in sample_keys) {
      parts <- strsplit(key, "\\|\\|")[[1]]
      sid <- parts[1]
      grp <- if (length(parts) > 1) parts[2] else meta$group[i]
      before_idx <- obj$sample_id == sid & obj$group == grp
      after_idx <- obj_after_qc$sample_id == sid & obj_after_qc$group == grp
      final_idx <- qc$object$sample_id == sid & qc$object$group == grp
      rows[[length(rows) + 1]] <- data.frame(
        dataset_id = meta$dataset_id[i], sample_id = sid, group = grp,
        disease_type = disease_from_group(grp), sample_source = meta$sample_source[i], usage_level = meta$usage_level[i],
        cells_before_QC = sum(before_idx), cells_after_QC = sum(after_idx),
        doublets_removed = sum(after_idx) - sum(final_idx), final_cells = sum(final_idx),
        min_features = qc$threshold$min_features, max_features = qc$threshold$max_features, max_percent_mt = qc$threshold$max_percent_mt,
        median_nFeature_RNA = stats::median(qc$object$nFeature_RNA[final_idx], na.rm = TRUE),
        median_nCount_RNA = stats::median(qc$object$nCount_RNA[final_idx], na.rm = TRUE),
        median_percent_mt = stats::median(qc$object$percent.mt[final_idx], na.rm = TRUE),
        object_path = out, doublet_note = doublet_note, stringsAsFactors = FALSE
      )
    }
  }
  qc_sample <- do.call(rbind, rows)
  safe_write_csv(qc_sample, file.path(ctx$tables_dir, "scRNA_QC_summary_by_sample.csv"))
  qc_dataset <- aggregate(cbind(cells_before_QC, cells_after_QC, doublets_removed, final_cells) ~ dataset_id + usage_level, qc_sample, sum)
  safe_write_csv(qc_dataset, file.path(ctx$tables_dir, "scRNA_QC_summary_by_dataset.csv"))

  plot_meta <- do.call(rbind, lapply(qc_sample$object_path, function(p) {
    obj <- load_seurat_object(p)
    obj@meta.data[, c("dataset_id", "sample_id", "group", "nFeature_RNA", "nCount_RNA", "percent.mt", "percent.ribo"), drop = FALSE]
  }))
  p_vln <- ggplot2::ggplot(plot_meta, ggplot2::aes(dataset_id, nFeature_RNA, fill = group)) +
    ggplot2::geom_violin(scale = "width", trim = TRUE) +
    ggplot2::facet_wrap(~dataset_id, scales = "free_x") +
    ggplot2::labs(title = "scRNA QC nFeature by dataset", x = NULL, y = "nFeature_RNA") +
    theme_publication()
  save_ggplot(p_vln, file.path(ctx$figures_dir, "scRNA_QC_violin_by_dataset.pdf"), 10, 6)
  p_scatter <- ggplot2::ggplot(plot_meta, ggplot2::aes(nCount_RNA, nFeature_RNA, color = dataset_id)) +
    ggplot2::geom_point(size = 0.25, alpha = 0.35) +
    ggplot2::scale_x_log10() +
    ggplot2::labs(title = "scRNA QC nCount vs nFeature", x = "nCount_RNA", y = "nFeature_RNA") +
    theme_publication()
  save_ggplot(p_scatter, file.path(ctx$figures_dir, "scRNA_QC_scatter_nCount_nFeature.pdf"), 8, 6)
  layered_qc_log(ctx, paste("QC completed for", nrow(qc_sample), "layered sample/matrix objects."))
}

merge_dataset_objects <- function(paths, sample_ids) {
  objects <- lapply(paths, load_seurat_object)
  if (length(objects) == 1) return(objects[[1]])
  merge(objects[[1]], y = objects[-1], add.cell.ids = sanitize_filename(sample_ids))
}

run_basic_embedding <- function(obj, config, reduction_name = "pca") {
  require_package("Seurat")
  obj <- Seurat::NormalizeData(obj, verbose = FALSE)
  obj <- Seurat::FindVariableFeatures(obj, nfeatures = config$scRNA$clustering$nfeatures, verbose = FALSE)
  obj <- Seurat::ScaleData(obj, verbose = FALSE)
  max_dims <- min(config$scRNA$clustering$dims$end, ncol(obj) - 1, 30)
  if (max_dims < 5) max_dims <- min(5, ncol(obj) - 1)
  obj <- Seurat::RunPCA(obj, npcs = max_dims, verbose = FALSE)
  red <- "pca"
  dims <- seq_len(max_dims)
  if (requireNamespace("harmony", quietly = TRUE) && length(unique(obj$sample_id)) > 1) {
    harmony_ok <- FALSE
    obj <- tryCatch({
      harmony_ok <<- TRUE
      harmony::RunHarmony(obj, group.by.vars = "sample_id", reduction.use = "pca", verbose = FALSE)
    }, error = function(e1) {
      tryCatch({
        harmony_ok <<- TRUE
        harmony::RunHarmony(obj, group.by.vars = "sample_id", reduction = "pca", verbose = FALSE)
      }, error = function(e2) {
        harmony_ok <<- FALSE
        obj
      })
    })
    if (harmony_ok && "harmony" %in% names(obj@reductions)) red <- "harmony"
  }
  obj <- Seurat::RunUMAP(obj, reduction = red, dims = dims, verbose = FALSE)
  obj <- Seurat::FindNeighbors(obj, reduction = red, dims = dims, verbose = FALSE)
  obj <- Seurat::FindClusters(obj, resolution = config$scRNA$clustering$resolution, verbose = FALSE)
  obj
}

object_name_for_dataset <- function(dataset_id) {
  plan <- layered_dataset_plan()
  plan$primary_object[match(dataset_id, plan$dataset_id)]
}

run_scRNA_integration_layered <- function() {
  ctx <- layered_scRNA_context()
  require_package("Seurat")
  require_package("ggplot2")
  input <- file.path(ctx$tables_dir, "scRNA_QC_summary_by_sample.csv")
  if (!file.exists(input)) stop("Missing input file: results/tables/scRNA_QC_summary_by_sample.csv", call. = FALSE)
  qc <- read_csv_if_exists(input)
  rows <- list()
  for (ds in unique(qc$dataset_id)) {
    sub <- qc[qc$dataset_id == ds & qc$final_cells > 0, , drop = FALSE]
    sub <- sub[!duplicated(sub$object_path), , drop = FALSE]
    if (nrow(sub) == 0) next
    obj <- merge_dataset_objects(sub$object_path, sub$sample_id)
    obj <- run_basic_embedding(obj, ctx$config)
    out_name <- sub("\\.rds$", "_clustered.rds", object_name_for_dataset(ds))
    out_path <- file.path(ctx$objects_dir, out_name)
    save_seurat_object(obj, out_path)
    rows[[length(rows) + 1]] <- data.frame(dataset_id = ds, usage_level = sub$usage_level[1], n_cells = ncol(obj),
      n_samples = length(unique(obj$sample_id)), clustered_object_path = out_path, stringsAsFactors = FALSE)
    for (field in c("celltype_placeholder", "group", "seurat_clusters")) {
      if (field == "celltype_placeholder") next
    }
    pdf(file.path(ctx$figures_dir, paste0("scRNA_", ds, "_UMAP_group.pdf")), width = 7, height = 6)
    print(Seurat::DimPlot(obj, reduction = "umap", group.by = "group"))
    grDevices::dev.off()
  }
  safe_write_csv(do.call(rbind, rows), file.path(ctx$tables_dir, "scRNA_layered_integrated_object_index.csv"))
  layered_log(ctx, paste("Layered integration/clustering completed for", length(rows), "datasets."))
}

marker_panel <- function() {
  markers <- get_canonical_marker_list()
  markers[["Neutrophils"]] <- c("CSF3R", "S100A8", "S100A9", "FCGR3B", "MPO", "ELANE", "LTF")
  markers[["RBC / erythroid-like"]] <- c("HBB", "HBA1", "HBA2", "HBD", "HBG1", "HBG2", "ALAS2")
  markers
}

annotate_one_object <- function(obj) {
  markers <- marker_panel()
  assignment <- assign_celltype_by_markers(obj, markers)
  cluster_map <- setNames(assignment$celltype, assignment$cluster)
  cluster_map <- c(cluster_map, setNames(assignment$celltype, sub("^g", "", assignment$cluster)))
  obj$celltype <- harmonize_celltype_labels(cluster_map[as.character(obj$seurat_clusters)])
  obj$celltype[is.na(obj$celltype) | !nzchar(obj$celltype)] <- "Unknown"
  list(object = obj, annotation = assignment)
}

run_scRNA_annotation_layered <- function() {
  ctx <- layered_scRNA_context()
  require_package("Seurat")
  require_package("ggplot2")
  index_path <- file.path(ctx$tables_dir, "scRNA_layered_integrated_object_index.csv")
  if (!file.exists(index_path)) stop("Missing input file: results/tables/scRNA_layered_integrated_object_index.csv", call. = FALSE)
  idx <- read_csv_if_exists(index_path)
  ann_rows <- list()
  marker_rows <- list()
  for (i in seq_len(nrow(idx))) {
    ds <- idx$dataset_id[i]
    obj <- load_seurat_object(idx$clustered_object_path[i])
    ann <- annotate_one_object(obj)
    obj <- ann$object
    out <- file.path(ctx$objects_dir, object_name_for_dataset(ds))
    save_seurat_object(obj, out)
    tmp <- ann$annotation
    tmp$dataset_id <- ds
    ann_rows[[length(ann_rows) + 1]] <- tmp
    panel <- marker_panel()
    mk <- do.call(rbind, lapply(names(panel), function(ct) {
      genes <- intersect(panel[[ct]], rownames(obj))
      if (length(genes) == 0) return(NULL)
      data.frame(celltype = ct, gene = genes, marker_source = "canonical_marker_panel_detected", stringsAsFactors = FALSE)
    }))
    if (is.null(mk) || nrow(mk) == 0) mk <- data.frame(celltype = "Unknown", gene = "", marker_source = "no_canonical_marker_detected")
    mk$dataset_id <- ds
    marker_rows[[length(marker_rows) + 1]] <- mk
    pdf(file.path(ctx$figures_dir, paste0("scRNA_", ds, "_UMAP_celltype.pdf")), width = 7, height = 6)
    print(Seurat::DimPlot(obj, reduction = "umap", group.by = "celltype", label = TRUE, repel = TRUE))
    grDevices::dev.off()
    if (ds == "GSE169471") {
      pdf(file.path(ctx$figures_dir, "scRNA_GSE169471_UMAP_group.pdf"), width = 7, height = 6)
      print(Seurat::DimPlot(obj, reduction = "umap", group.by = "group"))
      grDevices::dev.off()
      plot_marker_dotplot(obj, marker_panel(), file.path(ctx$figures_dir, "scRNA_GSE169471_marker_dotplot.pdf"))
    }
  }
  annotations <- do.call(rbind, ann_rows)
  safe_write_csv(annotations, file.path(ctx$tables_dir, "scRNA_celltype_annotation_table.csv"))
  markers_all <- do.call(rbind, marker_rows)
  safe_write_csv(markers_all, file.path(ctx$tables_dir, "scRNA_celltype_markers_top.csv"))
  marker_summary <- aggregate(cluster ~ dataset_id + celltype, annotations, length)
  names(marker_summary)[3] <- "n_clusters"
  safe_write_csv(marker_summary, file.path(ctx$tables_dir, "scRNA_marker_gene_summary.csv"))
  layered_log(ctx, "Layered cell type annotation completed.")
}

load_annotated_objects <- function(ctx) {
  plan <- layered_dataset_plan()
  objects <- list()
  for (i in seq_len(nrow(plan))) {
    path <- file.path(ctx$objects_dir, plan$primary_object[i])
    if (file.exists(path)) objects[[plan$dataset_id[i]]] <- load_seurat_object(path)
  }
  objects
}

run_scRNA_cell_proportion_layered <- function() {
  ctx <- layered_scRNA_context()
  require_package("ggplot2")
  objects <- load_annotated_objects(ctx)
  rows <- list()
  for (ds in names(objects)) {
    meta <- objects[[ds]]@meta.data
    tab <- as.data.frame(table(meta$dataset_id, meta$usage_level, meta$sample_id, meta$group, meta$celltype), stringsAsFactors = FALSE)
    names(tab) <- c("dataset_id", "usage_level", "sample_id", "group", "celltype", "cell_count")
    tab <- tab[tab$cell_count > 0, , drop = FALSE]
    totals <- aggregate(cell_count ~ dataset_id + sample_id, tab, sum)
    tab$total_cells <- totals$cell_count[match(paste(tab$dataset_id, tab$sample_id), paste(totals$dataset_id, totals$sample_id))]
    tab$proportion <- tab$cell_count / tab$total_cells
    rows[[ds]] <- tab
  }
  by_sample <- do.call(rbind, rows)
  safe_write_csv(by_sample, file.path(ctx$tables_dir, "scRNA_cell_proportion_by_sample.csv"))
  by_group <- aggregate(cbind(cell_count, proportion) ~ dataset_id + usage_level + group + celltype, by_sample, mean)
  safe_write_csv(by_group, file.path(ctx$tables_dir, "scRNA_cell_proportion_by_group.csv"))
  stat_rows <- list()
  for (key in unique(paste(by_sample$dataset_id, by_sample$celltype, sep = "__"))) {
    parts <- strsplit(key, "__", fixed = TRUE)[[1]]
    sub <- by_sample[by_sample$dataset_id == parts[1] & by_sample$celltype == parts[2], , drop = FALSE]
    disease <- sub$proportion[sub$group != "Control" & sub$group != "Unknown"]
    control <- sub$proportion[sub$group == "Control"]
    p <- if (length(disease) >= 2 && length(control) >= 2) tryCatch(stats::wilcox.test(disease, control)$p.value, error = function(e) NA_real_) else NA_real_
    stat_rows[[key]] <- data.frame(dataset_id = parts[1], celltype = parts[2], disease_n = length(disease), control_n = length(control),
      disease_mean = mean(disease, na.rm = TRUE), control_mean = mean(control, na.rm = TRUE),
      delta = mean(disease, na.rm = TRUE) - mean(control, na.rm = TRUE), p_value = p,
      method = ifelse(is.na(p), "descriptive_only_or_no_sample_mapping", "Wilcoxon_rank_sum"), stringsAsFactors = FALSE)
  }
  stats <- do.call(rbind, stat_rows)
  stats$adj_p <- stats::p.adjust(stats$p_value, method = "BH")
  safe_write_csv(stats, file.path(ctx$tables_dir, "scRNA_cell_proportion_statistics.csv"))

  save_prop_plot <- function(data, file, title) {
    if (nrow(data) == 0) return(invisible(FALSE))
    p <- ggplot2::ggplot(data, ggplot2::aes(sample_id, proportion, fill = celltype)) +
      ggplot2::geom_col(width = 0.85) +
      ggplot2::facet_grid(. ~ group, scales = "free_x", space = "free_x") +
      ggplot2::labs(title = title, x = "Sample", y = "Proportion") +
      theme_publication() +
      ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1))
    save_ggplot(p, file.path(ctx$figures_dir, file), 11, 6)
  }
  save_prop_plot(by_sample[by_sample$dataset_id == "GSE169471", ], "scRNA_GSE169471_cell_proportion_stacked_barplot.pdf", "GSE169471 cell type composition")
  save_prop_plot(by_sample[by_sample$dataset_id == "GSE210248", ], "scRNA_GSE210248_cell_proportion_stacked_barplot.pdf", "GSE210248 vascular validation composition")
  save_prop_plot(by_sample[by_sample$dataset_id %in% c("GSE233189", "GSE164493"), ], "scRNA_immune_validation_cell_proportion_stacked_barplot.pdf", "Immune validation composition")
  layered_log(ctx, "Layered cell proportion analysis completed.")
}

load_primary_and_full_signatures <- function(ctx) {
  rec <- read_csv_if_exists(file.path(ctx$tables_dir, "PPNS_signature_final_QC_recommended.csv"))
  full <- read_csv_if_exists(file.path(ctx$tables_dir, "PPNS_signature_final.csv"))
  primary <- unique(toupper(trimws(rec$gene[rec$include_in_primary_QC_signature == TRUE])))
  full_genes <- unique(toupper(trimws(full$gene)))
  list(primary = primary, full = full_genes)
}

score_signature_set <- function(obj, genes, prefix, log_file) {
  genes <- intersect(genes, rownames(obj))
  coverage <- length(genes)
  if (length(genes) == 0) return(list(object = obj, genes = genes))
  obj <- score_AddModuleScore_safe(obj, genes, paste0(prefix, "_AddModuleScore"))
  if (requireNamespace("UCell", quietly = TRUE)) {
    obj <- score_UCell_safe(obj, genes, paste0(prefix, "_UCell"), log_file)
  }
  if (requireNamespace("AUCell", quietly = TRUE)) {
    obj <- score_AUCell_safe(obj, genes, paste0(prefix, "_AUCell"), log_file)
  }
  if (!paste0(prefix, "_UCell") %in% colnames(obj@meta.data)) {
    obj@meta.data[[paste0(prefix, "_UCell")]] <- obj@meta.data[[paste0(prefix, "_AddModuleScore")]]
  }
  list(object = obj, genes = genes)
}

mean_expr_detection <- function(obj, genes, by = "celltype") {
  counts <- get_counts_layer_safe(obj, assay = "RNA")
  genes <- intersect(genes, rownames(counts))
  if (length(genes) == 0) return(data.frame())
  groups <- unique(obj@meta.data[[by]])
  rows <- list()
  for (g in groups) {
    cells <- rownames(obj@meta.data)[obj@meta.data[[by]] == g]
    mat <- counts[genes, cells, drop = FALSE]
    rows[[as.character(g)]] <- data.frame(
      celltype = as.character(g), gene = genes,
      mean_expression = Matrix::rowMeans(mat),
      detection_rate = Matrix::rowMeans(mat > 0),
      stringsAsFactors = FALSE
    )
  }
  do.call(rbind, rows)
}

run_scRNA_PPNS_layered <- function() {
  ctx <- layered_scRNA_context()
  require_package("Seurat")
  require_package("ggplot2")
  signatures <- load_primary_and_full_signatures(ctx)
  objects <- load_annotated_objects(ctx)
  coverage_rows <- list()
  score_rows <- list()
  by_celltype_rows <- list()
  by_group_rows <- list()
  by_group_celltype_rows <- list()
  expr_rows <- list()
  detect_rows <- list()
  object_paths <- list()
  for (ds in names(objects)) {
    obj <- objects[[ds]]
    if (requireNamespace("SeuratObject", quietly = TRUE)) {
      obj <- tryCatch(SeuratObject::JoinLayers(obj), error = function(e) obj)
    }
    primary_res <- score_signature_set(obj, signatures$primary, "PPNS_v5_balanced_primary", ctx$log_file)
    obj <- primary_res$object
    full_res <- score_signature_set(obj, signatures$full, "PPNS_full_20gene_sensitivity", ctx$log_file)
    obj <- full_res$object
    obj$PPNS_gene_coverage_primary <- length(primary_res$genes) / max(1, length(signatures$primary))
    obj$PPNS_gene_coverage_full <- length(full_res$genes) / max(1, length(signatures$full))
    score_col <- if ("PPNS_v5_balanced_primary_UCell" %in% colnames(obj@meta.data)) "PPNS_v5_balanced_primary_UCell" else "PPNS_v5_balanced_primary_AddModuleScore"
    full_col <- if ("PPNS_full_20gene_sensitivity_UCell" %in% colnames(obj@meta.data)) "PPNS_full_20gene_sensitivity_UCell" else "PPNS_full_20gene_sensitivity_AddModuleScore"
    meta <- obj@meta.data
    score_rows[[ds]] <- data.frame(cell_id = rownames(meta), dataset_id = meta$dataset_id, usage_level = meta$usage_level,
      sample_id = meta$sample_id, group = meta$group, celltype = meta$celltype,
      PPNS_v5_balanced_primary = meta[[score_col]], PPNS_full_20gene_sensitivity = meta[[full_col]],
      PPNS_gene_coverage_primary = obj$PPNS_gene_coverage_primary, PPNS_gene_coverage_full = obj$PPNS_gene_coverage_full,
      stringsAsFactors = FALSE)
    coverage_rows[[ds]] <- data.frame(dataset_id = ds, primary_signature_n = length(signatures$primary),
      primary_mapped_n = length(primary_res$genes), primary_coverage = length(primary_res$genes) / max(1, length(signatures$primary)),
      primary_mapped_genes = paste(primary_res$genes, collapse = ";"),
      full_signature_n = length(signatures$full), full_mapped_n = length(full_res$genes),
      full_coverage = length(full_res$genes) / max(1, length(signatures$full)),
      full_mapped_genes = paste(full_res$genes, collapse = ";"), stringsAsFactors = FALSE)
    by_celltype_rows[[ds]] <- aggregate(cbind(PPNS_v5_balanced_primary, PPNS_full_20gene_sensitivity) ~ dataset_id + usage_level + celltype, score_rows[[ds]], mean)
    by_group_rows[[ds]] <- aggregate(cbind(PPNS_v5_balanced_primary, PPNS_full_20gene_sensitivity) ~ dataset_id + usage_level + group, score_rows[[ds]], mean)
    by_group_celltype_rows[[ds]] <- aggregate(cbind(PPNS_v5_balanced_primary, PPNS_full_20gene_sensitivity) ~ dataset_id + usage_level + group + celltype, score_rows[[ds]], mean)
    expr <- mean_expr_detection(obj, unique(c(signatures$primary, signatures$full)), "celltype")
    expr$dataset_id <- ds
    expr_rows[[ds]] <- expr[, c("dataset_id", "celltype", "gene", "mean_expression")]
    detect_rows[[ds]] <- expr[, c("dataset_id", "celltype", "gene", "detection_rate")]
    out <- file.path(ctx$objects_dir, sub("_annotated\\.rds$", "_PPNS_scored.rds", object_name_for_dataset(ds)))
    save_seurat_object(obj, out)
    object_paths[[ds]] <- out

    if (ds == "GSE169471") {
      pdf(file.path(ctx$figures_dir, "scRNA_GSE169471_PPNS_primary_featureplot.pdf"), width = 7, height = 6)
      print(Seurat::FeaturePlot(obj, features = score_col))
      grDevices::dev.off()
      pdf(file.path(ctx$figures_dir, "scRNA_GSE169471_PPNS_primary_violin_by_celltype.pdf"), width = 10, height = 5)
      print(Seurat::VlnPlot(obj, features = score_col, group.by = "celltype", pt.size = 0) + ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1)))
      grDevices::dev.off()
      pdf(file.path(ctx$figures_dir, "scRNA_GSE169471_PPNS_primary_violin_by_group.pdf"), width = 6, height = 5)
      print(Seurat::VlnPlot(obj, features = score_col, group.by = "group", pt.size = 0))
      grDevices::dev.off()
      dot_data <- by_group_celltype_rows[[ds]]
      p <- ggplot2::ggplot(dot_data, ggplot2::aes(group, celltype, size = PPNS_v5_balanced_primary, color = PPNS_v5_balanced_primary)) +
        ggplot2::geom_point() + ggplot2::labs(title = "GSE169471 PPNS by celltype and group", x = NULL, y = NULL) + theme_publication()
      save_ggplot(p, file.path(ctx$figures_dir, "scRNA_GSE169471_PPNS_primary_dotplot_by_celltype_group.pdf"), 7, 6)
    } else {
      file <- switch(ds,
        GSE210248 = "scRNA_GSE210248_PPNS_primary_violin_by_celltype.pdf",
        GSE228643 = "scRNA_GSE228643_PPNS_primary_violin_by_celltype.pdf",
        GSE233189 = "scRNA_GSE233189_PPNS_primary_violin_immune_cells.pdf",
        GSE164493 = "scRNA_GSE164493_PPNS_primary_violin_immune_cells.pdf"
      )
      pdf(file.path(ctx$figures_dir, file), width = 10, height = 5)
      print(Seurat::VlnPlot(obj, features = score_col, group.by = "celltype", pt.size = 0) + ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1)))
      grDevices::dev.off()
    }
  }
  safe_write_csv(do.call(rbind, coverage_rows), file.path(ctx$tables_dir, "scRNA_PPNS_signature_gene_coverage.csv"))
  scores <- do.call(rbind, score_rows)
  safe_write_csv(do.call(rbind, by_celltype_rows), file.path(ctx$tables_dir, "scRNA_PPNS_by_celltype.csv"))
  safe_write_csv(do.call(rbind, by_group_rows), file.path(ctx$tables_dir, "scRNA_PPNS_by_group.csv"))
  safe_write_csv(do.call(rbind, by_group_celltype_rows), file.path(ctx$tables_dir, "scRNA_PPNS_by_group_celltype.csv"))
  sens <- aggregate(cbind(PPNS_v5_balanced_primary, PPNS_full_20gene_sensitivity) ~ dataset_id + usage_level + group + celltype, scores, mean)
  sens$score_delta_primary_minus_full <- sens$PPNS_v5_balanced_primary - sens$PPNS_full_20gene_sensitivity
  safe_write_csv(sens, file.path(ctx$tables_dir, "scRNA_PPNS_primary_vs_full_sensitivity.csv"))
  safe_write_csv(do.call(rbind, expr_rows), file.path(ctx$tables_dir, "scRNA_PPNS_signature_gene_expression_by_celltype.csv"))
  safe_write_csv(do.call(rbind, detect_rows), file.path(ctx$tables_dir, "scRNA_PPNS_signature_gene_detection_rate_by_celltype.csv"))
  saveRDS(object_paths, file.path(ctx$objects_dir, "scRNA_validation_objects_list.rds"))
  layered_log(ctx, "Layered PPNS projection completed for primary and full signatures.")
}

top_ppns_celltypes <- function(by_celltype, dataset_id) {
  sub <- by_celltype[by_celltype$dataset_id == dataset_id, , drop = FALSE]
  if (nrow(sub) == 0) return("")
  sub <- sub[order(-sub$PPNS_v5_balanced_primary), , drop = FALSE]
  paste(head(sub$celltype, 5), collapse = ";")
}

group_ppns_summary <- function(by_group, dataset_id) {
  sub <- by_group[by_group$dataset_id == dataset_id, , drop = FALSE]
  if (nrow(sub) == 0) return("not available")
  paste(paste0(sub$group, "=", round(sub$PPNS_v5_balanced_primary, 4)), collapse = ";")
}

run_scRNA_summary_layered <- function() {
  ctx <- layered_scRNA_context()
  plan <- layered_dataset_plan()
  qc <- read_csv_if_exists(file.path(ctx$tables_dir, "scRNA_QC_summary_by_sample.csv"))
  coverage <- read_csv_if_exists(file.path(ctx$tables_dir, "scRNA_PPNS_signature_gene_coverage.csv"))
  by_celltype <- read_csv_if_exists(file.path(ctx$tables_dir, "scRNA_PPNS_by_celltype.csv"))
  by_group <- read_csv_if_exists(file.path(ctx$tables_dir, "scRNA_PPNS_by_group.csv"))
  prop_stats <- read_csv_if_exists(file.path(ctx$tables_dir, "scRNA_cell_proportion_statistics.csv"))
  summary_rows <- list()
  for (i in seq_len(nrow(plan))) {
    ds <- plan$dataset_id[i]
    q <- qc[qc$dataset_id == ds, , drop = FALSE]
    cov <- coverage[coverage$dataset_id == ds, , drop = FALSE]
    warnings <- character()
    if (ds %in% c("GSE233189", "GSE164493")) warnings <- c(warnings, "Aggregated immune matrix lacks sample-resolved cell barcode metadata; PAH vs Control single-cell group comparison is limited.")
    if (ds == "GSE228643") warnings <- c(warnings, "PH-PF sensitivity dataset only; not PAH primary evidence.")
    if (nrow(cov) > 0 && as.numeric(cov$primary_coverage[1]) < 0.6) warnings <- c(warnings, "Primary PPNS signature coverage below 60%.")
    summary_rows[[ds]] <- data.frame(
      dataset_id = ds,
      usage_level = plan$usage_level[i],
      n_samples = length(unique(q$sample_id)),
      n_PAH = length(unique(q$sample_id[q$group == "PAH"])),
      n_Control = length(unique(q$sample_id[q$group == "Control"])),
      n_cells_raw = sum(q$cells_before_QC, na.rm = TRUE),
      n_cells_after_QC = sum(q$final_cells, na.rm = TRUE),
      n_celltypes = length(unique(by_celltype$celltype[by_celltype$dataset_id == ds])),
      primary_PPNS_gene_coverage = if (nrow(cov) > 0) cov$primary_coverage[1] else NA,
      full_PPNS_gene_coverage = if (nrow(cov) > 0) cov$full_coverage[1] else NA,
      top_PPNS_celltypes = top_ppns_celltypes(by_celltype, ds),
      PPNS_PAH_vs_Control_summary = group_ppns_summary(by_group, ds),
      warnings = paste(warnings, collapse = " | "),
      next_action = ifelse(ds == "GSE169471", "Use as Step 6 source for EC/SMC/fibroblast/macrophage pathological subclustering.", "Use as validation/sensitivity only; do not merge into primary lung atlas."),
      stringsAsFactors = FALSE
    )
  }
  summary <- do.call(rbind, summary_rows)
  safe_write_csv(summary, file.path(ctx$tables_dir, "scRNA_analysis_summary.csv"))
  report <- c(
    "Layered scRNA processing and PPNS projection summary",
    paste("Generated at:", Sys.time()),
    "",
    "Interpretation boundaries:",
    "1. PPNS is a bulk-derived score.",
    "2. scRNA projection identifies possible cellular sources and distribution only.",
    "3. PPNS-high cells do not prove mechanism.",
    "4. PBMC immune validation cannot explain lung tissue vascular remodeling.",
    "5. GSE228643 is PH-PF sensitivity, not PAH primary evidence.",
    "6. Pathological EC/SMC/fibroblast/macrophage subclustering begins only in Step 6.",
    "",
    capture.output(print(summary)),
    "",
    "Cell proportion statistics preview:",
    capture.output(print(head(prop_stats, 20))),
    "",
    capture.output(sessionInfo())
  )
  writeLines(report, file.path(ctx$logs_dir, "scRNA_processing_PPNS_projection_log.txt"))
  writeLines(report, file.path(ctx$logs_dir, "scRNA_summary_report.txt"))
}

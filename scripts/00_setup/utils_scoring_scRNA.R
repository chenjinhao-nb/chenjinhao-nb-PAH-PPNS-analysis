source(file.path("scripts", "00_setup", "utils_io.R"))
source(file.path("scripts", "00_setup", "utils_plot.R"))

get_counts_layer_safe <- function(seurat_obj, assay = NULL) {
  if (is.null(assay)) assay <- Seurat::DefaultAssay(seurat_obj)
  tryCatch(
    Seurat::GetAssayData(seurat_obj, assay = assay, layer = "counts"),
    error = function(e) {
      if (requireNamespace("SeuratObject", quietly = TRUE)) {
        return(SeuratObject::LayerData(seurat_obj, assay = assay, layer = "counts"))
      }
      stop(e)
    }
  )
}

load_PPNS_signature <- function(config) {
  path <- file.path(project_root(), config$scRNA$ppns$signature_file)
  if (!file.exists(path)) {
    stop("Missing input file: results/tables/PPNS_signature_final.csv. Please run PPNS module first.", call. = FALSE)
  }
  sig <- read_csv_if_exists(path)
  if (!"gene" %in% names(sig)) stop("PPNS_signature_final.csv must include a gene column.", call. = FALSE)
  unique(toupper(trimws(sig$gene)))
}

score_UCell_safe <- function(seurat_obj, genes, score_name = "PPNS_UCell", log_file = NULL) {
  if (!requireNamespace("UCell", quietly = TRUE)) {
    log_message("WARNING: UCell is unavailable; PPNS_UCell was not calculated.", log_file)
    return(seurat_obj)
  }
  genes <- intersect(genes, rownames(seurat_obj))
  if (length(genes) == 0) stop("No PPNS signature genes found in scRNA object.", call. = FALSE)
  seurat_obj <- UCell::AddModuleScore_UCell(seurat_obj, features = list(PPNS = genes), name = score_name)
  if (paste0(score_name, "_PPNS") %in% colnames(seurat_obj@meta.data)) {
    seurat_obj@meta.data[[score_name]] <- seurat_obj@meta.data[[paste0(score_name, "_PPNS")]]
  }
  seurat_obj
}

score_AUCell_safe <- function(seurat_obj, genes, score_name = "PPNS_AUCell", log_file = NULL) {
  if (!requireNamespace("AUCell", quietly = TRUE)) {
    log_message("WARNING: AUCell is unavailable; PPNS_AUCell was not calculated.", log_file)
    return(seurat_obj)
  }
  tryCatch({
    expr <- get_counts_layer_safe(seurat_obj)
    genes <- intersect(genes, rownames(expr))
    if (length(genes) == 0) return(seurat_obj)
    rankings <- AUCell::AUCell_buildRankings(expr, plotStats = FALSE, verbose = FALSE)
    auc <- AUCell::AUCell_calcAUC(list(PPNS = genes), rankings, verbose = FALSE)
    seurat_obj@meta.data[[score_name]] <- as.numeric(auc@assays@data$AUC["PPNS", colnames(seurat_obj)])
    seurat_obj
  }, error = function(e) {
    log_message(paste("WARNING: AUCell scoring failed for", score_name, conditionMessage(e)), log_file)
    seurat_obj
  })
}

score_AddModuleScore_safe <- function(seurat_obj, genes, score_name = "PPNS_AddModuleScore") {
  require_package("Seurat")
  genes <- intersect(genes, rownames(seurat_obj))
  if (length(genes) == 0) return(seurat_obj)
  seurat_obj <- Seurat::AddModuleScore(seurat_obj, features = list(genes), name = score_name)
  generated <- paste0(score_name, "1")
  if (generated %in% colnames(seurat_obj@meta.data)) {
    seurat_obj@meta.data[[score_name]] <- seurat_obj@meta.data[[generated]]
  }
  seurat_obj
}

classify_PPNS_high_low <- function(scores, high_quantile = 0.75) {
  threshold_q <- stats::quantile(scores, high_quantile, na.rm = TRUE)
  threshold_m <- stats::median(scores, na.rm = TRUE)
  data.frame(
    PPNS_high_top25 = ifelse(scores >= threshold_q, "PPNS_high", "PPNS_low"),
    PPNS_high_median = ifelse(scores >= threshold_m, "PPNS_high", "PPNS_low")
  )
}

summarize_PPNS_by_celltype <- function(meta, score_col = "PPNS_UCell") {
  if (!all(c("celltype", score_col) %in% colnames(meta))) {
    stop("Metadata must include celltype and ", score_col, " columns.", call. = FALSE)
  }
  aggregate(
    meta[[score_col]],
    by = list(celltype = meta$celltype),
    FUN = function(x) c(n = length(x), mean = mean(x, na.rm = TRUE), median = stats::median(x, na.rm = TRUE))
  )
}

source(file.path("scripts", "00_setup", "utils_io.R"))
source(file.path("scripts", "00_setup", "utils_metadata_check.R"))
source(file.path("scripts", "00_setup", "utils_plot.R"))

scRNA_path <- function(config, key) {
  value <- config$scRNA[[key]]
  if (is.null(value)) stop("Missing scRNA config key: ", key, call. = FALSE)
  file.path(project_root(), value)
}

scRNA_dims <- function(config) {
  seq(config$scRNA$clustering$dims$start, config$scRNA$clustering$dims$end)
}

standardize_scRNA_group <- function(text) {
  text <- to_text(text)
  lower <- tolower(text)
  if (grepl("\\bipah\\b|idiopathic pulmonary arterial hypertension", lower, perl = TRUE)) return("IPAH")
  if (grepl("\\bpah\\b|pulmonary arterial hypertension", lower, perl = TRUE)) return("PAH")
  if (grepl("\\bph\\b|pulmonary hypertension", lower, perl = TRUE)) return("PH")
  if (grepl("control|healthy|donor|unused donor|non-ph|non pulmonary hypertension", lower, perl = TRUE)) return("Control")
  "Other"
}

standardize_scRNA_metadata <- function(row) {
  get_value <- function(names_to_try, default = "") {
    hit <- intersect(names_to_try, names(row))
    if (length(hit) == 0) return(default)
    value <- row[[hit[1]]]
    if (is.na(value) || !nzchar(as.character(value))) default else as.character(value)
  }
  text <- paste(row, collapse = " | ")
  data.frame(
    dataset_id = get_value(c("dataset_id", "GSE", "series_id"), "unknown_dataset"),
    sample_id = get_value(c("sample_id", "gsm", "GSM", "Sample", "sample"), get_value(c("dataset_id"), "sample")),
    patient_id = get_value(c("patient_id", "patient", "subject_id"), ""),
    group = standardize_scRNA_group(text),
    disease_status = get_value(c("disease_status", "disease_group", "group"), standardize_scRNA_group(text)),
    organism = get_value(c("organism", "species"), ""),
    sample_source = get_value(c("sample_source", "source_name", "tissue", "characteristics_ch1"), ""),
    platform = get_value(c("platform", "platform_id"), ""),
    batch = get_value(c("batch", "dataset_id"), get_value(c("dataset_id"), "")),
    file_path = get_value(c("file_path", "path"), ""),
    file_format = get_value(c("file_format", "format"), ""),
    recommended_usage = get_value(c("recommended_usage"), ""),
    stringsAsFactors = FALSE
  )
}

check_human_scRNA_metadata <- function(meta, config) {
  organism_text <- paste(meta$organism, meta$sample_source, meta$disease_status, collapse = " | ")
  human <- contains_any(meta$organism, config$metadata_rules$allowed_organisms) ||
    contains_any(organism_text, config$metadata_rules$allowed_organisms)
  allowed_group <- meta$group %in% c("Control", "PAH", "IPAH", "PH")
  human && allowed_group
}

infer_file_format <- function(path) {
  if (dir.exists(path)) return("10x_folder")
  ext <- tolower(tools::file_ext(path))
  if (basename(path) %in% c("matrix.mtx", "matrix.mtx.gz")) return("10x_mtx")
  if (ext %in% c("h5", "hdf5")) return("h5")
  if (ext == "h5ad") return("h5ad")
  if (ext == "rds") return("rds")
  if (ext == "rda") return("rda")
  if (ext == "csv") return("csv")
  if (ext %in% c("tsv", "txt")) return("tsv")
  "unknown"
}

read_scRNA_input <- function(file_path, file_format = NULL) {
  require_package("Seurat")
  if (is.null(file_format) || !nzchar(file_format)) file_format <- infer_file_format(file_path)
  if (file_format == "10x_folder") {
    return(Seurat::Read10X(file_path))
  }
  if (file_format == "h5") {
    return(Seurat::Read10X_h5(file_path))
  }
  if (file_format == "h5ad") {
    require_package("SeuratDisk")
    h5seurat <- sub("\\.h5ad$", ".h5seurat", file_path, ignore.case = TRUE)
    SeuratDisk::Convert(file_path, dest = "h5seurat", overwrite = TRUE)
    return(SeuratDisk::LoadH5Seurat(h5seurat))
  }
  if (file_format == "rds") {
    return(readRDS(file_path))
  }
  if (file_format == "rda") {
    loaded <- load(file_path)
    return(get(loaded[1]))
  }
  if (file_format %in% c("csv", "tsv")) {
    sep <- if (file_format == "csv") "," else "\t"
    df <- utils::read.table(file_path, sep = sep, header = TRUE, check.names = FALSE, stringsAsFactors = FALSE)
    mat <- as.matrix(df[, -1, drop = FALSE])
    rownames(mat) <- df[[1]]
    storage.mode(mat) <- "numeric"
    return(mat)
  }
  stop("Unsupported scRNA input format: ", file_format, " for ", file_path, call. = FALSE)
}

calculate_percent_mito <- function(seurat_obj) {
  require_package("Seurat")
  seurat_obj[["percent.mt"]] <- Seurat::PercentageFeatureSet(seurat_obj, pattern = "^MT-")
  seurat_obj[["percent.ribo"]] <- Seurat::PercentageFeatureSet(seurat_obj, pattern = "^RP[SL]")
  seurat_obj
}

run_scRNA_QC <- function(seurat_obj, config, log_file = NULL) {
  seurat_obj <- calculate_percent_mito(seurat_obj)
  before <- ncol(seurat_obj)
  qc <- config$scRNA$qc
  filtered <- subset(
    seurat_obj,
    subset = nFeature_RNA > qc$min_features &
      nFeature_RNA < qc$max_features &
      percent.mt < qc$max_percent_mt
  )
  relaxed <- FALSE
  if (ncol(filtered) < qc$min_cells_after_qc && ncol(seurat_obj) >= qc$min_cells_after_qc) {
    log_message("Using relaxed mitochondrial threshold: percent.mt < 20", log_file)
    filtered <- subset(
      seurat_obj,
      subset = nFeature_RNA > qc$min_features &
        nFeature_RNA < qc$max_features &
        percent.mt < qc$relaxed_max_percent_mt
    )
    relaxed <- TRUE
  }
  list(object = filtered, cells_before = before, cells_after = ncol(filtered), relaxed = relaxed)
}

save_seurat_object <- function(seurat_obj, path) {
  safe_write_rds(seurat_obj, path)
}

load_seurat_object <- function(path) {
  if (!file.exists(path)) stop("Missing Seurat object: ", path, call. = FALSE)
  readRDS(path)
}

write_scRNA_log <- function(config, script_name, input_files, output_files, n_cells = NA, n_samples = NA, extra = character(0)) {
  log_file <- file.path(path_from_config(config, "logs"), paste0(script_name, ".log"))
  lines <- c(
    paste("script:", script_name),
    paste("timestamp:", Sys.time()),
    paste("input_files:", paste(input_files, collapse = "; ")),
    paste("output_files:", paste(output_files, collapse = "; ")),
    paste("number_of_cells:", n_cells),
    paste("number_of_samples:", n_samples),
    extra,
    "",
    capture.output(sessionInfo())
  )
  ensure_dir(dirname(log_file))
  writeLines(lines, log_file)
  log_file
}

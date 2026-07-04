source(file.path("scripts", "00_setup", "utils_io.R"))

config <- read_config()
ensure_config_dirs(config)
`%||%` <- function(x, y) if (is.null(x)) y else x

log_file <- file.path(path_from_config(config, "logs"), "05_verify_downloaded_dataset_files.log")
inventory <- read_csv_if_exists(file.path(path_from_config(config, "tables"), "dataset_inventory.csv"))
download_status_path <- file.path(path_from_config(config, "tables"), "dataset_download_status.csv")
download_status <- read_csv_if_exists(download_status_path)

geo_raw_dir <- file.path(project_root(), "data", "raw", "GEO")
series_dir <- file.path(geo_raw_dir, "series_matrix")
suppl_dir <- file.path(geo_raw_dir, "supplementary")
metadata_dir <- file.path(geo_raw_dir, "metadata")

clean_text <- function(x) paste(unique(trimws(as.character(x[!is.na(x)]))), collapse = " | ")

parse_series_matrix_metadata <- function(matrix_path) {
  lines <- readLines(gzfile(matrix_path), warn = FALSE)
  sample_lines <- lines[grepl("^!Sample_", lines)]
  if (length(sample_lines) == 0) stop("No !Sample_ metadata lines found.", call. = FALSE)
  entries <- lapply(sample_lines, function(line) {
    parts <- strsplit(line, "\t", fixed = TRUE)[[1]]
    key <- sub("^!Sample_", "", parts[1])
    key <- gsub("[^A-Za-z0-9_]+", "_", key)
    values <- gsub('^"|"$', "", parts[-1])
    list(key = key, values = values)
  })
  max_n <- max(vapply(entries, function(entry) length(entry$values), integer(1)))
  metadata <- data.frame(row_index = seq_len(max_n), stringsAsFactors = FALSE)
  for (entry in entries) {
    values <- entry$values
    if (length(values) < max_n) values <- c(values, rep(NA_character_, max_n - length(values)))
    col <- entry$key
    if (col %in% names(metadata)) {
      suffix <- 1
      while (paste0(col, ".", suffix) %in% names(metadata)) suffix <- suffix + 1
      col <- paste0(col, ".", suffix)
    }
    metadata[[col]] <- values
  }
  metadata$row_index <- NULL
  if ("geo_accession" %in% names(metadata)) {
    rownames(metadata) <- make.unique(metadata$geo_accession)
  } else {
    rownames(metadata) <- paste0("sample_", seq_len(nrow(metadata)))
  }
  metadata
}

first_existing <- function(row, names_to_try) {
  for (nm in names_to_try) {
    if (nm %in% names(row) && nzchar(as.character(row[[nm]][1]))) return(as.character(row[[nm]][1]))
  }
  ""
}

collapse_matching <- function(row, pattern) {
  cols <- grep(pattern, names(row), ignore.case = TRUE, value = TRUE)
  clean_text(unlist(row[, cols, drop = FALSE]))
}

map_group <- function(text, dataset_id = "") {
  x <- tolower(clean_text(text))
  if (dataset_id == "GSE144932") {
    if (grepl("\\bdonor\\b", x)) return(c("Control", "high"))
    if (grepl("\\bipah\\b|\\bpah\\b", x)) return(c("PAH", "high"))
  }
  if (grepl("ph-lhd|pulmonary hypertension due to left heart disease", x)) return(c("PH_LHD", "high"))
  if (grepl("ph-pf|phpf|pulmonary fibrosis-associated ph|pulmonary fibrosis associated ph", x)) return(c("PH_PF", "high"))
  if (grepl("\\bipah\\b|idiopathic pulmonary arterial hypertension|\\bpah\\b|pulmonary arterial hypertension", x)) return(c("PAH", "high"))
  if (grepl("\\bph\\b|pulmonary hypertension", x)) return(c("PH", "medium"))
  if (grepl("\\bdonor\\b|\\bhealthy\\b|\\bnormal\\b|\\bcontrol\\b|non[- ]?ph|non[- ]?pah", x)) return(c("Control", "high"))
  c("Unknown", "low")
}

source_tier <- function(text) {
  x <- tolower(clean_text(text))
  if (grepl("pbmc|peripheral blood|monocyte|dendritic", x)) return("peripheral_immune")
  if (grepl("adventitial fibroblast|fibroblast", x) && grepl("pulmonary|artery|vascular", x)) return("pulmonary_vascular_celltype_specific")
  if (grepl("pulmonary artery|pulmonary trunk|vascular", x)) return("pulmonary_vascular")
  if (grepl("lung|explant", x)) return("lung_tissue")
  "unclear"
}

readable_file <- function(path) {
  if (!file.exists(path) || file.info(path)$size <= 0) return(FALSE)
  tryCatch({
    if (grepl("\\.gz$", path, ignore.case = TRUE)) {
      con <- gzfile(path, "rt")
      on.exit(close(con), add = TRUE)
      length(readLines(con, n = 5, warn = FALSE)) > 0
    } else if (grepl("\\.(rds)$", path, ignore.case = TRUE)) {
      file.info(path)$size > 1024
    } else {
      con <- file(path, "rb")
      on.exit(close(con), add = TRUE)
      length(readBin(con, "raw", n = 16)) > 0
    }
  }, error = function(e) FALSE)
}

status_rows <- list()
sample_rows <- list()

for (dataset_id in inventory$dataset_id) {
  log_message(paste("Verifying", dataset_id), log_file)
  inv <- inventory[inventory$dataset_id == dataset_id, , drop = FALSE][1, , drop = FALSE]
  matrix_paths <- list.files(file.path(series_dir, dataset_id), pattern = "_series_matrix\\.txt\\.gz$", full.names = TRUE)
  if (length(matrix_paths) == 0) {
    matrix_paths <- file.path(series_dir, dataset_id, paste0(dataset_id, "_series_matrix.txt.gz"))
  }
  parsed_tables <- list()
  for (matrix_path in matrix_paths) {
    matrix_readable <- readable_file(matrix_path)
    status_rows[[length(status_rows) + 1]] <- data.frame(
      dataset_id = dataset_id,
      file_type = "series_matrix_readability",
      file_path = normalizePath(matrix_path, winslash = "/", mustWork = FALSE),
      file_exists = file.exists(matrix_path),
      file_size_mb = if (file.exists(matrix_path)) round(file.info(matrix_path)$size / 1024 / 1024, 3) else NA_real_,
      readable = matrix_readable,
      download_status = ifelse(matrix_readable, "verified_readable", "corrupted_or_unreadable"),
      download_method = "readLines",
      download_url = "",
      md5_if_available = "",
      notes = "",
      stringsAsFactors = FALSE
    )
    if (matrix_readable) {
      pd_one <- parse_series_matrix_metadata(matrix_path)
      pd_one$series_matrix_file <- basename(matrix_path)
      parsed_tables[[length(parsed_tables) + 1]] <- pd_one
    }
  }

  if (length(parsed_tables) > 0) {
    all_cols <- unique(unlist(lapply(parsed_tables, names)))
    parsed_tables <- lapply(parsed_tables, function(pd) {
      missing <- setdiff(all_cols, names(pd))
      for (col in missing) pd[[col]] <- NA
      pd[, all_cols, drop = FALSE]
    })
    pd <- do.call(rbind, parsed_tables)
    metadata_path <- file.path(metadata_dir, dataset_id, paste0(dataset_id, "_sample_metadata.csv"))
    ensure_dir(dirname(metadata_path))
    safe_write_csv(pd, metadata_path)
    for (i in seq_len(nrow(pd))) {
      row <- pd[i, , drop = FALSE]
      gsm <- first_existing(row, c("geo_accession", "geo_accession_ch1"))
      title <- first_existing(row, c("title"))
      organism <- collapse_matching(row, "organism|species")
      platform <- first_existing(row, c("platform_id"))
      source_name <- collapse_matching(row, "source_name")
      characteristics <- collapse_matching(row, "characteristics|disease state|sample group|genotype|cell type|tissue")
      raw_group <- clean_text(c(title, characteristics))
      mapped <- map_group(raw_group, dataset_id)
      human_only <- if (nzchar(organism)) grepl("homo sapiens|human", organism, ignore.case = TRUE) else FALSE
      include_sample <- human_only && mapped[1] != "Unknown" && inv$recommended_usage != "parent_series_not_directly_usable"
      exclude_reason <- ""
      if (!human_only) exclude_reason <- "non-human or organism unavailable"
      if (human_only && mapped[1] == "Unknown") exclude_reason <- "group label unclear"
      if (inv$recommended_usage == "parent_series_not_directly_usable") exclude_reason <- "parent superseries not directly used"
      sample_rows[[length(sample_rows) + 1]] <- data.frame(
        dataset_id = dataset_id,
        gsm_id = ifelse(nzchar(gsm), gsm, rownames(pd)[i]),
        sample_title = title,
        organism = organism,
        platform = platform,
        source_name = source_name,
        characteristics = characteristics,
        raw_group_label = raw_group,
        mapped_group = mapped[1],
        mapped_group_confidence = mapped[2],
        sample_source = source_name,
        sample_source_tier = source_tier(clean_text(c(source_name, characteristics, inv$sample_source))),
        data_type = inv$data_type,
        usage_level = inv$usage_level,
        human_only = human_only,
        include_sample = include_sample,
        exclude_sample_reason = exclude_reason,
        manual_review_required = inv$manual_review_required == TRUE || mapped[1] == "Unknown" || !human_only,
        stringsAsFactors = FALSE
      )
    }
  }

  ds_suppl_dir <- file.path(suppl_dir, dataset_id)
  files <- list.files(ds_suppl_dir, recursive = FALSE, full.names = TRUE)
  processed_files <- files[!grepl("supplementary_file_listing\\.csv$", files)]
  if (length(processed_files) > 0) {
    for (path in processed_files) {
      status_rows[[length(status_rows) + 1]] <- data.frame(
        dataset_id = dataset_id,
        file_type = "processed_supplementary_readability",
        file_path = normalizePath(path, winslash = "/", mustWork = FALSE),
        file_exists = file.exists(path),
        file_size_mb = round(file.info(path)$size / 1024 / 1024, 3),
        readable = readable_file(path),
        download_status = ifelse(readable_file(path), "verified_readable", "corrupted_or_unreadable"),
        download_method = "file_probe",
        download_url = "",
        md5_if_available = "",
        notes = "",
        stringsAsFactors = FALSE
      )
    }
  }

  listing_path <- file.path(ds_suppl_dir, paste0(dataset_id, "_supplementary_file_listing.csv"))
  if (file.exists(listing_path)) {
    listing <- read.csv(listing_path, stringsAsFactors = FALSE)
    names_lower <- tolower(listing$file_name %||% character())
    has_mtx <- any(grepl("matrix\\.mtx\\.gz$", names_lower))
    has_barcodes <- any(grepl("barcodes\\.tsv\\.gz$", names_lower))
    has_features <- any(grepl("(features|genes)\\.tsv\\.gz$", names_lower))
    if (has_mtx || has_barcodes || has_features) {
      status_rows[[length(status_rows) + 1]] <- data.frame(
        dataset_id = dataset_id,
        file_type = "mtx_triplet_listing_check",
        file_path = normalizePath(listing_path, winslash = "/", mustWork = FALSE),
        file_exists = TRUE,
        file_size_mb = round(file.info(listing_path)$size / 1024 / 1024, 3),
        readable = has_mtx && has_barcodes && has_features,
        download_status = ifelse(has_mtx && has_barcodes && has_features, "mtx_triplet_listed", "mtx_triplet_incomplete"),
        download_method = "listing_probe",
        download_url = "",
        md5_if_available = "",
        notes = paste("matrix=", has_mtx, "barcodes=", has_barcodes, "features_or_genes=", has_features),
        stringsAsFactors = FALSE
      )
    }
  }
}

verification_status <- do.call(rbind, status_rows)
sample_metadata <- do.call(rbind, sample_rows)

combined_status <- rbind(download_status, verification_status)
safe_write_csv(combined_status, download_status_path)
safe_write_csv(sample_metadata, file.path(path_from_config(config, "tables"), "dataset_sample_metadata_all.csv"))

excluded_samples <- sample_metadata[!sample_metadata$include_sample, c("dataset_id", "gsm_id", "sample_title", "organism", "exclude_sample_reason"), drop = FALSE]
names(excluded_samples) <- c("dataset_id", "sample_id", "title", "organism", "exclusion_reason")
safe_write_csv(excluded_samples, file.path(path_from_config(config, "tables"), "excluded_sample_list.csv"))

log_message("Dataset file verification completed.", log_file)
save_session_info(config, "05_verify_downloaded_dataset_files")

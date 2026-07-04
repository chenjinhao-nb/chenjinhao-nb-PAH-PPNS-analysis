source(file.path("scripts", "00_setup", "utils_io.R"))

config <- read_config()
ensure_config_dirs(config)

log_file <- file.path(path_from_config(config, "logs"), "04_download_required_dataset_files.log")
inventory_path <- file.path(path_from_config(config, "tables"), "dataset_inventory.csv")
inventory <- read_csv_if_exists(inventory_path)

datasets <- unique(inventory$dataset_id)
root <- project_root()
geo_raw_dir <- file.path(root, "data", "raw", "GEO")
series_dir <- file.path(geo_raw_dir, "series_matrix")
suppl_dir <- file.path(geo_raw_dir, "supplementary")
metadata_dir <- file.path(geo_raw_dir, "metadata")
manual_dir <- file.path(geo_raw_dir, "manual_review")
processed_dir <- file.path(root, "data", "processed")
cache_dir <- file.path(path_from_config(config, "objects"), "geo_series_matrix")

required_dirs <- c(
  geo_raw_dir, series_dir, suppl_dir, metadata_dir, manual_dir,
  processed_dir, path_from_config(config, "tables"), path_from_config(config, "logs"),
  cache_dir
)
invisible(lapply(required_dirs, ensure_dir))
invisible(lapply(file.path(geo_raw_dir, datasets), ensure_dir))
invisible(lapply(file.path(series_dir, datasets), ensure_dir))
invisible(lapply(file.path(suppl_dir, datasets), ensure_dir))
invisible(lapply(file.path(metadata_dir, datasets), ensure_dir))

geo_series_prefix <- function(dataset_id) {
  numeric_id <- sub("^GSE", "", dataset_id)
  paste0("GSE", substr(numeric_id, 1, max(1, nchar(numeric_id) - 3)), "nnn")
}

geo_url <- function(dataset_id, kind = c("matrix", "suppl")) {
  kind <- match.arg(kind)
  base <- paste0("https://ftp.ncbi.nlm.nih.gov/geo/series/", geo_series_prefix(dataset_id), "/", dataset_id, "/")
  if (kind == "matrix") {
    paste0(base, "matrix/", dataset_id, "_series_matrix.txt.gz")
  } else {
    paste0(base, "suppl/")
  }
}

list_remote_files <- function(url, pattern = NULL) {
  html <- tryCatch(readLines(url, warn = FALSE), error = function(e) character())
  if (length(html) == 0) return(data.frame(file_name = character(), download_url = character()))
  hrefs <- unique(gsub('.*href="([^"]+)".*', "\\1", html[grepl('href="', html)]))
  hrefs <- hrefs[!hrefs %in% c("../", "/")]
  hrefs <- hrefs[!grepl("^\\?|^/", hrefs)]
  hrefs <- hrefs[!grepl("^https?://", hrefs, ignore.case = TRUE)]
  hrefs <- utils::URLdecode(hrefs)
  if (!is.null(pattern)) hrefs <- hrefs[grepl(pattern, hrefs, ignore.case = TRUE)]
  if (length(hrefs) == 0) return(data.frame(file_name = character(), download_url = character()))
  data.frame(file_name = hrefs, download_url = paste0(url, utils::URLencode(hrefs, reserved = TRUE)), stringsAsFactors = FALSE)
}

file_size_mb <- function(path) {
  if (!file.exists(path)) return(NA_real_)
  round(file.info(path)$size / 1024 / 1024, 3)
}

is_readable_gz <- function(path) {
  if (!file.exists(path) || file.info(path)$size <= 0) return(FALSE)
  tryCatch({
    con <- gzfile(path, "rt")
    on.exit(close(con), add = TRUE)
    length(readLines(con, n = 3, warn = FALSE)) > 0
  }, error = function(e) FALSE)
}

download_file_safe <- function(url, dest, methods = NULL, max_attempts = 1) {
  ensure_dir(dirname(dest))
  if (file.exists(dest) && file.info(dest)$size > 0) {
    return(list(status = "cached_existing", method = "cached", error = ""))
  }
  if (is.null(methods)) {
    methods <- if (.Platform$OS.type == "windows") c("wininet", "libcurl", "auto") else c("libcurl", "auto")
  }
  last_error <- ""
  for (method in methods) {
    for (attempt in seq_len(max_attempts)) {
      ok <- tryCatch({
        utils::download.file(url, dest, mode = "wb", method = method, quiet = TRUE)
        file.exists(dest) && file.info(dest)$size > 0
      }, error = function(e) {
        last_error <<- e$message
        FALSE
      })
      if (ok) return(list(status = "downloaded", method = method, error = ""))
      if (file.exists(dest) && file.info(dest)$size == 0) file.remove(dest)
    }
  }
  list(status = "download_failed", method = paste(methods, collapse = ";"), error = last_error)
}

list_supplementary_files <- function(dataset_id) {
  url <- geo_url(dataset_id, "suppl")
  files <- list_remote_files(url)
  if (nrow(files) == 0) return(data.frame())
  data.frame(
    dataset_id = dataset_id,
    file_name = files$file_name,
    download_url = files$download_url,
    stringsAsFactors = FALSE
  )
}

is_processed_candidate <- function(file_name) {
  x <- tolower(file_name)
  processed_ext <- grepl("\\.(h5|h5ad|rds|rdata|mtx\\.gz|csv\\.gz|tsv\\.gz|txt\\.gz|tar\\.gz|csv|tsv|tar)$", x)
  processed_name <- grepl("matrix|barcodes|features|genes|metadata|meta|cell|counts|expression|seurat|sce|h5ad|h5|integrated", x)
  processed_name <- processed_name || grepl("_raw\\.tar$", x)
  forbidden <- grepl("fastq|\\.fq|\\.sra|\\.bam|\\.cram", x)
  processed_ext && processed_name && !forbidden
}

status_rows <- list()
record_status <- function(dataset_id, file_type, file_path, download_status, download_method, download_url, notes = "", md5 = "") {
  status_rows[[length(status_rows) + 1]] <<- data.frame(
    dataset_id = dataset_id,
    file_type = file_type,
    file_path = normalizePath(file_path, winslash = "/", mustWork = FALSE),
    file_exists = file.exists(file_path),
    file_size_mb = file_size_mb(file_path),
    readable = if (grepl("\\.gz$", file_path, ignore.case = TRUE)) is_readable_gz(file_path) else (file.exists(file_path) && file.info(file_path)$size > 0),
    download_status = download_status,
    download_method = download_method,
    download_url = download_url,
    md5_if_available = md5,
    notes = notes,
    stringsAsFactors = FALSE
  )
}

log_message("Dataset file download/cache started.", log_file)

for (dataset_id in datasets) {
  log_message(paste("Preparing dataset", dataset_id), log_file)
  inv_row <- inventory[inventory$dataset_id == dataset_id, , drop = FALSE][1, , drop = FALSE]
  matrix_url <- geo_url(dataset_id, "matrix")
  matrix_listing_url <- sub(paste0(dataset_id, "_series_matrix.txt.gz$"), "", matrix_url)
  local_matrix_files <- list.files(file.path(series_dir, dataset_id), pattern = "_series_matrix\\.txt\\.gz$", full.names = FALSE)
  if (length(local_matrix_files) > 0) {
    matrix_listing <- data.frame(
      file_name = local_matrix_files,
      download_url = "",
      stringsAsFactors = FALSE
    )
  } else {
    matrix_listing <- list_remote_files(matrix_listing_url, "_series_matrix\\.txt\\.gz$")
  }
  if (nrow(matrix_listing) == 0) {
    matrix_listing <- data.frame(
      file_name = paste0(dataset_id, "_series_matrix.txt.gz"),
      download_url = matrix_url,
      stringsAsFactors = FALSE
    )
  }
  cache_file <- file.path(cache_dir, paste0(dataset_id, "_series_matrix.txt.gz"))
  for (j in seq_len(nrow(matrix_listing))) {
    raw_file <- file.path(series_dir, dataset_id, matrix_listing$file_name[j])
    if (basename(raw_file) == basename(cache_file) && file.exists(cache_file) && file.info(cache_file)$size > 0 && !file.exists(raw_file)) {
      file.copy(cache_file, raw_file, overwrite = TRUE)
    }
    dl <- if (file.exists(raw_file) && file.info(raw_file)$size > 0) {
      list(status = "cached_existing", method = "cached", error = "")
    } else {
      download_file_safe(matrix_listing$download_url[j], raw_file)
    }
    if (basename(raw_file) == basename(cache_file) && file.exists(raw_file) && file.info(raw_file)$size > 0 && !file.exists(cache_file)) {
      file.copy(raw_file, cache_file, overwrite = TRUE)
    }
    record_status(dataset_id, "series_matrix", raw_file, dl$status, dl$method, matrix_listing$download_url[j], dl$error)
  }

  listing_path <- file.path(suppl_dir, dataset_id, paste0(dataset_id, "_supplementary_file_listing.csv"))
  listing <- if (file.exists(listing_path) && file.info(listing_path)$size > 0) {
    read.csv(listing_path, stringsAsFactors = FALSE)
  } else {
    list_supplementary_files(dataset_id)
  }
  if (nrow(listing) > 0) {
    listing$processed_candidate <- vapply(listing$file_name, is_processed_candidate, logical(1))
    safe_write_csv(listing, listing_path)
    record_status(dataset_id, "supplementary_listing", listing_path, "listing_cached", "readLines", geo_url(dataset_id, "suppl"), "")
    candidates <- listing[listing$processed_candidate, , drop = FALSE]
    is_scrna_dataset <- grepl("scRNA|snRNA", inv_row$data_type, ignore.case = TRUE)
    is_bulk_rnaseq <- inv_row$data_type == "bulk_RNAseq"
    if (is_bulk_rnaseq) {
      candidates <- candidates[grepl("count|matrix|expression|txi", candidates$file_name, ignore.case = TRUE) &
        !grepl("\\.tar$", candidates$file_name, ignore.case = TRUE), , drop = FALSE]
    } else if (!is_scrna_dataset) {
      candidates <- candidates[FALSE, , drop = FALSE]
    }
    if (dataset_id == "GSE228644") {
      candidates <- candidates[FALSE, , drop = FALSE]
    }
    if (dataset_id == "GSE210248") {
      candidates <- candidates[
        !grepl("_RAW\\.tar$", candidates$file_name, ignore.case = TRUE) &
          !grepl("mouse|murine", candidates$file_name, ignore.case = TRUE),
        ,
        drop = FALSE
      ]
    }
    for (i in seq_len(nrow(candidates))) {
      f <- candidates$file_name[i]
      dest <- file.path(suppl_dir, dataset_id, f)
      notes <- "processed candidate; FASTQ/SRA/BAM/CRAM excluded"
      dl2 <- download_file_safe(candidates$download_url[i], dest)
      record_status(dataset_id, "processed_supplementary", dest, dl2$status, dl2$method, candidates$download_url[i], paste(notes, dl2$error))
    }
  } else {
    safe_write_csv(data.frame(dataset_id = dataset_id, file_name = character(), download_url = character()), listing_path)
    record_status(dataset_id, "supplementary_listing", listing_path, "listing_unavailable_or_empty", "readLines", geo_url(dataset_id, "suppl"), "No supplementary listing found or URL unavailable.")
  }
}

download_status <- do.call(rbind, status_rows)
safe_write_csv(download_status, file.path(path_from_config(config, "tables"), "dataset_download_status.csv"))
log_message("Dataset file download/cache completed.", log_file)
save_session_info(config, "04_download_required_dataset_files")

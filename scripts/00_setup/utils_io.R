options(stringsAsFactors = FALSE)

project_root <- function() {
  env_root <- Sys.getenv("PAH_PROJECT_ROOT")
  if (nzchar(env_root)) {
    return(normalizePath(env_root, winslash = "/", mustWork = FALSE))
  }

  cwd <- normalizePath(getwd(), winslash = "/", mustWork = TRUE)
  marker <- "PAH_human_perivascular_niche"
  parts <- strsplit(cwd, "/", fixed = TRUE)[[1]]
  idx <- which(parts == marker)
  if (length(idx) > 0) {
    return(paste(parts[seq_len(idx[1])], collapse = "/"))
  }
  cwd
}

read_config <- function(config_path = file.path(project_root(), "config", "config.yaml")) {
  require_package("yaml")
  yaml::read_yaml(config_path)
}

path_from_config <- function(config, key) {
  root <- project_root()
  value <- config$paths[[key]]
  if (is.null(value)) {
    stop("Missing path key in config: ", key, call. = FALSE)
  }
  file.path(root, value)
}

ensure_dir <- function(path) {
  if (!dir.exists(path)) {
    dir.create(path, recursive = TRUE, showWarnings = FALSE)
  }
  invisible(path)
}

ensure_config_dirs <- function(config) {
  invisible(lapply(config$paths, function(path) ensure_dir(file.path(project_root(), path))))
}

log_message <- function(message, log_file = NULL) {
  stamp <- format(Sys.time(), "%Y-%m-%d %H:%M:%S")
  line <- sprintf("[%s] %s", stamp, message)
  message(line)
  if (!is.null(log_file)) {
    ensure_dir(dirname(log_file))
    write(line, file = log_file, append = TRUE)
  }
  invisible(line)
}

require_package <- function(package, bioc = FALSE) {
  if (!requireNamespace(package, quietly = TRUE)) {
    stop(
      "Required package is missing: ", package,
      ". Install it first using scripts/00_setup/01_install_packages.R",
      call. = FALSE
    )
  }
  invisible(TRUE)
}

save_session_info <- function(config, name) {
  out <- file.path(path_from_config(config, "logs"), paste0(name, "_sessionInfo.txt"))
  ensure_dir(dirname(out))
  writeLines(capture.output(sessionInfo()), out)
  out
}

safe_write_csv <- function(data, path, row.names = FALSE) {
  ensure_dir(dirname(path))
  utils::write.csv(data, path, row.names = row.names, na = "")
  path
}

safe_write_rds <- function(object, path) {
  ensure_dir(dirname(path))
  saveRDS(object, path)
  path
}

read_csv_if_exists <- function(path) {
  if (!file.exists(path)) {
    stop("Required input file does not exist: ", path, call. = FALSE)
  }
  utils::read.csv(path, stringsAsFactors = FALSE, check.names = FALSE)
}

sanitize_filename <- function(x) {
  x <- gsub("[^A-Za-z0-9_.-]+", "_", x)
  gsub("_+", "_", x)
}

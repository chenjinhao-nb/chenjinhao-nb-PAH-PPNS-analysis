options(timeout = 3600)
options(repos = c(CRAN = "https://cloud.r-project.org"))

source(file.path("scripts", "00_setup", "utils_io.R"))
config <- read_config()
logs_dir <- path_from_config(config, "logs")
tables_dir <- path_from_config(config, "tables")
ensure_dir(logs_dir)
ensure_dir(tables_dir)

log_file <- file.path(logs_dir, "install_remaining_targeted_packages_log.txt")
status_file <- file.path(tables_dir, "install_remaining_targeted_packages_status.csv")
write("", file = log_file)

log_line <- function(...) {
  line <- sprintf("[%s] %s", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), paste(..., collapse = " "))
  message(line)
  write(line, file = log_file, append = TRUE)
}

clear_locks <- function() {
  for (lib in .libPaths()) {
    locks <- list.files(lib, pattern = "^00LOCK", full.names = TRUE)
    if (length(locks) > 0) unlink(locks, recursive = TRUE, force = TRUE)
  }
}

if (!requireNamespace("pak", quietly = TRUE)) install.packages("pak")
if (!requireNamespace("remotes", quietly = TRUE)) install.packages("remotes")
if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
try(BiocManager::install(version = "3.22", ask = FALSE), silent = TRUE)

targets <- list(
  list(package = "DESeq2", source = "pak_bioc_minimal", required = "required",
       code = quote(pak::pkg_install("bioc::DESeq2", ask = FALSE, upgrade = FALSE,
                                     dependencies = c("Depends", "Imports", "LinkingTo")))),
  list(package = "reactome.db", source = "pak_bioc", required = "required",
       code = quote(pak::pkg_install("bioc::reactome.db", ask = FALSE, upgrade = FALSE,
                                     dependencies = c("Depends", "Imports", "LinkingTo")))),
  list(package = "ReactomePA", source = "pak_bioc_minimal", required = "required",
       code = quote(pak::pkg_install("bioc::ReactomePA", ask = FALSE, upgrade = FALSE,
                                     dependencies = c("Depends", "Imports", "LinkingTo")))),
  list(package = "liana", source = "github", required = "optional",
       code = quote(pak::pkg_install("saezlab/liana", ask = FALSE, upgrade = FALSE,
                                     dependencies = c("Depends", "Imports", "LinkingTo"))))
)

rows <- list()
log_line("Targeted remaining package installation started.")
for (target in targets) {
  pkg <- target$package
  clear_locks()
  before <- requireNamespace(pkg, quietly = TRUE)
  log_line("Target:", pkg, "| before:", before, "| source:", target$source)
  err <- ""
  if (!before) {
    tryCatch({
      eval(target$code)
    }, error = function(e) {
      err <<- conditionMessage(e)
      log_line("FAILED:", pkg, "|", err)
    })
  }
  after <- requireNamespace(pkg, quietly = TRUE)
  rows[[length(rows) + 1]] <- data.frame(
    package = pkg,
    source = target$source,
    required_or_optional = target$required,
    installed_before = before,
    installed_after = after,
    status = ifelse(after, ifelse(before, "already_installed", "installed"), "failed"),
    error_message = err,
    stringsAsFactors = FALSE
  )
  write.csv(do.call(rbind, rows), status_file, row.names = FALSE, na = "")
  clear_locks()
}

log_line("Targeted remaining package installation finished.")


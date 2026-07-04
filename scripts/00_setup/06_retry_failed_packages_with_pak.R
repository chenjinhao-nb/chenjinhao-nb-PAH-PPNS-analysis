options(timeout = 3600)
options(repos = c(CRAN = "https://cloud.r-project.org"))

source(file.path("scripts", "00_setup", "utils_io.R"))
config <- read_config()
logs_dir <- path_from_config(config, "logs")
tables_dir <- path_from_config(config, "tables")
ensure_dir(logs_dir)
ensure_dir(tables_dir)

log_file <- file.path(logs_dir, "retry_failed_packages_with_pak_log.txt")
status_file <- file.path(tables_dir, "retry_failed_packages_with_pak_status.csv")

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

if (!requireNamespace("pak", quietly = TRUE)) {
  install.packages("pak")
}
if (!requireNamespace("BiocManager", quietly = TRUE)) {
  install.packages("BiocManager")
}
try(BiocManager::install(version = "3.22", ask = FALSE), silent = TRUE)

write("", file = log_file)
log_line("Retry failed packages with pak started.")
log_line("R version:", R.version.string)
log_line(".libPaths:", paste(.libPaths(), collapse = " | "))
log_line("BiocManager repositories:", paste(names(BiocManager::repositories()), BiocManager::repositories(), sep = "=", collapse = " | "))

targets <- data.frame(
  package = c(
    "Biostrings", "GenomeInfoDb", "genefilter", "impute", "preprocessCore",
    "Rhdf5lib", "rhdf5", "SpatialExperiment", "DOSE", "AnnotationDbi",
    "GEOquery", "DESeq2", "sva", "GSVA", "fgsea", "org.Hs.eg.db",
    "clusterProfiler", "ReactomePA", "enrichplot", "AUCell", "celldex",
    "scDblFinder", "DropletUtils", "WGCNA"
  ),
  spec = c(
    "bioc::Biostrings", "bioc::GenomeInfoDb", "bioc::genefilter",
    "bioc::impute", "bioc::preprocessCore", "bioc::Rhdf5lib", "bioc::rhdf5",
    "bioc::SpatialExperiment", "bioc::DOSE", "bioc::AnnotationDbi",
    "bioc::GEOquery", "bioc::DESeq2", "bioc::sva", "bioc::GSVA",
    "bioc::fgsea", "bioc::org.Hs.eg.db", "bioc::clusterProfiler",
    "bioc::ReactomePA", "bioc::enrichplot", "bioc::AUCell", "bioc::celldex",
    "bioc::scDblFinder", "bioc::DropletUtils", "WGCNA"
  ),
  stringsAsFactors = FALSE
)

rows <- list()
for (i in seq_len(nrow(targets))) {
  pkg <- targets$package[i]
  spec <- targets$spec[i]
  clear_locks()
  before <- requireNamespace(pkg, quietly = TRUE)
  log_line("Retry target:", pkg, "| before:", before, "| spec:", spec)
  err <- ""
  ok <- before
  if (!ok) {
    ok <- tryCatch({
      pak::pkg_install(spec, ask = FALSE, upgrade = FALSE, dependencies = TRUE)
      requireNamespace(pkg, quietly = TRUE)
    }, error = function(e) {
      err <<- conditionMessage(e)
      FALSE
    })
  }
  after <- requireNamespace(pkg, quietly = TRUE)
  if (!after && nzchar(err)) log_line("FAILED:", pkg, "|", err)
  if (!after && !nzchar(err)) log_line("FAILED:", pkg, "| requireNamespace FALSE after pak")
  rows[[length(rows) + 1]] <- data.frame(
    package = pkg,
    spec = spec,
    installed_before = before,
    installed_after = after,
    status = ifelse(after, ifelse(before, "already_installed", "installed"), "failed"),
    error_message = err,
    stringsAsFactors = FALSE
  )
  write.csv(do.call(rbind, rows), status_file, row.names = FALSE, na = "")
  clear_locks()
}

log_line("Retry failed packages with pak finished.")

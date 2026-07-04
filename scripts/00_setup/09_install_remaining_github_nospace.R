options(timeout = 3600)
options(repos = c(CRAN = "https://cloud.r-project.org"))

source(file.path("scripts", "00_setup", "utils_io.R"))
config <- read_config()
logs_dir <- path_from_config(config, "logs")
tables_dir <- path_from_config(config, "tables")
ensure_dir(logs_dir)
ensure_dir(tables_dir)

log_file <- file.path(logs_dir, "install_remaining_github_nospace_log.txt")
status_file <- file.path(tables_dir, "install_remaining_github_nospace_status.csv")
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

targets <- list(
  list(package = "BPCells", source = "github", repo = "bnprks/BPCells/r", required = "monocle3_dependency"),
  list(package = "monocle3", source = "github", repo = "cole-trapnell-lab/monocle3", required = "optional"),
  list(package = "liana", source = "github", repo = "saezlab/liana", required = "optional")
)

rows <- list()
log_line("No-space R github install started.")
log_line("R.home:", R.home())
log_line("Rscript:", Sys.which("Rscript"))
log_line(".libPaths:", paste(.libPaths(), collapse = " | "))

for (target in targets) {
  pkg <- target$package
  clear_locks()
  before <- requireNamespace(pkg, quietly = TRUE)
  log_line("Target:", pkg, "| before:", before, "| repo:", target$repo)
  err <- ""
  if (!before) {
    tryCatch({
      pak::pkg_install(target$repo, ask = FALSE, upgrade = FALSE,
                       dependencies = c("Depends", "Imports", "LinkingTo"))
    }, error = function(e) {
      err <<- conditionMessage(e)
      log_line("pak FAILED:", pkg, "|", err)
    })
  }
  after <- requireNamespace(pkg, quietly = TRUE)
  if (!after && target$source == "github") {
    err2 <- ""
    tryCatch({
      remotes::install_github(target$repo, upgrade = "never")
    }, error = function(e) {
      err2 <<- conditionMessage(e)
      log_line("remotes FAILED:", pkg, "|", err2)
    })
    after <- requireNamespace(pkg, quietly = TRUE)
    if (nzchar(err2)) err <- paste(err, err2, sep = " | ")
  }
  rows[[length(rows) + 1]] <- data.frame(
    package = pkg,
    repo = target$repo,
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

log_line("No-space R github install finished.")

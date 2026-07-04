source(file.path("scripts", "00_setup", "utils_io.R"))
source(file.path("scripts", "00_setup", "utils_plot.R"))

vp_path <- function(config, key, name) file.path(project_root(), config$virtual_perturbation[[key]], name)

load_virtual_config <- function() {
  config <- read_config()
  if (is.null(config$virtual_perturbation)) stop("Missing virtual_perturbation section in config/config.yaml.", call. = FALSE)
  config
}

vp_gene_table <- function(df, source_name) {
  if (nrow(df) == 0) return(data.frame(gene = character(), source = character(), score = numeric()))
  gene_col <- intersect(c("gene", "Gene", "symbol", "target_gene"), names(df))[1]
  if (is.na(gene_col)) return(data.frame(gene = character(), source = character(), score = numeric()))
  genes <- toupper(trimws(as.character(df[[gene_col]])))
  genes <- genes[!is.na(genes) & nzchar(genes)]
  data.frame(gene = unique(genes), source = source_name, score = 1, stringsAsFactors = FALSE)
}

save_virtual_log <- function(config, file_name, lines) {
  path <- file.path(project_root(), config$virtual_perturbation$log_dir, file_name)
  ensure_dir(dirname(path))
  existing <- if (file.exists(path)) readLines(path, warn = FALSE) else character(0)
  writeLines(c(existing, "", lines, "", capture.output(sessionInfo())), path)
  path
}

source(file.path("scripts", "00_setup", "utils_io.R"))
source(file.path("scripts", "00_setup", "utils_plot.R"))

tp_path <- function(config, key, name) file.path(project_root(), config$target_prioritization[[key]], name)

load_target_config <- function() {
  config <- read_config()
  if (is.null(config$target_prioritization)) stop("Missing target_prioritization section in config/config.yaml.", call. = FALSE)
  config
}

extract_genes_for_evidence <- function(path, evidence_name, log_file = NULL) {
  if (!file.exists(path)) {
    if (!is.null(log_file)) log_message(paste("WARNING: missing target evidence table:", evidence_name, path), log_file)
    return(data.frame(gene = character(), evidence = character()))
  }
  df <- read_csv_if_exists(path)
  gene_col <- intersect(c("gene", "Gene", "symbol", "target_gene"), names(df))[1]
  if (is.na(gene_col)) return(data.frame(gene = character(), evidence = character()))
  genes <- toupper(trimws(as.character(df[[gene_col]])))
  genes <- genes[!is.na(genes) & nzchar(genes)]
  data.frame(gene = unique(genes), evidence = evidence_name, stringsAsFactors = FALSE)
}

assign_target_tier <- function(score, config) {
  if (score >= config$target_prioritization$tier_thresholds$Tier1) return("Tier1")
  if (score >= config$target_prioritization$tier_thresholds$Tier2) return("Tier2")
  if (score >= config$target_prioritization$tier_thresholds$Tier3) return("Tier3")
  "No_tier"
}

save_target_log <- function(config, file_name, lines) {
  path <- file.path(project_root(), config$target_prioritization$log_dir, file_name)
  ensure_dir(dirname(path))
  writeLines(c(lines, "", capture.output(sessionInfo())), path)
  path
}

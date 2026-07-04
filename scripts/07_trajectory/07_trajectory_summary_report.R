source(file.path("scripts", "00_setup", "utils_io.R"))

config <- read_config()
prefixes <- c("EC", "SMC", "Macrophage")
score_cor_path <- file.path(path_from_config(config, "tables"), "pseudotime_score_spearman_correlation.csv")
gene_cor_path <- file.path(path_from_config(config, "tables"), "trajectory_key_gene_spearman_correlation.csv")
ss_cor_path <- file.path(path_from_config(config, "tables"), "monocle3_slingshot_pseudotime_correlation.csv")
score_cor <- if (file.exists(score_cor_path)) read_csv_if_exists(score_cor_path) else data.frame()
gene_cor <- if (file.exists(gene_cor_path)) read_csv_if_exists(gene_cor_path) else data.frame()
ss_cor <- if (file.exists(ss_cor_path)) read_csv_if_exists(ss_cor_path) else data.frame()
rows <- list()
for (prefix in prefixes) {
  pt_path <- file.path(path_from_config(config, "tables"), paste0(prefix, "_pseudotime_by_cell.csv"))
  if (!file.exists(pt_path)) {
    rows[[prefix]] <- data.frame(major_celltype = prefix, trajectory_available = FALSE, total_cells_used = 0, root_state = "", terminal_state = "", PAH_cells_pseudotime_median = NA, Control_cells_pseudotime_median = NA, PPNS_pseudotime_correlation = NA, top_increasing_score = "", top_decreasing_score = "", top_increasing_gene = "", top_decreasing_gene = "", slingshot_validation_available = FALSE, monocle3_slingshot_correlation = NA, warnings = "trajectory unavailable or skipped")
    next
  }
  pt <- read_csv_if_exists(pt_path)
  dis <- pt$pseudotime[pt$group %in% c("PAH", "IPAH", "PH")]
  ctl <- pt$pseudotime[pt$group == "Control"]
  sc <- score_cor[score_cor$major_celltype == prefix, , drop = FALSE]
  gc <- gene_cor[gene_cor$major_celltype == prefix, , drop = FALSE]
  ss <- ss_cor[ss_cor$major_celltype == prefix, , drop = FALSE]
  ppns_r <- if (nrow(sc) > 0 && any(grepl("PPNS", sc$score))) sc$spearman_rho[grep("PPNS", sc$score)[1]] else NA
  rows[[prefix]] <- data.frame(
    major_celltype = prefix,
    trajectory_available = TRUE,
    total_cells_used = nrow(pt),
    root_state = paste(unique(pt$pathological_subtype[pt$pseudotime == min(pt$pseudotime, na.rm = TRUE)]), collapse = ";"),
    terminal_state = paste(unique(pt$pathological_subtype[pt$pseudotime == max(pt$pseudotime, na.rm = TRUE)]), collapse = ";"),
    PAH_cells_pseudotime_median = stats::median(dis, na.rm = TRUE),
    Control_cells_pseudotime_median = stats::median(ctl, na.rm = TRUE),
    PPNS_pseudotime_correlation = ppns_r,
    top_increasing_score = if (nrow(sc) > 0) sc$score[which.max(sc$spearman_rho)] else "",
    top_decreasing_score = if (nrow(sc) > 0) sc$score[which.min(sc$spearman_rho)] else "",
    top_increasing_gene = if (nrow(gc) > 0) gc$gene[which.max(gc$spearman_rho)] else "",
    top_decreasing_gene = if (nrow(gc) > 0) gc$gene[which.min(gc$spearman_rho)] else "",
    slingshot_validation_available = nrow(ss) > 0,
    monocle3_slingshot_correlation = if (nrow(ss) > 0) ss$spearman_rho[1] else NA,
    warnings = "Interpret as pseudotime-inferred cellular-state transition only; not real time progression.",
    stringsAsFactors = FALSE
  )
}
summary <- do.call(rbind, rows)
safe_write_csv(summary, file.path(path_from_config(config, "tables"), "trajectory_analysis_summary.csv"))
report <- c("trajectory summary report", paste("Generated at:", Sys.time()), "", "Interpretation rule: pseudotime-inferred cellular-state transition only; no real temporal disease progression is claimed.", "No spatial transcriptomics claims are made by this module.", "", capture.output(print(summary)), "", capture.output(sessionInfo()))
writeLines(report, file.path(path_from_config(config, "logs"), "trajectory_summary_report.txt"))

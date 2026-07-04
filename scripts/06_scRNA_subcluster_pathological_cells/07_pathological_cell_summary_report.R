source(file.path("scripts", "00_setup", "utils_io.R"))

config <- read_config()
prefixes <- c("EC", "SMC", "Fibroblast", "Macrophage")
rows <- list()
deg_path <- file.path(path_from_config(config, "tables"), "subtype_DEG_all_comparisons.csv")
gsea_path <- file.path(path_from_config(config, "tables"), "subtype_GSEA_results.csv")
deg <- if (file.exists(deg_path)) read_csv_if_exists(deg_path) else data.frame()
gsea <- if (file.exists(gsea_path)) read_csv_if_exists(gsea_path) else data.frame()

for (prefix in prefixes) {
  obj_path <- file.path(path_from_config(config, "objects"), paste0(prefix, "_subcluster.rds"))
  score_path <- file.path(path_from_config(config, "tables"), paste0(prefix, "_pathological_scores_by_subtype.csv"))
  prop_path <- file.path(path_from_config(config, "tables"), paste0(prefix, "_subtype_proportions_by_sample.csv"))
  warnings <- character(0)
  if (!file.exists(obj_path)) {
    rows[[prefix]] <- data.frame(major_celltype = prefix, total_cells = 0, control_cells = 0, PAH_cells = 0, number_of_subclusters = 0, annotated_subtypes = "", top_PAH_enriched_subtype = "", top_PPNS_subtype = "", top_pathological_score = "", DEG_available = FALSE, GSEA_available = FALSE, warnings = "Skipped or insufficient cells")
    next
  }
  obj <- readRDS(obj_path)
  scores <- if (file.exists(score_path)) read_csv_if_exists(score_path) else data.frame()
  props <- if (file.exists(prop_path)) read_csv_if_exists(prop_path) else data.frame()
  disease_cells <- sum(obj$group %in% c("PAH", "IPAH", "PH"))
  control_cells <- sum(obj$group == "Control")
  top_pah <- ""
  if (nrow(props) > 0) {
    gp <- aggregate(proportion ~ pathological_subtype + group, props, mean)
    dis <- gp[gp$group %in% c("PAH", "IPAH", "PH"), ]
    if (nrow(dis) > 0) top_pah <- dis$pathological_subtype[which.max(dis$proportion)]
  }
  top_ppns <- ""
  if (nrow(scores) > 0) {
    ppns_col <- grep("PPNS", colnames(scores), value = TRUE)[1]
    if (!is.na(ppns_col)) top_ppns <- scores$subtype[which.max(scores[[ppns_col]])]
  }
  score_cols <- if (nrow(scores) > 0) grep("^mean_.*_score$", colnames(scores), value = TRUE) else character(0)
  top_score <- if (length(score_cols) > 0) score_cols[which.max(colMeans(scores[, score_cols, drop = FALSE], na.rm = TRUE))] else ""
  rows[[prefix]] <- data.frame(
    major_celltype = prefix,
    total_cells = ncol(obj),
    control_cells = control_cells,
    PAH_cells = disease_cells,
    number_of_subclusters = length(unique(obj$seurat_clusters)),
    annotated_subtypes = paste(unique(obj$pathological_subtype), collapse = "; "),
    top_PAH_enriched_subtype = top_pah,
    top_PPNS_subtype = top_ppns,
    top_pathological_score = top_score,
    DEG_available = nrow(deg) > 0 && any(deg$major_celltype == prefix),
    GSEA_available = nrow(gsea) > 0 && any(gsea$major_celltype == prefix),
    warnings = paste(warnings, collapse = " | "),
    stringsAsFactors = FALSE
  )
}

summary <- do.call(rbind, rows)
safe_write_csv(summary, file.path(path_from_config(config, "tables"), "pathological_cell_analysis_summary.csv"))
report <- c("pathological cell summary report", paste("Generated at:", Sys.time()), "", capture.output(print(summary)), "", "No spatial transcriptomics claims are made by this module.", "", capture.output(sessionInfo()))
writeLines(report, file.path(path_from_config(config, "logs"), "pathological_cell_summary_report.txt"))

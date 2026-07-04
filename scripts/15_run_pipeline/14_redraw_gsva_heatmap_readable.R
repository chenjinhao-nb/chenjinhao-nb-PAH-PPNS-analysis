source(file.path("scripts", "00_setup", "utils_io.R"))

config <- read_config()
tables_dir <- path_from_config(config, "tables")
figures_dir <- path_from_config(config, "figures")
logs_dir <- path_from_config(config, "logs")
ensure_dir(figures_dir)
ensure_dir(logs_dir)

log_file <- file.path(logs_dir, "redraw_gsva_heatmap_readable_log.txt")
if (file.exists(log_file)) file.remove(log_file)
log_step <- function(...) log_message(paste(..., collapse = ""), log_file)

required <- c(
  file.path(tables_dir, "GSE117261_GSVA_pathway_scores.csv"),
  file.path(tables_dir, "GSE117261_bulk_metadata_clean.csv")
)
missing <- required[!file.exists(required)]
if (length(missing) > 0) {
  stop("Missing required GSVA redraw input files: ", paste(missing, collapse = "; "), call. = FALSE)
}
if (!requireNamespace("pheatmap", quietly = TRUE)) {
  stop("Package pheatmap is required to redraw GSE117261_GSVA_heatmap.", call. = FALSE)
}

gsva <- read_csv_if_exists(file.path(tables_dir, "GSE117261_GSVA_pathway_scores.csv"))
meta <- read_csv_if_exists(file.path(tables_dir, "GSE117261_bulk_metadata_clean.csv"))

scores <- as.matrix(gsva[, -1, drop = FALSE])
mode(scores) <- "numeric"
rownames(scores) <- gsva[[1]]

common <- intersect(meta$sample_id, colnames(scores))
if (length(common) == 0) {
  stop("No shared samples between GSVA score matrix and GSE117261 metadata.", call. = FALSE)
}
meta <- meta[match(common, meta$sample_id), , drop = FALSE]

group_order <- order(factor(meta$group, levels = c("Control", "PAH")), meta$sample_id)
meta <- meta[group_order, , drop = FALSE]
plot_mat <- scores[, meta$sample_id, drop = FALSE]

ann <- data.frame(group = factor(meta$group, levels = c("Control", "PAH")))
rownames(ann) <- meta$sample_id
ann_colors <- list(group = c(Control = "#18BFC7", PAH = "#F28B82"))
heat_cols <- grDevices::colorRampPalette(c("#2C5AA0", "#F7F7F7", "#B2182B"))(101)

for (ext in c("pdf", "png")) {
  out <- file.path(figures_dir, paste0("GSE117261_GSVA_heatmap.", ext))
  pheatmap::pheatmap(
    plot_mat,
    scale = "row",
    annotation_col = ann,
    annotation_colors = ann_colors,
    cluster_cols = TRUE,
    cluster_rows = TRUE,
    show_colnames = FALSE,
    show_rownames = TRUE,
    fontsize_row = 10,
    fontsize_col = 5,
    border_color = NA,
    color = heat_cols,
    main = "GSE117261 focus pathway ssGSEA scores",
    filename = out,
    width = 9,
    height = 5.5
  )
  log_step("Wrote readable GSVA heatmap: ", normalizePath(out, winslash = "/", mustWork = FALSE))
}

summary <- data.frame(
  figure = "GSE117261_GSVA_heatmap",
  samples = ncol(plot_mat),
  pathways = nrow(plot_mat),
  show_colnames = FALSE,
  show_rownames = TRUE,
  output_pdf = normalizePath(file.path(figures_dir, "GSE117261_GSVA_heatmap.pdf"), winslash = "/", mustWork = FALSE),
  output_png = normalizePath(file.path(figures_dir, "GSE117261_GSVA_heatmap.png"), winslash = "/", mustWork = FALSE),
  note = "Column sample IDs are hidden to avoid unreadable bottom labels; group annotation is retained.",
  stringsAsFactors = FALSE
)
safe_write_csv(summary, file.path(tables_dir, "GSE117261_GSVA_heatmap_redraw_summary.csv"))
log_step("Readable GSVA heatmap redraw complete.")

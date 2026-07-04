options(repos = c(CRAN = "https://cloud.r-project.org"))

suppressPackageStartupMessages({
  library(ggplot2)
})

read_csv_safe <- function(path) {
  if (!file.exists(path)) stop("Missing input: ", path, call. = FALSE)
  read.csv(path, stringsAsFactors = FALSE, check.names = FALSE)
}

ensure_dir <- function(path) {
  if (!dir.exists(path)) dir.create(path, recursive = TRUE, showWarnings = FALSE)
}

as_num <- function(x) suppressWarnings(as.numeric(x))

repo_root <- normalizePath(".", winslash = "/", mustWork = TRUE)
panel_dir <- file.path(repo_root, "results", "publication_panels", "Figure5")
source_dir <- file.path(repo_root, "results", "publication_panels", "source_data")
caption_dir <- file.path(repo_root, "results", "publication_panels", "captions")
log_dir <- file.path(repo_root, "results", "logs")
ensure_dir(panel_dir)
ensure_dir(source_dir)
ensure_dir(caption_dir)
ensure_dir(log_dir)

rank_path <- file.path(repo_root, "results", "tables", "final_bulk_anchored_target_priority_ranking.csv")
evidence_path <- file.path(repo_root, "results", "final_results", "tables", "final_target_evidence_matrix.csv")

rank_tbl <- read_csv_safe(rank_path)
evidence_tbl <- read_csv_safe(evidence_path)

needed_rank_cols <- c("gene", "integrated_target_priority_score")
missing_rank <- setdiff(needed_rank_cols, names(rank_tbl))
if (length(missing_rank)) stop("Missing ranking columns: ", paste(missing_rank, collapse = ", "), call. = FALSE)

needed_evidence_cols <- c("gene", "overall_evidence_grade", "recommended_role_in_manuscript")
missing_evidence <- setdiff(needed_evidence_cols, names(evidence_tbl))
if (length(missing_evidence)) stop("Missing evidence columns: ", paste(missing_evidence, collapse = ", "), call. = FALSE)

priority_genes <- evidence_tbl$gene[evidence_tbl$overall_evidence_grade %in% c(
  "top_candidate",
  "medium_candidate",
  "supportive_or_contextual"
)]

plot_tbl <- merge(
  evidence_tbl,
  rank_tbl[, intersect(c("gene", "integrated_target_priority_score", "final_target_priority_rank"), names(rank_tbl))],
  by = "gene",
  all.x = TRUE
)

plot_tbl <- plot_tbl[plot_tbl$gene %in% priority_genes, , drop = FALSE]
plot_tbl$integrated_target_priority_score <- as_num(plot_tbl$integrated_target_priority_score)

plot_tbl$target_category <- ifelse(
  plot_tbl$overall_evidence_grade == "top_candidate",
  "Top priority",
  ifelse(
    plot_tbl$overall_evidence_grade == "medium_candidate",
    "High or medium priority",
    "Supportive/contextual"
  )
)

plot_tbl$category_order <- match(
  plot_tbl$target_category,
  c("Top priority", "High or medium priority", "Supportive/contextual")
)
plot_tbl$rank_for_sort <- as_num(if ("final_rank" %in% names(plot_tbl)) plot_tbl$final_rank else NA)
plot_tbl$rank_for_sort[is.na(plot_tbl$rank_for_sort)] <- 1000

plot_tbl <- plot_tbl[order(
  plot_tbl$category_order,
  plot_tbl$rank_for_sort,
  -plot_tbl$integrated_target_priority_score,
  plot_tbl$gene
), , drop = FALSE]

plot_tbl$gene <- factor(plot_tbl$gene, levels = rev(plot_tbl$gene))
plot_tbl$score_label <- ifelse(
  is.na(plot_tbl$integrated_target_priority_score),
  "NA",
  format(round(plot_tbl$integrated_target_priority_score, 1), nsmall = 1, trim = TRUE)
)

palette <- c(
  "Top priority" = "#2F6FB0",
  "High or medium priority" = "#B97A1A",
  "Supportive/contextual" = "#737B8A"
)

p <- ggplot(plot_tbl, aes(x = gene, y = integrated_target_priority_score, fill = target_category)) +
  geom_col(width = 0.72, color = "white", linewidth = 0.25) +
  geom_text(aes(label = score_label), hjust = -0.12, size = 3.4, color = "#1F2937") +
  coord_flip(clip = "off") +
  scale_fill_manual(values = palette, breaks = names(palette), drop = FALSE) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.12))) +
  labs(
    title = "Fixed target ranking",
    subtitle = "Frozen evidence category; bar length shows integrated computational priority score",
    x = NULL,
    y = "Integrated priority score",
    fill = "Target category"
  ) +
  theme_minimal(base_size = 11) +
  theme(
    plot.title = element_text(face = "bold", size = 13, color = "#111827"),
    plot.subtitle = element_text(size = 9.5, color = "#4B5563", margin = margin(b = 8)),
    axis.text.y = element_text(size = 9.5, color = "#1F2937"),
    axis.text.x = element_text(size = 9, color = "#374151"),
    axis.title.x = element_text(size = 9.5, color = "#374151", margin = margin(t = 6)),
    panel.grid.major.y = element_blank(),
    panel.grid.minor = element_blank(),
    legend.position = "bottom",
    legend.title = element_text(size = 9.5, face = "bold"),
    legend.text = element_text(size = 9),
    plot.margin = margin(10, 28, 10, 10)
  )

pdf_path <- file.path(panel_dir, "Figure5_D_fixed_target_ranking.pdf")
png_path <- file.path(panel_dir, "Figure5_D_fixed_target_ranking.png")
alt_pdf_path <- file.path(panel_dir, "Figure5_D_fixed_target_ranking_readable.pdf")
alt_png_path <- file.path(panel_dir, "Figure5_D_fixed_target_ranking_readable.png")
source_path <- file.path(source_dir, "Figure5_D_fixed_target_ranking_source_data.csv")
caption_path <- file.path(caption_dir, "Figure5_D_fixed_target_ranking_caption.txt")
log_path <- file.path(log_dir, "Figure5_D_fixed_target_ranking_readable_fix_log.txt")

tmp_pdf <- file.path(panel_dir, paste0("Figure5_D_fixed_target_ranking_", format(Sys.time(), "%Y%m%d%H%M%S"), "_tmp.pdf"))
ggsave(tmp_pdf, p, width = 7.2, height = 4.8, units = "in", device = "pdf")
ggsave(png_path, p, width = 7.2, height = 4.8, units = "in", dpi = 320)

pdf_replaced <- FALSE
copy_attempt <- try(file.copy(tmp_pdf, pdf_path, overwrite = TRUE), silent = TRUE)
if (isTRUE(copy_attempt)) {
  pdf_replaced <- TRUE
  unlink(tmp_pdf)
} else {
  file.copy(tmp_pdf, alt_pdf_path, overwrite = TRUE)
  unlink(tmp_pdf)
  ggsave(alt_png_path, p, width = 7.2, height = 4.8, units = "in", dpi = 320)
}

write.csv(plot_tbl, source_path, row.names = FALSE)
writeLines(c(
  "Figure5D. Fixed target ranking after final evidence curation.",
  "Target categories are displayed with reader-facing labels rather than internal variable names.",
  "Bar length denotes the integrated computational priority score; category assignment follows the frozen final target evidence matrix."
), caption_path)

writeLines(c(
  paste0("Fixed at: ", format(Sys.time(), "%Y-%m-%d %H:%M:%S")),
  paste0("PDF: ", pdf_path),
  paste0("PDF replaced original: ", pdf_replaced),
  paste0("Fallback readable PDF: ", if (file.exists(alt_pdf_path)) alt_pdf_path else ""),
  paste0("PNG: ", png_path),
  paste0("Source data: ", source_path),
  "Legend labels: Target category / Top priority / High or medium priority / Supportive/contextual"
), log_path)

message("Updated Figure5D readable target ranking outputs.")

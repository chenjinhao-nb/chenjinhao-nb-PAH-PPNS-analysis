source(file.path("scripts", "00_setup", "utils_io.R"))

required <- c("ggplot2", "dplyr")
missing <- required[!vapply(required, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing) > 0) {
  stop("Missing required packages for WGCNA module-trait heatmap redraw: ", paste(missing, collapse = ", "), call. = FALSE)
}

suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
})

config <- read_config()
tables_dir <- path_from_config(config, "tables")
figures_dir <- path_from_config(config, "figures")
logs_dir <- path_from_config(config, "logs")
ensure_dir(figures_dir)
ensure_dir(logs_dir)

log_file <- file.path(logs_dir, "redraw_wgcna_module_trait_heatmap_log.txt")
if (file.exists(log_file)) file.remove(log_file)
log_step <- function(...) log_message(paste(..., collapse = ""), log_file)

infile <- file.path(tables_dir, "GSE117261_WGCNA_module_trait_correlation.csv")
if (!file.exists(infile)) stop("Missing WGCNA module-trait table: ", infile, call. = FALSE)

fmt_p <- function(p) {
  ifelse(
    is.na(p), "NA",
    ifelse(p < 1e-4, formatC(p, format = "e", digits = 1),
           formatC(p, format = "f", digits = 3))
  )
}

cor_df <- read_csv_if_exists(infile) %>%
  mutate(
    module = as.character(module),
    cor = suppressWarnings(as.numeric(cor)),
    p_value = suppressWarnings(as.numeric(p_value)),
    module_color = sub("^ME", "", module),
    module_label = paste0(module_color, " module"),
    trait = "PAH vs Control",
    display_label = paste0("r = ", sprintf("%.2f", cor), "\nP = ", fmt_p(p_value))
  ) %>%
  arrange(desc(cor))

if (nrow(cor_df) == 0) stop("WGCNA module-trait table is empty: ", infile, call. = FALSE)

module_gene_path <- file.path(tables_dir, "GSE117261_WGCNA_module_genes.csv")
candidate_path <- file.path(tables_dir, "bulk_candidate_gene_pool_prePPNS_reviewed.csv")
module_annotation <- data.frame(module_color = cor_df$module_color, n_module_genes = NA_integer_, representative_genes = "", stringsAsFactors = FALSE)
if (file.exists(module_gene_path)) {
  module_genes <- read_csv_if_exists(module_gene_path) %>%
    mutate(gene = as.character(gene), module = as.character(module))
  candidates <- data.frame(gene = character(), primary_evidence_count = numeric(), support_level = character(), stringsAsFactors = FALSE)
  if (file.exists(candidate_path)) {
    candidates <- read_csv_if_exists(candidate_path) %>%
      mutate(
        gene = as.character(gene),
        primary_evidence_count = suppressWarnings(as.numeric(primary_evidence_count)),
        support_level = as.character(support_level)
      )
  }
  module_annotation <- do.call(rbind, lapply(cor_df$module_color, function(mod) {
    genes <- sort(unique(module_genes$gene[module_genes$module == mod]))
    cand <- candidates[candidates$gene %in% genes, , drop = FALSE]
    if (nrow(cand) > 0) {
      cand <- cand[order(-cand$primary_evidence_count, cand$gene), , drop = FALSE]
      reps <- paste(head(cand$gene, 3), collapse = ", ")
    } else {
      reps <- paste(head(genes, 3), collapse = ", ")
    }
    data.frame(module_color = mod, n_module_genes = length(genes), representative_genes = reps, stringsAsFactors = FALSE)
  }))
}

cor_df <- cor_df %>%
  left_join(module_annotation, by = "module_color") %>%
  mutate(
    n_module_genes = ifelse(is.na(n_module_genes), NA_integer_, n_module_genes),
    readable_module_label = ifelse(
      nzchar(representative_genes),
      paste0("WGCNA ", module_color, " module\n", n_module_genes, " genes; e.g. ", representative_genes),
      paste0("WGCNA ", module_color, " module")
    )
  )

cor_df$readable_module_label <- factor(cor_df$readable_module_label, levels = rev(cor_df$readable_module_label))

source_path <- file.path(tables_dir, "GSE117261_WGCNA_module_trait_heatmap_redraw_source.csv")
safe_write_csv(cor_df, source_path)

p <- ggplot(cor_df, aes(x = trait, y = readable_module_label, fill = cor)) +
  geom_tile(color = "white", linewidth = 0.6, width = 0.84, height = 0.9) +
  geom_text(aes(label = display_label), size = 3.0, lineheight = 0.92, color = "#1F2937") +
  scale_fill_gradient2(
    low = "#2166AC",
    mid = "#F7F7F7",
    high = "#B2182B",
    midpoint = 0,
    limits = c(-0.7, 0.7),
    name = "Pearson r"
  ) +
  labs(
    title = "WGCNA module-trait correlation in GSE117261",
    subtitle = "Color words are WGCNA module identifiers, not biological color meanings.\nLabels add module size and representative candidate genes where available.",
    x = "Disease status (PAH vs Control)",
    y = "Co-expression module"
  ) +
  theme_minimal(base_size = 10) +
  theme(
    panel.grid = element_blank(),
    axis.text.x = element_text(size = 9, face = "bold"),
    axis.text.y = element_text(size = 7.4, lineheight = 0.95),
    plot.title = element_text(face = "bold", size = 13),
    plot.subtitle = element_text(size = 9, color = "grey35", lineheight = 1.15),
    legend.position = "right",
    legend.title = element_text(face = "bold")
  )

pdf_path <- file.path(figures_dir, "GSE117261_WGCNA_module_trait_heatmap.pdf")
png_path <- file.path(figures_dir, "GSE117261_WGCNA_module_trait_heatmap.png")
ggsave(pdf_path, p, width = 8.4, height = 9.4, units = "in", device = cairo_pdf)
ggsave(png_path, p, width = 8.4, height = 9.4, units = "in", dpi = 320, bg = "white")

summary <- data.frame(
  source_table = normalizePath(infile, winslash = "/", mustWork = FALSE),
  redrawn_pdf = normalizePath(pdf_path, winslash = "/", mustWork = FALSE),
  redrawn_png = normalizePath(png_path, winslash = "/", mustWork = FALSE),
  n_modules = nrow(cor_df),
  strongest_positive_module = as.character(cor_df$module[which.max(cor_df$cor)]),
  strongest_positive_cor = max(cor_df$cor, na.rm = TRUE),
  strongest_positive_p = cor_df$p_value[which.max(cor_df$cor)],
  strongest_negative_module = as.character(cor_df$module[which.min(cor_df$cor)]),
  strongest_negative_cor = min(cor_df$cor, na.rm = TRUE),
  strongest_negative_p = cor_df$p_value[which.min(cor_df$cor)],
  stringsAsFactors = FALSE
)
safe_write_csv(summary, file.path(tables_dir, "GSE117261_WGCNA_module_trait_heatmap_redraw_summary.csv"))

log_step("WGCNA module-trait heatmap redrawn.")
log_step("Modules plotted: ", nrow(cor_df))
log_step("PDF: ", pdf_path)
log_step("PNG: ", png_path)

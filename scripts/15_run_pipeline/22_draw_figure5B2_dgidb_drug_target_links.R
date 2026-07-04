source(file.path("scripts", "00_setup", "utils_io.R"))

config <- read_config()
figures_dir <- path_from_config(config, "figures")
results_dir <- normalizePath(file.path(figures_dir, ".."), winslash = "/", mustWork = FALSE)
logs_dir <- path_from_config(config, "logs")
ensure_dir(logs_dir)

log_file <- file.path(logs_dir, "draw_figure5B2_dgidb_drug_target_links_log.txt")
if (file.exists(log_file)) file.remove(log_file)
log_step <- function(...) log_message(paste(..., collapse = ""), log_file)

required_packages <- c("ggplot2", "dplyr")
missing_packages <- required_packages[!vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_packages) > 0) {
  stop("Missing required package(s): ", paste(missing_packages, collapse = ", "), call. = FALSE)
}

library(ggplot2)
library(dplyr)

panel_dir <- file.path(results_dir, "publication_panels", "Figure5")
source_dir <- file.path(results_dir, "publication_panels", "source_data")
caption_dir <- file.path(results_dir, "publication_panels", "captions")
ensure_dir(panel_dir)
ensure_dir(source_dir)
ensure_dir(caption_dir)

links_path <- file.path(results_dir, "tables", "DGIdb_drug_gene_interactions_Tier1.csv")
evidence_path <- file.path(results_dir, "final_results", "tables", "final_target_evidence_matrix.csv")
if (!file.exists(links_path)) stop("Missing DGIdb interaction table: ", links_path, call. = FALSE)
if (!file.exists(evidence_path)) stop("Missing final target evidence matrix: ", evidence_path, call. = FALSE)

links <- read.csv(links_path, stringsAsFactors = FALSE, check.names = FALSE)
evidence <- read.csv(evidence_path, stringsAsFactors = FALSE, check.names = FALSE)

numish <- function(x) suppressWarnings(as.numeric(as.character(x)))
wrap_label <- function(x, width = 28) {
  vapply(as.character(x), function(one) {
    one <- gsub("\\s+", " ", trimws(one))
    paste(strwrap(one, width = width), collapse = "\n")
  }, character(1), USE.NAMES = FALSE)
}

target_order <- evidence %>%
  mutate(
    final_rank_num = numish(final_rank),
    final_rank_num = ifelse(is.na(final_rank_num), 1000 + row_number(), final_rank_num)
  ) %>%
  arrange(final_rank_num) %>%
  pull(gene)

links_clean <- links %>%
  filter(gene %in% target_order, nzchar(trimws(drug_name))) %>%
  mutate(
    interaction_score = numish(interaction_score),
    interaction_score = ifelse(is.na(interaction_score), 0, interaction_score),
    interaction_type_display = ifelse(nzchar(trimws(interaction_type)), interaction_type, "not specified"),
    source_database = ifelse(nzchar(trimws(source_database)), source_database, "not specified"),
    gene = factor(gene, levels = target_order)
  ) %>%
  arrange(gene, desc(interaction_score), drug_name)

write.csv(
  links_clean,
  file.path(source_dir, "Figure5_B2_DGIdb_drug_target_links_full_source_data.csv"),
  row.names = FALSE,
  quote = TRUE
)

top_links <- links_clean %>%
  group_by(gene) %>%
  slice_head(n = 5) %>%
  ungroup() %>%
  mutate(
    drug_label = wrap_label(drug_name, width = 30),
    target_drug_key = paste(as.character(gene), drug_name, sep = "___")
  )

top_links$target_drug_key <- factor(top_links$target_drug_key, levels = rev(top_links$target_drug_key))
drug_axis_labels <- setNames(top_links$drug_label, top_links$target_drug_key)

write.csv(
  top_links,
  file.path(source_dir, "Figure5_B2_DGIdb_drug_target_links_plotted_source_data.csv"),
  row.names = FALSE,
  quote = TRUE
)

palette_type <- c(
  "inhibitor" = "#2E6FAF",
  "agonist" = "#B97A1B",
  "not specified" = "#6D7583"
)

p <- ggplot(top_links, aes(x = interaction_score, y = target_drug_key, color = interaction_type_display)) +
  geom_segment(aes(x = 0, xend = interaction_score, yend = target_drug_key), linewidth = 0.45, color = "#D7DEE8") +
  geom_point(size = 2.8) +
  facet_wrap(~ gene, scales = "free_y", ncol = 2) +
  scale_y_discrete(labels = drug_axis_labels) +
  scale_color_manual(values = palette_type, name = "DGIdb interaction type") +
  scale_x_continuous(expand = expansion(mult = c(0, 0.08))) +
  labs(
    title = "Representative DGIdb drug-target links",
    subtitle = "Top five DGIdb records per target by interaction score; full 79-record table is retained as source data",
    x = "DGIdb interaction score",
    y = NULL
  ) +
  theme_minimal(base_size = 10) +
  theme(
    plot.title = element_text(face = "bold", size = 14, color = "#172033"),
    plot.subtitle = element_text(size = 9.2, color = "#56657A"),
    strip.text = element_text(face = "bold", color = "#172033"),
    panel.grid.major.y = element_blank(),
    panel.grid.minor = element_blank(),
    axis.text.y = element_text(size = 7.3, color = "#172033"),
    legend.position = "bottom",
    legend.title = element_text(face = "bold")
  )

ggsave(file.path(panel_dir, "Figure5_B2_DGIdb_drug_target_links.pdf"), p, width = 9.2, height = 10.6, device = cairo_pdf)
ggsave(file.path(panel_dir, "Figure5_B2_DGIdb_drug_target_links.png"), p, width = 9.2, height = 10.6, dpi = 320)

writeLines(
  c(
    "Figure 5B2. Representative DGIdb drug-target links for prioritized PAH niche targets.",
    "The plot displays up to five DGIdb records per target ranked by interaction score, while the complete 79-record DGIdb table is retained as source data.",
    "Drug-gene interactions are computational drug-repurposing annotations only and should not be interpreted as efficacy or therapeutic validation."
  ),
  con = file.path(caption_dir, "Figure5_B2_DGIdb_drug_target_links_caption.txt")
)

log_step("DGIdb drug-target link panel generated. Full links: ", nrow(links_clean), "; plotted links: ", nrow(top_links))

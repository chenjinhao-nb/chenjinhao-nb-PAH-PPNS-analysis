source(file.path("scripts", "00_setup", "utils_io.R"))

config <- read_config()
figures_dir <- path_from_config(config, "figures")
results_dir <- normalizePath(file.path(figures_dir, ".."), winslash = "/", mustWork = FALSE)
logs_dir <- path_from_config(config, "logs")
ensure_dir(logs_dir)

log_file <- file.path(logs_dir, "redraw_figure5B_5E_druggability_classes_log.txt")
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

evidence_path <- file.path(results_dir, "final_results", "tables", "final_target_evidence_matrix.csv")
drug_path <- file.path(results_dir, "tables", "DGIdb_druggability_summary_Tier1.csv")
if (!file.exists(evidence_path)) stop("Missing final target evidence matrix: ", evidence_path, call. = FALSE)
if (!file.exists(drug_path)) stop("Missing DGIdb druggability summary: ", drug_path, call. = FALSE)

evidence <- read.csv(evidence_path, stringsAsFactors = FALSE, check.names = FALSE)
drug <- read.csv(drug_path, stringsAsFactors = FALSE, check.names = FALSE)

boolish <- function(x) {
  if (is.logical(x)) return(x)
  x <- toupper(trimws(as.character(x)))
  x %in% c("TRUE", "T", "1", "YES", "Y")
}

numish <- function(x) {
  suppressWarnings(as.numeric(as.character(x)))
}

target_class <- function(x) {
  dplyr::case_when(
    x == "top_candidate" ~ "Top priority",
    x == "medium_candidate" ~ "High priority",
    TRUE ~ "Supportive/contextual"
  )
}

priority_order <- evidence %>%
  mutate(
    rank_num = numish(final_rank),
    rank_num = ifelse(is.na(rank_num), 1000 + row_number(), rank_num),
    target_class = target_class(overall_evidence_grade)
  ) %>%
  arrange(rank_num) %>%
  select(gene, rank_num, target_class, final_priority_level, overall_evidence_grade)

drug_panel <- priority_order %>%
  left_join(drug, by = "gene") %>%
  mutate(
    n_drug_interactions = ifelse(is.na(numish(n_drug_interactions)), 0, numish(n_drug_interactions)),
    n_unique_drugs = ifelse(is.na(numish(n_unique_drugs)), 0, numish(n_unique_drugs)),
    drug_interaction_found = ifelse(is.na(drug_interaction_found), n_drug_interactions > 0, boolish(drug_interaction_found)),
    query_backend = ifelse(is.na(query_backend) | query_backend == "", "manual_template", query_backend),
    query_status = ifelse(is.na(query_status) | query_status == "", "no_known_interaction_or_manual_template", query_status),
    druggability_label = ifelse(
      n_drug_interactions > 0,
      "Known DGIdb interaction",
      "No known DGIdb interaction"
    ),
    value_label = ifelse(n_drug_interactions > 0, as.character(n_drug_interactions), "0: no known"),
    label_x = ifelse(n_drug_interactions > 0, n_drug_interactions, 0.65),
    gene = factor(gene, levels = rev(priority_order$gene))
  )

write.csv(
  drug_panel,
  file.path(source_dir, "Figure5_B_druggability_source_data.csv"),
  row.names = FALSE,
  quote = TRUE
)

palette_drug <- c(
  "Known DGIdb interaction" = "#2E6FAF",
  "No known DGIdb interaction" = "#C7CED8"
)

p_drug <- ggplot(drug_panel, aes(x = n_drug_interactions, y = gene, fill = druggability_label)) +
  geom_col(width = 0.68, color = "white", linewidth = 0.25) +
  geom_point(
    data = drug_panel[drug_panel$n_drug_interactions == 0, , drop = FALSE],
    aes(x = 0.25, y = gene),
    inherit.aes = FALSE,
    shape = 21,
    size = 3.4,
    stroke = 0.7,
    fill = "#C7CED8",
    color = "#6D7583"
  ) +
  geom_text(
    aes(x = label_x, label = value_label),
    hjust = ifelse(drug_panel$n_drug_interactions > 0, -0.1, -0.05),
    size = 3.3,
    color = "#172033"
  ) +
  scale_fill_manual(values = palette_drug, name = "DGIdb annotation") +
  scale_x_continuous(expand = expansion(mult = c(0, 0.12))) +
  labs(
    title = "DGIdb druggability annotation",
    subtitle = "Zero means no known DGIdb interaction was returned for that gene, not failed target prioritization",
    x = "DGIdb interaction count",
    y = NULL
  ) +
  theme_minimal(base_size = 11) +
  theme(
    plot.title = element_text(face = "bold", size = 14, color = "#172033"),
    plot.subtitle = element_text(size = 9.5, color = "#56657A"),
    panel.grid.major.y = element_blank(),
    panel.grid.minor = element_blank(),
    legend.position = "bottom",
    legend.title = element_text(face = "bold"),
    axis.text.y = element_text(color = "#172033"),
    axis.title.x = element_text(color = "#172033")
  )

ggsave(file.path(panel_dir, "Figure5_B_druggability.pdf"), p_drug, width = 7.4, height = 4.7, device = cairo_pdf)
ggsave(file.path(panel_dir, "Figure5_B_druggability.png"), p_drug, width = 7.4, height = 4.7, dpi = 320)

writeLines(
  c(
    "Figure 5B. DGIdb GraphQL API-derived druggability annotation for prioritized targets.",
    "Bars show the number of DGIdb drug-gene interaction records returned for each gene.",
    "A value of zero indicates no known DGIdb interaction in the current API/manual-template result, not loss of upstream target evidence.",
    "Drug-gene annotations are computational repurposing hypotheses only and do not imply efficacy."
  ),
  con = file.path(caption_dir, "Figure5_B_druggability_caption.txt")
)

evidence_panel <- priority_order %>%
  left_join(evidence, by = c("gene", "final_priority_level", "overall_evidence_grade")) %>%
  mutate(
    target_class = factor(target_class, levels = c("Top priority", "High priority", "Supportive/contextual")),
    validation_support_num = ifelse(is.na(numish(validation_support)), 0, numish(validation_support)),
    evidence_count = rowSums(data.frame(
      PPNS = boolish(PPNS_signature_member),
      Bulk_DEG = boolish(bulk_DEG_support),
      WGCNA = boolish(WGCNA_support),
      Validation = validation_support_num > 0,
      scRNA_source = nzchar(trimws(scRNA_cell_source)) | nzchar(trimws(best_celltype)),
      PPI = nzchar(trimws(PPI_hub_support)) & !grepl("isolated_or_unmapped", PPI_hub_support, ignore.case = TRUE),
      DGIdb = nzchar(trimws(DGIdb_druggability_support)) & !grepl("unknown_or_no", DGIdb_druggability_support, ignore.case = TRUE),
      Virtual = boolish(virtual_perturbation_success),
      Strict_KO = grepl("robust_virtual_prediction", strict_virtual_KO_robustness_level, ignore.case = TRUE),
      Trajectory = boolish(trajectory_support),
      Communication = boolish(communication_support)
    ), na.rm = TRUE),
    class_label = as.character(target_class),
    rank_label = ifelse(is.na(numish(final_rank)), "unranked", paste0("#", as.integer(numish(final_rank)))),
    gene = factor(gene, levels = rev(priority_order$gene))
  )

write.csv(
  evidence_panel,
  file.path(source_dir, "Figure5_E_target_classes_source_data.csv"),
  row.names = FALSE,
  quote = TRUE
)

palette_class <- c(
  "Top priority" = "#2E6FAF",
  "High priority" = "#B97A1B",
  "Supportive/contextual" = "#6D7583"
)

p_class <- ggplot(evidence_panel, aes(x = evidence_count, y = gene, fill = target_class)) +
  geom_col(width = 0.68, color = "white", linewidth = 0.25) +
  geom_text(aes(label = paste0(evidence_count, " blocks")), hjust = -0.08, size = 3.2, color = "#172033") +
  geom_text(aes(x = 0.08, label = rank_label), hjust = 0, size = 3.0, color = "white", fontface = "bold") +
  scale_fill_manual(values = palette_class, name = "Target class") +
  scale_x_continuous(limits = c(0, max(evidence_panel$evidence_count, na.rm = TRUE) + 1.6), breaks = 0:11) +
  labs(
    title = "Target class evidence summary",
    subtitle = "Classes are frozen from the final evidence matrix; bar length counts supported computational evidence blocks",
    x = "Supported evidence blocks",
    y = NULL
  ) +
  theme_minimal(base_size = 11) +
  theme(
    plot.title = element_text(face = "bold", size = 14, color = "#172033"),
    plot.subtitle = element_text(size = 9.5, color = "#56657A"),
    panel.grid.major.y = element_blank(),
    panel.grid.minor = element_blank(),
    legend.position = "bottom",
    legend.title = element_text(face = "bold"),
    axis.text.y = element_text(color = "#172033"),
    axis.title.x = element_text(color = "#172033")
  )

ggsave(file.path(panel_dir, "Figure5_E_target_classes.pdf"), p_class, width = 7.4, height = 4.7, device = cairo_pdf)
ggsave(file.path(panel_dir, "Figure5_E_target_classes.png"), p_class, width = 7.4, height = 4.7, dpi = 320)

writeLines(
  c(
    "Figure 5E. Graphical target-class evidence summary from the frozen final target evidence matrix.",
    "Bars show the number of supported computational evidence blocks for each target, colored by final manuscript target class.",
    "Top, high-priority and supportive/contextual classes are descriptive prioritization strata, not experimental validation."
  ),
  con = file.path(caption_dir, "Figure5_E_target_classes_caption.txt")
)

log_step("Redrawn Figure5B and Figure5E with clarified DGIdb zero handling and non-text target class visualization.")

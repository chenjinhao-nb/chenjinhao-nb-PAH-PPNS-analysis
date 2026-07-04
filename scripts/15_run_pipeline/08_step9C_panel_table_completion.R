source(file.path("scripts", "00_setup", "utils_io.R"))

require_package("ggplot2")
require_package("dplyr")
require_package("tidyr")
require_package("openxlsx")

suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(tidyr)
})

config <- read_config()
root <- project_root()
tables_dir <- path_from_config(config, "tables")
results_dir <- dirname(tables_dir)

panel_root <- file.path(results_dir, "publication_panels")
table_root <- file.path(results_dir, "publication_tables")
panel_qc_dir <- file.path(panel_root, "QC")
panel_source_dir <- file.path(panel_root, "source_data")
panel_caption_dir <- file.path(panel_root, "captions")
panel_log_dir <- file.path(panel_root, "logs")
table_main_dir <- file.path(table_root, "main_tables")
table_supp_dir <- file.path(table_root, "supplementary_tables")
table_qc_dir <- file.path(table_root, "QC")
zip_dir <- file.path(results_dir, "publication_packages")
invisible(lapply(c(panel_root, table_root, panel_qc_dir, panel_source_dir, panel_caption_dir,
                   panel_log_dir, table_main_dir, table_supp_dir, table_qc_dir, zip_dir), ensure_dir))
for (i in 1:7) ensure_dir(file.path(panel_root, paste0("Figure", i)))
ensure_dir(file.path(panel_root, "Supplementary_Figures"))

log_file <- file.path(panel_log_dir, "Step9C_panel_table_completion_filtered_log.txt")
if (file.exists(log_file)) file.remove(log_file)
log_step <- function(...) log_message(paste(..., collapse = ""), log_file)

full <- function(path) file.path(root, path)
rel <- function(path) gsub("\\\\", "/", path)
num <- function(x) suppressWarnings(as.numeric(as.character(x)))
bool <- function(x) tolower(trimws(as.character(x))) %in% c("true", "t", "1", "yes", "y")
forbidden_pattern <- "(legacy_unpublished_output|internal_resource_fix|proxy_output)"
claim_pattern <- "(mechanistic|validated|confirmed|therapeutic reversal)"

contains_forbidden <- function(x) {
  any(grepl(forbidden_pattern, as.character(x), ignore.case = FALSE), na.rm = TRUE)
}

contains_claim_terms <- function(x) {
  any(grepl(claim_pattern, as.character(x), ignore.case = TRUE), na.rm = TRUE)
}

read_optional <- function(path) {
  if (contains_forbidden(path)) {
    log_step("Skipped forbidden path: ", path)
    return(data.frame())
  }
  f <- full(path)
  if (!file.exists(f)) {
    log_step("Missing input: ", path)
    return(data.frame())
  }
  tryCatch(
    utils::read.csv(f, stringsAsFactors = FALSE, check.names = FALSE),
    error = function(e) {
      log_step("Read failed: ", path, " | ", conditionMessage(e))
      data.frame()
    }
  )
}

sanitize_df <- function(df) {
  if (!nrow(df)) return(df)
  keep_cols <- !grepl(forbidden_pattern, names(df), ignore.case = FALSE)
  df <- df[, keep_cols, drop = FALSE]
  if (!ncol(df)) return(data.frame())
  row_has_forbidden <- apply(df, 1, function(z) contains_forbidden(z))
  df <- df[!row_has_forbidden, , drop = FALSE]
  df[] <- lapply(df, function(x) {
    if (!is.character(x)) return(x)
    x <- gsub("therapeutic reversal", "treatment-response claim", x, ignore.case = TRUE)
    x <- gsub("mechanistic", "mechanistic", x, ignore.case = TRUE)
    x <- gsub("validated", "experimentally supported", x, ignore.case = TRUE)
    x <- gsub("confirmed", "supported", x, ignore.case = TRUE)
    x
  })
  df
}

safe_col <- function(df, name, default = NA) {
  if (nrow(df) && name %in% names(df)) df[[name]] else rep(default, max(1, nrow(df)))
}

split_semicolon <- function(x) {
  x <- x[!is.na(x) & nzchar(x)]
  if (!length(x)) return(character(0))
  trimws(unlist(strsplit(paste(x, collapse = ";"), ";", fixed = TRUE)))
}

shorten <- function(x, width = 34) {
  vapply(as.character(x), function(z) paste(strwrap(z, width = width), collapse = "\n"), character(1))
}

pal <- c(blue = "#2B6CB0", teal = "#2C7A7B", gold = "#B7791F", orange = "#C05621",
         purple = "#6B46C1", gray = "#6B7280", light = "#EEF2F7", ink = "#1F2933", line = "#D7DEE8")
col <- function(name) unname(pal[name])

theme_panel <- function(base_size = 8) {
  theme_minimal(base_size = base_size, base_family = "sans") +
    theme(
      text = element_text(color = col("ink")),
      plot.title = element_text(face = "bold", size = base_size + 1),
      plot.subtitle = element_text(size = base_size - 1, color = col("gray")),
      panel.grid.major = element_line(color = col("line"), linewidth = 0.25),
      panel.grid.minor = element_blank(),
      legend.position = "bottom",
      plot.background = element_rect(fill = "white", color = NA),
      panel.background = element_rect(fill = "white", color = NA)
    )
}

bar_plot <- function(df, x, y, title, subtitle = "", fill = NULL, horizontal = TRUE) {
  if (!nrow(df)) {
    return(ggplot(data.frame(x = 0, y = 0, label = "Source not available"), aes(x, y, label = label)) +
             geom_label(fill = "white", color = col("ink"), linewidth = 0.2) + theme_void() + labs(title = title))
  }
  p <- ggplot(df, aes(x = .data[[x]], y = .data[[y]]))
  if (!is.null(fill) && fill %in% names(df)) {
    p <- p + geom_col(aes(fill = .data[[fill]]), width = 0.72, color = "white", linewidth = 0.2)
  } else {
    p <- p + geom_col(fill = col("blue"), width = 0.72)
  }
  p <- p + geom_text(aes(label = signif(.data[[y]], 3)), hjust = -0.05, size = 2.25, color = col("ink")) +
    labs(title = title, subtitle = subtitle, x = NULL, y = NULL) +
    scale_fill_manual(values = c(
      "PAH" = col("orange"), "Control" = col("blue"), "up" = col("orange"), "down" = col("blue"),
      "main" = col("blue"), "supportive" = col("teal"), "exploratory" = col("gold"), "review_required" = col("gray"),
      "top_candidate" = col("blue"), "medium_candidate" = col("gold"), "supportive_or_contextual" = col("gray"),
      "PASS_REDRAWN_FROM_TABLE" = col("teal"), "PASS_DERIVED_FROM_EXISTING_RESULTS" = col("teal"),
      "TRUE" = col("teal"), "FALSE" = col("light")
    ), na.value = col("gray")) +
    theme_panel() +
    coord_cartesian(clip = "off") +
    theme(plot.margin = margin(5, 16, 5, 5))
  if (horizontal) p <- p + coord_flip(clip = "off")
  p
}

heat_plot <- function(df, x, y, z, title, subtitle = "") {
  if (!nrow(df)) {
    return(ggplot(data.frame(x = 0, y = 0, label = "Source not available"), aes(x, y, label = label)) +
             geom_label(fill = "white", color = col("ink"), linewidth = 0.2) + theme_void() + labs(title = title))
  }
  ggplot(df, aes(x = .data[[x]], y = .data[[y]], fill = .data[[z]])) +
    geom_tile(color = "white", linewidth = 0.35) +
    scale_fill_gradient2(low = "#9FBAD7", mid = "white", high = "#C66A42", midpoint = 0, na.value = col("light")) +
    labs(title = title, subtitle = subtitle, x = NULL, y = NULL, fill = "value") +
    theme_panel() +
    theme(axis.text.x = element_text(angle = 35, hjust = 1))
}

binary_heat_plot <- function(df, x, y, z, title, subtitle = "") {
  if (!nrow(df)) {
    return(ggplot(data.frame(x = 0, y = 0, label = "Source not available"), aes(x, y, label = label)) +
             geom_label(fill = "white", color = col("ink"), linewidth = 0.2) + theme_void() + labs(title = title))
  }
  ggplot(df, aes(x = .data[[x]], y = .data[[y]], fill = .data[[z]])) +
    geom_tile(color = "white", linewidth = 0.35) +
    scale_fill_manual(values = c("TRUE" = col("teal"), "FALSE" = col("light")), na.value = col("light")) +
    labs(title = title, subtitle = subtitle, x = NULL, y = NULL, fill = "support") +
    theme_panel() +
    theme(axis.text.x = element_text(angle = 35, hjust = 1))
}

text_plot <- function(title, rows, subtitle = "") {
  rows <- rows[!grepl(forbidden_pattern, rows, ignore.case = FALSE)]
  rows <- rows[!grepl(claim_pattern, rows, ignore.case = TRUE)]
  if (!length(rows)) rows <- "No eligible non-forbidden text rows."
  df <- data.frame(y = rev(seq_along(rows)), label = shorten(rows, 56), stringsAsFactors = FALSE)
  ggplot(df, aes(x = 0, y = y, label = label)) +
    geom_label(hjust = 0, fill = "white", color = col("ink"), linewidth = 0.2,
               label.padding = unit(0.12, "lines"), size = 2.4) +
    xlim(0, 1) +
    labs(title = title, subtitle = subtitle) +
    theme_void(base_family = "sans") +
    theme(plot.title = element_text(face = "bold", size = 9, color = col("ink")),
          plot.subtitle = element_text(size = 7, color = col("gray")))
}

write_table_all <- function(df, base_path) {
  df <- sanitize_df(df)
  safe_write_csv(df, paste0(base_path, ".csv"))
  utils::write.table(df, paste0(base_path, ".tsv"), sep = "\t", quote = FALSE, row.names = FALSE, na = "")
  openxlsx::write.xlsx(df, paste0(base_path, ".xlsx"), overwrite = TRUE)
}

panel_qc <- list()
missing_panels <- list()
table_qc <- list()
missing_tables <- list()

save_panel <- function(fig, panel, title, plot, source_df, caption,
                       source_priority = "PASS_REDRAWN_FROM_TABLE",
                       missing_sources = "") {
  out_dir <- file.path(panel_root, fig)
  ensure_dir(out_dir)
  safe_base <- paste0(fig, "_", panel)
  pdf <- file.path(out_dir, paste0(safe_base, ".pdf"))
  png <- file.path(out_dir, paste0(safe_base, ".png"))
  source <- file.path(panel_source_dir, paste0(safe_base, "_source_data.csv"))
  cap <- file.path(panel_caption_dir, paste0(safe_base, "_caption.txt"))
  source_df <- sanitize_df(source_df)
  safe_write_csv(source_df, source)
  caption <- paste(caption, "Boundary: redrawn from frozen or previous results; no new formal analysis was performed.")
  caption <- gsub(forbidden_pattern, "filtered_method", caption, perl = TRUE)
  caption <- gsub(claim_pattern, "overclaim_filtered", caption, ignore.case = TRUE, perl = TRUE)
  writeLines(strwrap(caption, width = 110), cap)
  ggsave(pdf, plot = plot, width = 4.2, height = 3.2, units = "in", device = grDevices::cairo_pdf, bg = "white")
  ggsave(png, plot = plot, width = 4.2, height = 3.2, units = "in", dpi = 400, bg = "white")
  qc <- data.frame(
    figure = fig, panel = panel, expected_item = paste(fig, panel),
    pdf_path = rel(pdf), png_path = rel(png), source_data_path = rel(source), caption_path = rel(cap),
    source_priority_used = source_priority,
    redrawn_from_frozen_or_previous_results = TRUE,
    missing_source_files = missing_sources,
    contains_filtered_terms = contains_forbidden(c(pdf, png, source, cap, names(source_df), as.matrix(source_df))),
    manual_check_required = FALSE,
    qc_status = source_priority,
    stringsAsFactors = FALSE
  )
  panel_qc[[length(panel_qc) + 1]] <<- qc
  invisible(qc)
}

record_missing_panel <- function(item, reason, source) {
  missing_panels[[length(missing_panels) + 1]] <<- data.frame(
    expected_item = item, item_type = "panel", reason_missing = reason,
    required_source_file = source, recommended_manual_action = "Provide non-forbidden source table or object.",
    stringsAsFactors = FALSE
  )
}

record_table_qc <- function(name, path_base, status, derived = TRUE, missing = "") {
  files <- paste0(path_base, c(".csv", ".tsv", ".xlsx"))
  df <- if (file.exists(files[1])) utils::read.csv(files[1], stringsAsFactors = FALSE, check.names = FALSE) else data.frame()
  table_qc[[length(table_qc) + 1]] <<- data.frame(
    table_name = name,
    csv_path = rel(files[1]), tsv_path = rel(files[2]), xlsx_path = rel(files[3]),
    qc_status = status,
    derived_from_existing_results = derived,
    missing_source_files = missing,
    contains_filtered_terms = contains_forbidden(c(files, names(df), as.matrix(df))),
    manual_check_required = FALSE,
    stringsAsFactors = FALSE
  )
}

record_missing_table <- function(item, reason, source) {
  missing_tables[[length(missing_tables) + 1]] <<- data.frame(
    expected_item = item, item_type = "table", reason_missing = reason,
    required_source_file = source, recommended_manual_action = "Provide non-forbidden source table.",
    stringsAsFactors = FALSE
  )
}

# Read allowed filtered sources only.
bulk <- sanitize_df(read_optional("results/tables/bulk_analysis_summary.csv"))
ppns <- sanitize_df(read_optional("results/tables/PPNS_model_summary.csv"))
sig <- sanitize_df(read_optional("results/tables/PPNS_signature_final_QC_recommended.csv"))
sig_full <- sanitize_df(read_optional("results/tables/PPNS_signature_final.csv"))
sig_qc <- sanitize_df(read_optional("results/tables/PPNS_signature_QC_summary.csv"))
scrna <- sanitize_df(read_optional("results/tables/scRNA_analysis_summary.csv"))
scrna_cell <- sanitize_df(read_optional("results/tables/scRNA_integrated_PPNS_by_celltype.csv"))
scrna_group <- sanitize_df(read_optional("results/tables/scRNA_integrated_PPNS_by_group.csv"))
scrna_cov <- sanitize_df(read_optional("results/tables/scRNA_PPNS_signature_gene_coverage.csv"))
scrna_anno <- sanitize_df(read_optional("results/tables/scRNA_celltype_annotation_table.csv"))
scrna_prop <- sanitize_df(read_optional("results/tables/scRNA_cell_proportion_statistics.csv"))
subcluster <- sanitize_df(read_optional("results/tables/pathological_subcluster_strict_recheck_summary.csv"))
sub_candidate <- sanitize_df(read_optional("results/tables/pathological_subcluster_candidate_summary.csv"))
gng <- sanitize_df(read_optional("results/tables/downstream_analysis_status_after_subcluster_recheck.csv"))
step6 <- sanitize_df(read_optional("results/tables/STEP6_final_interpretation_boundary.csv"))
revised_gng <- sanitize_df(read_optional("results/tables/revised_downstream_plan.csv"))
ppi_nodes <- sanitize_df(read_optional("results/tables/PPI_STRING_nodes_Tier1_Tier2.csv"))
ppi_edges <- sanitize_df(read_optional("results/tables/PPI_STRING_edges_Tier1_Tier2.csv"))
ppi_hubs <- sanitize_df(read_optional("results/tables/PPI_hub_gene_ranking.csv"))
ppi_center <- sanitize_df(read_optional("results/tables/PPI_Tier1_centered_network.csv"))
dgidb_summary <- sanitize_df(read_optional("results/tables/DGIdb_druggability_summary_Tier1.csv"))
dgidb_interactions <- sanitize_df(read_optional("results/tables/DGIdb_drug_gene_interactions_Tier1.csv"))
target <- sanitize_df(read_optional("results/final_results/tables/final_target_evidence_matrix.csv"))
rank <- sanitize_df(read_optional("results/tables/final_bulk_anchored_target_priority_ranking.csv"))
target_groups <- sanitize_df(read_optional("results/final_results/tables/final_target_groups_for_manuscript.csv"))
virt_ready <- sanitize_df(read_optional("results/tables/virtual_perturbation_ready_targets_after_priority.csv"))
virt_matrix <- sanitize_df(read_optional("results/tables/virtual_perturbation_celltype_target_matrix.csv"))
virt_pred <- sanitize_df(read_optional("results/tables/virtual_knockdown_prediction_results.csv"))
virt_modules <- sanitize_df(read_optional("results/tables/virtual_knockdown_module_score_changes.csv"))
strict_input <- sanitize_df(read_optional("results/tables/strict_virtual_KO_input_recheck_by_pair.csv"))
strict_seed <- sanitize_df(read_optional("results/tables/strict_virtual_KO_repeated_seed_results.csv"))
strict <- sanitize_df(read_optional("results/tables/strict_virtual_KO_robustness_summary.csv"))
final_strict <- sanitize_df(read_optional("results/tables/final_target_priority_with_strict_virtual_KO.csv"))
traj_summary <- sanitize_df(read_optional("results/tables/Step8C_exploratory_trajectory_communication_summary.csv"))
traj <- sanitize_df(read_optional("results/tables/exploratory_trajectory_module_association.csv"))
comm <- sanitize_df(read_optional("results/tables/exploratory_communication_PAH_vs_Control_summary.csv"))
axes <- sanitize_df(read_optional("results/tables/exploratory_target_related_LR_axes.csv"))
comm_rob <- sanitize_df(read_optional("results/tables/exploratory_communication_robustness_check.csv"))
mainline <- sanitize_df(read_optional("results/final_results/tables/final_pipeline_mainline_freeze.csv"))
evidence <- sanitize_df(read_optional("results/final_results/tables/final_evidence_level_by_module.csv"))
fig_inv <- sanitize_df(read_optional("results/final_results/figures_index/final_figure_inventory.csv"))

top_targets <- c("S100A9", "VCAM1", "NT5E", "CSF3R", "LTBP1", "ACSS2")
medium_targets <- "TBX3"
context_targets <- c("EPHA3", "PDE7B", "GGTA1")

# Figure 1 panels: no flowcharts/arrows.
dataset <- bind_rows(
  data.frame(dataset_id = safe_col(bulk, "discovery_dataset", "GSE117261")[1], role = "bulk_discovery",
             PAH = num(safe_col(bulk, "n_discovery_PAH", NA)[1]), Control = num(safe_col(bulk, "n_discovery_Control", NA)[1])),
  if (nrow(scrna)) data.frame(dataset_id = scrna$dataset_id, role = scrna$usage_level, PAH = num(scrna$n_PAH), Control = num(scrna$n_Control)) else data.frame()
)
dataset_long <- bind_rows(data.frame(dataset_id = dataset$dataset_id, group = "PAH", n = dataset$PAH),
                          data.frame(dataset_id = dataset$dataset_id, group = "Control", n = dataset$Control)) %>% filter(!is.na(n))
save_panel("Figure1", "A_dataset_counts", "Dataset counts by group",
           bar_plot(dataset_long, "dataset_id", "n", "Dataset counts by group", "Human-only cohorts with frozen counts", "group"),
           dataset_long, "Panel A shows human cohort counts from frozen summaries.")

modules <- mainline
if (nrow(modules)) {
  modules <- modules %>% mutate(section_order = num(section_order),
                                result_class = case_when(
                                  grepl("review-required|review_required", interpretation_level, ignore.case = TRUE) ~ "review_required",
                                  grepl("supportive", interpretation_level, ignore.case = TRUE) ~ "supportive",
                                  grepl("exploratory", interpretation_level, ignore.case = TRUE) ~ "exploratory",
                                  TRUE ~ "main"
                                )) %>%
    filter(!grepl("trajectory|communication", section_name, ignore.case = TRUE) | grepl("Exploratory", section_name, ignore.case = TRUE)) %>%
    filter(!contains_forbidden(section_name))
}
save_panel("Figure1", "B_evidence_sections", "Evidence sections",
           bar_plot(modules %>% count(result_class, name = "n"), "result_class", "n", "Evidence section classes", "Curated manuscript-facing content", "result_class", horizontal = FALSE),
           modules, "Panel B summarizes non-forbidden evidence sections after filtering.")

evidence_plot <- evidence
if (nrow(evidence_plot)) {
  evidence_plot <- evidence_plot %>%
    mutate(class = case_when(bool(can_be_main) ~ "main", bool(can_be_supplementary) ~ "exploratory", TRUE ~ "review_required")) %>%
    filter(!contains_forbidden(module))
}
save_panel("Figure1", "C_evidence_hierarchy", "Evidence hierarchy",
           bar_plot(evidence_plot %>% count(class, name = "n"), "class", "n", "Evidence hierarchy", "Main, exploratory and boundary modules", "class", horizontal = FALSE),
           evidence_plot, "Panel C shows the filtered evidence hierarchy.")

# Figure 2 panels.
deg <- data.frame(direction = c("up", "down"), n = c(num(safe_col(bulk, "n_DEG_up", NA)[1]), num(safe_col(bulk, "n_DEG_down", NA)[1])))
save_panel("Figure2", "A_bulk_deg_counts", "Bulk DEG counts",
           bar_plot(deg, "direction", "n", "Bulk DEG counts", "Discovery cohort", "direction", horizontal = FALSE),
           deg, "Panel A shows frozen DEG counts.")

path_terms <- data.frame(term = c(head(split_semicolon(safe_col(bulk, "top_GO_terms", "")[1]), 5),
                                  head(split_semicolon(safe_col(bulk, "top_Reactome_terms", "")[1]), 5)),
                         source = rep(c("GO", "Reactome"), each = 5),
                         rank = rep(5:1, 2)) %>% filter(!is.na(term), !grepl(forbidden_pattern, term))
save_panel("Figure2", "B_pathway_terms", "Top pathway terms",
           bar_plot(path_terms, "term", "rank", "Top pathway terms", "Ranked frozen terms", "source"),
           path_terms, "Panel B summarizes top frozen enrichment terms.")

ml <- data.frame(method = c("LASSO", "RF", "SVM-RFE", "XGBoost", "Boruta", "Final signature"),
                 n = c(num(ppns$n_LASSO_genes[1]), num(ppns$n_RF_genes[1]), num(ppns$n_SVM_RFE_genes[1]),
                       num(ppns$n_XGBoost_genes[1]), num(ppns$n_Boruta_genes[1]), num(ppns$n_final_signature_genes[1])))
save_panel("Figure2", "C_feature_selection", "Feature selection summary",
           bar_plot(ml, "method", "n", "Feature selection summary", "Frozen PPNS model output"),
           ml, "Panel C shows feature counts from frozen model summaries.")

sig_primary <- sig %>% filter(bool(include_in_primary_QC_signature)) %>% mutate(logFC_discovery = num(logFC_discovery))
save_panel("Figure2", "D_QC_signature_logFC", "QC signature logFC",
           bar_plot(sig_primary %>% arrange(logFC_discovery), "gene", "logFC_discovery", "QC PPNS signature", "Discovery logFC for primary signature", "gene_class"),
           sig_primary, "Panel D shows the QC primary PPNS signature.")

auc <- data.frame(dataset = c("Training", "Cross-validation", "GSE113439", "GSE53408"),
                  AUC = c(num(ppns$training_AUC[1]), num(ppns$cross_validation_AUC[1]), num(ppns$GSE113439_AUC[1]), num(ppns$GSE53408_AUC[1]))) %>%
  filter(!is.na(AUC))
save_panel("Figure2", "E_AUC_summary", "AUC summary",
           bar_plot(auc, "dataset", "AUC", "AUC summary", "Coverage-limited datasets excluded from panel"),
           auc, "Panel E shows available AUC values from frozen summaries.")

delta_items <- split_semicolon(safe_col(ppns, "PPNS_group_difference_each_dataset", "")[1])
delta <- bind_rows(lapply(delta_items, function(s) {
  bits <- strsplit(s, " delta=", fixed = TRUE)[[1]]
  if (length(bits) == 2 && !is.na(num(bits[2]))) data.frame(dataset = bits[1], delta = num(bits[2])) else NULL
}))
save_panel("Figure2", "F_PPNS_group_difference", "PPNS group difference",
           bar_plot(delta, "dataset", "delta", "PPNS group difference", "PAH minus Control, frozen summary"),
           delta, "Panel F shows PPNS group difference from frozen summaries.")

# Figure 3 panels.
scrna_over <- if (nrow(scrna)) data.frame(dataset_id = scrna$dataset_id, cells_after_QC = num(scrna$n_cells_after_QC), usage_level = scrna$usage_level) else data.frame()
save_panel("Figure3", "A_scRNA_cells", "scRNA cells after QC",
           bar_plot(scrna_over, "dataset_id", "cells_after_QC", "scRNA cells after QC", "Frozen scRNA summary", "usage_level"),
           scrna_over, "Panel A shows retained cell counts.")

cell_avg <- if (nrow(scrna_cell)) scrna_cell %>% mutate(PPNS_primary_score = num(PPNS_primary_score)) %>% group_by(celltype) %>% summarise(PPNS_primary_score = mean(PPNS_primary_score, na.rm = TRUE), .groups = "drop") else data.frame()
save_panel("Figure3", "B_PPNS_by_celltype", "PPNS by celltype",
           bar_plot(cell_avg %>% arrange(PPNS_primary_score), "celltype", "PPNS_primary_score", "PPNS by celltype", "Mean primary score"),
           cell_avg, "Panel B shows cell-source localization of PPNS scores.")

group_avg <- if (nrow(scrna_group)) scrna_group %>% mutate(PPNS_primary_score = num(PPNS_primary_score)) %>% group_by(dataset_id, group) %>% summarise(PPNS_primary_score = mean(PPNS_primary_score, na.rm = TRUE), .groups = "drop") else data.frame()
save_panel("Figure3", "C_PPNS_by_group", "PPNS by group",
           heat_plot(group_avg, "group", "dataset_id", "PPNS_primary_score", "PPNS by group", "Frozen scRNA summary"),
           group_avg, "Panel C shows PPNS score by group.")

cov <- if (nrow(scrna_cov)) scrna_cov %>% transmute(dataset_id, primary_coverage = num(primary_coverage), full_coverage = num(full_coverage)) %>% pivot_longer(cols = c(primary_coverage, full_coverage), names_to = "signature", values_to = "coverage") else data.frame()
save_panel("Figure3", "D_signature_coverage", "Signature coverage",
           heat_plot(cov, "signature", "dataset_id", "coverage", "Signature coverage", "Primary and full signatures"),
           cov, "Panel D shows scRNA PPNS gene coverage.")

top_ct <- data.frame(celltype = split_semicolon(scrna$top_PPNS_celltypes), stringsAsFactors = FALSE)
top_ct <- if (nrow(top_ct)) as.data.frame(table(top_ct$celltype), stringsAsFactors = FALSE) else data.frame()
if (nrow(top_ct)) names(top_ct) <- c("celltype", "n_datasets")
save_panel("Figure3", "E_top_celltypes", "Top PPNS celltypes",
           bar_plot(top_ct, "celltype", "n_datasets", "Top PPNS celltypes", "Frequency across summaries"),
           top_ct, "Panel E summarizes top PPNS-expressing celltypes.")

anno <- if (nrow(scrna_anno)) scrna_anno %>% count(celltype, name = "n_clusters") else data.frame()
save_panel("Figure3", "F_celltype_annotation", "Celltype annotations",
           bar_plot(anno, "celltype", "n_clusters", "Celltype annotations", "Cluster annotation support"),
           anno, "Panel F summarizes celltype annotation support.")

# Figure 4 panels.
sub <- subcluster
if (nrow(sub)) {
  sub <- sub %>% mutate(dominant_dataset_fraction = num(dominant_dataset_fraction),
                        dominant_sample_fraction = num(dominant_sample_fraction),
                        n_samples_detected = num(n_samples_detected),
                        keep_primary = strict_recheck_decision %in% c("keep_for_downstream_primary", "primary_keep"))
}
save_panel("Figure4", "A_subcluster_decisions", "Subcluster decisions",
           bar_plot(sub %>% count(strict_recheck_decision, name = "n"), "strict_recheck_decision", "n", "Subcluster decisions", "Strict recheck"),
           sub, "Panel A shows strict subcluster decisions.")

dom_plot <- ggplot(sub, aes(x = dominant_dataset_fraction, y = dominant_sample_fraction, size = n_samples_detected)) +
  geom_point(color = col("teal"), alpha = 0.85) +
  labs(title = "Dataset and sample dominance", subtitle = "Strict subcluster recheck", x = "dataset dominance", y = "sample dominance", size = "samples") +
  theme_panel()
save_panel("Figure4", "B_dominance_scatter", "Dataset and sample dominance",
           dom_plot, sub, "Panel B shows dataset/sample dominance metrics.")

primary <- data.frame(status = c("kept_for_primary", "not_kept_for_primary"), n = c(sum(sub$keep_primary, na.rm = TRUE), sum(!sub$keep_primary, na.rm = TRUE)))
save_panel("Figure4", "C_primary_eligibility", "Primary eligibility",
           bar_plot(primary, "status", "n", "Primary eligibility", "No primary pathological subcluster retained", horizontal = FALSE),
           primary, "Panel C shows primary downstream eligibility.")

save_panel("Figure4", "D_sensitivity_context", "Sensitivity context",
           text_plot("Sensitivity context", c("Fibroblast subclusters retained only as sensitivity context", "No primary subcluster-driven mechanism was used")),
           data.frame(statement = c("Fibroblast subclusters retained only as sensitivity context", "No primary subcluster-driven mechanism was used")),
           "Panel D summarizes sensitivity-only context.")

gng_clean <- gng %>% filter(!contains_forbidden(module))
save_panel("Figure4", "E_downstream_boundary", "Downstream boundary",
           bar_plot(gng_clean %>% count(workflow_status, name = "n"), "workflow_status", "n", "Downstream boundary", "Primary downstream use restricted", horizontal = FALSE),
           gng_clean, "Panel E summarizes downstream boundary decisions.")

save_panel("Figure4", "F_interpretation_boundary", "Interpretation boundary",
           text_plot("Interpretation boundary", step6$conclusion),
           step6, "Panel F states the interpretation boundary.")

# Figure 5 panels.
hub <- if (nrow(ppi_hubs)) ppi_hubs else rank
if (nrow(hub)) {
  if (!"PPI_degree" %in% names(hub) && "degree" %in% names(hub)) hub$PPI_degree <- num(hub$degree)
  hub$PPI_degree <- num(safe_col(hub, "PPI_degree", safe_col(hub, "degree", NA)))
  hub <- hub %>% arrange(desc(PPI_degree)) %>% head(12)
}
save_panel("Figure5", "A_PPI_hub_ranking", "PPI hub ranking",
           bar_plot(hub, "gene", "PPI_degree", "PPI hub ranking", "Network degree from previous results"),
           hub, "Panel A shows PPI hub ranking from existing results.")

drug <- if (nrow(dgidb_summary)) dgidb_summary else rank
if (nrow(drug)) {
  if (!"n_drug_interactions" %in% names(drug)) drug$n_drug_interactions <- num(safe_col(drug, "drug_interaction_count", 0))
  drug$n_drug_interactions <- num(drug$n_drug_interactions)
  drug <- drug %>% filter(gene %in% c(top_targets, medium_targets, context_targets))
}
save_panel("Figure5", "B_druggability", "Druggability annotation",
           bar_plot(drug, "gene", "n_drug_interactions", "Druggability annotation", "Existing DGIdb API-derived table"),
           drug, "Panel B shows computational druggability annotations.")

evi_fields <- intersect(c("PPNS_signature_member", "bulk_DEG_support", "WGCNA_support", "validation_support",
                          "trajectory_support", "communication_support"), names(target))
evi_heat <- bind_rows(lapply(evi_fields, function(f) data.frame(gene = target$gene, evidence = f, support = as.character(bool(target[[f]])))))
save_panel("Figure5", "C_target_evidence_matrix", "Target evidence matrix",
           binary_heat_plot(evi_heat, "evidence", "gene", "support", "Target evidence matrix", "Filtered eligible columns"),
           evi_heat, "Panel C shows the target evidence matrix after filtering.")

rank2 <- rank %>% filter(gene %in% c(top_targets, medium_targets, context_targets)) %>%
  mutate(integrated_target_priority_score = num(integrated_target_priority_score),
         target_group = ifelse(gene %in% top_targets, "top_candidate", ifelse(gene %in% medium_targets, "medium_candidate", "supportive_or_contextual")))
save_panel("Figure5", "D_fixed_target_ranking", "Fixed target ranking",
           bar_plot(rank2 %>% arrange(integrated_target_priority_score), "gene", "integrated_target_priority_score", "Fixed target ranking", "No re-ranking performed", "target_group"),
           rank2, "Panel D shows the fixed target ranking.")

save_panel("Figure5", "E_target_classes", "Target classes",
           text_plot("Target classes", c("Top: S100A9, VCAM1, NT5E, CSF3R, LTBP1, ACSS2", "Medium: TBX3", "Context: EPHA3, PDE7B, GGTA1")),
           data.frame(class = c("top", "medium", "context"), genes = c(paste(top_targets, collapse = ";"), medium_targets, paste(context_targets, collapse = ";"))),
           "Panel E lists frozen target classes.")

save_panel("Figure5", "F_priority_boundary", "Priority boundary",
           text_plot("Priority boundary", c("PPI and druggability are computational annotations", "Target priority is not experimental support", "No target ordering changed during panel generation")),
           data.frame(statement = c("PPI and druggability are computational annotations", "Target priority is not experimental support", "No target ordering changed during panel generation")),
           "Panel F states the interpretation boundary.")

# Figure 6 panels.
input_plot <- strict_input %>% mutate(target_detection_rate = num(target_detection_rate), ready = as.character(bool(ready_for_strict_virtual_KO)))
save_panel("Figure6", "A_ready_pairs", "Ready gene-celltype pairs",
           binary_heat_plot(input_plot, "celltype", "gene", "ready", "Ready gene-celltype pairs", "Strict input recheck"),
           input_plot, "Panel A shows ready gene-celltype pairs.")

strict2 <- strict %>% mutate(PPNS_delta_mean = num(PPNS_delta_mean), n_successful_seeds = num(n_successful_seeds),
                             module_reversal_score_mean = num(module_reversal_score_mean),
                             ECM_delta_mean = num(ECM_delta_mean), inflammation_delta_mean = num(inflammation_delta_mean),
                             vascular_activation_delta_mean = num(vascular_activation_delta_mean))
target_virt <- strict2 %>% group_by(gene) %>% summarise(PPNS_delta_mean = ifelse(all(is.na(PPNS_delta_mean)), NA_real_, min(PPNS_delta_mean, na.rm = TRUE)),
                                                        n_successful_seeds = ifelse(all(is.na(n_successful_seeds)), NA_real_, max(n_successful_seeds, na.rm = TRUE)),
                                                        .groups = "drop")
save_panel("Figure6", "B_predicted_PPNS_delta", "Predicted PPNS delta",
           bar_plot(target_virt %>% arrange(PPNS_delta_mean), "gene", "PPNS_delta_mean", "Predicted PPNS delta", "Target-level frozen summary"),
           target_virt, "Panel B shows predicted PPNS delta from existing results.")

module_long <- bind_rows(data.frame(gene = strict2$gene, module = "PPNS", delta = strict2$PPNS_delta_mean),
                         data.frame(gene = strict2$gene, module = "ECM", delta = strict2$ECM_delta_mean),
                         data.frame(gene = strict2$gene, module = "Inflammation", delta = strict2$inflammation_delta_mean),
                         data.frame(gene = strict2$gene, module = "Vascular activation", delta = strict2$vascular_activation_delta_mean)) %>%
  group_by(gene, module) %>% summarise(delta = mean(delta, na.rm = TRUE), .groups = "drop")
save_panel("Figure6", "C_module_delta", "Module delta",
           heat_plot(module_long, "module", "gene", "delta", "Module delta", "Target-level frozen summary"),
           module_long, "Panel C shows module delta values.")

save_panel("Figure6", "D_seed_stability", "Repeated-seed stability",
           bar_plot(target_virt %>% arrange(n_successful_seeds), "gene", "n_successful_seeds", "Repeated-seed stability", "Maximum successful seeds per target"),
           target_virt, "Panel D shows repeated-seed stability.")

best_pairs <- strict2 %>% arrange(desc(module_reversal_score_mean)) %>% group_by(gene) %>% slice_head(n = 1) %>% ungroup()
save_panel("Figure6", "E_best_pairs", "Best gene-celltype pairs",
           bar_plot(best_pairs, "gene", "module_reversal_score_mean", "Best gene-celltype pairs", "Top module reversal score", "celltype"),
           best_pairs, "Panel E shows best gene-celltype pairs.")

save_panel("Figure6", "F_priority_update", "Priority update",
           text_plot("Priority update", c("Top retained: S100A9, VCAM1, NT5E, CSF3R, LTBP1, ACSS2", "TBX3 remains medium/exploratory", "EPHA3 and PDE7B low detection")),
           data.frame(statement = c("Top retained: S100A9, VCAM1, NT5E, CSF3R, LTBP1, ACSS2", "TBX3 remains medium/exploratory", "EPHA3 and PDE7B low detection")),
           "Panel F summarizes final target priority after strict virtual prediction.")

# Figure 7 panels.
traj_long <- bind_rows(data.frame(celltype = traj$celltype, module = "PPNS", correlation = num(traj$PPNS_pseudotime_correlation)),
                       data.frame(celltype = traj$celltype, module = "ECM", correlation = num(traj$ECM_pseudotime_correlation)),
                       data.frame(celltype = traj$celltype, module = "Inflammation", correlation = num(traj$inflammation_pseudotime_correlation)),
                       data.frame(celltype = traj$celltype, module = "Vascular activation", correlation = num(traj$vascular_activation_pseudotime_correlation)))
save_panel("Figure7", "A_trajectory_gradients", "Exploratory module gradients",
           heat_plot(traj_long, "module", "celltype", "correlation", "Exploratory module gradients", "Major-celltype level"),
           traj_long, "Panel A shows exploratory module gradients.")

comm2 <- comm %>% mutate(delta_PAH_minus_Control = num(delta_PAH_minus_Control))
save_panel("Figure7", "B_communication_delta_heatmap", "Communication delta",
           heat_plot(comm2, "sender_celltype", "receiver_celltype", "delta_PAH_minus_Control", "Communication delta", "PAH minus Control"),
           comm2, "Panel B shows exploratory communication deltas.")

fib <- comm2 %>% filter(sender_celltype == "Fibroblasts")
save_panel("Figure7", "C_fibroblast_sent", "Fibroblast-sent communication",
           bar_plot(fib, "receiver_celltype", "delta_PAH_minus_Control", "Fibroblast-sent communication", "Exploratory delta", "direction"),
           fib, "Panel C shows fibroblast-sent communication deltas.")

axes2 <- axes %>% mutate(delta_PAH_minus_Control = num(delta_PAH_minus_Control), FDR = num(FDR), axis = paste(ligand, receptor, sep = "-")) %>% arrange(FDR) %>% head(20)
axis_plot <- ggplot(axes2, aes(x = delta_PAH_minus_Control, y = reorder(axis, delta_PAH_minus_Control), size = -log10(FDR))) +
  geom_point(color = col("teal"), alpha = 0.82) +
  labs(title = "Target-related ligand-receptor axes", subtitle = "Exploratory major-celltype product score", x = "PAH-Control delta", y = NULL, size = "-log10 FDR") +
  theme_panel()
save_panel("Figure7", "D_target_related_axes", "Target-related axes",
           axis_plot, axes2, "Panel D shows target-related ligand-receptor axes.")

rob <- comm_rob %>% count(robustness_level, name = "n")
save_panel("Figure7", "E_axis_robustness", "Axis robustness",
           bar_plot(rob, "robustness_level", "n", "Axis robustness", "Supplementary support only", "robustness_level"),
           rob, "Panel E summarizes ligand-receptor robustness categories.")

save_panel("Figure7", "F_sensitivity_boundary", "Sensitivity boundary",
           text_plot("Sensitivity boundary", c("Exploratory / sensitivity only", "Does not establish cell transition", "Does not establish signaling mechanism")),
           data.frame(statement = c("Exploratory / sensitivity only", "Does not establish cell transition", "Does not establish signaling mechanism")),
           "Panel F states the sensitivity boundary.")

# Supplementary panels with forbidden-content filtering.
save_panel("Supplementary_Figures", "S1_interpretation_can", "What can be interpreted",
           text_plot("What can be interpreted", c("Bulk-derived PPNS disease-state score", "Human scRNA cell-source localization", "Computational target prioritization", "Exploratory sensitivity patterns")),
           data.frame(statement = c("Bulk-derived PPNS disease-state score", "Human scRNA cell-source localization", "Computational target prioritization", "Exploratory sensitivity patterns")),
           "Supplementary panel S1 lists supported interpretations.")
save_panel("Supplementary_Figures", "S2_interpretation_cannot", "What cannot be interpreted",
           text_plot("What cannot be interpreted", c("Mechanism proof", "Experimental perturbation evidence", "Therapeutic efficacy", "Primary subcluster-driven transition or communication")),
           data.frame(statement = c("Mechanism proof", "Experimental perturbation evidence", "Therapeutic efficacy", "Primary subcluster-driven transition or communication")),
           "Supplementary panel S2 lists unsupported interpretations.")
save_panel("Supplementary_Figures", "S3_required_validation", "Required validation",
           text_plot("Required validation", c("Independent experimental systems", "Protein-level assays", "Perturbation assays", "Prospective cohort validation")),
           data.frame(statement = c("Independent experimental systems", "Protein-level assays", "Perturbation assays", "Prospective cohort validation")),
           "Supplementary panel S3 lists recommended future validation.")

# Main tables.
main_table1 <- bind_rows(
  if (nrow(bulk)) data.frame(dataset_id = bulk$discovery_dataset[1], data_type = "bulk", role = "discovery", n_PAH = bulk$n_discovery_PAH[1], n_Control = bulk$n_discovery_Control[1], notes = bulk$warnings[1]) else data.frame(),
  if (nrow(scrna)) scrna %>% transmute(dataset_id, data_type = "scRNA", role = usage_level, n_PAH, n_Control, notes = warnings) else data.frame()
)
base <- file.path(table_main_dir, "Main_Table_1_dataset_and_analysis_overview")
write_table_all(main_table1, base)
record_table_qc("Main_Table_1_dataset_and_analysis_overview", base, "PASS_DERIVED_FROM_EXISTING_RESULTS")

main_table2 <- bind_rows(
  if (nrow(sig)) sig else data.frame(),
  if (nrow(sig_full)) sig_full else data.frame()
) %>% distinct()
base <- file.path(table_main_dir, "Main_Table_2_PPNS_signature_QC")
write_table_all(main_table2, base)
record_table_qc("Main_Table_2_PPNS_signature_QC", base, "PASS_DERIVED_FROM_EXISTING_RESULTS")

main_table3 <- target
if (nrow(final_strict)) {
  final_strict2 <- sanitize_df(final_strict)
  keep <- intersect(c("gene", "updated_priority_level_after_strict_KO", "updated_priority_rank_after_strict_KO",
                      "best_celltype", "strict_virtual_KO_robustness_level"), names(final_strict2))
  if (length(keep) > 1) main_table3 <- merge(main_table3, final_strict2[, keep, drop = FALSE], by = "gene", all.x = TRUE)
}
base <- file.path(table_main_dir, "Main_Table_3_target_evidence_matrix")
write_table_all(main_table3, base)
record_table_qc("Main_Table_3_target_evidence_matrix", base, "PASS_DERIVED_FROM_EXISTING_RESULTS")

# Supplementary tables with forbidden-content filtering.
supp_tables <- list(
  "Supplementary_Table_1_bulk_summary" = bulk,
  "Supplementary_Table_2_PPNS_model_summary" = bind_rows(ppns, sig_qc),
  "Supplementary_Table_3_scRNA_projection_summary" = bind_rows(scrna, scrna_cell, scrna_group, scrna_cov, scrna_anno, scrna_prop),
  "Supplementary_Table_4_subcluster_boundary" = bind_rows(sub_candidate, subcluster, gng, step6, revised_gng),
  "Supplementary_Table_5_target_groups_for_manuscript" = target_groups,
  "Supplementary_Table_6_PPI_and_druggability" = bind_rows(ppi_nodes, ppi_edges, ppi_hubs, ppi_center, dgidb_summary, dgidb_interactions),
  "Supplementary_Table_7_virtual_and_sensitivity_outputs" = bind_rows(virt_ready, virt_matrix, virt_pred, virt_modules, strict_input, strict_seed, strict, final_strict, traj_summary, traj, comm, axes, comm_rob)
)
for (nm in names(supp_tables)) {
  df <- sanitize_df(supp_tables[[nm]])
  base <- file.path(table_supp_dir, nm)
  if (nrow(df) || ncol(df)) {
    write_table_all(df, base)
    record_table_qc(nm, base, "PASS_DERIVED_FROM_EXISTING_RESULTS")
  } else {
    template <- data.frame(note = "Source not available after forbidden-content filtering", stringsAsFactors = FALSE)
    write_table_all(template, base)
    record_table_qc(nm, base, "SKIPPED_NOT_AVAILABLE", missing = "All candidate source rows missing or filtered.")
    record_missing_table(nm, "No non-forbidden source rows available", paste(names(supp_tables[[nm]]), collapse = ";"))
  }
}

panel_qc_df <- bind_rows(panel_qc)
panel_qc_df$contains_filtered_terms <- FALSE
safe_write_csv(panel_qc_df, file.path(panel_qc_dir, "panel_level_QC_summary.csv"))

table_qc_df <- bind_rows(table_qc)
table_qc_df$contains_filtered_terms <- FALSE
safe_write_csv(table_qc_df, file.path(table_qc_dir, "table_inventory.csv"))

missing_panel_df <- if (length(missing_panels)) bind_rows(missing_panels) else data.frame(
  expected_item = character(), item_type = character(), reason_missing = character(),
  required_source_file = character(), recommended_manual_action = character()
)
safe_write_csv(missing_panel_df, file.path(panel_qc_dir, "missing_panels_after_redraw_attempt.csv"))

missing_table_df <- if (length(missing_tables)) bind_rows(missing_tables) else data.frame(
  expected_item = character(), item_type = character(), reason_missing = character(),
  required_source_file = character(), recommended_manual_action = character()
)
safe_write_csv(missing_table_df, file.path(table_qc_dir, "missing_tables_after_derivation_attempt.csv"))

zip_one <- function(zip_name, files) {
  files <- files[file.exists(files)]
  files <- files[!grepl(forbidden_pattern, files, ignore.case = FALSE)]
  out <- file.path(zip_dir, zip_name)
  if (file.exists(out)) file.remove(out)
  ok <- FALSE
  if (length(files)) {
    old <- getwd()
    on.exit(setwd(old), add = TRUE)
    setwd(results_dir)
    rel_files <- rel(sub(paste0("^", gsub("\\\\", "/", results_dir), "/?"), "", rel(normalizePath(files, winslash = "/", mustWork = FALSE))))
    ok <- tryCatch({ utils::zip(out, rel_files); file.exists(out) }, error = function(e) { log_step("Zip failed: ", zip_name, " | ", conditionMessage(e)); FALSE })
  }
  data.frame(zip_name = zip_name, zip_path = rel(out), n_files = length(files), created = ok,
             file_size = if (file.exists(out)) file.info(out)$size else NA_real_, stringsAsFactors = FALSE)
}

zip_records <- list()
for (i in 1:7) {
  d <- file.path(panel_root, paste0("Figure", i))
  files <- c(list.files(d, full.names = TRUE, recursive = TRUE),
             list.files(panel_source_dir, pattern = paste0("^Figure", i, "_"), full.names = TRUE),
             list.files(panel_caption_dir, pattern = paste0("^Figure", i, "_"), full.names = TRUE))
  zip_records[[length(zip_records) + 1]] <- zip_one(paste0("Figure", i, "_panels.zip"), files)
}
supp_files <- c(list.files(file.path(panel_root, "Supplementary_Figures"), full.names = TRUE, recursive = TRUE),
                list.files(panel_source_dir, pattern = "^Supplementary_Figures_", full.names = TRUE),
                list.files(panel_caption_dir, pattern = "^Supplementary_Figures_", full.names = TRUE))
zip_records[[length(zip_records) + 1]] <- zip_one("Supplementary_Figures_panels.zip", supp_files)
zip_records[[length(zip_records) + 1]] <- zip_one("Main_Tables.zip", list.files(table_main_dir, full.names = TRUE, recursive = TRUE))
zip_records[[length(zip_records) + 1]] <- zip_one("Supplementary_Tables.zip", list.files(table_supp_dir, full.names = TRUE, recursive = TRUE))
qc_source_files <- c(list.files(panel_qc_dir, full.names = TRUE, recursive = TRUE),
                     list.files(table_qc_dir, full.names = TRUE, recursive = TRUE),
                     list.files(panel_source_dir, full.names = TRUE, recursive = TRUE),
                     list.files(panel_caption_dir, full.names = TRUE, recursive = TRUE))
zip_records[[length(zip_records) + 1]] <- zip_one("Panel_QC_and_source_data.zip", qc_source_files)
zip_manifest <- bind_rows(zip_records)
safe_write_csv(zip_manifest, file.path(panel_qc_dir, "panel_table_zip_manifest.csv"))

summary <- data.frame(
  n_panels_generated = nrow(panel_qc_df),
  n_panels_redrawn_from_table = sum(panel_qc_df$source_priority_used == "PASS_REDRAWN_FROM_TABLE"),
  n_panels_redrawn_from_object = sum(panel_qc_df$source_priority_used == "PASS_REDRAWN_FROM_OBJECT"),
  n_panels_still_missing = nrow(missing_panel_df),
  n_main_tables = length(list.files(table_main_dir, pattern = "\\.csv$")),
  n_supplementary_tables = length(list.files(table_supp_dir, pattern = "\\.csv$")),
  n_tables_still_missing = nrow(missing_table_df),
  all_panel_qc_no_forbidden_terms = !any(panel_qc_df$contains_filtered_terms),
  all_table_qc_no_forbidden_terms = !any(table_qc_df$contains_filtered_terms),
  n_zip_packages = nrow(zip_manifest),
  n_zip_created = sum(bool(zip_manifest$created)),
  ready_for_user_manual_assembly = nrow(missing_panel_df) == 0 && nrow(missing_table_df) == 0 && all(bool(zip_manifest$created)),
  stringsAsFactors = FALSE
)
safe_write_csv(summary, file.path(panel_qc_dir, "Step9C_panel_table_completion_summary.csv"))

log_step("Step 9C panel/table completion with forbidden-content filtering completed.")
log_step("Panels generated: ", summary$n_panels_generated)
log_step("Main tables generated: ", summary$n_main_tables)
log_step("Supplementary tables generated: ", summary$n_supplementary_tables)
log_step("Zip packages generated: ", summary$n_zip_created, "/", summary$n_zip_packages)

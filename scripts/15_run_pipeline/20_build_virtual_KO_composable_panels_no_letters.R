options(repos = c(CRAN = "https://cloud.r-project.org"))

suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(tidyr)
})

repo_root <- normalizePath(".", winslash = "/", mustWork = TRUE)
table_dir <- file.path(repo_root, "results", "tables")
out_dir <- file.path(repo_root, "results", "publication_panels", "virtual_KO_composable_panels")
index_dir <- file.path(repo_root, "results", "figure_indexes")
log_dir <- file.path(repo_root, "results", "logs")
for (d in c(out_dir, index_dir, log_dir)) {
  if (!dir.exists(d)) dir.create(d, recursive = TRUE, showWarnings = FALSE)
}

read_csv_safe <- function(path) {
  if (!file.exists(path)) stop("Missing input: ", path, call. = FALSE)
  read.csv(path, stringsAsFactors = FALSE, check.names = FALSE)
}
as_num <- function(x) suppressWarnings(as.numeric(x))
as_bool <- function(x) tolower(as.character(x)) %in% c("true", "t", "1", "yes")
to_url <- function(path) paste0("file:///", gsub("\\\\", "/", normalizePath(path, winslash = "/", mustWork = FALSE)))

theme_panel <- function(base_size = 10.5) {
  theme_minimal(base_size = base_size) +
    theme(
      plot.title = element_text(face = "bold", color = "#111827", size = base_size + 2),
      plot.subtitle = element_text(color = "#4B5563", size = base_size - 0.4, margin = margin(b = 7)),
      axis.text = element_text(color = "#1F2937"),
      axis.title = element_text(color = "#374151"),
      panel.grid.minor = element_blank(),
      legend.position = "bottom",
      legend.title = element_text(face = "bold"),
      plot.margin = margin(9, 12, 9, 9)
    )
}

save_plot <- function(plot, stem, width = 7.4, height = 5.2, role = "", priority = "main") {
  pdf <- file.path(out_dir, paste0(stem, ".pdf"))
  png <- file.path(out_dir, paste0(stem, ".png"))
  ggsave(pdf, plot, width = width, height = height, units = "in", device = "pdf")
  ggsave(png, plot, width = width, height = height, units = "in", dpi = 320)
  data.frame(stem = stem, role = role, priority = priority, pdf_path = pdf, png_path = png, stringsAsFactors = FALSE)
}

copy_existing <- function(src_pdf, src_png, stem, role, priority = "optional") {
  dst_pdf <- file.path(out_dir, paste0(stem, ".pdf"))
  dst_png <- file.path(out_dir, paste0(stem, ".png"))
  if (file.exists(src_pdf)) file.copy(src_pdf, dst_pdf, overwrite = TRUE)
  if (file.exists(src_png)) file.copy(src_png, dst_png, overwrite = TRUE)
  data.frame(stem = stem, role = role, priority = priority, pdf_path = dst_pdf, png_path = dst_png, stringsAsFactors = FALSE)
}

readiness <- read_csv_safe(file.path(table_dir, "strict_virtual_KO_input_recheck_by_pair.csv"))
robust <- read_csv_safe(file.path(table_dir, "strict_virtual_KO_robustness_summary.csv"))
seed <- read_csv_safe(file.path(table_dir, "strict_virtual_KO_repeated_seed_results.csv"))
priority <- read_csv_safe(file.path(table_dir, "final_target_priority_with_strict_virtual_KO.csv"))

gene_order <- c("S100A9", "VCAM1", "NT5E", "CSF3R", "LTBP1", "ACSS2", "TBX3", "EPHA3", "PDE7B")
cell_order <- c("Endothelial cells", "Fibroblasts", "Macrophages/Monocytes", "Smooth muscle cells")
module_labels <- c(ECM = "ECM", inflammation = "Inflammation", vascular_activation = "Vascular", oxidative_metabolic = "Ox/metabolic", PPNS = "PPNS")
module_colors <- c("ECM" = "#2F6FB0", "Inflammation" = "#B94E48", "Vascular" = "#008C7A", "Ox/metabolic" = "#B97A1A")

robust_key <- robust %>%
  transmute(
    gene,
    celltype,
    robustness_level = ifelse(is.na(robustness_level) | robustness_level == "", "not_ready", robustness_level),
    n_successful_seeds = as_num(n_successful_seeds)
  )

readiness_plot <- readiness %>%
  mutate(
    ready_for_strict_virtual_KO = as_bool(ready_for_strict_virtual_KO),
    target_detection_rate = as_num(target_detection_rate)
  ) %>%
  left_join(robust_key, by = c("gene", "celltype")) %>%
  mutate(
    status = case_when(
      !ready_for_strict_virtual_KO ~ "Not ready (<5% detection)",
      robustness_level == "robust_virtual_prediction" ~ "Robust prediction",
      TRUE ~ "Tested, not robust"
    ),
    gene = factor(gene, levels = rev(gene_order)),
    celltype = factor(celltype, levels = cell_order)
  )

robust_plot <- robust %>%
  filter(robustness_level == "robust_virtual_prediction") %>%
  mutate(
    PPNS_delta_mean = as_num(PPNS_delta_mean),
    PPNS_delta_sd = as_num(PPNS_delta_sd),
    module_reversal_score_mean = as_num(module_reversal_score_mean),
    n_successful_seeds = as_num(n_successful_seeds),
    pair = paste(gene, celltype, sep = " / "),
    module_display = recode(target_related_module, !!!module_labels)
  )

outputs <- list()

outputs[[length(outputs) + 1]] <- save_plot(
  ggplot(readiness_plot, aes(celltype, gene, fill = status)) +
    geom_tile(color = "white", linewidth = 0.7, width = 0.96, height = 0.86) +
    geom_text(aes(label = ifelse(ready_for_strict_virtual_KO, sprintf("%.1f%%", 100 * target_detection_rate), "low")), size = 3.1, color = "#111827") +
    scale_fill_manual(values = c("Robust prediction" = "#1B9E77", "Tested, not robust" = "#DDE7EF", "Not ready (<5% detection)" = "#E5E7EB"), drop = FALSE) +
    labs(title = "Strict virtual KO testable pairs", subtitle = "Numbers show target detection rates", x = NULL, y = NULL, fill = "Pair status") +
    theme_panel() +
    theme(axis.text.x = element_text(angle = 35, hjust = 1), panel.grid.major = element_blank()),
  "strict_virtual_KO_testable_pairs", 7.4, 5.0,
  "Eligibility matrix for target-celltype virtual KO pairs", "main"
)

outputs[[length(outputs) + 1]] <- save_plot(
  ggplot(readiness_plot, aes(celltype, gene, fill = target_detection_rate)) +
    geom_tile(color = "white", linewidth = 0.7, width = 0.96, height = 0.86) +
    geom_text(aes(label = sprintf("%.1f%%", 100 * target_detection_rate)), size = 3.0, color = "#111827") +
    scale_fill_gradient(low = "#EEF2F7", high = "#1B9E77", name = "Detection") +
    labs(title = "Target detection rate by cell type", subtitle = "Input support used before strict virtual KO interpretation", x = NULL, y = NULL) +
    theme_panel() +
    theme(axis.text.x = element_text(angle = 35, hjust = 1), panel.grid.major = element_blank()),
  "target_detection_rate_celltype_heatmap", 7.4, 5.0,
  "Detection-rate heatmap for target-celltype input support", "main"
)

outputs[[length(outputs) + 1]] <- save_plot(
  robust_plot %>%
    mutate(pair = factor(pair, levels = pair[order(PPNS_delta_mean)])) %>%
    ggplot(aes(PPNS_delta_mean, pair, color = module_display)) +
    geom_vline(xintercept = 0, linetype = "dashed", color = "#64748B") +
    geom_errorbarh(aes(xmin = PPNS_delta_mean - PPNS_delta_sd, xmax = PPNS_delta_mean + PPNS_delta_sd), height = 0.18, linewidth = 0.55, color = "#111827") +
    geom_point(size = 2.6) +
    scale_color_manual(values = module_colors, na.value = "#737B8A") +
    labs(title = "Predicted PPNS reduction", subtitle = "Mean +/- SD across repeated seeds", x = "Predicted PPNS delta after virtual KO", y = NULL, color = "Most affected module") +
    guides(color = guide_legend(nrow = 2, byrow = TRUE)) +
    theme_panel(),
  "predicted_PPNS_delta_repeated_seed", 7.6, 5.4,
  "Repeated-seed PPNS delta for robust gene-celltype pairs", "main"
)

outputs[[length(outputs) + 1]] <- save_plot(
  robust_plot %>%
    arrange(PPNS_delta_mean) %>%
    slice_head(n = 7) %>%
    mutate(pair = factor(pair, levels = rev(pair))) %>%
    ggplot(aes(abs(PPNS_delta_mean), pair, fill = module_display)) +
    geom_col(width = 0.72, color = "white", linewidth = 0.2) +
    geom_text(aes(label = sprintf("%.3f", PPNS_delta_mean)), hjust = -0.10, size = 3.2) +
    scale_fill_manual(values = module_colors, na.value = "#737B8A") +
    scale_x_continuous(expand = expansion(mult = c(0, 0.18))) +
    labs(title = "Largest predicted PPNS reductions", subtitle = "Top robust gene-celltype pairs by absolute negative PPNS delta", x = "Absolute predicted PPNS reduction", y = NULL, fill = "Most affected module") +
    theme_panel(),
  "largest_predicted_PPNS_reductions", 7.3, 4.6,
  "Top predicted PPNS-reducing virtual KO pairs", "main"
)

outputs[[length(outputs) + 1]] <- save_plot(
  robust_plot %>%
    mutate(pair = factor(pair, levels = pair[order(module_reversal_score_mean)])) %>%
    ggplot(aes(module_reversal_score_mean, pair, fill = module_display)) +
    geom_col(width = 0.72, color = "white", linewidth = 0.2) +
    geom_text(aes(label = sprintf("%.2f", module_reversal_score_mean)), hjust = -0.12, size = 3.1) +
    scale_fill_manual(values = module_colors, na.value = "#737B8A") +
    scale_x_continuous(expand = expansion(mult = c(0, 0.13))) +
    labs(title = "Module reversal score", subtitle = "Higher values indicate stronger predicted disease-module reversal", x = "Mean module reversal score", y = NULL, fill = "Most affected module") +
    guides(fill = guide_legend(nrow = 2, byrow = TRUE)) +
    theme_panel(),
  "module_reversal_score", 7.6, 5.3,
  "Module reversal score across robust virtual KO pairs", "main"
)

module_long <- robust_plot %>%
  transmute(
    pair,
    ECM = as_num(robust$ECM_delta_mean[match(pair, paste(robust$gene, robust$celltype, sep = " / "))]),
    Inflammation = as_num(robust$inflammation_delta_mean[match(pair, paste(robust$gene, robust$celltype, sep = " / "))]),
    Vascular = as_num(robust$vascular_activation_delta_mean[match(pair, paste(robust$gene, robust$celltype, sep = " / "))]),
    `Ox/metabolic` = as_num(robust$oxidative_metabolic_delta_mean[match(pair, paste(robust$gene, robust$celltype, sep = " / "))])
  ) %>%
  pivot_longer(-pair, names_to = "module", values_to = "mean_delta")
module_long$pair <- factor(module_long$pair, levels = robust_plot$pair[order(robust_plot$module_reversal_score_mean)])
module_long$module <- factor(module_long$module, levels = c("ECM", "Inflammation", "Vascular", "Ox/metabolic"))

outputs[[length(outputs) + 1]] <- save_plot(
  ggplot(module_long, aes(module, pair, fill = mean_delta)) +
    geom_tile(color = "white", linewidth = 0.55) +
    scale_fill_gradient2(low = "#2F6FB0", mid = "white", high = "#B97A1A", midpoint = 0, name = "Mean delta", limits = c(min(module_long$mean_delta, na.rm = TRUE), max(abs(module_long$mean_delta), na.rm = TRUE))) +
    labs(title = "Predicted module changes", subtitle = "Repeated-seed mean module deltas for robust pairs", x = NULL, y = NULL) +
    theme_panel() +
    theme(axis.text.x = element_text(angle = 35, hjust = 1), panel.grid.major = element_blank()),
  "predicted_module_delta_heatmap", 7.6, 5.3,
  "Heatmap of predicted module deltas", "main"
)

outputs[[length(outputs) + 1]] <- save_plot(
  robust_plot %>%
    mutate(pair = factor(pair, levels = pair[order(n_successful_seeds)])) %>%
    ggplot(aes(n_successful_seeds, pair, fill = module_display)) +
    geom_col(width = 0.72, color = "white", linewidth = 0.2) +
    scale_fill_manual(values = module_colors, na.value = "#737B8A") +
    scale_x_continuous(breaks = seq(0, max(robust_plot$n_successful_seeds, na.rm = TRUE), by = 1)) +
    labs(title = "Repeated-seed success count", subtitle = "Successful seeds per robust gene-celltype pair", x = "Successful seeds", y = NULL, fill = "Most affected module") +
    theme_panel(),
  "repeated_seed_success_count", 7.3, 5.0,
  "Repeated-seed success count for virtual KO pairs", "supporting"
)

outputs[[length(outputs) + 1]] <- save_plot(
  robust_plot %>%
    mutate(pair = factor(pair, levels = pair[order(PPNS_delta_sd)])) %>%
    ggplot(aes(PPNS_delta_sd, pair, fill = module_display)) +
    geom_col(width = 0.72, color = "white", linewidth = 0.2) +
    scale_fill_manual(values = module_colors, na.value = "#737B8A") +
    labs(title = "Repeated-seed PPNS variability", subtitle = "Lower SD indicates more stable PPNS delta prediction", x = "PPNS delta SD across seeds", y = NULL, fill = "Most affected module") +
    theme_panel(),
  "repeated_seed_PPNS_variability", 7.3, 5.0,
  "Repeated-seed PPNS delta variability", "supporting"
)

outputs[[length(outputs) + 1]] <- save_plot(
  robust_plot %>%
    count(gene, module_display, name = "robust_pair_count") %>%
    ggplot(aes(gene, robust_pair_count, fill = module_display)) +
    geom_col(width = 0.72, color = "white", linewidth = 0.2) +
    scale_fill_manual(values = module_colors, na.value = "#737B8A") +
    labs(title = "Robust virtual KO pairs per target", subtitle = "Number of robust target-celltype predictions per gene", x = NULL, y = "Robust pair count", fill = "Most affected module") +
    theme_panel() +
    theme(axis.text.x = element_text(angle = 35, hjust = 1)),
  "robust_pair_count_per_target", 6.8, 4.6,
  "Number of robust virtual KO-supported cell contexts per target", "supporting"
)

outputs[[length(outputs) + 1]] <- save_plot(
  priority %>%
    mutate(
      updated_priority_rank_after_strict_KO = as_num(updated_priority_rank_after_strict_KO),
      score = max(updated_priority_rank_after_strict_KO, na.rm = TRUE) + 1 - updated_priority_rank_after_strict_KO,
      priority_display = case_when(
        updated_priority_level_after_strict_KO == "top_priority_target" ~ "Top priority",
        updated_priority_level_after_strict_KO == "high_priority_target" ~ "High priority",
        TRUE ~ "Other"
      ),
      gene = factor(gene, levels = rev(gene[order(updated_priority_rank_after_strict_KO)]))
    ) %>%
    ggplot(aes(score, gene, fill = priority_display)) +
    geom_col(width = 0.72, color = "white", linewidth = 0.2) +
    geom_text(aes(label = paste0("#", updated_priority_rank_after_strict_KO)), hjust = -0.15, size = 3.3) +
    scale_fill_manual(values = c("Top priority" = "#C51B1D", "High priority" = "#B97A1A", "Other" = "#737B8A")) +
    scale_x_continuous(expand = expansion(mult = c(0, 0.15))) +
    labs(title = "Target priority after strict virtual KO", subtitle = "Ranking after computational robustness recheck", x = "Rank-derived priority score", y = NULL, fill = "Priority") +
    theme_panel(),
  "target_priority_after_strict_virtual_KO", 7.0, 4.5,
  "Strict virtual KO-updated target priority", "main"
)

not_ready <- readiness_plot %>% filter(!ready_for_strict_virtual_KO)
outputs[[length(outputs) + 1]] <- save_plot(
  ggplot(not_ready, aes(gene, target_detection_rate, fill = celltype)) +
    geom_col(width = 0.68, color = "white", linewidth = 0.2) +
    geom_hline(yintercept = 0.05, linetype = "dashed", color = "#64748B") +
    geom_text(aes(label = sprintf("%.1f%%", 100 * target_detection_rate)), vjust = -0.35, size = 3.2) +
    scale_y_continuous(labels = function(x) paste0(round(100 * x), "%"), expand = expansion(mult = c(0, 0.18))) +
    labs(title = "Low-detection pairs excluded from strict virtual KO support", subtitle = "Dashed line marks the 5% detection threshold", x = NULL, y = "Target detection rate", fill = "Cell type") +
    theme_panel(),
  "low_detection_pairs_excluded", 6.2, 4.2,
  "Low-detection EPHA3/PDE7B pairs not used as virtual KO support", "supporting"
)

outputs[[length(outputs) + 1]] <- copy_existing(
  file.path(repo_root, "results", "figures", "virtual_perturbation", "top_target_virtual_perturbation_network_summary.pdf"),
  file.path(repo_root, "results", "figures", "virtual_perturbation", "top_target_virtual_perturbation_network_summary.png"),
  "downstream_response_network_summary",
  "Existing downstream response network summary, useful as an optional network-style panel",
  "optional"
)

outputs_df <- bind_rows(outputs)
write.csv(outputs_df, file.path(table_dir, "virtual_KO_composable_panels_no_letters_files.csv"), row.names = FALSE)

cards <- paste(vapply(seq_len(nrow(outputs_df)), function(i) {
  row <- outputs_df[i, ]
  paste0(
    '<section class="card ', row$priority, '"><img src="', to_url(row$png_path), '">',
    '<div class="body"><h2>', gsub("_", " ", row$stem), '</h2>',
    '<p>', row$role, '</p>',
    '<p><span class="badge">', row$priority, '</span> ',
    '<a href="', to_url(row$pdf_path), '">Open PDF</a> · <a href="', to_url(row$png_path), '">Open PNG</a></p></div></section>'
  )
}, character(1)), collapse = "\n")

html <- paste0(
  '<!doctype html><html><head><meta charset="utf-8"><title>Virtual KO composable panels</title>',
  '<style>body{font-family:Arial,sans-serif;background:#f7fafc;color:#111827;margin:0;padding:28px}h1{margin:0 0 8px}.sub{color:#4b5563;margin-bottom:20px}.note{background:#fff7ed;border:1px solid #fed7aa;border-radius:10px;padding:14px 18px;margin-bottom:22px}.card{background:white;border:1px solid #e5e7eb;border-radius:10px;margin:0 0 22px;overflow:hidden;box-shadow:0 1px 4px rgba(15,23,42,.08)}img{width:100%;max-height:780px;object-fit:contain;background:white;border-bottom:1px solid #e5e7eb}.body{padding:16px 18px}h2{font-size:20px;margin:0 0 8px}p{font-size:16px;line-height:1.55;color:#334155}a{color:#00796b;font-weight:bold;text-decoration:none}.badge{display:inline-block;border:1px solid #a7f3d0;color:#00796b;background:#ecfdf5;border-radius:999px;padding:3px 10px;margin-right:10px}.optional .badge,.supporting .badge{border-color:#cbd5e1;color:#475569;background:#f8fafc}</style>',
  '</head><body><h1>Virtual KO composable panels without panel letters</h1>',
  '<div class="sub">Individual result panels that can be combined later. No panel titles contain A/B/C/D labels.</div>',
  '<div class="note"><b>Boundary:</b> computational virtual KO/knockdown prediction only; no experimental knockout, no wet-lab validation, and no mechanistic-inference claim.</div>',
  cards,
  '</body></html>'
)
writeLines(html, file.path(index_dir, "virtual_KO_composable_panels_no_letters_index.html"))

writeLines(c(
  paste0("Generated at: ", format(Sys.time(), "%Y-%m-%d %H:%M:%S")),
  paste0("Output directory: ", out_dir),
  paste0("Panel count: ", nrow(outputs_df)),
  "Titles intentionally omit A/B/C/D panel letters.",
  "Recommended composition pool: main + supporting panels; optional downstream network can be used if layout permits."
), file.path(log_dir, "virtual_KO_composable_panels_no_letters_log.txt"))

message("Virtual KO composable panels generated without panel-letter titles.")

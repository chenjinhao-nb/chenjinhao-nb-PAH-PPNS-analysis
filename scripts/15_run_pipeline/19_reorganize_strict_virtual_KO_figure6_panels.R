options(repos = c(CRAN = "https://cloud.r-project.org"))

suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(tidyr)
  library(patchwork)
})

repo_root <- normalizePath(".", winslash = "/", mustWork = TRUE)
out_dir <- file.path(repo_root, "results", "publication_panels", "Figure6_reorganized")
fig_dir <- file.path(repo_root, "results", "publication_figures", "main_figures")
table_dir <- file.path(repo_root, "results", "tables")
index_dir <- file.path(repo_root, "results", "figure_indexes")
log_dir <- file.path(repo_root, "results", "logs")
for (d in c(out_dir, fig_dir, table_dir, index_dir, log_dir)) {
  if (!dir.exists(d)) dir.create(d, recursive = TRUE, showWarnings = FALSE)
}

read_csv_safe <- function(path) {
  if (!file.exists(path)) stop("Missing input: ", path, call. = FALSE)
  read.csv(path, stringsAsFactors = FALSE, check.names = FALSE)
}

as_num <- function(x) suppressWarnings(as.numeric(x))
as_bool <- function(x) {
  x <- tolower(as.character(x))
  x %in% c("true", "t", "1", "yes")
}

save_panel <- function(plot, stem, width = 7.2, height = 5.0) {
  pdf_path <- file.path(out_dir, paste0(stem, ".pdf"))
  png_path <- file.path(out_dir, paste0(stem, ".png"))
  ggsave(pdf_path, plot, width = width, height = height, units = "in", device = "pdf")
  ggsave(png_path, plot, width = width, height = height, units = "in", dpi = 320)
  data.frame(panel_file = basename(pdf_path), pdf_path = pdf_path, png_path = png_path, stringsAsFactors = FALSE)
}

theme_pub <- function(base_size = 10.5) {
  theme_minimal(base_size = base_size) +
    theme(
      plot.title = element_text(face = "bold", color = "#111827", size = base_size + 2),
      plot.subtitle = element_text(color = "#4B5563", size = base_size - 0.5, margin = margin(b = 7)),
      axis.text = element_text(color = "#1F2937"),
      axis.title = element_text(color = "#374151"),
      panel.grid.minor = element_blank(),
      legend.title = element_text(face = "bold"),
      legend.position = "bottom",
      plot.margin = margin(8, 12, 8, 8)
    )
}

readiness <- read_csv_safe(file.path(table_dir, "strict_virtual_KO_input_recheck_by_pair.csv"))
robust <- read_csv_safe(file.path(table_dir, "strict_virtual_KO_robustness_summary.csv"))
priority <- read_csv_safe(file.path(table_dir, "final_target_priority_with_strict_virtual_KO.csv"))

gene_order <- c("S100A9", "VCAM1", "NT5E", "CSF3R", "LTBP1", "ACSS2", "TBX3", "EPHA3", "PDE7B")
cell_order <- c("Endothelial cells", "Fibroblasts", "Macrophages/Monocytes", "Smooth muscle cells")
module_labels <- c(
  ECM = "ECM",
  inflammation = "Inflammation",
  vascular_activation = "Vascular",
  oxidative_metabolic = "Ox/metabolic",
  PPNS = "PPNS"
)
module_colors <- c(
  "ECM" = "#2F6FB0",
  "Inflammation" = "#B94E48",
  "Vascular" = "#008C7A",
  "Ox/metabolic" = "#B97A1A"
)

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

pA <- ggplot(readiness_plot, aes(celltype, gene, fill = status)) +
  geom_tile(color = "white", linewidth = 0.7, width = 0.96, height = 0.86) +
  geom_text(aes(label = ifelse(ready_for_strict_virtual_KO, sprintf("%.1f%%", 100 * target_detection_rate), "low")), size = 3.1, color = "#111827") +
  scale_fill_manual(values = c(
    "Robust prediction" = "#1B9E77",
    "Tested, not robust" = "#DDE7EF",
    "Not ready (<5% detection)" = "#E5E7EB"
  ), drop = FALSE) +
  labs(
    title = "A. Strict virtual KO testable pairs",
    subtitle = "Tiles show target-celltype readiness; numbers are target detection rates",
    x = NULL, y = NULL, fill = "Pair status"
  ) +
  theme_pub() +
  theme(axis.text.x = element_text(angle = 35, hjust = 1), panel.grid.major = element_blank())

robust_plot <- robust %>%
  filter(robustness_level == "robust_virtual_prediction") %>%
  mutate(
    PPNS_delta_mean = as_num(PPNS_delta_mean),
    PPNS_delta_sd = as_num(PPNS_delta_sd),
    module_reversal_score_mean = as_num(module_reversal_score_mean),
    pair = paste(gene, celltype, sep = " / "),
    module_display = recode(target_related_module, !!!module_labels),
    pair = factor(pair, levels = pair[order(PPNS_delta_mean)])
  )

pB <- ggplot(robust_plot, aes(PPNS_delta_mean, pair, color = module_display)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "#64748B") +
  geom_errorbarh(aes(xmin = PPNS_delta_mean - PPNS_delta_sd, xmax = PPNS_delta_mean + PPNS_delta_sd), height = 0.18, linewidth = 0.55, color = "#111827") +
  geom_point(size = 2.6) +
  scale_color_manual(values = module_colors, na.value = "#737B8A") +
  labs(
    title = "B. Predicted PPNS reduction",
    subtitle = "Mean +/- SD across repeated seeds for robust gene-celltype pairs",
    x = "Predicted PPNS delta after virtual KO",
    y = NULL,
    color = "Most affected module"
  ) +
  guides(color = guide_legend(nrow = 2, byrow = TRUE)) +
  theme_pub() +
  theme(legend.text = element_text(size = 9), legend.key.width = unit(0.5, "cm"))

pC <- robust_plot %>%
  mutate(pair = factor(pair, levels = pair[order(module_reversal_score_mean)])) %>%
  ggplot(aes(module_reversal_score_mean, pair, fill = module_display)) +
  geom_col(width = 0.72, color = "white", linewidth = 0.2) +
  geom_text(aes(label = sprintf("%.2f", module_reversal_score_mean)), hjust = -0.12, size = 3.1, color = "#111827") +
  scale_fill_manual(values = module_colors, na.value = "#737B8A") +
  scale_x_continuous(expand = expansion(mult = c(0, 0.13))) +
  labs(
    title = "C. Module reversal score",
    subtitle = "Higher values indicate stronger predicted reversal of disease modules",
    x = "Mean module reversal score",
    y = NULL,
    fill = "Most affected module"
  ) +
  guides(fill = guide_legend(nrow = 2, byrow = TRUE)) +
  theme_pub() +
  theme(legend.text = element_text(size = 9), legend.key.width = unit(0.5, "cm"))

module_long <- robust %>%
  filter(robustness_level == "robust_virtual_prediction") %>%
  mutate(pair = paste(gene, celltype, sep = " / ")) %>%
  transmute(
    pair,
    ECM = as_num(ECM_delta_mean),
    Inflammation = as_num(inflammation_delta_mean),
    `Vascular activation` = as_num(vascular_activation_delta_mean),
    `Oxidative/metabolic` = as_num(oxidative_metabolic_delta_mean)
  ) %>%
  pivot_longer(-pair, names_to = "module", values_to = "mean_delta")

pair_order_module <- robust_plot$pair[order(robust_plot$module_reversal_score_mean)]
module_long$pair <- factor(module_long$pair, levels = pair_order_module)
module_long$module <- factor(module_long$module, levels = c("ECM", "Inflammation", "Vascular activation", "Oxidative/metabolic"))

pD <- ggplot(module_long, aes(module, pair, fill = mean_delta)) +
  geom_tile(color = "white", linewidth = 0.55) +
  scale_fill_gradient2(
    low = "#2F6FB0", mid = "white", high = "#B97A1A",
    midpoint = 0, name = "Mean delta",
    limits = c(min(module_long$mean_delta, na.rm = TRUE), max(abs(module_long$mean_delta), na.rm = TRUE))
  ) +
  labs(
    title = "D. Predicted module changes",
    subtitle = "Repeated-seed mean module deltas for robust gene-celltype pairs",
    x = NULL, y = NULL
  ) +
  theme_pub() +
  theme(axis.text.x = element_text(angle = 35, hjust = 1), panel.grid.major = element_blank())

priority_plot <- priority %>%
  mutate(
    updated_priority_rank_after_strict_KO = as_num(updated_priority_rank_after_strict_KO),
    score = max(updated_priority_rank_after_strict_KO, na.rm = TRUE) + 1 - updated_priority_rank_after_strict_KO,
    priority_display = case_when(
      updated_priority_level_after_strict_KO == "top_priority_target" ~ "Top priority",
      updated_priority_level_after_strict_KO == "high_priority_target" ~ "High priority",
      TRUE ~ "Other"
    ),
    gene = factor(gene, levels = rev(gene[order(updated_priority_rank_after_strict_KO)]))
  )

pE <- ggplot(priority_plot, aes(score, gene, fill = priority_display)) +
  geom_col(width = 0.72, color = "white", linewidth = 0.2) +
  geom_text(aes(label = paste0("#", updated_priority_rank_after_strict_KO)), hjust = -0.15, size = 3.3, color = "#111827") +
  scale_fill_manual(values = c("Top priority" = "#C51B1D", "High priority" = "#B97A1A", "Other" = "#737B8A")) +
  scale_x_continuous(expand = expansion(mult = c(0, 0.15))) +
  labs(
    title = "E. Target priority after strict virtual KO",
    subtitle = "Ranking after computational robustness recheck",
    x = "Rank-derived priority score",
    y = NULL,
    fill = "Priority"
  ) +
  theme_pub()

outputs <- bind_rows(
  save_panel(pA, "Figure6_A_strict_virtual_KO_testable_pairs", 7.4, 5.0),
  save_panel(pB, "Figure6_B_strict_virtual_KO_PPNS_delta", 7.6, 5.3),
  save_panel(pC, "Figure6_C_strict_virtual_KO_module_reversal", 7.6, 5.3),
  save_panel(pD, "Figure6_D_strict_virtual_KO_module_delta", 7.6, 5.3),
  save_panel(pE, "Figure6_E_strict_virtual_KO_target_priority", 7.0, 4.5)
)

combined <- ((pA | pB) / (pC | pD) / pE) +
  plot_layout(heights = c(1, 1, 0.75)) +
  plot_annotation(
    title = "Figure 6. Strict computational virtual KO prioritizes PAH niche targets",
    subtitle = "All panels are computational predictions; no experimental knockout or knockdown was performed.",
    theme = theme(
      plot.title = element_text(face = "bold", size = 16, color = "#111827"),
      plot.subtitle = element_text(size = 11, color = "#4B5563")
    )
  )

combined_pdf <- file.path(fig_dir, "Figure6_strict_virtual_KO_reorganized.pdf")
combined_png <- file.path(fig_dir, "Figure6_strict_virtual_KO_reorganized.png")
ggsave(combined_pdf, combined, width = 15.5, height = 16.5, units = "in", device = "pdf")
ggsave(combined_png, combined, width = 15.5, height = 16.5, units = "in", dpi = 260)

panel_plan <- data.frame(
  article_panel = c("Figure6A", "Figure6B", "Figure6C", "Figure6D", "Figure6E"),
  recommended_order = 1:5,
  file = outputs$panel_file,
  use_in_main_figure = TRUE,
  role = c(
    "Strict virtual KO eligibility and robustness map",
    "Predicted PPNS score reduction after strict virtual KO",
    "Module-level reversal strength",
    "Module-specific predicted deltas",
    "Final target priority after strict virtual KO recheck"
  ),
  interpretation = c(
    "Shows which target-celltype pairs are testable and which are robust; EPHA3/PDE7B are not ready because detection is below 5%.",
    "Highlights strongest predicted PPNS reduction, especially S100A9 in macrophages/monocytes and LTBP1 in fibroblast/smooth muscle contexts.",
    "Summarizes whether a perturbation has meaningful predicted module-reversal strength.",
    "Shows whether ECM, inflammation, vascular activation, or oxidative/metabolic modules are predicted to decrease.",
    "Places strict virtual KO evidence back into target prioritization without claiming experimental validation."
  ),
  manuscript_boundary = "computational virtual KO only; no wet-lab knockout/knockdown; no experimental validation",
  stringsAsFactors = FALSE
)

write.csv(panel_plan, file.path(table_dir, "Figure6_strict_virtual_KO_reorganized_panel_plan.csv"), row.names = FALSE)
write.csv(outputs, file.path(table_dir, "Figure6_strict_virtual_KO_reorganized_output_files.csv"), row.names = FALSE)

to_url <- function(path) paste0("file:///", gsub("\\\\", "/", normalizePath(path, winslash = "/", mustWork = FALSE)))
cards <- paste(vapply(seq_len(nrow(panel_plan)), function(i) {
  stem <- sub("\\.pdf$", "", panel_plan$file[i])
  png <- file.path(out_dir, paste0(stem, ".png"))
  pdf <- file.path(out_dir, panel_plan$file[i])
  paste0(
    '<section class="card"><img src="', to_url(png), '">',
    '<div class="body"><h2>', panel_plan$article_panel[i], ': ', panel_plan$role[i], '</h2>',
    '<p>', panel_plan$interpretation[i], '</p>',
    '<p><a href="', to_url(pdf), '">Open PDF</a> · <a href="', to_url(png), '">Open PNG</a></p></div></section>'
  )
}, character(1)), collapse = "\n")

html <- paste0(
  '<!doctype html><html><head><meta charset="utf-8"><title>Figure6 strict virtual KO reorganized panels</title>',
  '<style>body{font-family:Arial,sans-serif;background:#f7fafc;color:#111827;margin:0;padding:28px}h1{margin:0 0 8px}.sub{color:#4b5563;margin-bottom:24px}.card{background:white;border:1px solid #e5e7eb;border-radius:10px;margin:0 0 22px;overflow:hidden;box-shadow:0 1px 4px rgba(15,23,42,.08)}img{width:100%;max-height:760px;object-fit:contain;background:white;border-bottom:1px solid #e5e7eb}.body{padding:16px 18px}h2{font-size:20px;margin:0 0 8px}p{font-size:16px;line-height:1.55;color:#334155}a{color:#00796b;font-weight:bold;text-decoration:none}.boundary{padding:14px 18px;background:#fff7ed;border:1px solid #fed7aa;border-radius:10px;margin-bottom:22px}</style>',
  '</head><body><h1>Figure 6 reorganized: strict computational virtual KO</h1>',
  '<div class="sub">Recommended main-text order for the virtual KO module. Old input-only or text-only panels should be kept as supplementary QC, not as the main article logic.</div>',
  '<div class="boundary"><b>Boundary:</b> computational virtual KO / knockdown prediction only; no experimental knockout, no wet-lab validation, and no experimental validation claim.</div>',
  cards,
  '<section class="card"><div class="body"><h2>Optional combined layout</h2><p><a href="', to_url(combined_pdf), '">Open combined PDF</a> · <a href="', to_url(combined_png), '">Open combined PNG</a></p></div></section>',
  '</body></html>'
)
writeLines(html, file.path(index_dir, "Figure6_strict_virtual_KO_reorganized_index.html"))

writeLines(c(
  paste0("Generated at: ", format(Sys.time(), "%Y-%m-%d %H:%M:%S")),
  paste0("Individual panel directory: ", out_dir),
  paste0("Combined figure: ", combined_pdf),
  paste0("Panel plan: ", file.path(table_dir, "Figure6_strict_virtual_KO_reorganized_panel_plan.csv")),
  "Recommended main Figure6 panels: A testable pairs; B PPNS delta; C module reversal; D module delta; E final priority.",
  "Downgrade old input-only/seed-count/text-boundary panels to supplementary material."
), file.path(log_dir, "Figure6_strict_virtual_KO_reorganized_log.txt"))

message("Reorganized strict virtual KO Figure6 panels generated.")

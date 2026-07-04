source(file.path("scripts", "00_setup", "utils_io.R"))

config <- read_config()
tables_dir <- path_from_config(config, "tables")
figures_root <- path_from_config(config, "figures")
logs_dir <- path_from_config(config, "logs")
ensure_dir(tables_dir)
ensure_dir(figures_root)
ensure_dir(logs_dir)

virtual_dir <- file.path(figures_root, "virtual_perturbation")
strict_dir <- file.path(figures_root, "strict_virtual_KO")
comm_dir <- file.path(figures_root, "exploratory_communication")
source_dir <- file.path(figures_root, "source_data_redrawn")
ensure_dir(virtual_dir)
ensure_dir(strict_dir)
ensure_dir(comm_dir)
ensure_dir(source_dir)

log_file <- file.path(logs_dir, "redraw_virtual_KO_communication_figures_log.txt")
if (file.exists(log_file)) file.remove(log_file)
log_step <- function(...) log_message(paste(..., collapse = ""), log_file)

required <- c("ggplot2", "dplyr", "tidyr", "igraph", "ggraph", "grid")
for (pkg in required) require_package(pkg)
suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(tidyr)
  library(igraph)
  library(ggraph)
})

theme_pub <- function(base_size = 9) {
  theme_minimal(base_size = base_size) +
    theme(
      panel.grid.minor = element_blank(),
      panel.grid.major = element_line(linewidth = 0.18, color = "#E5E7EB"),
      axis.title = element_text(color = "#111827"),
      axis.text = element_text(color = "#374151"),
      plot.title = element_text(face = "bold", color = "#111827", size = base_size + 1),
      plot.subtitle = element_text(color = "#4B5563", size = base_size - 1),
      legend.title = element_text(size = base_size - 1),
      legend.text = element_text(size = base_size - 1),
      strip.text = element_text(face = "bold", color = "#111827")
    )
}

save_plot_pair <- function(plot, path_base, width = 7.2, height = 5.2) {
  ggplot2::ggsave(paste0(path_base, ".pdf"), plot = plot, width = width, height = height,
                  units = "in", device = grDevices::cairo_pdf, bg = "white")
  ggplot2::ggsave(paste0(path_base, ".png"), plot = plot, width = width, height = height,
                  units = "in", dpi = 400, bg = "white")
}

safe_csv <- function(path) {
  read_csv_if_exists(file.path(tables_dir, path))
}

as_bool <- function(x) tolower(trimws(as.character(x))) %in% c("true", "t", "1", "yes", "y")
num <- function(x) suppressWarnings(as.numeric(x))
short_pair <- function(g, c) paste(g, c, sep = " / ")

inventory <- list()
record <- function(module, figure_name, pdf_path, png_path, source_path, plot_type) {
  inventory[[length(inventory) + 1]] <<- data.frame(
    module = module,
    figure_name = figure_name,
    pdf_path = normalizePath(pdf_path, winslash = "/", mustWork = FALSE),
    png_path = normalizePath(png_path, winslash = "/", mustWork = FALSE),
    source_data_path = normalizePath(source_path, winslash = "/", mustWork = FALSE),
    plot_type = plot_type,
    redrawn_from_existing_results = TRUE,
    formal_analysis_rerun = FALSE,
    stringsAsFactors = FALSE
  )
}

write_source <- function(df, name) {
  path <- file.path(source_dir, paste0(name, "_source_data.csv"))
  safe_write_csv(df, path)
  path
}

# Virtual perturbation figures.
qc <- safe_csv("virtual_perturbation_input_QC_by_gene_celltype.csv")
prediction <- safe_csv("virtual_knockdown_prediction_results.csv")
module_changes <- safe_csv("virtual_knockdown_module_score_changes.csv")
downstream <- safe_csv("virtual_knockdown_downstream_genes.csv")
integrated <- safe_csv("final_target_priority_with_virtual_perturbation.csv")

if (nrow(qc)) {
  qc_plot <- qc %>%
    mutate(
      gene = toupper(gene),
      celltype = gsub("_", " ", celltype),
      ready = as_bool(ready_for_virtual_perturbation)
    )
  p <- ggplot(qc_plot, aes(celltype, gene, fill = ready)) +
    geom_tile(color = "white", linewidth = 0.5) +
    geom_point(aes(size = num(target_detection_rate)), shape = 21, color = "#111827", stroke = 0.15) +
    scale_fill_manual(values = c("FALSE" = "#F3F4F6", "TRUE" = "#2C7FB8"), name = "Ready") +
    scale_size_continuous(name = "Detection rate", range = c(1.2, 4.2)) +
    labs(title = "Virtual perturbation target-celltype readiness",
         subtitle = "Tile fill shows eligible pairs; point size shows target detection rate",
         x = NULL, y = NULL) +
    theme_pub() +
    theme(axis.text.x = element_text(angle = 35, hjust = 1))
  base <- file.path(virtual_dir, "virtual_perturbation_ready_targets_heatmap")
  save_plot_pair(p, base)
  src <- write_source(qc_plot, "virtual_perturbation_ready_targets_heatmap")
  record("virtual_perturbation", "virtual_perturbation_ready_targets_heatmap", paste0(base, ".pdf"), paste0(base, ".png"), src, "target-celltype readiness heatmap")
}

if (nrow(prediction)) {
  pred_plot <- prediction %>%
    mutate(pair = short_pair(toupper(target_gene), celltype),
           predicted_PPNS_delta = num(predicted_PPNS_delta),
           direction = ifelse(predicted_PPNS_delta < 0, "Predicted decrease", "Predicted increase")) %>%
    arrange(predicted_PPNS_delta) %>%
    mutate(pair = factor(pair, levels = pair))
  p <- ggplot(pred_plot, aes(pair, predicted_PPNS_delta, fill = direction)) +
    geom_col(width = 0.72) +
    geom_hline(yintercept = 0, linetype = 2, linewidth = 0.3, color = "#374151") +
    coord_flip() +
    scale_fill_manual(values = c("Predicted decrease" = "#2C7FB8", "Predicted increase" = "#D95F02"), name = NULL) +
    labs(title = "Virtual knockdown predicted PPNS delta",
         subtitle = "Each bar is an existing gene-celltype prediction",
         x = NULL, y = "Predicted PPNS delta") +
    theme_pub()
  base <- file.path(virtual_dir, "virtual_knockdown_PPNS_delta_barplot")
  save_plot_pair(p, base, width = 7.2, height = 6.5)
  src <- write_source(pred_plot, "virtual_knockdown_PPNS_delta_barplot")
  record("virtual_perturbation", "virtual_knockdown_PPNS_delta_barplot", paste0(base, ".pdf"), paste0(base, ".png"), src, "signed delta barplot")
}

if (nrow(module_changes)) {
  mod_long <- module_changes %>%
    mutate(pair = short_pair(toupper(target_gene), celltype)) %>%
    select(pair, PPNS_delta, ECM_delta, inflammation_delta, vascular_activation_delta, oxidative_metabolic_delta) %>%
    pivot_longer(-pair, names_to = "module", values_to = "delta") %>%
    mutate(module = gsub("_delta", "", module), delta = num(delta))
  p <- ggplot(mod_long, aes(module, pair, fill = delta)) +
    geom_tile(color = "white", linewidth = 0.35) +
    scale_fill_gradient2(low = "#2C7FB8", mid = "white", high = "#D95F02", midpoint = 0, name = "Predicted delta") +
    labs(title = "Virtual knockdown module delta heatmap",
         subtitle = "Module-level predicted changes from existing virtual perturbation outputs",
         x = NULL, y = NULL) +
    theme_pub() +
    theme(axis.text.x = element_text(angle = 35, hjust = 1))
  base <- file.path(virtual_dir, "virtual_knockdown_module_delta_heatmap")
  save_plot_pair(p, base, width = 7.4, height = 6.5)
  src <- write_source(mod_long, "virtual_knockdown_module_delta_heatmap")
  record("virtual_perturbation", "virtual_knockdown_module_delta_heatmap", paste0(base, ".pdf"), paste0(base, ".png"), src, "module delta heatmap")
}

if (nrow(downstream)) {
  top_targets <- if (nrow(integrated)) head(toupper(integrated$gene), 6) else head(unique(toupper(downstream$target_gene)), 6)
  edges <- downstream %>%
    mutate(target_gene = toupper(target_gene), downstream_gene = toupper(downstream_gene),
           Z = num(Z), p_adj = pmax(num(p_adj), .Machine$double.xmin),
           edge_score = pmin(12, -log10(p_adj))) %>%
    filter(target_gene %in% top_targets, downstream_gene != target_gene) %>%
    group_by(target_gene) %>%
    arrange(desc(abs(Z)), .by_group = TRUE) %>%
    slice_head(n = 8) %>%
    ungroup() %>%
    transmute(from = target_gene, to = downstream_gene, Z = Z, edge_score = edge_score)
  if (nrow(edges)) {
    nodes <- data.frame(name = unique(c(edges$from, edges$to)), stringsAsFactors = FALSE) %>%
      mutate(node_type = ifelse(name %in% top_targets, "Target", "Predicted downstream gene"))
    graph <- igraph::graph_from_data_frame(edges, vertices = nodes, directed = TRUE)
    p <- ggraph(graph, layout = "fr") +
      geom_edge_link(aes(width = edge_score, color = Z), alpha = 0.62,
                     arrow = grid::arrow(length = grid::unit(2.0, "mm"), type = "closed"),
                     end_cap = circle(2.5, "mm")) +
      geom_node_point(aes(fill = node_type, size = node_type), shape = 21, color = "white", stroke = 0.35) +
      geom_node_text(aes(label = name), repel = TRUE, size = 2.6, color = "#111827") +
      scale_edge_color_gradient2(low = "#2C7FB8", mid = "#CBD5E1", high = "#D95F02", midpoint = 0, name = "Z") +
      scale_edge_width(range = c(0.25, 1.8), name = "-log10(adj. p)") +
      scale_fill_manual(values = c("Target" = "#B91C1C", "Predicted downstream gene" = "#2563EB"), name = NULL) +
      scale_size_manual(values = c("Target" = 5.2, "Predicted downstream gene" = 3.0), guide = "none") +
      labs(title = "Virtual knockdown downstream response network",
           subtitle = "Edges connect prioritized targets to top predicted downstream genes") +
      theme_void(base_size = 9) +
      theme(plot.title = element_text(face = "bold", color = "#111827"),
            plot.subtitle = element_text(color = "#4B5563"),
            legend.position = "right")
    base <- file.path(virtual_dir, "top_target_virtual_perturbation_network_summary")
    save_plot_pair(p, base, width = 8.2, height = 6.2)
    src <- write_source(edges, "top_target_virtual_perturbation_network_summary")
    record("virtual_perturbation", "top_target_virtual_perturbation_network_summary", paste0(base, ".pdf"), paste0(base, ".png"), src, "target-downstream network")
  }
}

if (nrow(integrated)) {
  int_plot <- integrated %>%
    mutate(gene = toupper(gene),
           updated_priority_score = num(updated_priority_score),
           gene = factor(gene, levels = gene[order(updated_priority_score)]))
  p <- ggplot(int_plot, aes(gene, updated_priority_score, fill = updated_priority_level)) +
    geom_col(width = 0.72) +
    coord_flip() +
    scale_fill_manual(values = c(top_priority_target = "#B91C1C", medium_priority_target = "#D97706", exploratory_target = "#64748B"), name = "Priority") +
    labs(title = "Priority score after virtual perturbation",
         subtitle = "Existing target-prioritization score updated with computational perturbation evidence",
         x = NULL, y = "Updated priority score") +
    theme_pub()
  base <- file.path(virtual_dir, "final_target_priority_with_virtual_perturbation_barplot")
  save_plot_pair(p, base)
  src <- write_source(int_plot, "final_target_priority_with_virtual_perturbation_barplot")
  record("virtual_perturbation", "final_target_priority_with_virtual_perturbation_barplot", paste0(base, ".pdf"), paste0(base, ".png"), src, "priority barplot")
}

# Strict virtual KO figures.
rob <- safe_csv("strict_virtual_KO_robustness_summary.csv")
repeated <- safe_csv("strict_virtual_KO_repeated_seed_results.csv")
final_strict <- safe_csv("final_target_priority_with_strict_virtual_KO.csv")

if (nrow(repeated)) {
  rep_plot <- repeated %>%
    mutate(pair = short_pair(toupper(gene), celltype),
           predicted_PPNS_delta = num(predicted_PPNS_delta)) %>%
    group_by(pair) %>%
    mutate(med = median(predicted_PPNS_delta, na.rm = TRUE)) %>%
    ungroup() %>%
    mutate(pair = factor(pair, levels = unique(pair[order(med)])))
  p <- ggplot(rep_plot, aes(pair, predicted_PPNS_delta)) +
    geom_hline(yintercept = 0, linetype = 2, linewidth = 0.3, color = "#4B5563") +
    geom_boxplot(fill = "#BFDBFE", color = "#1F2937", outlier.shape = NA, width = 0.58) +
    geom_jitter(aes(color = factor(seed)), width = 0.13, height = 0, size = 1.1, alpha = 0.7, show.legend = FALSE) +
    coord_flip() +
    labs(title = "Strict virtual KO PPNS delta across repeated seeds",
         subtitle = "Boxplots show repeated-seed prediction stability for each gene-celltype pair",
         x = NULL, y = "Predicted PPNS delta") +
    theme_pub()
  base <- file.path(strict_dir, "strict_virtual_KO_PPNS_delta_seed_stability")
  save_plot_pair(p, base, width = 7.4, height = 6.4)
  src <- write_source(rep_plot, "strict_virtual_KO_PPNS_delta_seed_stability")
  record("strict_virtual_KO", "strict_virtual_KO_PPNS_delta_seed_stability", paste0(base, ".pdf"), paste0(base, ".png"), src, "seed stability boxplot")
}

if (nrow(rob)) {
  rob_ready <- rob %>% filter(robustness_level != "not_ready") %>% mutate(pair = short_pair(toupper(gene), celltype))
  mod_cols <- intersect(c("PPNS_delta_mean", "ECM_delta_mean", "inflammation_delta_mean", "vascular_activation_delta_mean"), names(rob_ready))
  if (nrow(rob_ready) && length(mod_cols)) {
    rob_long <- rob_ready %>%
      select(pair, all_of(mod_cols)) %>%
      pivot_longer(-pair, names_to = "module", values_to = "delta") %>%
      mutate(module = gsub("_delta_mean", "", module), delta = num(delta))
    p <- ggplot(rob_long, aes(module, pair, fill = delta)) +
      geom_tile(color = "white", linewidth = 0.35) +
      scale_fill_gradient2(low = "#2C7FB8", mid = "white", high = "#D95F02", midpoint = 0, name = "Mean delta") +
      labs(title = "Strict virtual KO module delta means",
           subtitle = "Repeated-seed mean changes for each tested gene-celltype pair",
           x = NULL, y = NULL) +
      theme_pub() +
      theme(axis.text.x = element_text(angle = 35, hjust = 1))
    base <- file.path(strict_dir, "strict_virtual_KO_module_delta_heatmap")
    save_plot_pair(p, base, width = 7.2, height = 6.0)
    src <- write_source(rob_long, "strict_virtual_KO_module_delta_heatmap")
    record("strict_virtual_KO", "strict_virtual_KO_module_delta_heatmap", paste0(base, ".pdf"), paste0(base, ".png"), src, "module delta heatmap")
  }
  bar_df <- rob %>%
    mutate(pair = short_pair(toupper(gene), celltype),
           module_reversal_score_mean = num(module_reversal_score_mean),
           pair = factor(pair, levels = pair[order(module_reversal_score_mean)]))
  p <- ggplot(bar_df, aes(pair, module_reversal_score_mean, fill = robustness_level)) +
    geom_col(width = 0.72) +
    coord_flip() +
    scale_fill_manual(values = c(robust_virtual_prediction = "#1B9E77", suggestive_virtual_prediction = "#7570B3",
                                 unstable_virtual_prediction = "#D95F02", not_ready = "#D1D5DB"), name = "Robustness") +
    labs(title = "Strict virtual KO robustness score",
         subtitle = "Mean module reversal score stratified by robustness class",
         x = NULL, y = "Module reversal score mean") +
    theme_pub()
  base <- file.path(strict_dir, "strict_virtual_KO_robustness_score_barplot")
  save_plot_pair(p, base)
  src <- write_source(bar_df, "strict_virtual_KO_robustness_score_barplot")
  record("strict_virtual_KO", "strict_virtual_KO_robustness_score_barplot", paste0(base, ".pdf"), paste0(base, ".png"), src, "robustness barplot")

  matrix_df <- rob %>%
    mutate(gene = toupper(gene), celltype = as.character(celltype),
           robustness_level = factor(robustness_level,
                                     levels = c("not_ready", "unstable_virtual_prediction", "suggestive_virtual_prediction", "robust_virtual_prediction")))
  p <- ggplot(matrix_df, aes(celltype, gene, fill = robustness_level)) +
    geom_tile(color = "white", linewidth = 0.5) +
    scale_fill_manual(values = c(not_ready = "#F3F4F6", unstable_virtual_prediction = "#FDB863",
                                 suggestive_virtual_prediction = "#B2ABD2", robust_virtual_prediction = "#1B9E77"),
                      drop = FALSE, name = "Robustness") +
    labs(title = "Strict virtual KO target-celltype robustness matrix",
         subtitle = "Tile color shows repeated-seed robustness category",
         x = NULL, y = NULL) +
    theme_pub() +
    theme(axis.text.x = element_text(angle = 35, hjust = 1))
  base <- file.path(strict_dir, "strict_virtual_KO_target_celltype_matrix")
  save_plot_pair(p, base)
  src <- write_source(matrix_df, "strict_virtual_KO_target_celltype_matrix")
  record("strict_virtual_KO", "strict_virtual_KO_target_celltype_matrix", paste0(base, ".pdf"), paste0(base, ".png"), src, "target-celltype matrix")
}

if (nrow(final_strict)) {
  final_plot <- final_strict %>%
    mutate(gene = toupper(gene),
           updated_priority_rank_after_strict_KO = num(updated_priority_rank_after_strict_KO),
           rank_score = max(updated_priority_rank_after_strict_KO, na.rm = TRUE) + 1 - updated_priority_rank_after_strict_KO,
           gene = factor(gene, levels = gene[order(rank_score)]))
  p <- ggplot(final_plot, aes(gene, rank_score, fill = updated_priority_level_after_strict_KO)) +
    geom_col(width = 0.72) +
    coord_flip() +
    scale_fill_manual(values = c(top_priority_target = "#B91C1C", high_priority_target = "#D97706",
                                 medium_priority_target = "#2563EB", exploratory_target = "#64748B"), name = "Priority") +
    labs(title = "Final target priority after strict virtual KO",
         subtitle = "Higher value indicates higher final rank after robustness recheck",
         x = NULL, y = "Rank-derived priority score") +
    theme_pub()
  base <- file.path(strict_dir, "strict_virtual_KO_final_priority_update")
  save_plot_pair(p, base)
  src <- write_source(final_plot, "strict_virtual_KO_final_priority_update")
  record("strict_virtual_KO", "strict_virtual_KO_final_priority_update", paste0(base, ".pdf"), paste0(base, ".png"), src, "final priority barplot")
}

# Exploratory cell communication figures.
comm_summary <- safe_csv("exploratory_communication_PAH_vs_Control_summary.csv")
target_axes <- safe_csv("exploratory_target_related_LR_axes.csv")
comm_rob <- safe_csv("exploratory_communication_robustness_check.csv")

plot_comm_network <- function(group_name, score_col, path_base) {
  if (!nrow(target_axes) || !(score_col %in% names(target_axes))) return(FALSE)
  edges <- target_axes %>%
    mutate(score = num(.data[[score_col]])) %>%
    group_by(sender_celltype, receiver_celltype) %>%
    summarise(score = sum(score, na.rm = TRUE), n_axes = n(), .groups = "drop") %>%
    filter(is.finite(score), score > 0)
  if (!nrow(edges)) return(FALSE)
  nodes <- data.frame(name = unique(c(edges$sender_celltype, edges$receiver_celltype)), stringsAsFactors = FALSE)
  graph <- igraph::graph_from_data_frame(edges %>% transmute(from = sender_celltype, to = receiver_celltype, score, n_axes),
                                         vertices = nodes, directed = TRUE)
  p <- ggraph(graph, layout = "circle") +
    geom_edge_arc(aes(width = score, alpha = score), color = "#2563EB",
                  arrow = grid::arrow(length = grid::unit(2.0, "mm"), type = "closed"),
                  end_cap = circle(3.5, "mm")) +
    geom_node_point(size = 8, fill = "#F8FAFC", color = "#111827", shape = 21, stroke = 0.5) +
    geom_node_text(aes(label = name), size = 3.0, color = "#111827", repel = TRUE) +
    scale_edge_width(range = c(0.25, 2.2), name = "Score") +
    scale_edge_alpha(range = c(0.25, 0.85), guide = "none") +
    labs(title = paste("Exploratory communication network:", group_name),
         subtitle = "Directed edges aggregate target-related ligand-receptor scores") +
    theme_void(base_size = 9) +
    theme(plot.title = element_text(face = "bold", color = "#111827"),
          plot.subtitle = element_text(color = "#4B5563"),
          legend.position = "right")
  save_plot_pair(p, path_base, width = 6.8, height = 5.8)
  src <- write_source(edges, paste0("communication_major_celltype_network_", group_name))
  record("cell_communication", paste0("communication_major_celltype_network_", group_name),
         paste0(path_base, ".pdf"), paste0(path_base, ".png"), src, "directed communication network")
  TRUE
}

plot_comm_network("Control", "communication_score_Control", file.path(comm_dir, "communication_major_celltype_network_Control"))
plot_comm_network("PAH", "communication_score_PAH", file.path(comm_dir, "communication_major_celltype_network_PAH"))

if (nrow(comm_summary)) {
  comm_heat <- comm_summary %>% mutate(delta_PAH_minus_Control = num(delta_PAH_minus_Control))
  p <- ggplot(comm_heat, aes(receiver_celltype, sender_celltype, fill = delta_PAH_minus_Control)) +
    geom_tile(color = "white", linewidth = 0.5) +
    geom_text(aes(label = sprintf("%.2f", delta_PAH_minus_Control)), size = 2.6, color = "#111827") +
    scale_fill_gradient2(low = "#2C7FB8", mid = "white", high = "#D95F02", midpoint = 0, name = "PAH - Control") +
    labs(title = "PAH-Control communication delta heatmap",
         subtitle = "Sender-receiver aggregate change from existing ligand-receptor scores",
         x = "Receiver cell type", y = "Sender cell type") +
    theme_pub() +
    theme(axis.text.x = element_text(angle = 35, hjust = 1))
  base <- file.path(comm_dir, "communication_PAH_vs_Control_delta_heatmap")
  save_plot_pair(p, base)
  src <- write_source(comm_heat, "communication_PAH_vs_Control_delta_heatmap")
  record("cell_communication", "communication_PAH_vs_Control_delta_heatmap", paste0(base, ".pdf"), paste0(base, ".png"), src, "sender-receiver delta heatmap")
}

if (nrow(target_axes)) {
  top_lr <- target_axes %>%
    mutate(delta_PAH_minus_Control = num(delta_PAH_minus_Control),
           FDR = pmax(num(FDR), .Machine$double.xmin),
           pair = paste(sender_celltype, receiver_celltype, sep = " -> "),
           lr_axis = paste(ligand, receptor, sep = " -> ")) %>%
    arrange(desc(abs(delta_PAH_minus_Control))) %>%
    slice_head(n = 45)
  p <- ggplot(top_lr, aes(pair, lr_axis)) +
    geom_point(aes(size = -log10(FDR), color = delta_PAH_minus_Control), alpha = 0.85) +
    facet_wrap(~ target_gene, scales = "free_y", ncol = 2) +
    scale_color_gradient2(low = "#2C7FB8", mid = "white", high = "#D95F02", midpoint = 0, name = "PAH - Control") +
    scale_size_continuous(range = c(1.2, 5.5), name = "-log10(FDR)") +
    labs(title = "Target-related ligand-receptor axes",
         subtitle = "Dot size encodes adjusted significance; color encodes PAH-Control delta",
         x = "Sender -> receiver", y = "Ligand -> receptor") +
    theme_pub(base_size = 8) +
    theme(axis.text.x = element_text(angle = 35, hjust = 1),
          panel.spacing = grid::unit(0.8, "lines"))
  base <- file.path(comm_dir, "target_related_LR_axes_dotplot")
  save_plot_pair(p, base, width = 9.0, height = 7.2)
  src <- write_source(top_lr, "target_related_LR_axes_dotplot")
  record("cell_communication", "target_related_LR_axes_dotplot", paste0(base, ".pdf"), paste0(base, ".png"), src, "ligand-receptor dotplot")
}

if (nrow(comm_rob)) {
  rob_plot <- comm_rob %>%
    mutate(delta_axis = paste(sender_celltype, receiver_celltype, sep = " -> "),
           lr_axis = paste(ligand, receptor, sep = " -> "),
           sample_level_direction_consistency = num(sample_level_direction_consistency),
           dataset_dominance = num(dataset_dominance)) %>%
    arrange(desc(sample_level_direction_consistency), dataset_dominance) %>%
    slice_head(n = 40)
  p <- ggplot(rob_plot, aes(delta_axis, lr_axis)) +
    geom_point(aes(size = sample_level_direction_consistency, color = robustness_level), alpha = 0.88) +
    scale_size_continuous(range = c(1.4, 5.2), limits = c(0, 1), name = "Direction consistency") +
    scale_color_manual(values = c(robust = "#1B9E77", dataset_dominated = "#D95F02", unstable = "#7570B3"), name = "Robustness") +
    labs(title = "Communication ligand-receptor robustness map",
         subtitle = "Existing robustness checks represented as a dotplot rather than text",
         x = "Sender -> receiver", y = "Ligand -> receptor") +
    theme_pub(base_size = 8) +
    theme(axis.text.x = element_text(angle = 35, hjust = 1))
  base <- file.path(comm_dir, "communication_LR_axis_robustness_dotplot")
  save_plot_pair(p, base, width = 9.0, height = 7.2)
  src <- write_source(rob_plot, "communication_LR_axis_robustness_dotplot")
  record("cell_communication", "communication_LR_axis_robustness_dotplot", paste0(base, ".pdf"), paste0(base, ".png"), src, "communication robustness dotplot")
}

inventory_df <- if (length(inventory)) do.call(rbind, inventory) else data.frame()
safe_write_csv(inventory_df, file.path(tables_dir, "redrawn_virtual_KO_communication_figure_inventory.csv"))

log_step("Redrawn virtual KO and cell communication figures from existing results only.")
log_step("Figures redrawn: ", nrow(inventory_df))

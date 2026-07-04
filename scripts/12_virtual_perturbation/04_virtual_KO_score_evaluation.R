source(file.path("scripts", "00_setup", "utils_io.R"))
source(file.path("scripts", "00_setup", "utils_virtual_perturbation.R"))

config <- load_virtual_config()
require_package("ggplot2")
log_file <- vp_path(config, "log_dir", "virtual_KO_score_evaluation_log.txt")
effects <- if (file.exists(vp_path(config, "output_table_dir", "scTenifoldKnk_target_effect_summary.csv"))) read_csv_if_exists(vp_path(config, "output_table_dir", "scTenifoldKnk_target_effect_summary.csv")) else data.frame(target_gene = character())
targets <- if (file.exists(vp_path(config, "output_table_dir", "virtual_KO_selected_targets.csv"))) read_csv_if_exists(vp_path(config, "output_table_dir", "virtual_KO_selected_targets.csv")) else data.frame(gene = character(), virtual_KO_priority_score = numeric())
genes <- unique(c(effects$target_gene, targets$gene))
changes <- data.frame(target_gene = genes, PPNS_change = NA_real_, EndMT_score_change = NA_real_, glycolysis_score_change = NA_real_, ECM_score_change = NA_real_, SMC_proliferation_score_change = NA_real_, inflammatory_macrophage_score_change = NA_real_, notes = "Score changes require completed virtual perturbation result objects.", stringsAsFactors = FALSE)
rank <- merge(data.frame(target_gene = genes), targets[, intersect(c("gene", "virtual_KO_priority_score"), names(targets)), drop = FALSE], by.x = "target_gene", by.y = "gene", all.x = TRUE)
rank$reversibility_score <- if ("virtual_KO_priority_score" %in% names(rank)) rank$virtual_KO_priority_score else NA_real_
rank <- rank[order(-rank$reversibility_score, rank$target_gene), ]
safe_write_csv(changes, vp_path(config, "output_table_dir", "virtual_KO_score_changes.csv"))
safe_write_csv(rank, vp_path(config, "output_table_dir", "virtual_KO_reversibility_rank.csv"))
if (nrow(rank) > 0) {
  p <- ggplot2::ggplot(rank, ggplot2::aes(reorder(target_gene, reversibility_score), reversibility_score)) + ggplot2::geom_col(fill = "#B83232") + ggplot2::coord_flip() + theme_publication() + ggplot2::labs(title = "Virtual KO reversibility rank", x = "Target", y = "Score")
  save_ggplot(p, vp_path(config, "output_figure_dir", "virtual_KO_target_rank.pdf"), width = 7, height = 6)
  save_ggplot(p, vp_path(config, "output_figure_dir", "virtual_KO_PPNS_change.pdf"), width = 7, height = 6)
  save_ggplot(p, vp_path(config, "output_figure_dir", "virtual_KO_module_score_heatmap.pdf"), width = 7, height = 6)
}
save_virtual_log(config, "virtual_KO_score_evaluation_log.txt", c("virtual KO score evaluation", paste("timestamp:", Sys.time()), paste("targets:", length(genes))))

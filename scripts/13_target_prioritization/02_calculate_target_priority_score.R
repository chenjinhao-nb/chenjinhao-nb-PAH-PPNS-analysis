source(file.path("scripts", "00_setup", "utils_io.R"))
source(file.path("scripts", "00_setup", "utils_target_prioritization.R"))

config <- load_target_config()
require_package("ggplot2")
evidence <- read_csv_if_exists(tp_path(config, "output_table_dir", "final_target_evidence_table.csv"))
score <- evidence
score$target_priority_score <- 0
score$target_priority_score <- score$target_priority_score + ifelse(score$evidence_PPNS, config$target_prioritization$scoring$PPNS_signature, 0)
score$target_priority_score <- score$target_priority_score + ifelse(score$evidence_communication, config$target_prioritization$scoring$CellChat_enhanced, 0)
score$target_priority_score <- score$target_priority_score + ifelse(score$evidence_NicheNet, config$target_prioritization$scoring$NicheNet_top_ligand, 0)
score$target_priority_score <- score$target_priority_score + ifelse(score$evidence_trajectory, config$target_prioritization$scoring$pathological_subtype_high_expression, 0)
score$target_priority_score <- score$target_priority_score + ifelse(score$evidence_PPI, config$target_prioritization$scoring$PPI_hub, 0)
score$target_priority_score <- score$target_priority_score + ifelse(score$evidence_virtual_KO, config$target_prioritization$scoring$virtual_KO_reduces_PPNS, 0)
score$target_priority_score <- score$target_priority_score + ifelse(score$evidence_subtype_DEG, config$target_prioritization$scoring$pathological_subtype_high_expression, 0)
score$tier <- vapply(score$target_priority_score, assign_target_tier, character(1), config = config)
score <- score[order(-score$target_priority_score, score$gene), ]
safe_write_csv(score, tp_path(config, "output_table_dir", "final_target_priority_score.csv"))
if (nrow(score) > 0) {
  top <- head(score, 30)
  p <- ggplot2::ggplot(top, ggplot2::aes(reorder(gene, target_priority_score), target_priority_score, fill = tier)) + ggplot2::geom_col() + ggplot2::coord_flip() + theme_publication() + ggplot2::labs(title = "Final target priority score", x = "Gene", y = "Score")
  save_ggplot(p, tp_path(config, "output_figure_dir", "final_target_priority_score_barplot.pdf"), width = 8, height = 7)
  require_package("pheatmap")
  mat <- as.matrix(top[, grep("^evidence_", names(top)), drop = FALSE])
  rownames(mat) <- top$gene
  pheatmap::pheatmap(mat, filename = tp_path(config, "output_figure_dir", "final_target_evidence_heatmap.pdf"), width = 8, height = 8)
}
save_target_log(config, "target_priority_score_log.txt", c("target priority score", paste("timestamp:", Sys.time()), paste("targets:", nrow(score))))


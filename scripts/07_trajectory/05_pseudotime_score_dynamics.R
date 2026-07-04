source(file.path("scripts", "00_setup", "utils_io.R"))
source(file.path("scripts", "00_setup", "utils_plot.R"))
source(file.path("scripts", "00_setup", "utils_pseudotime_plots.R"))

config <- read_config()
require_package("ggplot2")
require_package("pheatmap")

prefixes <- c("EC", "SMC", "Macrophage")
rows <- list()
cors <- list()
for (prefix in prefixes) {
  path <- file.path(path_from_config(config, "tables"), paste0(prefix, "_scores_along_pseudotime.csv"))
  if (!file.exists(path)) next
  df <- read_csv_if_exists(path)
  rows[[prefix]] <- df
  score_cols <- setdiff(colnames(df), c("cell_id", "major_celltype", "group", "pathological_subtype", "pseudotime"))
  for (score in score_cols) {
    ct <- stats::cor.test(df$pseudotime, df[[score]], method = "spearman")
    cors[[length(cors) + 1]] <- data.frame(major_celltype = prefix, score = score, spearman_rho = unname(ct$estimate), p_value = ct$p.value)
  }
}
all <- if (length(rows) == 0) data.frame() else do.call(rbind, rows)
cor_df <- if (length(cors) == 0) data.frame() else do.call(rbind, cors)
if (nrow(cor_df) > 0) cor_df$adj_p <- stats::p.adjust(cor_df$p_value, method = "BH")
safe_write_csv(all, file.path(path_from_config(config, "tables"), "pseudotime_score_dynamics_all.csv"))
safe_write_csv(cor_df, file.path(path_from_config(config, "tables"), "pseudotime_score_spearman_correlation.csv"))

if (nrow(all) > 0) {
  ppns_cols <- intersect(c("PPNS_trajectory", "PPNS_UCell", "PPNS_AUCell", "PPNS_AddModuleScore"), colnames(all))
  plot_score_along_pseudotime(all, ppns_cols, file.path(path_from_config(config, "figures"), "PPNS_dynamics_all_celltypes.pdf"), "PPNS dynamics across pseudotime")
  score_cols <- setdiff(colnames(all), c("cell_id", "major_celltype", "group", "pathological_subtype", "pseudotime", ppns_cols))
  plot_score_along_pseudotime(all, score_cols, file.path(path_from_config(config, "figures"), "pathological_score_dynamics_all_celltypes.pdf"), "Pathological score dynamics")
}
if (nrow(cor_df) > 0) {
  mat <- xtabs(spearman_rho ~ score + major_celltype, cor_df)
  pheatmap::pheatmap(mat, filename = file.path(path_from_config(config, "figures"), "pseudotime_score_correlation_heatmap.pdf"), width = 8, height = 7)
}
writeLines(c("pseudotime score dynamics log", paste("timestamp:", Sys.time()), capture.output(sessionInfo())), file.path(path_from_config(config, "logs"), "pseudotime_score_dynamics_log.txt"))

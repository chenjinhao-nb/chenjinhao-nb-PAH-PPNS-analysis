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
  path <- file.path(path_from_config(config, "tables"), paste0(prefix, "_genes_along_pseudotime.csv"))
  if (!file.exists(path)) next
  df <- read_csv_if_exists(path)
  rows[[prefix]] <- df
  genes <- setdiff(colnames(df), c("cell_id", "major_celltype", "group", "pathological_subtype", "pseudotime"))
  for (gene in genes) {
    ct <- stats::cor.test(df$pseudotime, df[[gene]], method = "spearman")
    cors[[length(cors) + 1]] <- data.frame(major_celltype = prefix, gene = gene, spearman_rho = unname(ct$estimate), p_value = ct$p.value)
  }
}
all <- if (length(rows) == 0) data.frame() else do.call(rbind, rows)
cor_df <- if (length(cors) == 0) data.frame() else do.call(rbind, cors)
if (nrow(cor_df) > 0) cor_df$adj_p <- stats::p.adjust(cor_df$p_value, method = "BH")
safe_write_csv(all, file.path(path_from_config(config, "tables"), "trajectory_key_gene_dynamics_all.csv"))
safe_write_csv(cor_df, file.path(path_from_config(config, "tables"), "trajectory_key_gene_spearman_correlation.csv"))
if (nrow(all) > 0) {
  genes <- setdiff(colnames(all), c("cell_id", "major_celltype", "group", "pathological_subtype", "pseudotime"))
  plot_gene_along_pseudotime(all, genes, file.path(path_from_config(config, "figures"), "trajectory_key_gene_dynamics_all.pdf"), "Key gene dynamics across pseudotime")
  bins <- cut(all$pseudotime, breaks = 20, include.lowest = TRUE, labels = FALSE)
  mat <- t(vapply(genes, function(g) {
    vapply(seq_len(20), function(i) mean(all[[g]][bins == i], na.rm = TRUE), numeric(1))
  }, numeric(20)))
  rownames(mat) <- genes
  plot_pseudotime_heatmap(mat, file.path(path_from_config(config, "figures"), "trajectory_key_gene_heatmap.pdf"))
}
if (nrow(cor_df) > 0) {
  mat <- xtabs(spearman_rho ~ gene + major_celltype, cor_df)
  pheatmap::pheatmap(mat, filename = file.path(path_from_config(config, "figures"), "trajectory_key_gene_correlation_heatmap.pdf"), width = 8, height = 7)
}
writeLines(c("trajectory gene dynamics log", paste("timestamp:", Sys.time()), capture.output(sessionInfo())), file.path(path_from_config(config, "logs"), "trajectory_gene_dynamics_log.txt"))

source(file.path("scripts", "00_setup", "utils_io.R"))
source(file.path("scripts", "00_setup", "utils_trajectory.R"))

config <- read_config()
set.seed(config$trajectory$seed)
require_package("ggplot2")

log_file <- file.path(path_from_config(config, "logs"), "slingshot_validation_log.txt")
prefixes <- c("EC", "SMC", "Macrophage")
pt_rows <- list()
cor_rows <- list()

for (prefix in prefixes) {
  obj_path <- file.path(path_from_config(config, "objects"), paste0(prefix, "_subcluster.rds"))
  pt_path <- file.path(path_from_config(config, "tables"), paste0(prefix, "_pseudotime_by_cell.csv"))
  if (!file.exists(obj_path) || !file.exists(pt_path)) {
    log_message(paste("WARNING: missing object or Monocle3 pseudotime skipped:", prefix), log_file)
    next
  }
  obj <- readRDS(obj_path)
  pt <- read_csv_if_exists(pt_path)
  res <- run_slingshot_safe(obj, pt, prefix, config, log_file)
  if (is.null(res)) next
  pt_rows[[prefix]] <- res$table
  cor_rows[[prefix]] <- res$correlation
  plot_df <- merge(pt, res$table, by = "cell_id")
  p <- ggplot2::ggplot(plot_df, ggplot2::aes(UMAP_1, UMAP_2, color = slingshot_pseudotime)) +
    ggplot2::geom_point(size = 0.5, alpha = 0.85) +
    ggplot2::scale_color_viridis_c(option = "magma") +
    ggplot2::labs(title = paste("Slingshot pseudotime:", prefix), color = "Slingshot") +
    theme_publication()
  save_ggplot(p, file.path(path_from_config(config, "figures"), paste0("slingshot_", prefix, "_pseudotime.pdf")), width = 7, height = 6)
}

all_pt <- if (length(pt_rows) == 0) data.frame() else do.call(rbind, pt_rows)
cors <- if (length(cor_rows) == 0) data.frame() else do.call(rbind, cor_rows)
safe_write_csv(all_pt, file.path(path_from_config(config, "tables"), "slingshot_pseudotime_by_cell.csv"))
safe_write_csv(cors, file.path(path_from_config(config, "tables"), "monocle3_slingshot_pseudotime_correlation.csv"))
if (nrow(cors) > 0) {
  p <- ggplot2::ggplot(cors, ggplot2::aes(major_celltype, spearman_rho, fill = major_celltype)) +
    ggplot2::geom_col(show.legend = FALSE) +
    ggplot2::labs(title = "Monocle3 vs Slingshot pseudotime correlation", x = "Cell type", y = "Spearman rho") +
    theme_publication()
  save_ggplot(p, file.path(path_from_config(config, "figures"), "monocle3_vs_slingshot_pseudotime_correlation.pdf"), width = 6, height = 4)
}
writeLines(c("slingshot validation log", paste("timestamp:", Sys.time()), paste("validated_celltypes:", paste(names(cor_rows), collapse = ";")), capture.output(sessionInfo())), log_file)

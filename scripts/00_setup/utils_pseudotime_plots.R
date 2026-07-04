source(file.path("scripts", "00_setup", "utils_io.R"))
source(file.path("scripts", "00_setup", "utils_plot.R"))

plot_pseudotime_umap <- function(df, path, title = "Pseudotime") {
  require_package("ggplot2")
  p <- ggplot2::ggplot(df, ggplot2::aes(UMAP_1, UMAP_2, color = pseudotime)) +
    ggplot2::geom_point(size = 0.5, alpha = 0.85) +
    ggplot2::scale_color_viridis_c(option = "magma", na.value = "grey80") +
    ggplot2::labs(title = title, color = "Pseudotime") +
    theme_publication()
  save_ggplot(p, path, width = 7, height = 6)
}

plot_group_on_trajectory <- function(df, path, title = "Group on trajectory") {
  require_package("ggplot2")
  p <- ggplot2::ggplot(df, ggplot2::aes(UMAP_1, UMAP_2, color = group)) +
    ggplot2::geom_point(size = 0.5, alpha = 0.85) +
    ggplot2::scale_color_manual(values = group_palette(), drop = FALSE) +
    ggplot2::labs(title = title) +
    theme_publication()
  save_ggplot(p, path, width = 7, height = 6)
}

plot_subtype_on_trajectory <- function(df, path, title = "Subtype on trajectory") {
  require_package("ggplot2")
  p <- ggplot2::ggplot(df, ggplot2::aes(UMAP_1, UMAP_2, color = pathological_subtype)) +
    ggplot2::geom_point(size = 0.5, alpha = 0.85) +
    ggplot2::labs(title = title, color = "Subtype") +
    theme_publication()
  save_ggplot(p, path, width = 7, height = 6)
}

plot_score_along_pseudotime <- function(df, score_cols, path, title = "Scores along pseudotime") {
  require_package("ggplot2")
  if (length(score_cols) == 0) return(invisible(NULL))
  long <- do.call(rbind, lapply(score_cols, function(col) {
    data.frame(pseudotime = df$pseudotime, score = col, value = df[[col]], group = df$group)
  }))
  p <- ggplot2::ggplot(long, ggplot2::aes(pseudotime, value, color = score)) +
    ggplot2::geom_point(alpha = 0.15, size = 0.35) +
    ggplot2::geom_smooth(method = "loess", se = TRUE, linewidth = 0.8) +
    ggplot2::facet_wrap(~score, scales = "free_y") +
    ggplot2::labs(title = title, x = "Pseudotime", y = "Score") +
    theme_publication()
  save_ggplot(p, path, width = 10, height = 7)
}

plot_gene_along_pseudotime <- function(df, gene_cols, path, title = "Genes along pseudotime") {
  require_package("ggplot2")
  if (length(gene_cols) == 0) return(invisible(NULL))
  long <- do.call(rbind, lapply(gene_cols, function(col) {
    data.frame(pseudotime = df$pseudotime, gene = col, expression = df[[col]], group = df$group)
  }))
  p <- ggplot2::ggplot(long, ggplot2::aes(pseudotime, expression, color = gene)) +
    ggplot2::geom_point(alpha = 0.15, size = 0.35) +
    ggplot2::geom_smooth(method = "loess", se = TRUE, linewidth = 0.8) +
    ggplot2::facet_wrap(~gene, scales = "free_y") +
    ggplot2::labs(title = title, x = "Pseudotime", y = "Expression") +
    theme_publication()
  save_ggplot(p, path, width = 11, height = 8)
}

plot_pseudotime_density_by_group <- function(df, path, title = "Pseudotime density by group") {
  require_package("ggplot2")
  p <- ggplot2::ggplot(df, ggplot2::aes(pseudotime, fill = group, color = group)) +
    ggplot2::geom_density(alpha = 0.25) +
    ggplot2::scale_fill_manual(values = group_palette(), drop = FALSE) +
    ggplot2::scale_color_manual(values = group_palette(), drop = FALSE) +
    ggplot2::labs(title = title, x = "Pseudotime", y = "Density") +
    theme_publication()
  save_ggplot(p, path, width = 7, height = 5)
}

plot_pseudotime_heatmap <- function(mat, path) {
  require_package("pheatmap")
  if (nrow(mat) == 0 || ncol(mat) == 0) return(invisible(NULL))
  pheatmap::pheatmap(mat, scale = "row", cluster_cols = FALSE, filename = path, width = 8, height = 7)
}

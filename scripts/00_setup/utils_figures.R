source(file.path("scripts", "00_setup", "utils_io.R"))
source(file.path("scripts", "00_setup", "utils_plot.R"))

figure_path <- function(name) file.path(path_from_config(read_config(), "figures"), name)

existing_figure_panels <- function(paths, log_file) {
  exists <- file.exists(paths)
  if (any(!exists)) {
    for (p in paths[!exists]) log_message(paste("WARNING: missing figure panel, skipped:", p), log_file)
  }
  paths[exists]
}

placeholder_figure <- function(title, subtitle, path) {
  require_package("ggplot2")
  p <- ggplot2::ggplot() +
    ggplot2::annotate("text", x = 0, y = 0.1, label = title, fontface = "bold", size = 5) +
    ggplot2::annotate("text", x = 0, y = -0.1, label = subtitle, size = 3.3) +
    ggplot2::xlim(-1, 1) + ggplot2::ylim(-1, 1) + ggplot2::theme_void()
  save_ggplot(p, path, width = 8, height = 6)
}

combine_or_placeholder <- function(panel_paths, output_path, title, log_file) {
  require_package("ggplot2")
  panel_paths <- existing_figure_panels(panel_paths, log_file)
  if (length(panel_paths) == 0 || !requireNamespace("patchwork", quietly = TRUE)) {
    placeholder_figure(title, "Panels are generated when upstream result PDFs are available.", output_path)
    return(invisible(output_path))
  }
  plots <- lapply(panel_paths, function(p) {
    ggplot2::ggplot() + ggplot2::annotate("text", x = 0, y = 0, label = basename(p), size = 3) + ggplot2::theme_void()
  })
  combined <- Reduce(`+`, plots) + patchwork::plot_annotation(title = title)
  save_ggplot(combined, output_path, width = 10, height = 8)
}

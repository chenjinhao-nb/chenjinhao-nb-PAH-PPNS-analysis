`%||%` <- function(x, y) if (is.null(x)) y else x
source(file.path("scripts", "00_setup", "utils_io.R"))

theme_publication <- function(base_size = 11) {
  require_package("ggplot2")
  ggplot2::theme_bw(base_size = base_size) +
    ggplot2::theme(
      panel.grid.minor = ggplot2::element_blank(),
      panel.grid.major = ggplot2::element_line(linewidth = 0.2, colour = "grey88"),
      plot.title = ggplot2::element_text(face = "bold", hjust = 0),
      legend.title = ggplot2::element_text(face = "bold")
    )
}

save_ggplot <- function(plot, path, width = 7, height = 5) {
  require_package("ggplot2")
  ensure_dir(dirname(path))
  ggplot2::ggsave(path, plot = plot, width = width, height = height, units = "in")
  path
}

group_palette <- function() {
  c(Control = "#2B6CB0", PAH = "#B83232", IPAH = "#C05621", PH = "#805AD5", Other = "#718096")
}

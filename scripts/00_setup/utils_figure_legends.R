source(file.path("scripts", "00_setup", "utils_io.R"))

write_figure_legend <- function(name, title, body) {
  config <- read_config()
  out_dir <- path_from_config(config, "figure_legends")
  ensure_dir(out_dir)
  path <- file.path(out_dir, paste0(name, "_legend.txt"))
  writeLines(c(title, "", body, "", "All panels represent computational analyses of human data only unless explicitly stated."), path)
  path
}

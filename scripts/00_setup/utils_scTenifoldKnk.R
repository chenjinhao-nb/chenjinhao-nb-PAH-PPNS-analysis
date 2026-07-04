source(file.path("scripts", "00_setup", "utils_io.R"))

check_scTenifoldKnk_available <- function(log_file = NULL) {
  ok <- requireNamespace("scTenifoldKnk", quietly = TRUE)
  if (!ok && !is.null(log_file)) log_message("WARNING: scTenifoldKnk unavailable; virtual knockout results will be template-only.", log_file)
  ok
}

make_sctenifold_input_template <- function(target, expressed = FALSE, notes = "") {
  data.frame(target_gene = target, expressed_in_matrix = expressed, input_object_path = "", notes = notes, stringsAsFactors = FALSE)
}

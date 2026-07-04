source(file.path("scripts", "00_setup", "utils_io.R"))
config <- read_config(); log_file <- file.path(path_from_config(config, "logs"), "run_all_figures_log.txt")
script <- "scripts/14_publication_figures/00_generate_all_figures.R"
if (file.exists(script)) tryCatch(source(script), error = function(e) log_message(paste("WARNING: figure generation failed:", e$message), log_file)) else log_message("WARNING: figure generator missing.", log_file)
save_session_info(config, "run_all_figures")

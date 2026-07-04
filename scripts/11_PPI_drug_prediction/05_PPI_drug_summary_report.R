source(file.path("scripts", "00_setup", "utils_io.R"))
source(file.path("scripts", "00_setup", "utils_ppi.R"))

config <- load_ppi_config()
read_opt <- function(name) { path <- ppi_path(config, "output_table_dir", name); if (file.exists(path)) read_csv_if_exists(path) else data.frame() }
inputs <- read_opt("PPI_input_genes.csv")
edges <- read_opt("PPI_edges.csv")
hubs <- read_opt("PPI_top_hub_genes.csv")
drugs <- read_opt("drug_target_candidates.csv")
summary <- data.frame(input_genes = nrow(inputs), PPI_edges = nrow(edges), top_hubs = nrow(hubs), drug_candidate_targets = nrow(drugs), interpretation = "PPI and drug results are computational hypotheses only.")
safe_write_csv(summary, ppi_path(config, "output_table_dir", "PPI_drug_analysis_summary.csv"))
save_ppi_log(config, "PPI_drug_summary_report.txt", c("PPI drug summary report", paste("timestamp:", Sys.time()), capture.output(print(summary))))

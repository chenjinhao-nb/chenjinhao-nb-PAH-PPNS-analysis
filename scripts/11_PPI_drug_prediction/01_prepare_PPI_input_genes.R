source(file.path("scripts", "00_setup", "utils_io.R"))
source(file.path("scripts", "00_setup", "utils_ppi.R"))

config <- load_ppi_config()
log_file <- ppi_path(config, "log_dir", "PPI_input_preparation_log.txt")
rows <- merge_ppi_input_genes(config, log_file)
out <- build_ppi_source_matrix(rows)
safe_write_csv(out, ppi_path(config, "output_table_dir", "PPI_input_genes.csv"))
save_ppi_log(config, "PPI_input_preparation_log.txt", c("PPI input preparation", paste("timestamp:", Sys.time()), paste("genes:", nrow(out)), "Human-only PPI species is configured as 9606."))

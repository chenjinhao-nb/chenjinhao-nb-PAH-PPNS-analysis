source(file.path("scripts", "00_setup", "utils_io.R"))
source(file.path("scripts", "00_setup", "utils_ppi.R"))
source(file.path("scripts", "00_setup", "utils_drug_prediction.R"))
source(file.path("scripts", "00_setup", "utils_dgidb_api.R"))

config <- load_ppi_config()
log_file <- ppi_path(config, "log_dir", "drug_prediction_log.txt")
hub <- if (file.exists(ppi_path(config, "output_table_dir", "PPI_top_hub_genes.csv"))) read_csv_if_exists(ppi_path(config, "output_table_dir", "PPI_top_hub_genes.csv")) else data.frame()
comm <- if (file.exists(file.path(project_root(), config$PPI$input_tables$communication_targets))) read_csv_if_exists(file.path(project_root(), config$PPI$input_tables$communication_targets)) else data.frame()
genes <- unique(c(hub$gene, comm$gene))
manual_template <- drug_candidate_table(genes, "PPI_communication")
api_available <- ((requireNamespace("httr", quietly = TRUE) || requireNamespace("httr2", quietly = TRUE)) &&
  requireNamespace("jsonlite", quietly = TRUE))
if (!api_available) {
  log_message("WARNING: DGIdb API client unavailable; manual drug query template generated.", log_file)
}

api_result <- query_dgidb_api_safe(genes)
api_failed <- nrow(api_result) == 0 || any(grepl("manual_query_required|api_failed|api_client_unavailable|schema_changed", api_result$query_status))

candidate <- data.frame(
  gene = api_result$gene,
  drug_name = api_result$drug_name,
  interaction_type = api_result$interaction_type,
  source_database = api_result$source_database,
  evidence_source = "PPI_communication",
  query_backend = ifelse(api_failed, "manual_template", "DGIdb_GraphQL_API"),
  query_status = api_result$query_status,
  stringsAsFactors = FALSE
)
if (!"pmids" %in% names(candidate)) candidate$pmids <- api_result$pmids
if (!"interaction_score" %in% names(candidate)) candidate$interaction_score <- api_result$interaction_score
candidate$interpretation <- "computational drug repurposing hypothesis only"
candidate$notes <- "Manual validation against DGIdb, DrugBank, CTD, CMap, or LINCS is required."

manual_template$query_backend <- "manual_template"
manual_template$query_status <- ifelse(api_failed, ifelse(length(unique(api_result$query_status)) > 0, unique(api_result$query_status)[1], "api_failed_manual_query_required"), "manual_validation_template")
if (!"source_database" %in% names(manual_template)) manual_template$source_database <- manual_template$database
if (!"interaction_score" %in% names(manual_template)) manual_template$interaction_score <- NA_real_
if (!"pmids" %in% names(manual_template)) manual_template$pmids <- ""

if (api_failed) {
  log_message("WARNING: DGIdb GraphQL API unavailable or schema changed; manual query template retained.", log_file)
} else {
  log_message(paste("DGIdb GraphQL API returned rows:", nrow(candidate)), log_file)
}

safe_write_csv(candidate, ppi_path(config, "output_table_dir", "drug_target_candidates.csv"))
safe_write_csv(manual_template, ppi_path(config, "output_table_dir", "drug_prediction_manual_query_template.csv"))
summary <- data.frame(
  candidate_targets = length(genes),
  predicted_drug_rows = sum(nzchar(candidate$drug_name)),
  query_backend = ifelse(api_failed, "manual_template", "DGIdb_GraphQL_API"),
  DGIdb_API_client_available = api_available,
  interpretation = "computational drug repurposing hypothesis only"
)
safe_write_csv(summary, ppi_path(config, "output_table_dir", "drug_prediction_summary.csv"))
plot_drug_target_network(candidate, ppi_path(config, "output_figure_dir", "drug_target_network.pdf"))
save_ppi_log(config, "drug_prediction_log.txt", c("Drug prediction", paste("timestamp:", Sys.time()), paste("DGIdb_API_client_available:", api_available), paste("query_backend:", ifelse(api_failed, "manual_template", "DGIdb_GraphQL_API")), "Drug prediction is not therapeutic efficacy evidence."))



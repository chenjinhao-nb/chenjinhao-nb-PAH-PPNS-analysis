source(file.path("scripts", "00_setup", "utils_io.R"))
source(file.path("scripts", "00_setup", "utils_dgidb_api.R"))

config <- read_config()
tables_dir <- path_from_config(config, "tables")
logs_dir <- path_from_config(config, "logs")
ensure_dir(tables_dir)
ensure_dir(logs_dir)

log_file <- file.path(logs_dir, "DGIdb_Tier1_drug_prediction_log.txt")
if (file.exists(log_file)) file.remove(log_file)
log_step <- function(...) log_message(paste(..., collapse = ""), log_file)

as_bool <- function(x) {
  tolower(trimws(as.character(x))) %in% c("true", "t", "1", "yes", "y")
}

input_path <- file.path(tables_dir, "drug_prediction_input_genes_Tier1.csv")
if (!file.exists(input_path)) stop("Missing Tier 1 drug prediction input file: ", input_path, call. = FALSE)
input <- read_csv_if_exists(input_path)
needed <- c("gene", "gene_tier", "recommended_for_drug_prediction", "mapping_failed")
missing <- setdiff(needed, names(input))
if (length(missing) > 0) stop("Drug input missing columns: ", paste(missing, collapse = ", "), call. = FALSE)

input$gene <- toupper(trimws(input$gene))
input <- input[input$gene_tier == "Tier 1" &
                 as_bool(input$recommended_for_drug_prediction) &
                 !as_bool(input$mapping_failed) &
                 nzchar(input$gene), , drop = FALSE]
input <- input[!duplicated(input$gene), , drop = FALSE]
genes <- input$gene

log_step("DGIdb Tier 1 Step 8A started.")
log_step("Tier 1 genes retained for DGIdb query: ", length(genes))

manual_template <- data.frame(
  gene = genes,
  query_database = "DGIdb",
  query_backend = "manual_template",
  query_url = "https://dgidb.org/search_interactions",
  species = "Homo sapiens",
  query_status = "not_required_if_api_success",
  stringsAsFactors = FALSE
)

api_res <- query_dgidb_api_safe(genes, timeout_sec = 90)
if (nrow(api_res) == 0) {
  api_res <- dgidb_empty_result(genes, "api_failed_manual_query_required")
}

has_interaction <- nzchar(api_res$drug_name) & api_res$query_status == "api_success"
interactions <- api_res[has_interaction, , drop = FALSE]

if (nrow(interactions) > 0) {
  out <- data.frame(
    gene = interactions$gene,
    drug_name = interactions$drug_name,
    interaction_type = interactions$interaction_type,
    interaction_score = interactions$interaction_score,
    source_database = interactions$source_database,
    evidence_source = ifelse(nzchar(interactions$pmids), paste0("PMID:", interactions$pmids), interactions$source_database),
    query_backend = "DGIdb_GraphQL_API",
    query_status = interactions$query_status,
    stringsAsFactors = FALSE
  )
  manual_template$query_status <- "api_success_manual_template_not_needed"
} else {
  out <- data.frame(
    gene = genes,
    drug_name = "",
    interaction_type = "",
    interaction_score = NA_real_,
    source_database = "",
    evidence_source = "manual_query_required",
    query_backend = "manual_template",
    query_status = unique(api_res$query_status)[1],
    stringsAsFactors = FALSE
  )
  manual_template$query_status <- unique(api_res$query_status)[1]
}

safe_write_csv(out, file.path(tables_dir, "DGIdb_drug_gene_interactions_Tier1.csv"))
safe_write_csv(manual_template, file.path(tables_dir, "DGIdb_manual_query_template_Tier1.csv"))

summary_rows <- lapply(genes, function(g) {
  rows <- out[out$gene == g & nzchar(out$drug_name), , drop = FALSE]
  n_drugs <- length(unique(rows$drug_name[nzchar(rows$drug_name)]))
  data.frame(
    gene = g,
    drug_interaction_found = n_drugs > 0,
    n_drug_interactions = nrow(rows),
    n_unique_drugs = n_drugs,
    drug_names = paste(sort(unique(rows$drug_name[nzchar(rows$drug_name)])), collapse = ";"),
    drug_interaction_types = paste(sort(unique(rows$interaction_type[nzchar(rows$interaction_type)])), collapse = ";"),
    druggability_level = ifelse(n_drugs >= 3, "higher_computational_druggability",
                                ifelse(n_drugs > 0, "candidate_druggability", "unknown_or_no_DGIdb_interaction")),
    interpretation_boundary = "computational_druggability_or_repurposing_hypothesis_only_not_efficacy",
    query_backend = ifelse(n_drugs > 0, "DGIdb_GraphQL_API", "manual_template"),
    query_status = ifelse(nrow(rows) > 0, "api_success", unique(out$query_status[out$gene == g])[1]),
    stringsAsFactors = FALSE
  )
})
drug_summary <- do.call(rbind, summary_rows)
safe_write_csv(drug_summary, file.path(tables_dir, "DGIdb_druggability_summary_Tier1.csv"))

log_step("DGIdb query returned interaction rows: ", sum(nzchar(out$drug_name)))
log_step("Tier 1 genes with DGIdb interaction: ", sum(drug_summary$drug_interaction_found))
log_step("DGIdb Tier 1 Step 8A completed.")

source(file.path("scripts", "00_setup", "utils_io.R"))
config <- read_config(); log_file <- file.path(path_from_config(config, "logs"), "run_bulk_to_PPNS_log.txt")
scripts <- c(
  "scripts/01_dataset_search_and_metadata/01_build_dataset_inventory.R",
  "scripts/01_dataset_search_and_metadata/02_validate_human_only.R",
  "scripts/01_dataset_search_and_metadata/03_export_dataset_summary.R",
  "scripts/02_bulk_preprocessing/01_download_GEO_bulk.R",
  "scripts/02_bulk_preprocessing/02_preprocess_microarray.R",
  "scripts/02_bulk_preprocessing/04_batch_correction.R",
  "scripts/02_bulk_preprocessing/05_bulk_QC_plots.R",
  "scripts/03_bulk_DEG_WGCNA_enrichment/01_differential_expression_limma.R",
  "scripts/03_bulk_DEG_WGCNA_enrichment/03_GO_KEGG_Reactome_enrichment.R",
  "scripts/03_bulk_DEG_WGCNA_enrichment/04_GSEA_Hallmark_Reactome.R",
  "scripts/03_bulk_DEG_WGCNA_enrichment/05_GSVA_ssGSEA_pathway_scores.R",
  "scripts/03_bulk_DEG_WGCNA_enrichment/06_WGCNA_modules.R",
  "scripts/03_bulk_DEG_WGCNA_enrichment/07_integrate_bulk_candidates.R",
  "scripts/04_PPNS_model/01_build_candidate_gene_pool.R",
  "scripts/04_PPNS_model/02_LASSO_model.R",
  "scripts/04_PPNS_model/03_random_forest_model.R",
  "scripts/04_PPNS_model/04_SVM_RFE_model.R",
  "scripts/04_PPNS_model/05_XGBoost_model.R",
  "scripts/04_PPNS_model/06_Boruta_feature_selection.R",
  "scripts/04_PPNS_model/07_integrate_final_PPNS_signature.R",
  "scripts/04_PPNS_model/08_calculate_PPNS_bulk.R",
  "scripts/04_PPNS_model/09_validate_PPNS_external_bulk.R",
  "scripts/04_PPNS_model/10_SHAP_and_model_interpretation.R"
)
for (script in scripts) {
  if (!file.exists(script)) { log_message(paste("WARNING: missing script:", script), log_file); next }
  log_message(paste("Running:", script), log_file)
  tryCatch(source(script), error = function(e) log_message(paste("WARNING: failed:", script, e$message), log_file))
}
save_session_info(config, "run_bulk_to_PPNS")

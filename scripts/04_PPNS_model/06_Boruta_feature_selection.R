source(file.path("scripts", "00_setup", "utils_io.R"))
source(file.path("scripts", "00_setup", "utils_ml.R"))

config <- read_config()
set.seed(config$project$seed)
require_package("Boruta")

script_name <- "06_Boruta_feature_selection"
log_file <- file.path(path_from_config(config, "logs"), paste0(script_name, ".log"))
ml <- prepare_ml_matrix(config, max_features = config$ppns_model$boruta_max_features)
x <- as.data.frame(ml$x)
y <- factor(ifelse(ml$y == 1, "PAH", "Control"), levels = c("Control", "PAH"))

boruta <- Boruta::Boruta(x = x, y = y, maxRuns = config$ppns_model$boruta_max_runs, doTrace = 0)
boruta_fixed <- Boruta::TentativeRoughFix(boruta)

stats <- Boruta::attStats(boruta_fixed)
results <- data.frame(gene = rownames(stats), stats, stringsAsFactors = FALSE)
results <- results[order(results$decision, -results$meanImp), , drop = FALSE]
confirmed <- results[results$decision == "Confirmed", , drop = FALSE]
tentative <- results[results$decision == "Tentative", , drop = FALSE]

safe_write_csv(results, file.path(path_from_config(config, "tables"), "PPNS_Boruta_results_all.csv"))
safe_write_csv(confirmed, file.path(path_from_config(config, "tables"), "PPNS_Boruta_confirmed_genes.csv"))
safe_write_csv(tentative, file.path(path_from_config(config, "tables"), "PPNS_Boruta_tentative_genes.csv"))
safe_write_rds(list(model = boruta, fixed = boruta_fixed, results = results), file.path(path_from_config(config, "objects"), "PPNS_Boruta_model.rds"))

pdf(file.path(path_from_config(config, "figures"), "PPNS_Boruta_importance.pdf"), width = 9, height = 6)
plot(boruta_fixed, las = 2, cex.axis = 0.6, main = "Boruta feature selection")
dev.off()

write_script_log(
  config, script_name,
  input_files = c("bulk_expression_batch_corrected.csv", "bulk_metadata_clean.csv", "PPNS_candidate_genes_annotated.csv"),
  output_files = c("PPNS_Boruta_results_all.csv", "PPNS_Boruta_confirmed_genes.csv", "PPNS_Boruta_model.rds"),
  n_genes = ncol(x),
  n_samples = nrow(x),
  extra = c(paste("confirmed_genes:", nrow(confirmed)), paste("tentative_genes:", nrow(tentative)))
)

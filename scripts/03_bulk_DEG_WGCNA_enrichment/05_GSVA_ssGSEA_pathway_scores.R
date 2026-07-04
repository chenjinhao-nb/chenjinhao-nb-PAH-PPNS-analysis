source(file.path("scripts", "00_setup", "utils_io.R"))

config <- read_config()
set.seed(config$project$seed)
require_package("GSVA", bioc = TRUE)
require_package("yaml")

expr_df <- read_csv_if_exists(file.path(path_from_config(config, "tables"), "bulk_expression_batch_corrected.csv"))
expr <- as.matrix(expr_df[, -1, drop = FALSE])
rownames(expr) <- expr_df[[1]]
gene_sets <- yaml::read_yaml(file.path(project_root(), "config", "gene_sets.yaml"))$ppns_seed_markers
gene_sets <- lapply(gene_sets, function(g) intersect(g, rownames(expr)))
gene_sets <- gene_sets[lengths(gene_sets) > 0]

scores <- GSVA::gsva(expr, gene_sets, method = "ssgsea", kcdf = "Gaussian", verbose = FALSE)
safe_write_csv(data.frame(pathway = rownames(scores), scores, check.names = FALSE), file.path(path_from_config(config, "tables"), "GSVA_pathway_scores.csv"))
safe_write_rds(scores, file.path(path_from_config(config, "objects"), "GSVA_pathway_scores.rds"))
save_session_info(config, "05_GSVA_ssGSEA_pathway_scores")

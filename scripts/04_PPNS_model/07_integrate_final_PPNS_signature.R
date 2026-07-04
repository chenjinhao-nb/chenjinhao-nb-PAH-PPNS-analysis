source(file.path("scripts", "00_setup", "utils_io.R"))
source(file.path("scripts", "00_setup", "utils_plot.R"))

config <- read_config()
set.seed(config$project$seed)
require_package("ggplot2")
require_package("pheatmap")

script_name <- "07_integrate_final_PPNS_signature"
log_file <- file.path(path_from_config(config, "logs"), paste0(script_name, ".log"))

read_gene_file <- function(filename, method_name) {
  path <- file.path(path_from_config(config, "tables"), filename)
  if (!file.exists(path)) {
    log_message(paste("WARNING: model output missing and skipped:", filename), log_file)
    return(data.frame(gene = character(0), method = character(0)))
  }
  df <- read_csv_if_exists(path)
  if (!"gene" %in% names(df)) {
    stop("Model output lacks gene column: ", filename, call. = FALSE)
  }
  data.frame(gene = toupper(trimws(df$gene)), method = method_name, stringsAsFactors = FALSE)
}

selected <- rbind(
  read_gene_file("PPNS_LASSO_lambda_min_genes.csv", "LASSO"),
  read_gene_file("PPNS_LASSO_lambda_1se_genes.csv", "LASSO"),
  read_gene_file("PPNS_RF_top30_genes.csv", "RF"),
  read_gene_file("PPNS_SVM_RFE_best_genes.csv", "SVM_RFE"),
  read_gene_file("PPNS_XGBoost_top30_genes.csv", "XGBoost"),
  read_gene_file("PPNS_Boruta_confirmed_genes.csv", "Boruta")
)
selected <- unique(selected[!is.na(selected$gene) & nzchar(selected$gene), , drop = FALSE])
if (nrow(selected) == 0) {
  stop("No model-selected genes found. Please run PPNS feature selection scripts first.", call. = FALSE)
}

genes <- sort(unique(selected$gene))
out <- data.frame(gene = genes, stringsAsFactors = FALSE)
out$selected_by_LASSO <- out$gene %in% selected$gene[selected$method == "LASSO"]
out$selected_by_RF <- out$gene %in% selected$gene[selected$method == "RF"]
out$selected_by_SVM_RFE <- out$gene %in% selected$gene[selected$method == "SVM_RFE"]
out$selected_by_XGBoost <- out$gene %in% selected$gene[selected$method == "XGBoost"]
out$selected_by_Boruta <- out$gene %in% selected$gene[selected$method == "Boruta"]
model_cols <- grep("^selected_by_", names(out), value = TRUE)
out$model_selection_count <- rowSums(out[, model_cols, drop = FALSE])

candidates_path <- file.path(path_from_config(config, "tables"), "PPNS_candidate_genes_annotated.csv")
candidates <- if (file.exists(candidates_path)) read_csv_if_exists(candidates_path) else data.frame(gene = character(0))
candidates$gene <- toupper(trimws(candidates$gene))
out <- merge(out, candidates[, intersect(c("gene", "candidate_priority", "source_count"), names(candidates)), drop = FALSE], by = "gene", all.x = TRUE)
if (!"candidate_priority" %in% names(out)) out$candidate_priority <- "low"
if (!"source_count" %in% names(out)) out$source_count <- 0
out$candidate_priority[is.na(out$candidate_priority)] <- "low"
out$source_count[is.na(out$source_count)] <- 0

deg_path <- file.path(path_from_config(config, "tables"), "DEG_all.csv")
if (file.exists(deg_path)) {
  deg <- read_csv_if_exists(deg_path)
  deg$gene <- toupper(trimws(deg$gene))
  out <- merge(out, deg[, intersect(c("gene", "logFC", "adj.P.Val"), names(deg)), drop = FALSE], by = "gene", all.x = TRUE)
  names(out)[names(out) == "logFC"] <- "DEG_logFC"
  names(out)[names(out) == "adj.P.Val"] <- "DEG_adjP"
}
if (!"DEG_logFC" %in% names(out)) out$DEG_logFC <- NA
if (!"DEG_adjP" %in% names(out)) out$DEG_adjP <- NA

module_path <- file.path(path_from_config(config, "tables"), "WGCNA_module_genes.csv")
if (file.exists(module_path)) {
  modules <- read_csv_if_exists(module_path)
  modules$gene <- toupper(trimws(modules$gene))
  out <- merge(out, modules[, intersect(c("gene", "module"), names(modules)), drop = FALSE], by = "gene", all.x = TRUE)
  names(out)[names(out) == "module"] <- "WGCNA_module"
}
if (!"WGCNA_module" %in% names(out)) out$WGCNA_module <- NA

priority_rank <- c(high = 3, medium = 2, low = 1)
out$priority_rank <- priority_rank[out$candidate_priority]
out$DEG_up_rank <- ifelse(!is.na(out$DEG_logFC) & out$DEG_logFC > 0, 1, 0)
out <- out[order(-out$model_selection_count, -out$priority_rank, -out$DEG_up_rank, out$gene), , drop = FALSE]

include <- out$model_selection_count >= config$ppns_model$final_min_model_count
if (sum(include) < config$ppns_model$min_signature_genes) {
  log_message("Fewer than five genes selected by at least two methods; relaxing to top ranked model-selected genes.", log_file)
  include <- seq_len(min(config$ppns_model$fallback_signature_genes, nrow(out)))
} else if (sum(include) > config$ppns_model$max_signature_genes) {
  idx <- which(include)
  include <- rep(FALSE, nrow(out))
  include[idx[seq_len(config$ppns_model$max_signature_genes)]] <- TRUE
}
if (is.numeric(include)) {
  final_include <- rep(FALSE, nrow(out))
  final_include[include] <- TRUE
  include <- final_include
}
out$final_include <- include

safe_write_csv(out, file.path(path_from_config(config, "tables"), "PPNS_signature_integrated_all_candidates.csv"))
safe_write_csv(out[out$final_include, , drop = FALSE], file.path(path_from_config(config, "tables"), "PPNS_signature_final.csv"))

heat <- as.matrix(out[, model_cols, drop = FALSE])
rownames(heat) <- out$gene
pheatmap::pheatmap(heat, cluster_rows = TRUE, cluster_cols = FALSE, filename = file.path(path_from_config(config, "figures"), "PPNS_feature_selection_heatmap.pdf"), width = 6, height = max(4, min(10, nrow(heat) * 0.25)))

method_counts <- aggregate(gene ~ method, selected, function(x) length(unique(x)))
p <- ggplot2::ggplot(method_counts, ggplot2::aes(method, gene, fill = method)) +
  ggplot2::geom_col(show.legend = FALSE) +
  ggplot2::labs(title = "PPNS feature selection overlap summary", x = "Method", y = "Selected genes") +
  theme_publication()
save_ggplot(p, file.path(path_from_config(config, "figures"), "PPNS_feature_selection_upset.pdf"), width = 6, height = 4)

write_script_log(
  config, script_name,
  input_files = c("PPNS_LASSO_lambda_min_genes.csv", "PPNS_RF_top30_genes.csv", "PPNS_SVM_RFE_best_genes.csv", "PPNS_XGBoost_top30_genes.csv", "PPNS_Boruta_confirmed_genes.csv"),
  output_files = c("PPNS_signature_integrated_all_candidates.csv", "PPNS_signature_final.csv"),
  n_genes = nrow(out),
  n_samples = NA,
  extra = c(paste("final_signature_genes:", sum(out$final_include)))
)

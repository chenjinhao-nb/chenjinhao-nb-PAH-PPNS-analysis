source(file.path("scripts", "00_setup", "utils_io.R"))
source(file.path("scripts", "00_setup", "utils_virtual_perturbation.R"))

config <- load_virtual_config()
log_file <- vp_path(config, "log_dir", "virtual_KO_target_preparation_log.txt")
specs <- list(communication = config$virtual_perturbation$input_tables$communication_targets, PPI_hub = config$virtual_perturbation$input_tables$PPI_hubs, PPNS_signature = config$virtual_perturbation$input_tables$PPNS_signature, trajectory = config$virtual_perturbation$input_tables$trajectory_genes)
rows <- list()
for (src in names(specs)) {
  path <- file.path(project_root(), specs[[src]])
  if (!file.exists(path)) { log_message(paste("WARNING: missing virtual KO input:", src, path), log_file); next }
  rows[[src]] <- vp_gene_table(read_csv_if_exists(path), src)
}
rows <- rows[vapply(rows, nrow, integer(1)) > 0]
all <- if (length(rows) == 0) data.frame(gene = character(), source = character(), score = numeric()) else do.call(rbind, rows)
genes <- sort(unique(all$gene))
out <- data.frame(gene = genes, communication_evidence = genes %in% all$gene[all$source == "communication"], PPI_hub_evidence = genes %in% all$gene[all$source == "PPI_hub"], PPNS_signature_evidence = genes %in% all$gene[all$source == "PPNS_signature"], trajectory_evidence = genes %in% all$gene[all$source == "trajectory"], stringsAsFactors = FALSE)
out$pathological_subtype_expression_evidence <- FALSE
out$virtual_KO_priority_score <- rowSums(out[, -1, drop = FALSE])
out <- out[order(-out$virtual_KO_priority_score, out$gene), ]
selected <- head(out, config$virtual_perturbation$max_targets)
safe_write_csv(out, vp_path(config, "output_table_dir", "virtual_KO_candidate_targets.csv"))
safe_write_csv(selected, vp_path(config, "output_table_dir", "virtual_KO_selected_targets.csv"))
save_virtual_log(config, "virtual_KO_target_preparation_log.txt", c("virtual KO target preparation", paste("timestamp:", Sys.time()), paste("selected_targets:", nrow(selected))))



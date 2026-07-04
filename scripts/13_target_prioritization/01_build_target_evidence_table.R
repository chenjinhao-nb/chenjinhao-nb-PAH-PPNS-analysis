source(file.path("scripts", "00_setup", "utils_io.R"))
source(file.path("scripts", "00_setup", "utils_target_prioritization.R"))

config <- load_target_config()
log_file <- tp_path(config, "log_dir", "target_evidence_table_log.txt")
specs <- list(
  evidence_PPNS = config$target_prioritization$input_tables$PPNS_signature,
  evidence_communication = config$target_prioritization$input_tables$communication_targets,
  evidence_NicheNet = config$target_prioritization$input_tables$communication_targets,
  evidence_trajectory = config$target_prioritization$input_tables$trajectory_genes,
  evidence_PPI = config$target_prioritization$input_tables$PPI_hubs,
  evidence_virtual_KO = config$target_prioritization$input_tables$virtual_KO,
  evidence_subtype_DEG = config$target_prioritization$input_tables$subtype_DEG
)
rows <- list()
for (ev in names(specs)) rows[[ev]] <- extract_genes_for_evidence(file.path(project_root(), specs[[ev]]), ev, log_file)
rows <- rows[vapply(rows, nrow, integer(1)) > 0]
all <- if (length(rows) == 0) data.frame(gene = character(), evidence = character()) else do.call(rbind, rows)
genes <- sort(unique(all$gene))
evidence_cols <- names(specs)
out <- data.frame(gene = genes, stringsAsFactors = FALSE)
for (ev in evidence_cols) out[[ev]] <- out$gene %in% all$gene[all$evidence == ev]
out$all_evidence_sources <- apply(out[, evidence_cols, drop = FALSE], 1, function(x) paste(evidence_cols[x], collapse = ";"))
safe_write_csv(out, tp_path(config, "output_table_dir", "final_target_evidence_table.csv"))
save_target_log(config, "target_evidence_table_log.txt", c("target evidence table", paste("timestamp:", Sys.time()), paste("targets:", nrow(out))))


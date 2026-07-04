source(file.path("scripts", "00_setup", "utils_io.R"))

config <- read_config()
set.seed(config$project$seed)
require_package("DESeq2", bioc = TRUE)

obj_path <- file.path(path_from_config(config, "objects"), "bulk_rnaseq_processed.rds")
if (!file.exists(obj_path)) {
  message("bulk_rnaseq_processed.rds not found. DESeq2 DEG skipped.")
  quit(save = "no", status = 0)
}

obj <- readRDS(obj_path)
dds <- obj$dds
dds <- DESeq2::DESeq(dds)
res <- DESeq2::results(dds, contrast = c("group", "PAH", "Control"))
out <- data.frame(gene = rownames(res), as.data.frame(res), comparison = "PAH_vs_Control", method = "DESeq2")
safe_write_csv(out, file.path(path_from_config(config, "tables"), "DESeq2_DEG_all.csv"))
safe_write_rds(dds, file.path(path_from_config(config, "objects"), "bulk_rnaseq_DESeq2_dds.rds"))
save_session_info(config, "02_differential_expression_DESeq2")

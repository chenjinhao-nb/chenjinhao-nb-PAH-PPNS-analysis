source(file.path("scripts", "00_setup", "utils_io.R"))

config <- read_config()
set.seed(config$project$seed)
require_package("DESeq2", bioc = TRUE)
require_package("edgeR", bioc = TRUE)

log_file <- file.path(path_from_config(config, "logs"), "03_preprocess_RNAseq.log")
count_dir <- file.path(path_from_config(config, "raw_data"), "bulk_counts")
metadata_path <- file.path(path_from_config(config, "metadata"), "bulk_rnaseq_metadata.csv")

if (!dir.exists(count_dir)) {
  log_message("No data/raw/bulk_counts directory found. RNA-seq preprocessing skipped.", log_file)
  quit(save = "no", status = 0)
}

count_files <- list.files(count_dir, pattern = "\\.(csv|tsv|txt)$", full.names = TRUE)
if (length(count_files) == 0 || !file.exists(metadata_path)) {
  log_message("No RNA-seq count matrix or metadata found. RNA-seq preprocessing skipped.", log_file)
  quit(save = "no", status = 0)
}

read_table_auto <- function(path) {
  sep <- if (grepl("\\.csv$", path, ignore.case = TRUE)) "," else "\t"
  utils::read.table(path, sep = sep, header = TRUE, check.names = FALSE, stringsAsFactors = FALSE)
}

counts_df <- read_table_auto(count_files[1])
gene_col <- names(counts_df)[1]
counts <- as.matrix(counts_df[, -1, drop = FALSE])
rownames(counts) <- counts_df[[gene_col]]
counts <- counts[rowSums(counts) > 0, , drop = FALSE]

meta <- read_csv_if_exists(metadata_path)
if (!all(c("sample_id", "group") %in% names(meta))) {
  stop("bulk_rnaseq_metadata.csv must include sample_id and group columns.", call. = FALSE)
}

common_samples <- intersect(colnames(counts), meta$sample_id)
counts <- counts[, common_samples, drop = FALSE]
meta <- meta[match(common_samples, meta$sample_id), , drop = FALSE]

keep <- edgeR::filterByExpr(counts, group = meta$group)
counts <- counts[keep, , drop = FALSE]

dds <- DESeq2::DESeqDataSetFromMatrix(round(counts), colData = meta, design = ~ group)
dds <- DESeq2::estimateSizeFactors(dds)
vst <- DESeq2::vst(dds, blind = FALSE)
vst_expr <- SummarizedExperiment::assay(vst)

safe_write_csv(data.frame(gene = rownames(counts), counts, check.names = FALSE), file.path(path_from_config(config, "tables"), "bulk_rnaseq_counts_filtered.csv"))
safe_write_csv(data.frame(gene = rownames(vst_expr), vst_expr, check.names = FALSE), file.path(path_from_config(config, "tables"), "bulk_rnaseq_vst_expression.csv"))
safe_write_rds(list(dds = dds, vst = vst, metadata = meta), file.path(path_from_config(config, "objects"), "bulk_rnaseq_processed.rds"))
log_message("RNA-seq preprocessing completed.", log_file)
save_session_info(config, "03_preprocess_RNAseq")

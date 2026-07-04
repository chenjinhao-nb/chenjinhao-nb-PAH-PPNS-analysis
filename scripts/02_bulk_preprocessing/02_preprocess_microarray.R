source(file.path("scripts", "00_setup", "utils_io.R"))
source(file.path("scripts", "00_setup", "utils_metadata_check.R"))

config <- read_config()
set.seed(config$project$seed)
require_package("Biobase", bioc = TRUE)
require_package("limma", bioc = TRUE)

log_file <- file.path(path_from_config(config, "logs"), "02_preprocess_microarray.log")
eset_files <- list.files(path_from_config(config, "objects"), pattern = "_eset\\.rds$", full.names = TRUE)

if (length(eset_files) == 0) {
  stop("No GEO ExpressionSet RDS files found. Run 01_download_GEO_bulk.R first.", call. = FALSE)
}

candidate_symbol_cols <- c("Gene Symbol", "GENE_SYMBOL", "Gene.symbol", "gene_assignment", "Symbol", "SYMBOL", "gene_symbol")

collapse_to_gene <- function(expr, feature_data) {
  symbol_col <- intersect(candidate_symbol_cols, names(feature_data))[1]
  if (is.na(symbol_col)) {
    log_message("No gene symbol column found; keeping probe IDs as row names.", log_file)
    return(expr)
  }

  symbols <- as.character(feature_data[[symbol_col]])
  symbols <- gsub(" /// .*", "", symbols)
  symbols <- gsub(" //.*", "", symbols)
  symbols <- trimws(symbols)
  keep <- !is.na(symbols) & nzchar(symbols)
  expr <- expr[keep, , drop = FALSE]
  symbols <- symbols[keep]

  med <- apply(expr, 1, stats::median, na.rm = TRUE)
  ord <- order(symbols, -med)
  expr <- expr[ord, , drop = FALSE]
  symbols <- symbols[ord]
  expr <- expr[!duplicated(symbols), , drop = FALSE]
  rownames(expr) <- symbols[!duplicated(symbols)]
  expr
}

all_expr <- list()
all_meta <- list()

for (file in eset_files) {
  eset <- readRDS(file)
  dataset_id <- sub("_.*$", "", basename(file))
  expr <- Biobase::exprs(eset)
  fd <- Biobase::fData(eset)
  pd <- Biobase::pData(eset)

  if (stats::quantile(expr, 0.99, na.rm = TRUE) > 100) {
    expr <- log2(expr + 1)
  }
  expr <- limma::normalizeBetweenArrays(expr, method = "quantile")
  expr <- collapse_to_gene(expr, fd)

  meta_text <- apply(pd, 1, paste, collapse = " | ")
  group <- vapply(meta_text, classify_sample_group, character(1), config = config)
  keep_samples <- group %in% c("PAH", "Control")
  expr <- expr[, keep_samples, drop = FALSE]
  pd <- pd[keep_samples, , drop = FALSE]
  group <- group[keep_samples]

  if (ncol(expr) == 0) {
    log_message(paste("No clear PAH/control samples after filtering:", dataset_id), log_file)
    next
  }

  pd$dataset_id <- dataset_id
  pd$sample_id <- rownames(pd)
  pd$group <- group

  all_expr[[dataset_id]] <- expr
  all_meta[[dataset_id]] <- pd

  safe_write_csv(data.frame(gene = rownames(expr), expr, check.names = FALSE), file.path(path_from_config(config, "processed_data"), "bulk", paste0(dataset_id, "_microarray_gene_expression.csv")))
  safe_write_csv(pd, file.path(path_from_config(config, "metadata"), paste0(dataset_id, "_bulk_metadata_clean.csv")))
}

if (length(all_expr) == 0) {
  stop("No microarray datasets passed preprocessing.", call. = FALSE)
}

common_genes <- Reduce(intersect, lapply(all_expr, rownames))
merged_expr <- do.call(cbind, lapply(all_expr, function(x) x[common_genes, , drop = FALSE]))
merged_meta <- do.call(rbind, all_meta)

safe_write_csv(data.frame(gene = rownames(merged_expr), merged_expr, check.names = FALSE), file.path(path_from_config(config, "tables"), "bulk_expression_clean.csv"))
safe_write_csv(merged_meta, file.path(path_from_config(config, "tables"), "bulk_metadata_clean.csv"))
safe_write_rds(list(expression = merged_expr, metadata = merged_meta), file.path(path_from_config(config, "objects"), "bulk_microarray_clean.rds"))
save_session_info(config, "02_preprocess_microarray")

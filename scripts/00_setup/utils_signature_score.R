source(file.path("scripts", "00_setup", "utils_io.R"))

calculate_zscore_signature <- function(expr, genes) {
  genes <- intersect(genes, rownames(expr))
  if (length(genes) == 0) {
    stop("No signature genes are present in expression matrix.", call. = FALSE)
  }
  z <- t(scale(t(expr[genes, , drop = FALSE])))
  colMeans(z, na.rm = TRUE)
}

calculate_ssgsea_signature <- function(expr, genes) {
  require_package("GSVA", bioc = TRUE)
  genes <- intersect(genes, rownames(expr))
  if (length(genes) == 0) {
    stop("No signature genes are present in expression matrix.", call. = FALSE)
  }
  gene_set <- list(PPNS = genes)
  scores <- GSVA::gsva(expr, gene_set, method = "ssgsea", kcdf = "Gaussian", verbose = FALSE)
  as.numeric(scores["PPNS", ])
}

calculate_weighted_signature <- function(expr, coefficient_table) {
  if (is.null(coefficient_table) || nrow(coefficient_table) == 0) {
    return(NULL)
  }
  if (!all(c("gene", "coefficient") %in% names(coefficient_table))) {
    return(NULL)
  }
  coef <- coefficient_table[coefficient_table$gene %in% rownames(expr), , drop = FALSE]
  if (nrow(coef) == 0) {
    return(NULL)
  }
  vals <- expr[coef$gene, , drop = FALSE]
  as.numeric(t(coef$coefficient) %*% vals)
}

load_final_signature <- function(config) {
  path <- file.path(path_from_config(config, "tables"), "PPNS_signature_final.csv")
  if (!file.exists(path)) {
    stop("Missing input file: results/tables/PPNS_signature_final.csv. Please run 07_integrate_final_PPNS_signature.R first.", call. = FALSE)
  }
  sig <- read_csv_if_exists(path)
  if (!"gene" %in% names(sig)) {
    stop("PPNS_signature_final.csv must include a gene column.", call. = FALSE)
  }
  sig
}

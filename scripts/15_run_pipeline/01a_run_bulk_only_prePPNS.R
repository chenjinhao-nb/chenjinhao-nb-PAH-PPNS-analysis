source(file.path("scripts", "00_setup", "utils_io.R"))
source(file.path("scripts", "00_setup", "utils_plot.R"))

config <- read_config()
set.seed(config$project$seed)

tables_dir <- path_from_config(config, "tables")
figures_dir <- path_from_config(config, "figures")
objects_dir <- path_from_config(config, "objects")
logs_dir <- path_from_config(config, "logs")
ensure_dir(tables_dir)
ensure_dir(figures_dir)
ensure_dir(objects_dir)
ensure_dir(logs_dir)

log_file <- file.path(logs_dir, "bulk_only_prePPNS_log.txt")
if (file.exists(log_file)) file.remove(log_file)
warnings_seen <- character()

log_step <- function(x) {
  log_message(x, log_file)
}

add_warning <- function(x) {
  warnings_seen <<- unique(c(warnings_seen, x))
  log_step(paste0("WARNING: ", x))
}

write_empty <- function(path, columns, note = "") {
  df <- as.data.frame(setNames(replicate(length(columns), character(), simplify = FALSE), columns))
  if (nzchar(note)) df <- rbind(df, setNames(as.list(rep(note, length(columns))), columns))
  safe_write_csv(df, path)
  df
}

save_placeholder_pdf <- function(path, title, message) {
  ensure_dir(dirname(path))
  grDevices::pdf(path, width = 7, height = 5)
  graphics::plot.new()
  graphics::text(0.5, 0.6, title, cex = 1.2, font = 2)
  graphics::text(0.5, 0.45, message, cex = 0.9)
  grDevices::dev.off()
  invisible(path)
}

need_pkg <- function(pkg) {
  ok <- requireNamespace(pkg, quietly = TRUE)
  if (!ok) add_warning(paste("Package unavailable:", pkg))
  ok
}

required_inputs <- file.path(tables_dir, c(
  "dataset_readiness_summary.csv",
  "dataset_download_status.csv",
  "dataset_sample_metadata_all.csv",
  "usable_dataset_list.csv"
))
missing_inputs <- required_inputs[!file.exists(required_inputs)]
if (length(missing_inputs) > 0) {
  stop("Missing required dataset inventory inputs: ", paste(missing_inputs, collapse = "; "), call. = FALSE)
}

readiness <- read_csv_if_exists(file.path(tables_dir, "dataset_readiness_summary.csv"))
download_status <- read_csv_if_exists(file.path(tables_dir, "dataset_download_status.csv"))
sample_meta_all <- read_csv_if_exists(file.path(tables_dir, "dataset_sample_metadata_all.csv"))
usable_list <- read_csv_if_exists(file.path(tables_dir, "usable_dataset_list.csv"))

log_step("Confirmed dataset inventory/readiness files are present.")

discovery_dataset <- "GSE117261"
validation_datasets <- c("GSE113439", "GSE53408", "GSE15197")
sensitivity_datasets <- c("GSE144932", "GSE236251")

ready_bulk <- readiness$dataset_id[readiness$ready_for_bulk == TRUE]
if (!discovery_dataset %in% ready_bulk) {
  stop("Discovery dataset GSE117261 is not ready_for_bulk.", call. = FALSE)
}
not_ready_validation <- setdiff(validation_datasets, ready_bulk)
if (length(not_ready_validation) > 0) {
  stop("Validation datasets not ready_for_bulk: ", paste(not_ready_validation, collapse = ", "), call. = FALSE)
}

log_step("Using GSE117261 as the only bulk discovery dataset.")
log_step("Using GSE113439, GSE53408, and GSE15197 as validation datasets.")
log_step("Using GSE144932 only for celltype-specific ECM/fibroblast validation.")
log_step("Using GSE236251 only for PH sensitivity validation.")
log_step("Only the bulk pre-PPNS stage is run in this script.")

read_series_matrix_expression <- function(dataset_id) {
  dir <- file.path(project_root(), "data", "raw", "GEO", "series_matrix", dataset_id)
  files <- list.files(dir, pattern = "series_matrix.*\\.txt\\.gz$", full.names = TRUE)
  if (length(files) == 0) files <- list.files(dir, pattern = "series_matrix.*\\.txt$", full.names = TRUE)
  if (length(files) == 0) stop("No series matrix file found for ", dataset_id, call. = FALSE)

  mats <- list()
  for (file in files) {
    con <- if (grepl("\\.gz$", file)) gzfile(file, "rt") else file(file, "rt")
    lines <- readLines(con, warn = FALSE)
    close(con)
    begin <- which(lines == "!series_matrix_table_begin")
    end <- which(lines == "!series_matrix_table_end")
    if (length(begin) == 0 || length(end) == 0 || end[1] <= begin[1] + 1) next
    tab_lines <- lines[(begin[1] + 1):(end[1] - 1)]
    tab <- utils::read.delim(text = paste(tab_lines, collapse = "\n"), check.names = FALSE, stringsAsFactors = FALSE)
    if (nrow(tab) == 0 || ncol(tab) < 3) next
    ids <- as.character(tab[[1]])
    mat <- suppressWarnings(as.matrix(sapply(tab[, -1, drop = FALSE], as.numeric)))
    colnames(mat) <- names(tab)[-1]
    rownames(mat) <- ids
    keep <- !is.na(rownames(mat)) & nzchar(rownames(mat))
    mats[[basename(file)]] <- mat[keep, , drop = FALSE]
  }
  if (length(mats) == 0) stop("No expression table found in series matrix for ", dataset_id, call. = FALSE)
  if (length(mats) == 1) return(mats[[1]])
  common <- Reduce(intersect, lapply(mats, rownames))
  do.call(cbind, lapply(mats, function(x) x[common, , drop = FALSE]))
}

read_supplementary_gene_matrix <- function(dataset_id) {
  supp_dir <- file.path(project_root(), "data", "raw", "GEO", "supplementary", dataset_id)
  files <- list.files(supp_dir, pattern = "matrix.*\\.(txt|tsv|csv)(\\.gz)?$", full.names = TRUE, ignore.case = TRUE)
  if (length(files) == 0) return(NULL)
  file <- files[1]
  tab <- utils::read.delim(file, check.names = FALSE, stringsAsFactors = FALSE)
  gene_col <- intersect(c("Ensembl gene", "gene", "Gene", "symbol", "Symbol", "gene_symbol"), names(tab))[1]
  if (is.na(gene_col)) gene_col <- names(tab)[1]
  sample_cols <- names(tab)[sapply(tab, is.numeric)]
  sample_cols <- setdiff(sample_cols, c("Ensembl start", "Ensembl stop"))
  if (length(sample_cols) < 2) {
    numeric_like <- names(tab)[vapply(tab, function(x) all(is.na(suppressWarnings(as.numeric(x))) | nzchar(as.character(x))), logical(1))]
    sample_cols <- setdiff(numeric_like, names(tab)[seq_len(min(8, ncol(tab)))])
  }
  mat <- suppressWarnings(as.matrix(sapply(tab[, sample_cols, drop = FALSE], as.numeric)))
  colnames(mat) <- sample_cols
  rownames(mat) <- make.unique(as.character(tab[[gene_col]]))
  mat <- mat[!is.na(rownames(mat)) & nzchar(rownames(mat)), , drop = FALSE]
  mat
}

read_gse236251_counts <- function() {
  raw_dir <- file.path(project_root(), "data", "raw", "GEO", "supplementary", "GSE236251", "RAW")
  files <- list.files(raw_dir, pattern = "geneCounts\\.txt\\.gz$", full.names = TRUE)
  if (length(files) == 0) return(NULL)
  count_list <- lapply(files, function(file) {
    tab <- utils::read.delim(gzfile(file), header = FALSE, stringsAsFactors = FALSE,
      col.names = c("ENSEMBL", "count"))
    tab$ENSEMBL <- sub("\\..*$", "", tab$ENSEMBL)
    tab <- tab[!duplicated(tab$ENSEMBL), , drop = FALSE]
    x <- tab$count
    names(x) <- tab$ENSEMBL
    x
  })
  common <- Reduce(intersect, lapply(count_list, names))
  mat <- do.call(cbind, lapply(count_list, function(x) x[common]))
  colnames(mat) <- sub("_.*$", "", basename(files))
  rownames(mat) <- common
  mat <- as.matrix(mat)
  storage.mode(mat) <- "numeric"
  if (requireNamespace("AnnotationDbi", quietly = TRUE) && requireNamespace("org.Hs.eg.db", quietly = TRUE)) {
    map <- tryCatch(AnnotationDbi::select(org.Hs.eg.db::org.Hs.eg.db,
      keys = rownames(mat), keytype = "ENSEMBL", columns = c("SYMBOL", "ENTREZID")),
      error = function(e) {
        add_warning(paste("GSE236251 Ensembl annotation failed:", e$message))
        data.frame()
      })
    if (nrow(map) > 0 && "SYMBOL" %in% names(map)) {
      map <- map[!is.na(map$SYMBOL) & nzchar(map$SYMBOL), , drop = FALSE]
      map <- map[!duplicated(map$ENSEMBL), , drop = FALSE]
      safe_write_csv(map, file.path(tables_dir, "GSE236251_Ensembl_gene_annotation.csv"))
      symbols <- map$SYMBOL[match(rownames(mat), map$ENSEMBL)]
      keep <- !is.na(symbols) & nzchar(symbols)
      mat <- mat[keep, , drop = FALSE]
      rownames(mat) <- symbols[keep]
      mat <- rowsum(mat, group = rownames(mat), reorder = FALSE)
    }
  }
  mat
}

clean_and_log_transform <- function(expr) {
  expr <- expr[apply(expr, 1, function(x) any(is.finite(x))), , drop = FALSE]
  expr[!is.finite(expr)] <- NA
  row_median <- apply(expr, 1, stats::median, na.rm = TRUE)
  expr <- expr[!is.na(row_median), , drop = FALSE]
  q99 <- stats::quantile(expr, 0.99, na.rm = TRUE)
  if (is.finite(q99) && q99 > 100) expr <- log2(expr + 1)
  expr
}

collapse_duplicate_rows <- function(expr) {
  ids <- rownames(expr)
  ok <- !is.na(ids) & nzchar(ids)
  expr <- expr[ok, , drop = FALSE]
  ids <- rownames(expr)
  vars <- apply(expr, 1, stats::var, na.rm = TRUE)
  ord <- order(ids, -vars)
  expr <- expr[ord, , drop = FALSE]
  ids <- ids[ord]
  expr <- expr[!duplicated(ids), , drop = FALSE]
  expr
}

annotate_gpl6244_to_symbol <- function(dataset_id, expr) {
  if (!requireNamespace("hugene10sttranscriptcluster.db", quietly = TRUE) ||
      !requireNamespace("AnnotationDbi", quietly = TRUE)) {
    add_warning(paste("GPL6244 annotation package unavailable; keeping probe IDs for", dataset_id))
    return(expr)
  }
  suppressPackageStartupMessages(library(hugene10sttranscriptcluster.db))
  map <- tryCatch(
    AnnotationDbi::select(hugene10sttranscriptcluster.db::hugene10sttranscriptcluster.db,
      keys = as.character(rownames(expr)), keytype = "PROBEID", columns = c("SYMBOL", "ENTREZID")),
    error = function(e) {
      add_warning(paste("GPL6244 annotation failed for", dataset_id, e$message))
      data.frame()
    }
  )
  if (nrow(map) == 0 || !"SYMBOL" %in% names(map)) return(expr)
  map <- map[!is.na(map$SYMBOL) & nzchar(map$SYMBOL), , drop = FALSE]
  map <- map[!duplicated(map$PROBEID), , drop = FALSE]
  safe_write_csv(map, file.path(tables_dir, paste0(dataset_id, "_GPL6244_probe_annotation.csv")))
  symbols <- map$SYMBOL[match(rownames(expr), map$PROBEID)]
  keep <- !is.na(symbols) & nzchar(symbols)
  if (sum(keep) < 100) {
    add_warning(paste("GPL6244 annotation yielded too few genes for", dataset_id, "; keeping probe IDs."))
    return(expr)
  }
  expr <- expr[keep, , drop = FALSE]
  rownames(expr) <- symbols[keep]
  collapse_duplicate_rows(expr)
}

make_dataset_meta <- function(dataset_id, keep_groups, collapse_to = NULL) {
  meta <- sample_meta_all[sample_meta_all$dataset_id == dataset_id &
    sample_meta_all$human_only == TRUE &
    sample_meta_all$include_sample == TRUE &
    sample_meta_all$mapped_group %in% keep_groups, , drop = FALSE]
  if (!is.null(collapse_to)) {
    for (from in names(collapse_to)) meta$mapped_group[meta$mapped_group == from] <- collapse_to[[from]]
  }
  meta$sample_id <- meta$gsm_id
  meta$group <- meta$mapped_group
  meta[, c("dataset_id", "sample_id", "gsm_id", "sample_title", "group", "mapped_group",
           "organism", "platform", "source_name", "characteristics", "usage_level")]
}

align_expression_metadata <- function(expr, meta, dataset_id) {
  common <- intersect(colnames(expr), meta$sample_id)
  if (length(common) < 4) {
    if (dataset_id == "GSE144932") {
      cols <- colnames(expr)
      group <- ifelse(grepl("PAH|IPAH|Patient", cols, ignore.case = TRUE), "PAH",
        ifelse(grepl("Donor|Control|Healthy", cols, ignore.case = TRUE), "Control", NA))
      meta <- data.frame(
        dataset_id = dataset_id,
        sample_id = cols,
        gsm_id = cols,
        sample_title = cols,
        group = group,
        mapped_group = group,
        organism = "Homo sapiens",
        platform = "GPL18573",
        source_name = "GSE144932 supplementary matrix",
        characteristics = "supplementary matrix column",
        usage_level = "bulk_celltype_specific_validation",
        stringsAsFactors = FALSE
      )
      common <- intersect(colnames(expr), meta$sample_id)
    }
  }
  expr <- expr[, common, drop = FALSE]
  meta <- meta[match(common, meta$sample_id), , drop = FALSE]
  if (any(is.na(meta$group))) stop("Missing group labels after alignment for ", dataset_id, call. = FALSE)
  list(expr = expr, meta = meta)
}

write_clean_dataset <- function(dataset_id, expr, meta) {
  safe_write_csv(meta, file.path(tables_dir, paste0(dataset_id, "_bulk_metadata_clean.csv")))
  safe_write_csv(data.frame(gene = rownames(expr), expr, check.names = FALSE),
    file.path(tables_dir, paste0(dataset_id, "_expression_clean.csv")))
}

plot_qc <- function(dataset_id, expr, meta) {
  if (!need_pkg("ggplot2")) return(invisible(FALSE))
  pca <- stats::prcomp(t(expr), scale. = TRUE)
  var_exp <- round(100 * (pca$sdev^2 / sum(pca$sdev^2))[1:2], 1)
  pca_df <- data.frame(sample_id = rownames(pca$x), PC1 = pca$x[, 1], PC2 = pca$x[, 2])
  pca_df <- merge(pca_df, meta, by = "sample_id", all.x = TRUE)
  p1 <- ggplot2::ggplot(pca_df, ggplot2::aes(PC1, PC2, color = group)) +
    ggplot2::geom_point(size = 2.4, alpha = 0.9) +
    ggplot2::labs(title = paste0(dataset_id, " PCA by group"),
      x = paste0("PC1 (", var_exp[1], "%)"),
      y = paste0("PC2 (", var_exp[2], "%)")) +
    ggplot2::scale_color_manual(values = group_palette()) +
    theme_publication()
  save_ggplot(p1, file.path(figures_dir, paste0(dataset_id, "_PCA_by_group.pdf")), 6, 5)

  box_df <- data.frame(sample_id = rep(colnames(expr), each = nrow(expr)), value = as.vector(expr))
  box_df <- merge(box_df, meta[, c("sample_id", "group")], by = "sample_id", all.x = TRUE)
  p2 <- ggplot2::ggplot(box_df, ggplot2::aes(sample_id, value, fill = group)) +
    ggplot2::geom_boxplot(outlier.size = 0.2, linewidth = 0.2) +
    ggplot2::labs(title = paste0(dataset_id, " expression distribution"), x = NULL, y = "Expression") +
    ggplot2::scale_fill_manual(values = group_palette()) +
    ggplot2::theme_bw(base_size = 9) +
    ggplot2::theme(axis.text.x = ggplot2::element_blank(), axis.ticks.x = ggplot2::element_blank())
  save_ggplot(p2, file.path(figures_dir, paste0(dataset_id, "_expression_boxplot.pdf")), 7, 4)

  grDevices::pdf(file.path(figures_dir, paste0(dataset_id, "_density_plot.pdf")), width = 7, height = 4)
  graphics::plot(stats::density(expr[, 1], na.rm = TRUE), main = paste0(dataset_id, " expression density"),
    xlab = "Expression", col = "grey40")
  if (ncol(expr) > 1) {
    for (i in 2:ncol(expr)) graphics::lines(stats::density(expr[, i], na.rm = TRUE), col = "grey70")
  }
  grDevices::dev.off()
  invisible(TRUE)
}

run_limma_deg <- function(dataset_id, expr, meta, disease_group = "PAH", contrast_name = NULL) {
  if (!need_pkg("limma")) stop("limma is required for DEG.", call. = FALSE)
  meta <- meta[meta$group %in% c("Control", disease_group), , drop = FALSE]
  expr <- expr[, meta$sample_id, drop = FALSE]
  meta$group <- factor(meta$group, levels = c("Control", disease_group))
  if (any(table(meta$group) < 2)) stop("Need at least two samples per group for ", dataset_id, call. = FALSE)
  design <- stats::model.matrix(~ group, data = meta)
  fit <- limma::lmFit(expr, design)
  fit <- limma::eBayes(fit)
  coef_name <- paste0("group", disease_group)
  res <- limma::topTable(fit, coef = coef_name, number = Inf, sort.by = "P")
  res$gene <- rownames(res)
  res$dataset_id <- dataset_id
  res$comparison <- if (is.null(contrast_name)) paste0(disease_group, "_vs_Control") else contrast_name
  res$method <- "limma"
  res$disease_n <- sum(meta$group == disease_group)
  res$Control_n <- sum(meta$group == "Control")
  res$direction <- ifelse(res$adj.P.Val < 0.05 & res$logFC >= 0.5, "up",
    ifelse(res$adj.P.Val < 0.05 & res$logFC <= -0.5, "down", "ns"))
  res$relaxed_direction <- ifelse(res$adj.P.Val < 0.1 & res$logFC >= 0.25, "up",
    ifelse(res$adj.P.Val < 0.1 & res$logFC <= -0.25, "down", "ns"))
  res
}

run_deseq2_deg <- function(dataset_id, counts, meta, disease_group = "PAH", contrast_name = NULL) {
  if (!need_pkg("DESeq2")) stop("DESeq2 is required for raw count DEG.", call. = FALSE)
  if (!need_pkg("SummarizedExperiment")) stop("SummarizedExperiment is required for DESeq2 output.", call. = FALSE)
  meta <- meta[meta$group %in% c("Control", disease_group), , drop = FALSE]
  counts <- counts[, meta$sample_id, drop = FALSE]
  meta$group <- factor(meta$group, levels = c("Control", disease_group))
  dds <- DESeq2::DESeqDataSetFromMatrix(countData = round(counts), colData = meta, design = ~ group)
  keep <- rowSums(DESeq2::counts(dds)) >= 10
  dds <- dds[keep, ]
  dds <- DESeq2::DESeq(dds, quiet = TRUE)
  res <- as.data.frame(DESeq2::results(dds, contrast = c("group", disease_group, "Control")))
  res$gene <- rownames(res)
  names(res)[names(res) == "log2FoldChange"] <- "logFC"
  names(res)[names(res) == "pvalue"] <- "P.Value"
  names(res)[names(res) == "padj"] <- "adj.P.Val"
  res$dataset_id <- dataset_id
  res$comparison <- if (is.null(contrast_name)) paste0(disease_group, "_vs_Control") else contrast_name
  res$method <- "DESeq2"
  res$disease_n <- sum(meta$group == disease_group)
  res$Control_n <- sum(meta$group == "Control")
  res$direction <- ifelse(!is.na(res$adj.P.Val) & res$adj.P.Val < 0.05 & res$logFC >= 0.5, "up",
    ifelse(!is.na(res$adj.P.Val) & res$adj.P.Val < 0.05 & res$logFC <= -0.5, "down", "ns"))
  res$relaxed_direction <- ifelse(!is.na(res$adj.P.Val) & res$adj.P.Val < 0.1 & res$logFC >= 0.25, "up",
    ifelse(!is.na(res$adj.P.Val) & res$adj.P.Val < 0.1 & res$logFC <= -0.25, "down", "ns"))
  vst <- tryCatch(DESeq2::vst(dds, blind = FALSE),
    error = function(e) DESeq2::varianceStabilizingTransformation(dds, blind = FALSE))
  list(deg = res, expr = SummarizedExperiment::assay(vst), meta = meta)
}

plot_deg_outputs <- function(dataset_id, deg, expr, meta) {
  if (!need_pkg("ggplot2")) return(invisible(FALSE))
  v <- ggplot2::ggplot(deg, ggplot2::aes(logFC, -log10(adj.P.Val), color = direction)) +
    ggplot2::geom_point(size = 0.8, alpha = 0.7) +
    ggplot2::scale_color_manual(values = c(up = "#B83232", down = "#2B6CB0", ns = "#A0AEC0")) +
    ggplot2::geom_vline(xintercept = c(-0.5, 0.5), linetype = "dashed", linewidth = 0.3) +
    ggplot2::geom_hline(yintercept = -log10(0.05), linetype = "dashed", linewidth = 0.3) +
    ggplot2::labs(title = paste0(dataset_id, " DEG: PAH vs Control"), x = "log2 fold-change", y = "-log10 FDR") +
    theme_publication()
  save_ggplot(v, file.path(figures_dir, paste0(dataset_id, "_volcano_DEG.pdf")), 6, 5)

  top <- head(deg$gene[order(deg$adj.P.Val)], min(config$analysis$top_heatmap_genes, nrow(deg)))
  top <- intersect(top, rownames(expr))
  if (length(top) >= 2 && need_pkg("pheatmap")) {
    ann <- data.frame(group = meta$group)
    rownames(ann) <- meta$sample_id
    pheatmap::pheatmap(expr[top, meta$sample_id, drop = FALSE], scale = "row",
      annotation_col = ann, show_colnames = FALSE,
      filename = file.path(figures_dir, paste0(dataset_id, "_DEG_heatmap.pdf")),
      width = 8, height = 8)
  } else {
    save_placeholder_pdf(file.path(figures_dir, paste0(dataset_id, "_DEG_heatmap.pdf")),
      paste0(dataset_id, " DEG heatmap"), "Insufficient genes for heatmap.")
  }
}

map_symbols_to_entrez <- function(genes) {
  genes <- unique(genes[!is.na(genes) & nzchar(genes)])
  if (!need_pkg("clusterProfiler") || !need_pkg("org.Hs.eg.db")) return(data.frame())
  out <- tryCatch(
    clusterProfiler::bitr(genes, fromType = "SYMBOL", toType = "ENTREZID", OrgDb = org.Hs.eg.db::org.Hs.eg.db),
    error = function(e) {
      add_warning(paste("Gene symbol to Entrez mapping failed:", e$message))
      data.frame()
    }
  )
  out
}

plot_dot <- function(df, path, title) {
  if (nrow(df) == 0 || !"Description" %in% names(df) || !need_pkg("ggplot2")) {
    save_placeholder_pdf(path, title, "No enriched terms available.")
    return(invisible(FALSE))
  }
  top <- head(df[order(df$p.adjust), , drop = FALSE], 15)
  top$Description <- factor(top$Description, levels = rev(top$Description))
  top$score <- -log10(pmax(top$p.adjust, .Machine$double.xmin))
  if (!"Count" %in% names(top)) {
    top$Count <- if ("setSize" %in% names(top)) top$setSize else 1
  }
  p <- ggplot2::ggplot(top, ggplot2::aes(score, Description, size = Count, color = p.adjust)) +
    ggplot2::geom_point() +
    ggplot2::scale_color_gradient(low = "#B83232", high = "#2B6CB0") +
    ggplot2::labs(title = title, x = "-log10 FDR", y = NULL) +
    theme_publication(base_size = 9)
  save_ggplot(p, path, 8, 5)
  invisible(TRUE)
}

standard_enrich_df <- function(df, kind = "enrichment") {
  if (!is.data.frame(df) || ncol(df) == 0) {
    if (kind == "gsea") {
      return(data.frame(ID = character(), Description = character(), setSize = numeric(),
        enrichmentScore = numeric(), NES = numeric(), pvalue = numeric(), p.adjust = numeric(),
        qvalue = numeric(), rank = numeric(), leading_edge = character(), core_enrichment = character()))
    }
    return(data.frame(ID = character(), Description = character(), GeneRatio = character(),
      BgRatio = character(), pvalue = numeric(), p.adjust = numeric(), qvalue = numeric(),
      geneID = character(), Count = numeric()))
  }
  df
}

run_enrichment <- function(discovery_deg, discovery_expr) {
  sig_genes <- discovery_deg$gene[discovery_deg$direction %in% c("up", "down")]
  gene_map <- map_symbols_to_entrez(sig_genes)
  entrez <- unique(gene_map$ENTREZID)

  go_df <- kegg_df <- reactome_df <- data.frame()
  if (length(entrez) >= 5 && need_pkg("clusterProfiler") && need_pkg("org.Hs.eg.db")) {
    ego <- tryCatch(clusterProfiler::enrichGO(entrez, OrgDb = org.Hs.eg.db::org.Hs.eg.db,
      ont = "BP", pAdjustMethod = "BH", readable = TRUE), error = function(e) NULL)
    if (!is.null(ego)) go_df <- as.data.frame(ego)
    ekegg <- tryCatch(clusterProfiler::enrichKEGG(entrez, organism = "hsa", pAdjustMethod = "BH"),
      error = function(e) {
        add_warning(paste("KEGG enrichment failed:", e$message))
        NULL
      })
    if (!is.null(ekegg)) kegg_df <- as.data.frame(ekegg)
  }
  if (length(entrez) >= 5 && need_pkg("ReactomePA")) {
    er <- tryCatch(ReactomePA::enrichPathway(entrez, organism = "human", pAdjustMethod = "BH", readable = TRUE),
      error = function(e) {
        add_warning(paste("Reactome enrichment failed:", e$message))
        NULL
      })
    if (!is.null(er)) reactome_df <- as.data.frame(er)
  }

  go_df <- standard_enrich_df(go_df)
  kegg_df <- standard_enrich_df(kegg_df)
  reactome_df <- standard_enrich_df(reactome_df)
  safe_write_csv(go_df, file.path(tables_dir, "GSE117261_GO_BP_enrichment.csv"))
  safe_write_csv(kegg_df, file.path(tables_dir, "GSE117261_KEGG_enrichment.csv"))
  safe_write_csv(reactome_df, file.path(tables_dir, "GSE117261_Reactome_enrichment.csv"))
  plot_dot(go_df, file.path(figures_dir, "GSE117261_GO_BP_dotplot.pdf"), "GSE117261 GO Biological Process")
  plot_dot(kegg_df, file.path(figures_dir, "GSE117261_KEGG_dotplot.pdf"), "GSE117261 KEGG")
  plot_dot(reactome_df, file.path(figures_dir, "GSE117261_Reactome_dotplot.pdf"), "GSE117261 Reactome")

  ranked <- discovery_deg$logFC
  names(ranked) <- discovery_deg$gene
  ranked <- sort(ranked[is.finite(ranked) & !duplicated(names(ranked))], decreasing = TRUE)
  hallmark_df <- reactome_gsea_df <- data.frame()
  if (length(ranked) >= 20 && need_pkg("msigdbr") && need_pkg("clusterProfiler")) {
    msig <- tryCatch(msigdbr::msigdbr(species = "Homo sapiens", collection = "H"),
      error = function(e) {
        add_warning(paste("MSigDB Hallmark download failed; using local focus Hallmark-like sets:", e$message))
        tryCatch(msigdbr::msigdbr(species = "Homo sapiens", category = "H"), error = function(e2) NULL)
      })
    if (!is.null(msig) && nrow(msig) > 0) {
      term2gene <- unique(msig[, c("gs_name", "gene_symbol")])
      gsea <- tryCatch(clusterProfiler::GSEA(ranked, TERM2GENE = term2gene, pvalueCutoff = 1, verbose = FALSE),
        error = function(e) {
          add_warning(paste("Hallmark GSEA failed:", e$message))
          NULL
        })
      if (!is.null(gsea)) hallmark_df <- as.data.frame(gsea)
    } else {
      local_sets <- list(
        HALLMARK_INFLAMMATORY_RESPONSE_LOCAL = focus_gene_sets$Inflammatory_response,
        HALLMARK_HYPOXIA_LOCAL = focus_gene_sets$Hypoxia,
        HALLMARK_ANGIOGENESIS_LOCAL = focus_gene_sets$Angiogenesis,
        HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION_LOCAL = focus_gene_sets$EMT_EndMT,
        HALLMARK_TNFA_SIGNALING_VIA_NFKB_LOCAL = c("TNF", "NFKB1", "NFKBIA", "IL6", "IL1B", "CXCL8", "CCL2"),
        HALLMARK_GLYCOLYSIS_LOCAL = c("SLC2A1", "HK2", "PFKP", "ALDOA", "GAPDH", "PGK1", "ENO1", "LDHA")
      )
      term2gene <- do.call(rbind, lapply(names(local_sets), function(nm) {
        data.frame(gs_name = nm, gene_symbol = local_sets[[nm]], stringsAsFactors = FALSE)
      }))
      gsea <- tryCatch(clusterProfiler::GSEA(ranked, TERM2GENE = term2gene, pvalueCutoff = 1,
        minGSSize = 3, maxGSSize = 200, verbose = FALSE),
        error = function(e) {
          add_warning(paste("Local Hallmark-like GSEA fallback failed:", e$message))
          NULL
        })
      if (!is.null(gsea)) hallmark_df <- as.data.frame(gsea)
    }
  }
  if (length(entrez) >= 20 && need_pkg("ReactomePA")) {
    entrez_rank <- merge(data.frame(SYMBOL = names(ranked), score = ranked), gene_map, by = "SYMBOL")
    erank <- entrez_rank$score
    names(erank) <- entrez_rank$ENTREZID
    erank <- sort(erank[!duplicated(names(erank))], decreasing = TRUE)
    rg <- tryCatch(ReactomePA::gsePathway(erank, organism = "human", pvalueCutoff = 1, verbose = FALSE),
      error = function(e) {
        add_warning(paste("Reactome GSEA failed:", e$message))
        NULL
      })
    if (!is.null(rg)) reactome_gsea_df <- as.data.frame(rg)
  }
  hallmark_df <- standard_enrich_df(hallmark_df, "gsea")
  reactome_gsea_df <- standard_enrich_df(reactome_gsea_df, "gsea")
  safe_write_csv(hallmark_df, file.path(tables_dir, "GSE117261_Hallmark_GSEA.csv"))
  safe_write_csv(reactome_gsea_df, file.path(tables_dir, "GSE117261_Reactome_GSEA.csv"))
  plot_dot(hallmark_df, file.path(figures_dir, "GSE117261_Hallmark_GSEA_ridgeplot.pdf"), "GSE117261 Hallmark GSEA")

  list(go = go_df, kegg = kegg_df, reactome = reactome_df, hallmark = hallmark_df, reactome_gsea = reactome_gsea_df)
}

focus_gene_sets <- list(
  ECM_remodeling = c("COL1A1", "COL1A2", "COL3A1", "COL5A1", "COL6A1", "FN1", "LOX", "POSTN", "MMP2", "MMP9"),
  Inflammatory_response = c("IL1B", "IL6", "TNF", "NFKB1", "NFKBIA", "CXCL8", "CCL2", "ICAM1", "VCAM1"),
  Hypoxia = c("HIF1A", "VEGFA", "SLC2A1", "LDHA", "HK2", "EGLN3", "BNIP3", "ADM"),
  Angiogenesis = c("VEGFA", "KDR", "FLT1", "ANGPT2", "TEK", "PECAM1", "VWF", "ENG"),
  EMT_EndMT = c("VIM", "SNAI1", "SNAI2", "TWIST1", "ZEB1", "CDH2", "TAGLN", "ACTA2"),
  Smooth_muscle_proliferation = c("ACTA2", "TAGLN", "MYH11", "CNN1", "PDGFRB", "MKI67", "TOP2A"),
  Macrophage_activation = c("CD68", "CD14", "ITGAM", "CSF1R", "IL1B", "CCL2", "CXCL10"),
  Cytokine_signaling = c("JAK1", "JAK2", "STAT1", "STAT3", "SOCS3", "IL6", "IL1B", "TNF")
)

run_gsva_scores <- function(expr, meta) {
  present_sets <- lapply(focus_gene_sets, intersect, rownames(expr))
  present_sets <- present_sets[lengths(present_sets) >= 2]
  if (length(present_sets) == 0) {
    add_warning("No focus gene sets overlap expression row names; GSVA outputs are empty.")
    write_empty(file.path(tables_dir, "GSE117261_GSVA_pathway_scores.csv"), c("pathway", "query_status"))
    write_empty(file.path(tables_dir, "GSE117261_GSVA_group_comparison.csv"), c("pathway", "query_status"))
    save_placeholder_pdf(file.path(figures_dir, "GSE117261_GSVA_heatmap.pdf"), "GSE117261 GSVA", "No overlapping pathway genes.")
    return(data.frame())
  }
  scores <- NULL
  if (need_pkg("GSVA")) {
    scores <- tryCatch({
      if ("ssgseaParam" %in% getNamespaceExports("GSVA")) {
        param <- GSVA::ssgseaParam(expr, present_sets)
        GSVA::gsva(param, verbose = FALSE)
      } else {
        GSVA::gsva(expr, present_sets, method = "ssgsea", kcdf = "Gaussian", verbose = FALSE)
      }
    }, error = function(e) {
      add_warning(paste("GSVA ssGSEA failed; using mean z-score fallback:", e$message))
      NULL
    })
  }
  if (is.null(scores)) {
    z <- t(scale(t(expr)))
    scores <- do.call(rbind, lapply(present_sets, function(g) colMeans(z[g, , drop = FALSE], na.rm = TRUE)))
    rownames(scores) <- names(present_sets)
  }
  safe_write_csv(data.frame(pathway = rownames(scores), scores, check.names = FALSE),
    file.path(tables_dir, "GSE117261_GSVA_pathway_scores.csv"))
  comp <- do.call(rbind, lapply(rownames(scores), function(pw) {
    x <- scores[pw, meta$group == "PAH"]
    y <- scores[pw, meta$group == "Control"]
    tt <- stats::t.test(x, y)
    data.frame(pathway = pw, PAH_mean = mean(x), Control_mean = mean(y),
      delta = mean(x) - mean(y), p_value = tt$p.value, stringsAsFactors = FALSE)
  }))
  comp$adj_p <- stats::p.adjust(comp$p_value, method = "BH")
  safe_write_csv(comp, file.path(tables_dir, "GSE117261_GSVA_group_comparison.csv"))
  if (need_pkg("pheatmap")) {
    ann <- data.frame(group = meta$group)
    rownames(ann) <- meta$sample_id
    gsva_plot_mat <- scores[, meta$sample_id, drop = FALSE]
    ann_colors <- list(group = c(Control = "#18BFC7", PAH = "#F28B82"))
    for (ext in c("pdf", "png")) {
      pheatmap::pheatmap(gsva_plot_mat,
        scale = "row",
        annotation_col = ann,
        annotation_colors = ann_colors,
        show_colnames = FALSE,
        show_rownames = TRUE,
        fontsize_row = 10,
        fontsize_col = 5,
        border_color = NA,
        color = grDevices::colorRampPalette(c("#2C5AA0", "#F7F7F7", "#B2182B"))(101),
        main = "GSE117261 focus pathway ssGSEA scores",
        filename = file.path(figures_dir, paste0("GSE117261_GSVA_heatmap.", ext)),
        width = 9,
        height = 5.5)
    }
  }
  comp
}

run_wgcna <- function(expr, meta) {
  if (!need_pkg("WGCNA") || !need_pkg("pheatmap")) {
    write_empty(file.path(tables_dir, "GSE117261_WGCNA_module_trait_correlation.csv"), c("module", "cor", "p_value"))
    write_empty(file.path(tables_dir, "GSE117261_WGCNA_module_genes.csv"), c("gene", "module"))
    write_empty(file.path(tables_dir, "GSE117261_WGCNA_hub_genes.csv"), c("gene", "module", "kME", "gene_trait_cor"))
    write_empty(file.path(tables_dir, "GSE117261_WGCNA_key_module_summary.csv"), c("top_WGCNA_module", "top_WGCNA_hub_genes"))
    return(list(key_module = "", hub_genes = character(), module_genes = data.frame()))
  }
  suppressPackageStartupMessages(library(WGCNA))
  WGCNA::allowWGCNAThreads()
  vars <- apply(expr, 1, stats::var, na.rm = TRUE)
  top_n <- min(config$analysis$wgcna_top_variable_genes, length(vars))
  expr2 <- expr[names(sort(vars, decreasing = TRUE))[seq_len(top_n)], , drop = FALSE]
  datExpr <- t(expr2)
  gsg <- WGCNA::goodSamplesGenes(datExpr, verbose = 0)
  if (!gsg$allOK) {
    datExpr <- datExpr[gsg$goodSamples, gsg$goodGenes]
    meta <- meta[match(rownames(datExpr), meta$sample_id), , drop = FALSE]
  }
  powers <- c(1:10, 12, 14, 16, 18, 20)
  sft <- WGCNA::pickSoftThreshold(datExpr, powerVector = powers, networkType = "signed", verbose = 0)
  soft_power <- sft$powerEstimate
  if (is.na(soft_power)) soft_power <- 6
  grDevices::pdf(file.path(figures_dir, "GSE117261_WGCNA_soft_threshold.pdf"), width = 9, height = 5)
  graphics::par(mfrow = c(1, 2))
  graphics::plot(sft$fitIndices[, 1], -sign(sft$fitIndices[, 3]) * sft$fitIndices[, 2],
    xlab = "Soft threshold power", ylab = "Scale-free fit index", type = "b")
  graphics::abline(h = 0.8, col = "red", lty = 2)
  graphics::plot(sft$fitIndices[, 1], sft$fitIndices[, 5],
    xlab = "Soft threshold power", ylab = "Mean connectivity", type = "b")
  grDevices::dev.off()
  net <- WGCNA::blockwiseModules(datExpr, power = soft_power, networkType = "signed", TOMType = "signed",
    minModuleSize = 30, reassignThreshold = 0, mergeCutHeight = 0.25,
    numericLabels = TRUE, pamRespectsDendro = FALSE, saveTOMs = FALSE, verbose = 0)
  module_colors <- WGCNA::labels2colors(net$colors)
  grDevices::pdf(file.path(figures_dir, "GSE117261_WGCNA_dendrogram_modules.pdf"), width = 9, height = 5)
  WGCNA::plotDendroAndColors(net$dendrograms[[1]], module_colors[net$blockGenes[[1]]],
    "Modules", dendroLabels = FALSE, hang = 0.03, addGuide = TRUE, guideHang = 0.05)
  grDevices::dev.off()
  MEs <- WGCNA::moduleEigengenes(datExpr, colors = module_colors)$eigengenes
  trait <- data.frame(PAH_status = ifelse(meta$group == "PAH", 1, 0))
  rownames(trait) <- rownames(datExpr)
  module_trait_cor <- stats::cor(MEs, trait, use = "pairwise.complete.obs")
  module_trait_p <- WGCNA::corPvalueStudent(module_trait_cor, nrow(datExpr))
  cor_df <- data.frame(module = rownames(module_trait_cor), cor = module_trait_cor[, 1], p_value = module_trait_p[, 1])
  safe_write_csv(cor_df, file.path(tables_dir, "GSE117261_WGCNA_module_trait_correlation.csv"))
  gene_modules <- data.frame(gene = colnames(datExpr), module = module_colors, stringsAsFactors = FALSE)
  safe_write_csv(gene_modules, file.path(tables_dir, "GSE117261_WGCNA_module_genes.csv"))
  pheatmap::pheatmap(module_trait_cor, display_numbers = signif(module_trait_p, 2),
    cluster_rows = nrow(module_trait_cor) > 1,
    cluster_cols = ncol(module_trait_cor) > 1,
    filename = file.path(figures_dir, "GSE117261_WGCNA_module_trait_heatmap.pdf"), width = 5, height = 7)
  key_module <- sub("^ME", "", cor_df$module[which.max(abs(cor_df$cor))])
  key_genes <- gene_modules$gene[gene_modules$module == key_module]
  kme <- stats::cor(datExpr[, key_genes, drop = FALSE], MEs[, paste0("ME", key_module)], use = "pairwise.complete.obs")
  gtc <- stats::cor(datExpr[, key_genes, drop = FALSE], trait$PAH_status, use = "pairwise.complete.obs")
  hubs <- data.frame(gene = key_genes, module = key_module, kME = as.numeric(kme), gene_trait_cor = as.numeric(gtc))
  hubs <- hubs[order(-abs(hubs$kME), -abs(hubs$gene_trait_cor)), , drop = FALSE]
  hubs <- head(hubs, 50)
  safe_write_csv(hubs, file.path(tables_dir, "GSE117261_WGCNA_hub_genes.csv"))
  summary <- data.frame(top_WGCNA_module = key_module,
    module_trait_cor = cor_df$cor[cor_df$module == paste0("ME", key_module)],
    module_trait_p = cor_df$p_value[cor_df$module == paste0("ME", key_module)],
    top_WGCNA_hub_genes = paste(head(hubs$gene, 10), collapse = ";"),
    stringsAsFactors = FALSE)
  safe_write_csv(summary, file.path(tables_dir, "GSE117261_WGCNA_key_module_summary.csv"))
  if (need_pkg("ggplot2") && nrow(hubs) > 0) {
    top_hubs <- head(hubs, 20)
    top_hubs$gene <- factor(top_hubs$gene, levels = rev(top_hubs$gene))
    p <- ggplot2::ggplot(top_hubs, ggplot2::aes(abs(kME), gene, fill = gene_trait_cor)) +
      ggplot2::geom_col() +
      ggplot2::scale_fill_gradient2(low = "#2B6CB0", mid = "white", high = "#B83232") +
      ggplot2::labs(title = paste0("GSE117261 WGCNA hub genes: ", key_module), x = "|kME|", y = NULL) +
      theme_publication(base_size = 9)
    save_ggplot(p, file.path(figures_dir, "GSE117261_WGCNA_key_module_hub_gene_barplot.pdf"), 7, 5)
  }
  safe_write_rds(list(net = net, MEs = MEs, module_trait = cor_df, hubs = hubs),
    file.path(objects_dir, "GSE117261_WGCNA_results.rds"))
  list(key_module = key_module, hub_genes = hubs$gene, module_genes = gene_modules)
}

load_microarray_dataset <- function(dataset_id, groups = c("PAH", "Control"), collapse_to = NULL) {
  expr <- read_series_matrix_expression(dataset_id)
  expr <- clean_and_log_transform(expr)
  expr <- collapse_duplicate_rows(expr)
  meta <- make_dataset_meta(dataset_id, groups, collapse_to = collapse_to)
  if (length(unique(meta$platform)) == 1 && unique(meta$platform) == "GPL6244") {
    expr <- annotate_gpl6244_to_symbol(dataset_id, expr)
  }
  aligned <- align_expression_metadata(expr, meta, dataset_id)
  expr <- aligned$expr
  meta <- aligned$meta
  write_clean_dataset(dataset_id, expr, meta)
  plot_qc(dataset_id, expr, meta)
  list(expr = expr, meta = meta)
}

log_step("Loading and preprocessing discovery microarray dataset.")
discovery <- load_microarray_dataset(discovery_dataset, c("PAH", "Control"))
discovery_deg <- run_limma_deg(discovery_dataset, discovery$expr, discovery$meta, "PAH")
safe_write_csv(discovery_deg, file.path(tables_dir, "GSE117261_DEG_all.csv"))
safe_write_csv(discovery_deg[discovery_deg$direction == "up", ], file.path(tables_dir, "GSE117261_DEG_up.csv"))
safe_write_csv(discovery_deg[discovery_deg$direction == "down", ], file.path(tables_dir, "GSE117261_DEG_down.csv"))
safe_write_csv(discovery_deg[discovery_deg$relaxed_direction %in% c("up", "down"), ],
  file.path(tables_dir, "GSE117261_DEG_relaxed.csv"))
plot_deg_outputs(discovery_dataset, discovery_deg, discovery$expr, discovery$meta)

log_step("Running validation microarray DEG and direction checks.")
validation_deg_list <- list()
for (dataset_id in validation_datasets) {
  groups <- if (dataset_id == "GSE15197") c("PAH", "Control", "PH") else c("PAH", "Control")
  ds <- load_microarray_dataset(dataset_id, groups)
  primary_meta <- ds$meta[ds$meta$group %in% c("PAH", "Control"), , drop = FALSE]
  primary_expr <- ds$expr[, primary_meta$sample_id, drop = FALSE]
  deg <- run_limma_deg(dataset_id, primary_expr, primary_meta, "PAH")
  validation_deg_list[[dataset_id]] <- deg
  safe_write_csv(deg, file.path(tables_dir, paste0(dataset_id, "_DEG_all.csv")))
  if (dataset_id == "GSE15197" && any(ds$meta$group == "PH")) {
    sens_meta <- ds$meta[ds$meta$group %in% c("PAH", "PH", "Control"), , drop = FALSE]
    sens_meta$group[sens_meta$group == "PH"] <- "PAH"
    sens_expr <- ds$expr[, sens_meta$sample_id, drop = FALSE]
    sens_deg <- run_limma_deg(dataset_id, sens_expr, sens_meta, "PAH", "PAH_PH_vs_Control")
    safe_write_csv(sens_deg, file.path(tables_dir, "GSE15197_PAH_PH_sensitivity_DEG_all.csv"))
  }
}

sig_disc <- discovery_deg[discovery_deg$direction %in% c("up", "down"), c("gene", "logFC", "direction")]
overlap_rows <- list()
direction_rows <- list()
for (dataset_id in names(validation_deg_list)) {
  deg <- validation_deg_list[[dataset_id]]
  hit <- merge(sig_disc, deg[, c("gene", "logFC", "adj.P.Val")], by = "gene", suffixes = c("_discovery", "_validation"))
  if (nrow(hit) == 0) {
    overlap_rows[[dataset_id]] <- data.frame(dataset_id = dataset_id, discovery_sig_genes = nrow(sig_disc),
      overlapping_genes = 0, same_direction = 0, same_direction_rate = NA)
    next
  }
  hit$same_direction <- sign(hit$logFC_discovery) == sign(hit$logFC_validation)
  overlap_rows[[dataset_id]] <- data.frame(dataset_id = dataset_id, discovery_sig_genes = nrow(sig_disc),
    overlapping_genes = nrow(hit), same_direction = sum(hit$same_direction, na.rm = TRUE),
    same_direction_rate = mean(hit$same_direction, na.rm = TRUE))
  hit$dataset_id <- dataset_id
  direction_rows[[dataset_id]] <- hit
}
overlap_summary <- do.call(rbind, overlap_rows)
direction_consistency <- if (length(direction_rows) > 0) do.call(rbind, direction_rows) else data.frame()
safe_write_csv(overlap_summary, file.path(tables_dir, "bulk_validation_DEG_overlap_summary.csv"))
safe_write_csv(direction_consistency, file.path(tables_dir, "bulk_validation_direction_consistency.csv"))

log_step("Running GSE144932 celltype-specific validation.")
gse144932_expr <- read_supplementary_gene_matrix("GSE144932")
if (!is.null(gse144932_expr)) {
  gse144932_expr <- clean_and_log_transform(collapse_duplicate_rows(gse144932_expr))
  gse144932_meta <- make_dataset_meta("GSE144932", c("PAH", "Control"))
  gse144932 <- align_expression_metadata(gse144932_expr, gse144932_meta, "GSE144932")
  write_clean_dataset("GSE144932", gse144932$expr, gse144932$meta)
  gse144932_deg <- run_limma_deg("GSE144932", gse144932$expr, gse144932$meta, "PAH")
  safe_write_csv(gse144932_deg, file.path(tables_dir, "GSE144932_fibroblast_validation_DEG_all.csv"))
  ecm_genes <- unique(focus_gene_sets$ECM_remodeling)
  ecm_present <- intersect(ecm_genes, rownames(gse144932$expr))
  if (length(ecm_present) >= 2) {
    z <- t(scale(t(gse144932$expr)))
    score <- colMeans(z[ecm_present, , drop = FALSE], na.rm = TRUE)
    x <- score[gse144932$meta$group == "PAH"]
    y <- score[gse144932$meta$group == "Control"]
    tt <- stats::t.test(x, y)
    ecm_df <- data.frame(module = "ECM_remodeling", n_genes = length(ecm_present),
      genes_used = paste(ecm_present, collapse = ";"), PAH_mean = mean(x), Control_mean = mean(y),
      delta = mean(x) - mean(y), p_value = tt$p.value, validation_scope = "celltype_specific_fibroblast_ECM")
  } else {
    ecm_df <- data.frame(module = "ECM_remodeling", n_genes = length(ecm_present),
      genes_used = paste(ecm_present, collapse = ";"), PAH_mean = NA, Control_mean = NA,
      delta = NA, p_value = NA, validation_scope = "insufficient_overlap")
  }
  safe_write_csv(ecm_df, file.path(tables_dir, "GSE144932_ECM_module_validation.csv"))
} else {
  add_warning("GSE144932 supplementary expression matrix not found.")
  write_empty(file.path(tables_dir, "GSE144932_fibroblast_validation_DEG_all.csv"), c("gene", "query_status"),
    "GSE144932_matrix_missing")
  write_empty(file.path(tables_dir, "GSE144932_ECM_module_validation.csv"), c("module", "query_status"),
    "GSE144932_matrix_missing")
}

log_step("Running GSE236251 PH sensitivity validation if expression data are locally available.")
gse236_counts <- read_gse236251_counts()
if (!is.null(gse236_counts)) {
  gse236_meta <- make_dataset_meta("GSE236251", c("PH", "PH_LHD", "Control"), collapse_to = c(PH = "PAH", PH_LHD = "PAH"))
  common236 <- intersect(colnames(gse236_counts), gse236_meta$sample_id)
  gse236_counts <- gse236_counts[, common236, drop = FALSE]
  gse236_meta <- gse236_meta[match(common236, gse236_meta$sample_id), , drop = FALSE]
  gse236_result <- run_deseq2_deg("GSE236251", gse236_counts, gse236_meta, "PAH", "PH_PH_LHD_vs_Control")
  gse236 <- list(expr = gse236_result$expr, meta = gse236_result$meta)
  gse236_deg <- gse236_result$deg
  write_clean_dataset("GSE236251", gse236$expr, gse236$meta)
  safe_write_csv(data.frame(gene = rownames(gse236_counts), gse236_counts, check.names = FALSE),
    file.path(tables_dir, "GSE236251_raw_counts_clean.csv"))
  safe_write_csv(gse236_deg, file.path(tables_dir, "GSE236251_PH_sensitivity_DEG_all.csv"))
  vascular_present <- intersect(unique(c(focus_gene_sets$ECM_remodeling, focus_gene_sets$Smooth_muscle_proliferation)), rownames(gse236$expr))
  if (length(vascular_present) >= 2) {
    z <- t(scale(t(gse236$expr)))
    score <- colMeans(z[vascular_present, , drop = FALSE], na.rm = TRUE)
    x <- score[gse236$meta$group == "PAH"]
    y <- score[gse236$meta$group == "Control"]
    tt <- stats::t.test(x, y)
    ph_df <- data.frame(module = "PH_vascular_remodeling_sensitivity", n_genes = length(vascular_present),
      genes_used = paste(vascular_present, collapse = ";"), PH_mean = mean(x), Control_mean = mean(y),
      delta = mean(x) - mean(y), p_value = tt$p.value)
  } else {
    ph_df <- data.frame(module = "PH_vascular_remodeling_sensitivity", n_genes = length(vascular_present),
      genes_used = paste(vascular_present, collapse = ";"), PH_mean = NA, Control_mean = NA,
      delta = NA, p_value = NA)
  }
  safe_write_csv(ph_df, file.path(tables_dir, "GSE236251_PH_sensitivity_module_validation.csv"))
} else {
  add_warning("GSE236251 processed expression is not locally available and RAW geneCounts were not found. PH sensitivity outputs are manual-review templates.")
  write_empty(file.path(tables_dir, "GSE236251_PH_sensitivity_DEG_all.csv"),
    c("gene", "query_status", "note"), "GSE236251_expression_missing")
  write_empty(file.path(tables_dir, "GSE236251_PH_sensitivity_module_validation.csv"),
    c("module", "query_status", "note"), "GSE236251_expression_missing")
}

log_step("Running enrichment, GSVA/ssGSEA, and WGCNA on GSE117261 only.")
enrichment <- run_enrichment(discovery_deg, discovery$expr)
gsva_comp <- run_gsva_scores(discovery$expr, discovery$meta)
wgcna <- run_wgcna(discovery$expr, discovery$meta)

candidate_sources <- list()
candidate_sources$discovery_deg <- data.frame(gene = sig_disc$gene, source = "GSE117261_primary_DEG",
  direction = sig_disc$direction, evidence = "FDR<0.05_abs_logFC>=0.5")
if (nrow(direction_consistency) > 0) {
  vc <- direction_consistency[direction_consistency$same_direction == TRUE, , drop = FALSE]
  candidate_sources$validation <- data.frame(gene = vc$gene, source = paste0("validation_same_direction_", vc$dataset_id),
    direction = ifelse(vc$logFC_discovery > 0, "up", "down"), evidence = "same_direction_validation")
}
if (length(wgcna$hub_genes) > 0) {
  candidate_sources$wgcna <- data.frame(gene = wgcna$hub_genes, source = paste0("WGCNA_key_module_", wgcna$key_module),
    direction = NA, evidence = "top_key_module_hub_gene")
}
if (exists("gse144932_deg")) {
  g144 <- gse144932_deg[gse144932_deg$gene %in% sig_disc$gene, , drop = FALSE]
  candidate_sources$gse144932 <- data.frame(gene = g144$gene, source = "GSE144932_celltype_validation",
    direction = g144$direction, evidence = "celltype_specific_validation_overlap")
}
if (exists("gse236_deg")) {
  g236 <- gse236_deg[gse236_deg$gene %in% sig_disc$gene, , drop = FALSE]
  candidate_sources$gse236251 <- data.frame(gene = g236$gene, source = "GSE236251_PH_sensitivity_validation",
    direction = g236$direction, evidence = "PH_sensitivity_validation_overlap")
}
candidate_long <- do.call(rbind, candidate_sources)
candidate_long <- candidate_long[!is.na(candidate_long$gene) & nzchar(candidate_long$gene), , drop = FALSE]
candidate_pool <- aggregate(source ~ gene, candidate_long, function(x) paste(unique(x), collapse = ";"))
candidate_pool$source_count <- vapply(strsplit(candidate_pool$source, ";", fixed = TRUE), length, integer(1))
candidate_pool$evidence <- vapply(candidate_pool$gene, function(g) paste(unique(candidate_long$evidence[candidate_long$gene == g]), collapse = ";"), character(1))
candidate_pool$discovery_direction <- sig_disc$direction[match(candidate_pool$gene, sig_disc$gene)]
candidate_pool$prePPNS_status <- "bulk_only_candidate_not_yet_PPNS_modelled"
candidate_pool <- candidate_pool[order(-candidate_pool$source_count, candidate_pool$gene), , drop = FALSE]
safe_write_csv(candidate_pool, file.path(tables_dir, "bulk_candidate_gene_pool_prePPNS.csv"))

top_terms <- function(df, n = 5) {
  if (is.null(df) || nrow(df) == 0 || !"Description" %in% names(df)) return("")
  paste(head(df$Description[order(df$p.adjust)], n), collapse = "; ")
}

disc_counts <- table(discovery$meta$group)
validation_text <- if (nrow(overlap_summary) > 0) {
  paste(paste0(overlap_summary$dataset_id, " same_direction_rate=", round(overlap_summary$same_direction_rate, 3)), collapse = "; ")
} else ""
summary_df <- data.frame(
  discovery_dataset = discovery_dataset,
  validation_datasets = paste(validation_datasets, collapse = ";"),
  sensitivity_datasets = paste(sensitivity_datasets, collapse = ";"),
  n_discovery_PAH = as.integer(disc_counts["PAH"]),
  n_discovery_Control = as.integer(disc_counts["Control"]),
  n_DEG_all = sum(discovery_deg$direction %in% c("up", "down")),
  n_DEG_up = sum(discovery_deg$direction == "up"),
  n_DEG_down = sum(discovery_deg$direction == "down"),
  top_GO_terms = top_terms(enrichment$go),
  top_Reactome_terms = top_terms(enrichment$reactome),
  top_Hallmark_GSEA = top_terms(enrichment$hallmark),
  top_WGCNA_module = wgcna$key_module,
  top_WGCNA_hub_genes = paste(head(wgcna$hub_genes, 10), collapse = ";"),
  validation_consistency_summary = validation_text,
  warnings = paste(warnings_seen, collapse = " | "),
  next_action = "Review bulk_candidate_gene_pool_prePPNS.csv before PPNS model scripts.",
  stringsAsFactors = FALSE
)
safe_write_csv(summary_df, file.path(tables_dir, "bulk_analysis_summary.csv"))

log_step("Bulk-only prePPNS analysis completed.")
save_session_info(config, "01a_run_bulk_only_prePPNS")

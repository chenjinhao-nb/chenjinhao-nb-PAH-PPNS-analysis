source(file.path("scripts", "00_setup", "utils_io.R"))
source(file.path("scripts", "00_setup", "utils_plot.R"))

get_pathological_gene_sets <- function() {
  list(
    endothelial_activation = c("ICAM1", "VCAM1", "SELE", "ANGPT2", "ENG", "VWF", "PECAM1", "KDR", "FLT1"),
    EndMT = c("VIM", "FN1", "COL1A1", "COL3A1", "ACTA2", "TAGLN", "SNAI1", "SNAI2", "TWIST1", "ZEB1"),
    angiogenesis = c("KDR", "FLT1", "VEGFA", "ANGPT1", "ANGPT2", "TEK", "ESM1", "ROBO4"),
    hypoxia = c("HIF1A", "VEGFA", "CA9", "SLC2A1", "LDHA", "PGK1", "ENO1"),
    glycolysis = c("SLC2A1", "HK2", "PFKFB3", "LDHA", "PGK1", "ENO1", "ALDOA", "GAPDH"),
    contractile_SMC = c("ACTA2", "MYH11", "TAGLN", "CNN1", "MYL9", "TPM2"),
    synthetic_SMC = c("COL1A1", "COL3A1", "FN1", "VIM", "THBS1", "POSTN"),
    proliferative_SMC = c("MKI67", "TOP2A", "PCNA", "CENPF", "UBE2C"),
    ECM_producing_SMC = c("COL1A1", "COL3A1", "COL5A1", "FN1", "POSTN", "THBS1", "MMP2"),
    ECM = c("COL1A1", "COL3A1", "COL5A1", "COL6A1", "FN1", "DCN", "LUM", "POSTN", "THBS1"),
    collagen = c("COL1A1", "COL1A2", "COL3A1", "COL5A1", "COL6A1", "COL6A2"),
    myofibroblast = c("ACTA2", "TAGLN", "POSTN", "FN1", "COL1A1", "THBS1"),
    inflammatory_fibroblast = c("IL6", "CCL2", "CXCL12", "CXCL8", "ICAM1", "VCAM1"),
    TGFb_response = c("TGFB1", "TGFBR1", "TGFBR2", "SMAD2", "SMAD3", "SERPINE1", "CTGF"),
    inflammatory_macrophage = c("IL1B", "TNF", "CCL2", "CXCL8", "NFKBIA", "CCL3", "CCL4"),
    SPP1_macrophage = c("SPP1", "LGALS3", "MMP9", "CTSB", "APOE"),
    MIF_macrophage = c("MIF", "CD74", "CXCR4", "ACKR3"),
    antigen_presentation = c("HLA-DRA", "HLA-DRB1", "HLA-DPA1", "HLA-DPB1", "CD74"),
    remodeling_macrophage = c("SPP1", "MMP9", "TGFB1", "CTSB", "LGALS3", "APOE")
  )
}

calculate_pathological_scores <- function(seurat_obj, score_names = NULL) {
  require_package("Seurat")
  gene_sets <- get_pathological_gene_sets()
  if (!is.null(score_names)) gene_sets <- gene_sets[intersect(score_names, names(gene_sets))]
  for (nm in names(gene_sets)) {
    genes <- intersect(gene_sets[[nm]], rownames(seurat_obj))
    if (length(genes) == 0) next
    seurat_obj <- Seurat::AddModuleScore(seurat_obj, features = list(genes), name = paste0(nm, "_score"))
    generated <- paste0(nm, "_score1")
    if (generated %in% colnames(seurat_obj@meta.data)) {
      seurat_obj@meta.data[[paste0(nm, "_score")]] <- seurat_obj@meta.data[[generated]]
    }
  }
  seurat_obj
}

score_columns <- function(meta) {
  grep("_score$|^PPNS_", colnames(meta), value = TRUE)
}

summarize_scores_by_subtype <- function(seurat_obj) {
  meta <- seurat_obj@meta.data
  cols <- score_columns(meta)
  if (!"pathological_subtype" %in% colnames(meta) || length(cols) == 0) return(data.frame())
  do.call(rbind, lapply(split(meta, meta$pathological_subtype), function(df) {
    out <- data.frame(subtype = df$pathological_subtype[1], n_cells = nrow(df))
    for (col in cols) out[[paste0("mean_", col)]] <- mean(df[[col]], na.rm = TRUE)
    out
  }))
}

plot_score_violin_by_subtype <- function(seurat_obj, score_col, path) {
  require_package("ggplot2")
  meta <- seurat_obj@meta.data
  if (!all(c("pathological_subtype", score_col) %in% colnames(meta))) return(invisible(NULL))
  p <- ggplot2::ggplot(meta, ggplot2::aes(pathological_subtype, .data[[score_col]], fill = pathological_subtype)) +
    ggplot2::geom_violin(scale = "width", trim = TRUE, show.legend = FALSE) +
    ggplot2::geom_boxplot(width = 0.12, outlier.shape = NA, show.legend = FALSE) +
    ggplot2::labs(title = paste(score_col, "by subtype"), x = "Subtype", y = score_col) +
    theme_publication() +
    ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1))
  save_ggplot(p, path, width = 8, height = 5)
}

plot_score_heatmap_by_subtype <- function(summary_df, path) {
  require_package("pheatmap")
  if (nrow(summary_df) == 0) return(invisible(NULL))
  cols <- grep("^mean_", colnames(summary_df), value = TRUE)
  if (length(cols) == 0) return(invisible(NULL))
  mat <- as.matrix(summary_df[, cols, drop = FALSE])
  rownames(mat) <- summary_df$subtype
  colnames(mat) <- sub("^mean_", "", colnames(mat))
  pheatmap::pheatmap(mat, scale = "column", filename = path, width = 9, height = 6)
}

compare_scores_by_group <- function(seurat_obj, min_n = 3) {
  meta <- seurat_obj@meta.data
  cols <- score_columns(meta)
  rows <- list()
  for (subtype in unique(meta$pathological_subtype)) {
    df <- meta[meta$pathological_subtype == subtype, , drop = FALSE]
    for (col in cols) {
      disease <- df[df$group %in% c("PAH", "IPAH", "PH"), col]
      control <- df[df$group == "Control", col]
      p <- if (length(disease) >= min_n && length(control) >= min_n) stats::wilcox.test(disease, control)$p.value else NA_real_
      rows[[length(rows) + 1]] <- data.frame(subtype = subtype, score = col, disease_n = length(disease), control_n = length(control), p_value = p, method = ifelse(is.na(p), "descriptive_only_small_sample", "Wilcoxon"))
    }
  }
  out <- do.call(rbind, rows)
  out$adj_p <- stats::p.adjust(out$p_value, method = "BH")
  out
}

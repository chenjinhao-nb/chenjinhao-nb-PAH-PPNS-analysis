get_endothelial_subtype_markers <- function() {
  list(
    "Normal EC" = c("PECAM1", "VWF", "KDR", "CDH5", "EMCN"),
    "Activated EC" = c("VCAM1", "ICAM1", "SELE", "CXCL12", "ANGPT2"),
    "Inflammatory EC" = c("ICAM1", "VCAM1", "SELE", "CXCL8", "CCL2"),
    "Angiogenic EC" = c("KDR", "FLT1", "ANGPT2", "ESM1"),
    "EndMT-like EC" = c("TAGLN", "ACTA2", "COL1A1", "FN1", "SNAI1", "SNAI2", "ZEB1"),
    "Glycolytic EC" = c("SLC2A1", "HK2", "LDHA", "PFKFB3"),
    "Arterial EC" = c("EFNB2", "GJA5", "SOX17", "HEY1"),
    "Venous EC" = c("ACKR1", "NR2F2", "VWF"),
    "Capillary EC" = c("CA4", "RGCC", "EDNRB"),
    "Lymphatic EC" = c("PROX1", "PDPN", "LYVE1")
  )
}

get_smooth_muscle_subtype_markers <- function() {
  list(
    "Contractile SMC" = c("ACTA2", "TAGLN", "MYH11", "CNN1", "TPM2", "MYL9"),
    "Synthetic SMC" = c("COL1A1", "COL1A2", "FN1", "VCAN", "LUM", "PDGFRB", "THY1"),
    "Proliferative SMC" = c("MKI67", "TOP2A", "CENPF", "PCNA", "UBE2C"),
    "ECM-producing SMC" = c("POSTN", "COL1A1", "COL5A1", "MMP2", "THBS1"),
    "Inflammatory SMC" = c("VCAM1", "ICAM1", "CCL2", "CXCL12", "IL6")
  )
}

get_fibroblast_subtype_markers <- function() {
  list(
    "General fibroblast" = c("DCN", "LUM", "COL1A1", "COL3A1", "OGN"),
    "Adventitial fibroblast" = c("PI16", "CFD", "DPT"),
    "Myofibroblast" = c("ACTA2", "TAGLN", "MYL9", "POSTN", "FN1", "FAP", "THY1"),
    "ECM-high fibroblast" = c("COL1A1", "COL1A2", "COL3A1", "COL5A1", "COL6A1", "DCN", "LUM", "OGN", "MFAP4", "POSTN", "FN1"),
    "Inflammatory fibroblast" = c("CXCL12", "CCL2", "IL6", "CXCL8", "VCAM1", "ICAM1"),
    "TGF-beta response fibroblast" = c("TGFB1", "TGFBR1", "TGFBR2", "SMAD3", "CTGF")
  )
}

get_macrophage_subtype_markers <- function() {
  list(
    "Classical monocyte" = c("LYZ", "S100A8", "S100A9", "FCN1", "LST1", "VCAN"),
    "Macrophage" = c("CD68", "C1QA", "C1QB", "C1QC", "APOE", "MARCO"),
    "Inflammatory macrophage" = c("IL1B", "TNF", "CXCL8", "CCL2", "NLRP3", "S100A9", "CCL3"),
    "SPP1 macrophage" = c("SPP1", "LGALS3", "MMP9", "CTSB"),
    "MIF macrophage" = c("MIF", "CD74", "CXCR4"),
    "Antigen-presenting macrophage" = c("HLA-DRA", "HLA-DRB1", "HLA-DPA1", "HLA-DPB1", "CD74"),
    "Remodeling macrophage" = c("MMP9", "TGFB1", "SPP1", "CTSB", "LGALS3"),
    "Non-classical monocyte" = c("FCGR3A", "MS4A7", "LST1")
  )
}

assign_subtype_by_markers <- function(seurat_obj, marker_list) {
  require_package("Seurat")
  genes <- unique(intersect(unlist(marker_list), rownames(seurat_obj)))
  avg <- Seurat::AverageExpression(seurat_obj, features = genes, group.by = "seurat_clusters")$RNA
  clusters_raw <- colnames(avg)
  clusters <- sub("^g([0-9]+)$", "\\1", clusters_raw)
  out <- data.frame(cluster = clusters, pathological_subtype = "Unassigned", marker_score = NA_real_, stringsAsFactors = FALSE)
  for (i in seq_along(clusters)) {
    cluster <- clusters[i]
    cluster_raw <- clusters_raw[i]
    scores <- vapply(names(marker_list), function(st) {
      g <- intersect(marker_list[[st]], rownames(avg))
      if (length(g) == 0) return(NA_real_)
      mean(avg[g, cluster_raw], na.rm = TRUE)
    }, numeric(1))
    best <- names(which.max(scores))
    out$pathological_subtype[out$cluster == cluster] <- ifelse(is.na(scores[best]), "Unassigned", best)
    out$marker_score[out$cluster == cluster] <- scores[best]
  }
  out
}

harmonize_subtype_labels <- function(x) {
  x <- as.character(x)
  x[is.na(x) | !nzchar(x)] <- "Unassigned"
  x
}

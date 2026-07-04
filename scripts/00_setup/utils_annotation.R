source(file.path("scripts", "00_setup", "utils_io.R"))
source(file.path("scripts", "00_setup", "utils_plot.R"))

get_canonical_marker_list <- function() {
  list(
    "Endothelial cells" = c("PECAM1", "VWF", "KDR", "EMCN", "ENG"),
    "Smooth muscle cells" = c("ACTA2", "MYH11", "TAGLN", "CNN1"),
    "Fibroblasts" = c("COL1A1", "COL3A1", "DCN", "LUM", "COL6A1"),
    "Macrophages" = c("C1QA", "C1QB", "CD68", "CD163", "APOE"),
    "Monocytes" = c("S100A8", "S100A9", "FCN1", "LST1", "VCAN"),
    "T cells" = c("CD3D", "CD3E", "CD2", "TRAC"),
    "B cells" = c("MS4A1", "CD79A", "CD79B"),
    "NK cells" = c("NKG7", "GNLY", "KLRD1"),
    "Mast cells" = c("TPSAB1", "TPSB2", "CPA3"),
    "Dendritic cells" = c("FCER1A", "CLEC10A", "LILRA4"),
    "Epithelial cells" = c("EPCAM", "KRT8", "KRT18", "KRT19"),
    "Pericytes" = c("RGS5", "PDGFRB", "CSPG4", "MCAM"),
    "Plasma cells" = c("MZB1", "JCHAIN", "XBP1"),
    "Cycling cells" = c("MKI67", "TOP2A", "PCNA")
  )
}

plot_marker_dotplot <- function(seurat_obj, markers, path) {
  require_package("Seurat")
  features <- unique(intersect(unlist(markers), rownames(seurat_obj)))
  p <- Seurat::DotPlot(seurat_obj, features = features, group.by = "seurat_clusters") + theme_publication() +
    ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1))
  save_ggplot(p, path, width = 12, height = 6)
}

assign_celltype_by_markers <- function(seurat_obj, markers) {
  require_package("Seurat")
  avg <- Seurat::AverageExpression(seurat_obj, features = unique(intersect(unlist(markers), rownames(seurat_obj))), group.by = "seurat_clusters")$RNA
  clusters <- colnames(avg)
  assignments <- data.frame(cluster = clusters, celltype = "Unknown", marker_score = NA_real_, stringsAsFactors = FALSE)
  for (cluster in clusters) {
    scores <- vapply(names(markers), function(ct) {
      genes <- intersect(markers[[ct]], rownames(avg))
      if (length(genes) == 0) return(NA_real_)
      mean(avg[genes, cluster], na.rm = TRUE)
    }, numeric(1))
    best <- names(which.max(scores))
    assignments$celltype[assignments$cluster == cluster] <- ifelse(is.na(scores[best]), "Unknown", best)
    assignments$marker_score[assignments$cluster == cluster] <- scores[best]
  }
  assignments
}

run_SingleR_safe <- function(seurat_obj, log_file = NULL) {
  if (!requireNamespace("SingleR", quietly = TRUE) || !requireNamespace("celldex", quietly = TRUE)) {
    log_message("WARNING: SingleR/celldex unavailable; SingleR annotation skipped.", log_file)
    return(NULL)
  }
  require_package("SingleCellExperiment", bioc = TRUE)
  sce <- Seurat::as.SingleCellExperiment(seurat_obj)
  ref <- celldex::HumanPrimaryCellAtlasData()
  SingleR::SingleR(test = sce, ref = ref, labels = ref$label.main)
}

harmonize_celltype_labels <- function(label) {
  label <- as.character(label)
  label[grepl("endothelial", label, ignore.case = TRUE)] <- "Endothelial cells"
  label[grepl("smooth|muscle", label, ignore.case = TRUE)] <- "Smooth muscle cells"
  label[grepl("fibro", label, ignore.case = TRUE)] <- "Fibroblasts"
  label[grepl("mono|macro", label, ignore.case = TRUE)] <- "Macrophages/Monocytes"
  label[grepl("^t cell|t-cell|\\bT\\b", label, ignore.case = TRUE)] <- "T cells"
  label[grepl("^b cell|b-cell|\\bB\\b", label, ignore.case = TRUE)] <- "B cells"
  label[grepl("nk", label, ignore.case = TRUE)] <- "NK cells"
  label[grepl("mast", label, ignore.case = TRUE)] <- "Mast cells"
  label[grepl("dendritic|DC", label, ignore.case = TRUE)] <- "Dendritic cells"
  label[grepl("epithelial", label, ignore.case = TRUE)] <- "Epithelial cells"
  label[grepl("pericyte", label, ignore.case = TRUE)] <- "Pericytes"
  label[grepl("plasma", label, ignore.case = TRUE)] <- "Plasma cells"
  label[grepl("cycling|prolifer", label, ignore.case = TRUE)] <- "Cycling cells"
  label
}

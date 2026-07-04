options(repos = c(CRAN = "https://cloud.r-project.org"))

cran_packages <- c(
  "yaml", "readr", "dplyr", "tidyr", "stringr", "tibble", "ggplot2", "pheatmap",
  "openxlsx", "patchwork", "pROC", "caret", "glmnet", "randomForest", "Boruta",
  "e1071", "xgboost", "WGCNA", "survival", "survminer", "ggpubr", "UpSetR",
  "pROC", "forcats", "data.table", "Matrix", "remotes", "msigdbr", "circlize",
  "igraph", "ggraph", "tidygraph", "cowplot",
  "httr", "httr2", "jsonlite"
)

bioc_packages <- c(
  "GEOquery", "Biobase", "limma", "DESeq2", "edgeR", "sva", "clusterProfiler",
  "ReactomePA", "org.Hs.eg.db", "GSVA", "fgsea", "ComplexHeatmap", "UCell",
  "AUCell", "SingleR", "celldex", "SingleCellExperiment",
  "scDblFinder", "enrichplot", "slingshot", "tradeSeq", "STRINGdb"
)

seurat_packages <- c(
  "Seurat", "SeuratObject", "harmony"
)

github_packages <- list(
  DoubletFinder = "chris-mcginnis-ucsf/DoubletFinder",
  SeuratDisk = "mojaveazure/seurat-disk",
  monocle3 = "cole-trapnell-lab/monocle3",
  CellChat = "sqjin/CellChat",
  nichenetr = "saeyslab/nichenetr",
  liana = "saezlab/liana",
  scTenifoldKnk = "cailab-tamu/scTenifoldKnk"
)

install_if_missing <- function(pkg, bioc = FALSE) {
  if (requireNamespace(pkg, quietly = TRUE)) {
    return(invisible(TRUE))
  }
  tryCatch({
    if (bioc) {
      if (!requireNamespace("BiocManager", quietly = TRUE)) {
        install.packages("BiocManager")
      }
      BiocManager::install(pkg, ask = FALSE, update = FALSE)
    } else {
      install.packages(pkg)
    }
  }, error = function(e) {
    warning("Package install failed for ", pkg, ": ", e$message)
    invisible(FALSE)
  })
}

invisible(lapply(cran_packages, install_if_missing, bioc = FALSE))
invisible(lapply(bioc_packages, install_if_missing, bioc = TRUE))
invisible(lapply(seurat_packages, install_if_missing, bioc = FALSE))
for (pkg in names(github_packages)) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    if (!requireNamespace("remotes", quietly = TRUE)) {
      install.packages("remotes")
    }
    tryCatch(
      remotes::install_github(github_packages[[pkg]], upgrade = "never"),
      error = function(e) warning("Optional GitHub package install failed for ", pkg, ": ", e$message)
    )
  }
}
message("Package installation check completed.")



source(file.path("scripts", "00_setup", "utils_io.R"))
source(file.path("scripts", "00_setup", "utils_plot.R"))

config <- read_config()
set.seed(config$subcluster$seed)
require_package("Seurat")
require_package("clusterProfiler", bioc = TRUE)
require_package("ReactomePA", bioc = TRUE)
require_package("org.Hs.eg.db", bioc = TRUE)
require_package("ggplot2")
require_package("msigdbr")

log_file <- file.path(path_from_config(config, "logs"), "subtype_DEG_GSEA_log.txt")
prefixes <- c("EC", "SMC", "Fibroblast", "Macrophage")
all_deg <- list()
all_gsea <- list()

run_deg <- function(obj, ident1, ident2, group_by, comparison, major) {
  Idents(obj) <- obj@meta.data[[group_by]]
  if (!all(c(ident1, ident2) %in% levels(Idents(obj)))) return(NULL)
  deg <- Seurat::FindMarkers(
    obj, ident.1 = ident1, ident.2 = ident2,
    min.pct = config$subcluster$DEG$min_pct,
    logfc.threshold = config$subcluster$DEG$logfc_threshold,
    test.use = config$subcluster$DEG$test_use
  )
  if (nrow(deg) == 0) return(NULL)
  deg$gene <- rownames(deg)
  deg$comparison <- comparison
  deg$major_celltype <- major
  deg
}

run_gsea <- function(deg, comparison, major) {
  fc_col <- grep("avg_log2FC|avg_logFC", colnames(deg), value = TRUE)[1]
  if (is.na(fc_col) || nrow(deg) < 20) return(NULL)
  ranks <- deg[[fc_col]]
  names(ranks) <- deg$gene
  ranks <- sort(ranks[!is.na(ranks) & !duplicated(names(ranks))], decreasing = TRUE)
  map <- tryCatch(clusterProfiler::bitr(names(ranks), fromType = "SYMBOL", toType = "ENTREZID", OrgDb = org.Hs.eg.db::org.Hs.eg.db), error = function(e) NULL)
  if (is.null(map) || nrow(map) < 10) return(NULL)
  eranks <- ranks[map$SYMBOL]
  names(eranks) <- map$ENTREZID
  eranks <- sort(eranks, decreasing = TRUE)
  symbol_ranks <- ranks[map$SYMBOL]
  names(symbol_ranks) <- map$SYMBOL
  symbol_ranks <- sort(symbol_ranks, decreasing = TRUE)
  out_list <- list()
  reactome <- tryCatch(ReactomePA::gsePathway(eranks, organism = "human", pvalueCutoff = 1, verbose = FALSE), error = function(e) NULL)
  if (!is.null(reactome)) {
    tmp <- as.data.frame(reactome)
    tmp$gene_set_db <- "Reactome"
    out_list$Reactome <- tmp
  }
  go <- tryCatch(clusterProfiler::gseGO(eranks, OrgDb = org.Hs.eg.db::org.Hs.eg.db, ont = "BP", pvalueCutoff = 1, verbose = FALSE), error = function(e) NULL)
  if (!is.null(go)) {
    tmp <- as.data.frame(go)
    tmp$gene_set_db <- "GO_BP"
    out_list$GO_BP <- tmp
  }
  kegg <- tryCatch(clusterProfiler::gseKEGG(eranks, organism = "hsa", pvalueCutoff = 1, verbose = FALSE), error = function(e) NULL)
  if (!is.null(kegg)) {
    tmp <- as.data.frame(kegg)
    tmp$gene_set_db <- "KEGG"
    out_list$KEGG <- tmp
  }
  hallmark <- tryCatch({
    msig <- msigdbr::msigdbr(species = "Homo sapiens", category = "H")
    terms <- split(msig$gene_symbol, msig$gs_name)
    clusterProfiler::GSEA(symbol_ranks, TERM2GENE = stack(terms)[, c("ind", "values")], pvalueCutoff = 1, verbose = FALSE)
  }, error = function(e) NULL)
  if (!is.null(hallmark)) {
    tmp <- as.data.frame(hallmark)
    tmp$gene_set_db <- "Hallmark"
    out_list$Hallmark <- tmp
  }
  if (length(out_list) == 0) return(NULL)
  out <- do.call(rbind, out_list)
  out$comparison <- comparison
  out$major_celltype <- major
  out
}

for (prefix in prefixes) {
  path <- file.path(path_from_config(config, "objects"), paste0(prefix, "_subcluster.rds"))
  if (!file.exists(path)) {
    log_message(paste("WARNING: missing object skipped:", prefix), log_file)
    next
  }
  obj <- readRDS(path)
  subtypes <- unique(obj$pathological_subtype)
  for (st in subtypes) {
    sub <- obj[, obj$pathological_subtype == st]
    if (length(unique(sub$group)) > 1 && ncol(sub) >= 20) {
      sub$group_binary <- ifelse(sub$group == "Control", "Control", "PAH_PH")
      deg <- run_deg(sub, "PAH_PH", "Control", "group_binary", paste(st, "PAH_PH_vs_Control"), prefix)
      if (!is.null(deg)) {
        all_deg[[length(all_deg) + 1]] <- deg
        gsea <- run_gsea(deg, paste(st, "PAH_PH_vs_Control"), prefix)
        if (!is.null(gsea)) all_gsea[[length(all_gsea) + 1]] <- gsea
      }
    }
  }
  reference <- subtypes[grep("Normal|Contractile|General|Classical", subtypes, ignore.case = TRUE)][1]
  if (!is.na(reference)) {
    for (st in setdiff(subtypes, reference)) {
      deg <- run_deg(obj, st, reference, "pathological_subtype", paste(st, "vs", reference), prefix)
      if (!is.null(deg)) {
        all_deg[[length(all_deg) + 1]] <- deg
        gsea <- run_gsea(deg, paste(st, "vs", reference), prefix)
        if (!is.null(gsea)) all_gsea[[length(all_gsea) + 1]] <- gsea
      }
    }
  }
}

deg_all <- if (length(all_deg) == 0) data.frame() else do.call(rbind, all_deg)
gsea_all <- if (length(all_gsea) == 0) data.frame() else do.call(rbind, all_gsea)
safe_write_csv(deg_all, file.path(path_from_config(config, "tables"), "subtype_DEG_all_comparisons.csv"))
if (nrow(deg_all) > 0) {
  pcol <- if ("p_val_adj" %in% colnames(deg_all)) "p_val_adj" else "p_val"
  safe_write_csv(deg_all[deg_all[[pcol]] < config$subcluster$DEG$adjusted_p_cutoff, , drop = FALSE], file.path(path_from_config(config, "tables"), "subtype_DEG_significant.csv"))
} else {
  safe_write_csv(data.frame(), file.path(path_from_config(config, "tables"), "subtype_DEG_significant.csv"))
}
safe_write_csv(gsea_all, file.path(path_from_config(config, "tables"), "subtype_GSEA_results.csv"))

if (nrow(deg_all) > 0) {
  fc_col <- grep("avg_log2FC|avg_logFC", colnames(deg_all), value = TRUE)[1]
  p_col <- if ("p_val_adj" %in% colnames(deg_all)) "p_val_adj" else "p_val"
  plot_df <- deg_all[deg_all$comparison == unique(deg_all$comparison)[1], ]
  p <- ggplot2::ggplot(plot_df, ggplot2::aes(.data[[fc_col]], -log10(.data[[p_col]]))) +
    ggplot2::geom_point(alpha = 0.7, size = 1) +
    ggplot2::labs(title = paste("Subtype DEG:", unique(plot_df$comparison)[1]), x = "log2FC", y = "-log10 adjusted P") +
    theme_publication()
  save_ggplot(p, file.path(path_from_config(config, "figures"), "subtype_DEG_volcano_selected.pdf"), width = 6, height = 5)
}
if (nrow(gsea_all) > 0) {
  top <- head(gsea_all[order(gsea_all$p.adjust), ], 20)
  p <- ggplot2::ggplot(top, ggplot2::aes(reorder(Description, NES), NES, color = p.adjust)) +
    ggplot2::geom_point(size = 3) +
    ggplot2::coord_flip() +
    ggplot2::labs(title = "Selected subtype GSEA", x = "Pathway", y = "NES") +
    theme_publication()
  save_ggplot(p, file.path(path_from_config(config, "figures"), "subtype_GSEA_dotplot_selected.pdf"), width = 8, height = 6)
  save_ggplot(p, file.path(path_from_config(config, "figures"), "subtype_GSEA_ridgeplot_selected.pdf"), width = 8, height = 6)
}
writeLines(c("subtype DEG/GSEA log", paste("timestamp:", Sys.time()), paste("DEG comparisons:", length(all_deg)), paste("GSEA comparisons:", length(all_gsea)), capture.output(sessionInfo())), log_file)

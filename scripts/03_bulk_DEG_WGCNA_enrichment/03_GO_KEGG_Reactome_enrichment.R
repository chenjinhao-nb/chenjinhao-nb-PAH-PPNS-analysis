source(file.path("scripts", "00_setup", "utils_io.R"))
source(file.path("scripts", "00_setup", "utils_plot.R"))

config <- read_config()
set.seed(config$project$seed)
require_package("clusterProfiler", bioc = TRUE)
require_package("ReactomePA", bioc = TRUE)
require_package("org.Hs.eg.db", bioc = TRUE)
require_package("ggplot2")

deg <- read_csv_if_exists(file.path(path_from_config(config, "tables"), "DEG_all.csv"))
sig <- deg[deg$direction %in% c("up", "down"),]
if (nrow(sig) == 0) {
  stop("No significant DEG found for enrichment.", call. = FALSE)
}

gene_map <- clusterProfiler::bitr(unique(sig$gene), fromType = "SYMBOL", toType = "ENTREZID", OrgDb = org.Hs.eg.db::org.Hs.eg.db)
entrez <- unique(gene_map$ENTREZID)

ego <- clusterProfiler::enrichGO(entrez, OrgDb = org.Hs.eg.db::org.Hs.eg.db, ont = "BP", pAdjustMethod = "BH", readable = TRUE)
ekegg <- clusterProfiler::enrichKEGG(entrez, organism = "hsa", pAdjustMethod = "BH")
ereactome <- ReactomePA::enrichPathway(entrez, organism = "human", pAdjustMethod = "BH", readable = TRUE)

safe_write_csv(as.data.frame(ego), file.path(path_from_config(config, "tables"), "GO_BP_enrichment.csv"))
safe_write_csv(as.data.frame(ekegg), file.path(path_from_config(config, "tables"), "KEGG_enrichment.csv"))
safe_write_csv(as.data.frame(ereactome), file.path(path_from_config(config, "tables"), "Reactome_enrichment.csv"))

pdf(file.path(path_from_config(config, "figures"), "GO_KEGG_Reactome_dotplot.pdf"), width = 10, height = 8)
print(clusterProfiler::dotplot(ego, showCategory = 15, title = "GO Biological Process"))
print(clusterProfiler::dotplot(ekegg, showCategory = 15, title = "KEGG"))
print(clusterProfiler::dotplot(ereactome, showCategory = 15, title = "Reactome"))
dev.off()

save_session_info(config, "03_GO_KEGG_Reactome_enrichment")

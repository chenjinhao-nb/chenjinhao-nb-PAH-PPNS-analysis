source(file.path("scripts", "00_setup", "utils_io.R"))

config <- read_config()
set.seed(config$project$seed)
require_package("clusterProfiler", bioc = TRUE)
require_package("ReactomePA", bioc = TRUE)
require_package("org.Hs.eg.db", bioc = TRUE)

deg <- read_csv_if_exists(file.path(path_from_config(config, "tables"), "DEG_all.csv"))
ranks <- deg$logFC
names(ranks) <- deg$gene
ranks <- sort(ranks[!is.na(ranks) & !duplicated(names(ranks))], decreasing = TRUE)

gene_map <- clusterProfiler::bitr(names(ranks), fromType = "SYMBOL", toType = "ENTREZID", OrgDb = org.Hs.eg.db::org.Hs.eg.db)
entrez_ranks <- ranks[gene_map$SYMBOL]
names(entrez_ranks) <- gene_map$ENTREZID
entrez_ranks <- sort(entrez_ranks, decreasing = TRUE)

reactome_gsea <- ReactomePA::gsePathway(entrez_ranks, organism = "human", pvalueCutoff = 1, verbose = FALSE)
safe_write_csv(as.data.frame(reactome_gsea), file.path(path_from_config(config, "tables"), "GSEA_Reactome_results.csv"))

pdf(file.path(path_from_config(config, "figures"), "GSEA_Reactome_dotplot.pdf"), width = 8, height = 6)
print(clusterProfiler::dotplot(reactome_gsea, showCategory = 20, title = "Reactome GSEA"))
dev.off()

save_session_info(config, "04_GSEA_Hallmark_Reactome")

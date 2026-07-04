source(file.path("scripts", "00_setup", "utils_io.R"))

config <- read_config()
set.seed(config$project$seed)
require_package("WGCNA")
require_package("pheatmap")

WGCNA::allowWGCNAThreads()

expr_df <- read_csv_if_exists(file.path(path_from_config(config, "tables"), "bulk_expression_batch_corrected.csv"))
meta <- read_csv_if_exists(file.path(path_from_config(config, "tables"), "bulk_metadata_clean.csv"))
expr <- as.matrix(expr_df[, -1, drop = FALSE])
rownames(expr) <- expr_df[[1]]
meta <- meta[match(colnames(expr), meta$sample_id), , drop = FALSE]

vars <- apply(expr, 1, stats::var, na.rm = TRUE)
top_n <- min(config$analysis$wgcna_top_variable_genes, length(vars))
expr <- expr[names(sort(vars, decreasing = TRUE))[seq_len(top_n)], , drop = FALSE]
datExpr <- t(expr)

gsg <- WGCNA::goodSamplesGenes(datExpr, verbose = 3)
if (!gsg$allOK) {
  datExpr <- datExpr[gsg$goodSamples, gsg$goodGenes]
  meta <- meta[rownames(datExpr), , drop = FALSE]
}

powers <- c(1:10, 12, 14, 16, 18, 20)
sft <- WGCNA::pickSoftThreshold(datExpr, powerVector = powers, verbose = 5)
soft_power <- sft$powerEstimate
if (is.na(soft_power)) soft_power <- 6

pdf(file.path(path_from_config(config, "figures"), "WGCNA_soft_threshold.pdf"), width = 9, height = 5)
par(mfrow = c(1, 2))
plot(sft$fitIndices[, 1], -sign(sft$fitIndices[, 3]) * sft$fitIndices[, 2],
  xlab = "Soft threshold power", ylab = "Scale-free fit index", type = "b"
)
abline(h = 0.8, col = "red", lty = 2)
plot(sft$fitIndices[, 1], sft$fitIndices[, 5],
  xlab = "Soft threshold power", ylab = "Mean connectivity", type = "b"
)
dev.off()

net <- WGCNA::blockwiseModules(
  datExpr,
  power = soft_power,
  TOMType = "unsigned",
  minModuleSize = 30,
  reassignThreshold = 0,
  mergeCutHeight = 0.25,
  numericLabels = TRUE,
  pamRespectsDendro = FALSE,
  saveTOMs = FALSE,
  verbose = 3
)

module_colors <- WGCNA::labels2colors(net$colors)
MEs <- WGCNA::moduleEigengenes(datExpr, colors = module_colors)$eigengenes
trait <- data.frame(PAH_status = ifelse(meta$group == "PAH", 1, 0))
rownames(trait) <- rownames(datExpr)
module_trait_cor <- stats::cor(MEs, trait, use = "pairwise.complete.obs")
module_trait_p <- WGCNA::corPvalueStudent(module_trait_cor, nrow(datExpr))

gene_modules <- data.frame(gene = colnames(datExpr), module = module_colors)
safe_write_csv(gene_modules, file.path(path_from_config(config, "tables"), "WGCNA_module_genes.csv"))
safe_write_csv(data.frame(module = rownames(module_trait_cor), cor = module_trait_cor[, 1], p_value = module_trait_p[, 1]), file.path(path_from_config(config, "tables"), "WGCNA_module_trait_correlation.csv"))

pheatmap::pheatmap(
  module_trait_cor,
  display_numbers = signif(module_trait_p, 2),
  filename = file.path(path_from_config(config, "figures"), "WGCNA_module_trait_heatmap.pdf"),
  width = 5,
  height = 7
)

safe_write_rds(list(net = net, MEs = MEs, metadata = meta, module_trait_cor = module_trait_cor), file.path(path_from_config(config, "objects"), "WGCNA_results.rds"))
save_session_info(config, "06_WGCNA_modules")

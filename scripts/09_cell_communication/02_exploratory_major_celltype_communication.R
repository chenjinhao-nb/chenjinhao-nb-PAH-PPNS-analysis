source(file.path("scripts", "00_setup", "utils_io.R"))

config <- read_config()
tables_dir <- path_from_config(config, "tables")
objects_dir <- path_from_config(config, "objects")
logs_dir <- path_from_config(config, "logs")
figures_dir <- file.path(path_from_config(config, "figures"), "exploratory_communication")
ensure_dir(tables_dir)
ensure_dir(logs_dir)
ensure_dir(figures_dir)

log_file <- file.path(logs_dir, "exploratory_major_celltype_communication_log.txt")
if (file.exists(log_file)) file.remove(log_file)
log_step <- function(...) log_message(paste(..., collapse = ""), log_file)

require_package("Seurat")
suppressPackageStartupMessages(library(Seurat))

lr <- data.frame(
  pathway = c(
    "VCAM1_integrin", "VCAM1_integrin", "VCAM1_integrin", "VCAM1_integrin",
    "S100A8A9_inflammatory", "S100A8A9_inflammatory", "S100A8A9_inflammatory", "S100A8A9_inflammatory",
    "LTBP1_TGFb_ECM", "LTBP1_TGFb_ECM", "LTBP1_TGFb_ECM", "LTBP1_TGFb_ECM",
    "NT5E_adenosine", "NT5E_adenosine", "NT5E_adenosine", "NT5E_adenosine",
    "CSF3R_myeloid", "CSF3R_myeloid", "inflammatory", "inflammatory", "chemokine", "chemokine",
    "ECM_integrin", "ECM_integrin", "TGFb"
  ),
  ligand = toupper(c(
    "VCAM1", "VCAM1", "VCAM1", "VCAM1",
    "S100A8", "S100A9", "S100A8", "S100A9",
    "LTBP1", "LTBP1", "TGFB1", "TGFB1",
    "NT5E", "NT5E", "NT5E", "ENTPD1",
    "CSF3", "CSF3", "IL6", "TNF", "CCL2", "CXCL8",
    "POSTN", "FN1", "TGFB1"
  )),
  receptor = toupper(c(
    "ITGA4", "ITGB1", "ITGAL", "ITGB2",
    "TLR4", "TLR4", "AGER", "AGER",
    "TGFBR1", "TGFBR2", "TGFBR1", "TGFBR2",
    "ADORA2A", "ADORA2B", "ADORA1", "ADORA2A",
    "CSF3R", "CSF3R", "IL6R", "TNFRSF1A", "CCR2", "CXCR2",
    "ITGAV", "ITGA5", "TGFBR2"
  )),
  target_gene = c(
    rep("VCAM1", 4), rep("S100A9", 4), rep("LTBP1", 4), rep("NT5E", 4),
    rep("CSF3R", 2), "VCAM1", "S100A9", "S100A9", "S100A9", "LTBP1", "LTBP1", "LTBP1"
  ),
  stringsAsFactors = FALSE
)

qc <- read_csv_if_exists(file.path(tables_dir, "exploratory_communication_input_QC.csv"))
ready_pairs <- qc[qc$ready_for_communication, , drop = FALSE]
obj <- readRDS(file.path(objects_dir, "STEP5_primary_scRNA_atlas.rds"))
meta <- obj@meta.data
assay <- DefaultAssay(obj)
expr <- tryCatch(SeuratObject::GetAssayData(obj, assay = assay, layer = "data"), error = function(e) NULL)
if (is.null(expr)) expr <- tryCatch(SeuratObject::GetAssayData(obj, assay = assay, slot = "data"), error = function(e) NULL)
if (is.null(expr)) expr <- log1p(SeuratObject::GetAssayData(obj, assay = assay, layer = "counts"))

rn <- toupper(rownames(expr))
genes <- unique(c(lr$ligand, lr$receptor))
genes <- genes[genes %in% rn]
gene_idx <- match(genes, rn)
expr_small <- as.matrix(expr[gene_idx, , drop = FALSE])
rownames(expr_small) <- genes

meta2 <- data.frame(
  celltype = as.character(meta$celltype),
  group2 = ifelse(toupper(meta$group) %in% c("PAH", "IPAH", "PH"), "PAH", "Control"),
  sample_id = as.character(meta$sample_id),
  dataset_id = as.character(meta$dataset_id),
  stringsAsFactors = FALSE
)

group_key <- paste(meta2$celltype, meta2$group2, sep = "||")
group_sum <- rowsum(t(expr_small), group_key, reorder = FALSE)
group_n <- as.numeric(table(factor(group_key, levels = rownames(group_sum))))
group_avg <- sweep(group_sum, 1, group_n, "/")

sample_key <- paste(meta2$celltype, meta2$sample_id, sep = "||")
sample_sum <- rowsum(t(expr_small), sample_key, reorder = FALSE)
sample_n <- as.numeric(table(factor(sample_key, levels = rownames(sample_sum))))
sample_avg <- sweep(sample_sum, 1, sample_n, "/")
sample_key_df <- do.call(rbind, strsplit(rownames(sample_avg), "\\|\\|"))
sample_info <- data.frame(
  celltype = sample_key_df[, 1],
  sample_id = sample_key_df[, 2],
  dataset_id = meta2$dataset_id[match(sample_key_df[, 2], meta2$sample_id)],
  group = meta2$group2[match(sample_key_df[, 2], meta2$sample_id)],
  stringsAsFactors = FALSE
)

avg_group <- function(gene, celltype, group) {
  key <- paste(celltype, group, sep = "||")
  if (!(gene %in% colnames(group_avg)) || !(key %in% rownames(group_avg))) return(0)
  as.numeric(group_avg[key, gene])
}
avg_sample <- function(gene, celltype, sample_id) {
  key <- paste(celltype, sample_id, sep = "||")
  if (!(gene %in% colnames(sample_avg)) || !(key %in% rownames(sample_avg))) return(NA_real_)
  as.numeric(sample_avg[key, gene])
}

sample_scores <- list()
interaction_rows <- list()
for (i in seq_len(nrow(ready_pairs))) {
  sender <- ready_pairs$sender_celltype[i]
  receiver <- ready_pairs$receiver_celltype[i]
  samples <- intersect(sample_info$sample_id[sample_info$celltype == sender], sample_info$sample_id[sample_info$celltype == receiver])
  for (j in seq_len(nrow(lr))) {
    ligand <- lr$ligand[j]
    receptor <- lr$receptor[j]
    control_score <- avg_group(ligand, sender, "Control") * avg_group(receptor, receiver, "Control")
    pah_score <- avg_group(ligand, sender, "PAH") * avg_group(receptor, receiver, "PAH")
    sample_df <- do.call(rbind, lapply(samples, function(sid) {
      lig <- avg_sample(ligand, sender, sid)
      rec <- avg_sample(receptor, receiver, sid)
      if (!is.finite(lig) || !is.finite(rec)) return(NULL)
      data.frame(
        pathway = lr$pathway[j],
        ligand = ligand,
        receptor = receptor,
        sender_celltype = sender,
        receiver_celltype = receiver,
        sample_id = sid,
        dataset_id = sample_info$dataset_id[match(sid, sample_info$sample_id)],
        group = sample_info$group[match(sid, sample_info$sample_id)],
        sample_score = lig * rec,
        target_gene = lr$target_gene[j],
        stringsAsFactors = FALSE
      )
    }))
    if (is.null(sample_df)) sample_df <- data.frame()
    sample_scores[[length(sample_scores) + 1]] <- sample_df
    pval <- if (nrow(sample_df) >= 4 && length(unique(sample_df$group)) == 2) {
      tryCatch(stats::wilcox.test(sample_score ~ group, data = sample_df)$p.value, error = function(e) NA_real_)
    } else NA_real_
    interaction_rows[[length(interaction_rows) + 1]] <- data.frame(
      pathway = lr$pathway[j],
      ligand = ligand,
      receptor = receptor,
      sender_celltype = sender,
      receiver_celltype = receiver,
      communication_score_Control = control_score,
      communication_score_PAH = pah_score,
      delta_PAH_minus_Control = pah_score - control_score,
      p_value = pval,
      target_gene_related = TRUE,
      target_gene = lr$target_gene[j],
      evidence_level = "exploratory_major_celltype_expression_product",
      interpretation_boundary = "predicted cell-cell interaction pattern only; not experimentally validated communication",
      stringsAsFactors = FALSE
    )
  }
}

interactions <- do.call(rbind, interaction_rows)
interactions$FDR <- p.adjust(interactions$p_value, method = "BH")
interactions <- interactions[order(interactions$FDR, -abs(interactions$delta_PAH_minus_Control)), , drop = FALSE]
safe_write_csv(interactions, file.path(tables_dir, "exploratory_cellchat_major_celltype_interactions.csv"))

summary <- aggregate(delta_PAH_minus_Control ~ sender_celltype + receiver_celltype, interactions, sum, na.rm = TRUE)
summary$direction <- ifelse(summary$delta_PAH_minus_Control > 0, "PAH_increased", ifelse(summary$delta_PAH_minus_Control < 0, "PAH_decreased", "no_change"))
safe_write_csv(summary, file.path(tables_dir, "exploratory_communication_PAH_vs_Control_summary.csv"))
target_axes <- interactions[interactions$target_gene %in% c("S100A9", "VCAM1", "NT5E", "CSF3R", "LTBP1"), , drop = FALSE]
safe_write_csv(target_axes, file.path(tables_dir, "exploratory_target_related_LR_axes.csv"))
sample_scores_df <- do.call(rbind, sample_scores)
safe_write_csv(sample_scores_df, file.path(tables_dir, "exploratory_communication_sample_level_scores.csv"))

plot_network <- function(group_name, path) {
  vals <- if (group_name == "PAH") "communication_score_PAH" else "communication_score_Control"
  net <- aggregate(interactions[[vals]], interactions[, c("sender_celltype", "receiver_celltype")], sum, na.rm = TRUE)
  names(net)[3] <- "score"
  grDevices::pdf(path, width = 7, height = 6)
  graphics::plot.new()
  graphics::text(0.5, 0.92, paste("Exploratory communication network", group_name), cex = 1.2)
  y <- seq(0.8, 0.15, length.out = nrow(net))
  graphics::text(0.05, y, paste(net$sender_celltype, "->", net$receiver_celltype), adj = 0, cex = 0.75)
  graphics::text(0.85, y, sprintf("%.3f", net$score), adj = 1, cex = 0.75)
  grDevices::dev.off()
}
plot_network("Control", file.path(figures_dir, "communication_major_celltype_network_Control.pdf"))
plot_network("PAH", file.path(figures_dir, "communication_major_celltype_network_PAH.pdf"))

grDevices::pdf(file.path(figures_dir, "communication_PAH_vs_Control_delta_heatmap.pdf"), width = 7, height = 6)
mat <- xtabs(delta_PAH_minus_Control ~ sender_celltype + receiver_celltype, summary)
graphics::image(seq_len(nrow(mat)), seq_len(ncol(mat)), as.matrix(mat), axes = FALSE,
                col = grDevices::colorRampPalette(c("#2C7FB8", "white", "#D95F02"))(50),
                xlab = "Sender", ylab = "Receiver", main = "PAH-Control communication delta")
graphics::axis(1, at = seq_len(nrow(mat)), labels = rownames(mat), las = 2, cex.axis = 0.7)
graphics::axis(2, at = seq_len(ncol(mat)), labels = colnames(mat), las = 2, cex.axis = 0.7)
grDevices::dev.off()

grDevices::pdf(file.path(figures_dir, "target_related_LR_axes_dotplot.pdf"), width = 9, height = 6)
top <- head(target_axes[order(-abs(target_axes$delta_PAH_minus_Control)), ], 40)
graphics::par(mar = c(10, 5, 3, 1))
graphics::plot(seq_len(nrow(top)), top$delta_PAH_minus_Control,
               pch = 19, col = ifelse(top$delta_PAH_minus_Control > 0, "#D95F02", "#2C7FB8"),
               xaxt = "n", xlab = "", ylab = "PAH-Control delta",
               main = "Target-related exploratory LR axes")
graphics::axis(1, at = seq_len(nrow(top)), labels = paste(top$target_gene, top$ligand, top$receptor, sep = ":"), las = 2, cex.axis = 0.55)
grDevices::dev.off()

log_step("Exploratory major-celltype communication analysis completed.")
log_step("Detected LR rows: ", nrow(interactions))
log_step("Target-related LR axes: ", nrow(target_axes))

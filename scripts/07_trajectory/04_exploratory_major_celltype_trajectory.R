source(file.path("scripts", "00_setup", "utils_io.R"))

config <- read_config()
tables_dir <- path_from_config(config, "tables")
objects_dir <- path_from_config(config, "objects")
logs_dir <- path_from_config(config, "logs")
figures_dir <- file.path(path_from_config(config, "figures"), "exploratory_trajectory")
ensure_dir(tables_dir)
ensure_dir(logs_dir)
ensure_dir(figures_dir)

log_file <- file.path(logs_dir, "exploratory_major_celltype_trajectory_log.txt")
if (file.exists(log_file)) file.remove(log_file)
log_step <- function(...) log_message(paste(..., collapse = ""), log_file)

require_package("Seurat")
require_package("ggplot2")
suppressPackageStartupMessages(library(Seurat))
suppressPackageStartupMessages(library(ggplot2))

module_list <- list(
  ECM = c("COL1A1", "COL1A2", "COL3A1", "COL5A1", "COL6A1", "DCN", "LUM", "OGN", "MFAP4", "POSTN", "FN1", "LTBP1"),
  inflammation = c("S100A8", "S100A9", "IL1B", "TNF", "CXCL8", "CCL2", "VCAM1", "ICAM1", "CSF3R"),
  vascular_activation = c("VCAM1", "ICAM1", "SELE", "NT5E", "EPHA3", "KDR", "VWF", "PECAM1")
)
module_list <- lapply(module_list, toupper)

sig_path <- file.path(tables_dir, "PPNS_signature_final_QC_recommended.csv")
if (!file.exists(sig_path)) sig_path <- file.path(tables_dir, "PPNS_signature_final.csv")
signature <- read_csv_if_exists(sig_path)
sig_col <- if ("gene" %in% names(signature)) "gene" else names(signature)[1]
ppns_genes <- unique(toupper(trimws(as.character(signature[[sig_col]]))))
ppns_genes <- ppns_genes[nzchar(ppns_genes)]

qc <- read_csv_if_exists(file.path(tables_dir, "trajectory_input_QC_major_celltypes.csv"))
ready_ct <- qc$celltype[qc$ready_for_exploratory_trajectory]

obj <- readRDS(file.path(objects_dir, "STEP5_primary_scRNA_atlas.rds"))
meta <- obj@meta.data
assay <- DefaultAssay(obj)
expr <- tryCatch(SeuratObject::GetAssayData(obj, assay = assay, layer = "data"), error = function(e) NULL)
if (is.null(expr)) expr <- tryCatch(SeuratObject::GetAssayData(obj, assay = assay, slot = "data"), error = function(e) NULL)
if (is.null(expr)) expr <- log1p(SeuratObject::GetAssayData(obj, assay = assay, layer = "counts"))
umap <- Embeddings(obj, "umap")
pca <- Embeddings(obj, "pca")

score_module <- function(mat, genes, cells) {
  genes <- intersect(genes, toupper(rownames(mat)))
  rn <- toupper(rownames(mat))
  idx <- which(rn %in% genes)
  if (length(idx) == 0) return(rep(NA_real_, length(cells)))
  Matrix::colMeans(mat[idx, cells, drop = FALSE])
}

pseudotime_rows <- list()
sample_rows <- list()
assoc_rows <- list()
has_slingshot <- requireNamespace("slingshot", quietly = TRUE)

for (ct in ready_ct) {
  cells <- rownames(meta)[meta$celltype == ct]
  set.seed(abs(sum(utf8ToInt(ct))))
  if (length(cells) > 5000) {
    groups <- meta[cells, "group"]
    keep <- unlist(lapply(split(cells, groups), function(x) sample(x, min(length(x), ceiling(5000 * length(x) / length(cells))))))
    cells <- unique(keep)
  }
  emb <- umap[cells, , drop = FALSE]
  pca_ct <- pca[cells, seq_len(min(10, ncol(pca))), drop = FALSE]
  ppns <- score_module(expr, ppns_genes, cells)
  ecm <- score_module(expr, module_list$ECM, cells)
  inflammation <- score_module(expr, module_list$inflammation, cells)
  vascular <- score_module(expr, module_list$vascular_activation, cells)
  groups <- as.character(meta[cells, "group"])

  trajectory_method <- "PC1_low_PPNS_projection_fallback"
  root_rule <- "Control-enriched low-PPNS cells used as low-state orientation"
  pseudotime <- NULL
  if (has_slingshot && nrow(emb) >= 500) {
    sds <- tryCatch({
      km <- stats::kmeans(scale(pca_ct), centers = min(6, max(2, floor(nrow(pca_ct) / 500))), iter.max = 50)
      cl <- as.character(km$cluster)
      root_scores <- tapply(ppns, cl, mean, na.rm = TRUE)
      control_prop <- tapply(toupper(groups) %in% c("CONTROL", "CTRL", "HEALTHY", "NORMAL"), cl, mean)
      root_cluster <- names(sort(scale(root_scores)[, 1] - scale(control_prop)[, 1]))[1]
      root_rule <<- paste0("slingshot start cluster=", root_cluster, "; low PPNS and Control-enriched orientation")
      slingshot::slingshot(emb, clusterLabels = cl, start.clus = root_cluster)
    }, error = function(e) {
      log_step("WARNING: slingshot failed for ", ct, ": ", conditionMessage(e))
      NULL
    })
    if (!is.null(sds)) {
      pt <- tryCatch(slingshot::slingPseudotime(sds)[, 1], error = function(e) NULL)
      if (!is.null(pt) && sum(is.finite(pt)) > 100) {
        pseudotime <- pt
        trajectory_method <- "slingshot_UMAP_major_celltype"
      }
    }
  }
  if (is.null(pseudotime)) {
    pc1 <- pca_ct[, 1]
    low_state <- ppns <= stats::quantile(ppns, 0.25, na.rm = TRUE) & toupper(groups) %in% c("CONTROL", "CTRL", "HEALTHY", "NORMAL")
    if (mean(pc1[low_state], na.rm = TRUE) > mean(pc1[!low_state], na.rm = TRUE)) pc1 <- -pc1
    pseudotime <- as.numeric(scale(pc1))
    pseudotime <- pseudotime - min(pseudotime, na.rm = TRUE)
    pseudotime <- pseudotime / max(pseudotime, na.rm = TRUE)
  }
  group_binary <- factor(ifelse(toupper(groups) %in% c("PAH", "IPAH", "PH"), "PAH", "Control"))
  group_p <- tryCatch(stats::wilcox.test(pseudotime ~ group_binary)$p.value, error = function(e) NA_real_)
  cor_fun <- function(x) suppressWarnings(stats::cor(pseudotime, x, method = "spearman", use = "pairwise.complete.obs"))
  sample_df <- data.frame(
    cell = cells,
    celltype = ct,
    group = groups,
    dataset_id = meta[cells, "dataset_id"],
    sample_id = meta[cells, "sample_id"],
    UMAP_1 = emb[, 1],
    UMAP_2 = emb[, 2],
    pseudotime = pseudotime,
    PPNS_score = ppns,
    ECM_score = ecm,
    inflammation_score = inflammation,
    vascular_activation_score = vascular,
    stringsAsFactors = FALSE
  )
  pseudotime_rows[[length(pseudotime_rows) + 1]] <- sample_df
  sample_rows[[length(sample_rows) + 1]] <- aggregate(
    cbind(pseudotime, PPNS_score, ECM_score, inflammation_score, vascular_activation_score) ~ celltype + dataset_id + sample_id + group,
    sample_df,
    mean,
    na.rm = TRUE
  )
  qc_row <- qc[qc$celltype == ct, , drop = FALSE]
  assoc_rows[[length(assoc_rows) + 1]] <- data.frame(
    celltype = ct,
    trajectory_method = trajectory_method,
    n_cells_used = length(cells),
    root_rule = root_rule,
    pseudotime_group_association = group_p,
    PPNS_pseudotime_correlation = cor_fun(ppns),
    ECM_pseudotime_correlation = cor_fun(ecm),
    inflammation_pseudotime_correlation = cor_fun(inflammation),
    vascular_activation_pseudotime_correlation = cor_fun(vascular),
    sample_level_support = "sample_level_mean_exported_not_primary_mechanism",
    dataset_dominance_warning = qc_row$dataset_dominance_warning,
    interpretation_level = "exploratory_major_celltype_transcriptional_gradient_only",
    stringsAsFactors = FALSE
  )

  safe_ct <- sanitize_filename(ct)
  utils::capture.output({
    p1 <- ggplot(sample_df, aes(UMAP_1, UMAP_2, color = pseudotime)) +
      geom_point(size = 0.25, alpha = 0.7) +
      scale_color_viridis_c() +
      theme_classic() +
      labs(title = paste(ct, "exploratory pseudotime"), color = "Pseudotime")
    ggsave(file.path(figures_dir, paste0("trajectory_", safe_ct, "_UMAP_pseudotime.pdf")), p1, width = 7, height = 5)
    p2 <- ggplot(sample_df, aes(pseudotime, PPNS_score, color = group)) +
      geom_point(size = 0.35, alpha = 0.4) +
      geom_smooth(method = "loess", se = FALSE) +
      theme_classic() +
      labs(title = paste(ct, "PPNS over exploratory pseudotime"))
    ggsave(file.path(figures_dir, paste0("trajectory_", safe_ct, "_PPNS_over_pseudotime.pdf")), p2, width = 7, height = 5)
    long <- data.frame(
      pseudotime = rep(sample_df$pseudotime, 3),
      score = c(sample_df$ECM_score, sample_df$inflammation_score, sample_df$vascular_activation_score),
      module = rep(c("ECM", "inflammation", "vascular_activation"), each = nrow(sample_df))
    )
    p3 <- ggplot(long, aes(pseudotime, score, color = module)) +
      geom_smooth(method = "loess", se = FALSE) +
      theme_classic() +
      labs(title = paste(ct, "modules over exploratory pseudotime"))
    ggsave(file.path(figures_dir, paste0("trajectory_", safe_ct, "_module_over_pseudotime.pdf")), p3, width = 7, height = 5)
  })
  log_step("Completed exploratory trajectory for ", ct, " using ", trajectory_method)
}

pseudotime_by_cell <- do.call(rbind, pseudotime_rows)
sample_summary <- do.call(rbind, sample_rows)
assoc <- do.call(rbind, assoc_rows)
safe_write_csv(pseudotime_by_cell, file.path(tables_dir, "exploratory_trajectory_pseudotime_by_cell.csv"))
safe_write_csv(sample_summary, file.path(tables_dir, "exploratory_trajectory_sample_level_summary.csv"))
safe_write_csv(assoc, file.path(tables_dir, "exploratory_trajectory_module_association.csv"))

log_step("Exploratory major-celltype trajectory analysis completed.")

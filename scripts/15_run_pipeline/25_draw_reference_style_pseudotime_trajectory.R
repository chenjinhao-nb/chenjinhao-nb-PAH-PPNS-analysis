source(file.path("scripts", "00_setup", "utils_io.R"))

config <- read_config()
tables_dir <- path_from_config(config, "tables")
figures_dir <- file.path(path_from_config(config, "figures"), "exploratory_trajectory_reference_style")
logs_dir <- path_from_config(config, "logs")
ensure_dir(figures_dir)
ensure_dir(logs_dir)

log_file <- file.path(logs_dir, "reference_style_pseudotime_trajectory_log.txt")
if (file.exists(log_file)) file.remove(log_file)
log_step <- function(...) log_message(paste(..., collapse = ""), log_file)

require_package("ggplot2")
suppressPackageStartupMessages(library(ggplot2))

pt_path <- file.path(tables_dir, "exploratory_trajectory_pseudotime_by_cell.csv")
if (!file.exists(pt_path)) stop("Missing required table: ", pt_path)

pt <- read.csv(pt_path, stringsAsFactors = FALSE, check.names = FALSE)
smc <- pt[pt$celltype == "Smooth muscle cells", , drop = FALSE]
if (nrow(smc) < 100) stop("Too few Smooth muscle cells in pseudotime table.")

num_cols <- c("UMAP_1", "UMAP_2", "pseudotime", "PPNS_score", "ECM_score",
              "inflammation_score", "vascular_activation_score")
for (cc in intersect(num_cols, names(smc))) smc[[cc]] <- suppressWarnings(as.numeric(smc[[cc]]))
smc <- smc[is.finite(smc$UMAP_1) & is.finite(smc$UMAP_2) & is.finite(smc$pseudotime), , drop = FALSE]

rescale01 <- function(x) {
  rng <- range(x, na.rm = TRUE)
  if (!all(is.finite(rng)) || diff(rng) == 0) return(rep(0, length(x)))
  (x - rng[1]) / diff(rng)
}

make_backbone <- function(df, bins = 55) {
  df <- df[order(df$pseudotime), , drop = FALSE]
  q <- unique(stats::quantile(df$pseudotime, probs = seq(0, 1, length.out = bins + 1), na.rm = TRUE))
  if (length(q) < 8) {
    q <- seq(min(df$pseudotime, na.rm = TRUE), max(df$pseudotime, na.rm = TRUE), length.out = bins + 1)
  }
  df$pt_bin <- cut(df$pseudotime, breaks = q, include.lowest = TRUE, labels = FALSE)
  centers <- aggregate(cbind(UMAP_1, UMAP_2, pseudotime) ~ pt_bin, df, median, na.rm = TRUE)
  centers <- centers[order(centers$pseudotime), , drop = FALSE]
  if (nrow(centers) >= 12) {
    idx <- seq_len(nrow(centers))
    centers$UMAP_1 <- stats::predict(stats::loess(UMAP_1 ~ idx, data = centers, span = 0.28))
    centers$UMAP_2 <- stats::predict(stats::loess(UMAP_2 ~ idx, data = centers, span = 0.28))
  }
  centers
}

try_add_vsmc_scores <- function(df) {
  df$contractile_score <- NA_real_
  df$synthetic_score <- NA_real_
  df$vsmc_state <- NA_character_

  obj_path <- file.path(path_from_config(config, "objects"), "SMC_subcluster.rds")
  if (!file.exists(obj_path) || !requireNamespace("SeuratObject", quietly = TRUE)) {
    log_step("SMC object or SeuratObject not available; using remodeling-score fallback for state strata.")
    remodeling <- rescale01(df$ECM_score) + rescale01(df$PPNS_score)
    df$vsmc_state <- ifelse(remodeling >= stats::median(remodeling, na.rm = TRUE),
                            "Remodeling-high VSMC-like", "Remodeling-low VSMC-like")
    return(df)
  }

  obj <- tryCatch(readRDS(obj_path), error = function(e) {
    log_step("Could not read SMC object: ", conditionMessage(e))
    NULL
  })
  if (is.null(obj)) return(df)

  mat <- tryCatch(SeuratObject::GetAssayData(obj, assay = SeuratObject::DefaultAssay(obj), layer = "data"),
                  error = function(e) NULL)
  if (is.null(mat)) {
    mat <- tryCatch(SeuratObject::GetAssayData(obj, assay = SeuratObject::DefaultAssay(obj), slot = "data"),
                    error = function(e) NULL)
  }
  if (is.null(mat)) {
    log_step("Could not read SMC expression matrix; using remodeling-score fallback for state strata.")
    remodeling <- rescale01(df$ECM_score) + rescale01(df$PPNS_score)
    df$vsmc_state <- ifelse(remodeling >= stats::median(remodeling, na.rm = TRUE),
                            "Remodeling-high VSMC-like", "Remodeling-low VSMC-like")
    return(df)
  }

  shared <- intersect(df$cell, colnames(mat))
  if (length(shared) < 100) {
    log_step("Too few shared cells between pseudotime table and SMC object; using remodeling-score fallback.")
    remodeling <- rescale01(df$ECM_score) + rescale01(df$PPNS_score)
    df$vsmc_state <- ifelse(remodeling >= stats::median(remodeling, na.rm = TRUE),
                            "Remodeling-high VSMC-like", "Remodeling-low VSMC-like")
    return(df)
  }

  rn_upper <- toupper(rownames(mat))
  score_genes <- function(genes, cells) {
    idx <- which(rn_upper %in% toupper(genes))
    if (length(idx) == 0) return(rep(NA_real_, length(cells)))
    as.numeric(Matrix::colMeans(mat[idx, cells, drop = FALSE]))
  }

  contractile_genes <- c("ACTA2", "TAGLN", "MYH11", "CNN1", "TPM2", "MYL9")
  synthetic_genes <- c("COL1A1", "COL3A1", "FN1", "VIM", "LGALS3", "SPP1", "MMP2", "MMP9")
  tmp <- data.frame(
    cell = shared,
    contractile_score = score_genes(contractile_genes, shared),
    synthetic_score = score_genes(synthetic_genes, shared),
    stringsAsFactors = FALSE
  )
  df <- merge(df, tmp, by = "cell", all.x = TRUE, suffixes = c("", ".calc"))
  df$contractile_score <- ifelse(is.finite(df$contractile_score.calc), df$contractile_score.calc, df$contractile_score)
  df$synthetic_score <- ifelse(is.finite(df$synthetic_score.calc), df$synthetic_score.calc, df$synthetic_score)
  df$contractile_score.calc <- NULL
  df$synthetic_score.calc <- NULL

  delta <- scale(df$synthetic_score)[, 1] - scale(df$contractile_score)[, 1]
  df$vsmc_state <- ifelse(delta >= stats::median(delta, na.rm = TRUE),
                          "Synthetic-like VSMC", "Contractile-like VSMC")
  log_step("Computed VSMC state scores from marker genes for ", sum(is.finite(delta)), " cells.")
  df
}

smc <- try_add_vsmc_scores(smc)
smc$Pseudotime_scaled <- rescale01(smc$pseudotime)
smc$PPNS_scaled <- rescale01(smc$PPNS_score)
smc$group <- factor(smc$group, levels = c("Control", "PAH"))
smc$vsmc_state <- factor(smc$vsmc_state)
backbone <- make_backbone(smc)

plot_limits <- function(df) {
  x <- stats::quantile(df$UMAP_1, probs = c(0.005, 0.995), na.rm = TRUE)
  y <- stats::quantile(df$UMAP_2, probs = c(0.005, 0.995), na.rm = TRUE)
  xpad <- diff(x) * 0.08
  ypad <- diff(y) * 0.08
  list(x = c(x[1] - xpad, x[2] + xpad), y = c(y[1] - ypad, y[2] + ypad))
}
lims <- plot_limits(smc)

theme_ref <- function() {
  theme_classic(base_size = 11) +
    theme(
      plot.title = element_text(face = "bold", hjust = 0.5, size = 12),
      axis.title = element_text(size = 11),
      axis.text = element_text(size = 9),
      legend.title = element_text(size = 10),
      legend.text = element_text(size = 9),
      strip.background = element_blank(),
      strip.text = element_text(face = "bold", size = 10)
    )
}

base_layers <- function() {
  list(
    geom_path(data = backbone, aes(UMAP_1, UMAP_2), inherit.aes = FALSE,
              linewidth = 0.8, color = "black", alpha = 0.9),
    geom_point(data = backbone, aes(UMAP_1, UMAP_2), inherit.aes = FALSE,
               size = 0.55, color = "black", alpha = 0.9)
  )
}

save_plot_pair <- function(p, stem, width = 7, height = 5) {
  pdf_path <- file.path(figures_dir, paste0(stem, ".pdf"))
  png_path <- file.path(figures_dir, paste0(stem, ".png"))
  ggsave(pdf_path, p, width = width, height = height, useDingbats = FALSE)
  ggsave(png_path, p, width = width, height = height, dpi = 300)
  log_step("Wrote ", pdf_path)
  invisible(c(pdf_path, png_path))
}

p_pseudotime <- ggplot(smc, aes(UMAP_1, UMAP_2, color = Pseudotime_scaled)) +
  geom_point(size = 0.45, alpha = 0.8) +
  base_layers() +
  scale_color_viridis_c(option = "plasma", name = "Pseudotime") +
  labs(title = "Smooth muscle cells", x = "Component 1", y = "Component 2",
       subtitle = "Exploratory pseudotime trajectory") +
  coord_cartesian(xlim = lims$x, ylim = lims$y) +
  theme_ref()
save_plot_pair(p_pseudotime, "SMC_reference_style_trajectory_pseudotime")

p_group <- ggplot(smc, aes(UMAP_1, UMAP_2, color = group)) +
  geom_point(size = 0.45, alpha = 0.75) +
  base_layers() +
  scale_color_manual(values = c(Control = "#2C7FB8", PAH = "#D7301F"), drop = FALSE, name = "group") +
  labs(title = "Smooth muscle cells", x = "Component 1", y = "Component 2",
       subtitle = "Exploratory trajectory colored by PAH status") +
  coord_cartesian(xlim = lims$x, ylim = lims$y) +
  theme_ref()
save_plot_pair(p_group, "SMC_reference_style_trajectory_group")

p_ppns <- ggplot(smc, aes(UMAP_1, UMAP_2, color = PPNS_scaled)) +
  geom_point(size = 0.45, alpha = 0.8) +
  base_layers() +
  scale_color_viridis_c(option = "magma", name = "PPNS score") +
  labs(title = "Smooth muscle cells", x = "Component 1", y = "Component 2",
       subtitle = "Exploratory trajectory colored by PPNS") +
  coord_cartesian(xlim = lims$x, ylim = lims$y) +
  theme_ref()
save_plot_pair(p_ppns, "SMC_reference_style_trajectory_PPNS")

p_state_group <- ggplot(smc, aes(UMAP_1, UMAP_2, color = group)) +
  geom_point(size = 0.38, alpha = 0.75) +
  geom_path(data = backbone, aes(UMAP_1, UMAP_2), inherit.aes = FALSE,
            linewidth = 0.75, color = "black", alpha = 0.85) +
  facet_wrap(~vsmc_state, nrow = 1) +
  scale_color_manual(values = c(Control = "#2C7FB8", PAH = "#D7301F"), drop = FALSE, name = "group") +
  labs(title = "Score-stratified VSMC trajectory", x = "Component 1", y = "Component 2",
       subtitle = "Exploratory, not lineage proof") +
  coord_cartesian(xlim = lims$x, ylim = lims$y) +
  theme_ref()
save_plot_pair(p_state_group, "SMC_reference_style_trajectory_VSMC_state_group", width = 9, height = 4.6)

state_file_stem <- function(x) {
  x <- gsub("[^A-Za-z0-9]+", "_", x)
  gsub("_$", "", gsub("^_", "", x))
}

for (state_name in levels(smc$vsmc_state)) {
  state_df <- smc[smc$vsmc_state == state_name, , drop = FALSE]
  if (nrow(state_df) < 50) next
  state_backbone <- make_backbone(state_df)
  p_one_state <- ggplot(state_df, aes(UMAP_1, UMAP_2, color = group)) +
    geom_point(size = 0.5, alpha = 0.78) +
    geom_path(data = state_backbone, aes(UMAP_1, UMAP_2), inherit.aes = FALSE,
              linewidth = 0.8, color = "black", alpha = 0.9) +
    geom_point(data = state_backbone, aes(UMAP_1, UMAP_2), inherit.aes = FALSE,
               size = 0.55, color = "black", alpha = 0.9) +
    scale_color_manual(values = c(Control = "#2C7FB8", PAH = "#D7301F"), drop = FALSE, name = "group") +
    labs(title = state_name, x = "Component 1", y = "Component 2",
         subtitle = "Exploratory VSMC trajectory, not lineage proof") +
    coord_cartesian(xlim = lims$x, ylim = lims$y) +
    theme_ref()
  save_plot_pair(
    p_one_state,
    paste0("SMC_reference_style_trajectory_", state_file_stem(state_name), "_group"),
    width = 6.4,
    height = 5.2
  )
}

export <- smc[, intersect(c("cell", "group", "dataset_id", "sample_id", "UMAP_1", "UMAP_2",
                            "pseudotime", "Pseudotime_scaled", "PPNS_score", "PPNS_scaled",
                            "contractile_score", "synthetic_score", "vsmc_state"), names(smc))]
safe_write_csv(export, file.path(tables_dir, "SMC_reference_style_trajectory_plot_data.csv"))
log_step("Reference-style exploratory SMC trajectory plotting completed.")

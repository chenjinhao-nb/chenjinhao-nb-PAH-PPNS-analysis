source(file.path("scripts", "00_setup", "utils_io.R"))

config <- read_config()
tables_dir <- path_from_config(config, "tables")
objects_dir <- path_from_config(config, "objects")
figures_dir <- file.path(path_from_config(config, "figures"), "exploratory_trajectory_reference_style")
logs_dir <- path_from_config(config, "logs")
ensure_dir(figures_dir)
ensure_dir(logs_dir)

log_file <- file.path(logs_dir, "fibroblast_reference_style_pseudotime_trajectory_log.txt")
if (file.exists(log_file)) file.remove(log_file)
log_step <- function(...) log_message(paste(..., collapse = ""), log_file)

require_package("ggplot2")
suppressPackageStartupMessages(library(ggplot2))

pt_path <- file.path(tables_dir, "exploratory_trajectory_pseudotime_by_cell.csv")
if (!file.exists(pt_path)) stop("Missing required table: ", pt_path)

pt <- read.csv(pt_path, stringsAsFactors = FALSE, check.names = FALSE)
fib <- pt[pt$celltype == "Fibroblasts", , drop = FALSE]
if (nrow(fib) < 100) stop("Too few Fibroblasts in pseudotime table.")

num_cols <- c("UMAP_1", "UMAP_2", "pseudotime", "PPNS_score", "ECM_score",
              "inflammation_score", "vascular_activation_score")
for (cc in intersect(num_cols, names(fib))) fib[[cc]] <- suppressWarnings(as.numeric(fib[[cc]]))
fib <- fib[is.finite(fib$UMAP_1) & is.finite(fib$UMAP_2) & is.finite(fib$pseudotime), , drop = FALSE]

rescale01 <- function(x) {
  rng <- range(x, na.rm = TRUE)
  if (!all(is.finite(rng)) || diff(rng) == 0) return(rep(0, length(x)))
  (x - rng[1]) / diff(rng)
}

make_backbone <- function(df, bins = 60) {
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
    centers$UMAP_1 <- stats::predict(stats::loess(UMAP_1 ~ idx, data = centers, span = 0.30))
    centers$UMAP_2 <- stats::predict(stats::loess(UMAP_2 ~ idx, data = centers, span = 0.30))
  }
  centers
}

plot_limits <- function(df) {
  x <- stats::quantile(df$UMAP_1, probs = c(0.005, 0.995), na.rm = TRUE)
  y <- stats::quantile(df$UMAP_2, probs = c(0.005, 0.995), na.rm = TRUE)
  xpad <- diff(x) * 0.08
  ypad <- diff(y) * 0.08
  list(x = c(x[1] - xpad, x[2] + xpad), y = c(y[1] - ypad, y[2] + ypad))
}

try_add_fibroblast_scores <- function(df) {
  df$homeostatic_score <- NA_real_
  df$activated_score <- NA_real_
  df$fibroblast_state <- NA_character_

  obj_path <- file.path(objects_dir, "Fibroblast_subcluster.rds")
  if (!file.exists(obj_path) || !requireNamespace("SeuratObject", quietly = TRUE)) {
    log_step("Fibroblast object or SeuratObject not available; using module-score fallback.")
    activation <- rescale01(df$ECM_score) + rescale01(df$inflammation_score) + rescale01(df$PPNS_score)
    df$fibroblast_state <- ifelse(activation >= stats::median(activation, na.rm = TRUE),
                                  "Activated/inflammatory-like fibroblast",
                                  "Homeostatic/adventitial-like fibroblast")
    return(df)
  }

  obj <- tryCatch(readRDS(obj_path), error = function(e) {
    log_step("Could not read Fibroblast object: ", conditionMessage(e))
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
    log_step("Could not read Fibroblast expression matrix; using module-score fallback.")
    activation <- rescale01(df$ECM_score) + rescale01(df$inflammation_score) + rescale01(df$PPNS_score)
    df$fibroblast_state <- ifelse(activation >= stats::median(activation, na.rm = TRUE),
                                  "Activated/inflammatory-like fibroblast",
                                  "Homeostatic/adventitial-like fibroblast")
    return(df)
  }

  shared <- intersect(df$cell, colnames(mat))
  if (length(shared) < 100) {
    log_step("Too few shared cells; using module-score fallback.")
    activation <- rescale01(df$ECM_score) + rescale01(df$inflammation_score) + rescale01(df$PPNS_score)
    df$fibroblast_state <- ifelse(activation >= stats::median(activation, na.rm = TRUE),
                                  "Activated/inflammatory-like fibroblast",
                                  "Homeostatic/adventitial-like fibroblast")
    return(df)
  }

  rn_upper <- toupper(rownames(mat))
  score_genes <- function(genes, cells) {
    idx <- which(rn_upper %in% toupper(genes))
    if (length(idx) == 0) return(rep(NA_real_, length(cells)))
    as.numeric(Matrix::colMeans(mat[idx, cells, drop = FALSE]))
  }

  homeostatic_genes <- c("PI16", "CFD", "DPT", "DCN", "LUM", "OGN")
  activated_genes <- c("POSTN", "FN1", "COL1A1", "COL3A1", "ACTA2", "TAGLN",
                       "CXCL12", "CCL2", "IL6", "VCAM1", "ICAM1")
  tmp <- data.frame(
    cell = shared,
    homeostatic_score = score_genes(homeostatic_genes, shared),
    activated_score = score_genes(activated_genes, shared),
    stringsAsFactors = FALSE
  )
  df <- merge(df, tmp, by = "cell", all.x = TRUE, suffixes = c("", ".calc"))
  df$homeostatic_score <- ifelse(is.finite(df$homeostatic_score.calc), df$homeostatic_score.calc, df$homeostatic_score)
  df$activated_score <- ifelse(is.finite(df$activated_score.calc), df$activated_score.calc, df$activated_score)
  df$homeostatic_score.calc <- NULL
  df$activated_score.calc <- NULL

  delta <- scale(df$activated_score)[, 1] - scale(df$homeostatic_score)[, 1]
  df$fibroblast_state <- ifelse(delta >= stats::median(delta, na.rm = TRUE),
                                "Activated/inflammatory-like fibroblast",
                                "Homeostatic/adventitial-like fibroblast")
  log_step("Computed fibroblast state scores from marker genes for ", sum(is.finite(delta)), " cells.")
  df
}

fib <- try_add_fibroblast_scores(fib)
fib$Pseudotime_scaled <- rescale01(fib$pseudotime)
fib$PPNS_scaled <- rescale01(fib$PPNS_score)
fib$group <- factor(fib$group, levels = c("Control", "PAH"))
fib$fibroblast_state <- factor(fib$fibroblast_state)
backbone <- make_backbone(fib)
lims <- plot_limits(fib)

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

p_pseudotime <- ggplot(fib, aes(UMAP_1, UMAP_2, color = Pseudotime_scaled)) +
  geom_point(size = 0.42, alpha = 0.78) +
  base_layers() +
  scale_color_viridis_c(option = "plasma", name = "Pseudotime") +
  labs(title = "Fibroblasts", x = "Component 1", y = "Component 2",
       subtitle = "Exploratory pseudotime trajectory") +
  coord_cartesian(xlim = lims$x, ylim = lims$y) +
  theme_ref()
save_plot_pair(p_pseudotime, "Fibroblast_reference_style_trajectory_pseudotime")

p_group <- ggplot(fib, aes(UMAP_1, UMAP_2, color = group)) +
  geom_point(size = 0.42, alpha = 0.75) +
  base_layers() +
  scale_color_manual(values = c(Control = "#2C7FB8", PAH = "#D7301F"), drop = FALSE, name = "group") +
  labs(title = "Fibroblasts", x = "Component 1", y = "Component 2",
       subtitle = "Exploratory trajectory colored by PAH status") +
  coord_cartesian(xlim = lims$x, ylim = lims$y) +
  theme_ref()
save_plot_pair(p_group, "Fibroblast_reference_style_trajectory_group")

p_ppns <- ggplot(fib, aes(UMAP_1, UMAP_2, color = PPNS_scaled)) +
  geom_point(size = 0.42, alpha = 0.78) +
  base_layers() +
  scale_color_viridis_c(option = "magma", name = "PPNS score") +
  labs(title = "Fibroblasts", x = "Component 1", y = "Component 2",
       subtitle = "Exploratory trajectory colored by PPNS") +
  coord_cartesian(xlim = lims$x, ylim = lims$y) +
  theme_ref()
save_plot_pair(p_ppns, "Fibroblast_reference_style_trajectory_PPNS")

p_state_group <- ggplot(fib, aes(UMAP_1, UMAP_2, color = group)) +
  geom_point(size = 0.35, alpha = 0.75) +
  geom_path(data = backbone, aes(UMAP_1, UMAP_2), inherit.aes = FALSE,
            linewidth = 0.75, color = "black", alpha = 0.85) +
  facet_wrap(~fibroblast_state, nrow = 1) +
  scale_color_manual(values = c(Control = "#2C7FB8", PAH = "#D7301F"), drop = FALSE, name = "group") +
  labs(title = "Score-stratified fibroblast trajectory", x = "Component 1", y = "Component 2",
       subtitle = "Exploratory, not lineage proof") +
  coord_cartesian(xlim = lims$x, ylim = lims$y) +
  theme_ref()
save_plot_pair(p_state_group, "Fibroblast_reference_style_trajectory_state_group", width = 10.5, height = 4.8)

state_file_stem <- function(x) {
  x <- gsub("[^A-Za-z0-9]+", "_", x)
  gsub("_$", "", gsub("^_", "", x))
}

for (state_name in levels(fib$fibroblast_state)) {
  state_df <- fib[fib$fibroblast_state == state_name, , drop = FALSE]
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
         subtitle = "Exploratory fibroblast trajectory, not lineage proof") +
    coord_cartesian(xlim = lims$x, ylim = lims$y) +
    theme_ref()
  save_plot_pair(
    p_one_state,
    paste0("Fibroblast_reference_style_trajectory_", state_file_stem(state_name), "_group"),
    width = 6.8,
    height = 5.2
  )
}

export <- fib[, intersect(c("cell", "group", "dataset_id", "sample_id", "UMAP_1", "UMAP_2",
                            "pseudotime", "Pseudotime_scaled", "PPNS_score", "PPNS_scaled",
                            "homeostatic_score", "activated_score", "fibroblast_state"), names(fib))]
safe_write_csv(export, file.path(tables_dir, "Fibroblast_reference_style_trajectory_plot_data.csv"))
log_step("Reference-style exploratory fibroblast trajectory plotting completed.")

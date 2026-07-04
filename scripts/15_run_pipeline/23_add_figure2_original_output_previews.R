source(file.path("scripts", "00_setup", "utils_io.R"))

config <- read_config()
figures_dir <- path_from_config(config, "figures")
tables_dir <- path_from_config(config, "tables")
objects_dir <- path_from_config(config, "objects")
logs_dir <- path_from_config(config, "logs")
ensure_dir(logs_dir)

log_file <- file.path(logs_dir, "add_figure2_original_output_previews_log.txt")
if (file.exists(log_file)) file.remove(log_file)
log_step <- function(...) log_message(paste(..., collapse = ""), log_file)

need <- c("ggplot2", "dplyr")
missing <- need[!vapply(need, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing) > 0) stop("Missing package(s): ", paste(missing, collapse = ", "), call. = FALSE)
library(ggplot2)
library(dplyr)

theme_pub <- function(base_size = 10) {
  theme_minimal(base_size = base_size) +
    theme(
      plot.title = element_text(face = "bold", color = "#172033"),
      axis.text = element_text(color = "#172033"),
      panel.grid.minor = element_blank(),
      legend.title = element_text(face = "bold")
    )
}

go_path <- file.path(tables_dir, "GSE117261_GO_BP_enrichment.csv")
if (file.exists(go_path)) {
  go <- read.csv(go_path, stringsAsFactors = FALSE, check.names = FALSE)
  if (nrow(go) > 0 && all(c("Description", "p.adjust", "Count") %in% colnames(go))) {
    go2 <- go %>%
      mutate(
        neg_log10_fdr = -log10(p.adjust),
        Description = gsub("_", " ", Description)
      ) %>%
      arrange(p.adjust) %>%
      slice_head(n = 15) %>%
      arrange(neg_log10_fdr) %>%
      mutate(Description = factor(Description, levels = Description))
    p_go <- ggplot(go2, aes(neg_log10_fdr, Description, size = Count, color = p.adjust)) +
      geom_point(alpha = 0.9) +
      scale_color_gradient(low = "#B83232", high = "#2E6FAF", name = "FDR") +
      labs(title = "GSE117261 GO Biological Process", x = "-log10(FDR)", y = NULL, size = "Count") +
      theme_pub(10)
    ggsave(file.path(figures_dir, "GSE117261_GO_BP_dotplot.png"), p_go, width = 8.2, height = 5.6, dpi = 320)
    log_step("Generated PNG preview: GSE117261_GO_BP_dotplot.png")
  }
}

hub_path <- file.path(tables_dir, "GSE117261_WGCNA_hub_genes.csv")
if (file.exists(hub_path)) {
  hubs <- read.csv(hub_path, stringsAsFactors = FALSE, check.names = FALSE)
  if (nrow(hubs) > 0 && all(c("gene", "kME", "gene_trait_cor") %in% colnames(hubs))) {
    hubs2 <- hubs %>%
      mutate(abs_kME = abs(as.numeric(kME)), gene_trait_cor = as.numeric(gene_trait_cor)) %>%
      arrange(desc(abs_kME)) %>%
      slice_head(n = 20) %>%
      arrange(abs_kME) %>%
      mutate(gene = factor(gene, levels = gene))
    p_hub <- ggplot(hubs2, aes(abs_kME, gene, fill = gene_trait_cor)) +
      geom_col(width = 0.72) +
      scale_fill_gradient2(low = "#2E6FAF", mid = "white", high = "#B83232", name = "Gene-trait r") +
      labs(title = "GSE117261 WGCNA key-module hub genes", x = "|module membership kME|", y = NULL) +
      theme_pub(10)
    ggsave(file.path(figures_dir, "GSE117261_WGCNA_key_module_hub_gene_barplot.png"), p_hub, width = 7.2, height = 5.2, dpi = 320)
    log_step("Generated PNG preview: GSE117261_WGCNA_key_module_hub_gene_barplot.png")
  }
}

wgcna_path <- file.path(objects_dir, "GSE117261_WGCNA_results.rds")
if (file.exists(wgcna_path) && requireNamespace("WGCNA", quietly = TRUE)) {
  w <- readRDS(wgcna_path)
  if (!is.null(w$net) && !is.null(w$net$dendrograms) && length(w$net$dendrograms) > 0) {
    module_colors <- WGCNA::labels2colors(w$net$colors)
    png(file.path(figures_dir, "GSE117261_WGCNA_dendrogram_modules.png"), width = 2200, height = 1200, res = 220)
    WGCNA::plotDendroAndColors(
      w$net$dendrograms[[1]],
      module_colors[w$net$blockGenes[[1]]],
      "Modules",
      dendroLabels = FALSE,
      hang = 0.03,
      addGuide = TRUE,
      guideHang = 0.05,
      main = "GSE117261 WGCNA cluster dendrogram"
    )
    dev.off()
    log_step("Generated PNG preview: GSE117261_WGCNA_dendrogram_modules.png")
  }
}

soft_pdf <- file.path(figures_dir, "GSE117261_WGCNA_soft_threshold.pdf")
soft_png <- file.path(figures_dir, "GSE117261_WGCNA_soft_threshold.png")
converted_soft_threshold <- FALSE
if (file.exists(soft_pdf) && requireNamespace("magick", quietly = TRUE)) {
  converted_soft_threshold <- tryCatch({
    img <- magick::image_read_pdf(soft_pdf, density = 220)
    magick::image_write(img[1], soft_png, format = "png")
    TRUE
  }, error = function(e) {
    log_step("WARNING: magick PDF conversion failed for soft-threshold plot: ", e$message)
    FALSE
  })
  if (converted_soft_threshold) {
    log_step("Generated PNG preview by PDF conversion: GSE117261_WGCNA_soft_threshold.png")
  }
}

if (!converted_soft_threshold && requireNamespace("WGCNA", quietly = TRUE)) {
  expr_path <- file.path(tables_dir, "GSE117261_expression_clean.csv")
  if (file.exists(expr_path)) {
    expr <- read.csv(expr_path, stringsAsFactors = FALSE, check.names = FALSE, row.names = 1)
    expr <- as.matrix(expr)
    storage.mode(expr) <- "numeric"
    vars <- apply(expr, 1, stats::var, na.rm = TRUE)
    top_n <- min(5000, length(vars))
    expr2 <- expr[names(sort(vars, decreasing = TRUE))[seq_len(top_n)], , drop = FALSE]
    datExpr <- t(expr2)
    gsg <- WGCNA::goodSamplesGenes(datExpr, verbose = 0)
    if (!gsg$allOK) datExpr <- datExpr[gsg$goodSamples, gsg$goodGenes, drop = FALSE]
    powers <- c(1:10, 12, 14, 16, 18, 20)
    sft <- WGCNA::pickSoftThreshold(datExpr, powerVector = powers, networkType = "signed", verbose = 0)
    fit_df <- as.data.frame(sft$fitIndices)
    names(fit_df) <- make.names(names(fit_df))
    fit_df$power <- fit_df$Power
    fit_df$signed_R2 <- -sign(fit_df$slope) * fit_df$SFT.R.sq
    fit_df$mean_connectivity <- fit_df$mean.k.

    p1 <- ggplot(fit_df, aes(power, signed_R2)) +
      geom_hline(yintercept = 0.8, linetype = 2, color = "#B83232") +
      geom_line(color = "#172033", linewidth = 0.45) +
      geom_point(size = 2.2, color = "#172033") +
      scale_x_continuous(breaks = powers) +
      labs(title = "Scale-free topology fit", x = "Soft threshold power", y = "Signed R2") +
      theme_pub(9)
    p2 <- ggplot(fit_df, aes(power, mean_connectivity)) +
      geom_line(color = "#172033", linewidth = 0.45) +
      geom_point(size = 2.2, color = "#172033") +
      scale_x_continuous(breaks = powers) +
      labs(title = "Mean connectivity", x = "Soft threshold power", y = "Mean connectivity") +
      theme_pub(9)
    if (requireNamespace("patchwork", quietly = TRUE)) {
      p_soft <- p1 + p2 + patchwork::plot_annotation(title = "GSE117261 WGCNA soft-threshold selection")
    } else {
      p_soft <- p1
      log_step("WARNING: patchwork unavailable; soft-threshold PNG contains only scale-free fit panel.")
    }
    ggsave(soft_png, p_soft, width = 9, height = 5, dpi = 320)
    write.csv(fit_df, file.path(tables_dir, "GSE117261_WGCNA_soft_threshold_redraw_source.csv"),
              row.names = FALSE, quote = TRUE)
    log_step("Generated PNG preview by recalculation: GSE117261_WGCNA_soft_threshold.png")
  } else {
    log_step("WARNING: unable to regenerate soft-threshold PNG because expression matrix is missing.")
  }
}

log_step("Figure2 original-output preview update complete.")

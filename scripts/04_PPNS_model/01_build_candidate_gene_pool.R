source(file.path("scripts", "00_setup", "utils_io.R"))
source(file.path("scripts", "00_setup", "utils_plot.R"))
source(file.path("scripts", "00_setup", "utils_ml.R"))

config <- read_config()
ensure_config_dirs(config)
set.seed(config$project$seed)
require_package("ggplot2")

script_name <- "01_build_candidate_gene_pool"
log_file <- file.path(path_from_config(config, "logs"), paste0(script_name, ".log"))

fallback_gene_sets <- list(
  endothelial_activation = c("ICAM1", "VCAM1", "SELE", "VWF", "PECAM1", "KDR", "ENG", "ANGPT2", "FLT1"),
  endmt_related = c("VIM", "FN1", "COL1A1", "COL3A1", "ACTA2", "TAGLN", "SNAI1", "SNAI2", "TWIST1", "ZEB1"),
  smooth_muscle_proliferation_synthetic = c("ACTA2", "MYH11", "TAGLN", "CNN1", "COL1A1", "COL3A1", "FN1", "MKI67", "TOP2A", "PCNA", "POSTN"),
  fibroblast_ecm = c("COL1A1", "COL3A1", "COL5A1", "FN1", "DCN", "LUM", "POSTN", "THBS1", "MMP2", "MMP9", "TIMP1"),
  macrophage_inflammatory = c("IL1B", "TNF", "CCL2", "CXCL8", "SPP1", "MIF", "LGALS3", "C1QA", "C1QB", "CD68", "CD163", "APOE"),
  hypoxia_glycolysis = c("HIF1A", "VEGFA", "SLC2A1", "HK2", "LDHA", "PFKFB3", "CA9", "ENO1", "PGK1"),
  oxidative_stress_ferroptosis = c("SOD2", "GPX4", "NFE2L2", "HMOX1", "FTH1", "FTL", "ACSL4", "SLC7A11")
)

read_optional_csv <- function(path, label) {
  if (!file.exists(path)) {
    log_message(paste("WARNING: optional input missing and skipped:", label, path), log_file)
    return(NULL)
  }
  read_csv_if_exists(path)
}

clean_gene <- function(x) {
  x <- toupper(trimws(as.character(x)))
  unique(x[nzchar(x) & !is.na(x)])
}

source_records <- list()

deg_up_path <- file.path(path_from_config(config, "tables"), "DEG_up.csv")
deg_up <- read_optional_csv(deg_up_path, "PAH upregulated DEG")
if (!is.null(deg_up) && "gene" %in% names(deg_up)) {
  source_records$DEG <- data.frame(gene = clean_gene(deg_up$gene), source = "DEG", stringsAsFactors = FALSE)
}

module_path <- file.path(path_from_config(config, "tables"), "WGCNA_module_genes.csv")
module_cor_path <- file.path(path_from_config(config, "tables"), "WGCNA_module_trait_correlation.csv")
module_genes <- read_optional_csv(module_path, "WGCNA module genes")
module_cor <- read_optional_csv(module_cor_path, "WGCNA module trait correlation")
if (!is.null(module_genes) && !is.null(module_cor) && all(c("gene", "module") %in% names(module_genes))) {
  cor_col <- if ("cor" %in% names(module_cor)) "cor" else names(module_cor)[grep("cor", names(module_cor), ignore.case = TRUE)[1]]
  module_col <- if ("module" %in% names(module_cor)) "module" else names(module_cor)[1]
  positive_modules <- module_cor[[module_col]][module_cor[[cor_col]] > 0]
  positive_modules <- sub("^ME", "", positive_modules)
  source_records$WGCNA_module <- data.frame(
    gene = clean_gene(module_genes$gene[module_genes$module %in% positive_modules]),
    source = "WGCNA_module",
    stringsAsFactors = FALSE
  )
}

hub_path <- file.path(path_from_config(config, "tables"), "WGCNA_hub_genes.csv")
hub <- read_optional_csv(hub_path, "WGCNA hub genes")
if (!is.null(hub)) {
  gene_col <- intersect(c("gene", "Gene", "symbol", "SYMBOL"), names(hub))[1]
  if (!is.na(gene_col)) {
    source_records$WGCNA_hub <- data.frame(gene = clean_gene(hub[[gene_col]]), source = "WGCNA_hub", stringsAsFactors = FALSE)
  }
}

config_gene_sets <- list()
gene_sets_path <- file.path(project_root(), "config", "gene_sets.yaml")
if (file.exists(gene_sets_path)) {
  require_package("yaml")
  yaml_sets <- yaml::read_yaml(gene_sets_path)
  if (!is.null(yaml_sets$ppns_seed_markers)) {
    config_gene_sets <- lapply(yaml_sets$ppns_seed_markers, clean_gene)
  }
}
all_gene_sets <- c(fallback_gene_sets, config_gene_sets)
all_gene_sets <- lapply(all_gene_sets, clean_gene)

pathway_sources <- c(
  "endothelial_activation", "endmt_related", "smooth_muscle_proliferation_synthetic",
  "fibroblast_ecm", "macrophage_inflammatory", "hypoxia_glycolysis",
  "oxidative_stress_ferroptosis", "endothelial_glycolysis_endmt",
  "smooth_muscle_synthetic_proliferative"
)
cell_marker_sources <- c("endothelial_activation", "smooth_muscle_contractile", "fibroblast_ecm", "inflammatory_remodeling_macrophage", "macrophage_inflammatory")

source_records$pathway <- data.frame(
  gene = clean_gene(unlist(all_gene_sets[intersect(names(all_gene_sets), pathway_sources)])),
  source = "pathway",
  stringsAsFactors = FALSE
)
source_records$cell_marker <- data.frame(
  gene = clean_gene(unlist(all_gene_sets[intersect(names(all_gene_sets), cell_marker_sources)])),
  source = "cell_marker",
  stringsAsFactors = FALSE
)

records <- do.call(rbind, source_records)
records <- records[!is.na(records$gene) & nzchar(records$gene), , drop = FALSE]
records <- unique(records)

all_genes <- sort(unique(records$gene))
annotated <- data.frame(gene = all_genes, stringsAsFactors = FALSE)
annotated$source_DEG <- annotated$gene %in% records$gene[records$source == "DEG"]
annotated$source_WGCNA_module <- annotated$gene %in% records$gene[records$source == "WGCNA_module"]
annotated$source_WGCNA_hub <- annotated$gene %in% records$gene[records$source == "WGCNA_hub"]
annotated$source_pathway <- annotated$gene %in% records$gene[records$source == "pathway"]
annotated$source_cell_marker <- annotated$gene %in% records$gene[records$source == "cell_marker"]
source_cols <- grep("^source_", names(annotated), value = TRUE)
annotated$source_count <- rowSums(annotated[, source_cols, drop = FALSE])
annotated$candidate_priority <- ifelse(
  annotated$source_count >= config$ppns_model$candidate_high_source_count, "high",
  ifelse(annotated$source_count >= config$ppns_model$candidate_medium_source_count, "medium", "low")
)
annotated <- annotated[order(-annotated$source_count, annotated$gene), , drop = FALSE]

source_summary <- aggregate(gene ~ source, records, function(x) length(unique(x)))
names(source_summary) <- c("source", "gene_count")

safe_write_csv(records, file.path(path_from_config(config, "tables"), "PPNS_candidate_gene_sources.csv"))
safe_write_csv(data.frame(gene = annotated$gene), file.path(path_from_config(config, "tables"), "PPNS_candidate_genes_bulk_only.csv"))
safe_write_csv(annotated, file.path(path_from_config(config, "tables"), "PPNS_candidate_genes_annotated.csv"))

p <- ggplot2::ggplot(source_summary, ggplot2::aes(reorder(source, gene_count), gene_count, fill = source)) +
  ggplot2::geom_col(show.legend = FALSE) +
  ggplot2::coord_flip() +
  ggplot2::labs(title = "PPNS candidate gene sources", x = "Source", y = "Unique genes") +
  theme_publication()
save_ggplot(p, file.path(path_from_config(config, "figures"), "PPNS_candidate_gene_source_barplot.pdf"), width = 6, height = 4)

write_script_log(
  config,
  script_name,
  input_files = c(deg_up_path, module_path, hub_path, gene_sets_path),
  output_files = c("PPNS_candidate_gene_sources.csv", "PPNS_candidate_genes_bulk_only.csv", "PPNS_candidate_genes_annotated.csv"),
  n_genes = nrow(annotated),
  n_samples = NA
)

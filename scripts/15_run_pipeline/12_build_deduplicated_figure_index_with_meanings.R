source(file.path("scripts", "00_setup", "utils_io.R"))

config <- read_config()
figures_dir <- path_from_config(config, "figures")
logs_dir <- path_from_config(config, "logs")
results_dir <- normalizePath(file.path(figures_dir, ".."), winslash = "/", mustWork = FALSE)
index_dir <- file.path(results_dir, "figure_indexes")
ensure_dir(index_dir)
ensure_dir(logs_dir)

log_file <- file.path(logs_dir, "deduplicated_figure_index_log.txt")
if (file.exists(log_file)) file.remove(log_file)
log_step <- function(...) log_message(paste(..., collapse = ""), log_file)

inventory_path <- file.path(index_dir, "all_figures_article_logic_inventory.csv")
if (!file.exists(inventory_path)) {
  stop("Missing source inventory. Run scripts/15_run_pipeline/10_build_all_figures_article_logic_index.R first.", call. = FALSE)
}

html_escape <- function(x) {
  x <- as.character(x)
  x <- gsub("&", "&amp;", x, fixed = TRUE)
  x <- gsub("<", "&lt;", x, fixed = TRUE)
  x <- gsub(">", "&gt;", x, fixed = TRUE)
  x <- gsub('"', "&quot;", x, fixed = TRUE)
  x
}

to_url <- function(path) {
  paste0("file:///", gsub("\\\\", "/", normalizePath(path, winslash = "/", mustWork = FALSE)))
}

clean_key <- function(x) {
  x <- tolower(sub("\\.[^.]+$", "", basename(x)))
  x <- gsub("^preview_", "", x)
  x <- gsub("_copy$| copy$", "", x)
  x <- gsub("[^a-z0-9]+", "_", x)
  x <- gsub("_+", "_", x)
  gsub("^_|_$", "", x)
}

override_module <- function(stem, current_module, path) {
  s <- tolower(stem)
  p <- tolower(path)
  if (grepl("^figure1_|study_design", s)) {
    return("Figure 1 | Dataset and evidence overview panels")
  }
  if (grepl("^figure2_", s)) return("Figure 2 | Bulk DEG, enrichment, WGCNA and PPNS panels")
  if (grepl("^figure3_", s)) return("Figure 3 | scRNA PPNS cell-source panels")
  if (grepl("^figure4_", s)) return("Figure 4 | Subcluster robustness panels")
  if (grepl("^figure5_", s)) return("Figure 5 | PPI and target prioritization panels")
  if (grepl("^figure6_", s)) return("Figure 6 | Virtual perturbation and strict virtual KO panels")
  if (grepl("^figure7_", s)) return("Figure 7 | Trajectory and communication panels")
  if (grepl("^supplementary", s)) return("Supplementary | Interpretation boundary panels")
  if (grepl("scrna_qc|density|pca|expression_boxplot|boxplot|quality", s)) {
    return("Supplementary QC | Bulk and scRNA quality-control figures")
  }
  if (grepl("figure2_|bulk|gse117261|deg|wgcna|pathway|ppns_construction|auc|signature", s)) {
    return("Figure 2 | Bulk DEG, enrichment, WGCNA and PPNS panels")
  }
  if (grepl("scrna|immune_validation|cell_proportion|marker_dotplot", s)) {
    return("Figure 3 | scRNA atlas and PPNS projection original outputs")
  }
  if (grepl("fibroblast_subcluster|smc_subcluster|endothelial_subcluster|macrophage_monocyte_subcluster|subcluster", s)) {
    return("Figure 4 | Cell-type subcluster original outputs")
  }
  if (grepl("ppi|string|dgidb|drug", s) || grepl("ppi_readable", p)) {
    return("Figure 5 | PPI and druggability original outputs")
  }
  if (grepl("virtual|strict_virtual_ko|knockdown|perturbation|priority_update", s)) {
    return("Figure 6 | Virtual perturbation and strict virtual KO original outputs")
  }
  if (grepl("trajectory|pseudotime", s)) {
    return("Figure 7 | Exploratory trajectory original outputs")
  }
  if (grepl("communication|lr_axis|lr_axes|nichenet|cellchat|liana", s)) {
    return("Figure 7 | Exploratory cell communication original outputs")
  }
  current_module
}

infer_meaning <- function(stem, module) {
  s <- tolower(stem)
  if (grepl("figure1_a_dataset_counts", s)) return("展示纳入项目的数据集数量、数据类型和证据来源构成，用于说明分析基础。")
  if (grepl("figure1_b_evidence_sections", s)) return("展示不同证据板块在文章中的组织方式，说明 bulk、scRNA、PPI、虚拟扰动等证据如何分层。")
  if (grepl("figure1_c_evidence_hierarchy", s)) return("展示证据等级和解释边界，区分主线证据、支持性证据和探索性计算证据。")
  if (grepl("study_design_workflow|figure1_study", s)) return("展示整个 PAH 人源多组学分析流程，从数据筛选到 PPNS、细胞定位、靶点优先级和计算验证。")

  if (grepl("deg_counts", s)) return("展示 bulk 转录组差异表达结果数量，用于概括 PAH 与对照之间的基因表达改变规模。")
  if (grepl("pathway_terms|go_bp|kegg|reactome|hallmark|gsea|gsva", s)) return("展示差异基因或基因集富集到的通路和生物过程，用于解释 PAH 病理生态位相关功能。")
  if (grepl("feature_selection", s)) return("展示 PPNS 特征筛选来源和筛选稳定性，用于说明 signature 构建依据。")
  if (grepl("ppns_xgboost_shap", s)) return("展示 XGBoost SHAP 基因特征贡献；已排除模型 baseline/intercept 项，只保留真实基因特征用于解释 PPNS 模型。")
  if (grepl("signature_logfc|qc_signature", s)) return("展示 PPNS signature 基因在 discovery/validation 数据中的表达方向和一致性。")
  if (grepl("auc|roc", s)) return("展示 PPNS 或模型区分 PAH 与对照的 ROC/AUC 表现，用于评估分类能力。")
  if (grepl("ppns_group_difference|ppns.*violin|ppns.*box", s)) return("展示 PPNS 分数在 PAH 与对照或不同细胞类型/亚群间的分布差异。")
  if (grepl("volcano", s)) return("展示 bulk 差异表达火山图，突出显著上调和下调基因。")
  if (grepl("wgcna_module_trait", s)) return("展示 WGCNA 模块特征向量与 PAH 状态之间的相关性；模块名称使用 WGCNA 颜色命名，格子中同时报告 Pearson r 和 P 值。")
  if (grepl("deg_heatmap|heatmap", s) && grepl("gse117261|deg", s)) return("展示 bulk 差异基因表达热图，用于观察样本间表达模式和分组分离。")
  if (grepl("wgcna_soft", s)) return("展示 WGCNA 软阈值选择过程，用于确定共表达网络构建参数。")
  if (grepl("wgcna_dendrogram", s)) return("展示 WGCNA 基因聚类树和模块划分，用于识别共表达模块。")
  if (grepl("wgcna_key_module_hub", s)) return("展示关键 WGCNA 模块内 hub gene 排名，用于支持候选基因池。")

  if (grepl("umap_celltype", s)) return("展示整合 scRNA 图谱中细胞类型在 UMAP 空间的分布。")
  if (grepl("scrna_gse164493_umap_group|scrna_gse233189_umap_group", s)) return("该免疫验证数据为聚合矩阵，缺少细胞 barcode 到样本/病例的可靠映射；UMAP 中 group=Unknown 是方法学边界提示，不应解释为 PAH/Control 分组对照。")
  if (grepl("scrna_immune_validation_cell_proportion", s)) return("该免疫验证聚合矩阵缺少细胞 barcode 到样本/病例的可靠映射；细胞组成图仅作免疫细胞类型参考，不应解释为 PAH 与 Control 组间比例差异。")
  if (grepl("umap_group", s)) return("展示 scRNA 细胞按 PAH/Control 分组在 UMAP 空间的分布。")
  if (grepl("umap_dataset", s)) return("展示 scRNA 细胞按数据集来源在 UMAP 空间的分布，用于评估批次/来源结构。")
  if (grepl("ppns_featureplot", s)) return("展示 PPNS 分数或 signature 活性在 UMAP 空间的细胞定位。")
  if (grepl("ppns_dotplot", s)) return("展示 PPNS 分数或 signature 基因在不同细胞类型/分组中的聚合表达模式。")
  if (grepl("ppns_violin", s)) return("展示不同细胞类型或亚群中的 PPNS 分数分布。")
  if (grepl("marker_dotplot", s)) return("展示细胞类型或亚群 marker 基因表达，用于支持注释和亚群识别。")
  if (grepl("cell_proportion", s)) return("展示 PAH 与对照之间细胞组成比例差异。")
  if (grepl("immune_validation", s)) return("展示免疫相关 scRNA 验证数据中的细胞分布、PPNS 或 marker 模式。")

  if (grepl("subcluster_umap|subcluster.*umap", s)) return("展示指定细胞类型内部亚群在 UMAP 空间中的分布。")
  if (grepl("subcluster.*marker", s)) return("展示亚群 marker 表达，用于解释亚群身份和功能状态。")
  if (grepl("subcluster.*ppns", s)) return("展示指定细胞类型亚群中的 PPNS 分数或空间分布，用于定位高病理生态位亚群。")

  if (grepl("ppi_readable_top_hub_subnetwork", s)) return("展示筛选后的 STRING PPI hub 子网络，突出高连接度和 Tier 1 靶点，避免全网络过度拥挤。")
  if (grepl("ppi_readable_tier1_first_neighbor", s)) return("展示 Tier 1 候选靶点的一阶 STRING 邻居网络，用于说明关键靶点的直接互作环境。")
  if (grepl("ppi_readable_hub_degree", s)) return("展示 PPI hub 基因的 degree 和 betweenness 排名，用于识别网络中心候选靶点。")
  if (grepl("ppi_readable_module", s)) return("展示 PPI 连通模块大小和 Tier 1 构成，用于概括网络模块结构。")
  if (grepl("ppi_readable_top_string", s)) return("展示最高 STRING combined score 的互作边，用于报告置信度最高的 PPI 连接。")
  if (grepl("ppi_string|tier1_centered_network", s)) return("展示 STRING PPI 网络或 Tier 1 中心互作网络，属于计算互作证据。")
  if (grepl("ppi_hub", s)) return("展示 PPI hub gene 排名，用于支持网络中心性证据。")
  if (grepl("figure5_b2_dgidb_drug_target_links", s)) return("展示 DGIdb GraphQL API 返回的代表性药物-靶点链接；每个靶点最多显示 interaction score 最高的 5 个药物，完整 79 条记录保留在 source data。")
  if (grepl("figure5_b_druggability", s)) return("展示 DGIdb GraphQL API 返回的药物-靶点互作数量；0 表示当前 DGIdb 注释未返回已知互作，不代表上游靶点证据失败。")
  if (grepl("figure5_e_target_classes", s)) return("展示最终证据矩阵冻结后的靶点分层和证据块数量；unranked 表示支持性/背景性靶点未纳入主排序编号。")
  if (grepl("dgidb|drug", s)) return("展示 DGIdb/药物重定位相关计算注释，用于提示潜在药物-靶点假设。")

  if (grepl("ready_targets|ready_pairs", s)) return("展示进入虚拟扰动/虚拟敲低分析的候选靶点或靶点-细胞类型组合。")
  if (grepl("ppns_delta|predicted_ppns_delta", s)) return("展示虚拟敲低后预测 PPNS 变化，用于评估候选靶点对病理生态位分数的方向性影响。")
  if (grepl("module_delta", s)) return("展示虚拟扰动对模块活性或下游模块分数的预测变化。")
  if (grepl("seed_stability|robustness", s)) return("展示虚拟扰动结果在重复种子或稳健性评估中的一致性。")
  if (grepl("target_celltype_matrix", s)) return("展示候选靶点与细胞类型之间的虚拟敲低敏感性矩阵。")
  if (grepl("priority_update|final_target_priority", s)) return("展示整合虚拟扰动证据后的最终靶点优先级更新。")
  if (grepl("top_target_virtual.*network", s)) return("展示虚拟扰动预测的靶点-下游响应网络。")

  if (grepl("trajectory|pseudotime", s)) return("展示探索性拟时序轨迹、伪时间趋势或轨迹相关基因模式。")
  if (grepl("communication_major_celltype_network_control", s)) return("展示 Control 组主要细胞类型之间的探索性通讯网络。")
  if (grepl("communication_major_celltype_network_pah", s)) return("展示 PAH 组主要细胞类型之间的探索性通讯网络。")
  if (grepl("pah_vs_control_delta", s)) return("展示 PAH 相对 Control 的细胞通讯强度变化热图。")
  if (grepl("target_related_lr", s)) return("展示与候选靶点相关的 ligand-receptor 轴。")
  if (grepl("lr_axis_robustness", s)) return("展示细胞通讯 ligand-receptor 轴的稳健性或支持度。")

  if (grepl("interpretation|boundary|cannot|can|required_validation", s)) return("展示解释边界和后续验证需求，防止把计算证据误写成实验或因果证明。")
  if (grepl("density", s)) return("展示表达矩阵或样本分布的密度 QC 图。")
  if (grepl("pca", s)) return("展示样本 PCA 分布，用于评估分组、批次或离群样本。")
  if (grepl("expression_boxplot|boxplot", s)) return("展示样本表达分布箱线图，用于检查归一化和样本一致性。")

  paste0("展示 ", gsub("_", " ", stem), "；该图属于“", module, "”模块，用于支持对应分析结果的可视化解释。")
}

module_order <- c(
  "Figure 1 | Dataset and evidence overview panels" = 10,
  "Figure 2 | Bulk DEG, enrichment, WGCNA and PPNS panels" = 20,
  "Figure 2 | Bulk DEG, enrichment and WGCNA original outputs" = 21,
  "Figure 2 | PPNS construction and validation original outputs" = 22,
  "Figure 3 | scRNA PPNS cell-source panels" = 30,
  "Figure 3 | scRNA atlas and PPNS projection original outputs" = 31,
  "Figure 4 | Subcluster robustness panels" = 40,
  "Figure 4 | Cell-type subcluster original outputs" = 41,
  "Figure 5 | PPI and target prioritization panels" = 50,
  "Figure 5 | PPI and druggability original outputs" = 51,
  "Figure 6 | Virtual perturbation and strict virtual KO panels" = 60,
  "Figure 6 | Virtual perturbation and strict virtual KO original outputs" = 61,
  "Figure 7 | Trajectory and communication panels" = 70,
  "Figure 7 | Exploratory trajectory original outputs" = 71,
  "Figure 7 | Exploratory cell communication original outputs" = 72,
  "Supplementary | Interpretation boundary panels" = 80,
  "Supplementary QC | Bulk and scRNA quality-control figures" = 90,
  "Preview PNGs | Existing browser-ready previews" = 95,
  "Publication composite figures | Reference only" = 98,
  "Other generated figures" = 99
)

raw <- read_csv_if_exists(inventory_path)
raw$file_path <- normalizePath(raw$file_path, winslash = "/", mustWork = FALSE)
raw$file_stem <- sub("\\.[^.]+$", "", raw$file_name)
raw$concept_key <- vapply(raw$file_name, clean_key, character(1))
raw$extension <- tolower(raw$extension)

fig5d_readable <- grepl("figure5_d_fixed_target_ranking_readable", tolower(raw$file_stem))
if (any(fig5d_readable)) {
  raw$concept_key[fig5d_readable] <- "figure5_d_fixed_target_ranking"
  raw$file_stem[fig5d_readable] <- "Figure5_D_fixed_target_ranking"
  raw <- raw[!(grepl("figure5_d_fixed_target_ranking\\.pdf$", raw$file_name, ignore.case = TRUE) & !fig5d_readable), , drop = FALSE]
}

forbidden <- "legacy_unpublished_output|internal_resource_fix|proxy_output"
raw$excluded_method_boundary <- grepl(forbidden, raw$file_path, ignore.case = TRUE) |
  grepl(forbidden, raw$file_name, ignore.case = TRUE)
excluded <- raw[raw$excluded_method_boundary, , drop = FALSE]
raw <- raw[!raw$excluded_method_boundary, , drop = FALSE]

text_only <- paste(
  c(
    "sensitivity_context",
    "downstream_boundary",
    "interpretation_boundary",
    "interpretation_boundaries",
    "interpretation_can",
    "interpretation_cannot",
    "priority_boundary",
    "robustness_boundary",
    "sensitivity_boundary",
    "required_validation"
  ),
  collapse = "|"
)
raw$excluded_text_only_panel <- grepl(text_only, raw$file_path, ignore.case = TRUE) |
  grepl(text_only, raw$file_name, ignore.case = TRUE)
text_only_panels <- raw[raw$excluded_text_only_panel, , drop = FALSE]
raw <- raw[!raw$excluded_text_only_panel, , drop = FALSE]

raw$is_composite_main_figure <- grepl("/publication_figures/main_figures/|\\\\publication_figures\\\\main_figures\\\\", raw$file_path, ignore.case = TRUE)
composite_figures <- raw[raw$is_composite_main_figure, , drop = FALSE]
raw <- raw[!raw$is_composite_main_figure, , drop = FALSE]

raw$is_preview_artifact <- grepl("/preview_png/|\\\\preview_png\\\\", raw$file_path, ignore.case = TRUE) |
  grepl("^preview_", raw$file_name, ignore.case = TRUE)
preview_artifacts <- raw[raw$is_preview_artifact, , drop = FALSE]
raw <- raw[!raw$is_preview_artifact, , drop = FALSE]

raw$module <- mapply(override_module, raw$file_stem, raw$module, raw$file_path, USE.NAMES = FALSE)
raw$meaning_cn <- mapply(infer_meaning, raw$file_stem, raw$module, USE.NAMES = FALSE)

raw$ext_rank <- ifelse(raw$extension == "pdf", 1, ifelse(raw$extension %in% c("png", "jpg", "jpeg"), 2, 3))
raw$path_rank <- ifelse(grepl("publication_panels", raw$file_path, ignore.case = TRUE), 1,
                 ifelse(grepl("PPI_readable", raw$file_path, ignore.case = TRUE), 1,
                 ifelse(grepl("preview_png", raw$file_path, ignore.case = TRUE), 9, 4)))
raw$file_size_num <- suppressWarnings(as.numeric(raw$file_size))
raw$file_size_num[is.na(raw$file_size_num)] <- 0
raw$module_rank <- unname(module_order[raw$module])
raw$module_rank[is.na(raw$module_rank)] <- 999

group_keys <- unique(raw$concept_key)
kept_list <- list()
dropped_list <- list()

for (key in group_keys) {
  group <- raw[raw$concept_key == key, , drop = FALSE]
  group <- group[order(group$ext_rank, group$path_rank, group$module_rank, -group$file_size_num, group$file_path), , drop = FALSE]
  keep <- group[1, , drop = FALSE]
  preview <- group[group$extension %in% c("png", "jpg", "jpeg") &
                     !grepl("/preview_png/|\\\\preview_png\\\\", group$file_path, ignore.case = TRUE) &
                     !grepl("^preview_", group$file_name, ignore.case = TRUE), , drop = FALSE]
  keep$group_file_count <- nrow(group)
  keep$duplicate_group <- nrow(group) > 1
  keep$retention_rule <- if (any(group$extension == "pdf")) "retained original PDF where available; browser preview screenshots excluded" else "no PDF in group; retained original image file"
  keep$preview_path <- if (nrow(preview) > 0) preview$file_path[which.max(preview$file_size_num)] else ""
  keep$preview_url <- if (nzchar(keep$preview_path)) to_url(keep$preview_path) else ""
  keep$retained_url <- to_url(keep$file_path)
  kept_list[[length(kept_list) + 1]] <- keep

  if (nrow(group) > 1) {
    drop <- group[-1, , drop = FALSE]
    drop$retained_file <- keep$file_path
    drop$duplicate_reason <- if (keep$extension == "pdf") {
      "duplicate_or_alternate_format_removed_from_display_pdf_retained"
    } else {
      "duplicate_or_alternate_format_removed_from_display_best_image_retained"
    }
    dropped_list[[length(dropped_list) + 1]] <- drop
  }
}

kept <- do.call(rbind, kept_list)
dropped <- if (length(dropped_list) > 0) do.call(rbind, dropped_list) else raw[0, , drop = FALSE]

if (nrow(excluded) > 0) {
  excluded$retained_file <- ""
  excluded$duplicate_reason <- "excluded_from_display_by_method_boundary"
  dropped <- rbind(dropped[, intersect(names(dropped), names(excluded)), drop = FALSE],
                   excluded[, intersect(names(dropped), names(excluded)), drop = FALSE])
}

if (nrow(text_only_panels) > 0) {
  text_only_panels$retained_file <- ""
  text_only_panels$duplicate_reason <- "text_only_explanatory_panel_removed_from_display"
  dropped <- rbind(dropped[, intersect(names(dropped), names(text_only_panels)), drop = FALSE],
                   text_only_panels[, intersect(names(dropped), names(text_only_panels)), drop = FALSE])
}

if (nrow(composite_figures) > 0) {
  composite_figures$retained_file <- ""
  composite_figures$duplicate_reason <- "composite_multi_panel_figure_removed_individual_panels_retained"
  dropped <- rbind(dropped[, intersect(names(dropped), names(composite_figures)), drop = FALSE],
                   composite_figures[, intersect(names(dropped), names(composite_figures)), drop = FALSE])
}

if (nrow(preview_artifacts) > 0) {
  preview_artifacts$retained_file <- ""
  preview_artifacts$duplicate_reason <- "browser_or_pdf_viewer_preview_screenshot_removed_from_display"
  dropped <- rbind(dropped[, intersect(names(dropped), names(preview_artifacts)), drop = FALSE],
                   preview_artifacts[, intersect(names(dropped), names(preview_artifacts)), drop = FALSE])
}

kept <- kept[order(kept$module_rank, kept$module, kept$concept_key), , drop = FALSE]

safe_write_csv(kept, file.path(index_dir, "all_figures_article_logic_deduplicated_inventory.csv"))
safe_write_csv(dropped, file.path(index_dir, "all_figures_article_logic_duplicates_removed.csv"))
safe_write_csv(kept[, c("module", "file_stem", "file_name", "extension", "meaning_cn", "retention_rule", "file_path", "preview_path"), drop = FALSE],
               file.path(index_dir, "all_figures_article_logic_figure_meanings.csv"))

panel_dirs <- file.path(dirname(index_dir), "publication_panels", paste0("Figure", 1:7))
panel_coverage <- do.call(rbind, lapply(seq_along(panel_dirs), function(i) {
  figure_id <- paste0("Figure", i)
  panel_files <- if (dir.exists(panel_dirs[i])) {
    list.files(panel_dirs[i], pattern = "\\.(pdf|png|jpg|jpeg)$", full.names = TRUE, ignore.case = TRUE)
  } else {
    character(0)
  }
  panel_pdf <- panel_files[grepl("\\.pdf$", panel_files, ignore.case = TRUE)]
  retained_panel_pdf <- kept$file_path[grepl(paste0("/publication_panels/", figure_id, "/"), kept$file_path, ignore.case = TRUE) &
                                      kept$extension == "pdf"]
  composite_removed <- composite_figures$file_name[grepl(paste0("^", figure_id), composite_figures$file_name, ignore.case = TRUE) &
                                                  composite_figures$extension == "pdf"]
  data.frame(
    figure_id = figure_id,
    composite_removed_pdf = paste(composite_removed, collapse = "; "),
    all_panel_pdf_count = length(panel_pdf),
    retained_panel_pdf_count = length(retained_panel_pdf),
    all_panel_pdfs = paste(basename(panel_pdf), collapse = "; "),
    retained_panel_pdfs = paste(basename(retained_panel_pdf), collapse = "; "),
    stringsAsFactors = FALSE
  )
}))
safe_write_csv(panel_coverage, file.path(index_dir, "all_figures_article_logic_composite_panel_coverage.csv"))

extract_panel_label_from_stem <- function(stem) {
  m <- regmatches(stem, regexpr("(?<=_)[A-Z][0-9]?(?=_)", stem, perl = TRUE))
  if (length(m) == 0 || is.na(m) || !nzchar(m)) ""
  else m
}

panel_label_rank <- function(panel) {
  panel <- as.character(panel)
  letter <- substr(panel, 1, 1)
  suffix <- suppressWarnings(as.numeric(sub("^[A-Z]", "", panel)))
  suffix[is.na(suffix)] <- 0
  rank <- match(letter, LETTERS) + suffix / 10
  rank[is.na(rank)] <- 999
  rank
}

panel_title <- function(stem) {
  x <- sub("^Figure[0-9]+_[A-Z][0-9]?_", "", stem)
  x <- gsub("_", " ", x)
  paste0(toupper(substr(x, 1, 1)), substring(x, 2))
}

panel_label <- function(n) {
  if (n <= 26) LETTERS[n] else paste0(LETTERS[((n - 1) %% 26) + 1], floor((n - 1) / 26) + 1)
}

figure_from_module <- function(module) {
  if (grepl("^Figure 1", module)) return("Figure1")
  if (grepl("^Figure 2", module)) return("Figure2")
  if (grepl("^Figure 3", module)) return("Figure3")
  if (grepl("^Figure 4", module)) return("Figure4")
  if (grepl("^Figure 5", module)) return("Figure5")
  if (grepl("^Figure 6", module)) return("Figure6")
  if (grepl("^Figure 7", module)) return("Figure7")
  if (grepl("^Supplementary QC", module)) return("Supplementary_QC")
  NA_character_
}

article_candidates <- kept
article_candidates$figure_id <- vapply(article_candidates$module, figure_from_module, character(1))
article_candidates <- article_candidates[!is.na(article_candidates$figure_id), , drop = FALSE]

unreliable_immune_group_stems <- c(
  "scrna_gse164493_umap_group",
  "scrna_gse233189_umap_group",
  "scrna_immune_validation_cell_proportion_stacked_barplot"
)
unreliable_immune_group <- article_candidates$concept_key %in% unreliable_immune_group_stems
unreliable_immune_group_candidates <- article_candidates[unreliable_immune_group, , drop = FALSE]
if (nrow(unreliable_immune_group_candidates) > 0) {
  unreliable_immune_group_candidates$article_order_exclusion_reason <- paste(
    "Removed from Article Figure Data-Panel Order because GSE233189/GSE164493 immune validation matrices are aggregated",
    "and lack reliable cell barcode-to-sample mapping; group is Unknown and PAH/Control single-cell group comparison is not allowed."
  )
}
article_candidates <- article_candidates[!unreliable_immune_group, , drop = FALSE]

sensitivity_primary <- article_candidates$figure_id %in% c("Figure4", "Figure7")
sensitivity_article_candidates <- article_candidates[sensitivity_primary, , drop = FALSE]
if (nrow(sensitivity_article_candidates) > 0) {
  sensitivity_article_candidates$article_order_exclusion_reason <- paste(
    "Removed from Article Figure Data-Panel Order because Step 6/6.5 strict subcluster robustness found no",
    "robust PAH-enriched/PPNS-high primary downstream subcluster; trajectory and communication are SENSITIVITY_ONLY.",
    "Main line uses bulk-anchored PPNS/candidate target prioritization instead."
  )
}
article_candidates <- article_candidates[!sensitivity_primary, , drop = FALSE]
article_candidates$figure_rank <- match(article_candidates$figure_id, c(paste0("Figure", 1:7), "Supplementary_QC"))
article_candidates$panel_source_rank <- ifelse(grepl("/publication_panels/", article_candidates$file_path, ignore.case = TRUE), 1,
                                        ifelse(grepl("/figures/", article_candidates$file_path, ignore.case = TRUE), 2, 3))
article_candidates$panel_label_from_stem <- vapply(article_candidates$file_stem, extract_panel_label_from_stem, character(1))
article_candidates$panel_letter_rank <- panel_label_rank(article_candidates$panel_label_from_stem)
article_candidates <- article_candidates[order(article_candidates$figure_rank,
                                               article_candidates$module_rank,
                                               article_candidates$panel_source_rank,
                                               article_candidates$panel_letter_rank,
                                               article_candidates$concept_key), , drop = FALSE]

article_panel_order <- do.call(rbind, lapply(split(article_candidates, article_candidates$figure_id), function(df) {
  df <- df[order(df$figure_rank, df$module_rank, df$panel_source_rank, df$panel_letter_rank, df$concept_key), , drop = FALSE]
  panel_labels <- df$panel_label_from_stem
  missing_panel_labels <- !nzchar(panel_labels)
  explicit_ranks <- panel_label_rank(panel_labels[!missing_panel_labels])
  explicit_ranks <- explicit_ranks[!is.na(explicit_ranks) & explicit_ranks < 999]
  next_panel_start <- if (length(explicit_ranks) > 0) ceiling(max(explicit_ranks)) else 0
  panel_labels[missing_panel_labels] <- vapply(seq_len(sum(missing_panel_labels)) + next_panel_start,
                                               panel_label, character(1))
  data.frame(
    figure_id = df$figure_id,
    panel = panel_labels,
    panel_order = seq_len(nrow(df)),
    panel_stem = df$file_stem,
    panel_title = vapply(df$file_stem, panel_title, character(1)),
    display_status = "shown_as_individual_data_panel",
    source_module = df$module,
    pdf_file = df$file_name,
    pdf_path = df$file_path,
    png_path = df$preview_path,
    pdf_url = df$retained_url,
    png_url = df$preview_url,
    meaning_cn = df$meaning_cn,
    stringsAsFactors = FALSE
  )
}))
article_panel_order <- article_panel_order[order(match(article_panel_order$figure_id, c(paste0("Figure", 1:7), "Supplementary_QC")),
                                                 article_panel_order$panel_order), , drop = FALSE]
safe_write_csv(article_panel_order, file.path(index_dir, "all_figures_article_logic_panel_order_table.csv"))
if (nrow(sensitivity_article_candidates) > 0) {
  safe_write_csv(sensitivity_article_candidates[, c("module", "file_stem", "file_name", "file_path", "article_order_exclusion_reason"), drop = FALSE],
                 file.path(index_dir, "all_figures_article_logic_sensitivity_removed_from_article_order.csv"))
} else {
  safe_write_csv(data.frame(module = character(), file_stem = character(), file_name = character(),
                            file_path = character(), article_order_exclusion_reason = character()),
                 file.path(index_dir, "all_figures_article_logic_sensitivity_removed_from_article_order.csv"))
}
if (nrow(unreliable_immune_group_candidates) > 0) {
  safe_write_csv(unreliable_immune_group_candidates[, c("module", "file_stem", "file_name", "file_path", "article_order_exclusion_reason"), drop = FALSE],
                 file.path(index_dir, "all_figures_article_logic_unreliable_immune_group_removed_from_article_order.csv"))
} else {
  safe_write_csv(data.frame(module = character(), file_stem = character(), file_name = character(),
                            file_path = character(), article_order_exclusion_reason = character()),
                 file.path(index_dir, "all_figures_article_logic_unreliable_immune_group_removed_from_article_order.csv"))
}

article_panel_table_rows <- paste(vapply(seq_len(nrow(article_panel_order)), function(i) {
  row <- article_panel_order[i, , drop = FALSE]
  status_label <- if (grepl("^shown_as", row$display_status)) {
    '<span class="status-chip shown">data panel</span>'
  } else {
    '<span class="status-chip hidden">hidden</span>'
  }
  preview_link <- if (nzchar(row$png_url)) {
    paste0(' <a href="', html_escape(row$png_url), '">PNG</a>')
  } else {
    ""
  }
  paste0(
    '<tr>',
    '<td>', html_escape(row$figure_id), '</td>',
    '<td>', html_escape(row$panel), '</td>',
    '<td>', html_escape(row$panel_title), '<br><span class="module-note">', html_escape(row$source_module), '</span></td>',
    '<td><a href="', html_escape(row$pdf_url), '">PDF</a>', preview_link, '</td>',
    '<td>', status_label, '</td>',
    '<td>', html_escape(row$meaning_cn), '</td>',
    '</tr>'
  )
}, character(1)), collapse = "\n")

article_panel_table <- paste0(
  '<section id="article-panel-order" class="panel-order-section">',
  '<h2>Article Figure Data-Panel Order</h2>',
  '<p class="table-note">按文章主线列出需要的数据型小图顺序。这里不限制每个 Figure 只有 6 个 panel；组好的整图、纯文字说明图、截图式预览，以及缺少可靠 barcode-to-sample 映射的 immune validation group/composition 对照图均不列入。</p>',
  '<div class="table-wrap"><table class="panel-table">',
  '<thead><tr><th>Figure</th><th>Panel</th><th>Panel name</th><th>File</th><th>Index status</th><th>Meaning</th></tr></thead>',
  '<tbody>', article_panel_table_rows, '</tbody></table></div></section>'
)

sections <- unique(kept$module)
section_counts <- as.integer(table(factor(kept$module, levels = sections)))
toc <- paste0(c(
  paste0('<a class="toc-link" href="#article-panel-order">Article Figure Data-Panel Order <span>', nrow(article_panel_order), '</span></a>'),
  paste0(
  '<a class="toc-link" href="#', seq_along(sections), '">',
  html_escape(sections), ' <span>', section_counts, '</span></a>')
  ),
  collapse = "\n"
)

section_html <- character()
for (idx in seq_along(sections)) {
  section <- sections[idx]
  df <- kept[kept$module == section, , drop = FALSE]
  cards <- character()
  for (i in seq_len(nrow(df))) {
    row <- df[i, , drop = FALSE]
    has_preview <- nzchar(row$preview_url)
    preview <- if (has_preview) {
      paste0('<a href="', html_escape(row$retained_url), '"><img src="', html_escape(row$preview_url), '" alt="', html_escape(row$file_stem), '"></a>')
    } else {
      paste0('<div class="pdf-placeholder">', toupper(html_escape(row$extension)), '<br><span>click retained file to open</span></div>')
    }
    removed_note <- if (isTRUE(row$duplicate_group)) {
      paste0('<span class="badge">deduplicated: ', row$group_file_count, ' files -> retained ', toupper(row$extension), '</span>')
    } else {
      '<span class="badge quiet">unique</span>'
    }
    extra_link <- if (has_preview && row$extension == "pdf") {
      paste0(' <a href="', html_escape(row$preview_url), '">Preview image</a>')
    } else {
      ""
    }
    cards <- c(cards, paste0(
      '<article class="card">',
      preview,
      '<div class="card-body"><h3>', html_escape(row$file_stem), '</h3>',
      '<p class="meaning">', html_escape(row$meaning_cn), '</p>',
      '<p class="meta">retained: ', html_escape(row$file_name), ' · ', toupper(html_escape(row$extension)), ' · ', round(as.numeric(row$file_size_num) / 1024, 1), ' KB</p>',
      '<p class="links"><a href="', html_escape(row$retained_url), '">Open retained ', toupper(html_escape(row$extension)), '</a>', extra_link, '</p>',
      '<p class="status">', removed_note, '</p>',
      '</div></article>'
    ))
  }
  section_html <- c(section_html, paste0(
    '<section id="', idx, '"><h2>', html_escape(section), '</h2>',
    '<div class="grid">', paste(cards, collapse = "\n"), '</div></section>'
  ))
}

summary <- data.frame(
  source_files_before_boundary_filter = nrow(read_csv_if_exists(inventory_path)),
  files_after_boundary_filter = nrow(raw),
  unique_figures_retained = nrow(kept),
  duplicate_or_excluded_files_removed_from_display = nrow(dropped),
  duplicate_groups = sum(kept$duplicate_group),
  retained_pdf = sum(kept$extension == "pdf"),
  retained_image = sum(kept$extension %in% c("png", "jpg", "jpeg")),
  excluded_method_boundary_files = nrow(excluded),
  excluded_text_only_explanatory_files = nrow(text_only_panels),
  excluded_composite_main_figure_files = nrow(composite_figures),
  excluded_preview_artifact_files = nrow(preview_artifacts),
  html_index = normalizePath(file.path(index_dir, "all_figures_article_logic_index.html"), winslash = "/", mustWork = FALSE),
  deduplicated_html_index = normalizePath(file.path(index_dir, "all_figures_article_logic_deduplicated_index.html"), winslash = "/", mustWork = FALSE),
  meanings_csv = normalizePath(file.path(index_dir, "all_figures_article_logic_figure_meanings.csv"), winslash = "/", mustWork = FALSE),
  composite_panel_coverage_csv = normalizePath(file.path(index_dir, "all_figures_article_logic_composite_panel_coverage.csv"), winslash = "/", mustWork = FALSE),
  article_panel_order_csv = normalizePath(file.path(index_dir, "all_figures_article_logic_panel_order_table.csv"), winslash = "/", mustWork = FALSE),
  sensitivity_removed_from_article_order_csv = normalizePath(file.path(index_dir, "all_figures_article_logic_sensitivity_removed_from_article_order.csv"), winslash = "/", mustWork = FALSE),
  unreliable_immune_group_removed_from_article_order_csv = normalizePath(file.path(index_dir, "all_figures_article_logic_unreliable_immune_group_removed_from_article_order.csv"), winslash = "/", mustWork = FALSE),
  sensitivity_primary_article_order_removed = nrow(sensitivity_article_candidates),
  unreliable_immune_group_article_order_removed = nrow(unreliable_immune_group_candidates),
  stringsAsFactors = FALSE
)
safe_write_csv(summary, file.path(index_dir, "all_figures_article_logic_deduplicated_summary.csv"))

html <- paste0(
'<!doctype html>
<html lang="en">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>PAH project deduplicated figure index with meanings</title>
<style>
body{margin:0;background:#f8fafc;color:#111827;font-family:Arial,Helvetica,sans-serif;}
header{position:sticky;top:0;z-index:2;background:#ffffff;border-bottom:1px solid #e5e7eb;padding:18px 28px;}
h1{font-size:22px;margin:0 0 6px 0;}
.sub{color:#4b5563;font-size:13px;line-height:1.45;}
.layout{display:grid;grid-template-columns:330px 1fr;gap:0;}
nav{position:sticky;top:88px;height:calc(100vh - 88px);overflow:auto;background:#fff;border-right:1px solid #e5e7eb;padding:16px;}
.toc-link{display:flex;justify-content:space-between;gap:12px;padding:9px 10px;margin:2px 0;border-radius:6px;color:#1f2937;text-decoration:none;font-size:13px;}
.toc-link:hover{background:#f1f5f9;}
.toc-link span{color:#64748b;}
main{padding:20px 28px 60px;}
section{margin-bottom:36px;}
h2{font-size:18px;margin:0 0 14px;border-bottom:1px solid #e5e7eb;padding-bottom:8px;}
.grid{display:grid;grid-template-columns:repeat(auto-fill,minmax(330px,1fr));gap:14px;}
.card{background:#fff;border:1px solid #e5e7eb;border-radius:8px;overflow:hidden;box-shadow:0 1px 2px rgba(15,23,42,.04);}
.card img{width:100%;height:230px;object-fit:contain;background:#fff;border-bottom:1px solid #f1f5f9;}
.pdf-placeholder{height:230px;display:flex;align-items:center;justify-content:center;flex-direction:column;background:#eef2f7;color:#334155;font-weight:700;border-bottom:1px solid #e5e7eb;}
.pdf-placeholder span{font-weight:400;font-size:12px;color:#64748b;margin-top:4px;}
.card-body{padding:11px 13px 13px;}
h3{font-size:13px;line-height:1.25;margin:0 0 8px;word-break:break-word;}
.meaning{font-size:12px;line-height:1.45;color:#374151;margin:0 0 9px;}
.meta{font-size:11px;color:#64748b;margin:0 0 8px;word-break:break-word;}
.links{font-size:13px;margin:0 0 8px;}
.links a{color:#0f766e;text-decoration:none;font-weight:700;margin-right:10px;}
.links a:hover{text-decoration:underline;}
.status{margin:0;}
.badge{display:inline-block;background:#ecfdf5;color:#047857;border:1px solid #a7f3d0;border-radius:999px;padding:3px 8px;font-size:11px;}
.badge.quiet{background:#f8fafc;color:#64748b;border-color:#e2e8f0;}
.panel-order-section{background:#fff;border:1px solid #e5e7eb;border-radius:8px;padding:16px;margin-bottom:26px;box-shadow:0 1px 2px rgba(15,23,42,.04);}
.table-note{font-size:13px;color:#4b5563;line-height:1.5;margin:0 0 12px;}
.table-wrap{overflow:auto;border:1px solid #e5e7eb;border-radius:8px;}
.panel-table{width:100%;border-collapse:collapse;font-size:12px;background:#fff;}
.panel-table th{position:sticky;top:0;background:#f8fafc;text-align:left;color:#111827;border-bottom:1px solid #e5e7eb;padding:9px 10px;white-space:nowrap;}
.panel-table td{border-bottom:1px solid #eef2f7;padding:8px 10px;vertical-align:top;line-height:1.4;}
.panel-table td:nth-child(1),.panel-table td:nth-child(2){white-space:nowrap;font-weight:700;color:#334155;}
.panel-table a{color:#0f766e;text-decoration:none;font-weight:700;margin-right:8px;}
.panel-table a:hover{text-decoration:underline;}
.module-note{display:block;color:#64748b;font-size:11px;font-weight:400;margin-top:3px;}
.status-chip{display:inline-block;border-radius:999px;padding:3px 8px;font-size:11px;white-space:nowrap;}
.status-chip.shown{background:#ecfdf5;color:#047857;border:1px solid #a7f3d0;}
.status-chip.hidden{background:#fff7ed;color:#9a3412;border:1px solid #fed7aa;}
@media(max-width:900px){.layout{grid-template-columns:1fr;}nav{position:relative;top:0;height:auto;border-right:0;border-bottom:1px solid #e5e7eb}.card img,.pdf-placeholder{height:180px}}
</style>
</head>
<body>
<header><h1>PAH human perivascular niche: deduplicated figure index with meanings</h1>
<div class="sub">Each card represents one unique figure concept. Duplicate PNG/PDF pairs are collapsed, original PDF is retained whenever available, and only original PNG/JPG files are used as previews. Browser/PDF-viewer screenshot previews, grouped multi-panel composite figures, and text-only explanatory panels are not shown in this index.</div></header>
<div class="layout"><nav>', toc, '</nav><main>', article_panel_table, paste(section_html, collapse = "\n"), '</main></div>
</body></html>')

dedup_html <- file.path(index_dir, "all_figures_article_logic_deduplicated_index.html")
main_html <- file.path(index_dir, "all_figures_article_logic_index.html")
writeLines(html, dedup_html, useBytes = TRUE)
writeLines(html, main_html, useBytes = TRUE)

log_step("Deduplicated figure index generated.")
log_step("Source files before boundary filter: ", summary$source_files_before_boundary_filter)
log_step("Files after boundary filter: ", summary$files_after_boundary_filter)
log_step("Unique figure concepts retained: ", summary$unique_figures_retained)
log_step("Duplicate/excluded files removed from display: ", summary$duplicate_or_excluded_files_removed_from_display)
log_step("PDF retained: ", summary$retained_pdf)
log_step("Image retained: ", summary$retained_image)

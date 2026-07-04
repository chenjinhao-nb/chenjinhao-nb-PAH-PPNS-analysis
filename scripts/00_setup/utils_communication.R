source(file.path("scripts", "00_setup", "utils_io.R"))
source(file.path("scripts", "00_setup", "utils_plot.R"))

comm_path <- function(config, section, key) {
  file.path(project_root(), config$communication[[section]][[key]])
}

load_communication_objects <- function(config) {
  objects <- list()
  for (nm in names(config$communication$input_objects)) {
    path <- file.path(project_root(), config$communication$input_objects[[nm]])
    if (file.exists(path)) objects[[nm]] <- readRDS(path)
  }
  objects
}

select_best_subtype_column <- function(meta, config) {
  hit <- intersect(config$communication$subtype_column_priority, colnames(meta))
  if (length(hit) == 0) return(NULL)
  hit[1]
}

select_best_group_column <- function(meta, config) {
  hit <- intersect(config$communication$group_column_priority, colnames(meta))
  if (length(hit) == 0) stop("No group column found for communication analysis.", call. = FALSE)
  hit[1]
}

standardize_communication_labels <- function(label) {
  label <- as.character(label)
  label[grepl("Activated EC", label, ignore.case = TRUE)] <- "Activated EC"
  label[grepl("EndMT", label, ignore.case = TRUE)] <- "EndMT-like EC"
  label[grepl("Glycolytic EC", label, ignore.case = TRUE)] <- "Glycolytic EC"
  label[grepl("Proliferative SMC", label, ignore.case = TRUE)] <- "Proliferative SMC"
  label[grepl("Synthetic SMC", label, ignore.case = TRUE)] <- "Synthetic SMC"
  label[grepl("ECM-producing SMC", label, ignore.case = TRUE)] <- "ECM-producing SMC"
  label[grepl("ECM-high fibroblast", label, ignore.case = TRUE)] <- "ECM-high fibroblast"
  label[grepl("Inflammatory fibroblast", label, ignore.case = TRUE)] <- "Inflammatory fibroblast"
  label[grepl("Myofibroblast", label, ignore.case = TRUE)] <- "Myofibroblast"
  label[grepl("Classical monocyte", label, ignore.case = TRUE)] <- "Classical monocyte"
  label[grepl("Inflammatory macrophage", label, ignore.case = TRUE)] <- "Inflammatory macrophage"
  label[grepl("SPP1 macrophage", label, ignore.case = TRUE)] <- "SPP1 macrophage"
  label[grepl("MIF macrophage", label, ignore.case = TRUE)] <- "MIF macrophage"
  label[grepl("Remodeling macrophage", label, ignore.case = TRUE)] <- "Remodeling macrophage"
  label[grepl("Antigen-presenting macrophage", label, ignore.case = TRUE)] <- "Antigen-presenting macrophage"
  label[is.na(label) | !nzchar(label)] <- "Unknown"
  label
}

merge_pathological_subtypes_into_main_object <- function(main_obj, sub_objects, config) {
  if (!"communication_label" %in% colnames(main_obj@meta.data)) {
    subtype_col <- select_best_subtype_column(main_obj@meta.data, config)
    if (!is.null(subtype_col)) {
      main_obj$communication_label <- main_obj@meta.data[[subtype_col]]
    } else {
      fallback_col <- intersect(c("major_celltype", "celltype", "cell_type", "annotation", "seurat_clusters"), colnames(main_obj@meta.data))[1]
      if (is.na(fallback_col)) stop("No subtype or major cell type column found for communication_label.", call. = FALSE)
      main_obj$communication_label <- main_obj@meta.data[[fallback_col]]
    }
  }
  mapping_rows <- list()
  for (nm in intersect(c("EC", "SMC", "Fibroblast", "Macrophage"), names(sub_objects))) {
    obj <- sub_objects[[nm]]
    if (!"pathological_subtype" %in% colnames(obj@meta.data)) next
    shared <- intersect(colnames(main_obj), colnames(obj))
    main_obj$communication_label[match(shared, colnames(main_obj))] <- obj$pathological_subtype[match(shared, colnames(obj))]
    mapping_rows[[nm]] <- data.frame(cell_id = shared, source_object = nm, communication_label = obj$pathological_subtype[match(shared, colnames(obj))])
  }
  main_obj$communication_label <- standardize_communication_labels(main_obj$communication_label)
  mapping <- if (length(mapping_rows) == 0) data.frame() else do.call(rbind, mapping_rows)
  list(object = main_obj, mapping = mapping)
}

filter_small_communication_groups <- function(obj, config, log_file) {
  counts <- table(obj$communication_label)
  small <- names(counts)[counts < config$communication$min_cells_per_communication_group]
  if (length(small) > 0) {
    log_message(paste("WARNING: small communication groups collapsed to parent/Other:", paste(small, collapse = "; ")), log_file)
    obj$communication_label[obj$communication_label %in% small] <- ifelse(grepl("EC|Endothelial", obj$communication_label[obj$communication_label %in% small]), "Endothelial cells", "Other")
  }
  obj[, obj$communication_label != "Other"]
}

create_control_and_PAH_objects <- function(obj, config) {
  group_col <- select_best_group_column(obj@meta.data, config)
  obj$communication_group <- ifelse(obj@meta.data[[group_col]] %in% config$communication$control_groups, "Control",
    ifelse(obj@meta.data[[group_col]] %in% config$communication$disease_groups, "PAH", "Other")
  )
  list(
    main = obj[, obj$communication_group %in% c("Control", "PAH")],
    control = obj[, obj$communication_group == "Control"],
    pah = obj[, obj$communication_group == "PAH"]
  )
}

extract_expression_for_communication <- function(obj) {
  Seurat::GetAssayData(obj, slot = "data")
}

summarize_cells_for_communication <- function(obj) {
  meta <- obj@meta.data
  out <- as.data.frame(table(meta$communication_group, meta$communication_label), stringsAsFactors = FALSE)
  names(out) <- c("group", "communication_label", "cell_count")
  out[out$cell_count > 0, , drop = FALSE]
}

save_communication_log <- function(config, file_name, lines) {
  path <- file.path(path_from_config(config, "logs"), file_name)
  ensure_dir(dirname(path))
  writeLines(c(lines, "", capture.output(sessionInfo())), path)
  path
}

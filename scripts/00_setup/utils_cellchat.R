source(file.path("scripts", "00_setup", "utils_io.R"))
source(file.path("scripts", "00_setup", "utils_plot.R"))

prepare_cellchat_object <- function(seurat_obj) {
  if (!requireNamespace("CellChat", quietly = TRUE)) stop("CellChat package is unavailable.", call. = FALSE)
  data.input <- Seurat::GetAssayData(seurat_obj, slot = "data")
  meta <- data.frame(labels = seurat_obj$communication_label, row.names = colnames(seurat_obj))
  cellchat <- CellChat::createCellChat(object = data.input, meta = meta, group.by = "labels")
  cellchat@DB <- CellChat::CellChatDB.human
  cellchat
}

compute_cellchat_network <- function(cellchat) {
  cellchat <- CellChat::subsetData(cellchat)
  cellchat <- CellChat::identifyOverExpressedGenes(cellchat)
  cellchat <- CellChat::identifyOverExpressedInteractions(cellchat)
  cellchat <- CellChat::computeCommunProb(cellchat)
  cellchat <- CellChat::filterCommunication(cellchat, min.cells = 10)
  cellchat <- CellChat::computeCommunProbPathway(cellchat)
  CellChat::aggregateNet(cellchat)
}

run_cellchat_safe <- function(seurat_obj, config, label, log_file) {
  if (!requireNamespace("CellChat", quietly = TRUE)) {
    log_message(paste("WARNING: CellChat unavailable; skipping", label), log_file)
    return(NULL)
  }
  tryCatch({
    obj <- prepare_cellchat_object(seurat_obj)
    compute_cellchat_network(obj)
  }, error = function(e) {
    log_message(paste("WARNING: CellChat failed for", label, e$message), log_file)
    NULL
  })
}

compare_cellchat_objects_safe <- function(control, pah, log_file) {
  if (is.null(control) || is.null(pah)) return(NULL)
  tryCatch(CellChat::mergeCellChat(list(Control = control, PAH = pah), add.names = c("Control", "PAH")), error = function(e) {
    log_message(paste("WARNING: CellChat merge failed:", e$message), log_file)
    NULL
  })
}

extract_cellchat_interactions <- function(cellchat) {
  if (is.null(cellchat)) return(data.frame())
  tryCatch(CellChat::subsetCommunication(cellchat), error = function(e) data.frame())
}

extract_cellchat_pathway_strength <- function(cellchat) {
  if (is.null(cellchat) || is.null(cellchat@netP$pathways)) return(data.frame())
  pathways <- cellchat@netP$pathways
  strength <- vapply(pathways, function(p) sum(cellchat@netP$prob[, , p], na.rm = TRUE), numeric(1))
  data.frame(pathway = pathways, strength = strength, stringsAsFactors = FALSE)
}

plot_cellchat_overall_network <- function(cellchat, path) {
  if (is.null(cellchat)) return(invisible(NULL))
  pdf(path, width = 7, height = 7)
  groupSize <- as.numeric(table(cellchat@idents))
  try(CellChat::netVisual_circle(cellchat@net$count, vertex.weight = groupSize, title.name = "Interaction number"), silent = TRUE)
  dev.off()
}

plot_cellchat_bubble_safe <- function(cellchat, path, sources = NULL, targets = NULL) {
  if (is.null(cellchat)) return(invisible(NULL))
  pdf(path, width = 10, height = 8)
  try(print(CellChat::netVisual_bubble(cellchat, sources.use = sources, targets.use = targets, remove.isolate = TRUE)), silent = TRUE)
  dev.off()
}

plot_cellchat_heatmap_safe <- function(cellchat, path) {
  if (is.null(cellchat)) return(invisible(NULL))
  pdf(path, width = 8, height = 7)
  try(print(CellChat::netVisual_heatmap(cellchat, measure = "weight")), silent = TRUE)
  dev.off()
}

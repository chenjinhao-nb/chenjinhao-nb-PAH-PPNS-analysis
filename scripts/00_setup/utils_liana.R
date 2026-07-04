source(file.path("scripts", "00_setup", "utils_io.R"))

prepare_liana_input <- function(seurat_obj) seurat_obj

run_liana_safe <- function(seurat_obj, label, log_file) {
  if (!requireNamespace("liana", quietly = TRUE)) {
    log_message(paste("WARNING: liana unavailable; skipping", label), log_file)
    return(data.frame())
  }
  tryCatch({
    liana::liana_wrap(seurat_obj, idents_col = "communication_label")
  }, error = function(e) {
    log_message(paste("WARNING: LIANA failed for", label, e$message), log_file)
    data.frame()
  })
}

extract_liana_priority_interactions <- function(df, config) {
  if (nrow(df) == 0) return(df)
  sender_col <- intersect(c("source", "sender", "source_cell"), colnames(df))[1]
  receiver_col <- intersect(c("target", "receiver", "target_cell"), colnames(df))[1]
  if (is.na(sender_col) || is.na(receiver_col)) return(df)
  df[df[[sender_col]] %in% config$communication$priority_senders | df[[receiver_col]] %in% config$communication$priority_receivers, , drop = FALSE]
}

summarize_liana_by_sender_receiver <- function(df) {
  if (nrow(df) == 0) return(data.frame())
  sender_col <- intersect(c("source", "sender", "source_cell"), colnames(df))[1]
  receiver_col <- intersect(c("target", "receiver", "target_cell"), colnames(df))[1]
  aggregate(rep(1, nrow(df)), list(sender = df[[sender_col]], receiver = df[[receiver_col]]), sum)
}

compare_liana_with_cellchat <- function(liana_df, cellchat_df) {
  if (nrow(liana_df) == 0 || nrow(cellchat_df) == 0) return(data.frame())
  l_lig <- intersect(c("ligand", "ligand.complex"), colnames(liana_df))[1]
  l_rec <- intersect(c("receptor", "receptor.complex"), colnames(liana_df))[1]
  c_lig <- intersect(c("ligand", "ligand.symbol"), colnames(cellchat_df))[1]
  c_rec <- intersect(c("receptor", "receptor.symbol"), colnames(cellchat_df))[1]
  if (any(is.na(c(l_lig, l_rec, c_lig, c_rec)))) return(data.frame())
  liana_df$pair_id <- paste(liana_df[[l_lig]], liana_df[[l_rec]], sep = "|")
  cellchat_df$pair_id <- paste(cellchat_df[[c_lig]], cellchat_df[[c_rec]], sep = "|")
  overlap <- intersect(liana_df$pair_id, cellchat_df$pair_id)
  data.frame(pair_id = overlap, supported_by_CellChat = TRUE, supported_by_LIANA = TRUE)
}

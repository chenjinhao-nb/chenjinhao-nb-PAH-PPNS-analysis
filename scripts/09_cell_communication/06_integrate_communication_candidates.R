source(file.path("scripts", "00_setup", "utils_io.R"))
source(file.path("scripts", "00_setup", "utils_plot.R"))
source(file.path("scripts", "00_setup", "utils_communication.R"))

config <- read_config()
require_package("ggplot2")
require_package("pheatmap")
rows <- list()
add_gene <- function(gene, role, source, score) {
  gene <- toupper(trimws(as.character(gene)))
  gene <- gene[nzchar(gene) & !is.na(gene)]
  if (length(gene) == 0) return(NULL)
  data.frame(gene = gene, role = role, evidence_source = source, evidence_score = score, stringsAsFactors = FALSE)
}
read_optional <- function(name) {
  path <- file.path(path_from_config(config, "tables"), name)
  if (file.exists(path)) read_csv_if_exists(path) else data.frame()
}

cc <- read_optional("CellChat_PAH_enhanced_interactions.csv")
if (nrow(cc) > 0) {
  lig <- intersect(c("ligand", "ligand.symbol"), colnames(cc))[1]
  rec <- intersect(c("receptor", "receptor.symbol"), colnames(cc))[1]
  if (!is.na(lig)) rows[[length(rows) + 1]] <- add_gene(cc[[lig]], "ligand", "CellChat_PAH_enhanced", 1)
  if (!is.na(rec)) rows[[length(rows) + 1]] <- add_gene(cc[[rec]], "receptor", "CellChat_PAH_enhanced", 1)
}
cc_pri <- read_optional("CellChat_priority_ligand_receptor_pairs.csv")
if (nrow(cc_pri) > 0) {
  lig <- intersect(c("ligand", "ligand.symbol"), colnames(cc_pri))[1]
  rec <- intersect(c("receptor", "receptor.symbol"), colnames(cc_pri))[1]
  if (!is.na(lig)) rows[[length(rows) + 1]] <- add_gene(cc_pri[[lig]], "ligand", "CellChat_priority_pathway", 1)
  if (!is.na(rec)) rows[[length(rows) + 1]] <- add_gene(cc_pri[[rec]], "receptor", "CellChat_priority_pathway", 1)
}
liana <- read_optional("LIANA_PAH_enhanced_interactions.csv")
if (nrow(liana) > 0) {
  lig <- intersect(c("ligand", "ligand.complex"), colnames(liana))[1]
  rec <- intersect(c("receptor", "receptor.complex"), colnames(liana))[1]
  if (!is.na(lig)) rows[[length(rows) + 1]] <- add_gene(liana[[lig]], "ligand", "LIANA_supported", 1)
  if (!is.na(rec)) rows[[length(rows) + 1]] <- add_gene(liana[[rec]], "receptor", "LIANA_supported", 1)
}
nn <- read_optional("NicheNet_ligand_activity_all_pairs.csv")
if (nrow(nn) > 0) rows[[length(rows) + 1]] <- add_gene(nn$test_ligand, "ligand", "NicheNet_top_ligand", 2)
edges <- read_optional("NicheNet_ligand_receptor_target_edges.csv")
if (nrow(edges) > 0) rows[[length(rows) + 1]] <- add_gene(edges$to, "receptor_or_target", "NicheNet_target_gene", 1)
ppns <- read_optional("PPNS_signature_final.csv")
if (nrow(ppns) > 0) rows[[length(rows) + 1]] <- add_gene(ppns$gene, "PPNS_signature_gene", "Targets_PPNS_signature", 2)

rows <- rows[!vapply(rows, is.null, logical(1))]
evidence <- if (length(rows) == 0) data.frame() else do.call(rbind, rows)
if (is.null(evidence) || nrow(evidence) == 0) evidence <- data.frame(gene = character(), role = character(), evidence_source = character(), evidence_score = numeric())
if (nrow(evidence) == 0) {
  out <- data.frame(gene = character(), evidence_score = numeric(), role = character(), evidence_source = character())
} else {
  summary <- aggregate(evidence_score ~ gene, evidence, sum)
  roles <- aggregate(role ~ gene, evidence, function(x) paste(unique(x), collapse = ";"))
  sources <- aggregate(evidence_source ~ gene, evidence, function(x) paste(unique(x), collapse = ";"))
  out <- merge(merge(summary, roles, by = "gene"), sources, by = "gene")
  out <- out[order(-out$evidence_score, out$gene), ]
}
safe_write_csv(out, file.path(path_from_config(config, "tables"), "communication_candidate_targets.csv"))
safe_write_csv(out[grepl("ligand", out$role, ignore.case = TRUE), ], file.path(path_from_config(config, "tables"), "communication_candidate_ligands.csv"))
safe_write_csv(out[grepl("receptor", out$role, ignore.case = TRUE), ], file.path(path_from_config(config, "tables"), "communication_candidate_receptors.csv"))
safe_write_csv(head(out, 100), file.path(path_from_config(config, "tables"), "communication_candidate_targets_for_followup.csv"))
safe_write_csv(head(out, 100), file.path(path_from_config(config, "tables"), "communication_candidate_targets_for_virtual_KO.csv"))

if (nrow(out) > 0) {
  top <- head(out, 30)
  p <- ggplot2::ggplot(top, ggplot2::aes(reorder(gene, evidence_score), evidence_score)) + ggplot2::geom_col(fill = "#B83232") + ggplot2::coord_flip() + theme_publication() + ggplot2::labs(title = "Communication candidate evidence score", x = "Gene", y = "Score")
  save_ggplot(p, file.path(path_from_config(config, "figures"), "communication_candidate_score_barplot.pdf"), width = 8, height = 6)
  mat <- table(evidence$gene, evidence$evidence_source)
  mat <- mat[rownames(mat) %in% top$gene, , drop = FALSE]
  pheatmap::pheatmap(mat, filename = file.path(path_from_config(config, "figures"), "communication_evidence_heatmap.pdf"), width = 8, height = 8)
}
save_communication_log(config, "communication_candidate_integration_log.txt", c("communication candidate integration", paste("timestamp:", Sys.time()), paste("candidate_genes:", nrow(out))))

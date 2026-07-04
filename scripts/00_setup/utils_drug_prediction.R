source(file.path("scripts", "00_setup", "utils_io.R"))
source(file.path("scripts", "00_setup", "utils_plot.R"))

drug_candidate_table <- function(genes, source = "manual_query") {
  genes <- unique(toupper(trimws(as.character(genes))))
  genes <- genes[!is.na(genes) & nzchar(genes)]
  data.frame(
    gene = genes,
    database = "",
    drug_name = "",
    interaction_type = "",
    evidence_source = source,
    interpretation = "computational drug repurposing hypothesis only",
    notes = "Manual validation against DGIdb, DrugBank, CTD, CMap, or LINCS is required.",
    stringsAsFactors = FALSE
  )
}

plot_drug_target_network <- function(df, path) {
  if (nrow(df) == 0 || !"drug_name" %in% names(df) || !any(nzchar(df$drug_name))) return(invisible(NULL))
  require_package("igraph")
  require_package("ggraph")
  edges <- df[nzchar(df$drug_name), c("drug_name", "gene"), drop = FALSE]
  names(edges) <- c("from", "to")
  graph <- igraph::graph_from_data_frame(edges, directed = FALSE)
  p <- ggraph::ggraph(graph, layout = "fr") + ggraph::geom_edge_link(alpha = 0.35) +
    ggraph::geom_node_point(size = 2, color = "#B83232") +
    ggraph::geom_node_text(ggplot2::aes(label = name), repel = TRUE, size = 2.5) + ggplot2::theme_void()
  save_ggplot(p, path, width = 8, height = 7)
}

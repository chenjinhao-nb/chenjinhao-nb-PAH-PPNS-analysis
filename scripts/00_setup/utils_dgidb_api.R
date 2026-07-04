source(file.path("scripts", "00_setup", "utils_io.R"))

dgidb_empty_result <- function(genes, status = "api_failed_manual_query_required") {
  genes <- unique(toupper(trimws(as.character(genes))))
  genes <- genes[!is.na(genes) & nzchar(genes)]
  data.frame(
    gene = genes,
    drug_name = "",
    interaction_type = "",
    interaction_score = NA_real_,
    source_database = "",
    pmids = "",
    query_status = status,
    stringsAsFactors = FALSE
  )
}

flatten_dgidb_field <- function(x, fields) {
  if (is.null(x)) return("")
  if (is.atomic(x)) return(paste(unique(as.character(x)), collapse = ";"))
  values <- character()
  if (is.list(x)) {
    for (item in x) {
      if (is.atomic(item)) {
        values <- c(values, as.character(item))
      } else if (is.list(item)) {
        for (field in fields) {
          if (!is.null(item[[field]])) values <- c(values, as.character(item[[field]]))
        }
      }
    }
  }
  paste(unique(values[nzchar(values)]), collapse = ";")
}

normalize_dgidb_interactions <- function(parsed, genes) {
  nodes <- list()
  if (!is.null(parsed$data$interactions$nodes)) {
    nodes <- parsed$data$interactions$nodes
  } else if (!is.null(parsed$data$interactions)) {
    nodes <- parsed$data$interactions
  }

  if (length(nodes) == 0) {
    return(dgidb_empty_result(genes, "api_no_interactions_or_schema_changed"))
  }

  rows <- lapply(nodes, function(node) {
    gene <- ""
    if (!is.null(node$gene$name)) gene <- node$gene$name
    if (!nzchar(gene) && !is.null(node$geneName)) gene <- node$geneName
    if (!nzchar(gene) && !is.null(node$gene$nameWithSpecies)) gene <- node$gene$nameWithSpecies

    drug <- ""
    if (!is.null(node$drug$name)) drug <- node$drug$name
    if (!nzchar(drug) && !is.null(node$drugName)) drug <- node$drugName

    data.frame(
      gene = toupper(gene),
      drug_name = drug,
      interaction_type = flatten_dgidb_field(node$interactionTypes, c("type", "name")),
      interaction_score = suppressWarnings(as.numeric(ifelse(!is.null(node$interactionScore), node$interactionScore,
                                                             ifelse(is.null(node$score), NA, node$score)))),
      source_database = flatten_dgidb_field(node$sources, c("sourceDbName", "name")),
      pmids = flatten_dgidb_field(node$publications, c("pmid", "id")),
      query_status = "api_success",
      stringsAsFactors = FALSE
    )
  })
  out <- do.call(rbind, rows)
  out <- out[nzchar(out$gene) | nzchar(out$drug_name), , drop = FALSE]
  if (nrow(out) == 0) dgidb_empty_result(genes, "api_no_interactions_or_schema_changed") else out
}

query_dgidb_api_safe <- function(genes, timeout_sec = 60) {
  genes <- unique(toupper(trimws(as.character(genes))))
  genes <- genes[!is.na(genes) & nzchar(genes)]
  if (length(genes) == 0) {
    return(dgidb_empty_result(character(0), "no_genes_to_query"))
  }

  has_httr <- requireNamespace("httr", quietly = TRUE)
  has_httr2 <- requireNamespace("httr2", quietly = TRUE)
  has_jsonlite <- requireNamespace("jsonlite", quietly = TRUE)
  if (!(has_httr || has_httr2) || !has_jsonlite) {
    warning("DGIdb API client unavailable: install httr or httr2 plus jsonlite.")
    return(dgidb_empty_result(genes, "api_client_unavailable_manual_query_required"))
  }

  config <- tryCatch(read_config(), error = function(e) list())
  endpoint <- "https://dgidb.org/api/graphql"
  if (!is.null(config$drug_prediction$DGIdb_endpoint)) endpoint <- config$drug_prediction$DGIdb_endpoint

  query <- paste(
    "query($genes: [String!]) {",
    "  interactions(geneNames: $genes, first: 1000) {",
    "    nodes {",
    "      gene { name }",
    "      drug { name }",
    "      interactionTypes { type }",
    "      interactionScore",
    "      evidenceScore",
    "      sources { sourceDbName }",
    "      publications { pmid }",
    "    }",
    "  }",
    "}"
  )
  payload <- list(query = query, variables = list(genes = genes))

  parsed <- tryCatch({
    if (has_httr2) {
      response <- httr2::request(endpoint) |>
        httr2::req_headers(`Content-Type` = "application/json") |>
        httr2::req_body_json(payload) |>
        httr2::req_timeout(timeout_sec) |>
        httr2::req_perform()
      txt <- httr2::resp_body_string(response)
      jsonlite::fromJSON(txt, simplifyVector = FALSE)
    } else {
      response <- httr::POST(endpoint, body = payload, encode = "json", httr::timeout(timeout_sec))
      if (httr::http_error(response)) stop("DGIdb API HTTP status: ", httr::status_code(response), call. = FALSE)
      txt <- httr::content(response, as = "text", encoding = "UTF-8")
      jsonlite::fromJSON(txt, simplifyVector = FALSE)
    }
  }, error = function(e) {
    warning("DGIdb API query failed; manual query template required: ", conditionMessage(e))
    NULL
  })

  if (is.null(parsed) || !is.null(parsed$errors)) {
    if (!is.null(parsed$errors)) warning("DGIdb API returned GraphQL errors; manual query template required.")
    return(dgidb_empty_result(genes, "api_failed_manual_query_required"))
  }
  normalize_dgidb_interactions(parsed, genes)
}

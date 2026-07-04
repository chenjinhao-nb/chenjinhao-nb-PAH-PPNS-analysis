`%||%` <- function(x, y) if (is.null(x)) y else x
source(file.path("scripts", "00_setup", "utils_io.R"))

to_text <- function(x) {
  if (is.null(x) || length(x) == 0) {
    return("")
  }
  paste(unique(as.character(x)), collapse = " | ")
}

contains_any <- function(text, terms) {
  text <- tolower(to_text(text))
  terms <- tolower(unlist(terms))
  any(vapply(terms, function(term) {
    escaped <- gsub("([][{}()+*^$.|?\\\\])", "\\\\\\1", term)
    pattern <- if (grepl("^[a-z0-9-]{1,4}$", term)) {
      paste0("\\b", escaped, "\\b")
    } else {
      escaped
    }
    grepl(pattern, text, perl = TRUE)
  }, logical(1)))
}

extract_gsm_field <- function(gsm, fields) {
  out <- character(0)
  for (field in fields) {
    value <- tryCatch(Biobase::pData(gsm)[[field]], error = function(e) NULL)
    if (!is.null(value)) out <- c(out, as.character(value))
  }
  out
}

metadata_text_from_gsm <- function(gsm) {
  meta <- Biobase::pData(gsm)
  chars <- meta[, vapply(meta, function(col) is.character(col) || is.factor(col), logical(1)), drop = FALSE]
  paste(unlist(chars), collapse = " | ")
}

classify_sample_group <- function(text, config) {
  text_lower <- tolower(to_text(text))
  disease_hit <- contains_any(text_lower, config$metadata_rules$disease_terms)
  control_hit <- contains_any(text_lower, config$metadata_rules$control_terms)

  if (disease_hit && !control_hit) return("PAH")
  if (control_hit && !disease_hit) return("Control")
  if (disease_hit && control_hit) return("ambiguous")
  "Other"
}

validate_sample_metadata <- function(text, organism, config) {
  organism_text <- to_text(organism)
  text_all <- paste(organism_text, to_text(text), sep = " | ")
  organism_pass <- contains_any(organism_text, config$metadata_rules$allowed_organisms)
  source_pass <- contains_any(text_all, config$metadata_rules$preferred_sources)
  group <- classify_sample_group(text_all, config)

  data.frame(
    organism = organism_text,
    metadata_text = to_text(text),
    disease_control_class = group,
    human_only_pass = organism_pass,
    lung_or_pulmonary_vascular_source = source_pass,
    stringsAsFactors = FALSE
  )
}

validate_dataset_inventory_row <- function(row, config) {
  text <- paste(row, collapse = " | ")
  human <- contains_any(row$organism, config$metadata_rules$allowed_organisms)
  source <- contains_any(text, config$metadata_rules$preferred_sources)
  disease <- contains_any(text, config$metadata_rules$disease_terms)
  control <- contains_any(text, config$metadata_rules$control_terms)
  recommended <- if (!human) {
    "exclude"
  } else if (isTRUE(row$data_type == "single_cell")) {
    "single_cell_discovery"
  } else if (disease && control) {
    "bulk_discovery"
  } else {
    "exclude"
  }

  exclusion <- ""
  if (!human) exclusion <- "organism is not confirmed Homo sapiens"
  if (human && !source) exclusion <- "sample source is not clearly lung or pulmonary vascular"
  if (human && source && !(disease && control)) exclusion <- "disease/control groups are not both clear"

  row$human_only_pass <- human
  row$lung_or_pulmonary_vascular_source <- source
  row$recommended_usage <- recommended
  row$exclusion_reason <- exclusion
  row
}

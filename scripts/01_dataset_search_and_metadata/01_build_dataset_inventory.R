source(file.path("scripts", "00_setup", "utils_io.R"))
source(file.path("scripts", "00_setup", "utils_metadata_check.R"))

config <- read_config()
ensure_config_dirs(config)
set.seed(config$project$seed)

log_file <- file.path(path_from_config(config, "logs"), "01_build_dataset_inventory.log")
bulk_log <- file.path(path_from_config(config, "logs"), "bulk_dataset_expansion_log.txt")
scrna_log <- file.path(path_from_config(config, "logs"), "scRNA_dataset_expansion_log.txt")
seed_path <- file.path(project_root(), "config", "dataset_seed_list.csv")
seed <- read_csv_if_exists(seed_path)

require_package("GEOquery", bioc = TRUE)
require_package("Biobase", bioc = TRUE)
require_package("openxlsx")
options(timeout = max(getOption("timeout"), 600))

log_message("Dataset inventory expansion started.", log_file)
log_message(paste("Seed datasets:", nrow(seed)), bulk_log)
log_message(paste("Seed datasets:", nrow(seed)), scrna_log)

clean_text <- function(x) paste(unique(trimws(as.character(x[!is.na(x)]))), collapse = " | ")

normalise_group <- function(text, dataset_id = "") {
  x <- tolower(clean_text(text))
  if (dataset_id == "GSE144932") {
    if (grepl("\\bdonor\\b", x)) return("Control")
    if (grepl("\\bipah\\b|\\bpah\\b", x)) return("IPAH")
  }
  if (grepl("\\bipah\\b|idiopathic pulmonary arterial hypertension", x)) return("IPAH")
  if (grepl("\\bpah\\b|pulmonary arterial hypertension", x)) return("PAH")
  if (grepl("ph-lhd|ph-pf|phpf|pulmonary hypertension due to left heart disease|\\bph\\b|pulmonary hypertension", x)) return("PH")
  if (grepl("\\bdonor\\b|\\bcontrol\\b|\\bhealthy\\b|\\bnormal\\b|non[- ]?ph|non[- ]?pah", x)) return("Control")
  if (grepl("\\bph\\b|pulmonary hypertension", x)) return("PH")
  "Other"
}

source_tier <- function(text) {
  x <- tolower(clean_text(text))
  if (grepl("pbmc|peripheral blood|monocyte|dendritic", x)) return("peripheral_immune")
  if (grepl("adventitial fibroblast|fibroblast", x) && grepl("pulmonary|artery|vascular", x)) return("pulmonary_vascular_celltype_specific")
  if (grepl("pulmonary artery|pulmonary trunk|vascular", x)) return("pulmonary_vascular")
  if (grepl("lung|explant", x)) return("lung_tissue")
  "unclear"
}

organism_status_from_samples <- function(sample_orgs, declared_organism) {
  text <- tolower(clean_text(c(sample_orgs, declared_organism)))
  has_human <- grepl("homo sapiens|human", text)
  has_mouse <- grepl("mus musculus|mouse", text)
  if (has_human && has_mouse) return("mixed_human_mouse")
  if (has_human) return("human_only")
  if (has_mouse) return("non_human_mouse")
  "not_confirmed"
}

empty_inventory_row <- function(seed_row, status = "not_queried", exclude_reason = "") {
  data.frame(
    dataset_id = seed_row$dataset_id,
    data_type = seed_row$expected_data_type,
    platform = "",
    organism = seed_row$declared_organism %||% "",
    organism_status = status,
    sample_source = seed_row$declared_sample_source %||% "",
    sample_source_tier = source_tier(seed_row$declared_sample_source %||% ""),
    disease_label_raw = seed_row$declared_disease %||% "",
    disease_group_available = FALSE,
    control_group_available = FALSE,
    PAH_n = 0,
    PH_n = 0,
    IPAH_n = 0,
    Control_n = 0,
    total_samples = 0,
    cell_count_if_available = NA_real_,
    usage_level = seed_row$usage_level %||% "",
    recommended_usage = "not_usable_until_metadata_resolved",
    primary_or_validation = "manual_review",
    manual_review_required = TRUE,
    mixed_organism_warning = grepl("mixed", seed_row$declared_organism %||% "", ignore.case = TRUE),
    human_only_pass = FALSE,
    group_mapping_source = "seed_only",
    exclude_reason = exclude_reason,
    exclusion_reason = exclude_reason,
    notes = seed_row$initial_note %||% "",
    stringsAsFactors = FALSE
  )
}

combine_geo_metadata <- function(gse) {
  if (is.data.frame(gse)) return(gse)
  esets <- if (is.list(gse)) gse else list(gse)
  rows <- lapply(esets, function(eset) {
    pd <- Biobase::pData(eset)
    pd$platform_id_combined <- clean_text(pd$platform_id %||% "")
    pd
  })
  all_cols <- unique(unlist(lapply(rows, names)))
  rows <- lapply(rows, function(pd) {
    missing <- setdiff(all_cols, names(pd))
    for (col in missing) pd[[col]] <- NA
    pd[, all_cols, drop = FALSE]
  })
  do.call(rbind, rows)
}

geo_metadata_for_seed <- function(seed_row) {
  dataset_id <- seed_row$dataset_id
  direct_first_ids <- c("GSE117261", "GSE113439", "GSE15197")
  if (dataset_id %in% direct_first_ids) {
    direct <- geo_metadata_from_series_matrix(dataset_id)
    if (!is.null(direct)) return(direct)
    log_message(paste("Direct fallback was unavailable for", dataset_id, "; trying GEOquery."), log_file)
  }
  log_message(paste("Querying GEO metadata for", dataset_id), log_file)
  gse <- tryCatch(
    GEOquery::getGEO(dataset_id, GSEMatrix = TRUE, getGPL = FALSE),
    error = function(e) {
      log_message(paste("GEO query failed for", dataset_id, ":", e$message), log_file)
      NULL
    }
  )
  if (!is.null(gse)) return(gse)
  geo_metadata_from_series_matrix(dataset_id)
}

geo_series_matrix_url <- function(dataset_id) {
  numeric_id <- sub("^GSE", "", dataset_id)
  series_prefix <- paste0("GSE", substr(numeric_id, 1, max(1, nchar(numeric_id) - 3)), "nnn")
  paste0(
    "https://ftp.ncbi.nlm.nih.gov/geo/series/",
    series_prefix,
    "/",
    dataset_id,
    "/matrix/",
    dataset_id,
    "_series_matrix.txt.gz"
  )
}

parse_series_matrix_metadata <- function(matrix_path) {
  lines <- readLines(gzfile(matrix_path), warn = FALSE)
  sample_lines <- lines[grepl("^!Sample_", lines)]
  if (length(sample_lines) == 0) stop("No !Sample_ metadata lines found in series matrix.", call. = FALSE)
  entries <- lapply(sample_lines, function(line) {
    parts <- strsplit(line, "\t", fixed = TRUE)[[1]]
    key <- sub("^!Sample_", "", parts[1])
    key <- gsub("[^A-Za-z0-9_]+", "_", key)
    values <- parts[-1]
    values <- gsub('^"|"$', "", values)
    list(key = key, values = values)
  })
  max_n <- max(vapply(entries, function(entry) length(entry$values), integer(1)))
  metadata <- data.frame(row_index = seq_len(max_n), stringsAsFactors = FALSE)
  for (entry in entries) {
    values <- entry$values
    if (length(values) < max_n) values <- c(values, rep(NA_character_, max_n - length(values)))
    col <- entry$key
    if (col %in% names(metadata)) {
      suffix <- 1
      while (paste0(col, ".", suffix) %in% names(metadata)) suffix <- suffix + 1
      col <- paste0(col, ".", suffix)
    }
    metadata[[col]] <- values
  }
  metadata$row_index <- NULL
  if ("geo_accession" %in% names(metadata)) {
    rownames(metadata) <- make.unique(metadata$geo_accession)
  } else {
    rownames(metadata) <- paste0("sample_", seq_len(nrow(metadata)))
  }
  rename_map <- c(
    title = "title",
    source_name_ch1 = "source_name_ch1",
    organism_ch1 = "organism_ch1",
    platform_id = "platform_id"
  )
  for (target in names(rename_map)) {
    source <- rename_map[[target]]
    if (!(target %in% names(metadata)) && source %in% names(metadata)) metadata[[target]] <- metadata[[source]]
  }
  metadata
}

geo_metadata_from_series_matrix <- function(dataset_id) {
  url <- geo_series_matrix_url(dataset_id)
  out_dir <- file.path(path_from_config(config, "objects"), "geo_series_matrix")
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  out_file <- file.path(out_dir, paste0(dataset_id, "_series_matrix.txt.gz"))
  log_message(paste("Trying direct GEO series matrix fallback for", dataset_id), log_file)

  methods <- if (.Platform$OS.type == "windows") c("wininet", "libcurl", "auto") else c("libcurl", "auto")
  downloaded <- file.exists(out_file) && file.info(out_file)$size > 0
  if (!downloaded) {
    for (method in methods) {
      result <- tryCatch(
        {
          utils::download.file(url, out_file, mode = "wb", method = method, quiet = TRUE)
          file.exists(out_file) && file.info(out_file)$size > 0
        },
        error = function(e) {
          log_message(paste("Direct download failed for", dataset_id, "with method", method, ":", e$message), log_file)
          FALSE
        }
      )
      if (isTRUE(result)) {
        log_message(paste("Direct download succeeded for", dataset_id, "with method", method), log_file)
        downloaded <- TRUE
        break
      }
    }
  }
  if (!downloaded) return(NULL)

  tryCatch(
    {
      pd <- parse_series_matrix_metadata(out_file)
      pd$platform_id_combined <- clean_text(pd$platform_id %||% "")
      log_message(paste("Parsed direct series matrix metadata for", dataset_id, "samples:", nrow(pd)), log_file)
      pd
    },
    error = function(e) {
      log_message(paste("Direct series matrix parsing failed for", dataset_id, ":", e$message), log_file)
      NULL
    }
  )
}

build_sample_table <- function(dataset_id, pd) {
  char_cols <- names(pd)[vapply(pd, function(col) is.character(col) || is.factor(col), logical(1))]
  metadata_text <- apply(pd[, char_cols, drop = FALSE], 1, paste, collapse = " | ")
  grouping_cols <- grep(
    "^(title|source_name|organism|characteristics)|disease state|sample group|genotype|cell type|tissue",
    names(pd),
    ignore.case = TRUE,
    value = TRUE
  )
  grouping_cols <- intersect(grouping_cols, char_cols)
  grouping_text <- if (length(grouping_cols) > 0) {
    apply(pd[, grouping_cols, drop = FALSE], 1, paste, collapse = " | ")
  } else {
    as.character(pd$title %||% rownames(pd))
  }
  organism_cols <- grep("organism|species", names(pd), ignore.case = TRUE, value = TRUE)
  sample_org <- if (length(organism_cols) > 0) apply(pd[, organism_cols, drop = FALSE], 1, clean_text) else rep("", nrow(pd))
  has_sample_org <- nzchar(sample_org)
  human_sample <- ifelse(
    has_sample_org,
    grepl("homo sapiens|human", sample_org, ignore.case = TRUE),
    grepl("homo sapiens|human", metadata_text, ignore.case = TRUE)
  )
  data.frame(
    dataset_id = dataset_id,
    sample_id = rownames(pd),
    title = as.character(pd$title %||% ""),
    organism = sample_org,
    metadata_text = metadata_text,
    grouping_text = grouping_text,
    group = vapply(grouping_text, normalise_group, character(1), dataset_id = dataset_id),
    human_sample = human_sample,
    stringsAsFactors = FALSE
  )
}

usage_from_row <- function(seed_row, sample_tier, group_clear, human_pass, manual_review, mixed_without_filtering) {
  usage <- seed_row$usage_level
  if (usage == "single_cell_vascular_validation_parent_series") return("parent_series_not_directly_usable")
  if (grepl("candidate_to_verify|after_verification", usage)) return("not_usable_until_data_type_resolved")
  if (manual_review || mixed_without_filtering || !human_pass || !group_clear) return("not_usable_until_metadata_resolved")
  if (usage == "bulk_discovery_priority") return("bulk_discovery_priority")
  if (usage %in% c("bulk_validation_or_discovery_candidate", "bulk_validation_candidate")) return("bulk_validation_candidate")
  if (usage == "bulk_discovery_candidate_celltype_specific") return("bulk_celltype_specific_validation")
  if (usage == "bulk_validation_PH_LHD_only") return("bulk_PH_sensitivity_validation")
  if (usage == "single_cell_primary_atlas") return("single_cell_primary_atlas")
  if (usage == "single_cell_vascular_validation") return("single_cell_vascular_validation")
  if (usage == "single_cell_vascular_sensitivity_validation") return("single_cell_vascular_sensitivity_validation")
  if (usage == "single_cell_immune_validation") return("single_cell_immune_validation")
  "not_usable_until_metadata_resolved"
}

primary_or_validation <- function(recommended_usage) {
  if (recommended_usage == "bulk_discovery_priority") return("primary_discovery")
  if (recommended_usage == "single_cell_primary_atlas") return("primary_atlas")
  if (grepl("validation|sensitivity", recommended_usage)) return("validation")
  if (grepl("parent|resolved", recommended_usage)) return("manual_review")
  "manual_review"
}

inventory_row_from_geo <- function(seed_row, gse) {
  pd <- combine_geo_metadata(gse)
  sample_table <- build_sample_table(seed_row$dataset_id, pd)
  organism_status <- organism_status_from_samples(sample_table$organism, seed_row$declared_organism)
  sample_level_organism_available <- any(nzchar(sample_table$organism))
  mixed_warning <- organism_status == "mixed_human_mouse" || grepl("mixed", seed_row$declared_organism, ignore.case = TRUE)
  mixed_without_filtering <- mixed_warning && !sample_level_organism_available
  keep_samples <- if (mixed_warning) sample_table$human_sample else rep(TRUE, nrow(sample_table))
  kept <- sample_table[keep_samples, , drop = FALSE]
  if (nrow(kept) == 0 && !mixed_warning) kept <- sample_table

  counts <- table(factor(kept$group, levels = c("PAH", "IPAH", "PH", "Control", "Other")))
  PAH_n <- as.integer(counts["PAH"] + counts["IPAH"])
  IPAH_n <- as.integer(counts["IPAH"])
  PH_n <- as.integer(counts["PH"])
  Control_n <- as.integer(counts["Control"])
  group_clear <- (PAH_n + PH_n) > 0 && Control_n > 0
  sample_source_text <- clean_text(c(seed_row$declared_sample_source, kept$metadata_text[seq_len(min(5, nrow(kept)))]))
  tier <- source_tier(sample_source_text)
  human_pass <- organism_status %in% c("human_only", "mixed_human_mouse") && !mixed_without_filtering
  manual_review <- FALSE
  if (seed_row$dataset_id == "GSE254617") manual_review <- TRUE
  if (seed_row$usage_level == "single_cell_vascular_validation_parent_series") manual_review <- TRUE
  if (!group_clear) manual_review <- TRUE
  if (!human_pass) manual_review <- TRUE

  recommended <- usage_from_row(seed_row, tier, group_clear, human_pass, manual_review, mixed_without_filtering)
  exclude_reason <- ""
  if (!human_pass) exclude_reason <- "human-only sample filtering could not be confirmed"
  if (mixed_without_filtering) exclude_reason <- "mixed organism series without sample-level organism labels"
  if (human_pass && !group_clear) exclude_reason <- "PAH/PH and control groups are not both clear from metadata"
  if (seed_row$dataset_id == "GSE254617") exclude_reason <- "data type and PAH subtype require manual file-level verification"
  if (seed_row$usage_level == "single_cell_vascular_validation_parent_series") exclude_reason <- "parent superseries; use human-only subseries rather than direct merge"

  data.frame(
    dataset_id = seed_row$dataset_id,
    data_type = seed_row$expected_data_type,
    platform = clean_text(pd$platform_id %||% pd$platform_id_combined %||% ""),
    organism = clean_text(unique(c(sample_table$organism, seed_row$declared_organism))),
    organism_status = organism_status,
    sample_source = sample_source_text,
    sample_source_tier = tier,
    disease_label_raw = clean_text(c(seed_row$declared_disease, kept$group)),
    disease_group_available = (PAH_n + PH_n) > 0,
    control_group_available = Control_n > 0,
    PAH_n = PAH_n,
    PH_n = PH_n,
    IPAH_n = IPAH_n,
    Control_n = Control_n,
    total_samples = nrow(kept),
    cell_count_if_available = NA_real_,
    usage_level = seed_row$usage_level,
    recommended_usage = recommended,
    primary_or_validation = primary_or_validation(recommended),
    manual_review_required = manual_review,
    mixed_organism_warning = mixed_warning,
    human_only_pass = human_pass,
    group_mapping_source = ifelse(seed_row$dataset_id == "GSE144932", "manual_Donor_IPAH_mapping", "metadata_keyword_mapping"),
    exclude_reason = exclude_reason,
    exclusion_reason = exclude_reason,
    notes = seed_row$initial_note,
    stringsAsFactors = FALSE
  )
}

excluded_samples <- list()
rows <- lapply(seq_len(nrow(seed)), function(i) {
  seed_row <- seed[i, , drop = FALSE]
  gse <- geo_metadata_for_seed(seed_row)
  if (is.null(gse)) {
    row <- empty_inventory_row(seed_row, "query_failed_manual_review", "GEO metadata query failed; manual metadata mapping required")
    if (grepl("^bulk", seed_row$expected_data_type)) {
      log_message(paste(seed_row$dataset_id, "metadata query failed; retained for manual bulk review."), bulk_log)
    } else {
      log_message(paste(seed_row$dataset_id, "metadata query failed; retained for manual scRNA review."), scrna_log)
    }
    return(row)
  }

  pd <- combine_geo_metadata(gse)
  sample_table <- build_sample_table(seed_row$dataset_id, pd)
  organism_status <- organism_status_from_samples(sample_table$organism, seed_row$declared_organism)
  if (organism_status == "mixed_human_mouse" || grepl("mixed", seed_row$declared_organism, ignore.case = TRUE)) {
    excluded <- sample_table[!sample_table$human_sample, c("dataset_id", "sample_id", "title", "organism"), drop = FALSE]
    if (nrow(excluded) > 0) {
      excluded$exclusion_reason <- "non-human sample excluded from human-only workflow"
      excluded_samples[[length(excluded_samples) + 1]] <<- excluded
    }
  }
  inventory_row_from_geo(seed_row, gse)
})

inventory <- do.call(rbind, rows)
out_csv <- file.path(path_from_config(config, "tables"), "dataset_inventory.csv")
out_xlsx <- file.path(path_from_config(config, "tables"), "dataset_inventory.xlsx")
safe_write_csv(inventory, out_csv)
openxlsx::write.xlsx(inventory, out_xlsx, overwrite = TRUE)

excluded_sample_df <- if (length(excluded_samples) == 0) {
  data.frame(dataset_id = character(), sample_id = character(), title = character(), organism = character(), exclusion_reason = character())
} else {
  do.call(rbind, excluded_samples)
}
safe_write_csv(excluded_sample_df, file.path(path_from_config(config, "tables"), "excluded_sample_list.csv"))

log_message(paste("Saved dataset inventory:", out_xlsx), log_file)
log_message(paste("Bulk candidates:", paste(inventory$dataset_id[grepl("^bulk", inventory$data_type)], collapse = ", ")), bulk_log)
log_message(paste("scRNA candidates:", paste(inventory$dataset_id[grepl("scRNA|single", inventory$data_type, ignore.case = TRUE)], collapse = ", ")), scrna_log)
save_session_info(config, "01_build_dataset_inventory")

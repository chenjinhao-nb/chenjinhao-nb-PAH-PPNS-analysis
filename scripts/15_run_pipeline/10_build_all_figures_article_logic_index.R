source(file.path("scripts", "00_setup", "utils_io.R"))

config <- read_config()
figures_dir <- path_from_config(config, "figures")
logs_dir <- path_from_config(config, "logs")
results_dir <- normalizePath(file.path(figures_dir, ".."), winslash = "/", mustWork = FALSE)
ensure_dir(logs_dir)

index_dir <- file.path(results_dir, "figure_indexes")
ensure_dir(index_dir)

log_file <- file.path(logs_dir, "all_figures_article_logic_index_log.txt")
if (file.exists(log_file)) file.remove(log_file)
log_step <- function(...) log_message(paste(..., collapse = ""), log_file)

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

classify_module <- function(name, full_path) {
  path <- gsub("\\\\", "/", full_path)
  lname <- tolower(name)
  lpath <- tolower(path)
  if (grepl("legacy_unpublished_output|internal_resource_fix|proxy_output", lpath)) return(NA_character_)
  if (grepl("publication_panels/figure1|figure1_", lpath)) return("Figure 1 | Dataset and evidence overview panels")
  if (grepl("publication_panels/figure2|figure2_", lpath)) return("Figure 2 | Bulk DEG, enrichment, WGCNA and PPNS panels")
  if (grepl("publication_panels/figure3|figure3_", lpath)) return("Figure 3 | scRNA PPNS cell-source panels")
  if (grepl("publication_panels/figure4|figure4_", lpath)) return("Figure 4 | Subcluster robustness panels")
  if (grepl("publication_panels/figure5|figure5_", lpath)) return("Figure 5 | PPI and target prioritization panels")
  if (grepl("publication_panels/figure6|figure6_", lpath)) return("Figure 6 | Virtual perturbation and strict virtual KO panels")
  if (grepl("publication_panels/figure7|figure7_", lpath)) return("Figure 7 | Trajectory and communication panels")
  if (grepl("publication_panels/supplementary", lpath)) return("Supplementary | Interpretation boundary panels")
  if (grepl("publication_figures", lpath)) return("Publication composite figures | Reference only")
  if (grepl("gse113439|gse15197|gse53408|density_plot|expression_boxplot|pca_by_group|scRNA_QC", name)) return("Supplementary QC | Bulk and scRNA quality-control figures")
  if (grepl("gse117261.*(volcano|deg_heatmap|go_bp|kegg|reactome|hallmark|gsva|wgcna)", lname)) return("Figure 2 | Bulk DEG, enrichment and WGCNA original outputs")
  if (grepl("ppns_", lname)) return("Figure 2 | PPNS construction and validation original outputs")
  if (grepl("scrna_integrated|scrna_gse|immune_validation|ph_sensitivity|marker_dotplot|cell_proportion", lname)) return("Figure 3 | scRNA atlas and PPNS projection original outputs")
  if (grepl("fibroblast_subcluster|smc_subcluster|endothelial_subcluster|macrophage_monocyte_subcluster", lname)) return("Figure 4 | Cell-type subcluster original outputs")
  if (grepl("ppi_|string", lname)) return("Figure 5 | PPI and druggability original outputs")
  if (grepl("virtual_perturbation|virtual_knockdown|strict_virtual_ko|top_target_virtual|final_target_priority", lpath)) return("Figure 6 | Virtual perturbation and strict virtual KO original outputs")
  if (grepl("exploratory_trajectory|trajectory_", lpath)) return("Figure 7 | Exploratory trajectory original outputs")
  if (grepl("exploratory_communication|communication_|target_related_lr", lpath)) return("Figure 7 | Exploratory cell communication original outputs")
  if (grepl("preview_png", lpath)) return("Preview PNGs | Existing browser-ready previews")
  "Other generated figures"
}

priority_map <- c(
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

roots <- c(
  file.path(results_dir, "figures"),
  file.path(results_dir, "publication_panels"),
  file.path(results_dir, "publication_figures")
)
files <- unlist(lapply(roots[file.exists(roots)], function(root) {
  list.files(root, pattern = "\\.(png|pdf|jpg|jpeg)$", recursive = TRUE, full.names = TRUE, ignore.case = TRUE)
}), use.names = FALSE)
files <- files[!grepl("legacy_unpublished_output|internal_resource_fix|proxy_output", files, ignore.case = TRUE)]

inventory <- data.frame(
  file_name = basename(files),
  file_path = normalizePath(files, winslash = "/", mustWork = FALSE),
  extension = tolower(tools::file_ext(files)),
  file_size = file.info(files)$size,
  stringsAsFactors = FALSE
)
inventory$module <- mapply(classify_module, inventory$file_name, inventory$file_path, USE.NAMES = FALSE)
inventory <- inventory[!is.na(inventory$module), , drop = FALSE]
inventory$sort_order <- unname(priority_map[inventory$module])
inventory$sort_order[is.na(inventory$sort_order)] <- 999
inventory$url <- vapply(inventory$file_path, to_url, character(1))

base_no_ext <- sub("\\.[^.]+$", "", inventory$file_name)
inventory$is_png <- inventory$extension %in% c("png", "jpg", "jpeg")
inventory$has_matching_pdf <- FALSE
inventory$has_matching_png <- FALSE
for (i in seq_len(nrow(inventory))) {
  same <- inventory$module == inventory$module[i] & sub("\\.[^.]+$", "", inventory$file_name) == base_no_ext[i]
  inventory$has_matching_pdf[i] <- any(inventory$extension[same] == "pdf")
  inventory$has_matching_png[i] <- any(inventory$extension[same] %in% c("png", "jpg", "jpeg"))
}
inventory <- inventory[order(inventory$sort_order, inventory$module, base_no_ext, inventory$extension), , drop = FALSE]

safe_write_csv(inventory, file.path(index_dir, "all_figures_article_logic_inventory.csv"))

sections <- unique(inventory$module)
toc <- paste0(
  '<a class="toc-link" href="#', seq_along(sections), '">',
  html_escape(sections), ' <span>', as.integer(table(factor(inventory$module, levels = sections))), '</span></a>',
  collapse = "\n"
)

section_html <- character()
for (idx in seq_along(sections)) {
  section <- sections[idx]
  df <- inventory[inventory$module == section, , drop = FALSE]
  cards <- character()
  bases <- unique(sub("\\.[^.]+$", "", df$file_name))
  for (b in bases) {
    rows <- df[sub("\\.[^.]+$", "", df$file_name) == b, , drop = FALSE]
    png_row <- rows[rows$extension %in% c("png", "jpg", "jpeg"), , drop = FALSE]
    pdf_row <- rows[rows$extension == "pdf", , drop = FALSE]
    primary <- if (nrow(png_row)) png_row[1, , drop = FALSE] else rows[1, , drop = FALSE]
    preview <- if (nrow(png_row)) {
      paste0('<a href="', html_escape(png_row$url[1]), '"><img src="', html_escape(png_row$url[1]), '" alt="', html_escape(b), '"></a>')
    } else {
      '<div class="pdf-placeholder">PDF<br><span>click link to open</span></div>'
    }
    links <- paste0(
      if (nrow(png_row)) paste0('<a href="', html_escape(png_row$url[1]), '">PNG</a>') else "",
      if (nrow(png_row) && nrow(pdf_row)) " · " else "",
      if (nrow(pdf_row)) paste0('<a href="', html_escape(pdf_row$url[1]), '">PDF</a>') else ""
    )
    cards <- c(cards, paste0(
      '<article class="card">',
      preview,
      '<div class="card-body"><h3>', html_escape(b), '</h3>',
      '<p class="meta">', html_escape(primary$file_name), ' · ', round(primary$file_size / 1024, 1), ' KB</p>',
      '<p class="links">', links, '</p>',
      '</div></article>'
    ))
  }
  section_html <- c(section_html, paste0(
    '<section id="', idx, '"><h2>', html_escape(section), '</h2>',
    '<div class="grid">', paste(cards, collapse = "\n"), '</div></section>'
  ))
}

html <- paste0(
'<!doctype html>
<html lang="en">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>PAH project all figures by article logic</title>
<style>
body{margin:0;background:#f8fafc;color:#111827;font-family:Arial,Helvetica,sans-serif;}
header{position:sticky;top:0;z-index:2;background:#ffffff;border-bottom:1px solid #e5e7eb;padding:18px 28px;}
h1{font-size:22px;margin:0 0 6px 0;}
.sub{color:#4b5563;font-size:13px;}
.layout{display:grid;grid-template-columns:310px 1fr;gap:0;}
nav{position:sticky;top:75px;height:calc(100vh - 75px);overflow:auto;background:#fff;border-right:1px solid #e5e7eb;padding:16px;}
.toc-link{display:flex;justify-content:space-between;gap:12px;padding:9px 10px;margin:2px 0;border-radius:6px;color:#1f2937;text-decoration:none;font-size:13px;}
.toc-link:hover{background:#f1f5f9;}
.toc-link span{color:#64748b;}
main{padding:20px 28px 60px;}
section{margin-bottom:36px;}
h2{font-size:18px;margin:0 0 14px;border-bottom:1px solid #e5e7eb;padding-bottom:8px;}
.grid{display:grid;grid-template-columns:repeat(auto-fill,minmax(300px,1fr));gap:14px;}
.card{background:#fff;border:1px solid #e5e7eb;border-radius:8px;overflow:hidden;box-shadow:0 1px 2px rgba(15,23,42,.04);}
.card img{width:100%;height:220px;object-fit:contain;background:#fff;border-bottom:1px solid #f1f5f9;}
.pdf-placeholder{height:220px;display:flex;align-items:center;justify-content:center;flex-direction:column;background:#eef2f7;color:#334155;font-weight:700;border-bottom:1px solid #e5e7eb;}
.pdf-placeholder span{font-weight:400;font-size:12px;color:#64748b;margin-top:4px;}
.card-body{padding:10px 12px 12px;}
h3{font-size:13px;line-height:1.25;margin:0 0 8px;word-break:break-word;}
.meta{font-size:11px;color:#64748b;margin:0 0 8px;word-break:break-word;}
.links{font-size:13px;margin:0;}
.links a{color:#0f766e;text-decoration:none;font-weight:700;}
.links a:hover{text-decoration:underline;}
@media(max-width:900px){.layout{grid-template-columns:1fr;}nav{position:relative;top:0;height:auto;border-right:0;border-bottom:1px solid #e5e7eb}.card img,.pdf-placeholder{height:180px}}
</style>
</head>
<body>
<header><h1>PAH human perivascular niche: all generated figures by article logic</h1>
<div class="sub">Grouped by manuscript flow. PNG/JPG panels are previewed directly; PDF-only figures are linked.</div></header>
<div class="layout"><nav>', toc, '</nav><main>', paste(section_html, collapse = "\n"), '</main></div>
</body></html>')

html_path <- file.path(index_dir, "all_figures_article_logic_index.html")
writeLines(html, html_path, useBytes = TRUE)

summary <- data.frame(
  n_total_files = nrow(inventory),
  n_modules = length(sections),
  n_png_or_jpg = sum(inventory$is_png),
  n_pdf = sum(inventory$extension == "pdf"),
  html_index = normalizePath(html_path, winslash = "/", mustWork = FALSE),
  csv_inventory = normalizePath(file.path(index_dir, "all_figures_article_logic_inventory.csv"), winslash = "/", mustWork = FALSE),
  stringsAsFactors = FALSE
)
safe_write_csv(summary, file.path(index_dir, "all_figures_article_logic_index_summary.csv"))

log_step("All figures article-logic index generated.")
log_step("Figure files indexed: ", nrow(inventory))
log_step("HTML index: ", html_path)

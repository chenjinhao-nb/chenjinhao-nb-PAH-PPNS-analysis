source(file.path("scripts", "00_setup", "utils_io.R"))

config <- read_config()
deg <- read_csv_if_exists(file.path(path_from_config(config, "tables"), "DEG_all.csv"))
wgcna_path <- file.path(path_from_config(config, "tables"), "WGCNA_module_trait_correlation.csv")
modules_path <- file.path(path_from_config(config, "tables"), "WGCNA_module_genes.csv")

candidates <- unique(deg$gene[deg$direction == "up"])

if (file.exists(wgcna_path) && file.exists(modules_path)) {
  module_cor <- read_csv_if_exists(wgcna_path)
  module_genes <- read_csv_if_exists(modules_path)
  positive_modules <- sub("^ME", "", module_cor$module[module_cor$cor > 0 & module_cor$p_value < 0.05])
  candidates <- unique(c(candidates, module_genes$gene[module_genes$module %in% positive_modules]))
}

out <- data.frame(gene = candidates, evidence = "bulk_DEG_or_PAH_positive_WGCNA")
safe_write_csv(out, file.path(path_from_config(config, "tables"), "candidate_genes_bulk_only.csv"))
save_session_info(config, "07_integrate_bulk_candidates")

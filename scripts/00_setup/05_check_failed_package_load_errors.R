pkgs <- c(
  "GEOquery", "limma", "DESeq2", "sva", "GSVA", "fgsea",
  "org.Hs.eg.db", "AnnotationDbi", "clusterProfiler", "ReactomePA",
  "enrichplot", "WGCNA", "AUCell", "celldex", "scDblFinder",
  "DropletUtils", "liana"
)

out <- file.path("results", "logs", "failed_package_load_errors.txt")
dir.create(dirname(out), recursive = TRUE, showWarnings = FALSE)
writeLines(sprintf("Generated at: %s", Sys.time()), out)

for (pkg in pkgs) {
  line <- sprintf("\n--- %s ---", pkg)
  cat(line, "\n")
  write(line, out, append = TRUE)
  msg <- tryCatch({
    library(pkg, character.only = TRUE)
    "TRUE"
  }, error = function(e) {
    conditionMessage(e)
  })
  cat(msg, "\n")
  write(msg, out, append = TRUE)
}


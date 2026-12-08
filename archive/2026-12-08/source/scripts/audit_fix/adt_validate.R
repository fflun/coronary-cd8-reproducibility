source("config/paths.R")
suppressMessages(library(Seurat))
cd8 <- readRDS(paths$obj(paths$GSE314596_CD8))
cat("assays:", paste(Assays(cd8), collapse=", "), "\n")

if ("ADT" %in% Assays(cd8)) {
  adt8 <- GetAssayData(cd8, assay = "ADT", layer = "data")
  f <- intersect(c("CD8A.1", "CD8B.1", "CD4.1", "CD3D.1"), rownames(adt8))
  cat("ADT markers:", f, "\n")
  cat("\n=== ADT medians by cd8_state ===\n")
  for (s in levels(cd8$cd8_state)) {
    cells <- colnames(cd8)[cd8$cd8_state == s]
    vals <- sapply(f, function(g) round(median(adt8[g, cells]), 2))
    cat(sprintf("%-32s n=%-5d %s\n", s, length(cells),
                paste(sprintf("%s=%s", sub("\\.1$", "", f), vals), collapse="  ")))
  }
  # ADT CD8+ fraction per state
  cat("\n=== ADT CD8A+ fraction per state ===\n")
  for (s in levels(cd8$cd8_state)) {
    cells <- colnames(cd8)[cd8$cd8_state == s]
    if ("CD8A.1" %in% f) {
      frac <- round(100 * mean(adt8["CD8A.1", cells] > 0), 1)
      cat(sprintf("%-32s CD8A+ %.1f%%\n", s, frac))
    }
  }
}
cat("ADT_VALIDATION_DONE\n")

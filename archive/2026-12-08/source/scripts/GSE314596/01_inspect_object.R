## Inspect GSE314596 author-annotated object (R-devel 4.7 + Seurat 5.5.1)
## Input: D:/GSE314596_integrated_annotated.rds
## Output: console summary (dim, assays, reductions, metadata tables)
source("config/paths.R")
suppressMessages(library(Seurat))
cat("Seurat:", as.character(packageVersion("Seurat")), "\n")
t0 <- Sys.time()
obj <- readRDS(paths$obj(paths$GSE314596_author))
cat("load:", round(difftime(Sys.time(), t0, units="mins"), 1), "min\n")
cat("dim:", paste(dim(obj), collapse=" x "), "\n")
cat("assays:", paste(Assays(obj), collapse=", "), "\n")
cat("default assay:", DefaultAssay(obj), "\n")
cat("reductions:", paste(Reductions(obj), collapse=", "), "\n")
cat("metadata cols:\n")
print(colnames(obj@meta.data))
for (col in colnames(obj@meta.data)) {
  v <- obj@meta.data[[col]]
  if (is.character(v) || is.factor(v) || is.logical(v)) {
    cat("---", col, "(n=", length(unique(v)), "):\n")
    print(head(table(v, useNA="ifany"), 80))
    cat("\n")
  }
}
cat("INSPECT_DONE\n")

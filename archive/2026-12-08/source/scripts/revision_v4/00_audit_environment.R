source("paths_server.R")
suppressPackageStartupMessages(library(Seurat))

cat("R:", R.version.string, "\n")
cat("Seurat:", as.character(packageVersion("Seurat")), "\n")
cat("harmony:", as.character(packageVersion("harmony")), "\n")
cat("scDblFinder installed:", requireNamespace("scDblFinder", quietly = TRUE), "\n")
cat("DoubletFinder installed:", requireNamespace("DoubletFinder", quietly = TRUE), "\n")

cat("\n=== input files ===\n")
inputs <- unlist(paths[c("gse314596_t", "gse314596_cd8", "gse184073", "gse218166_t", "four_t", "gse196943_counts", "gse196943_norm")])
print(data.frame(path = inputs, exists = file.exists(inputs), size = ifelse(file.exists(inputs), file.info(inputs)$size, NA_real_)))

cat("\n=== GSE314596 scrublet fields ===\n")
tobj <- readRDS(paths$gse314596_t)
scrub_fields <- intersect(c("scrublet_score", "scrublet_cluster_score", "bh_pval"), colnames(tobj@meta.data))
print(scrub_fields)
for (f in scrub_fields) {
  cat(f, "summary:\n")
  print(summary(tobj@meta.data[[f]]))
}
cat("T cells:", ncol(tobj), "\n")

cat("\n=== package/version and T-cell metadata ===\n")
print(table(tobj$subtype8, useNA = "ifany"))
print(table(tobj$sampleID))

cat("\n=== GSE184073 object ===\n")
e <- readRDS(paths$gse184073)
cat("dim:", paste(dim(e), collapse = " x "), "\n")
print(colnames(e@meta.data))

cat("\n=== GSE218166 object ===\n")
g <- readRDS(paths$gse218166_t)
cat("dim:", paste(dim(g), collapse = " x "), "\n")
print(colnames(g@meta.data))

cat("\n=== four-dataset T object ===\n")
f <- readRDS(paths$four_t)
cat("dim:", paste(dim(f), collapse = " x "), "\n")
print(table(f$dataset, useNA = "ifany"))

cat("AUDIT_ENVIRONMENT_DONE\n")

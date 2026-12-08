source("config/paths.R")
suppressMessages(library(Seurat))
obj <- readRDS(paths$obj(paths$GSE314596_author))
cat("cells:", ncol(obj), "\n")

md <- obj@meta.data
cat("=== metadata columns ===")
print(colnames(md))

# sample-level summary
fields <- c("sampleID", "HF", "Disease", "Stent", "Age", "Sex", "Race")
present <- intersect(fields, colnames(md))
cat("\n=== sample-level summary ===\n")
summ <- do.call(rbind, lapply(levels(factor(md$sampleID)), function(s) {
  sub <- md[md$sampleID == s, , drop = FALSE]
  row <- c(n = nrow(sub))
  for (f in present) {
    v <- unique(sub[[f]])
    row[[f]] <- paste(v, collapse = "/")
  }
  data.frame(t(row), stringsAsFactors = FALSE)
}))
summ$n <- as.integer(summ$n)
write.csv(summ, paths$tab("GSE314596_sample_metadata_summary.csv"), row.names = FALSE)
print(summ, row.names = FALSE)

cat("\n=== HF x Disease ===\n")
print(table(md$HF, md$Disease))
cat("\n=== HF x Stent ===\n")
print(table(md$HF, md$Stent))
cat("\n=== Disease x Stent ===\n")
print(table(md$Disease, md$Stent))
cat("\n=== Sex/Race ===\n")
print(table(md$Sex, md$Race))

# per-sample disease/stent consistency
cat("\n=== per-sample Disease/Stent consistency ===\n")
print(unique(md[, c("sampleID", "HF", "Disease", "Stent")]))
cat("METADATA_SUMMARY_DONE\n")

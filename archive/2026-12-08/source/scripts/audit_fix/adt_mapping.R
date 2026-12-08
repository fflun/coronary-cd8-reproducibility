source("config/paths.R")
suppressMessages(library(Seurat))
obj <- readRDS(paths$obj(paths$GSE314596_author))

# ADT features: find CD8/CD4
adt <- GetAssayData(obj, assay = "ADT", layer = "data")
adt_feats <- rownames(adt)
cat("=== ADT features matching CD8/CD4/TCR ===\n")
print(grep("CD8|CD4|TCR|CD3", adt_feats, value = TRUE))

# stem-like CD8 ADT validation
cd8 <- readRDS(paths$obj(paths$GSE314596_CD8))
cat("\nCD8 object assays:", paste(Assays(cd8), collapse=", "), "\n")
if ("ADT" %in% Assays(cd8)) {
  adt8 <- GetAssayData(cd8, assay = "ADT", layer = "data")
  f <- intersect(c("CD8A", "CD8B", "CD4"), rownames(adt8))
  cat("ADT markers present:", f, "\n")
  for (s in levels(cd8$cd8_state)) {
    cells <- colnames(cd8)[cd8$cd8_state == s]
    cat(s, "n=", length(cells), ": ")
    for (g in f) {
      cat(g, "med=", round(median(adt8[g, cells]), 2), " ")
    }
    cat("\n")
  }
}

# sample-donor mapping: count distinct HF/Sex/Age combos per sample
md <- obj@meta.data
cat("\n=== unique donor fingerprints (sampleID x Age/Sex/Race/HF) ===\n")
fp <- unique(md[, c("sampleID", "Age", "Sex", "Race", "HF")])
fp <- fp[order(fp$sampleID), ]
print(fp, row.names = FALSE)
write.csv(fp, paths$tab("GSE314596_sample_donor_fingerprint.csv"), row.names = FALSE)

# 27 coronary arteries vs 26 samples: check ADT sample names / orig.ident
cat("\n=== orig.ident ===\n")
print(table(obj$orig.ident))
cat("MAPPING_DONE\n")

source("config/paths.R")
suppressMessages(library(Seurat))
cd8 <- readRDS(paths$obj(paths$GSE314596_CD8))
obj <- readRDS(paths$obj(paths$GSE314596_author))

# donor = sampleID (unique fingerprint confirmed: Age/Sex/Race/HF all unique per sample)
# donor-level stem-like CD8 proportion
tab <- table(cd8$sampleID, cd8$cd8_state)
stem_pct <- 100 * tab[, "Stem_like_CD8_candidate"] / rowSums(tab)

md <- obj@meta.data
fp <- unique(md[, c("sampleID", "Age", "Sex", "Race", "HF", "Disease", "Stent")])
fp <- fp[order(fp$sampleID), ]

res <- data.frame(
  sampleID = fp$sampleID,
  Age = fp$Age, Sex = fp$Sex, Race = fp$Race,
  HF = fp$HF, Disease = fp$Disease, Stent = fp$Stent,
  n_cd8 = as.integer(rowSums(tab)[fp$sampleID]),
  n_stem_candidate = as.integer(tab[fp$sampleID, "Stem_like_CD8_candidate"]),
  stem_candidate_pct = round(as.numeric(stem_pct[fp$sampleID]), 3)
)
res <- res[order(-res$stem_candidate_pct), ]
write.csv(res, paths$tab("GSE314596_donor_level_stem_mapping.csv"), row.names = FALSE)
cat("=== donor-level stem-like CD8 (sampleID = donor) ===\n")
print(res, row.names = FALSE)

cat("\n=== median stem% by HF (donor-level, n>=20 CD8) ===\n")
res2 <- res[res$n_cd8 >= 20, ]
print(tapply(res2$stem_candidate_pct, res2$HF, median))

cat("\n=== stem% by Disease/Stent (descriptive) ===\n")
print(tapply(res2$stem_candidate_pct, res2$Disease, median))
print(tapply(res2$stem_candidate_pct, res2$Stent, median))
cat("DONOR_MAPPING_DONE\n")

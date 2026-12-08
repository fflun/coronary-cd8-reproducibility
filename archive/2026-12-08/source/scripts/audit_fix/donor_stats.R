source("config/paths.R")
suppressMessages(library(Seurat))
obj <- readRDS(paths$obj(paths$GSE314596_TCells_ann))

# donor-level (sampleID) proportions of 8 subtypes + cd8 states
tab <- table(obj$sampleID, obj$subtype8)
prop <- 100 * sweep(tab, 1, rowSums(tab), "/")
prop <- round(prop, 2)
write.csv(as.data.frame.matrix(prop), paths$tab("GSE314596_donor_level_subtype8_pct.csv"))

# CD8 state donor-level
cd8 <- readRDS(paths$obj(paths$GSE314596_CD8))
tab2 <- table(cd8$sampleID, cd8$cd8_state)
prop2 <- 100 * sweep(tab2, 1, rowSums(tab2), "/")
prop2 <- round(prop2, 2)
write.csv(as.data.frame.matrix(prop2), paths$tab("GSE314596_donor_level_cd8state_pct.csv"))

cat("=== donor-level CD8 state % (selected samples) ===\n")
print(prop2[order(-prop2[, "Stem_like_CD8"]), ])

# stem-like fraction per donor, by HF
sl_pct <- data.frame(sampleID = rownames(prop2), stem_pct = prop2[, "Stem_like_CD8"])
sl_pct$HF <- obj$HF[match(sl_pct$sampleID, obj$sampleID)]
sl_pct$n_cd8 <- as.integer(table(cd8$sampleID)[sl_pct$sampleID])
cat("\n=== Stem-like CD8 % by donor (n>=50 CD8 cells) ===\n")
sl_sub <- sl_pct[sl_pct$n_cd8 >= 50, ]
print(sl_sub[order(-sl_sub$stem_pct), ], digits=3)

# summary by HF (median of donor-level pct)
cat("\n=== median stem-like % by HF (donor-level) ===\n")
print(tapply(sl_pct$stem_pct, sl_pct$HF, median, na.rm=TRUE))
write.csv(sl_pct, paths$tab("GSE314596_donor_stem_pct.csv"), row.names=FALSE)
cat("DONOR_DONE\n")

source("config/paths.R")
suppressMessages(library(Seurat))
obj <- readRDS(paths$obj(paths$GSE314596_author))

# Hypothesis test: Disease=1 (atherosclerotic lesion) should associate with more Myeloid/Macrophage
# and more SMC modulation, per the paper's story (FAP+ modulated VSMC in macrophage-rich neo-intima)
cat("=== cell.type x Disease (鍏ㄥ璞?150,339) ===\n")
tab <- table(obj$cell.type, obj$Disease)
print(tab)
prop <- round(100 * prop.table(tab, 2), 1)
cat("\n=== cell.type proportion x Disease ===\n")
print(prop)

cat("\n=== cell.type x Stent ===\n")
tab2 <- table(obj$cell.type, obj$Stent)
print(round(100 * prop.table(tab2, 2), 1))

cat("\n=== cell.type x HF ===\n")
tab3 <- table(obj$cell.type, obj$HF)
print(round(100 * prop.table(tab3, 2), 1))

# ADT check: FAP protein (custom antibody) - check if ADT assay has FAP
cat("\n=== ADT features (first 30) ===\n")
adt <- GetAssayData(obj, assay = "ADT", layer = "data")
print(head(rownames(adt), 40))
write.csv(rownames(adt), paths$tab("GSE314596_ADT_features.csv"), row.names = FALSE)
cat("HYPOTHESIS_CHECK_DONE\n")

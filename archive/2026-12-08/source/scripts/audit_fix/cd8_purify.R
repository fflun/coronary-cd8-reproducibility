source("config/paths.R")
suppressMessages(library(Seurat))
obj <- readRDS(paths$obj(paths$GSE314596_TCells_ann))
DefaultAssay(obj) <- "RNA"

# ============ CD8 lineage purification ============
# Start from subtypes with CD8 identity: Cytotoxic_CD8 + GZMK_em_CD8 + Naive_Tcm(CD8 part) + Temra
# Exclude: NK_like, Low_quality, gamma_delta (TRDC+), MAIT (SLC4A10 high), Other (mixed)
keep_subtypes <- c("Cytotoxic_CD8", "GZMK_em_CD8", "Temra", "Naive_Tcm")
cd8_cand <- subset(obj, subset = subtype8 %in% keep_subtypes)
cat("CD8 candidates:", ncol(cd8_cand), "\n")

data <- GetAssayData(cd8_cand, assay="RNA", layer="data")
# Bona fide CD8: CD8A+ or CD8B+ (positive detection)
cd8a_pos <- data["CD8A", ] > 0
cd8b_pos <- data["CD8B", ] > 0
cd4_pos <- data["CD4", ] > 0
trdc_pos <- data["TRDC", ] > 0
slc4a10_hi <- data["SLC4A10", ] > 0

# Keep: CD8A+ or CD8B+, AND CD4 negative, AND TRDC negative (not gdT), AND not SLC4A10 high (not MAIT)
keep <- (cd8a_pos | cd8b_pos) & !cd4_pos & !trdc_pos & !slc4a10_hi
cat("bona fide CD8 (CD8A/B+, CD4-, TRDC-, SLC4A10-):", sum(keep), "\n")

cd8 <- subset(cd8_cand, cells = colnames(cd8_cand)[keep])
cat("CD8 purified:", ncol(cd8), "\n")
cat("subtype composition:\n")
print(table(cd8$subtype8))

# ============ re-cluster ============
DefaultAssay(cd8) <- "RNA"
cd8 <- NormalizeData(cd8, verbose=FALSE)
if (length(VariableFeatures(cd8, assay="SCT")) > 0) {
  VariableFeatures(cd8) <- VariableFeatures(cd8, assay="SCT")
}
cd8 <- ScaleData(cd8, verbose=FALSE)
cd8 <- RunPCA(cd8, npcs=30, verbose=FALSE)
cd8 <- RunUMAP(cd8, reduction="pca", dims=1:30, verbose=FALSE)
cd8 <- FindNeighbors(cd8, reduction="pca", dims=1:30, verbose=FALSE)
cd8 <- FindClusters(cd8, resolution=0.8, verbose=FALSE)
cat("CD8 clusters:", length(unique(Idents(cd8))), "\n")
print(table(Idents(cd8)))

saveRDS(cd8, paths$obj(paths$GSE314596_CD8))
cat("SAVED", paths$obj(paths$GSE314596_CD8), "\n")
cat("CD8_PURIFY_DONE\n")

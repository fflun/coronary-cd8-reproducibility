suppressPackageStartupMessages(library(Seurat))
suppressPackageStartupMessages(library(harmony))
source("paths_server.R")

set.seed(20260814)
merged <- readRDS(file.path(paths$objects, "unified_Tcells_annotated.rds"))
DefaultAssay(merged) <- "RNA"
if (inherits(merged[["RNA"]], "Assay5") && length(Layers(merged, assay = "RNA")) > 1) {
  merged <- JoinLayers(merged)
}

# ---------- CD8 purification (unified) ----------
cd8_cand <- subset(merged, subset = subtype8_unified %in%
  c("Cytotoxic_CD8", "Cytotoxic_CD8_mixed", "GZMK_em_CD8", "Naive_Tcm", "Temra"))
cat("CD8 candidates:", ncol(cd8_cand), "\n")

data <- GetAssayData(cd8_cand, assay = "RNA", layer = "data")
keep <- ((data["CD8A", ] > 0) | (data["CD8B", ] > 0)) &
  !(data["CD4", ] > 0) & !(data["TRDC", ] > 0) & !(data["SLC4A10", ] > 0)
cd8 <- subset(cd8_cand, cells = colnames(cd8_cand)[keep])
cat("bona fide CD8 (unified):", ncol(cd8), "\n")
print(table(cd8$dataset))

# ---------- re-cluster ----------
cd8 <- NormalizeData(cd8, verbose = FALSE)
cd8 <- FindVariableFeatures(cd8, nfeatures = 2500, verbose = FALSE)
cd8 <- ScaleData(cd8, verbose = FALSE)
cd8 <- RunPCA(cd8, npcs = 30, verbose = FALSE)
cd8 <- RunHarmony(cd8, group.by.vars = "batch_unified", max_iter = 30, verbose = FALSE)
cd8 <- RunUMAP(cd8, reduction = "harmony", dims = 1:30, verbose = FALSE)
cd8 <- FindNeighbors(cd8, reduction = "harmony", dims = 1:30, verbose = FALSE)
cd8 <- FindClusters(cd8, resolution = 0.8, verbose = FALSE)
cat("CD8 clusters:", length(unique(Idents(cd8))), "\n")
print(table(Idents(cd8)))

saveRDS(cd8, file.path(paths$objects, "unified_CD8_clustered.rds"))

# ---------- stem-like scoring ----------
data8 <- GetAssayData(cd8, assay = "RNA", layer = "data")
stem_markers <- c("TCF7","LEF1","CCR7","SELL","IL7R","BCL2","CD27","CD28")
cyto_markers <- c("GZMB","GZMH","GZMK","PRF1","NKG7","GNLY","KLRG1","CX3CR1")
present <- intersect(unique(c(stem_markers, cyto_markers)), rownames(data8))

pct_mat <- do.call(rbind, lapply(levels(Idents(cd8)), function(cl) {
  cells <- WhichCells(cd8, idents = cl)
  n <- length(cells)
  v <- sapply(present, function(g) round(100 * mean(data8[g, cells] > 0), 1))
  data.frame(cluster = cl, n = n, t(v), stringsAsFactors = FALSE)
}))
zsc <- function(x) (x - mean(x)) / sd(x)
mz <- as.data.frame(lapply(pct_mat[, present, drop = FALSE], function(x) zsc(as.numeric(x))))
pct_mat$stem_score <- round(rowMeans(mz[, intersect(stem_markers, present), drop = FALSE]), 2)
pct_mat$cyto_score <- round(rowMeans(mz[, intersect(cyto_markers, present), drop = FALSE]), 2)
write.csv(pct_mat, file.path(paths$tables, "unified_CD8_cluster_stem_cyto.csv"), row.names = FALSE)

stem_cl <- pct_mat$cluster[as.numeric(pct_mat$stem_score) > 0.5 & as.numeric(pct_mat$cyto_score) < 0]
cat("stem-like candidate clusters:", stem_cl, "\n")

cd8$cd8_state <- "Effector_CD8"
cd8$cd8_state[cd8$seurat_clusters %in% stem_cl] <- "Stem_like_CD8_candidate"
cd8$cd8_state[cd8$seurat_clusters == "12"] <- "Terminal_Temra_like"
cd8$cd8_state <- factor(cd8$cd8_state)
cat("\ncd8_state (unified):\n")
print(table(cd8$cd8_state))
cat("\ncd8_state x dataset:\n")
print(table(cd8$cd8_state, cd8$dataset))

# stem-like candidate detail
sl <- subset(cd8, subset = cd8_state == "Stem_like_CD8_candidate")
cat("\nStem-like CD8 candidates:", ncol(sl), "\n")
print(table(sl$dataset))
print(table(sl$sample_batch))

saveRDS(cd8, file.path(paths$objects, "unified_CD8_annotated.rds"))
write.csv(as.data.frame.matrix(table(cd8$cd8_state, cd8$dataset)),
          file.path(paths$tables, "unified_cd8_state_x_dataset.csv"))
cat("CD8_STEM_DONE\n")

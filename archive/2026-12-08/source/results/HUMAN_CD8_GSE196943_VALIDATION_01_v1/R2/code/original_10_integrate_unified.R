suppressPackageStartupMessages(library(Seurat))
suppressPackageStartupMessages(library(harmony))
source("paths_server.R")

set.seed(20260814)

# ---------- load clean singlets ----------
g314 <- readRDS(file.path(paths$objects, "GSE314596_TCells_clean_singlets.rds"))
g943 <- readRDS(file.path(paths$objects, "GSE196943_Tenriched_clean_singlets.rds"))
g073 <- readRDS(file.path(paths$objects, "GSE184073_CD45plus_clean_singlets.rds"))

cat("before metadata check:\n")
cat("GSE314596:", ncol(g314), "| batch candidates:", paste(intersect(c("sampleID","HF"), colnames(g314@meta.data)), collapse=","), "\n")
cat("GSE196943:", ncol(g943), "\n")
print(table(g943$compartment, useNA="ifany"))
print(table(g943$sample_label, useNA="ifany"))
cat("GSE184073:", ncol(g073), "\n")
print(colnames(g073@meta.data))

# ---------- unify metadata ----------
g314$dataset <- "GSE314596"
g314$sample_batch <- as.character(g314$sampleID)
g314$tissue <- "coronary"
g314$sorted <- "whole_tissue"

g943$dataset <- "GSE196943"
g943$sample_batch <- ifelse(is.na(g943$sample_label), "unknown", as.character(g943$sample_label))
g943$tissue <- "coronary_plaque_blood"
g943$sorted <- "T_enriched"

g073$dataset <- "GSE184073"
g073$sample_batch <- as.character(g073$sample_gsm)
g073$tissue <- "coronary"
g073$sorted <- "CD45plus"

for (o in list(g314, g943, g073)) {
  o$batch_unified <- paste(o$dataset, o$sample_batch, sep = "_")
}
g314$batch_unified <- paste(g314$dataset, g314$sample_batch, sep = "_")
g943$batch_unified <- paste(g943$dataset, g943$sample_batch, sep = "_")
g073$batch_unified <- paste(g073$dataset, g073$sample_batch, sep = "_")

cat("\nbatch_unified counts:\n")
print(sort(table(c(g314$batch_unified, g943$batch_unified, g073$batch_unified))))

# keep only shared genes
shared <- Reduce(intersect, list(rownames(g314), rownames(g943), rownames(g073)))
cat("\nshared genes:", length(shared), "\n")

merged <- merge(g314, y = list(g943, g073))
cat("merged cells:", ncol(merged), "\n")
print(table(merged$dataset))

# ---------- standard pipeline ----------
merged <- NormalizeData(merged, verbose = FALSE)
merged <- FindVariableFeatures(merged, selection.method = "vst", nfeatures = 3000, verbose = FALSE)
merged <- ScaleData(merged, verbose = FALSE)
merged <- RunPCA(merged, npcs = 40, verbose = FALSE)
merged <- RunHarmony(merged, group.by.vars = "batch_unified", max_iter = 30, verbose = FALSE)
merged <- RunUMAP(merged, reduction = "harmony", dims = 1:40, verbose = FALSE)
merged <- FindNeighbors(merged, reduction = "harmony", dims = 1:40, verbose = FALSE)
merged <- FindClusters(merged, resolution = 1.2, verbose = FALSE)
cat("clusters:", length(unique(Idents(merged))), "\n")
print(table(Idents(merged)))

saveRDS(merged, file.path(paths$objects, "unified_Tcells_integrated.rds"))
cat("SAVED unified_Tcells_integrated.rds\n")

# ---------- 8-subtype marker scoring table ----------
DefaultAssay(merged) <- "RNA"
data <- GetAssayData(merged, assay = "RNA", layer = "data")
markers <- c("PTPRC","CD3D","CD3E","CD3G","TRAC","CD8A","CD8B","CD4","CD2",
             "TRDC","TRGC1","TRGC2","TRAV1-2","SLC4A10","KLRB1","ZBTB16","KLRD1","KLRG1",
             "FOXP3","IL2RA","CTLA4","TIGIT","IKZF2","TNFRSF4",
             "CCR7","TCF7","LEF1","SELL","IL7R","LTB","MAL","IL32","BCL2",
             "GZMK","GZMA","GZMB","GZMH","GZMM","CCL5","NKG7","GNLY","PRF1","CST7","FGFBP2",
             "MKI67","TOP2A","JCHAIN","MS4A1","CD14","FCGR3A","CD68","NCAM1","CX3CR1")
present <- intersect(markers, rownames(data))
cat("markers present:", length(present), "/", length(markers), "\n")
cat("missing:", setdiff(markers, rownames(data)), "\n")

res <- do.call(rbind, lapply(levels(Idents(merged)), function(cl) {
  cells <- WhichCells(merged, idents = cl)
  n <- length(cells)
  p <- function(g) {
    if (!g %in% present) return(NA)
    round(100 * mean(data[g, cells] > 0), 1)
  }
  data.frame(cluster = cl, n = n,
             CD3E = p("CD3E"), CD8A = p("CD8A"), CD8B = p("CD8B"), CD4 = p("CD4"),
             TRDC = p("TRDC"), TRGC = round(100 * mean(data[c("TRGC1","TRGC2"), cells] > 0), 1),
             TRAV12 = p("TRAV1-2"), SLC4A10 = p("SLC4A10"), KLRB1 = p("KLRB1"),
             FOXP3 = p("FOXP3"), IL2RA = p("IL2RA"), CTLA4 = p("CTLA4"),
             CCR7 = p("CCR7"), TCF7 = p("TCF7"), LEF1 = p("LEF1"), SELL = p("SELL"),
             IL7R = p("IL7R"), LTB = p("LTB"),
             GZMK = p("GZMK"), GZMH = p("GZMH"), GZMB = p("GZMB"),
             CCL5 = p("CCL5"), NKG7 = p("NKG7"), GNLY = p("GNLY"),
             PRF1 = p("PRF1"), FGFBP2 = p("FGFBP2"), KLRD1 = p("KLRD1"),
             MKI67 = p("MKI67"), NCAM1 = p("NCAM1"), CX3CR1 = p("CX3CR1"),
             stringsAsFactors = FALSE)
}))
write.csv(res, file.path(paths$tables, "unified_Tcell_cluster_markers.csv"), row.names = FALSE)
cat("\n=== cluster marker table ===\n")
print(res, digits = 3)

# cluster x dataset composition
tab <- table(Idents(merged), merged$dataset)
write.csv(as.data.frame.matrix(tab), file.path(paths$tables, "unified_Tcell_cluster_x_dataset.csv"))
cat("\ncluster x dataset:\n")
print(tab)
cat("INTEGRATION_DONE\n")

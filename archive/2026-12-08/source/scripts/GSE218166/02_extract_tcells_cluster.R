## Extract CD3E+CD3D+ T cells, QC, PCA, cluster (R-devel)
## Input: D:/GSE218166_merged_raw.rds
## Output: D:/GSE218166_TCells.rds
source("config/paths.R")
suppressMessages(library(Seurat))
obj <- readRDS(paths$obj(paths$GSE218166_merged))
DefaultAssay(obj) <- "RNA"
obj <- JoinLayers(obj)
cat("layers:", paste(Layers(obj), collapse=", "), "\n")

obj[["percent.mt"]] <- PercentageFeatureSet(obj, pattern="^MT-")
obj[["percent.ribo"]] <- PercentageFeatureSet(obj, pattern="^RP[SL]")
cat("QC:\n")
print(quantile(obj$nFeature_RNA, c(0.01,0.05,0.5,0.95)))
print(quantile(obj$percent.mt, c(0.01,0.05,0.5,0.95)))

data <- GetAssayData(obj, assay="RNA", layer="data")
cd3e <- data["CD3E", ] > 0
cd3d <- data["CD3D", ] > 0
tcell_idx <- which(cd3e & cd3d)
cat("\nCD3E+&CD3D+ cells:", length(tcell_idx), "\n")
tcells <- subset(obj, cells = names(tcell_idx))
cat("T cell object:", ncol(tcells), "cells\n")
print(table(tcells$Level_nature2016))
print(table(tcells$tech))
print(table(tcells$Individual))

tcells <- NormalizeData(tcells, verbose=FALSE)
tcells <- FindVariableFeatures(tcells, nfeatures=2000, verbose=FALSE)
tcells <- ScaleData(tcells, verbose=FALSE)
tcells <- RunPCA(tcells, npcs=30, verbose=FALSE)
tcells <- FindNeighbors(tcells, dims=1:20, verbose=FALSE)
tcells <- FindClusters(tcells, resolution=1.0, verbose=FALSE)
cat("\nclusters:", length(unique(Idents(tcells))), "\n")
print(table(Idents(tcells)))

saveRDS(tcells, paths$obj(paths$GSE218166_TCells))
cat("SAVED", paths$obj(paths$GSE218166_TCells), "\n")
cat("GSE218166_TCELL_DONE\n")

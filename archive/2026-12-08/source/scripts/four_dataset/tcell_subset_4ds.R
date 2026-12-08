suppressMessages(library(Seurat))
suppressMessages(library(harmony))
base <- "/home/data/t130627/coronary_Tcell"
obj <- readRDS(file.path(base, "four_dataset_annotated.rds"))
DefaultAssay(obj) <- "RNA"
if (length(Layers(obj, assay="RNA")) > 1) obj <- JoinLayers(obj)

tcells <- subset(obj, subset = celltype == "T cell")
cat("T cells:", ncol(tcells), "\n")
print(table(tcells$dataset))
print(table(tcells$condition))
print(table(tcells$condition_detail))

tcells <- NormalizeData(tcells, verbose=FALSE)
tcells <- FindVariableFeatures(tcells, nfeatures=2500, verbose=FALSE)
tcells <- ScaleData(tcells, verbose=FALSE)
tcells <- RunPCA(tcells, npcs=30, verbose=FALSE)
tcells <- RunHarmony(tcells, group.by.vars="batch", max_iter=30, verbose=FALSE)
tcells <- FindNeighbors(tcells, reduction="harmony", dims=1:30, verbose=FALSE)
tcells <- FindClusters(tcells, resolution=1.0, verbose=FALSE)
cat("T clusters:", length(unique(Idents(tcells))), "\n")
print(table(Idents(tcells)))

saveRDS(tcells, file.path(base, "four_ds_TCells_subset.rds"))
cat("SAVED four_ds_TCells_subset.rds\n")
cat("TCELL_SUBSET_DONE\n")

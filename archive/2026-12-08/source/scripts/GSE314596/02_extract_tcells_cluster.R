## GSE314596 T cell extraction and re-clustering (R-devel 4.7 + Seurat 5.5.1)
## Input: D:/GSE314596_integrated_annotated.rds (author-annotated CITE-seq object)
## Output: D:/GSE314596_TCells_subset.rds
source("config/paths.R")
suppressMessages(library(Seurat))
obj <- readRDS(paths$obj(paths$GSE314596_author))
DefaultAssay(obj) <- "RNA"
tcells <- subset(obj, subset = cell.type == "TCells")
cat("TCells:", ncol(tcells), "\n")

if (length(VariableFeatures(tcells, assay="SCT")) > 0) {
  VariableFeatures(tcells) <- VariableFeatures(tcells, assay="SCT")
}
tcells <- NormalizeData(tcells, verbose=FALSE)
tcells <- ScaleData(tcells, features=VariableFeatures(tcells), verbose=FALSE)
tcells <- RunPCA(tcells, npcs=30, verbose=FALSE)
cat("reductions:", paste(Reductions(tcells), collapse=", "), "\n")
cat("graphs:", paste(Graphs(tcells), collapse=", "), "\n")
tcells <- FindNeighbors(tcells, reduction="pca", dims=1:30, graph.name=c("RNA_nn", "RNA_snn"), verbose=FALSE)
tcells <- FindClusters(tcells, resolution=1.0, graph.name="RNA_snn", verbose=FALSE)
cat("clusters:", length(unique(Idents(tcells))), "\n")
print(table(Idents(tcells)))
saveRDS(tcells, paths$obj(paths$GSE314596_TCells))
cat("SAVED\n")
cat("TCELL_PROCESS_DONE\n")

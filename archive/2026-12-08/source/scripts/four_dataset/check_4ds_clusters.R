suppressMessages(library(Seurat))
base <- "/home/data/t130627/coronary_Tcell"
tcells <- readRDS(file.path(base, "four_ds_TCells_subset.rds"))
DefaultAssay(tcells) <- "RNA"
if (length(Layers(tcells, assay="RNA")) > 1) tcells <- JoinLayers(tcells)
data <- GetAssayData(tcells, assay="RNA", layer="data")

check <- c("CD3E","CD3D","CD3G","TRDC","TRGC1","TRGC2","NCAM1","NKG7","GNLY","KLRB1","KLRD1",
           "TRAV1-2","SLC4A10","ZBTB16","FGFBP2","GZMH","GZMB","GZMK","MKI67","TOP2A","STMN1",
           "JCHAIN","MS4A1","CD79A","CD14","LYZ","FCGR3A","CD68","PTPRC","CD8A","CD8B","CD4",
           "FOXP3","IL2RA","CTLA4","CCR7","TCF7","LEF1","SELL","IL7R")
present <- intersect(check, rownames(tcells))

for (cl in c("12","16","19","13","17")) {
  cells <- WhichCells(tcells, idents = cl)
  n <- length(cells)
  cat("\n=== cluster", cl, "(n=", n, ") ===\n")
  for (g in present) {
    p <- round(100*mean(data[g, cells] > 0), 1)
    m <- round(mean(data[g, cells]), 3)
    cat(sprintf("  %-8s pct=%5.1f  mean=%6.3f\n", g, p, m))
  }
}
cat("CHECK_DONE\n")

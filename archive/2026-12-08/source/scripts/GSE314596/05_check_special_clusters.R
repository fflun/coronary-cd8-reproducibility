## Deep-check key clusters (8,17,24,26,20,21,0,1) for final annotation decision
## Input: D:/GSE314596_TCells_subset.rds
## Output: console per-cluster marker % and mean
source("config/paths.R")
suppressMessages(library(Seurat))
tcells <- readRDS(paths$obj(paths$GSE314596_TCells))
DefaultAssay(tcells) <- "RNA"
data <- GetAssayData(tcells, assay="RNA", layer="data")

check <- c("CD3E","CD3D","TRDC","TRGC1","TRGC2","NCAM1","NKG7","GNLY","KLRB1","KLRD1",
           "TRAV1-2","SLC4A10","FGFBP2","GZMH","GZMB","GZMK","MKI67","TOP2A","STMN1",
           "JCHAIN","MS4A1","CD79A","CD14","LYZ","FCGR3A","CD68","PTPRC")
present <- intersect(check, rownames(tcells))
cat("present:", length(present), "\n")

for (cl in c("8","17","24","26","20","21","0","1")) {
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

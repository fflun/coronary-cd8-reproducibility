## Per-cluster %positive detail marker matrix (55 markers, incl NK/gdT/MAIT discriminators)
## Input: D:/GSE314596_TCells_subset.rds
## Output: D:/GSE314596_Tcell_cluster_detail_markers.csv
source("config/paths.R")
suppressMessages(library(Seurat))
tcells <- readRDS(paths$obj(paths$GSE314596_TCells))
DefaultAssay(tcells) <- "RNA"
data <- GetAssayData(tcells, assay="RNA", layer="data")

markers <- c("PTPRC","CD3D","CD3E","CD3G","TRAC","TRBC1","TRBC2","CD8A","CD8B","CD4","CD2",
             "TRDC","TRGC1","TRGC2","TRAV1-2","SLC4A10","KLRB1","ZBTB16","KLRD1","KLRG1",
             "FOXP3","IL2RA","CTLA4","TIGIT","IKZF2","TNFRSF4",
             "CCR7","TCF7","LEF1","SELL","IL7R","LTB","MAL","IL32","BCL2",
             "GZMK","GZMA","GZMB","GZMH","GZMM","CCL5","NKG7","GNLY","PRF1","CST7","FGFBP2",
             "MKI67","TOP2A","JCHAIN","MS4A1","CD14","FCGR3A","CD68","NKG2D","NCAM1","CX3CR1","FGFBP2")
present <- intersect(markers, rownames(tcells))
cat("present:", length(present), "/", length(markers), "\n")
cat("missing:", setdiff(markers, rownames(tcells)), "\n")

res <- do.call(rbind, lapply(levels(Idents(tcells)), function(cl) {
  cells <- WhichCells(tcells, idents = cl)
  n <- length(cells)
  m <- Matrix::rowMeans(data[present, cells, drop=FALSE])
  p <- Matrix::rowSums(data[present, cells, drop=FALSE] > 0) / n * 100
  data.frame(cluster = cl, n = n,
             CD3E_pct = round(p["CD3E"],1), CD8A_pct = round(p["CD8A"],1),
             CD8B_pct = round(p["CD8B"],1), CD4_pct = round(p["CD4"],1),
             TRDC_pct = round(p["TRDC"],1), TRGC_pct = round(max(p[c("TRGC1","TRGC2")]),1),
             TRAV12_pct = round(p["TRAV1-2"],1), SLC4A10_pct = round(p["SLC4A10"],1),
             KLRB1_pct = round(p["KLRB1"],1),
             FOXP3_pct = round(p["FOXP3"],1), IL2RA_pct = round(p["IL2RA"],1),
             CTLA4_pct = round(p["CTLA4"],1),
             CCR7_pct = round(p["CCR7"],1), TCF7_pct = round(p["TCF7"],1),
             LEF1_pct = round(p["LEF1"],1), SELL_pct = round(p["SELL"],1),
             IL7R_pct = round(p["IL7R"],1), LTB_pct = round(p["LTB"],1),
             GZMK_pct = round(p["GZMK"],1), GZMH_pct = round(p["GZMH"],1),
             GZMB_pct = round(p["GZMB"],1), CCL5_pct = round(p["CCL5"],1),
             NKG7_pct = round(p["NKG7"],1), GNLY_pct = round(p["GNLY"],1),
             PRF1_pct = round(p["PRF1"],1), FGFBP2_pct = round(p["FGFBP2"],1),
             KLRD1_pct = round(p["KLRD1"],1), KLRG1_pct = round(p["KLRG1"],1),
             MKI67_pct = round(p["MKI67"],1), JCHAIN_pct = round(p["JCHAIN"],1),
             MS4A1_pct = round(p["MS4A1"],1), CD14_pct = round(p["CD14"],1),
             NCAM1_pct = round(p["NCAM1"],1), CX3CR1_pct = round(p["CX3CR1"],1),
             stringsAsFactors=FALSE)
}))
rownames(res) <- NULL
write.csv(res, paths$tab("GSE314596_Tcell_cluster_detail_markers.csv"), row.names=FALSE)
print(res, digits=3)
cat("DETAIL_DONE\n")

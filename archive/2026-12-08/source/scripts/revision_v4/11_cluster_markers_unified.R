suppressPackageStartupMessages(library(Seurat))
source("paths_server.R")

merged <- readRDS(file.path(paths$objects, "unified_Tcells_integrated.rds"))
DefaultAssay(merged) <- "RNA"
if (inherits(merged[["RNA"]], "Assay5") && length(Layers(merged, assay = "RNA")) > 1) {
  merged <- JoinLayers(merged)
}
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

tab <- table(Idents(merged), merged$dataset)
write.csv(as.data.frame.matrix(tab), file.path(paths$tables, "unified_Tcell_cluster_x_dataset.csv"))
cat("cluster x dataset (top rows):\n")
print(tab[1:min(30, nrow(tab)), ])
cat("MARKER_TABLE_DONE\n")

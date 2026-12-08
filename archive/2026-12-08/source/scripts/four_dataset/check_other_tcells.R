suppressMessages(library(Seurat))
base <- "/home/data/t130627/coronary_Tcell"
tcells <- readRDS(file.path(base, "four_ds_TCells_annotated.rds"))
DefaultAssay(tcells) <- "RNA"
if (length(Layers(tcells, assay="RNA")) > 1) tcells <- JoinLayers(tcells)
data <- GetAssayData(tcells, assay="RNA", layer="data")

# which clusters are "Other" and their dataset composition
cat("=== Other clusters composition ===\n")
other_cls <- names(which(sapply(levels(Idents(tcells)), function(cl) {
  cells <- WhichCells(tcells, idents=cl)
  mean(tcells$subtype8[cells] == "Other_conventional_T") > 0.5
})))
for (cl in other_cls) {
  cells <- WhichCells(tcells, idents=cl)
  cat("cluster", cl, "n=", length(cells),
      "datasets:", paste(names(table(tcells$dataset[cells])), table(tcells$dataset[cells]), collapse=" / "), "\n")
}

# marker check: Other cells vs annotated cells
oth <- which(tcells$subtype8 == "Other_conventional_T")
ann <- which(tcells$subtype8 != "Other_conventional_T" & tcells$subtype8 != "Low_quality_Doublet")
cat("\nOther n:", length(oth), " Annotated n:", length(ann), "\n")
key <- c("PTPRC","CD3D","CD3E","CD3G","CD8A","CD8B","CD4","TRAC","NKG7","GNLY","KLRB1","KLRD1",
         "CCR7","TCF7","LEF1","SELL","IL7R","LTB","GZMK","GZMH","GZMB","GZMA","CCL5","PRF1","FGFBP2",
         "MKI67","CD68","LYZ","CD14","MS4A1","CD79A","JCHAIN","TPSAB1","NCAM1","CX3CR1","FCGR3A")
present <- intersect(key, rownames(data))
cat("\n=== mean % positive: Other vs Annotated ===\n")
po <- round(100*rowMeans(data[present, oth] > 0), 1)
pa <- round(100*rowMeans(data[present, ann] > 0), 1)
print(data.frame(Other=po, Annotated=pa))

# check nFeature by dataset for T cells
cat("\n=== nFeature by dataset (T cells) ===\n")
print(tapply(tcells$nFeature_RNA, tcells$dataset, median))
cat("CHECK2_DONE\n")

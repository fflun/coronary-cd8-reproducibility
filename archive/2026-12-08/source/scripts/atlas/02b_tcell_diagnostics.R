# Diagnostics for the 16-cluster unified T-cell layer.
# Does not modify or overwrite the T Seurat object.
.libPaths("/home/data/t130627/R_libs")
suppressPackageStartupMessages({
  library(Seurat)
  library(ggplot2)
})
set.seed(20260826)
base <- "/home/data/t130627/coronary_Tcell"
out <- file.path(base, "atlas")
tobj <- readRDS(file.path(out, "objects", "atlas_Tcells_annotated.rds"))
DefaultAssay(tobj) <- "RNA"
if (inherits(tobj[["RNA"]], "Assay5") && length(Layers(tobj, assay = "RNA")) > 1) {
  tobj <- JoinLayers(tobj, assay = "RNA")
}

cl <- as.character(Idents(tobj))
ds <- as.character(tobj$dataset)
sb <- as.character(tobj$sample_batch)

cd <- as.data.frame.matrix(table(cl, ds))
cd$cluster <- rownames(cd)
ds_cols <- setdiff(colnames(cd), "cluster")
cd$n <- rowSums(cd[, ds_cols, drop = FALSE])
cd$max_dataset <- ds_cols[max.col(as.matrix(cd[, ds_cols, drop = FALSE]), ties.method = "first")]
cd$max_dataset_frac <- apply(as.matrix(cd[, ds_cols, drop = FALSE]), 1, max) / cd$n
cd$dataset_flag <- ifelse(cd$max_dataset_frac >= 0.9, "dataset_dominant", "mixed")
write.csv(cd, file.path(out, "results", "tables", "atlas_T_cluster_x_dataset.csv"), row.names = FALSE)

cs <- table(cl, sb)
conc <- data.frame(
  cluster = rownames(cs),
  n = as.integer(rowSums(cs)),
  n_samples = as.integer(rowSums(cs > 0)),
  max_sample = colnames(cs)[max.col(cs, ties.method = "first")],
  max_sample_n = as.integer(apply(cs, 1, max)),
  stringsAsFactors = FALSE
)
conc$max_sample_frac <- conc$max_sample_n / conc$n
conc$sample_flag <- ifelse(conc$max_sample_frac >= 0.5, "sample_concentrated", "spread")
write.csv(conc, file.path(out, "results", "tables", "atlas_T_cluster_x_sample_concentration.csv"), row.names = FALSE)

markers <- FindAllMarkers(
  tobj,
  only.pos = TRUE,
  min.pct = 0.20,
  logfc.threshold = 0.25,
  max.cells.per.ident = 500,
  verbose = TRUE
)
write.csv(markers, file.path(out, "results", "tables", "atlas_T_cluster_vs_rest_markers.csv"), row.names = FALSE)
top <- markers[order(markers$cluster, -markers$avg_log2FC), ]
top10 <- do.call(rbind, lapply(split(top, top$cluster), function(x) head(x, 10)))
write.csv(top10, file.path(out, "results", "tables", "atlas_T_cluster_vs_rest_top10.csv"), row.names = FALSE)

panel <- intersect(c(
  "CD3D", "CD3E", "TRAC", "CD4", "CD8A", "CD8B",
  "TCF7", "LEF1", "CCR7", "SELL", "MAL", "IL7R", "KLRB1", "GZMK",
  "NKG7", "GNLY", "PRF1", "GZMB", "GZMH", "FGFBP2", "CX3CR1",
  "FOXP3", "IL2RA", "CTLA4", "IKZF2",
  "TRDC", "TRGC1", "TRGC2", "TRAV1-2", "SLC4A10", "ZBTB16",
  "MKI67", "TOP2A", "STMN1", "IFIT1", "ISG15", "MX1",
  "TYROBP", "LYZ", "MS4A1", "PECAM1", "ACTA2", "HBB"
), rownames(tobj))

png(file.path(out, "results", "figures", "FigA_T_review_DotPlot_cluster.png"),
    width = 2400, height = 1250, res = 140)
print(
  DotPlot(tobj, features = panel, group.by = "seurat_clusters") +
    RotatedAxis() +
    ggtitle("Unified T layer: cluster marker review")
)
dev.off()

png(file.path(out, "results", "figures", "FigA_T_cluster_UMAP.png"),
    width = 1500, height = 1050, res = 140)
print(
  DimPlot(tobj, reduction = "umap", label = TRUE, repel = TRUE, pt.size = 0.15) +
    ggtitle("Unified T layer: 16 clusters")
)
dev.off()

cat("T_DIAGNOSTICS_DONE n_cells", ncol(tobj), "n_clusters", length(unique(cl)), "\n")

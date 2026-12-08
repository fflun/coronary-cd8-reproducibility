# Major-type diagnostics. Auto threshold labels are provisional.
# Adds: cluster-vs-rest markers, DotPlot, author cross-tab,
# cluster x dataset / sample concentration.
.libPaths("/home/data/t130627/R_libs")
suppressPackageStartupMessages({
  library(Seurat)
  library(ggplot2)
})
base <- "/home/data/t130627/coronary_Tcell"
out <- file.path(base, "atlas")
obj <- readRDS(file.path(out, "objects", "atlas_major_annotated.rds"))
DefaultAssay(obj) <- "RNA"
if (inherits(obj[["RNA"]], "Assay5") && length(Layers(obj, assay = "RNA")) > 1) {
  obj <- JoinLayers(obj, assay = "RNA")
}

if (!"major_type_auto" %in% colnames(obj@meta.data) && "major_type" %in% colnames(obj@meta.data)) {
  obj$major_type_auto <- obj$major_type
}
obj$label_status <- "provisional_auto"
obj$composition_eligible <- obj$dataset %in% c("GSE314596", "GSE131778", "GSE198750", "GSE317680")

cl <- as.character(Idents(obj))
ds <- as.character(obj$dataset)
sb <- as.character(obj$sample_batch)
n <- length(cl)

# --- cluster x dataset ---
cd <- as.data.frame.matrix(table(cl, ds))
cd$cluster <- rownames(cd)
cd$n <- rowSums(cd[, setdiff(colnames(cd), "cluster"), drop = FALSE])
ds_cols <- setdiff(colnames(cd), c("cluster", "n"))
cd$max_dataset <- ds_cols[max.col(as.matrix(cd[, ds_cols, drop = FALSE]), ties.method = "first")]
cd$max_dataset_frac <- round(apply(as.matrix(cd[, ds_cols, drop = FALSE]), 1, max) / cd$n, 3)
cd$dataset_flag <- ifelse(cd$max_dataset_frac >= 0.9, "dataset_dominant", "mixed")
write.csv(cd, file.path(out, "results", "tables", "atlas_cluster_x_dataset.csv"), row.names = FALSE)

# --- cluster x sample concentration ---
cs <- table(cl, sb)
conc <- data.frame(
  cluster = rownames(cs),
  n = as.integer(rowSums(cs)),
  n_samples = as.integer(rowSums(cs > 0)),
  max_sample = colnames(cs)[max.col(cs, ties.method = "first")],
  max_sample_n = as.integer(apply(cs, 1, max)),
  stringsAsFactors = FALSE
)
conc$max_sample_frac <- round(conc$max_sample_n / conc$n, 3)
conc$sample_flag <- ifelse(conc$max_sample_frac >= 0.5, "sample_concentrated", "spread")
write.csv(conc, file.path(out, "results", "tables", "atlas_cluster_x_sample_concentration.csv"), row.names = FALSE)

# --- author cross-tab (GSE314596 cell.type) ---
if ("cell.type" %in% colnames(obj@meta.data)) {
  g314 <- obj$dataset == "GSE314596"
  xt <- as.data.frame.matrix(table(Idents(obj)[g314], obj$cell.type[g314]))
  write.csv(xt, file.path(out, "results", "tables", "atlas_GSE314596_cluster_x_author_celltype.csv"))
  xt2 <- as.data.frame.matrix(table(obj$major_type_auto[g314], obj$cell.type[g314]))
  write.csv(xt2, file.path(out, "results", "tables", "atlas_GSE314596_majorauto_x_author_celltype.csv"))
  cat("author cross-tab GSE314596 n", sum(g314), "\n")
}

four_path <- file.path(base, "four_dataset_annotated_v3.rds")
tryCatch({
  if (file.exists(four_path)) {
    cat("LOAD four_v3 for cross-tab\n")
    four <- readRDS(four_path)
    four_lab <- data.frame(
      raw = colnames(four),
      celltype_v3 = as.character(four$celltype),
      stringsAsFactors = FALSE
    )
    rm(four); gc()
    atlas_bc <- colnames(obj)
    stripped <- sub("^GSE[0-9]+_", "", atlas_bc)
    hit <- match(stripped, four_lab$raw)
    hit2 <- match(atlas_bc, four_lab$raw)
    use <- ifelse(!is.na(hit), hit, hit2)
    obj$celltype_four_v3 <- four_lab$celltype_v3[use]
    cat("four_v3 matched", sum(!is.na(obj$celltype_four_v3)), "\n")
    if (sum(!is.na(obj$celltype_four_v3)) > 100) {
      xt3 <- as.data.frame.matrix(table(obj$major_type_auto, obj$celltype_four_v3, useNA = "no"))
      write.csv(xt3, file.path(out, "results", "tables", "atlas_majorauto_x_four_v3_celltype.csv"))
      xt4 <- as.data.frame.matrix(table(Idents(obj), obj$celltype_four_v3, useNA = "no"))
      write.csv(xt4, file.path(out, "results", "tables", "atlas_cluster_x_four_v3_celltype.csv"))
    }
  }
}, error = function(e) cat("four_v3 cross-tab skipped:", conditionMessage(e), "\n"))

# --- cluster-vs-rest markers (sampled Wilcoxon) ---
cat("FindAllMarkers sampled\n")
markers <- FindAllMarkers(
  obj, only.pos = TRUE, min.pct = 0.25, logfc.threshold = 0.4,
  max.cells.per.ident = 400, verbose = TRUE
)
write.csv(markers, file.path(out, "results", "tables", "atlas_cluster_vs_rest_markers.csv"), row.names = FALSE)
top <- markers[order(markers$cluster, -markers$avg_log2FC), ]
topn <- do.call(rbind, lapply(split(top, top$cluster), function(d) head(d, 8)))
write.csv(topn, file.path(out, "results", "tables", "atlas_cluster_vs_rest_top8.csv"), row.names = FALSE)

# --- DotPlots ---
canon <- intersect(c(
  "CD3D", "CD3E", "CD8A", "CD4", "MS4A1", "CD79A", "JCHAIN",
  "CD68", "C1QA", "LYZ", "FCER1A", "CD1C",
  "TPSAB1", "CPA3", "PECAM1", "VWF", "CLDN5",
  "MYH11", "ACTA2", "TAGLN", "DCN", "LUM", "COL1A1",
  "RGS5", "PDGFRB", "GNLY", "NKG7", "NCAM1",
  "MKI67", "HBB"
), rownames(obj))
png(file.path(out, "results", "figures", "FigA_major_DotPlot_cluster.png"),
    width = 2200, height = 1400, res = 140)
print(DotPlot(obj, features = canon, group.by = "seurat_clusters") +
        RotatedAxis() + ggtitle("Primary atlas clusters (provisional) | DotPlot"))
dev.off()
png(file.path(out, "results", "figures", "FigA_major_DotPlot_auto.png"),
    width = 1800, height = 900, res = 140)
print(DotPlot(obj, features = canon, group.by = "major_type_auto") +
        RotatedAxis() + ggtitle("major_type_auto (provisional, not final)"))
dev.off()

saveRDS(obj, file.path(out, "objects", "atlas_major_annotated.rds"))
cat("DIAGNOSTICS_DONE provisional labels not final\n")

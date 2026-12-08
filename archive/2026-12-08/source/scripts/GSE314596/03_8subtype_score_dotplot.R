## 8-subtype marker scores + DotPlots for 29 T cell clusters (R-devel)
## Input: D:/GSE314596_TCells_subset.rds
## Output: D:/GSE314596_Tcell_cluster_marker_scores.csv, *_CD8CD4.csv, DotPlot pngs
source("config/paths.R")
suppressMessages(library(Seurat))
tcells <- readRDS(paths$obj(paths$GSE314596_TCells))
DefaultAssay(tcells) <- "RNA"

# ============ 8 mutually exclusive T cell subtypes marker panel ============
# core / aux / note per user-provided panel (human coronary artery)
panels <- list(
  "Naive_Tcm" = list(core = c("CCR7", "TCF7", "LEF1"), aux = c("LTB", "IL7R", "MAL")),
  "Conv_CD4_mem" = list(core = c("IL7R", "LTB"), aux = c("MAL", "IL32", "CCR7")),
  "GZMK_em" = list(core = c("GZMK", "CCL5"), aux = c("NKG7", "CST7", "IL32")),
  "Cytotoxic_CD8" = list(core = c("CD8A", "CD8B", "CCL5", "NKG7"), aux = c("PRF1", "CST7", "GZMB", "GNLY")),
  "Temra" = list(core = c("FGFBP2", "GZMH"), aux = c("GNLY", "KLRD1", "KLRG1", "NKG7")),
  "Treg" = list(core = c("FOXP3", "IL2RA", "CTLA4"), aux = c("TIGIT", "IKZF2", "TNFRSF4")),
  "MAIT" = list(core = c("TRAV1-2", "SLC4A10"), aux = c("KLRB1", "KLRD1", "ZBTB16", "NKG7")),
  "gdT" = list(core = c("TRDC", "TRGC1", "TRGC2"), aux = c("TRDV1", "TRGV9", "CCL5", "NKG7"))
)

all_markers <- unique(unlist(lapply(panels, function(p) c(p$core, p$aux))))
present <- intersect(all_markers, rownames(tcells))
cat("markers present in RNA assay:", length(present), "/", length(all_markers), "\n")
cat("missing:", setdiff(all_markers, rownames(tcells)), "\n")

# per-cluster mean expression (RNA)
data <- GetAssayData(tcells, assay="RNA", layer="data")
cluster_means <- sapply(levels(Idents(tcells)), function(cl) {
  cells <- WhichCells(tcells, idents = cl)
  if (length(cells) == 0) return(rep(NA, length(present)))
  Matrix::rowMeans(data[present, cells, drop=FALSE])
})
rownames(cluster_means) <- present

# pct expressed per cluster
pct_exp <- sapply(levels(Idents(tcells)), function(cl) {
  cells <- WhichCells(tcells, idents = cl)
  if (length(cells) == 0) return(rep(NA, length(present)))
  Matrix::rowSums(data[present, cells, drop=FALSE] > 0) / length(cells) * 100
})
rownames(pct_exp) <- present

# subtype score: mean of core markers (zero-mean scaled across clusters), + fraction of aux
score_tab <- data.frame(cluster = levels(Idents(tcells)), n = as.integer(table(Idents(tcells))), check.names=FALSE)
for (nm in names(panels)) {
  core <- intersect(panels[[nm]]$core, rownames(cluster_means))
  aux  <- intersect(panels[[nm]]$aux, rownames(cluster_means))
  score_tab[[paste0("core_", nm)]] <- colMeans(cluster_means[core, , drop=FALSE])
  score_tab[[paste0("aux_", nm)]] <- colMeans(cluster_means[aux, , drop=FALSE])
  score_tab[[paste0("pct_", nm)]] <- colMeans(pct_exp[core, , drop=FALSE])
}
write.csv(score_tab, paths$tab("GSE314596_Tcell_cluster_marker_scores.csv"), row.names=FALSE)

# DotPlot
marker_order <- unique(unlist(lapply(panels, function(p) c(p$core, p$aux))))
marker_order <- intersect(marker_order, rownames(tcells))
png(paths$fig("GSE314596_Tcell_8subtype_DotPlot.png"), width=3200, height=1800, res=200)
print(DotPlot(tcells, features=marker_order, assay="RNA", cols=c("lightgrey", "red")) + RotatedAxis())
dev.off()

# CD8A/B dotplot & counts
png(paths$fig("GSE314596_Tcell_CD8_DotPlot.png"), width=1600, height=1600, res=200)
print(DotPlot(tcells, features=c("CD8A","CD8B","CD4","CD3D","CD3E","TRAC","NKG7","GNLY"), assay="RNA", cols=c("lightgrey","red")) + RotatedAxis())
dev.off()

cat("cluster x CD8A/CD4 summary:\n")
cd8a <- GetAssayData(tcells, assay="RNA", layer="data")["CD8A", ]
cd4  <- GetAssayData(tcells, assay="RNA", layer="data")["CD4", ]
cd3e <- GetAssayData(tcells, assay="RNA", layer="data")["CD3E", ]
summ <- do.call(rbind, lapply(levels(Idents(tcells)), function(cl) {
  cells <- WhichCells(tcells, idents=cl)
  data.frame(cluster=cl, n=length(cells),
             CD8A_pct=round(100*mean(cd8a[cells]>0),1),
             CD4_pct=round(100*mean(cd4[cells]>0),1),
             CD3E_pct=round(100*mean(cd3e[cells]>0),1))
}))
print(summ)
write.csv(summ, paths$tab("GSE314596_Tcell_cluster_CD8CD4.csv"), row.names=FALSE)

cat("ANNOTATION_PREP_DONE\n")

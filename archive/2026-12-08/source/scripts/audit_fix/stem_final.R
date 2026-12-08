source("config/paths.R")
suppressMessages(library(Seurat))
suppressMessages(library(ggplot2))
cd8 <- readRDS(paths$obj(paths$GSE314596_CD8))
DefaultAssay(cd8) <- "RNA"
data <- GetAssayData(cd8, assay="RNA", layer="data")

stem_markers <- c("TCF7","LEF1","CCR7","SELL","IL7R","BCL2","CD27","CD28")
cyto_markers <- c("GZMB","GZMH","GZMK","PRF1","NKG7","GNLY","KLRG1","CX3CR1")
present <- intersect(unique(c(stem_markers, cyto_markers)), rownames(cd8))

pct <- do.call(rbind, lapply(levels(Idents(cd8)), function(cl) {
  cells <- WhichCells(cd8, idents = cl)
  n <- length(cells)
  v <- sapply(present, function(g) round(100*mean(data[g, cells] > 0), 1))
  data.frame(cluster = cl, n = n, t(v), stringsAsFactors=FALSE)
}))
rownames(pct) <- NULL

zsc <- function(x) (x - mean(x)) / sd(x)
mz <- as.data.frame(lapply(pct[, present, drop=FALSE], function(x) zsc(as.numeric(x))))
pct$stem_score <- round(rowMeans(mz[, intersect(stem_markers, present), drop=FALSE]), 2)
pct$cyto_score <- round(rowMeans(mz[, intersect(cyto_markers, present), drop=FALSE]), 2)

cat("=== stem vs cyto score (sorted by stem) ===\n")
o <- order(-as.numeric(pct$stem_score))
print(pct[o, c("cluster","n","stem_score","cyto_score")], digits=3)

stem_like_cl <- pct$cluster[as.numeric(pct$stem_score) > 0.5 & as.numeric(pct$cyto_score) < 0]
cat("\nstem-like candidate clusters:", stem_like_cl, "\n")

png(paths$fig("GSE314596_CD8_stem_cyto_scatter.png"), width=2000, height=1600, res=200)
print(ggplot(pct, aes(as.numeric(stem_score), as.numeric(cyto_score), label=cluster)) +
  geom_point(size=3) + geom_text(vjust=-1) +
  geom_vline(xintercept=0, linetype=2) + geom_hline(yintercept=0, linetype=2) +
  labs(title="CD8 clusters: stem-like vs cytotoxic score (z, %positive)",
       x="stem score", y="cyto score"))
dev.off()

cd8$cd8_state <- "Effector_CD8"
cd8$cd8_state[cd8$seurat_clusters %in% stem_like_cl] <- "Stem_like_CD8"
cd8$cd8_state[cd8$seurat_clusters == "12"] <- "Terminal_Temra_like"
cd8$cd8_state[cd8$seurat_clusters == "6"] <- "Proliferating_cytotoxic"
cd8$cd8_state <- factor(cd8$cd8_state)
cat("\ncd8_state counts:\n")
print(table(cd8$cd8_state))

sl <- subset(cd8, subset = cd8_state == "Stem_like_CD8")
cat("\nStem-like CD8:", ncol(sl), "cells\n")
print(table(sl$sampleID))
print(table(sl$HF))
print(table(sl$subtype8))

saveRDS(cd8, paths$obj(paths$GSE314596_CD8))
write.csv(as.data.frame(table(cd8$cd8_state, cd8$HF)), paths$tab("GSE314596_cd8_state_x_HF.csv"), row.names=FALSE)
cat("STEM_DONE\n")

source("config/paths.R")
suppressMessages(library(Seurat))
suppressMessages(library(ggplot2))
obj <- readRDS(paths$obj(paths$GSE314596_TCells_ann))
DefaultAssay(obj) <- "RNA"

# Subset UMAP on RNA PCA (already has pca from extraction step)
if (!("pca" %in% Reductions(obj))) {
  obj <- RunPCA(obj, npcs=30, verbose=FALSE)
}
obj <- RunUMAP(obj, reduction="pca", dims=1:30, reduction.name="rna_umap", verbose=FALSE)

png(paths$fig("GSE314596_Tcell_subtype_UMAP.png"), width=2400, height=1600, res=200)
p1 <- DimPlot(obj, reduction="rna_umap", group.by="subtype8", label=TRUE) + ggtitle("GSE314596 T cells - subtype8")
print(p1)
dev.off()

png(paths$fig("GSE314596_Tcell_sample_UMAP.png"), width=2400, height=1600, res=200)
p2 <- DimPlot(obj, reduction="rna_umap", group.by="sampleID") + ggtitle("GSE314596 T cells - sampleID")
print(p2)
dev.off()

png(paths$fig("GSE314596_Tcell_HF_UMAP.png"), width=2400, height=1600, res=200)
p3 <- DimPlot(obj, reduction="rna_umap", group.by="HF") + ggtitle("GSE314596 T cells - HF")
print(p3)
dev.off()

# sample mixing diagnostics: per-subtype donor concentration
tab <- table(obj$subtype8, obj$sampleID)
write.csv(as.data.frame.matrix(tab), paths$tab("GSE314596_subtype8_x_sample.csv"))
conc <- do.call(rbind, lapply(rownames(tab), function(s) {
  row <- tab[s, ]
  tot <- sum(row)
  n_donors <- sum(row > 0)
  max_donor <- if (tot > 0) round(100*max(row)/tot, 1) else NA
  data.frame(subtype = s, n = tot, n_donors = n_donors, max_donor_pct = max_donor)
}))
cat("=== subtype x sample concentration ===\n")
print(conc)
write.csv(conc, paths$tab("GSE314596_subtype8_donor_concentration.csv"), row.names=FALSE)

# HF donor-level counts (each donor one point)
hf_donor <- table(obj$sampleID, obj$HF)
write.csv(as.data.frame.matrix(hf_donor), paths$tab("GSE314596_sample_x_HF.csv"))

saveRDS(obj, paths$obj(paths$GSE314596_TCells_ann))
cat("UMAP_DONE\n")

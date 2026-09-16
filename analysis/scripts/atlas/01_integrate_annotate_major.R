# Coronary atlas: merge whole-tissue 10x/CITE-seq, Harmony, major cell types.
# IN: GSE314596, GSE131778, GSE198750, GSE317680
# OUT of this object: GSE184073 (CD45+ sorted), GSE218166 (plate-seq)
# Does not overwrite author/v4/v6 RDS.

.libPaths("__MACHINE_ROOT_TO_CONFIGURE__/R_libs")
suppressPackageStartupMessages({
  library(Seurat)
  library(harmony)
  library(ggplot2)
})
set.seed(20260815)

base <- "__MACHINE_ROOT_TO_CONFIGURE__/coronary_Tcell"
out <- file.path(base, "atlas")
dir.create(file.path(out, "objects"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(out, "results", "tables"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(out, "results", "figures"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(out, "logs"), recursive = TRUE, showWarnings = FALSE)

slim_path <- function(ds) file.path(out, "objects", paste0(ds, "_slim.rds"))

prep_one <- function(ds, path, batch_col, min_feat, max_feat, max_mt, extra_meta = NULL) {
  dest <- slim_path(ds)
  if (file.exists(dest)) {
    cat("SLIM_EXISTS", ds, "\n")
    return(invisible(dest))
  }
  cat("LOAD", ds, path, "\n")
  o <- readRDS(path)
  DefaultAssay(o) <- "RNA"
  if (inherits(o[["RNA"]], "Assay5") && length(Layers(o, assay = "RNA")) > 1) {
    o <- JoinLayers(o, assay = "RNA")
  }
  keep_assay <- "RNA"
  o <- DietSeurat(o, assays = keep_assay)
  o$dataset <- ds
  o$sorted <- "whole_tissue"
  if (!batch_col %in% colnames(o@meta.data)) stop("missing batch col ", batch_col)
  o$sample_batch <- paste(ds, as.character(o[[batch_col]][, 1]), sep = "_")
  if (!"percent.mt" %in% colnames(o@meta.data) ||
      all(is.na(o$percent.mt)) ||
      (is.numeric(o$percent.mt) && max(o$percent.mt, na.rm = TRUE) == 0)) {
    mt_genes <- grep("^MT-", rownames(o), value = TRUE)
    if (length(mt_genes) >= 5) {
      o[["percent.mt"]] <- PercentageFeatureSet(o, pattern = "^MT-")
      cat(ds, "recomputed percent.mt, n MT genes", length(mt_genes), "\n")
    } else {
      o$percent.mt <- 0
      cat(ds, "no MT- genes, skip mt filter\n")
    }
  }
  n0 <- ncol(o)
  keep <- o$nFeature_RNA >= min_feat & o$nFeature_RNA <= max_feat &
    (is.na(o$percent.mt) | o$percent.mt < max_mt)
  o <- subset(o, cells = colnames(o)[keep])
  cat("QC", ds, n0, "->", ncol(o), "batches", length(unique(o$sample_batch)), "\n")
  saveRDS(o, dest)
  cat("SAVED", dest, "\n")
  rm(o); gc()
  dest
}

prep_one("GSE314596",
         file.path(base, "GSE314596_integrated_annotated.rds"),
         batch_col = "sampleID", min_feat = 300, max_feat = 8000, max_mt = 20)
prep_one("GSE131778",
         file.path(base, "GSE131778_merged_raw.rds"),
         batch_col = "library", min_feat = 400, max_feat = 6000, max_mt = 15)
prep_one("GSE198750",
         file.path(base, "GSE198750_coronary_raw.rds"),
         batch_col = "sample_gsm", min_feat = 400, max_feat = 7000, max_mt = 15)
prep_one("GSE317680",
         file.path(base, "GSE317680", "GSE317680_scobjectpub.rds"),
         batch_col = "Sample", min_feat = 400, max_feat = 7000, max_mt = 15)

cat("MERGE\n")
objs <- lapply(c("GSE314596", "GSE131778", "GSE198750", "GSE317680"), function(ds) {
  readRDS(slim_path(ds))
})
shared <- Reduce(intersect, lapply(objs, rownames))
cat("shared genes", length(shared), "\n")
objs <- lapply(objs, function(o) o[shared, ])
merged <- merge(objs[[1]], y = objs[2:4], add.cell.ids = c("GSE314596", "GSE131778", "GSE198750", "GSE317680"))
rm(objs); gc()
DefaultAssay(merged) <- "RNA"
if (inherits(merged[["RNA"]], "Assay5") && length(Layers(merged, assay = "RNA")) > 1) {
  merged <- JoinLayers(merged, assay = "RNA")
}
cat("merged cells", ncol(merged), "\n")
print(table(merged$dataset))
print(length(unique(merged$sample_batch)))

merged <- NormalizeData(merged, verbose = FALSE)
merged <- FindVariableFeatures(merged, selection.method = "vst", nfeatures = 3000, verbose = FALSE)
merged <- ScaleData(merged, verbose = FALSE)
merged <- RunPCA(merged, npcs = 40, verbose = FALSE)
cat("HARMONY\n")
merged <- RunHarmony(merged, group.by.vars = "sample_batch", max_iter = 20, verbose = TRUE)
merged <- RunUMAP(merged, reduction = "harmony", dims = 1:30, verbose = FALSE)
merged <- FindNeighbors(merged, reduction = "harmony", dims = 1:30, verbose = FALSE)
merged <- FindClusters(merged, resolution = 0.6, verbose = FALSE)
cat("clusters", length(unique(Idents(merged))), "\n")
print(table(Idents(merged)))
print(table(Idents(merged), merged$dataset))

saveRDS(merged, file.path(out, "objects", "atlas_integrated.rds"))
cat("SAVED atlas_integrated.rds\n")

# cluster marker percent table
data <- GetAssayData(merged, assay = "RNA", layer = "data")
genes <- c(
  "CD3D", "CD3E", "CD3G", "TRAC", "CD8A", "CD4",
  "MS4A1", "CD79A", "JCHAIN", "MZB1",
  "CD68", "C1QA", "LYZ", "CSF1R", "FCGR3A", "CD14",
  "FCER1A", "CD1C", "CLEC9A",
  "TPSAB1", "CPA3", "KIT",
  "PECAM1", "VWF", "CLDN5", "EMCN",
  "MYH11", "ACTA2", "TAGLN", "CNN1",
  "DCN", "LUM", "COL1A1", "PDGFRA",
  "RGS5", "PDGFRB", "KCNJ8",
  "NRXN1", "S100B", "PLP1",
  "GNLY", "NKG7", "NCAM1", "KLRF1", "NCR1",
  "MKI67", "TOP2A", "HBB", "PPBP"
)
present <- intersect(genes, rownames(data))
cls <- as.character(sort(unique(as.integer(as.character(Idents(merged))))))
pct <- function(g, cells) {
  if (!g %in% present) return(NA_real_)
  round(100 * mean(data[g, cells] > 0), 1)
}
marker_tab <- do.call(rbind, lapply(cls, function(cl) {
  cells <- colnames(merged)[as.character(Idents(merged)) == cl]
  rec <- data.frame(cluster = cl, n = length(cells), stringsAsFactors = FALSE)
  for (g in genes) rec[[gsub("-", ".", g)]] <- pct(g, cells)
  rec
}))
write.csv(marker_tab, file.path(out, "results", "tables", "atlas_cluster_markers.csv"), row.names = FALSE)

assign_major <- function(r) {
  na0 <- function(x) if (is.null(x) || length(x) == 0 || is.na(x)) 0 else x
  cd3 <- max(na0(r$CD3D), na0(r$CD3E))
  ms4 <- na0(r$MS4A1); cd79 <- na0(r$CD79A); jch <- na0(r$JCHAIN)
  cd68 <- na0(r$CD68); c1qa <- na0(r$C1QA); lyz <- na0(r$LYZ)
  pecam <- na0(r$PECAM1); vwf <- na0(r$VWF)
  myh <- na0(r$MYH11); acta <- na0(r$ACTA2); tagln <- na0(r$TAGLN)
  dcn <- na0(r$DCN); lum <- na0(r$LUM); col1 <- na0(r$COL1A1)
  rgs5 <- na0(r$RGS5)
  gnly <- na0(r$GNLY); ncam <- na0(r$NCAM1); klrf <- na0(r$KLRF1)
  tps <- na0(r$TPSAB1); cpa <- na0(r$CPA3); kit <- na0(r$KIT)
  mki <- na0(r$MKI67); hbb <- na0(r$HBB); ppbp <- na0(r$PPBP)
  nrxn <- na0(r$NRXN1); s100b <- na0(r$S100B)
  fcer <- na0(r$FCER1A); cd1c <- na0(r$CD1C)
  if (hbb >= 50 && cd3 < 40 && pecam < 30 && myh < 30) return("RBC")
  if (ppbp >= 40 && cd3 < 30) return("Platelet")
  if (tps >= 30 || (cpa >= 25 && kit >= 20)) return("Mast")
  if (ms4 >= 30 && cd79 >= 20) return("B")
  if (jch >= 40 && ms4 < 20) return("Plasma")
  if (cd3 >= 40) {
    if (gnly >= 50 && na0(r$CD3D) < 25) return("NK")
    return("T")
  }
  if ((gnly >= 40 && ncam >= 15 && cd3 < 25) || (klrf >= 20 && cd3 < 25 && gnly >= 30)) return("NK")
  if (cd68 >= 30 || c1qa >= 30 || (lyz >= 40 && pecam < 20 && dcn < 20)) {
    if (fcer >= 25 || cd1c >= 25) return("DC")
    return("Myeloid")
  }
  if (fcer >= 30 || cd1c >= 30) return("DC")
  if (pecam >= 30 || vwf >= 25) return("EC")
  if (myh >= 30 || (acta >= 40 && tagln >= 30 && dcn < 40)) return("SMC")
  if (rgs5 >= 30 && dcn < 30) return("Pericyte")
  if (dcn >= 30 || lum >= 30 || col1 >= 40) return("Fibroblast")
  if (nrxn >= 20 || (s100b >= 30 && pecam < 20 && cd3 < 20)) return("Neuron")
  if (mki >= 25) return("Cycling")
  "Unassigned"
}

labs <- sapply(seq_len(nrow(marker_tab)), function(i) assign_major(marker_tab[i, ]))
marker_tab$major_type <- unname(labs)
write.csv(marker_tab, file.path(out, "results", "tables", "atlas_cluster_annotation.csv"), row.names = FALSE)
map <- setNames(marker_tab$major_type, as.character(marker_tab$cluster))
merged$major_type <- unname(map[as.character(Idents(merged))])
print(table(merged$major_type, useNA = "ifany"))
print(table(merged$major_type, merged$dataset))

write.csv(as.data.frame.matrix(table(merged$major_type, merged$dataset)),
          file.path(out, "results", "tables", "atlas_major_x_dataset.csv"))
saveRDS(merged, file.path(out, "objects", "atlas_major_annotated.rds"))
cat("SAVED atlas_major_annotated.rds\n")

png(file.path(out, "results", "figures", "FigA_atlas_major_UMAP.png"), width = 1600, height = 1100, res = 140)
print(DimPlot(merged, reduction = "umap", group.by = "major_type", label = TRUE, repel = TRUE, pt.size = 0.1) +
        ggtitle("Coronary atlas major types (Harmony, sample batch)"))
dev.off()
png(file.path(out, "results", "figures", "FigA_atlas_dataset_UMAP.png"), width = 1600, height = 1100, res = 140)
print(DimPlot(merged, reduction = "umap", group.by = "dataset", pt.size = 0.1) +
        ggtitle("Coronary atlas by dataset"))
dev.off()
cat("ATLAS_MAJOR_DONE\n")

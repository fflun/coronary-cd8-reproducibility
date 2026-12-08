suppressMessages(library(Seurat))
suppressMessages(library(harmony))
base <- "/home/data/t130627/coronary_Tcell"
set.seed(42)

# ---------- load all 4 datasets ----------
obj131 <- readRDS(file.path(base, "GSE131778_merged_raw.rds"))
obj198 <- readRDS(file.path(base, "GSE198750_coronary_raw.rds"))
obj317 <- readRDS(file.path(base, "GSE317680", "GSE317680_scobjectpub.rds"))
obj184 <- readRDS(file.path(base, "GSE184073_merged_raw.rds"))

# unify metadata: dataset, condition, condition_detail
obj131$dataset <- "GSE131778"; obj131$condition <- "CAD"; obj131$condition_detail <- "atherosclerosis"
obj198$dataset <- "GSE198750"; obj198$condition <- "Normal"; obj198$condition_detail <- "nondiseased_reference"
obj184$dataset <- "GSE184073"
obj317$dataset <- "GSE317680"; obj317$condition_detail <- obj317$Condition

# library/batch id per dataset
obj131$batch <- paste0("GSE131778_", obj131$library)
obj198$batch <- paste0("GSE198750_", obj198$sample_gsm)
obj317$batch <- paste0("GSE317680_", obj317$Sample)
obj184$batch <- paste0("GSE184073_", obj184$sample_gsm)

# QC filter: min.features 500, max 25000, mt < 30
qc <- function(o) {
  o[["percent.mt"]] <- PercentageFeatureSet(o, pattern="^MT-")
  o <- subset(o, subset = nFeature_RNA > 500 & nFeature_RNA < 25000 & percent.mt < 30)
  o
}
obj131 <- qc(obj131); obj198 <- qc(obj198); obj184 <- qc(obj184)
cat("after QC: 131778 =", ncol(obj131), " 198750 =", ncol(obj198), " 184073 =", ncol(obj184), "\n")

# merge
obj <- merge(obj131, y = list(obj198, obj317, obj184))
cat("MERGED total:", ncol(obj), "cells\n")
print(table(obj$dataset))
print(table(obj$condition))
print(table(obj$condition_detail))

# ---------- standard pipeline ----------
obj <- NormalizeData(obj, verbose=FALSE)
obj <- FindVariableFeatures(obj, selection.method="vst", nfeatures=3000, verbose=FALSE)
obj <- ScaleData(obj, verbose=FALSE)
obj <- RunPCA(obj, npcs=50, verbose=FALSE)

# Harmony on batch
obj <- RunHarmony(obj, group.by.vars="batch", max_iter=30, verbose=FALSE)

# UMAP + clustering
obj <- RunUMAP(obj, reduction="harmony", dims=1:50, verbose=FALSE)
obj <- FindNeighbors(obj, reduction="harmony", dims=1:50, verbose=FALSE)
obj <- FindClusters(obj, resolution=1.2, verbose=FALSE)
cat("clusters:", length(unique(Idents(obj))), "\n")

# save
saveRDS(obj, file.path(base, "four_dataset_integrated.rds"))
cat("SAVED four_dataset_integrated.rds\n")

# cluster x dataset / condition summary
tab1 <- table(Idents(obj), obj$dataset)
write.csv(as.data.frame.matrix(tab1), file.path(base, "cluster_x_dataset.csv"))
tab2 <- table(Idents(obj), obj$condition)
write.csv(as.data.frame.matrix(tab2), file.path(base, "cluster_x_condition.csv"))
cat("TABLES SAVED\n")
cat("INTEGRATION_DONE\n")

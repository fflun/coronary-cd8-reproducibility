#!/usr/bin/env Rscript
options(stringsAsFactors = FALSE)
suppressPackageStartupMessages({library(Seurat); library(Matrix)})
base <- "/home/data/t130627/mouse_aorta_meta_atlas/google38_flash_a1"
obj_dir <- file.path(base, "results/objects")
files <- c(
  "cohort_wang2023_qc.rds",
  "cohort_lavillegrand2024_qc.rds",
  "cohort_slenders2022_qc.rds",
  "cohort_cochain2018_qc.rds",
  "cohort_winkels2018_qc.rds"
)
for (f in files) {
  p <- file.path(obj_dir, f)
  o <- readRDS(p)
  cat("OBJECT", f, "dims", nrow(o), ncol(o), "assays", paste(Assays(o), collapse=","), "\n")
  cat("META", paste(colnames(o@meta.data), collapse="|"), "\n")
  cat("FEATURES", paste(head(rownames(o), 5), collapse="|"), "...", paste(tail(rownames(o), 5), collapse="|"), "\n")
  cat("CANONICAL", paste(intersect(c("Cd3d","Cd3e","Cd3g","Trac","Cd8a","Cd8b1","Cd4","Trdc","Trgc1","Trgc2","Foxp3","Il2ra","Nkg7","Klrb1c","Lyz2","Tyrobp","Lst1","Mki67","Top2a"), rownames(o)), collapse="|"), "\n")
  for (a in Assays(o)) {
    cat("ASSAY", a, "features", nrow(o[[a]]), "layers", paste(Layers(o, assay=a), collapse="|"), "\n")
    if (a != "RNA") cat("ASSAY_FEATURES", a, paste(head(rownames(o[[a]]), 30), collapse="|"), "\n")
  }
  if ("dataset" %in% colnames(o@meta.data)) cat("DATASET", paste(unique(o$dataset), collapse="|"), "\n")
  if ("biological_unit" %in% colnames(o@meta.data)) cat("UNITS", length(unique(o$biological_unit)), paste(head(unique(o$biological_unit), 10), collapse="|"), "\n")
  cat("NCOUNTS_SUMMARY", paste(quantile(o$nCount_RNA, c(0, .5, .9, .99, 1), na.rm=TRUE), collapse="|"), "\n")
  cat("NFEATURES_SUMMARY", paste(quantile(o$nFeature_RNA, c(0, .5, .9, .99, 1), na.rm=TRUE), collapse="|"), "\n")
  rm(o); gc()
}
cat("SHARED_NATIVE_INTERSECTION\n")
objs <- lapply(files, function(f) readRDS(file.path(obj_dir, f)))
shared <- Reduce(intersect, lapply(objs, rownames))
cat("SHARED_N", length(shared), "\n")
for (g in c("Cd3d","Cd3e","Cd3g","Trac","Cd8a","Cd8b1","Cd4","Trdc","Trgc1","Trgc2","Foxp3","Il2ra","Nkg7","Klrb1c","Lyz2","Tyrobp","Lst1","Mki67","Top2a")) cat(g, paste(vapply(objs, function(o) g %in% rownames(o), logical(1)), collapse="|"), "shared", g %in% shared, "\n")
q <- read.csv(file.path(base,"results/tables/mouse_aorta_meta_atlas_A1_qc_metrics.csv"), stringsAsFactors=FALSE)
print(q)
rm(objs); gc()

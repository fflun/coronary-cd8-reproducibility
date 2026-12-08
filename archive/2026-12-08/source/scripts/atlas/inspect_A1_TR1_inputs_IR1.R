#!/usr/bin/env Rscript
options(stringsAsFactors = FALSE, width = 220)
 suppressPackageStartupMessages(library(Seurat))
base <- "/home/data/t130627/mouse_aorta_meta_atlas/google38_flash_a1"
obj_files <- c("cohort_wang2023_qc.rds", "cohort_lavillegrand2024_qc.rds", "cohort_slenders2022_qc.rds", "cohort_cochain2018_qc.rds", "cohort_winkels2018_qc.rds")
ds <- c("Wang2023", "Lavillegrand2024", "Slenders2022", "Cochain2018", "Winkels2018")
for (i in seq_along(obj_files)) {
  x <- readRDS(file.path(base, "results", "objects", obj_files[i]))
  cat("DATASET", ds[i], "CLASS", paste(class(x), collapse = ","), "CELLS", ncol(x), "GENES", nrow(x), "ASSAYS", paste(names(x@assays), collapse = "|"), "LAYERS", paste(Layers(x, assay = "RNA"), collapse = "|"), "\n")
  cat("META_COLS", paste(colnames(x@meta.data), collapse = "|"), "\n")
  for (nm in colnames(x@meta.data)) {
    z <- x@meta.data[[nm]]
    if (is.factor(z) || is.character(z)) {
      u <- unique(as.character(z))
      if (length(u) <= 25L) cat("META_LEVELS", nm, paste(sort(u), collapse = "|"), "\n")
    }
  }
  if (length(Layers(x, assay = "RNA")) > 0) {
    ct <- LayerData(x, assay = "RNA", layer = "counts")
    cat("COUNTS_DIM", nrow(ct), ncol(ct), "\n")
  }
}
for (obj_path in c(file.path(base, "results", "A1_TR1_v6", "objects", "mouse_aorta_meta_atlas_A1_TR1_reviewed_T_cells_v1.rds"), file.path(base, "results", "A1_TR1_v6", "objects", "mouse_aorta_meta_atlas_A1_TR1_reviewed_CD8_cells_v1.rds"))) {
  x <- readRDS(obj_path)
  cat("V6_OBJECT", obj_path, "CELLS", ncol(x), "GENES", nrow(x), "ASSAYS", paste(names(x@assays), collapse = "|"), "META_COLS", paste(colnames(x@meta.data), collapse = "|"), "\n")
  for (nm in colnames(x@meta.data)) {
    z <- x@meta.data[[nm]]
    if (is.factor(z) || is.character(z)) {
      u <- unique(as.character(z))
      if (length(u) <= 25L) cat("V6_LEVELS", nm, paste(sort(u), collapse = "|"), "\n")
    }
  }
}

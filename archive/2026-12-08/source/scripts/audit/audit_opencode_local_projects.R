source("config/paths.R")
suppressPackageStartupMessages(library(Seurat))

## Read-only local audit for the OpenCode-generated T-cell annotation objects.
## The large RDS files stay on D:. Compact audit summaries are written to tmp/.

workspace <- "C:/Users/CYZ20/Documents/单细胞测序"
out_dir <- file.path(workspace, "tmp", "local_project_audit")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

write_section <- function(title, x, con) {
  cat("\n===== ", title, " =====\n", sep = "", file = con, append = TRUE)
  capture.output(x, file = con, append = TRUE)
}

summarize_object <- function(path, prefix) {
  con <- file.path(out_dir, paste0(prefix, "_summary.txt"))
  if (file.exists(con)) file.remove(con)
  t0 <- Sys.time()
  obj <- readRDS(path)
  cat("path: ", path, "\n", sep = "", file = con)
  cat("class: ", paste(class(obj), collapse = ","), "\n", sep = "", file = con, append = TRUE)
  cat("dim: ", paste(dim(obj), collapse = " x "), "\n", sep = "", file = con, append = TRUE)
  cat("load_min: ", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 2), "\n", sep = "", file = con, append = TRUE)
  cat("default_assay: ", DefaultAssay(obj), "\n", sep = "", file = con, append = TRUE)
  cat("assays: ", paste(Assays(obj), collapse = ","), "\n", sep = "", file = con, append = TRUE)
  cat("reductions: ", paste(Reductions(obj), collapse = ","), "\n", sep = "", file = con, append = TRUE)
  cat("graphs: ", paste(Graphs(obj), collapse = ","), "\n", sep = "", file = con, append = TRUE)
  cat("meta_cols: ", paste(colnames(obj@meta.data), collapse = ","), "\n", sep = "", file = con, append = TRUE)

  table_fields <- c(
    "sampleID", "orig.ident", "dataset", "condition", "condition_detail", "batch",
    "HF", "Disease", "Stent", "Level_nature2016", "Individual", "tech",
    "cell.type", "celltype", "subtype8", "seurat_clusters"
  )
  for (nm in table_fields) {
    if (nm %in% colnames(obj@meta.data)) {
      write_section(paste0("table_", nm), table(obj@meta.data[[nm]], useNA = "ifany"), con)
    }
  }

  if ("subtype8" %in% colnames(obj@meta.data)) {
    cl <- as.character(Idents(obj))
    lab <- as.character(obj$subtype8)
    write.csv(
      as.data.frame.matrix(table(cl, lab, useNA = "ifany")),
      file.path(out_dir, paste0(prefix, "_cluster_x_subtype.csv"))
    )
    split_fields <- c(
      "sampleID", "orig.ident", "dataset", "condition", "condition_detail",
      "HF", "Disease", "Stent", "Level_nature2016", "Individual", "tech"
    )
    for (nm in split_fields) {
      if (nm %in% colnames(obj@meta.data)) {
        write.csv(
          as.data.frame.matrix(table(obj@meta.data[[nm]], lab, useNA = "ifany")),
          file.path(out_dir, paste0(prefix, "_", nm, "_x_subtype.csv"))
        )
      }
    }
  }

  if (all(c("sampleID", "HF", "Disease", "Stent") %in% colnames(obj@meta.data))) {
    clinical_cols <- c(
      "sampleID", "HF", "Disease", "Stent",
      intersect(c("Age", "Sex", "Race"), colnames(obj@meta.data))
    )
    md <- unique(obj@meta.data[, clinical_cols, drop = FALSE])
    write.csv(md, file.path(out_dir, paste0(prefix, "_sample_metadata_unique.csv")), row.names = FALSE)
    write_section("sample_metadata_duplicate_sampleID", table(md$sampleID), con)
  }

  if (all(c("Individual", "Level_nature2016", "tech") %in% colnames(obj@meta.data))) {
    donor_cols <- c(
      "Individual", "Level_nature2016", "tech",
      intersect(c("position", "Process_nature2016", "sample_gsm"), colnames(obj@meta.data))
    )
    md <- unique(obj@meta.data[, donor_cols, drop = FALSE])
    write.csv(md, file.path(out_dir, paste0(prefix, "_individual_metadata_unique.csv")), row.names = FALSE)
  }

  if ("subtype8" %in% colnames(obj@meta.data)) {
    DefaultAssay(obj) <- "RNA"
    data <- GetAssayData(obj, assay = "RNA", layer = "data")
    markers <- unique(c(
      "PTPRC", "CD3D", "CD3E", "TRAC", "CD4", "CD8A", "CD8B",
      "TRDC", "TRGC1", "TRGC2", "TRAV1-2", "SLC4A10",
      "FOXP3", "IL2RA", "CTLA4", "CCR7", "TCF7", "LEF1", "SELL", "IL7R", "LTB",
      "GZMK", "GZMB", "GZMH", "CCL5", "NKG7", "GNLY", "PRF1", "FGFBP2", "KLRD1",
      "MKI67", "TOP2A", "JCHAIN", "MS4A1", "CD14", "LYZ", "FCGR3A", "CD68", "NCAM1"
    ))
    present <- intersect(markers, rownames(data))
    labs <- levels(droplevels(obj$subtype8))
    res <- do.call(rbind, lapply(labs, function(lab) {
      cells <- colnames(obj)[as.character(obj$subtype8) == lab]
      pct <- Matrix::rowMeans(data[present, cells, drop = FALSE] > 0) * 100
      avg <- Matrix::rowMeans(data[present, cells, drop = FALSE])
      data.frame(
        subtype = lab, n = length(cells), marker = present,
        pct = round(pct, 3), avg = round(avg, 5), row.names = NULL
      )
    }))
    write.csv(res, file.path(out_dir, paste0(prefix, "_subtype_marker_profile.csv")), row.names = FALSE)
  }

  rm(obj)
  invisible(gc())
}

summarize_object("data/objects/GSE314596_TCells_annotated.rds", "GSE314596")
summarize_object("data/objects/GSE218166_TCells_annotated.rds", "GSE218166")
summarize_object("data/objects/four_ds_TCells_annotated.rds", "four_ds_TCells")

cat("AUDIT_OBJECT_SUMMARY_DONE\n")

suppressPackageStartupMessages(library(Seurat))
suppressPackageStartupMessages(library(Matrix))
source("paths_server.R")

marker_sets <- list(
  T = c("CD3D", "CD3E", "CD3G", "TRAC", "TRBC1", "TRBC2", "CD2"),
  B = c("MS4A1", "CD79A", "CD74", "HLA-DRA", "CD37"),
  Myeloid = c("LYZ", "LST1", "S100A8", "S100A9", "FCGR3A", "CD68", "CTSS"),
  NK = c("NKG7", "GNLY", "KLRD1", "NCAM1"),
  Endothelial = c("PECAM1", "VWF", "CLDN5", "EMCN"),
  Stromal = c("ACTA2", "MYH11", "COL1A1", "DCN", "LUM")
)

score_lineages_v2 <- function(object) {
  if (inherits(object[["RNA"]], "Assay5") && length(Layers(object, assay = "RNA")) > 1) {
    object <- JoinLayers(object)
  }
  data <- GetAssayData(object, assay = "RNA", layer = "data")
  out <- data.frame(row.names = colnames(object))
  for (nm in names(marker_sets)) {
    genes <- intersect(marker_sets[[nm]], rownames(data))
    if (length(genes) == 0) {
      out[[paste0("score_", nm)]] <- 0
    } else {
      out[[paste0("score_", nm)]] <- Matrix::colMeans(data[genes, , drop = FALSE] > 0)
    }
  }
  out$max_nonT <- apply(out[, paste0("score_", c("B", "Myeloid", "NK", "Endothelial", "Stromal")), drop = FALSE], 1, max)
  out$t_identity <- out$score_T
  # v2: NK markers (NKG7/GNLY) are natively high in cytotoxic CD8;
  # the exclusion flag is based on insufficient T identity only.
  out$contamination_flag <- out$t_identity < 0.2
  out
}

labels <- c("GSE314596_TCells", "GSE184073_CD45plus", "GSE196943_Tenriched",
            "GSE218166_TCells", "four_dataset_TCells")

summary_rows <- list()
for (lab in labels) {
  aud_file <- file.path(paths$objects, paste0(lab, "_doublet_audited.rds"))
  if (!file.exists(aud_file)) {
    cat(lab, "MISSING\n")
    next
  }
  obj <- readRDS(aud_file)
  scores <- score_lineages_v2(obj)
  stopifnot(identical(rownames(scores), colnames(obj)))
  obj$t_identity <- scores$t_identity
  obj$contamination_flag_v2 <- scores$contamination_flag
  obj$contamination_method <- "lineage_T_identity_v2_exploratory"
  keep <- (obj$doublet_call == "Singlet") & !obj$contamination_flag_v2
  obj$filtered_keep_v2 <- keep
  saveRDS(obj, aud_file)
  clean <- subset(obj, cells = colnames(obj)[keep])
  saveRDS(clean, file.path(paths$objects, paste0(lab, "_clean_singlets.rds")))
  write.csv(scores, file.path(paths$tables, paste0(lab, "_contamination_scores_v2.csv")), row.names = FALSE)
  summary_rows[[lab]] <- data.frame(
    dataset = lab,
    n_input = ncol(obj),
    n_doublet = sum(obj$doublet_call == "Doublet"),
    n_singlet = sum(obj$doublet_call == "Singlet"),
    n_flag_lowT = sum(obj$contamination_flag_v2),
    n_keep = sum(keep),
    n_removed = sum(!keep)
  )
  cat(lab, ": keep", sum(keep), "of", ncol(obj), "\n")
}

audit <- do.call(rbind, summary_rows)
write.csv(audit, file.path(paths$tables, "doublet_pipeline_summary_v2.csv"), row.names = FALSE)
cat("\n=== doublet pipeline summary v2 ===\n")
print(audit)
cat("KEEP_FIX_DONE\n")

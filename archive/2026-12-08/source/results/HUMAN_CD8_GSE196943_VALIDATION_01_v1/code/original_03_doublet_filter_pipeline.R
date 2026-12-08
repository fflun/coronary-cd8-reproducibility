suppressPackageStartupMessages(library(Seurat))
suppressPackageStartupMessages(library(Matrix))
suppressPackageStartupMessages(library(fields))
suppressPackageStartupMessages(library(DoubletFinder))
source("paths_server.R")

set.seed(20260814)

# ---------- Seurat v5-compatible DoubletFinder core functions ----------
# Reimplemented from DoubletFinder 2.0.6 (McGinnis et al. 2019) with
# GetAssayData(slot=...) replaced by LayerData(..., layer="counts").

df_param_sweep_v5 <- function(seu, PCs = 1:10, sct = FALSE, num.cores = 1) {
  pK <- c(0.0005, 0.001, 0.005, seq(0.01, 0.3, by = 0.01))
  pN <- seq(0.05, 0.3, by = 0.05)
  min.cells <- round(nrow(seu@meta.data) / (1 - 0.05) - nrow(seu@meta.data))
  pK.test <- round(pK * min.cells)
  pK <- pK[which(pK.test >= 1)]
  counts <- LayerData(seu, assay = "RNA", layer = "counts")
  if (nrow(seu@meta.data) > 10000) {
    real.cells <- rownames(seu@meta.data)[sample(1:nrow(seu@meta.data), 10000, replace = FALSE)]
    data <- counts[, real.cells, drop = FALSE]
    n.real.cells <- ncol(data)
  } else {
    real.cells <- rownames(seu@meta.data)
    data <- counts
    n.real.cells <- ncol(data)
  }
  sweep.res.list <- list()
  list.ind <- 0
  for (n in seq_along(pN)) {
    cat("  sweep pN =", pN[n], "\n")
    n_doublets <- round(n.real.cells / (1 - pN[n]) - n.real.cells)
    real.cells1 <- sample(real.cells, n_doublets, replace = TRUE)
    real.cells2 <- sample(real.cells, n_doublets, replace = TRUE)
    doublets <- (data[, real.cells1, drop = FALSE] + data[, real.cells2, drop = FALSE]) / 2
    colnames(doublets) <- paste0("X", seq_len(n_doublets))
    data_wdoublets <- cbind(data, doublets)
    seu_wdoublets <- CreateSeuratObject(counts = data_wdoublets)
    seu_wdoublets <- NormalizeData(seu_wdoublets, verbose = FALSE)
    seu_wdoublets <- FindVariableFeatures(seu_wdoublets, selection.method = "vst",
                                          nfeatures = 2000, verbose = FALSE)
    seu_wdoublets <- ScaleData(seu_wdoublets, verbose = FALSE)
    seu_wdoublets <- RunPCA(seu_wdoublets, features = VariableFeatures(seu_wdoublets),
                            npcs = length(PCs), verbose = FALSE)
    nCells <- nrow(seu_wdoublets@meta.data)
    pca.coord <- seu_wdoublets@reductions$pca@cell.embeddings[, PCs, drop = FALSE]
    rm(seu_wdoublets); gc()
    dist.mat <- fields::rdist(pca.coord)[, 1:n.real.cells]
    for (i in seq_len(n.real.cells)) dist.mat[, i] <- order(dist.mat[, i])
    ind <- round(nCells * max(pK)) + 5
    dist.mat <- dist.mat[1:ind, , drop = FALSE]
    for (k in seq_along(pK)) {
      pk.temp <- round(nCells * pK[k])
      pANN <- as.data.frame(matrix(0L, nrow = n.real.cells, ncol = 1))
      colnames(pANN) <- "pANN"
      rownames(pANN) <- real.cells
      for (i in seq_len(n.real.cells)) {
        neighbors <- dist.mat[2:(pk.temp + 1), i]
        pANN$pANN[i] <- length(which(neighbors > n.real.cells)) / pk.temp
      }
      list.ind <- list.ind + 1
      sweep.res.list[[list.ind]] <- pANN
    }
  }
  name.vec <- NULL
  for (j in seq_along(pN)) name.vec <- c(name.vec, paste("pN", pN[j], "pK", pK, sep = "_"))
  names(sweep.res.list) <- name.vec
  sweep.res.list
}

df_doublet_v5 <- function(seu, PCs, pN = 0.25, pK, nExp, sct = FALSE) {
  counts <- LayerData(seu, assay = "RNA", layer = "counts")
  real.cells <- rownames(seu@meta.data)
  data <- counts[, real.cells, drop = FALSE]
  n_real.cells <- length(real.cells)
  n_doublets <- round(n_real.cells / (1 - pN) - n_real.cells)
  cat("  creating", n_doublets, "artificial doublets\n")
  real.cells1 <- sample(real.cells, n_doublets, replace = TRUE)
  real.cells2 <- sample(real.cells, n_doublets, replace = TRUE)
  doublets <- (data[, real.cells1, drop = FALSE] + data[, real.cells2, drop = FALSE]) / 2
  colnames(doublets) <- paste0("X", seq_len(n_doublets))
  data_wdoublets <- cbind(data, doublets)
  seu_wdoublets <- CreateSeuratObject(counts = data_wdoublets)
  seu_wdoublets <- NormalizeData(seu_wdoublets, verbose = FALSE)
  seu_wdoublets <- FindVariableFeatures(seu_wdoublets, selection.method = "vst",
                                        nfeatures = 2000, verbose = FALSE)
  seu_wdoublets <- ScaleData(seu_wdoublets, verbose = FALSE)
  seu_wdoublets <- RunPCA(seu_wdoublets, features = VariableFeatures(seu_wdoublets),
                          npcs = length(PCs), verbose = FALSE)
  pca.coord <- seu_wdoublets@reductions$pca@cell.embeddings[, PCs, drop = FALSE]
  nCells <- nrow(seu_wdoublets@meta.data)
  rm(seu_wdoublets); gc()
  dist.mat <- fields::rdist(pca.coord)
  k <- round(nCells * pK)
  pANN <- as.data.frame(matrix(0L, nrow = n_real.cells, ncol = 1))
  rownames(pANN) <- real.cells
  colnames(pANN) <- "pANN"
  for (i in seq_len(n_real.cells)) {
    neighbors <- order(dist.mat[, i])
    neighbors <- neighbors[2:(k + 1)]
    pANN$pANN[i] <- length(which(neighbors > n_real.cells)) / k
  }
  classifications <- rep("Singlet", n_real.cells)
  classifications[order(pANN$pANN[1:n_real.cells], decreasing = TRUE)[1:nExp]] <- "Doublet"
  seu@meta.data[, paste0("pANN_", pN, "_", pK, "_", nExp)] <- pANN[rownames(seu@meta.data), 1]
  seu@meta.data[, paste0("DF.classifications_", pN, "_", pK, "_", nExp)] <- classifications
  seu
}

df_summarize <- get("summarizeSweep", asNamespace("DoubletFinder"))
df_find_pk <- get("find.pK", asNamespace("DoubletFinder"))
df_model_homotypic <- get("modelHomotypic", asNamespace("DoubletFinder"))

drop_graphs <- function(object) {
  for (g in Graphs(object)) {
    if (!is.null(object[[g]])) object[[g]] <- NULL
  }
  object
}

marker_sets <- list(
  T = c("CD3D", "CD3E", "CD3G", "TRAC", "TRBC1", "TRBC2", "CD2"),
  B = c("MS4A1", "CD79A", "CD74", "HLA-DRA", "CD37"),
  Myeloid = c("LYZ", "LST1", "S100A8", "S100A9", "FCGR3A", "CD68", "CTSS"),
  NK = c("NKG7", "GNLY", "KLRD1", "NCAM1"),
  Endothelial = c("PECAM1", "VWF", "CLDN5", "EMCN"),
  Stromal = c("ACTA2", "MYH11", "COL1A1", "DCN", "LUM")
)

score_lineages <- function(object) {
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
  out$contamination_flag <- out$t_identity < 0.2 | out$max_nonT >= 0.4
  out
}

prepare_for_df <- function(object, label) {
  DefaultAssay(object) <- "RNA"
  if (inherits(object[["RNA"]], "Assay5") && length(Layers(object, assay = "RNA")) > 1) {
    object <- JoinLayers(object)
  }
  object <- NormalizeData(object, verbose = FALSE)
  object <- FindVariableFeatures(object, nfeatures = 2000, verbose = FALSE)
  object <- ScaleData(object, features = VariableFeatures(object), verbose = FALSE)
  object <- RunPCA(object, npcs = 20, verbose = FALSE)
  object <- FindNeighbors(object, reduction = "pca", dims = 1:20, verbose = FALSE)
  object <- FindClusters(object, resolution = 0.4, verbose = FALSE)
  cat(label, "prepared:", ncol(object), "cells\n")
  object
}

run_doubletfinder <- function(object, label, expected_rate = 0.075) {
  object <- prepare_for_df(object, label)
  sweep <- df_param_sweep_v5(object, PCs = 1:20, sct = FALSE, num.cores = 1)
  sweep_stats <- df_summarize(sweep, GT = FALSE)
  bcmvn <- df_find_pk(sweep_stats)
  best <- which.max(bcmvn$BCmetric)
  pK <- as.numeric(as.character(bcmvn$pK[best]))
  if (!is.finite(pK)) pK <- 0.09
  homotypic <- df_model_homotypic(object$seurat_clusters)
  n_exp_raw <- max(1L, round(expected_rate * ncol(object)))
  n_exp_adj <- max(1L, round(n_exp_raw * (1 - homotypic)))
  object <- df_doublet_v5(object, PCs = 1:20, pN = 0.25, pK = pK, nExp = n_exp_adj, sct = FALSE)
  cls <- grep("^DF.classifications", colnames(object@meta.data), value = TRUE)
  if (length(cls) != 1) stop(label, ": DoubletFinder classification column not found")
  object$doublet_call <- as.character(object@meta.data[[cls]])
  object$doublet_method <- "DoubletFinder_2.0.6_v5_compat"
  object$doublet_pK <- pK
  object$doublet_expected_raw <- n_exp_raw
  object$doublet_expected_adjusted <- n_exp_adj
  object <- drop_graphs(object)
  audit <- data.frame(
    dataset = label,
    n_input = ncol(object),
    pK = pK,
    homotypic_prop = homotypic,
    expected_raw = n_exp_raw,
    expected_adjusted = n_exp_adj,
    n_doublet = sum(object$doublet_call == "Doublet"),
    n_singlet = sum(object$doublet_call == "Singlet")
  )
  list(object = object, audit = audit)
}

filter_t_contamination <- function(object, label) {
  scores <- score_lineages(object)
  scores$dataset <- label
  scores$doublet_call <- object$doublet_call
  scores$cell <- rownames(scores)
  keep <- object$doublet_call == "Singlet" & !scores$contamination_flag
  object$contamination_flag <- scores$contamination_flag[colnames(object)]
  object$contamination_method <- "lineage_marker_screen_exploratory"
  object$filtered_keep <- keep[colnames(object)]
  list(object = object, scores = scores, keep = keep)
}

save_result <- function(res, label) {
  res$object <- drop_graphs(res$object)
  stopifnot(length(res$keep) == ncol(res$object))
  saveRDS(res$object, file.path(paths$objects, paste0(label, "_doublet_audited.rds")))
  filtered <- subset(res$object, cells = colnames(res$object)[res$keep])
  saveRDS(filtered, file.path(paths$objects, paste0(label, "_clean_singlets.rds")))
  write.csv(res$scores, file.path(paths$tables, paste0(label, "_contamination_scores.csv")), row.names = FALSE)
  write.csv(data.frame(
    dataset = label,
    n_input = ncol(res$object),
    n_doublet = sum(res$object$doublet_call == "Doublet"),
    n_marker_flag = sum(res$scores$contamination_flag),
    n_keep = sum(res$keep),
    n_removed = sum(!res$keep)
  ), file.path(paths$tables, paste0(label, "_doublet_summary.csv")), row.names = FALSE)
  res
}

all_audit <- list()

# 1. GSE314596 T cells
gse314596 <- readRDS(paths$gse314596_t)
res <- run_doubletfinder(gse314596, "GSE314596_TCells")
all_audit[["GSE314596_TCells"]] <- save_result(filter_t_contamination(res$object, "GSE314596_TCells"), "GSE314596_TCells")

# 2. GSE184073 CD45+ sorted cohort
gse184073 <- readRDS(paths$gse184073)
res <- run_doubletfinder(gse184073, "GSE184073_CD45plus")
res$scores <- score_lineages(res$object)
stopifnot(identical(rownames(res$scores), colnames(res$object)))
res$keep <- (res$object$doublet_call == "Singlet") &
  (res$scores$t_identity >= 0.2) & !res$scores$contamination_flag
all_audit[["GSE184073_CD45plus"]] <- save_result(res, "GSE184073_CD45plus")

# 3. GSE196943 T-enriched matrix
cat("Loading GSE196943 counts matrix...\n")
dt <- data.table::fread(paths$gse196943_counts, sep = " ", header = TRUE, check.names = FALSE, nThread = 8)
genes <- make.unique(gsub('"', "", dt[[1]]))
dt[[1]] <- NULL
mat <- Matrix(as.matrix(dt), sparse = TRUE)
rownames(mat) <- genes
colnames(mat) <- make.unique(gsub('"', "", colnames(mat)))
gse196943 <- CreateSeuratObject(counts = mat, project = "GSE196943", min.cells = 3, min.features = 100)
gse196943$dataset <- "GSE196943"
gse196943$compartment <- ifelse(grepl("_blood$", colnames(gse196943)), "blood", "plaque")
gse196943$sample_label <- sub("^.*_([^_]+)_(plaque|blood)$", "\\1", colnames(gse196943))
saveRDS(gse196943, file.path(paths$objects, "GSE196943_raw_counts.rds"))
res <- run_doubletfinder(gse196943, "GSE196943_Tenriched")
res$scores <- score_lineages(res$object)
stopifnot(identical(rownames(res$scores), colnames(res$object)))
res$keep <- (res$object$doublet_call == "Singlet") &
  (res$scores$t_identity >= 0.2) & !res$scores$contamination_flag
all_audit[["GSE196943_Tenriched"]] <- save_result(res, "GSE196943_Tenriched")

# 4. Auxiliary checks
for (job in list(
  list(path = paths$gse218166_t, label = "GSE218166_TCells"),
  list(path = paths$four_t, label = "four_dataset_TCells")
)) {
  x <- readRDS(job$path)
  res <- run_doubletfinder(x, job$label, expected_rate = 0.075)
  all_audit[[job$label]] <- save_result(filter_t_contamination(res$object, job$label), job$label)
}

audit <- do.call(rbind, lapply(all_audit, function(x) x$audit))
write.csv(audit, file.path(paths$tables, "doublet_pipeline_summary.csv"), row.names = FALSE)
cat("\n=== doublet pipeline summary ===\n")
print(audit)
cat("DOUBLET_PIPELINE_DONE\n")

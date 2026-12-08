# Shared helpers for standalone per-dataset T annotation.
# Seurat 5 compatible DoubletFinder pieces from revision_v4/03.

suppressPackageStartupMessages({
  library(Seurat)
  library(Matrix)
})

join_rna <- function(object) {
  DefaultAssay(object) <- "RNA"
  if (inherits(object[["RNA"]], "Assay5") && length(Layers(object, assay = "RNA")) > 1) {
    object <- JoinLayers(object)
  }
  object
}

rna_data <- function(object) {
  object <- join_rna(object)
  GetAssayData(object, assay = "RNA", layer = "data")
}

df_param_sweep_v5 <- function(seu, PCs = 1:10, sct = FALSE, num.cores = 1) {
  pK <- c(0.0005, 0.001, 0.005, seq(0.01, 0.3, by = 0.01))
  pN <- seq(0.05, 0.3, by = 0.05)
  min.cells <- round(nrow(seu@meta.data) / (1 - 0.05) - nrow(seu@meta.data))
  pK.test <- round(pK * min.cells)
  pK <- pK[which(pK.test >= 1)]
  counts <- LayerData(seu, assay = "RNA", layer = "counts")
  if (nrow(seu@meta.data) > 10000) {
    real.cells <- rownames(seu@meta.data)[sample(seq_len(nrow(seu@meta.data)), 10000, replace = FALSE)]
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
    dist.mat <- fields::rdist(pca.coord)[, seq_len(n.real.cells)]
    for (i in seq_len(n.real.cells)) dist.mat[, i] <- order(dist.mat[, i])
    ind <- round(nCells * max(pK)) + 5
    dist.mat <- dist.mat[seq_len(ind), , drop = FALSE]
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
  k <- max(2L, round(nCells * pK))
  pANN <- as.data.frame(matrix(0L, nrow = n_real.cells, ncol = 1))
  rownames(pANN) <- real.cells
  colnames(pANN) <- "pANN"
  for (i in seq_len(n_real.cells)) {
    neighbors <- order(dist.mat[, i])
    neighbors <- neighbors[2:(k + 1)]
    pANN$pANN[i] <- length(which(neighbors > n_real.cells)) / k
  }
  classifications <- rep("Singlet", n_real.cells)
  nExp <- min(nExp, n_real.cells)
  classifications[order(pANN$pANN[seq_len(n_real.cells)], decreasing = TRUE)[seq_len(nExp)]] <- "Doublet"
  seu$pANN <- pANN[rownames(seu@meta.data), 1]
  seu$doublet_call <- classifications
  seu
}

score_lineages <- function(object) {
  data <- rna_data(object)
  sets <- list(
    T = c("CD3D", "CD3E", "CD3G", "TRAC", "TRBC1", "TRBC2", "CD2"),
    B = c("MS4A1", "CD79A", "CD79B", "PAX5"),
    Myeloid = c("LYZ", "S100A8", "S100A9", "CD14", "CD68", "LST1"),
    Endothelial = c("PECAM1", "VWF", "CLDN5", "EMCN"),
    Stromal = c("ACTA2", "MYH11", "COL1A1", "DCN", "LUM")
  )
  out <- data.frame(row.names = colnames(object))
  for (nm in names(sets)) {
    genes <- intersect(sets[[nm]], rownames(data))
    out[[paste0("score_", nm)]] <- if (length(genes) == 0) {
      0
    } else {
      Matrix::colMeans(data[genes, , drop = FALSE] > 0)
    }
  }
  out$t_identity <- out$score_T
  out
}

cluster_marker_table <- function(object) {
  data <- rna_data(object)
  genes <- c(
    "CD3D", "CD3E", "CD3G", "TRAC", "CD8A", "CD8B", "CD4",
    "TRDC", "TRGC1", "TRGC2", "TRAV1-2", "SLC4A10", "ZBTB16", "KLRB1",
    "FOXP3", "IL2RA", "CTLA4", "IKZF2",
    "CCR7", "TCF7", "LEF1", "SELL", "MAL", "IL7R", "LTB",
    "GZMK", "GZMH", "GZMB", "NKG7", "GNLY", "PRF1", "FGFBP2", "CX3CR1",
    "MKI67", "TOP2A", "NCAM1", "NCR1", "TYROBP", "KLRF1",
    "KIT", "IL1R1", "RORC", "GATA3",
    "MS4A1", "CD79A", "HBB", "HBA2", "S100A8", "LYZ", "IFIT1", "ISG15", "PECAM1", "ACTA2"
  )
  present <- intersect(genes, rownames(data))
  cls <- as.character(Idents(object))
  ules <- unique(cls)
  if (all(grepl("^[0-9]+$", ules))) ules <- as.character(sort(as.integer(ules)))
  p1 <- function(g, cells) {
    if (!g %in% present) return(NA_real_)
    round(100 * mean(data[g, cells] > 0), 1)
  }
  do.call(rbind, lapply(ules, function(cl) {
    cells <- colnames(object)[cls == cl]
    qc <- object@meta.data[cells, , drop = FALSE]
    data.frame(
      cluster = cl, n = length(cells),
      med_nFeature = if ("nFeature_RNA" %in% names(qc)) median(qc$nFeature_RNA, na.rm = TRUE) else NA,
      med_percent.mt = if ("percent.mt" %in% names(qc)) median(qc$percent.mt, na.rm = TRUE) else NA,
      CD3D = p1("CD3D", cells), CD3E = p1("CD3E", cells), CD3G = p1("CD3G", cells),
      TRAC = p1("TRAC", cells), CD8A = p1("CD8A", cells), CD8B = p1("CD8B", cells), CD4 = p1("CD4", cells),
      TRDC = p1("TRDC", cells), TRGC1 = p1("TRGC1", cells), TRGC2 = p1("TRGC2", cells),
      TRAV12 = p1("TRAV1-2", cells), SLC4A10 = p1("SLC4A10", cells), ZBTB16 = p1("ZBTB16", cells),
      KLRB1 = p1("KLRB1", cells), FOXP3 = p1("FOXP3", cells), IL2RA = p1("IL2RA", cells),
      CTLA4 = p1("CTLA4", cells), IKZF2 = p1("IKZF2", cells),
      CCR7 = p1("CCR7", cells), TCF7 = p1("TCF7", cells), LEF1 = p1("LEF1", cells),
      SELL = p1("SELL", cells), MAL = p1("MAL", cells), IL7R = p1("IL7R", cells), LTB = p1("LTB", cells),
      GZMK = p1("GZMK", cells), GZMH = p1("GZMH", cells), GZMB = p1("GZMB", cells),
      NKG7 = p1("NKG7", cells), GNLY = p1("GNLY", cells), PRF1 = p1("PRF1", cells),
      FGFBP2 = p1("FGFBP2", cells), CX3CR1 = p1("CX3CR1", cells),
      MKI67 = p1("MKI67", cells), TOP2A = p1("TOP2A", cells),
      NCAM1 = p1("NCAM1", cells), NCR1 = p1("NCR1", cells), TYROBP = p1("TYROBP", cells),
      KLRF1 = p1("KLRF1", cells), KIT = p1("KIT", cells), IL1R1 = p1("IL1R1", cells),
      RORC = p1("RORC", cells), GATA3 = p1("GATA3", cells),
      MS4A1 = p1("MS4A1", cells), CD79A = p1("CD79A", cells),
      HBB = p1("HBB", cells), HBA2 = p1("HBA2", cells),
      S100A8 = p1("S100A8", cells), LYZ = p1("LYZ", cells),
      IFIT1 = p1("IFIT1", cells), ISG15 = p1("ISG15", cells),
      PECAM1 = p1("PECAM1", cells), ACTA2 = p1("ACTA2", cells),
      stringsAsFactors = FALSE
    )
  }))
}

na0 <- function(x) {
  if (length(x) == 0 || is.na(x)) 0 else x
}

assign_v6 <- function(r) {
  cd3e <- na0(r$CD3E); cd3d <- na0(r$CD3D); cd8 <- na0(r$CD8A); cd4 <- na0(r$CD4)
  trdc <- na0(r$TRDC); slc <- na0(r$SLC4A10); klrb1 <- na0(r$KLRB1)
  foxp3 <- na0(r$FOXP3); il2ra <- na0(r$IL2RA); ctla4 <- na0(r$CTLA4)
  ccr7 <- na0(r$CCR7); tcf7 <- na0(r$TCF7); il7r <- na0(r$IL7R)
  gzmk <- na0(r$GZMK); gzmh <- na0(r$GZMH); gzmb <- na0(r$GZMB)
  fgf <- na0(r$FGFBP2); mki <- na0(r$MKI67)
  tyro <- na0(r$TYROBP); ncam <- na0(r$NCAM1); ncr1 <- na0(r$NCR1)
  ms4a1 <- na0(r$MS4A1); cd79a <- na0(r$CD79A)
  hbb <- na0(r$HBB); s100 <- na0(r$S100A8); lyz <- na0(r$LYZ)
  pecam <- na0(r$PECAM1); acta2 <- na0(r$ACTA2)
  ifit <- na0(r$IFIT1)
  nfeat <- na0(r$med_nFeature)

  lineage <- "mixed_T"
  subtype <- "mixed_conventional_T"
  state <- "none"
  qc <- "none"
  conf <- "Low"
  status <- "RELABEL"
  include <- TRUE

  if (hbb >= 40 && cd3e < 70) {
    return(list(lineage = "RBC_contam", subtype = "RBC_contamination", state = "none",
                qc = "RBC_contamination", conf = "Low", status = "EXCLUDE", include = FALSE))
  }
  if (ms4a1 >= 25 && cd79a >= 15) {
    return(list(lineage = "B_contam", subtype = "B_T_doublet", state = "none",
                qc = "B_contamination", conf = "Low", status = "EXCLUDE", include = FALSE))
  }
  if ((pecam >= 40 || acta2 >= 40) && cd3e < 50) {
    return(list(lineage = "unresolved", subtype = "nonT_contamination", state = "none",
                qc = "lineage_contamination", conf = "Low", status = "EXCLUDE", include = FALSE))
  }
  if (cd8 >= 70 && cd4 >= 70) {
    return(list(lineage = "unresolved", subtype = "CD4_CD8_doublet", state = "none",
                qc = "doublet", conf = "Low", status = "EXCLUDE", include = FALSE))
  }
  if (cd3e < 40 && slc < 20) {
    return(list(lineage = "unresolved", subtype = "low_T_identity", state = "none",
                qc = "low_T_identity", conf = "Low", status = "EXCLUDE", include = FALSE))
  }
  if (is.finite(nfeat) && nfeat > 0 && nfeat < 400 && cd3e < 60) {
    return(list(lineage = "unresolved", subtype = "low_complexity", state = "none",
                qc = "low_complexity", conf = "Low", status = "EXCLUDE", include = FALSE))
  }

  trgc2 <- na0(r$TRGC2)
  nkg7 <- na0(r$NKG7)

  if (tyro >= 50 && (ncam >= 20 || ncr1 >= 15) && cd3d < 30) {
    lineage <- "innate_lymphocyte"; subtype <- "NK_like"; state <- "cytotoxic"
    conf <- "Moderate"; include <- FALSE
  } else if (trdc >= 30 && cd3e >= 50 && cd3d >= 40) {
    lineage <- "innate_lymphocyte"; subtype <- "gdT_like"; state <- "cytotoxic"
    conf <- "Moderate"; include <- FALSE
  } else if (slc >= 20 && klrb1 >= 80) {
    lineage <- "MAIT_like"; subtype <- "MAIT_like_pending"; state <- "none"
    conf <- "Moderate"; include <- TRUE
  } else if (foxp3 >= 30 && (il2ra >= 20 || ctla4 >= 25)) {
    lineage <- "CD4_T"; subtype <- "Treg"; state <- "none"
    conf <- "High"; include <- TRUE
  } else if (cd8 >= 40 && cd4 < 25 && fgf >= 40 && gzmh >= 60) {
    lineage <- "CD8_T"; subtype <- "CD8_Temra_like"; state <- "Temra_like"
    conf <- if (trgc2 >= 40) "Moderate" else "High"; include <- TRUE
    if (trgc2 >= 40) qc <- "TRGC2_high"
  } else if (cd8 >= 40 && cd4 < 25 && gzmk >= 70 && fgf < 20) {
    lineage <- "CD8_T"; subtype <- "CD8_GZMK_em"; state <- "GZMK_em"
    conf <- "High"; include <- TRUE
  } else if (cd8 >= 40 && cd4 < 25 && (gzmh >= 50 || gzmb >= 30 || nkg7 >= 70)) {
    lineage <- "CD8_T"; subtype <- "CD8_cytotoxic"; state <- "cytotoxic"
    conf <- "High"; include <- TRUE
  } else if (cd8 >= 40 && cd4 < 25) {
    lineage <- "CD8_T"; subtype <- "CD8_T"; state <- "none"
    conf <- "Moderate"; include <- TRUE
  } else if (cd8 >= 25 && cd4 < 10 && (gzmh >= 50 || gzmb >= 40 || nkg7 >= 70)) {
    lineage <- "CD8_T"; subtype <- "CD8_cytotoxic_pending"; state <- "cytotoxic"
    conf <- "Low"; include <- TRUE
    qc <- "CD8_dropout_or_innate_mix"
  } else if (ccr7 >= 50 && tcf7 >= 50 && cd8 < 25) {
    lineage <- "CD4_T"; subtype <- "CD4_naive_Tcm"; state <- "naive_Tcm"
    conf <- "High"; include <- TRUE
  } else if (il7r >= 70 && cd8 < 25 && cd3e >= 50) {
    lineage <- "CD4_T"; subtype <- "CD4_memory"; state <- "memory"
    conf <- if (cd4 >= 20) "High" else "Moderate"; include <- TRUE
  } else if (cd8 >= 25 && cd4 >= 20) {
    lineage <- "mixed_T"; subtype <- "mixed_conventional_T"; state <- "memory"
    conf <- "Low"; include <- TRUE
  } else {
    lineage <- "mixed_T"; subtype <- "mixed_conventional_T"; state <- "none"
    conf <- "Low"; include <- TRUE
  }

  if (mki >= 20) state <- "cycling"
  if (ifit >= 30) {
    state <- "IFN_high"
    qc <- if (qc == "none") "IFN_state" else qc
  }
  if (s100 >= 40 || lyz >= 40) {
    qc <- if (qc == "none") "myeloid_ambient" else paste(qc, "myeloid_ambient", sep = ";")
    if (conf == "High") conf <- "Moderate"
  }
  if (hbb >= 20) {
    qc <- if (qc == "none") "HBB_leak" else paste(qc, "HBB_leak", sep = ";")
  }

  list(lineage = lineage, subtype = subtype, state = state,
       qc = qc, conf = conf, status = "RELABEL", include = include)
}

annotate_clusters <- function(marker_tab) {
  recs <- lapply(seq_len(nrow(marker_tab)), function(i) {
    a <- assign_v6(marker_tab[i, ])
    data.frame(
      cluster = as.character(marker_tab$cluster[i]),
      n = marker_tab$n[i],
      final_major_lineage = a$lineage,
      final_subtype = a$subtype,
      final_state = a$state,
      qc_flag = a$qc,
      confidence = a$conf,
      annotation_status = a$status,
      include_in_conventional_T = a$include,
      keep_for_type_analysis = isTRUE(a$include) && a$status != "EXCLUDE",
      stringsAsFactors = FALSE
    )
  })
  merge(do.call(rbind, recs), marker_tab, by = c("cluster", "n"), all.x = TRUE, sort = FALSE)
}

write_safe <- function(df, path) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  write.csv(df, path, row.names = FALSE, na = "")
  cat("WROTE", path, "nrow", nrow(df), "\n")
}

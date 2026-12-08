# Map GSE218166 (plate-seq) onto the primary 10x/CITE atlas.
# Do NOT Harmony-mix 218166 into the primary object.
# Transfer reviewed-v1 broad labels; map T subtypes too; write sensitivity tables.
.libPaths("/home/data/t130627/R_libs")
suppressPackageStartupMessages({
  library(Seurat)
  library(ggplot2)
})
set.seed(20260815)
base <- "/home/data/t130627/coronary_Tcell"
out <- file.path(base, "atlas")
ref <- readRDS(file.path(out, "objects", "atlas_integrated.rds"))
DefaultAssay(ref) <- "RNA"
reviewed <- readRDS(file.path(out, "objects", "atlas_major_reviewed_v1_metadata.rds"))
lab_idx <- match(colnames(ref), reviewed$barcode)
if (anyNA(lab_idx) || anyDuplicated(reviewed$barcode)) stop("reviewed metadata barcode gate failed")
ref$major_type_reviewed <- reviewed$major_type_reviewed[lab_idx]
ref$major_include_composition <- reviewed$major_include_composition[lab_idx]
ref_keep <- !grepl("_exclude$", ref$major_type_reviewed)
ref <- subset(ref, cells = colnames(ref)[ref_keep])

cat("LOAD GSE218166\n")
q <- readRDS(file.path(base, "GSE218166_merged_raw.rds"))
DefaultAssay(q) <- "RNA"
if (inherits(q[["RNA"]], "Assay5") && length(Layers(q, assay = "RNA")) > 1) q <- JoinLayers(q)
q <- DietSeurat(q, assays = "RNA")
q$dataset <- "GSE218166"
q$sorted <- "plate_seq"
q$composition_eligible <- FALSE
q$sample_batch <- paste("GSE218166", as.character(q$Individual), sep = "_")
if (!"percent.mt" %in% colnames(q@meta.data)) {
  mt <- grep("^MT-", rownames(q), value = TRUE)
  if (length(mt) >= 5) q[["percent.mt"]] <- PercentageFeatureSet(q, pattern = "^MT-")
}
q <- NormalizeData(q, verbose = FALSE)
q <- FindVariableFeatures(q, nfeatures = 2000, verbose = FALSE)
q <- ScaleData(q, verbose = FALSE)
npcs <- min(30L, ncol(q) - 1L)
q <- RunPCA(q, npcs = npcs, verbose = FALSE)

shared <- intersect(rownames(ref), rownames(q))
cat("shared genes", length(shared), "\n")
ref2 <- ref[shared, ]
q2 <- q[shared, ]
DefaultAssay(ref2) <- "RNA"
DefaultAssay(q2) <- "RNA"
# downsample reference for anchors; full atlas is 260k
set.seed(20260815)
n_ref <- min(40000L, ncol(ref2))
ref2 <- subset(ref2, cells = sample(colnames(ref2), n_ref))
cat("reference downsample", n_ref, "\n")

# Recompute comparable PCA spaces after feature intersection/downsampling.
if (inherits(ref2[["RNA"]], "Assay5") && length(Layers(ref2, assay = "RNA")) > 1) ref2 <- JoinLayers(ref2)
if (inherits(q2[["RNA"]], "Assay5") && length(Layers(q2, assay = "RNA")) > 1) q2 <- JoinLayers(q2)
ref2 <- NormalizeData(ref2, verbose = FALSE)
ref2 <- FindVariableFeatures(ref2, nfeatures = 2000, verbose = FALSE)
ref2 <- ScaleData(ref2, verbose = FALSE)
ref2 <- RunPCA(ref2, npcs = 30, verbose = FALSE)
q2 <- NormalizeData(q2, verbose = FALSE)
q2 <- FindVariableFeatures(q2, nfeatures = 2000, verbose = FALSE)
q2 <- ScaleData(q2, verbose = FALSE)
q2 <- RunPCA(q2, npcs = 30, verbose = FALSE)

cat("FindTransferAnchors\n")
anchors <- FindTransferAnchors(
  reference = ref2, query = q2, dims = 1:20,
  reference.reduction = "pca", verbose = TRUE
)
pred <- TransferData(anchorset = anchors, refdata = ref2$major_type_reviewed, verbose = TRUE)
q$predicted_major_reviewed <- pred$predicted.id
q$predicted_major_score <- pred$prediction.score.max
q$label_status <- "mapped_from_primary_atlas_reviewed_v1"

# RNA marker scores for sensitivity
genes_ok <- function(g) intersect(g, rownames(q))
rna <- GetAssayData(q, assay = "RNA", layer = "data")
score <- function(gs) {
  gs <- genes_ok(gs)
  if (length(gs) == 0) return(rep(0, ncol(rna)))
  Matrix::colMeans(rna[gs, , drop = FALSE] > 0)
}
q$score_T <- score(c("CD3D", "CD3E", "CD3G", "TRAC"))
q$score_B <- score(c("MS4A1", "CD79A", "CD79B"))
q$score_Myeloid <- score(c("CD68", "LYZ", "C1QA", "CD14"))
q$score_EC <- score(c("PECAM1", "VWF", "CLDN5"))
q$score_SMC <- score(c("MYH11", "ACTA2", "TAGLN"))
q$score_FB <- score(c("DCN", "LUM", "COL1A1"))

sens <- as.data.frame(table(predicted = q$predicted_major_reviewed), stringsAsFactors = FALSE)
names(sens)[2] <- "n"
by_pred <- split(seq_len(ncol(q)), q$predicted_major_reviewed)
score_med <- do.call(rbind, lapply(names(by_pred), function(p) {
  i <- by_pred[[p]]
  data.frame(
    predicted = p, n = length(i),
    med_score = round(median(q$predicted_major_score[i], na.rm = TRUE), 3),
    mean_score_T = round(mean(q$score_T[i]), 3),
    mean_score_B = round(mean(q$score_B[i]), 3),
    mean_score_Myeloid = round(mean(q$score_Myeloid[i]), 3),
    mean_score_EC = round(mean(q$score_EC[i]), 3),
    mean_score_SMC = round(mean(q$score_SMC[i]), 3),
    mean_score_FB = round(mean(q$score_FB[i]), 3),
    frac_score_gt_0.5 = round(mean(q$predicted_major_score[i] > 0.5), 3),
    stringsAsFactors = FALSE
  )
}))
write.csv(score_med, file.path(out, "results", "tables", "GSE218166_map_sensitivity_major_reviewed_v1.csv"),
          row.names = FALSE)

# Map T-like cells to the unified T-layer subtypes created by script 02.
# Mapping a constant broad T label here would transfer only "T" and
# would not constitute subtype mapping.
q$predicted_T_subtype_reviewed <- NA_character_
q$predicted_T_subtype_score <- NA_real_
t_query <- q$score_T >= 0.5 & q$score_B < 0.5 & q$score_Myeloid < 0.5
cat("218166 T-like (>=2/4 T markers, low B/myeloid)", sum(t_query), "\n")
tref_path <- file.path(out, "objects", "atlas_Tcells_annotated.rds")
if (!file.exists(tref_path)) stop("unified T reference missing: ", tref_path)
tref_all <- readRDS(tref_path)
DefaultAssay(tref_all) <- "RNA"
t_reviewed <- readRDS(file.path(out, "objects", "atlas_T_reviewed_v1_metadata.rds"))
t_lab_idx <- match(colnames(tref_all), t_reviewed$barcode)
if (anyNA(t_lab_idx) || anyDuplicated(t_reviewed$barcode)) stop("reviewed T metadata barcode gate failed")
tref_all$t_subtype_reviewed <- t_reviewed$t_subtype_reviewed[t_lab_idx]
tref_all$t_keep_for_subtype_analysis <- t_reviewed$t_keep_for_subtype_analysis[t_lab_idx]
valid_ref <- !is.na(tref_all$t_subtype_reviewed) & tref_all$t_subtype_reviewed != "" &
  !is.na(tref_all$t_keep_for_subtype_analysis) & tref_all$t_keep_for_subtype_analysis
tref_all <- subset(tref_all, cells = colnames(tref_all)[valid_ref])

# Stratified cap prevents one abundant subtype from monopolizing anchors.
set.seed(20260815)
ref_cells <- unlist(lapply(split(colnames(tref_all), tref_all$t_subtype_reviewed), function(z) {
  sample(z, min(length(z), 5000L))
}), use.names = FALSE)
tref <- subset(tref_all, cells = ref_cells)
cat("T reference", ncol(tref), "cells; subtype counts\n")
print(table(tref$t_subtype_reviewed))

if (sum(t_query) >= 50 && ncol(tref) >= 50) {
  t_shared <- intersect(rownames(tref), rownames(q))
  cat("T-map shared genes", length(t_shared), "\n")
  if (length(t_shared) < 1000) stop("too few shared genes for T subtype mapping")
  tq <- q[t_shared, colnames(q)[t_query]]
  tref <- tref[t_shared, ]
  if (inherits(tq[["RNA"]], "Assay5") && length(Layers(tq, assay = "RNA")) > 1) tq <- JoinLayers(tq)
  if (inherits(tref[["RNA"]], "Assay5") && length(Layers(tref, assay = "RNA")) > 1) tref <- JoinLayers(tref)
  tq <- NormalizeData(tq, verbose = FALSE)
  tq <- FindVariableFeatures(tq, nfeatures = 2000, verbose = FALSE)
  tq <- ScaleData(tq, verbose = FALSE)
  tq <- RunPCA(tq, npcs = min(20L, ncol(tq) - 1L), verbose = FALSE)
  tref <- NormalizeData(tref, verbose = FALSE)
  tref <- FindVariableFeatures(tref, nfeatures = 2000, verbose = FALSE)
  tref <- ScaleData(tref, verbose = FALSE)
  tref <- RunPCA(tref, npcs = 20, verbose = FALSE)
  t_ann <- tryCatch({
    ta <- FindTransferAnchors(
      reference = tref, query = tq, dims = 1:15,
      reference.reduction = "pca", verbose = TRUE
    )
    TransferData(anchorset = ta, refdata = tref$t_subtype_reviewed, verbose = TRUE)
  }, error = function(e) {
    cat("T-subtype map failed:", conditionMessage(e), "\n")
    NULL
  })
  if (!is.null(t_ann)) {
    q$predicted_T_subtype_reviewed[t_query] <- as.character(t_ann$predicted.id)
    q$predicted_T_subtype_score[t_query] <- t_ann$prediction.score.max
    cat("mapped T subtypes\n")
    print(table(q$predicted_T_subtype_reviewed, useNA = "ifany"))
  }
}

# optional: v6 cell-level T labels for overlap
v6p <- file.path(base, "revision_v6", "results", "tables", "GSE218166_standalone_Tcell_annotation.csv")
if (file.exists(v6p)) {
  v6 <- read.csv(v6p, stringsAsFactors = FALSE)
  idx <- match(colnames(q), v6$barcode)
  q$v6_subtype <- v6$final_subtype[idx]
  xt <- as.data.frame.matrix(table(q$predicted_major_reviewed, q$v6_subtype, useNA = "ifany"))
  write.csv(xt, file.path(out, "results", "tables", "GSE218166_map_x_v6_Tlabels.csv"))
}

saveRDS(q, file.path(out, "objects", "GSE218166_mapped_to_atlas.rds"))
write.csv(
  data.frame(
    barcode = colnames(q),
    dataset = "GSE218166",
    Individual = if ("Individual" %in% colnames(q@meta.data)) as.character(q$Individual) else NA,
    predicted_major_reviewed = q$predicted_major_reviewed,
    predicted_major_score = q$predicted_major_score,
    score_T = q$score_T,
    predicted_T_subtype_reviewed = q$predicted_T_subtype_reviewed,
    predicted_T_subtype_score = q$predicted_T_subtype_score,
    score_Myeloid = q$score_Myeloid,
    score_EC = q$score_EC,
    score_SMC = q$score_SMC,
    score_FB = q$score_FB,
    label_status = q$label_status
  ),
  file.path(out, "results", "tables", "GSE218166_mapped_major_reviewed_v1.csv"),
  row.names = FALSE
)

png(file.path(out, "results", "figures", "FigA_218166_predicted_major.png"),
    width = 1400, height = 900, res = 140)
bar <- sort(table(q$predicted_major_reviewed), decreasing = TRUE)
barplot(bar, las = 2, main = "GSE218166 mapped reviewed-v1 broad labels (not Harmony-mixed)",
        ylab = "cells", col = "grey70")
dev.off()
cat("MAP_218166_DONE\n")

# Standalone GSE131778 T annotation.
# Read only coronary_Tcell/GSE131778_merged_raw.rds.
# Write only coronary_Tcell/revision_v6/. Do not overwrite the raw RDS.

set.seed(20260815)
source("/home/data/t130627/coronary_Tcell/revision_v6/scripts/00_lib.R")
suppressPackageStartupMessages(library(fields))

base <- "/home/data/t130627/coronary_Tcell"
in_path <- file.path(base, "GSE131778_merged_raw.rds")
out_obj <- file.path(base, "revision_v6", "objects")
out_tab <- file.path(base, "revision_v6", "results", "tables")
dir.create(out_obj, recursive = TRUE, showWarnings = FALSE)
dir.create(out_tab, recursive = TRUE, showWarnings = FALSE)

stopifnot(file.exists(in_path))
obj <- readRDS(in_path)
obj <- join_rna(obj)
if (!"percent.mt" %in% colnames(obj@meta.data)) {
  obj[["percent.mt"]] <- PercentageFeatureSet(obj, pattern = "^MT-")
}

n0 <- ncol(obj)
keep_qc <- obj$nFeature_RNA >= 500 & obj$nFeature_RNA <= 6000 & obj$percent.mt < 15
obj <- subset(obj, cells = colnames(obj)[keep_qc])
cat("QC", n0, "->", ncol(obj), "\n")

obj <- NormalizeData(obj, verbose = FALSE)
obj <- FindVariableFeatures(obj, nfeatures = 2000, verbose = FALSE)
obj <- ScaleData(obj, features = VariableFeatures(obj), verbose = FALSE)
obj <- RunPCA(obj, npcs = 20, verbose = FALSE)
obj <- FindNeighbors(obj, reduction = "pca", dims = 1:20, verbose = FALSE)
obj <- FindClusters(obj, resolution = 0.4, verbose = FALSE)

sweep <- df_param_sweep_v5(obj, PCs = 1:20)
sweep_stats <- DoubletFinder::summarizeSweep(sweep, GT = FALSE)
bcmvn <- DoubletFinder::find.pK(sweep_stats)
pK <- as.numeric(as.character(bcmvn$pK[which.max(bcmvn$BCmetric)]))
if (!is.finite(pK)) pK <- 0.09
homotypic <- DoubletFinder::modelHomotypic(obj$seurat_clusters)
n_exp_raw <- max(1L, round(0.075 * ncol(obj)))
n_exp_adj <- max(1L, round(n_exp_raw * (1 - homotypic)))
obj <- df_doublet_v5(obj, PCs = 1:20, pN = 0.25, pK = pK, nExp = n_exp_adj)
obj$doublet_pK <- pK
cat("DoubletFinder pK", pK, "doublets", sum(obj$doublet_call == "Doublet"), "\n")

scores <- score_lineages(obj)
stopifnot(identical(rownames(scores), colnames(obj)))
obj$t_identity <- scores$t_identity
obj$score_B <- scores$score_B
obj$score_Myeloid <- scores$score_Myeloid
obj$score_Endothelial <- scores$score_Endothelial
obj$score_Stromal <- scores$score_Stromal
keep_t <- obj$doublet_call == "Singlet" &
  obj$t_identity >= 0.2 &
  obj$score_B < 0.4 &
  obj$score_Myeloid < 0.4 &
  obj$score_Endothelial < 0.4 &
  obj$score_Stromal < 0.4
cat("T keep", sum(keep_t), "of", ncol(obj), "\n")

tcells <- subset(obj, cells = colnames(obj)[keep_t])
tcells <- NormalizeData(tcells, verbose = FALSE)
tcells <- FindVariableFeatures(tcells, nfeatures = 2000, verbose = FALSE)
tcells <- ScaleData(tcells, features = VariableFeatures(tcells), verbose = FALSE)
npcs <- min(20L, ncol(tcells) - 1L)
tcells <- RunPCA(tcells, npcs = npcs, verbose = FALSE)
dims <- seq_len(min(15L, npcs))
tcells <- FindNeighbors(tcells, reduction = "pca", dims = dims, verbose = FALSE)
res_use <- if (ncol(tcells) >= 400) 0.8 else 0.6
tcells <- FindClusters(tcells, resolution = res_use, verbose = FALSE)
tcells <- RunUMAP(tcells, reduction = "pca", dims = dims, verbose = FALSE)
tcells$dataset <- "GSE131778"
tcells$standalone_res <- res_use

markers <- cluster_marker_table(tcells)
ann <- annotate_clusters(markers)
write_safe(ann, file.path(out_tab, "GSE131778_standalone_cluster_annotation.csv"))

map <- ann
idx <- match(as.character(Idents(tcells)), as.character(map$cluster))
tcells$final_major_lineage <- map$final_major_lineage[idx]
tcells$final_subtype <- map$final_subtype[idx]
tcells$final_state <- map$final_state[idx]
tcells$qc_flag <- map$qc_flag[idx]
tcells$confidence <- map$confidence[idx]
tcells$annotation_status <- map$annotation_status[idx]
tcells$include_in_conventional_T <- map$include_in_conventional_T[idx]
tcells$keep_for_type_analysis <- tcells$include_in_conventional_T & tcells$annotation_status != "EXCLUDE"

cell_tab <- data.frame(
  barcode = colnames(tcells),
  dataset = "GSE131778",
  source_object = "GSE131778_standalone",
  cluster = as.character(Idents(tcells)),
  library = if ("library" %in% colnames(tcells@meta.data)) as.character(tcells$library) else NA,
  t_identity = tcells$t_identity,
  final_major_lineage = tcells$final_major_lineage,
  final_subtype = tcells$final_subtype,
  final_state = tcells$final_state,
  qc_flag = tcells$qc_flag,
  confidence = tcells$confidence,
  annotation_status = tcells$annotation_status,
  keep_for_type_analysis = tcells$keep_for_type_analysis,
  include_in_conventional_T = tcells$include_in_conventional_T,
  stringsAsFactors = FALSE
)
write_safe(cell_tab, file.path(out_tab, "GSE131778_standalone_Tcell_annotation.csv"))

cd8 <- cell_tab[cell_tab$final_major_lineage == "CD8_T" &
                  cell_tab$keep_for_type_analysis &
                  cell_tab$confidence %in% c("High", "Moderate"), ]
write_safe(cd8, file.path(out_tab, "GSE131778_standalone_CD8_annotation.csv"))

summ <- data.frame(
  dataset = "GSE131778",
  n_input_tissue = n0,
  n_after_qc = ncol(obj),
  n_doublet = sum(obj$doublet_call == "Doublet"),
  n_T_extracted = ncol(tcells),
  n_T_kept = sum(tcells$keep_for_type_analysis),
  n_CD8_locked = nrow(cd8),
  n_low_conf_kept = sum(tcells$keep_for_type_analysis & tcells$confidence == "Low"),
  pK = pK,
  cluster_res = res_use
)
write_safe(summ, file.path(out_tab, "GSE131778_standalone_summary.csv"))

saveRDS(tcells, file.path(out_obj, "GSE131778_standalone_Tcells.rds"))
cat("SAVED new T object only under revision_v6/objects\n")
cat("subtype\n")
print(table(tcells$final_subtype, useNA = "ifany"))
cat("GSE131778_STANDALONE_DONE\n")

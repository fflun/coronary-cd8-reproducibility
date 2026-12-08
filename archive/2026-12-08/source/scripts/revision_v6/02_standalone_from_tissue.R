# Standalone T annotation from a whole-tissue object already in coronary_Tcell.
# Extract T first, then DoubletFinder on the T-enriched set (not 30k-70k tissue).
# Usage: Rscript 02_standalone_from_tissue.R GSE317680
#        Rscript 02_standalone_from_tissue.R GSE198750
#        Rscript 02_standalone_from_tissue.R GSE184073

args <- commandArgs(trailingOnly = TRUE)
dataset <- if (length(args) >= 1) args[[1]] else "GSE317680"
set.seed(20260815)
source("/home/data/t130627/coronary_Tcell/revision_v6/scripts/00_lib.R")
suppressPackageStartupMessages(library(fields))

base <- "/home/data/t130627/coronary_Tcell"
out_obj <- file.path(base, "revision_v6", "objects")
out_tab <- file.path(base, "revision_v6", "results", "tables")
dir.create(out_obj, recursive = TRUE, showWarnings = FALSE)
dir.create(out_tab, recursive = TRUE, showWarnings = FALSE)

cfg <- list(
  GSE317680 = list(
    path = file.path(base, "GSE317680", "GSE317680_scobjectpub.rds"),
    min_feat = 400, max_feat = 7000, max_mt = 15
  ),
  GSE198750 = list(
    path = file.path(base, "GSE198750_coronary_raw.rds"),
    min_feat = 400, max_feat = 7000, max_mt = 15
  ),
  GSE184073 = list(
    path = file.path(base, "GSE184073_merged_raw.rds"),
    min_feat = 200, max_feat = 8000, max_mt = 20
  )
)
if (!dataset %in% names(cfg)) stop("Unknown dataset: ", dataset)
job <- cfg[[dataset]]
stopifnot(file.exists(job$path))

cat("LOAD", dataset, job$path, "\n")
obj <- readRDS(job$path)
obj <- join_rna(obj)
obj$dataset <- dataset
if (!"percent.mt" %in% colnames(obj@meta.data)) {
  obj[["percent.mt"]] <- PercentageFeatureSet(obj, pattern = "^MT-")
}
n0 <- ncol(obj)
keep_qc <- obj$nFeature_RNA >= job$min_feat & obj$nFeature_RNA <= job$max_feat &
  (is.na(obj$percent.mt) | obj$percent.mt < job$max_mt)
obj <- subset(obj, cells = colnames(obj)[keep_qc])
n_after_qc <- ncol(obj)
cat("QC", n0, "->", n_after_qc, "\n")

obj <- NormalizeData(obj, verbose = FALSE)
scores <- score_lineages(obj)
stopifnot(identical(rownames(scores), colnames(obj)))
obj$t_identity <- scores$t_identity
obj$score_B <- scores$score_B
obj$score_Myeloid <- scores$score_Myeloid
obj$score_Endothelial <- scores$score_Endothelial
obj$score_Stromal <- scores$score_Stromal

# T-enriched before DF. NK score is not used as contamination.
pre_t <- obj$t_identity >= 0.2 &
  obj$score_B < 0.4 &
  obj$score_Myeloid < 0.4 &
  obj$score_Endothelial < 0.4 &
  obj$score_Stromal < 0.4
cat("preT", sum(pre_t), "of", ncol(obj), "\n")
if (sum(pre_t) < 50) stop("Too few T candidates: ", sum(pre_t))

t0 <- subset(obj, cells = colnames(obj)[pre_t])
rm(obj); gc()

t0 <- NormalizeData(t0, verbose = FALSE)
t0 <- FindVariableFeatures(t0, nfeatures = 2000, verbose = FALSE)
t0 <- ScaleData(t0, features = VariableFeatures(t0), verbose = FALSE)
npcs0 <- min(20L, ncol(t0) - 1L)
t0 <- RunPCA(t0, npcs = npcs0, verbose = FALSE)
t0 <- FindNeighbors(t0, reduction = "pca", dims = seq_len(min(15L, npcs0)), verbose = FALSE)
t0 <- FindClusters(t0, resolution = 0.4, verbose = FALSE)

sweep <- df_param_sweep_v5(t0, PCs = seq_len(min(15L, npcs0)))
sweep_stats <- DoubletFinder::summarizeSweep(sweep, GT = FALSE)
bcmvn <- DoubletFinder::find.pK(sweep_stats)
pK <- as.numeric(as.character(bcmvn$pK[which.max(bcmvn$BCmetric)]))
if (!is.finite(pK)) pK <- 0.09
homotypic <- DoubletFinder::modelHomotypic(t0$seurat_clusters)
n_exp_raw <- max(1L, round(0.075 * ncol(t0)))
n_exp_adj <- max(1L, round(n_exp_raw * (1 - homotypic)))
t0 <- df_doublet_v5(t0, PCs = seq_len(min(15L, npcs0)), pN = 0.25, pK = pK, nExp = n_exp_adj)
cat("DF pK", pK, "doublets", sum(t0$doublet_call == "Doublet"), "\n")

tcells <- subset(t0, cells = colnames(t0)[t0$doublet_call == "Singlet"])
tcells <- NormalizeData(tcells, verbose = FALSE)
tcells <- FindVariableFeatures(tcells, nfeatures = 2000, verbose = FALSE)
tcells <- ScaleData(tcells, features = VariableFeatures(tcells), verbose = FALSE)
npcs <- min(20L, ncol(tcells) - 1L)
tcells <- RunPCA(tcells, npcs = npcs, verbose = FALSE)
dims <- seq_len(min(15L, npcs))
tcells <- FindNeighbors(tcells, reduction = "pca", dims = dims, verbose = FALSE)
res_use <- if (ncol(tcells) >= 800) 0.8 else if (ncol(tcells) >= 300) 0.6 else 0.5
tcells <- FindClusters(tcells, resolution = res_use, verbose = FALSE)
tcells <- RunUMAP(tcells, reduction = "pca", dims = dims, verbose = FALSE)
tcells$standalone_res <- res_use
tcells$doublet_pK <- pK

markers <- cluster_marker_table(tcells)
ann <- annotate_clusters(markers)
write_safe(ann, file.path(out_tab, paste0(dataset, "_standalone_cluster_annotation.csv")))

idx <- match(as.character(Idents(tcells)), as.character(ann$cluster))
tcells$final_major_lineage <- ann$final_major_lineage[idx]
tcells$final_subtype <- ann$final_subtype[idx]
tcells$final_state <- ann$final_state[idx]
tcells$qc_flag <- ann$qc_flag[idx]
tcells$confidence <- ann$confidence[idx]
tcells$annotation_status <- ann$annotation_status[idx]
tcells$include_in_conventional_T <- ann$include_in_conventional_T[idx]
tcells$keep_for_type_analysis <- tcells$include_in_conventional_T & tcells$annotation_status != "EXCLUDE"

sample_col <- intersect(c("Sample", "sample_gsm", "library", "orig.ident", "tissue", "Pt", "Condition"),
                        colnames(tcells@meta.data))
cell_tab <- data.frame(
  barcode = colnames(tcells),
  dataset = dataset,
  source_object = paste0(dataset, "_standalone"),
  cluster = as.character(Idents(tcells)),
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
for (nm in sample_col) cell_tab[[nm]] <- as.character(tcells[[nm]][, 1])
write_safe(cell_tab, file.path(out_tab, paste0(dataset, "_standalone_Tcell_annotation.csv")))

cd8 <- cell_tab[cell_tab$final_major_lineage == "CD8_T" &
                  cell_tab$keep_for_type_analysis &
                  cell_tab$confidence %in% c("High", "Moderate"), ]
write_safe(cd8, file.path(out_tab, paste0(dataset, "_standalone_CD8_annotation.csv")))

summ <- data.frame(
  dataset = dataset,
  n_input_tissue = n0,
  n_after_qc = n_after_qc,
  n_preT = ncol(t0),
  n_doublet = sum(t0$doublet_call == "Doublet"),
  n_T_extracted = ncol(tcells),
  n_T_kept = sum(tcells$keep_for_type_analysis),
  n_CD8_locked = nrow(cd8),
  n_low_conf_kept = sum(tcells$keep_for_type_analysis & tcells$confidence == "Low"),
  pK = pK,
  cluster_res = res_use
)
write_safe(summ, file.path(out_tab, paste0(dataset, "_standalone_summary.csv")))

saveRDS(tcells, file.path(out_obj, paste0(dataset, "_standalone_Tcells.rds")))
cat("SAVED", file.path(out_obj, paste0(dataset, "_standalone_Tcells.rds")), "\n")
cat("subtype\n")
print(table(tcells$final_subtype, useNA = "ifany"))
cat(dataset, "_STANDALONE_DONE\n", sep = "")

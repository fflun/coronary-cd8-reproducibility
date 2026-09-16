# Reviewed broad-lineage labels for the primary coronary whole-tissue atlas.
# This script preserves major_type_auto and writes a separate reviewed-v1 object.
# Cluster decisions use canonical marker prevalence, cluster-vs-rest markers,
# dataset concentration, and GSE314596 author labels where available.
.libPaths("__MACHINE_ROOT_TO_CONFIGURE__/R_libs")
suppressPackageStartupMessages({
  library(Seurat)
  library(ggplot2)
})
set.seed(20260826)
base <- "__MACHINE_ROOT_TO_CONFIGURE__/coronary_Tcell"
out <- file.path(base, "atlas")
obj <- readRDS(file.path(out, "objects", "atlas_integrated.rds"))
DefaultAssay(obj) <- "RNA"
if (inherits(obj[["RNA"]], "Assay5") && length(Layers(obj, assay = "RNA")) > 1) {
  obj <- JoinLayers(obj, assay = "RNA")
}
auto_tab <- read.csv(
  file.path(out, "results", "tables", "atlas_cluster_annotation.csv"),
  stringsAsFactors = FALSE
)
auto_map <- setNames(auto_tab$major_type, as.character(auto_tab$cluster))
obj$major_type_auto <- unname(auto_map[as.character(Idents(obj))])
if (anyNA(obj$major_type_auto)) stop("automatic broad-label audit mapping contains NA")
obj$composition_eligible <- obj$dataset %in% c(
  "GSE314596", "GSE131778", "GSE198750", "GSE317680"
)

decision <- data.frame(
  cluster = as.character(0:31),
  reviewed_label = c(
    "Fibroblast", "Myeloid", "SMC_Pericyte", "T", "T", "Endothelial",
    "SMC_Pericyte", "SMC_Pericyte", "Endothelial", "B", "Fibroblast",
    "Myeloid", "Myeloid", "NK", "Dendritic", "SMC_Pericyte",
    "SMC_Pericyte", "Mast", "Mixed_stromal_myeloid_exclude",
    "Split_cell_level", "Glial", "SMC_Pericyte", "Plasma",
    "Lymphatic_Endothelial", "Split_cell_level", "SMC_Pericyte",
    "Fibroblast", "Mixed_endothelial_stromal_exclude", "Myeloid",
    "Mixed_T_SMC_exclude", "Mixed_endothelial_myeloid_exclude", "T"
  ),
  confidence = c(
    "High", "High", "High", "High", "High", "High", "High", "High",
    "High", "High", "High", "High", "High", "High", "High", "High",
    "High", "High", "Low", "Moderate", "High", "High", "High", "High",
    "Moderate", "High", "High", "Low", "High", "Low", "Low", "Moderate"
  ),
  decision_note = c(
    "DCN/LUM/COL1A1 high; author Fibroblast1; auto Myeloid rejected",
    "CD68/C1QA/LYZ high; author Myeloid",
    "MYH11/ACTA2/RGS5 high; author ModSMC/SMCPericyte",
    "CD3D/CD3E/CD8A high",
    "CD3D/CD3E high; mainly conventional T",
    "PECAM1/VWF/CLDN5 high",
    "MYH11/ACTA2/RGS5 high",
    "MYH11/ACTA2/RGS5 high",
    "PECAM1/VWF/CLDN5 high",
    "MS4A1/CD79A high",
    "DCN/LUM/COL1A1 high; author Fibroblast2",
    "CD68/C1QA/LYZ/CSF1R high; CLDN5/VWF low despite PECAM1",
    "LYZ/CD68/CSF1R high",
    "GNLY/NKG7 high with lower CD3D",
    "FCER1A/CD1C/LYZ high",
    "ACTA2/RGS5/MYH11 high",
    "MYH11/ACTA2/RGS5 high; GSE317680-dominant",
    "TPSAB1/CPA3/KIT high",
    "simultaneous macrophage and contractile/fibroblast programs",
    "cycling cluster; split T-like and myeloid-like cells, exclude unresolved",
    "NRXN1/S100B/PLP1 high; author Glia",
    "MYH11/ACTA2/TAGLN/RGS5 high; auto Myeloid rejected",
    "JCHAIN/MZB1 high",
    "lymphatic/endothelial markers; author Lymphatic",
    "LILRA4/GZMB/PLD4 pDC program; retain only RNA-supported T cells",
    "MYH11/ACTA2/RGS5 high; GSE317680-dominant",
    "DCN/LUM/COL1A1/PDGFRA high; auto Myeloid rejected",
    "simultaneous endothelial and stromal/contractile programs",
    "CD68/C1QA/LYZ high",
    "simultaneous CD3 and MYH11/ACTA2 programs; sample/dataset concentrated",
    "simultaneous endothelial and macrophage programs",
    "CD3D/CD3E high; GSE317680-specific, retain with Moderate confidence"
  ),
  stringsAsFactors = FALSE
)

clusters_present <- sort(unique(as.character(Idents(obj))))
if (!setequal(clusters_present, decision$cluster)) {
  stop("manual decision table does not cover exactly the observed clusters")
}
idx <- match(as.character(Idents(obj)), decision$cluster)
obj$major_type_reviewed <- decision$reviewed_label[idx]
obj$major_annotation_confidence <- decision$confidence[idx]
obj$major_annotation_note <- decision$decision_note[idx]
obj$major_label_status <- "reviewed_v1"

# Resolve the two heterogeneous clusters at cell level and leave incompatible
# co-expression clusters excluded. These are marker rules, not doublet calls.
rna <- GetAssayData(obj, assay = "RNA", layer = "data")
hits <- function(gs) {
  gs <- intersect(gs, rownames(rna))
  if (length(gs) == 0) return(rep(0L, ncol(rna)))
  Matrix::colSums(rna[gs, , drop = FALSE] > 0)
}
t_hits <- hits(c("CD3D", "CD3E", "CD3G", "TRAC"))
my_hits <- hits(c("LYZ", "LST1", "FCER1G", "TYROBP", "CSF1R"))
pdc_hits <- hits(c("CLEC4C", "IL3RA", "GZMB", "TCF4", "JCHAIN"))
b_hits <- hits(c("MS4A1", "CD79A", "CD79B", "PAX5"))
ec_hits <- hits(c("PECAM1", "VWF", "CLDN5", "EMCN"))
mural_hits <- hits(c("MYH11", "ACTA2", "TAGLN", "CNN1", "RGS5", "PDGFRB"))
fibro_hits <- hits(c("DCN", "LUM", "COL1A1", "COL1A2", "PDGFRA"))
nk_hits <- hits(c("GNLY", "NKG7", "KLRF1", "NCR1"))
mast_hits <- hits(c("TPSAB1", "CPA3", "KIT", "MS4A2"))
glial_hits <- hits(c("S100B", "PLP1", "SOX10", "MPZ", "NRXN1"))
plasma_hits <- hits(c("JCHAIN", "MZB1", "SDC1", "IGHG1"))
dc_hits <- hits(c("FCER1A", "CD1C", "CLEC4C", "FLT3"))
cl <- as.character(Idents(obj))
author <- if ("cell.type" %in% colnames(obj@meta.data)) as.character(obj$cell.type) else rep(NA_character_, ncol(obj))
ds <- as.character(obj$dataset)

c19 <- cl == "19"
c19_t <- c19 & ((t_hits >= 2L & my_hits <= 1L) |
  (ds == "GSE314596" & author == "TCells" & t_hits >= 1L & my_hits <= 2L))
c19_my <- c19 & !c19_t & ((my_hits >= 2L & t_hits <= 1L) | (ds == "GSE314596" & author == "Myeloid"))
obj$major_type_reviewed[c19_t] <- "T"
obj$major_type_reviewed[c19_my] <- "Myeloid"
obj$major_type_reviewed[c19 & !c19_t & !c19_my] <- "Mixed_cycling_lineage_exclude"
obj$major_annotation_confidence[c19] <- "Moderate"
obj$major_annotation_note[c19] <- "cluster19 resolved by T/myeloid marker hits; unresolved cycling cells excluded"

c24 <- cl == "24"
c24_t <- c24 & t_hits >= 2L & pdc_hits <= 1L
c24_dc <- c24 & !c24_t
obj$major_type_reviewed[c24_t] <- "T"
obj$major_type_reviewed[c24_dc] <- "Dendritic"
obj$major_type_reviewed[c24 & !c24_t & !c24_dc] <- "Mixed_T_pDC_exclude"
obj$major_annotation_confidence[c24] <- "Moderate"
obj$major_annotation_note[c24] <- "cluster24 pDC program; only cells with >=2 T markers retained as T"

exclude_labels <- grep("_exclude$", unique(obj$major_type_reviewed), value = TRUE)
obj$major_include_composition <- !obj$major_type_reviewed %in% exclude_labels
base_eligible <- if ("composition_eligible" %in% colnames(obj@meta.data)) {
  as.logical(obj$composition_eligible)
} else {
  obj$dataset %in% c("GSE314596", "GSE131778", "GSE198750", "GSE317680")
}
obj$composition_eligible_reviewed <- base_eligible & obj$major_include_composition

cell_counts <- as.data.frame(
  table(dataset = obj$dataset, major_type_reviewed = obj$major_type_reviewed),
  stringsAsFactors = FALSE
)
names(cell_counts)[3] <- "n"
write.csv(
  decision,
  file.path(out, "results", "tables", "atlas_major_reviewed_v1_cluster_decisions.csv"),
  row.names = FALSE
)
write.csv(
  cell_counts,
  file.path(out, "results", "tables", "atlas_major_reviewed_v1_x_dataset.csv"),
  row.names = FALSE
)
write.csv(
  as.data.frame.matrix(table(obj$major_type_auto, obj$major_type_reviewed)),
  file.path(out, "results", "tables", "atlas_major_auto_x_reviewed_v1.csv")
)

support_cell <- data.frame(
  label = obj$major_type_reviewed,
  T_ge2 = t_hits >= 2L,
  Myeloid_ge2 = my_hits >= 2L,
  B_ge2 = b_hits >= 2L,
  Endothelial_ge2 = ec_hits >= 2L,
  Mural_ge2 = mural_hits >= 2L,
  Fibroblast_ge2 = fibro_hits >= 2L,
  NK_ge2 = nk_hits >= 2L,
  Mast_ge2 = mast_hits >= 2L,
  Glial_ge2 = glial_hits >= 2L,
  Plasma_ge2 = plasma_hits >= 2L,
  DC_ge2 = dc_hits >= 2L,
  pDC_ge1 = pdc_hits >= 1L,
  stringsAsFactors = FALSE
)
support <- do.call(rbind, lapply(split(support_cell, support_cell$label), function(x) {
  vals <- vapply(x[setdiff(colnames(x), "label")], mean, numeric(1))
  data.frame(
    major_type_reviewed = x$label[1],
    n = nrow(x),
    as.list(round(vals, 3)),
    stringsAsFactors = FALSE,
    check.names = FALSE
  )
}))
write.csv(
  support,
  file.path(out, "results", "tables", "atlas_major_reviewed_v1_program_support.csv"),
  row.names = FALSE
)

gate <- data.frame(
  metric = c(
    "n_cells", "n_clusters", "n_unmapped_reviewed", "n_excluded_mixed",
    "cluster19_T", "cluster19_Myeloid", "cluster19_excluded",
    "cluster24_T", "cluster24_Dendritic", "cluster24_excluded"
  ),
  value = c(
    ncol(obj), length(clusters_present), sum(is.na(obj$major_type_reviewed)),
    sum(!obj$major_include_composition), sum(c19_t), sum(c19_my),
    sum(c19 & !c19_t & !c19_my), sum(c24_t), sum(c24_dc),
    sum(c24 & !c24_t & !c24_dc)
  ),
  stringsAsFactors = FALSE
)
write.csv(gate, file.path(out, "results", "tables", "atlas_major_reviewed_v1_gate.csv"), row.names = FALSE)
if (any(is.na(obj$major_type_reviewed))) stop("reviewed labels contain NA")

reviewed_meta <- data.frame(
  barcode = colnames(obj),
  dataset = as.character(obj$dataset),
  sample_batch = as.character(obj$sample_batch),
  cluster = as.character(Idents(obj)),
  major_type_auto = as.character(obj$major_type_auto),
  major_type_reviewed = as.character(obj$major_type_reviewed),
  major_annotation_confidence = as.character(obj$major_annotation_confidence),
  major_annotation_note = as.character(obj$major_annotation_note),
  major_label_status = as.character(obj$major_label_status),
  major_include_composition = as.logical(obj$major_include_composition),
  composition_eligible_reviewed = as.logical(obj$composition_eligible_reviewed),
  stringsAsFactors = FALSE
)
saveRDS(
  reviewed_meta,
  file.path(out, "objects", "atlas_major_reviewed_v1_metadata.rds")
)
write.csv(
  reviewed_meta[, c(
    "barcode", "dataset", "sample_batch", "cluster", "major_type_auto",
    "major_type_reviewed", "major_annotation_confidence",
    "major_label_status", "major_include_composition",
    "composition_eligible_reviewed"
  )],
  file.path(out, "results", "tables", "atlas_major_reviewed_v1_cell_labels.csv"),
  row.names = FALSE
)

png(file.path(out, "results", "figures", "FigA_atlas_major_reviewed_v1_UMAP.png"),
    width = 1700, height = 1150, res = 140)
print(
  DimPlot(obj, reduction = "umap", group.by = "major_type_reviewed",
          label = TRUE, repel = TRUE, pt.size = 0.1) +
    ggtitle("Coronary atlas broad lineages | reviewed v1")
)
dev.off()

png(file.path(out, "results", "figures", "FigA_atlas_major_reviewed_v1_by_dataset.png"),
    width = 2000, height = 1500, res = 140)
print(
  DimPlot(obj, reduction = "umap", group.by = "major_type_reviewed",
          split.by = "dataset", pt.size = 0.08, ncol = 2) +
    ggtitle("Reviewed broad lineages by dataset")
)
dev.off()

cat("MAJOR_REVIEWED_V1_DONE\n")
print(table(obj$major_type_reviewed, useNA = "ifany"))
print(gate)

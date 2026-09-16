# Unified T layer from the primary atlas PLUS GSE184073 T cells.
# GSE184073 is CD45+ sorted: it enters this T object, not the tissue-proportion denominator.
# Subtype labels are subtype_auto (provisional). Not the final atlas.
.libPaths("__MACHINE_ROOT_TO_CONFIGURE__/R_libs")
suppressPackageStartupMessages({
  library(Seurat)
  library(harmony)
  library(ggplot2)
})
set.seed(20260815)
base <- "__MACHINE_ROOT_TO_CONFIGURE__/coronary_Tcell"
out <- file.path(base, "atlas")
source(file.path(base, "revision_v6", "scripts", "00_lib.R"))

obj <- readRDS(file.path(out, "objects", "atlas_integrated.rds"))
DefaultAssay(obj) <- "RNA"
if (inherits(obj[["RNA"]], "Assay5") && length(Layers(obj, assay = "RNA")) > 1) {
  obj <- JoinLayers(obj, assay = "RNA")
}
reviewed <- readRDS(file.path(out, "objects", "atlas_major_reviewed_v1_metadata.rds"))
lab_idx <- match(colnames(obj), reviewed$barcode)
if (anyNA(lab_idx) || anyDuplicated(reviewed$barcode)) stop("reviewed metadata barcode gate failed")
obj$major_type_reviewed <- reviewed$major_type_reviewed[lab_idx]
obj$major_annotation_confidence <- reviewed$major_annotation_confidence[lab_idx]
obj$major_label_status <- reviewed$major_label_status[lab_idx]
obj$major_include_composition <- reviewed$major_include_composition[lab_idx]
obj$composition_eligible_reviewed <- reviewed$composition_eligible_reviewed[lab_idx]
maj <- as.character(obj$major_type_reviewed)
tkeep <- maj == "T"
cat("reviewed T cells", sum(tkeep), "of", ncol(obj), "\n")
tcells <- subset(obj, cells = colnames(obj)[tkeep])
tcells$composition_eligible <- TRUE
tcells$sorted <- "whole_tissue"
tcells$t_entry_source <- ifelse(
  as.character(Idents(tcells)) %in% c("19", "24"),
  "reviewed_cell_level_split_T",
  "major_type_reviewed_T"
)
rm(obj); gc()

# GSE184073: use the previously DoubletFinder-clean singlet object. It is a
# T-enriched subset of a CD45+ sorted study and never enters tissue composition.
g184_path <- file.path(base, "revision_v4", "objects", "GSE184073_CD45plus_clean_singlets.rds")
if (!file.exists(g184_path)) stop("missing clean GSE184073 singlet object: ", g184_path)
cat("LOAD GSE184073 clean singlets for T layer only", g184_path, "\n")
g184 <- readRDS(g184_path)
DefaultAssay(g184) <- "RNA"
if (inherits(g184[["RNA"]], "Assay5") && length(Layers(g184, assay = "RNA")) > 1) {
  g184 <- JoinLayers(g184, assay = "RNA")
}
g184 <- DietSeurat(g184, assays = "RNA")
if ("doublet_call" %in% colnames(g184@meta.data) && any(g184$doublet_call != "Singlet")) {
  stop("GSE184073 clean object unexpectedly contains non-singlets")
}
if ("filtered_keep_v2" %in% colnames(g184@meta.data) && any(!g184$filtered_keep_v2)) {
  stop("GSE184073 clean object unexpectedly contains filtered-out cells")
}
t184 <- g184
rm(g184); gc()
t184$dataset <- "GSE184073"
t184$sorted <- "CD45plus"
t184$composition_eligible <- FALSE
t184$sample_batch <- paste("GSE184073", as.character(t184$sample_gsm), sep = "_")
t184$major_type_auto <- "T"
t184$major_type_reviewed <- "T"
t184$t_entry_source <- "GSE184073_clean_singlet_T"

shared <- intersect(rownames(tcells), rownames(t184))
tcells <- tcells[shared, ]
t184 <- t184[shared, ]
tcells <- merge(tcells, t184, add.cell.ids = c("atlas", "GSE184073"))
rm(t184); gc()
DefaultAssay(tcells) <- "RNA"
if (inherits(tcells[["RNA"]], "Assay5") && length(Layers(tcells, assay = "RNA")) > 1) {
  tcells <- JoinLayers(tcells, assay = "RNA")
}
cat("unified T cells", ncol(tcells), "\n")
print(table(tcells$dataset, useNA = "ifany"))

tcells <- NormalizeData(tcells, verbose = FALSE)
tcells <- FindVariableFeatures(tcells, nfeatures = 2000, verbose = FALSE)
tcells <- ScaleData(tcells, verbose = FALSE)
tcells <- RunPCA(tcells, npcs = 30, verbose = FALSE)
tcells <- RunHarmony(tcells, group.by.vars = "sample_batch", max_iter = 20, verbose = FALSE)
tcells <- RunUMAP(tcells, reduction = "harmony", dims = 1:20, verbose = FALSE)
tcells <- FindNeighbors(tcells, reduction = "harmony", dims = 1:20, verbose = FALSE)
tcells <- FindClusters(tcells, resolution = 0.8, verbose = FALSE)
cat("T clusters", length(unique(Idents(tcells))), "\n")

markers <- cluster_marker_table(tcells)
ann <- annotate_clusters(markers)
write.csv(ann, file.path(out, "results", "tables", "atlas_T_cluster_annotation.csv"), row.names = FALSE)
idx <- match(as.character(Idents(tcells)), as.character(ann$cluster))
tcells$subtype_auto <- ann$final_subtype[idx]
tcells$final_major_lineage <- ann$final_major_lineage[idx]
tcells$confidence <- ann$confidence[idx]
tcells$qc_flag <- ann$qc_flag[idx]
tcells$keep_for_type_analysis <- if ("keep_for_type_analysis" %in% colnames(ann)) {
  as.logical(ann$keep_for_type_analysis[idx])
} else if ("annotation_status" %in% colnames(ann)) {
  ann$annotation_status[idx] != "EXCLUDE"
} else {
  rep(TRUE, ncol(tcells))
}
tcells$label_status <- "provisional_auto"
print(table(tcells$subtype_auto, tcells$dataset))

saveRDS(tcells, file.path(out, "objects", "atlas_Tcells_annotated.rds"))
write.csv(
  data.frame(
    barcode = colnames(tcells),
    dataset = tcells$dataset,
    sample_batch = tcells$sample_batch,
    sorted = tcells$sorted,
    composition_eligible = tcells$composition_eligible,
    t_entry_source = tcells$t_entry_source,
    cluster = as.character(Idents(tcells)),
    major_type_reviewed = "T",
    subtype_auto = tcells$subtype_auto,
    final_major_lineage = tcells$final_major_lineage,
    confidence = tcells$confidence,
    keep_for_type_analysis = tcells$keep_for_type_analysis,
    label_status = tcells$label_status
  ),
  file.path(out, "results", "tables", "atlas_Tcell_annotation.csv"),
  row.names = FALSE
)

png(file.path(out, "results", "figures", "FigA_T_subtype_UMAP.png"), width = 1600, height = 1100, res = 140)
print(DimPlot(tcells, reduction = "umap", group.by = "subtype_auto", label = TRUE, repel = TRUE, pt.size = 0.2) +
        ggtitle("Unified T subtypes (provisional auto) | 184073 in T layer only"))
dev.off()
png(file.path(out, "results", "figures", "FigA_T_dataset_UMAP.png"), width = 1400, height = 1000, res = 140)
print(DimPlot(tcells, reduction = "umap", group.by = "dataset", pt.size = 0.2) +
        ggtitle("Unified T cells by dataset"))
dev.off()
cat("ATLAS_T_DONE provisional; not final atlas\n")

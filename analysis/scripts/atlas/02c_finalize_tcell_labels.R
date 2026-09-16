# Reviewed-v1 T-cell subtype labels for the unified T layer.
# Preserves subtype_auto and writes separate metadata; no Seurat object overwrite.
.libPaths("__MACHINE_ROOT_TO_CONFIGURE__/R_libs")
suppressPackageStartupMessages({
  library(Seurat)
  library(ggplot2)
})
base <- "__MACHINE_ROOT_TO_CONFIGURE__/coronary_Tcell"
out <- file.path(base, "atlas")
tobj <- readRDS(file.path(out, "objects", "atlas_Tcells_annotated.rds"))

decision <- data.frame(
  cluster = as.character(0:15),
  t_lineage_reviewed = c(
    "CD8_T", "CD4_T", "CD8_T", "CD4_T", "CD8_T", "Mixed_T",
    "CD4_T", "CD4_T", "MAIT_like", "CD4_T", "CD4_T", "CD8_T",
    "Mixed_T", "Mixed_T", "Mixed_T", "Innate_like_T"
  ),
  t_subtype_reviewed = c(
    "CD8_GZMK_memory", "CD4_KLRB1_memory", "CD8_GZMK_effector",
    "CD4_CCR6_memory", "CD8_cytotoxic", "Naive_Tcm_mixed",
    "CD4_naive_Tcm", "CD4_IL7R_KLRB1_memory", "MAIT_like_pending",
    "Treg", "CD4_naive_Tcm", "CD8_Temra", "Mixed_memory_T",
    "Cycling_T_unresolved_lineage", "IFN_high_T_unresolved_lineage",
    "Innate_like_T_pending"
  ),
  t_state_reviewed = c(
    "GZMK_memory", "memory", "GZMK_effector", "memory", "cytotoxic",
    "naive_Tcm", "naive_Tcm", "memory", "MAIT_like", "regulatory",
    "naive_Tcm", "Temra", "memory", "cycling", "IFN_high", "innate_like"
  ),
  confidence = c(
    "High", "High", "High", "High", "High", "Moderate", "High", "High",
    "Moderate", "High", "High", "High", "Low", "Moderate", "Moderate", "Low"
  ),
  qc_flag = c(
    "none", "none", "none", "none", "none", "mixed_CD4_CD8",
    "dataset_dominant", "none", "requires_TCR_or_ADT_confirmation",
    "dataset_dominant", "dataset_dominant", "none", "mixed_lineage",
    "state_not_lineage", "state_not_lineage;dataset_dominant",
    "TYROBP_LST1_myeloid_program"
  ),
  keep_for_subtype_analysis = c(
    TRUE, TRUE, TRUE, TRUE, TRUE, TRUE, TRUE, TRUE, TRUE, TRUE, TRUE,
    TRUE, TRUE, TRUE, TRUE, FALSE
  ),
  decision_note = c(
    "CD8A/B and GZMK high; lower terminal cytotoxic markers",
    "CD4/KLRB1/IL7R memory program",
    "CD8/GZMK with CCL3/CCL4/IFNG and NKG7 activation",
    "CD4/IL7R with CCR6 memory program",
    "CD8 with NKG7/GNLY/GZMB/PRF1 cytotoxic program",
    "TCF7/LEF1/CCR7/SELL high but CD4/CD8 lineage mixed",
    "CD4 with TCF7/LEF1/CCR7/SELL naive-Tcm program",
    "CD4/IL7R/KLRB1 memory program",
    "SLC4A10/KLRB1 high; MAIT-like pending TCR or ADT confirmation",
    "FOXP3/IL2RA/CTLA4/IKZF2 regulatory program",
    "CD4 with TCF7/CCR7/SELL/IL7R naive-Tcm program",
    "CD8 with FGFBP2/CX3CR1/GNLY/GZMB/GZMH terminal effector program",
    "mixed CD4/CD8 memory program without a stable lineage-specific subtype",
    "MKI67/TOP2A/STMN1 cycling state; lineage unresolved",
    "IFIT1/ISG15/MX1 interferon state; lineage unresolved",
    "CD3E/TRDC/KLRB1 with TYROBP/LST1; innate-like T pending, exclude from conventional T"
  ),
  stringsAsFactors = FALSE
)

clusters_present <- sort(unique(as.character(Idents(tobj))))
if (!setequal(clusters_present, decision$cluster)) stop("T decision table does not cover observed clusters")
idx <- match(as.character(Idents(tobj)), decision$cluster)
tobj$t_lineage_reviewed <- decision$t_lineage_reviewed[idx]
tobj$t_subtype_reviewed <- decision$t_subtype_reviewed[idx]
tobj$t_state_reviewed <- decision$t_state_reviewed[idx]
tobj$t_annotation_confidence <- decision$confidence[idx]
tobj$t_qc_flag_reviewed <- decision$qc_flag[idx]
tobj$t_keep_for_subtype_analysis <- decision$keep_for_subtype_analysis[idx]
tobj$t_annotation_note <- decision$decision_note[idx]
tobj$t_label_status <- "reviewed_v1"

cd <- read.csv(file.path(out, "results", "tables", "atlas_T_cluster_x_dataset.csv"),
               stringsAsFactors = FALSE)
cd_idx <- match(as.character(Idents(tobj)), as.character(cd$cluster))
if (anyNA(cd_idx)) stop("T cluster concentration mapping failed")
tobj$t_max_dataset <- cd$max_dataset[cd_idx]
tobj$t_max_dataset_frac <- cd$max_dataset_frac[cd_idx]
tobj$t_dataset_flag <- cd$dataset_flag[cd_idx]

reviewed_meta <- data.frame(
  barcode = colnames(tobj),
  dataset = as.character(tobj$dataset),
  sample_batch = as.character(tobj$sample_batch),
  composition_eligible = as.logical(tobj$composition_eligible),
  cluster = as.character(Idents(tobj)),
  subtype_auto = as.character(tobj$subtype_auto),
  t_lineage_reviewed = as.character(tobj$t_lineage_reviewed),
  t_subtype_reviewed = as.character(tobj$t_subtype_reviewed),
  t_state_reviewed = as.character(tobj$t_state_reviewed),
  t_annotation_confidence = as.character(tobj$t_annotation_confidence),
  t_qc_flag_reviewed = as.character(tobj$t_qc_flag_reviewed),
  t_keep_for_subtype_analysis = as.logical(tobj$t_keep_for_subtype_analysis),
  t_label_status = as.character(tobj$t_label_status),
  t_max_dataset = as.character(tobj$t_max_dataset),
  t_max_dataset_frac = as.numeric(tobj$t_max_dataset_frac),
  t_dataset_flag = as.character(tobj$t_dataset_flag),
  stringsAsFactors = FALSE
)
if (anyNA(reviewed_meta$t_subtype_reviewed) || anyDuplicated(reviewed_meta$barcode)) {
  stop("T reviewed metadata gate failed")
}
saveRDS(reviewed_meta, file.path(out, "objects", "atlas_T_reviewed_v1_metadata.rds"))
write.csv(reviewed_meta, file.path(out, "results", "tables", "atlas_T_reviewed_v1_cell_labels.csv"),
          row.names = FALSE)
write.csv(decision, file.path(out, "results", "tables", "atlas_T_reviewed_v1_cluster_decisions.csv"),
          row.names = FALSE)
write.csv(
  as.data.frame.matrix(table(tobj$subtype_auto, tobj$t_subtype_reviewed)),
  file.path(out, "results", "tables", "atlas_T_auto_x_reviewed_v1.csv")
)
write.csv(
  as.data.frame.matrix(table(tobj$t_subtype_reviewed, tobj$dataset)),
  file.path(out, "results", "tables", "atlas_T_reviewed_v1_subtype_x_dataset.csv")
)

gate <- data.frame(
  metric = c(
    "n_T_cells", "n_T_clusters", "n_reviewed_subtypes", "n_label_NA",
    "n_keep_subtype_analysis", "n_low_confidence", "n_dataset_dominant"
  ),
  value = c(
    ncol(tobj), length(clusters_present), length(unique(tobj$t_subtype_reviewed)),
    sum(is.na(tobj$t_subtype_reviewed)), sum(tobj$t_keep_for_subtype_analysis),
    sum(tobj$t_annotation_confidence == "Low"), sum(tobj$t_dataset_flag == "dataset_dominant")
  ),
  stringsAsFactors = FALSE
)
write.csv(gate, file.path(out, "results", "tables", "atlas_T_reviewed_v1_gate.csv"), row.names = FALSE)

png(file.path(out, "results", "figures", "FigA_T_reviewed_v1_subtype_UMAP.png"),
    width = 1700, height = 1150, res = 140)
print(
  DimPlot(tobj, reduction = "umap", group.by = "t_subtype_reviewed",
          label = TRUE, repel = TRUE, pt.size = 0.15) +
    ggtitle("Unified T-cell subtypes | reviewed v1")
)
dev.off()

png(file.path(out, "results", "figures", "FigA_T_reviewed_v1_state_UMAP.png"),
    width = 1500, height = 1050, res = 140)
print(
  DimPlot(tobj, reduction = "umap", group.by = "t_state_reviewed",
          label = TRUE, repel = TRUE, pt.size = 0.15) +
    ggtitle("Unified T-cell states | reviewed v1")
)
dev.off()

cat("T_REVIEWED_V1_DONE\n")
print(table(tobj$t_subtype_reviewed, tobj$dataset))
print(gate)

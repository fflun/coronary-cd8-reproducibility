suppressMessages(library(Seurat))
base <- "/home/data/t130627/coronary_Tcell"

obj <- readRDS(file.path(base, "four_dataset_annotated_v2.rds"))

# Correct group_analysis:
#   Control        = Ctl (GSE317680) + Normal (GSE198750)
#   Atherosclerosis = Athero (GSE317680) + CAD (GSE131778) + GSE184073 SAP/ACS
#   CAV            = CAV (GSE317680) independent, NOT merged into CAD/Athero
grp <- rep(NA_character_, ncol(obj))
grp[obj$condition %in% c("Ctl", "Normal")] <- "Control"
grp[obj$condition %in% c("Athero", "CAD")] <- "Atherosclerosis"
grp[obj$condition == "CAV"] <- "CAV"
obj$group_analysis <- factor(grp)
cat("group_analysis table:\n")
print(table(obj$group_analysis, useNA="ifany"))
cat("NA:", sum(is.na(grp)), "\n")

# sanity: group_analysis x condition
cat("\ngroup_analysis x condition:\n")
print(table(obj$group_analysis, obj$condition))

# composition WITHOUT GSE184073 (sorted cohort excluded from whole-tissue)
unsorted <- subset(obj, subset = dataset != "GSE184073")
unsorted <- subset(unsorted, subset = !is.na(group_analysis))

tab_cond <- table(unsorted$celltype, unsorted$condition)
tab_grp  <- table(unsorted$celltype, unsorted$group_analysis)
tab_ds   <- table(unsorted$celltype, unsorted$dataset)
write.csv(as.data.frame.matrix(tab_cond), file.path(base, "celltype_x_condition_v3.csv"))
write.csv(as.data.frame.matrix(tab_grp),  file.path(base, "celltype_x_group_v3.csv"))
write.csv(as.data.frame.matrix(tab_ds),   file.path(base, "celltype_x_dataset_v3.csv"))
cat("\ncelltype x group_analysis (v3):\n")
print(tab_grp)

# ============ T cell subtype tables with corrected group ============
tcells <- readRDS(file.path(base, "four_ds_TCells_annotated_v2.rds"))
tcells$condition <- obj$condition[colnames(tcells)]
tcells$group_analysis <- obj$group_analysis[colnames(tcells)]
tcells$condition_detail <- obj$condition_detail[colnames(tcells)]

st <- table(tcells$dataset, tcells$subtype8)
ct <- table(tcells$condition, tcells$subtype8)
cd <- table(tcells$condition_detail, tcells$subtype8)
gt <- table(tcells$group_analysis, tcells$subtype8)
write.csv(as.data.frame.matrix(st), file.path(base, "four_ds_subtype8_x_dataset_v3.csv"))
write.csv(as.data.frame.matrix(ct), file.path(base, "four_ds_subtype8_x_condition_v3.csv"))
write.csv(as.data.frame.matrix(cd), file.path(base, "four_ds_subtype8_x_condition_detail_v3.csv"))
write.csv(as.data.frame.matrix(gt), file.path(base, "four_ds_subtype8_x_group_v3.csv"))
cat("\nT cell subtype8 x group_analysis (v3):\n")
print(gt)

saveRDS(obj, file.path(base, "four_dataset_annotated_v3.rds"))
saveRDS(tcells, file.path(base, "four_ds_TCells_annotated_v3.rds"))
cat("\nSAVED v3 objects + tables\n")
cat("GROUP_FIX_DONE\n")

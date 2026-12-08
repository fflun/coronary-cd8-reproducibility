suppressMessages(library(Seurat))
base <- "/home/data/t130627/coronary_Tcell"

# ========== Fix 1: GSE317680 condition missing ==========
obj <- readRDS(file.path(base, "four_dataset_annotated.rds"))
cat("Before fix: condition NA count =", sum(is.na(obj$condition)), "\n")

# GSE317680: condition from Condition (Ctl/Athero/CAV)
is317 <- obj$dataset == "GSE317680"
obj$condition[is317] <- as.character(obj$Condition[is317])
obj$condition <- factor(obj$condition)
cat("After fix: condition table\n")
print(table(obj$condition, useNA="ifany"))
cat("NA count:", sum(is.na(obj$condition)), "\n")

# group: Disease vs Normal (CAV stays in Disease but kept separate via condition_detail)
obj$group <- ifelse(obj$condition == "Normal", "Normal", "Disease")
cat("group table:\n")
print(table(obj$group, useNA="ifany"))

# ========== Fix 2: recompute composition tables WITHOUT GSE184073 (CD45+ sorted) ==========
full <- subset(obj, subset = !is.na(condition))          # drop any NA condition
unsorted <- subset(full, subset = dataset != "GSE184073") # exclude sorted cohort from whole-tissue composition
cat("\n=== composition WITHOUT GSE184073 ===\n")
tab_cond <- table(unsorted$celltype, unsorted$condition)
write.csv(as.data.frame.matrix(tab_cond), file.path(base, "celltype_x_condition_v2.csv"))
tab_grp <- table(unsorted$celltype, unsorted$group)
write.csv(as.data.frame.matrix(tab_grp), file.path(base, "celltype_x_group_v2.csv"))
tab_ds <- table(unsorted$celltype, unsorted$dataset)
write.csv(as.data.frame.matrix(tab_ds), file.path(base, "celltype_x_dataset_v2.csv"))
print(rowSums(tab_cond))

# ========== Fix 3: T cell subtypes - withdraw gdT/Treg labels not meeting panel ==========
tcells <- readRDS(file.path(base, "four_ds_TCells_annotated.rds"))
cat("\nT cell subtype8 before withdraw:\n")
print(table(tcells$subtype8))

# Withdraw: cl16 (gdT: TRDC 3.3% only) and cl17 (Treg: FOXP3 0%) -> Other/Ambiguous
old_annot <- as.character(tcells$subtype8)
old_annot[tcells$seurat_clusters == "16"] <- "Other_conventional_T"
old_annot[tcells$seurat_clusters == "17"] <- "Other_conventional_T"
tcells$subtype8 <- factor(old_annot, levels = c(
  "Naive_Tcm","Conv_CD4_mem","GZMK_em_CD8","Cytotoxic_CD8","Temra",
  "Treg","MAIT","gamma_delta_T","Other_conventional_T",
  "NK_like_excluded","Low_quality_Doublet"))
cat("\nT cell subtype8 after withdraw:\n")
print(table(tcells$subtype8))

# T-cell tables by condition/group (with fixed condition)
tcells$condition <- obj$condition[colnames(tcells)]
tcells$group <- obj$group[colnames(tcells)]
tcells$condition_detail <- obj$condition_detail[colnames(tcells)]
st2 <- table(tcells$dataset, tcells$subtype8)
write.csv(as.data.frame.matrix(st2), file.path(base, "four_ds_subtype8_x_dataset_v2.csv"))
ct2 <- table(tcells$condition, tcells$subtype8)
write.csv(as.data.frame.matrix(ct2), file.path(base, "four_ds_subtype8_x_condition_v2.csv"))
cd2 <- table(tcells$condition_detail, tcells$subtype8)
write.csv(as.data.frame.matrix(cd2), file.path(base, "four_ds_subtype8_x_condition_detail_v2.csv"))
gt2 <- table(tcells$group, tcells$subtype8)
write.csv(as.data.frame.matrix(gt2), file.path(base, "four_ds_subtype8_x_group_v2.csv"))
cat("\ncondition x subtype8 (v2):\n")
print(ct2)
cat("\ngroup x subtype8 (v2):\n")
print(gt2)

saveRDS(obj, file.path(base, "four_dataset_annotated_v2.rds"))
saveRDS(tcells, file.path(base, "four_ds_TCells_annotated_v2.rds"))
cat("\nSAVED v2 objects\n")
cat("FIX_DONE\n")

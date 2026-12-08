suppressMessages(library(Seurat))
base <- "/home/data/t130627/coronary_Tcell"
tcells <- readRDS(file.path(base, "four_ds_TCells_subset.rds"))

annot <- c(
  "0"  = "Cytotoxic_CD8",
  "1"  = "Other_conventional_T",
  "2"  = "Conv_CD4_mem",
  "3"  = "Conv_CD4_mem",
  "4"  = "Other_conventional_T",
  "5"  = "Cytotoxic_CD8",
  "6"  = "Conv_CD4_mem",
  "7"  = "Other_conventional_T",
  "8"  = "Cytotoxic_CD8",
  "9"  = "Cytotoxic_CD8",
  "10" = "Other_conventional_T",
  "11" = "Temra",
  "12" = "Other_conventional_T",
  "13" = "Other_conventional_T",
  "14" = "Conv_CD4_mem",
  "15" = "Other_conventional_T",
  "16" = "gamma_delta_T",
  "17" = "Treg",
  "18" = "Other_conventional_T",
  "19" = "Low_quality_Doublet"
)

tcells$subtype8 <- unname(annot[as.character(Idents(tcells))])
tcells$subtype8 <- factor(tcells$subtype8, levels = c(
  "Naive_Tcm","Conv_CD4_mem","GZMK_em_CD8","Cytotoxic_CD8","Temra",
  "Treg","MAIT","gamma_delta_T","Other_conventional_T",
  "NK_like_excluded","Low_quality_Doublet"))

tab <- table(tcells$subtype8)
print(tab)
cat("total:", sum(tab), "\n")

# by dataset and condition
st <- table(tcells$dataset, tcells$subtype8)
write.csv(as.data.frame.matrix(st), file.path(base, "four_ds_subtype8_x_dataset.csv"))
ct <- table(tcells$condition, tcells$subtype8)
write.csv(as.data.frame.matrix(ct), file.path(base, "four_ds_subtype8_x_condition.csv"))
cd <- table(tcells$condition_detail, tcells$subtype8)
write.csv(as.data.frame.matrix(cd), file.path(base, "four_ds_subtype8_x_condition_detail.csv"))

saveRDS(tcells, file.path(base, "four_ds_TCells_annotated.rds"))
cat("SAVED four_ds_TCells_annotated.rds\n")
cat("ANNOTATION_DONE\n")

## Write subtype8 labels for GSE218166 and save
## Input: D:/GSE218166_TCells.rds
## Output: D:/GSE218166_TCells_annotated.rds + counts csvs
source("config/paths.R")
suppressMessages(library(Seurat))
tcells <- readRDS(paths$obj(paths$GSE218166_TCells))
DefaultAssay(tcells) <- "RNA"

annot <- c(
  "0"  = "Conv_CD4_mem",
  "1"  = "Conv_CD4_mem",
  "2"  = "Conv_CD4_mem",
  "3"  = "Conv_CD4_mem",
  "4"  = "GZMK_em_CD8",
  "5"  = "Conv_CD4_mem",
  "6"  = "Other_conventional_T",
  "7"  = "Other_conventional_T",
  "8"  = "Doublet_likely",
  "9"  = "GZMK_em_CD8",
  "10" = "Cytotoxic_CD8",
  "11" = "Conv_CD4_mem",
  "12" = "Low_quality_Doublet",
  "13" = "Low_quality_Doublet"
)

tcells$subtype8 <- unname(annot[as.character(Idents(tcells))])
tcells$subtype8 <- factor(tcells$subtype8, levels = c(
  "Naive_Tcm","Conv_CD4_mem","GZMK_em_CD8","Cytotoxic_CD8","Temra",
  "Treg","MAIT","gamma_delta_T","Other_conventional_T",
  "NK_like_excluded","Low_quality_Doublet","Doublet_likely"))

tab <- table(tcells$subtype8)
print(tab)
cat("total:", sum(tab), "\n")

write.csv(as.data.frame(tab), paths$tab("GSE218166_Tcell_subtype8_counts.csv"))
st <- table(tcells$Level_nature2016, tcells$subtype8)
print(st)
write.csv(as.data.frame.matrix(st), paths$tab("GSE218166_Level_x_subtype8.csv"))

saveRDS(tcells, paths$obj(paths$GSE218166_TCells_ann))
cat("SAVED", paths$obj(paths$GSE218166_TCells_ann), "\n")
cat("DONE\n")

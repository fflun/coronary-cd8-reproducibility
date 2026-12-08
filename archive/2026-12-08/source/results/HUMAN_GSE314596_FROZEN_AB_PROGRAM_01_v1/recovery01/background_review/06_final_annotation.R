## Write subtype8 labels (manual per-cluster annotation) and save annotated object
## Input: D:/GSE314596_TCells_subset.rds
## Output: D:/GSE314596_TCells_annotated.rds + counts csvs
source("config/paths.R")
suppressMessages(library(Seurat))
tcells <- readRDS(paths$obj(paths$GSE314596_TCells))
DefaultAssay(tcells) <- "RNA"

# Manual annotation per cluster, following the 8-subtype priority rules
# (QC/doublet -> gdT -> MAIT -> Treg -> Temra -> Cytotoxic CD8 -> GZMK em -> Naive/Tcm -> Conv CD4 -> Other)
annot <- c(
  "0"  = "GZMK_em_CD8",
  "1"  = "Naive_Tcm",
  "2"  = "Conv_CD4_mem",
  "3"  = "Conv_CD4_mem",
  "4"  = "Conv_CD4_mem",
  "5"  = "GZMK_em_CD8",
  "6"  = "Conv_CD4_mem",
  "7"  = "gamma_delta_T",
  "8"  = "Treg",
  "9"  = "GZMK_em_CD8",
  "10" = "Naive_Tcm",
  "11" = "Cytotoxic_CD8",
  "12" = "Naive_Tcm",
  "13" = "Cytotoxic_CD8",
  "14" = "Other_conventional_T",
  "15" = "Conv_CD4_mem",
  "16" = "Cytotoxic_CD8",
  "17" = "gamma_delta_T",
  "18" = "GZMK_em_CD8",
  "19" = "Naive_Tcm",
  "20" = "Temra",
  "21" = "MAIT",
  "22" = "Cytotoxic_CD8",
  "23" = "Conv_CD4_mem",
  "24" = "NK_like_excluded",
  "25" = "Naive_Tcm",
  "26" = "Low_quality_Doublet",
  "27" = "Other_conventional_T",
  "28" = "Low_quality_Doublet"
)

tcells$subtype8 <- unname(annot[as.character(Idents(tcells))])
tcells$subtype8 <- factor(tcells$subtype8, levels = c(
  "Naive_Tcm","Conv_CD4_mem","GZMK_em_CD8","Cytotoxic_CD8","Temra",
  "Treg","MAIT","gamma_delta_T","Other_conventional_T",
  "NK_like_excluded","Low_quality_Doublet"))

tab <- table(tcells$subtype8)
print(tab)
cat("\ntotal:", sum(tab), "\n")
cat("8-main subtypes:", sum(tab[1:8]), "(", round(100*sum(tab[1:8])/sum(tab),1), "% )\n")
cat("excluded (NK-like + lowQ):", sum(tab[10:11]), "(", round(100*sum(tab[10:11])/sum(tab),1), "% )\n")

write.csv(as.data.frame(tab), paths$tab("GSE314596_Tcell_subtype8_counts.csv"))

# sample x subtype table
st <- table(tcells$sampleID, tcells$subtype8)
write.csv(as.data.frame.matrix(st), paths$tab("GSE314596_Tcell_sample_x_subtype8.csv"))

# summary by disease/HF
for (meta in c("HF", "Disease", "Stent")) {
  cat("\n=== subtype8 x", meta, "===\n")
  m <- table(tcells@meta.data[[meta]], tcells$subtype8)
  print(m)
}
saveRDS(tcells, paths$obj(paths$GSE314596_TCells_ann))
cat("\nSAVED", paths$obj(paths$GSE314596_TCells_ann), "\n")
cat("ANNOTATION_DONE\n")

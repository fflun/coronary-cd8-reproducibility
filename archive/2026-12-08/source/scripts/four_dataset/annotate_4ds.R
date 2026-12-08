suppressMessages(library(Seurat))
base <- "/home/data/t130627/coronary_Tcell"
obj <- readRDS(file.path(base, "four_dataset_integrated.rds"))

# Manual annotation of 38 clusters (report 12-celltype framework)
annot <- c(
  "0"  = "SMC", "1" = "SMC", "8" = "SMC", "10" = "SMC", "18" = "MSC",
  "2"  = "Macrophage", "3" = "Macrophage", "13" = "Macrophage", "16" = "Macrophage",
  "31" = "Macrophage", "36" = "Macrophage", "37" = "Macrophage", "23" = "MSC",
  "4"  = "EC", "17" = "EC", "21" = "EC", "34" = "EC",
  "5"  = "Fibroblast", "6" = "Fibroblast", "7" = "Fibroblast", "11" = "Fibroblast",
  "15" = "Fibroblast", "25" = "Fibroblast",
  "14" = "MSC", "22" = "MSC", "29" = "MSC",
  "19" = "DC",
  "9"  = "T cell", "12" = "T cell", "32" = "T cell", "33" = "T cell", "35" = "T cell",
  "20" = "NK",
  "24" = "Proliferating",
  "27" = "B cell", "30" = "Plasma cell",
  "26" = "Mast cell",
  "28" = "Neuron"
)

obj$celltype <- unname(annot[as.character(Idents(obj))])
cat("celltype table:\n")
print(table(obj$celltype))

tab <- table(obj$celltype, obj$condition)
write.csv(as.data.frame.matrix(tab), file.path(base, "celltype_x_condition.csv"))
tab2 <- table(obj$celltype, obj$dataset)
write.csv(as.data.frame.matrix(tab2), file.path(base, "celltype_x_dataset.csv"))
tab3 <- table(obj$celltype, obj$condition_detail)
write.csv(as.data.frame.matrix(tab3), file.path(base, "celltype_x_condition_detail.csv"))

# report framework: disease vs normal groups
obj$group <- ifelse(obj$condition == "Normal", "Normal", "Disease")
tab4 <- table(obj$celltype, obj$group)
write.csv(as.data.frame.matrix(tab4), file.path(base, "celltype_x_group.csv"))

saveRDS(obj, file.path(base, "four_dataset_annotated.rds"))
cat("SAVED four_dataset_annotated.rds\n")
cat("CELLTYPE_DONE\n")

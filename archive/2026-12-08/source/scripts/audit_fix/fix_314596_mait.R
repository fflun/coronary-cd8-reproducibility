source("config/paths.R")
suppressMessages(library(Seurat))
obj <- readRDS(paths$obj(paths$GSE314596_TCells_ann))

cat("Before:\n")
print(table(obj$subtype8))
lv <- levels(obj$subtype8)
newlv <- c(lv[lv != "MAIT"], "MAIT_like_pending")
old_annot <- as.character(obj$subtype8)
old_annot[old_annot == "MAIT"] <- "MAIT_like_pending"
obj$subtype8 <- factor(old_annot, levels = newlv)
cat("\nAfter MAIT relabel:\n")
print(table(obj$subtype8))

cat("\nHF x subtype8 (T cell object, 45,820):\n")
print(table(obj$HF, obj$subtype8))
hf_tab <- table(obj$HF, obj$subtype8)
write.csv(as.data.frame.matrix(hf_tab), paths$tab("GSE314596_HF_x_subtype8_corrected.csv"))

hf_sub <- obj@meta.data[obj$HF %in% c("Donor","ICM","NICM"), c("HF","subtype8")]
prop <- round(100*prop.table(table(hf_sub$HF, hf_sub$subtype8), 1), 1)
cat("\nHF x subtype8 row %:\n")
print(prop)

saveRDS(obj, paths$obj(paths$GSE314596_TCells_ann))
cat("\nSAVED (MAIT relabeled)\n")
cat("FIX_DONE\n")

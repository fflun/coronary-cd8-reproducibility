suppressMessages(library(Seurat))
base <- "__MACHINE_ROOT_TO_CONFIGURE__/coronary_Tcell"

obj <- readRDS(file.path(base, "GSE198750_merged_raw.rds"))
cat("GSE198750 total:", ncol(obj), "\n")
print(table(obj$tissue))
print(table(obj$sample_gsm, obj$tissue))
cat("per-sample nFeature medians:\n")
print(tapply(obj$nFeature_RNA, obj$sample_gsm, median))

# coronary arteries only: tissue contains CA
keep <- grepl("CA", obj$tissue)
cat("\ncoronary subset:", sum(keep), "cells\n")
print(table(obj$sample_gsm[keep]))
obj_ca <- obj[, keep]
saveRDS(obj_ca, file.path(base, "GSE198750_coronary_raw.rds"))
cat("SAVED GSE198750_coronary_raw.rds\n")
cat("DONE_SUBSET\n")

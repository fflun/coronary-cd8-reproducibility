suppressMessages(library(Seurat))
base <- "__MACHINE_ROOT_TO_CONFIGURE__/coronary_Tcell"

# ---------- GSE131778: single txt.gz, 8 libraries by barcode suffix ----------
f <- file.path(base, "GSE131778", "GSE131778_human_coronary_scRNAseq_wirka_et_al_GEO.txt.gz")
cat("reading GSE131778 matrix...\n")
m <- read.table(gzfile(f), sep="\t", header=TRUE, row.names=1, check.names=FALSE)
cat("matrix:", nrow(m), "x", ncol(m), "\n")
m <- as.matrix(m)
m <- Matrix::Matrix(m, sparse=TRUE)

lib <- sub(".*-", "", colnames(m))
cat("libraries:\n")
print(table(lib))

obj <- CreateSeuratObject(counts=m, project="GSE131778", min.cells=3, min.features=200)
obj$library <- lib
obj$dataset <- "GSE131778"
obj$condition <- "CAD"
cat("GSE131778:", ncol(obj), "cells\n")
print(table(obj$library))
saveRDS(obj, file.path(base, "GSE131778_merged_raw.rds"))
cat("SAVED GSE131778_merged_raw.rds\n")
cat("DONE_131778\n")

## Load GSE218166 raw matrices (TAB-separated in gz) and merge two GSMs (R-devel)
## Input: D:/GSE218166/*.gz (from GSE218166_RAW.tar)
## Output: D:/GSE218166_merged_raw.rds (27,899 cells)
source("config/paths.R")
suppressMessages(library(Seurat))

read_gzmat <- function(path) {
  con <- gzfile(path, open="rt")
  on.exit(close(con))
  m <- read.table(con, sep="\t", header=TRUE, row.names=1, check.names=FALSE)
  Matrix::Matrix(as.matrix(m), sparse=TRUE)
}

info1 <- read.csv(gzfile("data/raw/GSE218166_extracted/GSM6735811_CellInfo.csv.gz"), row.names=1, check.names=FALSE)
cat("GSM6735811 cells:", nrow(info1), "\n")
m1 <- read_gzmat("data/raw/GSE218166_extracted/GSM6735811_GeneMatrix_counts.csv.gz")
cat("GSM6735811 matrix:", nrow(m1), "x", ncol(m1), "\n")
stopifnot(ncol(m1) == nrow(info1))
obj1 <- CreateSeuratObject(counts=m1, project="GSE218166", min.cells=3, min.features=200)
obj1[["tech"]] <- "FL"
obj1[["sample_gsm"]] <- "GSM6735811"
for (col in colnames(info1)) obj1[[col]] <- info1[[col]]
cat("obj1:", ncol(obj1), "cells,", nrow(obj1), "genes\n")

info2 <- read.csv(gzfile("data/raw/GSE218166_extracted/GSM6753958_sepDE3_CellInfo.csv.gz"), row.names=1, check.names=FALSE)
cat("GSM6753958 cells:", nrow(info2), "\n")
m2 <- read_gzmat("data/raw/GSE218166_extracted/GSM6753958_sepDE3_GeneMatrix_counts.csv.gz")
cat("GSM6753958 matrix:", nrow(m2), "x", ncol(m2), "\n")
stopifnot(ncol(m2) == nrow(info2))
obj2 <- CreateSeuratObject(counts=m2, project="GSE218166", min.cells=3, min.features=200)
obj2[["tech"]] <- "3DE"
obj2[["sample_gsm"]] <- "GSM6753958"
for (col in colnames(info2)) obj2[[col]] <- info2[[col]]
cat("obj2:", ncol(obj2), "cells,", nrow(obj2), "genes\n")

obj <- merge(obj1, obj2)
obj <- NormalizeData(obj, verbose=FALSE)
cat("MERGED:", ncol(obj), "cells\n")
cat("Level_nature2016:\n"); print(table(obj$Level_nature2016))
cat("tech:\n"); print(table(obj$tech))
saveRDS(obj, paths$obj(paths$GSE218166_merged))
cat("SAVED", paths$obj(paths$GSE218166_merged), "\n")
cat("GSE218166_LOAD_DONE\n")

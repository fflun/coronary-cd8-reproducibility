suppressMessages(library(Seurat))
suppressMessages(library(Matrix))
base <- "__MACHINE_ROOT_TO_CONFIGURE__/coronary_Tcell"

# ---------- GSE198750: 11 samples, 10x 5' format ----------
load_198750 <- function() {
  dir <- file.path(base, "GSE198750")
  tarfiles <- list.files(dir, pattern="GSM.*\\.tar\\.gz$", full.names=TRUE)
  objs <- list()
  for (tf in tarfiles) {
    gsm <- sub("_RAW.*", "", basename(tf))
    gsm <- sub("_patient.*", "", gsm)
    # extract to temp dir
    tmp <- file.path(dir, "extracted", sub("\\.tar\\.gz$", "", basename(tf)))
    dir.create(tmp, recursive=TRUE, showWarnings=FALSE)
    system(paste("tar -xzf", shQuote(tf), "-C", shQuote(tmp)))
    inner <- list.dirs(tmp, recursive=FALSE)[1]
    mtx <- readMM(gzfile(file.path(inner, "matrix.mtx.gz")))
    bc <- readLines(gzfile(file.path(inner, "barcodes.tsv.gz")))
    feat <- read.table(gzfile(file.path(inner, "features.tsv.gz")), sep="\t", header=FALSE)
    if (ncol(feat) >= 2) rownames(mtx) <- make.unique(feat$V2) else rownames(mtx) <- feat$V1
    colnames(mtx) <- bc
    obj <- CreateSeuratObject(counts=mtx, project="GSE198750", min.cells=3, min.features=200)
    obj$sample_gsm <- gsm
    obj$dataset <- "GSE198750"
    obj$condition <- "Normal"
    obj$condition_detail <- "nondiseased_reference"
    # tissue from sample name
    samp_name <- sub(paste0("GSM[0-9]+_"), "", basename(tf))
    samp_name <- sub("\\.tar\\.gz$", "", samp_name)
    obj$tissue <- samp_name
    objs[[gsm]] <- obj
    cat("loaded", gsm, samp_name, ":", ncol(obj), "cells\n")
  }
  merged <- merge(objs[[1]], objs[-1])
  cat("GSE198750 total:", ncol(merged), "cells\n")
  print(table(merged$sample_gsm))
  merged
}

obj198 <- load_198750()
saveRDS(obj198, file.path(base, "GSE198750_merged_raw.rds"))
cat("SAVED GSE198750_merged_raw.rds\n")
cat("DONE_198750\n")

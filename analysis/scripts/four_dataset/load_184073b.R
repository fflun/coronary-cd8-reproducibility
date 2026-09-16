suppressMessages(library(Seurat))
suppressMessages(library(Matrix))

load_184073 <- function() {
  dir <- "__MACHINE_ROOT_TO_CONFIGURE__/project_TLO/data_raw/ASCVD/GSE184073"
  files <- list.files(dir)
  cat("files:\n"); print(files)
  objs <- list()
  for (f in files[grepl("matrix\\.mtx$", files)]) {
    f <- file.path(dir, f)
    gsm <- sub("_geo_.*", "", basename(f))               # GSM5577199
    tag <- sub("GSM[0-9]+_geo_", "", basename(f))        # SAP_matrix.mtx
    tag <- sub("_matrix\\.mtx$", "", tag)                # SAP
    bc_f <- file.path(dir, paste0(gsm, "_geo_", tag, "_barcodes.tsv"))
    ft_f <- file.path(dir, paste0(gsm, "_geo_", tag, "_features.tsv"))
    mtx <- readMM(f)
    bc <- readLines(bc_f)
    feat <- read.table(ft_f, sep="\t", header=FALSE)
    rownames(mtx) <- make.unique(feat$V2)
    colnames(mtx) <- bc
    obj <- CreateSeuratObject(counts=mtx, project="GSE184073", min.cells=3, min.features=200)
    obj$sample_gsm <- gsm
    obj$dataset <- "GSE184073"
    obj$condition <- "CAD"
    obj$condition_detail <- tag
    obj$sorted <- "CD45+"
    objs[[tag]] <- obj
    cat("loaded", gsm, tag, ":", ncol(obj), "cells\n")
  }
  merged <- merge(objs[[1]], objs[[2]])
  cat("GSE184073 total:", ncol(merged), "cells\n")
  print(table(merged$condition_detail))
  merged
}

obj184 <- load_184073()
saveRDS(obj184, "__MACHINE_ROOT_TO_CONFIGURE__/coronary_Tcell/GSE184073_merged_raw.rds")
cat("SAVED GSE184073_merged_raw.rds\n")
cat("DONE_184073\n")

#!/usr/bin/env bash
set -u

BASE="/home/data/t130627"
IDS='GSE131778|GSE184073|GSE198750|GSE317680|GSE314596|GSE218166|GSE196943'

echo '=== SERVER AUDIT HEADER ==='
date -Is
hostname
printf 'base=%s\n' "$BASE"

echo '=== TOP LEVEL ==='
find "$BASE" -mindepth 1 -maxdepth 1 -printf '%y\t%TY-%Tm-%Td %TH:%TM\t%p\n' 2>/dev/null | sort

echo '=== DATASET MATCHES ==='
find "$BASE" -xdev -maxdepth 6 \( -type f -o -type d \) -printf '%y\t%s\t%TY-%Tm-%Td %TH:%TM\t%p\n' 2>/dev/null \
  | grep -E "$IDS" \
  | sort

echo '=== CORONARY_TCELL INVENTORY ==='
if [ -d "$BASE/coronary_Tcell" ]; then
  find "$BASE/coronary_Tcell" -maxdepth 3 -printf '%y\t%s\t%TY-%Tm-%Td %TH:%TM\t%p\n' 2>/dev/null | sort
else
  echo 'MISSING coronary_Tcell'
fi

echo '=== QUOTA ==='
quota -s 2>&1 || true

echo '=== R OBJECT SUMMARY ==='
Rscript --vanilla - <<'RS'
suppressPackageStartupMessages(library(Seurat))
base <- "/home/data/t130627/coronary_Tcell"
summarize_obj <- function(path, label) {
  cat("OBJECT", label, path, "\n")
  if (!file.exists(path)) {
    cat("MISSING\n")
    return(invisible(NULL))
  }
  obj <- readRDS(path)
  cat("dim", nrow(obj), ncol(obj), "\n")
  for (f in c("dataset", "condition", "condition_detail", "group", "sampleID", "HF")) {
    if (f %in% colnames(obj@meta.data)) {
      cat("FIELD", f, "NA", sum(is.na(obj@meta.data[[f]])), "UNIQUE", length(unique(na.omit(obj@meta.data[[f]]))), "\n")
      print(table(obj@meta.data[[f]], useNA = "ifany"))
    }
  }
  if (all(c("condition", "group") %in% colnames(obj@meta.data))) {
    cat("CROSS condition x group\n")
    print(table(obj$condition, obj$group, useNA = "ifany"))
  }
  invisible(NULL)
}

summarize_obj(file.path(base, "four_dataset_annotated_v2.rds"), "four_dataset_annotated_v2")
gc()
summarize_obj(file.path(base, "four_ds_TCells_annotated_v2.rds"), "four_ds_TCells_annotated_v2")
gc()
RS

echo '=== SERVER AUDIT COMPLETE ==='

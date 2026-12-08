suppressPackageStartupMessages(library(Seurat))
source("paths_server.R")

labels <- c("GSE314596_TCells", "GSE184073_CD45plus", "GSE196943_Tenriched",
            "GSE218166_TCells", "four_dataset_TCells")

parts <- list()
for (lab in labels) {
  f <- file.path(paths$objects, paste0(lab, "_doublet_audited.rds"))
  if (!file.exists(f)) {
    cat(lab, "MISSING object\n")
    next
  }
  obj <- readRDS(f)
  parts[[lab]] <- data.frame(
    dataset = lab,
    n_input = ncol(obj),
    pK = if ("doublet_pK" %in% colnames(obj@meta.data)) obj$doublet_pK[1] else NA_real_,
    expected_raw = if ("doublet_expected_raw" %in% colnames(obj@meta.data)) obj$doublet_expected_raw[1] else NA_real_,
    expected_adjusted = if ("doublet_expected_adjusted" %in% colnames(obj@meta.data)) obj$doublet_expected_adjusted[1] else NA_real_,
    n_doublet = sum(obj$doublet_call == "Doublet", na.rm = TRUE),
    n_singlet = sum(obj$doublet_call == "Singlet", na.rm = TRUE),
    n_contamination_flag = if ("contamination_flag" %in% colnames(obj@meta.data)) sum(obj$contamination_flag, na.rm = TRUE) else NA_integer_,
    n_keep = if ("filtered_keep" %in% colnames(obj@meta.data)) sum(obj$filtered_keep, na.rm = TRUE) else NA_integer_
  )
  cat(lab, "summary done\n")
}

audit <- do.call(rbind, parts)
write.csv(audit, file.path(paths$tables, "doublet_pipeline_summary.csv"), row.names = FALSE)
cat("\n=== doublet pipeline summary (rebuilt) ===\n")
print(audit)
cat("SUMMARY_REBUILD_DONE\n")

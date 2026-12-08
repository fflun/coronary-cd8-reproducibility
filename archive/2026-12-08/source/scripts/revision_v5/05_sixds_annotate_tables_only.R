# Six-dataset T annotation, tables only.
# Read/write ONLY under /home/data/t130627/coronary_Tcell.
# Do not touch project_TLO, CD8PROJECT, or other sibling folders.
# Do not saveRDS. Do not overwrite official unified_* or v3 objects.

suppressPackageStartupMessages(library(Seurat))

base <- "/home/data/t130627/coronary_Tcell"
out_dir <- file.path(base, "revision_v5", "results", "tables")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

dict_path <- file.path(base, "revision_v5", "reports", "revision_v5_sixds_cluster_dictionary.tsv")
if (!file.exists(dict_path)) {
  dict_path <- file.path(base, "revision_v5", "revision_v5_sixds_cluster_dictionary.tsv")
}
dict <- read.delim(dict_path, stringsAsFactors = FALSE, check.names = FALSE)
dict$cluster <- as.character(dict$cluster)

write_safe <- function(df, name) {
  path <- file.path(out_dir, name)
  write.csv(df, path, row.names = FALSE, na = "")
  cat("WROTE", path, "nrow", nrow(df), "\n")
}

apply_dict <- function(obj, object_name, extra_cols) {
  m <- dict[dict$object == object_name, , drop = FALSE]
  cl <- as.character(Idents(obj))
  idx <- match(cl, m$cluster)
  if (any(is.na(idx))) {
    stop("Missing dictionary rows for ", object_name, ": ",
         paste(unique(cl[is.na(idx)]), collapse = ","))
  }
  md <- obj@meta.data
  out <- data.frame(
    barcode = colnames(obj),
    source_object = object_name,
    cluster = cl,
    old_subtype8 = if ("subtype8" %in% names(md)) as.character(md$subtype8) else NA_character_,
    final_major_lineage = m$final_major_lineage[idx],
    final_subtype = m$final_subtype[idx],
    final_state = m$final_state[idx],
    qc_flag = m$qc_flag[idx],
    confidence = m$confidence[idx],
    annotation_status = m$annotation_status[idx],
    include_in_conventional_T = m$include_in_conventional_T[idx],
    stringsAsFactors = FALSE
  )
  out$keep_for_type_analysis <- out$annotation_status != "EXCLUDE"
  for (nm in extra_cols) {
    out[[nm]] <- if (nm %in% names(md)) as.character(md[[nm]]) else NA_character_
  }
  out
}

# ----- four-dataset T (GSE131778 / 184073 / 198750 / 317680) -----
four_path <- file.path(base, "four_ds_TCells_annotated_v3.rds")
stopifnot(file.exists(four_path))
four <- readRDS(four_path)
four_df <- apply_dict(four, "four_ds", c(
  "dataset", "condition", "condition_detail", "sample_gsm", "library", "Pt", "Sample"
))
four_df$dataset[is.na(four_df$dataset) | four_df$dataset == ""] <- "unknown"
write_safe(four_df, "revision_v5_four_ds_Tcell_annotation.csv")

# ----- GSE218166 -----
g218_path <- file.path(base, "GSE218166_TCells_annotated.rds")
stopifnot(file.exists(g218_path))
g218 <- readRDS(g218_path)
g218_df <- apply_dict(g218, "GSE218166", c("Individual", "Level_nature2016", "tech", "sample_gsm"))
g218_df$dataset <- "GSE218166"
write_safe(g218_df, "revision_v5_GSE218166_Tcell_annotation.csv")

# optional clean-singlet flag (same folder tree, no other projects)
flag_clean <- function(df, clean_path) {
  df$in_v4_clean_singlets <- FALSE
  if (file.exists(clean_path)) {
    cln <- readRDS(clean_path)
    df$in_v4_clean_singlets <- df$barcode %in% colnames(cln)
    rm(cln); gc()
  }
  df
}
four_df <- flag_clean(four_df, file.path(base, "revision_v4", "objects", "four_dataset_TCells_clean_singlets.rds"))
g218_df <- flag_clean(g218_df, file.path(base, "revision_v4", "objects", "GSE218166_TCells_clean_singlets.rds"))
write_safe(four_df, "revision_v5_four_ds_Tcell_annotation.csv")
write_safe(g218_df, "revision_v5_GSE218166_Tcell_annotation.csv")

count_ds <- function(df, label_col) {
  tab <- as.data.frame(table(df[[label_col]], df$dataset, useNA = "ifany"), stringsAsFactors = FALSE)
  names(tab) <- c("label", "dataset", "n")
  tab
}

four_keep <- four_df[four_df$keep_for_type_analysis, ]
g218_keep <- g218_df[g218_df$keep_for_type_analysis, ]
write_safe(count_ds(four_df, "annotation_status"), "revision_v5_four_ds_action_x_dataset.csv")
write_safe(count_ds(four_keep, "final_subtype"), "revision_v5_four_ds_subtype_x_dataset.csv")
write_safe(count_ds(g218_df, "annotation_status"), "revision_v5_GSE218166_action.csv")
write_safe(count_ds(g218_keep, "final_subtype"), "revision_v5_GSE218166_subtype.csv")

# CD8 cluster-level from four_ds only (218166 has no locked CD8 cluster)
cd8 <- four_df[four_df$final_major_lineage == "CD8_T" & four_df$keep_for_type_analysis, ]
cd8$cd8_state_v5 <- cd8$final_subtype
cd8$stemlike_v5 <- FALSE
write_safe(cd8, "revision_v5_four_ds_CD8_annotation.csv")
write_safe(count_ds(cd8, "cd8_state_v5"), "revision_v5_four_ds_CD8_state_x_dataset.csv")

nsum <- rbind(
  data.frame(scope = "four_ds_T_input", n = nrow(four_df)),
  data.frame(scope = "four_ds_T_EXCLUDE", n = sum(!four_df$keep_for_type_analysis)),
  data.frame(scope = "four_ds_T_kept", n = nrow(four_keep)),
  data.frame(scope = "four_ds_CD8_kept", n = nrow(cd8)),
  data.frame(scope = "GSE218166_T_input", n = nrow(g218_df)),
  data.frame(scope = "GSE218166_T_EXCLUDE", n = sum(!g218_df$keep_for_type_analysis)),
  data.frame(scope = "GSE218166_T_kept", n = nrow(g218_keep)),
  data.frame(scope = "GSE218166_CD8_locked_clusters", n = 0)
)
write_safe(nsum, "revision_v5_sixds_partial_n_summary.csv")

cat("SIXDS_TABLES_DONE\n")
cat("four_ds", nrow(four_df), "kept", nrow(four_keep), "cd8", nrow(cd8), "\n")
cat("GSE218166", nrow(g218_df), "kept", nrow(g218_keep), "\n")

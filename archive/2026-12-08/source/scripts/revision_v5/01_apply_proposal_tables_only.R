# revision_v5: write NEW annotation tables only.
# Do not saveRDS, do not overwrite v4 objects or official unified_* CSVs.

suppressPackageStartupMessages(library(Seurat))

args <- commandArgs(trailingOnly = TRUE)
proposal_path <- if (length(args) >= 1) args[[1]] else "reports/revision_v5_reannotation_proposal.tsv"
out_dir <- if (length(args) >= 2) args[[2]] else "results/tables"
obj_t <- if (length(args) >= 3) args[[3]] else "/home/data/t130627/coronary_Tcell/revision_v4/objects/unified_Tcells_annotated.rds"
obj_cd8 <- if (length(args) >= 4) args[[4]] else "/home/data/t130627/coronary_Tcell/revision_v4/objects/unified_CD8_annotated.rds"
obj_old <- if (length(args) >= 5) args[[5]] else "/home/data/t130627/coronary_Tcell/GSE314596_CD8_purified.rds"

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

prop <- read.delim(proposal_path, stringsAsFactors = FALSE, check.names = FALSE)
stopifnot(all(c("object", "cluster", "recommended_action") %in% names(prop)))
prop$cluster <- as.character(prop$cluster)

map_join <- function(cells, clusters, proposal_obj) {
  m <- prop[prop$object == proposal_obj, , drop = FALSE]
  idx <- match(as.character(clusters), m$cluster)
  if (any(is.na(idx))) {
    miss <- unique(as.character(clusters)[is.na(idx)])
    stop("Missing proposal rows for ", proposal_obj, ": ", paste(miss, collapse = ","))
  }
  data.frame(
    barcode = cells,
    cluster = as.character(clusters),
    current_annotation = m$current_annotation[idx],
    proposed_major_lineage = m$proposed_major_lineage[idx],
    proposed_subtype = m$proposed_subtype[idx],
    proposed_state = m$proposed_state[idx],
    qc_flag = m$qc_flag[idx],
    confidence = m$confidence[idx],
    recommended_action = m$recommended_action[idx],
    stringsAsFactors = FALSE
  )
}

write_safe <- function(df, name) {
  path <- file.path(out_dir, name)
  write.csv(df, path, row.names = FALSE, na = "")
  cat("WROTE", path, "nrow", nrow(df), "\n")
}

# ----- T cells -----
t <- readRDS(obj_t)
stopifnot("subtype8_unified" %in% colnames(t@meta.data))
td <- map_join(colnames(t), t$seurat_clusters, "T")
td$dataset <- as.character(t$dataset)
td$sampleID <- if ("sampleID" %in% colnames(t@meta.data)) as.character(t$sampleID) else NA_character_
td$subtype8_unified_v4 <- as.character(t$subtype8_unified)
td$keep_for_type_analysis <- td$recommended_action != "EXCLUDE"
write_safe(td, "revision_v5_Tcell_reannotation.csv")

# ----- CD8 -----
c8 <- readRDS(obj_cd8)
cd <- map_join(colnames(c8), c8$seurat_clusters, "CD8")
cd$dataset <- as.character(c8$dataset)
cd$sampleID <- if ("sampleID" %in% colnames(c8@meta.data)) as.character(c8$sampleID) else NA_character_
cd$cd8_state_v4 <- as.character(c8$cd8_state)
cd$keep_for_type_analysis <- cd$recommended_action != "EXCLUDE"
# Cleaned CD8 state used only in v5 tables
cd$cd8_state_v5 <- cd$proposed_subtype
cd$cd8_state_v5[cd$recommended_action == "EXCLUDE"] <- "excluded"
cd$stemlike_v5 <- cd$cluster %in% c("0", "10") & cd$recommended_action != "EXCLUDE"
write_safe(cd, "revision_v5_CD8_reannotation.csv")

# ----- count tables -----
count_one <- function(df, label_col, extra = NULL) {
  tab <- as.data.frame(table(df[[label_col]], df$dataset, useNA = "ifany"), stringsAsFactors = FALSE)
  names(tab) <- c("label", "dataset", "n")
  if (!is.null(extra)) {
    for (nm in names(extra)) tab[[nm]] <- extra[[nm]]
  }
  tab
}

t_keep <- td[td$keep_for_type_analysis, ]
c_keep <- cd[cd$keep_for_type_analysis, ]

sum_t <- data.frame(
  scope = c("T_input_v4", "T_EXCLUDE", "T_kept_for_type_analysis"),
  n = c(nrow(td), sum(!td$keep_for_type_analysis), nrow(t_keep)),
  stringsAsFactors = FALSE
)
sum_c <- data.frame(
  scope = c("CD8_input_v4", "CD8_EXCLUDE", "CD8_kept_for_type_analysis",
            "CD8_stemlike_v4_all_three_clusters", "CD8_stemlike_v5_cluster0_10"),
  n = c(nrow(cd), sum(!cd$keep_for_type_analysis), nrow(c_keep),
        sum(cd$cd8_state_v4 == "Stem_like_CD8_candidate"),
        sum(cd$stemlike_v5)),
  stringsAsFactors = FALSE
)
write_safe(sum_t, "revision_v5_Tcell_n_summary.csv")
write_safe(sum_c, "revision_v5_CD8_n_summary.csv")

write_safe(count_one(td, "recommended_action"), "revision_v5_Tcell_action_x_dataset.csv")
write_safe(count_one(cd, "recommended_action"), "revision_v5_CD8_action_x_dataset.csv")
write_safe(count_one(t_keep, "proposed_subtype"), "revision_v5_Tcell_subtype_x_dataset.csv")
write_safe(count_one(t_keep, "proposed_major_lineage"), "revision_v5_Tcell_lineage_x_dataset.csv")
write_safe(count_one(c_keep, "cd8_state_v5"), "revision_v5_CD8_state_x_dataset.csv")
write_safe(as.data.frame.matrix(table(c_keep$cd8_state_v5, c_keep$dataset)),
           "revision_v5_CD8_state_x_dataset_wide.csv")
write_safe(as.data.frame.matrix(table(t_keep$proposed_subtype, t_keep$dataset)),
           "revision_v5_Tcell_subtype_x_dataset_wide.csv")

stem_ds <- as.data.frame(table(cd$dataset[cd$stemlike_v5]), stringsAsFactors = FALSE)
names(stem_ds) <- c("dataset", "n_stemlike_v5")
write_safe(stem_ds, "revision_v5_CD8_stemlike_v5_x_dataset.csv")

# ----- overlap with old 691 -----
old <- readRDS(obj_old)
old_state <- as.character(old$cd8_state)
old_stem <- colnames(old)[old_state == "Stem_like_CD8_candidate"]
old_all <- colnames(old)
u314 <- cd$barcode[cd$dataset == "GSE314596"]
u_stem <- cd$barcode[cd$stemlike_v5]
u_stem314 <- cd$barcode[cd$stemlike_v5 & cd$dataset == "GSE314596"]
u_v4stem314 <- cd$barcode[cd$cd8_state_v4 == "Stem_like_CD8_candidate" & cd$dataset == "GSE314596"]
u_cl4 <- cd$barcode[cd$cluster == "4"]

overlap <- function(a, b) length(intersect(a, b))
ov <- data.frame(
  comparison = c(
    "old_CD8_n",
    "old_stemlike_691",
    "unified_CD8_GSE314596",
    "barcode_overlap_unified314_vs_oldCD8",
    "v5_stemlike_cluster0_10_all_datasets",
    "v5_stemlike_cluster0_10_GSE314596",
    "v4_stemlike_including_cluster4_GSE314596",
    "overlap_v5_stem314_vs_old691",
    "old691_not_in_v5_stem314",
    "v5_stem314_not_in_old691",
    "overlap_v4_stem314_vs_old691",
    "overlap_CD8_cluster4_vs_old691",
    "old691_absent_from_unified_CD8"
  ),
  n = c(
    length(old_all),
    length(old_stem),
    length(u314),
    overlap(u314, old_all),
    length(u_stem),
    length(u_stem314),
    length(u_v4stem314),
    overlap(u_stem314, old_stem),
    length(setdiff(intersect(old_stem, u314), u_stem314)),
    length(setdiff(u_stem314, old_stem)),
    overlap(u_v4stem314, old_stem),
    overlap(u_cl4, old_stem),
    length(setdiff(old_stem, u314))
  ),
  stringsAsFactors = FALSE
)
write_safe(ov, "revision_v5_stemlike_overlap_old691.csv")

# per-cluster contribution of old 691
cl_ov <- as.data.frame(table(cd$cluster[cd$barcode %in% old_stem]), stringsAsFactors = FALSE)
names(cl_ov) <- c("unified_CD8_cluster", "n_old691")
cl_ov$v5_action <- prop$recommended_action[match(paste0("CD8_", cl_ov$unified_CD8_cluster),
                                                 paste(prop$object, prop$cluster, sep = "_"))]
cl_ov$v5_subtype <- prop$proposed_subtype[match(paste0("CD8_", cl_ov$unified_CD8_cluster),
                                                paste(prop$object, prop$cluster, sep = "_"))]
write_safe(cl_ov[order(-cl_ov$n_old691), ], "revision_v5_old691_in_unified_CD8_clusters.csv")

cat("V5_TABLES_DONE\n")
cat("T_kept", nrow(t_keep), "T_excl", sum(!td$keep_for_type_analysis), "\n")
cat("CD8_kept", nrow(c_keep), "CD8_excl", sum(!cd$keep_for_type_analysis), "\n")
cat("stem_v5", sum(cd$stemlike_v5), "overlap_old691", overlap(u_stem314, old_stem), "\n")

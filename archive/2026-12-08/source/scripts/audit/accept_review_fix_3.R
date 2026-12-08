source("config/paths.R")
suppressPackageStartupMessages(library(Seurat))

tab_dir <- paths$tables
cd8 <- readRDS(paths$obj(paths$GSE314596_CD8))

expected <- c(
  Stem_like_CD8_candidate = 691,
  Memory_transition_CD8_candidate = 1434,
  Effector_CD8 = 10210,
  Effector_CD8_cluster6 = 911,
  Terminal_Temra_like = 483
)
obs <- table(cd8$cd8_state, useNA = "ifany")
cat("CURRENT_STATE_COUNTS\n")
print(obs)
stopifnot(sum(obs) == 13729L, sum(is.na(cd8$cd8_state)) == 0L)
stopifnot(identical(as.integer(obs[names(expected)]), as.integer(expected)))

tab <- table(cd8$seurat_clusters, cd8$cd8_state)
stopifnot(tab["6", "Effector_CD8_cluster6"] == 911L, sum(tab["6", ]) == 911L)
cat("CLUSTER6_MAPPING TRUE\n")

archived <- file.path(tab_dir, "GSE314596_cd8_cluster_x_state_v2.csv")
cat("ARCHIVED_MAPPING_EXISTS", file.exists(archived), "\n")
if (file.exists(archived)) {
  a <- read.csv(archived, row.names = 1, check.names = FALSE)
  a <- as.matrix(a)
  a <- a[rownames(tab), colnames(tab), drop = FALSE]
  stopifnot(identical(dim(a), dim(tab)), all(a == unclass(tab)))
  cat("ARCHIVED_MAPPING_MATCH TRUE\n")
}

normal_old <- c(
  "GSE314596_donor_stem_pct.csv",
  "GSE314596_donor_level_cd8state_pct.csv",
  "GSE314596_cd8_state_x_HF.csv",
  "celltype_x_group_v2.csv",
  "four_ds_subtype8_x_group_v2.csv"
)
deprecated <- paste0(normal_old, ".deprecated")
status <- data.frame(
  file = normal_old,
  normal_exists = file.exists(file.path(tab_dir, normal_old)),
  deprecated_exists = file.exists(file.path(tab_dir, deprecated))
)
print(status)
stopifnot(!any(status$normal_exists), all(status$deprecated_exists))
cat("OLD_TABLES_DEPRECATED TRUE\n")

# ---- v3 tables MUST exist and be internally consistent ----
v3_tables <- c(
  "GSE314596_cd8_state_markers_v3.csv",
  "GSE314596_cd8_state_x_HF_v3.csv",
  "GSE314596_cd8_state_x_sample_v3.csv",
  "GSE314596_review3_sample_level_cd8_state_v3.csv",
  "GSE314596_review3_state_x_cluster_v3.csv"
)
v3_exists <- vapply(v3_tables, function(f) file.exists(file.path(tab_dir, f)), logical(1))
cat("V3_TABLES_EXIST\n")
print(data.frame(file = v3_tables, exists = v3_exists), row.names = FALSE)
stopifnot(all(v3_exists))

# content checks
m3 <- read.csv(file.path(tab_dir, "GSE314596_cd8_state_markers_v3.csv"), check.names = FALSE)
stopifnot("state" %in% colnames(m3), "n" %in% colnames(m3))
stopifnot(all(m3$n == as.integer(expected[m3$state])))
cat("MARKERS_V3_CONTENT TRUE\n")

c3 <- read.csv(file.path(tab_dir, "GSE314596_review3_state_x_cluster_v3.csv"),
               row.names = 1, check.names = FALSE)
c3m <- as.matrix(c3)
c3m <- c3m[rownames(tab), colnames(tab), drop = FALSE]
stopifnot(identical(dim(c3m), dim(tab)), all(c3m == unclass(tab)))
cat("CLUSTERSTATE_V3_MATCH TRUE\n")

# v3 tables must NOT contain superseded labels
old_labels <- c("Effector_CD8_high_cytotoxic", "Proliferating_cytotoxic")
stale_v3 <- vapply(v3_tables, function(f) {
  p <- file.path(tab_dir, f)
  any(vapply(old_labels, function(x) any(grepl(x, readLines(p, warn = FALSE), fixed = TRUE)), logical(1)))
}, logical(1))
cat("STALE_V3_TABLES\n")
print(data.frame(file = v3_tables, stale_old_label = stale_v3), row.names = FALSE)
stopifnot(!any(stale_v3))
cat("V3_TABLES_CLEAN TRUE\n")

# active (non-deprecated) v2-named tables must not exist as normal files
active_old_names <- c(
  "GSE314596_cd8_state_markers_v2.csv",
  "GSE314596_cd8_state_x_HF_v2.csv",
  "GSE314596_cd8_state_x_sample_v2.csv",
  "GSE314596_review3_sample_level_cd8_state.csv",
  "GSE314596_review3_state_x_cluster.csv"
)
active_old_exists <- vapply(active_old_names, function(f) file.exists(file.path(tab_dir, f)), logical(1))
cat("ACTIVE_OLD_TABLES_EXIST\n")
print(data.frame(file = active_old_names, exists = active_old_exists), row.names = FALSE)
stopifnot(!any(active_old_exists))
cat("ACTIVE_OLD_TABLES_CLEARED TRUE\n")

cat("ACCEPT_REVIEW_FIX_3_PASS\n")

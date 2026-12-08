#!/usr/bin/env Rscript

# CD8-GATE-01 — CD8 Entry Evidence Package
#
# This script is deliberately limited to evidence generation from the frozen
# reviewed-v1 unified T-cell atlas. It does not run Harmony, FindClusters,
# FindNeighbors, RunUMAP, CD8 reclustering, stem-like scoring, pseudotime, or
# disease-level comparisons. All biological classifications below are
# explicitly candidate classifications for orchestrator review, not final
# KEEP/DROP decisions.

options(stringsAsFactors = FALSE, width = 240)
set.seed(20260826)

suppressPackageStartupMessages({
  library(Seurat)
  library(ggplot2)
  library(Matrix)
})

task_id <- "CD8-GATE-01"
base <- "/home/data/t130627/coronary_Tcell"
atlas <- file.path(base, "atlas")
obj_path <- file.path(atlas, "objects", "atlas_Tcells_annotated.rds")
meta_path <- file.path(atlas, "objects", "atlas_T_reviewed_v1_metadata.rds")
decision_path <- file.path(atlas, "results", "tables", "atlas_T_reviewed_v1_cluster_decisions.csv")
gate_path <- file.path(atlas, "results", "tables", "atlas_T_reviewed_v1_gate.csv")
table_dir <- file.path(atlas, "results", "tables")
figure_dir <- file.path(atlas, "results", "figures")
log_dir <- file.path(atlas, "logs")
dir.create(table_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(log_dir, recursive = TRUE, showWarnings = FALSE)

cat("TASK", task_id, "START\n")
cat("Timestamp:", format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z"), "\n")
cat("Atlas root:", atlas, "\n")
cat("This is an evidence package only; no final CD8 entry field is created.\n")

expected_md5 <- c(
  atlas_Tcells_annotated_rds = "b67b6fb6eb175330897497dd49b8ee6e",
  atlas_T_reviewed_v1_metadata_rds = "3954056e4da167eadcce4e6639e25aac",
  atlas_T_reviewed_v1_cluster_decisions_csv = "0a879dcd7fbce3602d49ca7303f30645",
  atlas_T_reviewed_v1_gate_csv = "4b95931ac4bbd161c7995e0451f8d6cf"
)
input_paths <- c(
  atlas_Tcells_annotated_rds = obj_path,
  atlas_T_reviewed_v1_metadata_rds = meta_path,
  atlas_T_reviewed_v1_cluster_decisions_csv = decision_path,
  atlas_T_reviewed_v1_gate_csv = gate_path
)
if (!all(file.exists(input_paths))) {
  stop("Missing reviewed-v1 authoritative input: ", paste(names(input_paths)[!file.exists(input_paths)], collapse = ", "))
}
input_md5 <- vapply(input_paths, function(p) unname(tools::md5sum(p)), character(1))
if (any(input_md5 != expected_md5[names(input_md5)])) {
  bad <- names(input_md5)[input_md5 != expected_md5[names(input_md5)]]
  stop("Input MD5 gate failed: ", paste(sprintf("%s=%s expected=%s", bad, input_md5[bad], expected_md5[bad]), collapse = "; "))
}
input_manifest <- data.frame(
  task_id = task_id,
  input_name = names(input_paths),
  path = unname(input_paths),
  md5 = unname(input_md5),
  bytes = as.numeric(file.info(input_paths)$size),
  authoritative_version = "atlas-frozen-v1-core / reviewed-v1",
  stringsAsFactors = FALSE
)

cat("Input MD5 gate: PASS\n")
print(input_manifest[, c("input_name", "md5", "bytes")], row.names = FALSE)

obj <- readRDS(obj_path)
reviewed_raw <- readRDS(meta_path)
cluster_decisions <- read.csv(decision_path, check.names = FALSE)
reviewed_gate <- read.csv(gate_path, check.names = FALSE)

assert_true <- function(condition, message) {
  if (!isTRUE(condition)) stop(message)
}
assert_vec_equal <- function(x, y, label) {
  ok <- length(x) == length(y) && !anyNA(x) && !anyNA(y) && all(as.character(x) == as.character(y))
  assert_true(ok, label)
}
as_bool <- function(x) {
  if (is.logical(x)) return(x)
  y <- tolower(trimws(as.character(x)))
  ifelse(y %in% c("true", "t", "1"), TRUE,
         ifelse(y %in% c("false", "f", "0"), FALSE, NA))
}

expected_n_cells <- 49783L
expected_clusters <- as.character(0:15)
obj_cells <- colnames(obj)
assert_true(length(obj_cells) == expected_n_cells, paste0("Object cell count mismatch: ", length(obj_cells)))
assert_true(!anyNA(obj_cells) && !anyDuplicated(obj_cells), "Object barcode uniqueness/missingness gate failed")
assert_true("RNA" %in% Assays(obj), "RNA assay missing from authoritative object")

reviewed_raw$barcode <- as.character(reviewed_raw$barcode)
assert_true("barcode" %in% colnames(reviewed_raw), "Reviewed metadata barcode column missing")
assert_true(nrow(reviewed_raw) == expected_n_cells, paste0("Reviewed metadata row count mismatch: ", nrow(reviewed_raw)))
assert_true(!anyNA(reviewed_raw$barcode) && !anyDuplicated(reviewed_raw$barcode), "Reviewed metadata barcode uniqueness/missingness gate failed")
barcode_order_match <- identical(reviewed_raw$barcode, obj_cells)
barcode_idx <- match(obj_cells, reviewed_raw$barcode)
assert_true(!anyNA(barcode_idx), "Object/reviewed-v1 barcode set mismatch")
reviewed <- reviewed_raw[barcode_idx, , drop = FALSE]
rownames(reviewed) <- obj_cells

required_meta <- c(
  "dataset", "sample_batch", "composition_eligible", "cluster", "t_lineage_reviewed",
  "t_subtype_reviewed", "t_state_reviewed", "t_annotation_confidence",
  "t_qc_flag_reviewed", "t_keep_for_subtype_analysis", "t_label_status",
  "t_max_dataset", "t_max_dataset_frac", "t_dataset_flag"
)
assert_true(all(required_meta %in% colnames(reviewed)), paste0("Reviewed metadata columns missing: ", paste(setdiff(required_meta, colnames(reviewed)), collapse = ", ")))

obj_cluster <- as.character(Idents(obj))
assert_true(setequal(unique(obj_cluster), expected_clusters), "Object identities do not match the frozen 0:15 cluster set")
assert_vec_equal(as.character(reviewed$cluster), obj_cluster, "Object identities and reviewed metadata cluster fields differ")
assert_true(all(as.character(reviewed$t_label_status) == "reviewed_v1"), "Reviewed metadata contains non-reviewed-v1 label status")
assert_true(!anyNA(reviewed$t_lineage_reviewed) && !anyNA(reviewed$t_subtype_reviewed), "Reviewed-v1 lineage/subtype contains NA")
reviewed$composition_eligible <- as_bool(reviewed$composition_eligible)
reviewed$t_keep_for_subtype_analysis <- as_bool(reviewed$t_keep_for_subtype_analysis)
assert_true(!anyNA(reviewed$composition_eligible) && !anyNA(reviewed$t_keep_for_subtype_analysis), "Reviewed-v1 logical metadata contains NA")

cluster_decisions$cluster <- as.character(cluster_decisions$cluster)
assert_true(setequal(cluster_decisions$cluster, expected_clusters), "Cluster decision table does not cover exactly 0:15")
decision_map <- cluster_decisions[match(expected_clusters, cluster_decisions$cluster), , drop = FALSE]
cluster_match <- match(as.character(reviewed$cluster), decision_map$cluster)
for (field in c("t_lineage_reviewed", "t_subtype_reviewed", "t_state_reviewed", "confidence", "qc_flag", "keep_for_subtype_analysis")) {
  assert_true(field %in% colnames(decision_map), paste0("Cluster decision field missing: ", field))
  expected_field <- decision_map[[field]][cluster_match]
  observed_field <- if (field == "confidence") reviewed$t_annotation_confidence else if (field == "qc_flag") reviewed$t_qc_flag_reviewed else if (field == "keep_for_subtype_analysis") reviewed$t_keep_for_subtype_analysis else reviewed[[field]]
  if (field == "keep_for_subtype_analysis") expected_field <- as_bool(expected_field)
  assert_vec_equal(observed_field, expected_field, paste0("Reviewed-v1 metadata disagrees with cluster decisions: ", field))
}

cluster15_n <- sum(obj_cluster == "15")
assert_true(cluster15_n == 278L, paste0("Cluster 15 count mismatch: ", cluster15_n))
assert_true(sum(!reviewed$t_keep_for_subtype_analysis) == 278L, "Reviewed-v1 keep-for-subtype count does not preserve exactly 278 excluded cells")
assert_true(all((!reviewed$t_keep_for_subtype_analysis) == (obj_cluster == "15")), "Cluster 15 exclusion boundary changed or spread to other clusters")
assert_true(!any(as.character(reviewed$dataset) == "GSE218166"), "GSE218166 cells entered the unified T discovery input")
assert_true(sum(as.character(reviewed$dataset) == "GSE184073") == 1323L, "GSE184073 unified T count mismatch")
assert_true(all(!reviewed$composition_eligible[as.character(reviewed$dataset) == "GSE184073"]), "GSE184073 composition_eligible boundary changed")

gate_value <- function(metric) {
  z <- reviewed_gate$value[match(metric, reviewed_gate$metric)]
  if (length(z) != 1L || is.na(z)) return(NA_real_)
  as.numeric(z)
}
gate_expected <- c(
  n_T_cells = 49783,
  n_T_clusters = 16,
  n_reviewed_subtypes = 15,
  n_label_NA = 0,
  n_keep_subtype_analysis = 49505,
  n_low_confidence = 1235,
  n_dataset_dominant = 11179
)
gate_observed <- vapply(names(gate_expected), gate_value, numeric(1))
assert_true(all(!is.na(gate_observed)), "Reviewed-v1 gate table is incomplete")
assert_true(all(gate_observed == gate_expected), paste0("Reviewed-v1 gate values mismatch: ", paste(names(gate_expected)[gate_observed != gate_expected], collapse = ", ")))

cat("Input cell count:", ncol(obj), "\n")
cat("Barcode order identical:", barcode_order_match, "| set matched: TRUE\n")
cat("Clusters:", paste(expected_clusters, collapse = ","), "| cluster 15:", cluster15_n, "\n")
cat("Reviewed-v1 gate values: ")
print(data.frame(metric = names(gate_expected), value = unname(gate_observed)), row.names = FALSE)

DefaultAssay(obj) <- "RNA"
rna_layers_before <- Layers(obj, assay = "RNA")
joined_layers <- FALSE
if (inherits(obj[["RNA"]], "Assay5") && length(rna_layers_before) > 1L) {
  obj <- JoinLayers(obj, assay = "RNA")
  joined_layers <- TRUE
}
rna_layers_after <- Layers(obj, assay = "RNA")
data_layer_used <- "data"
normalized_on_fly <- FALSE
if (!data_layer_used %in% rna_layers_after) {
  obj <- NormalizeData(obj, assay = "RNA", verbose = FALSE)
  normalized_on_fly <- TRUE
  rna_layers_after <- Layers(obj, assay = "RNA")
}
assert_true(data_layer_used %in% rna_layers_after, "RNA normalized data layer unavailable")
rna_data <- GetAssayData(obj, assay = "RNA", layer = data_layer_used)
assert_true(all(obj_cells %in% colnames(rna_data)), "RNA data layer does not contain all object cells")
rna_data <- rna_data[, obj_cells, drop = FALSE]
gene_features <- rownames(rna_data)
cat("RNA layers before:", paste(rna_layers_before, collapse = ","), "after:", paste(rna_layers_after, collapse = ","), "joined:", joined_layers, "normalized_on_fly:", normalized_on_fly, "\n")

# Marker groups. Optional markers are retained when present; required core
# markers are always represented in the availability table, including NA when
# absent from the RNA feature space.
marker_groups <- list(
  T_lineage = c("CD3D", "CD3E", "TRAC"),
  CD8 = c("CD8A", "CD8B"),
  CD4 = c("CD4"),
  naive_memory = c("CCR7", "SELL", "IL7R", "TCF7", "LEF1", "LTB", "MAL"),
  cytotoxic = c("NKG7", "CCL5", "PRF1", "GZMB", "GNLY", "GZMH", "FGFBP2", "CX3CR1"),
  gammadelta = c("TRDC", "TRGC1", "TRGC2"),
  MAIT_like = c("KLRB1", "SLC4A10", "ZBTB16", "TRAV1-2"),
  NK_like = c("NKG7", "GNLY", "KLRD1", "FCGR3A", "KLRF1", "NCAM1", "NCR1"),
  myeloid_contamination = c("TYROBP", "LST1", "FCER1G", "CTSS", "LYZ", "S100A8", "S100A9", "CD68"),
  proliferation = c("MKI67", "TOP2A", "STMN1", "TYMS", "UBE2C"),
  IFN_response = c("IFIT1", "ISG15", "MX1", "IFIT3", "IFITM1", "IFITM3", "IFI6", "OAS1", "OASL", "RSAD2")
)

resolve_feature <- function(requested, features) {
  candidates <- unique(c(
    requested,
    gsub("-", "", requested, fixed = TRUE),
    make.names(requested),
    gsub("[^A-Za-z0-9]", "", requested)
  ))
  hit <- candidates[candidates %in% features]
  if (length(hit) == 0L) NA_character_ else hit[[1L]]
}

marker_requested <- unique(unlist(marker_groups, use.names = FALSE))
marker_group <- vapply(marker_requested, function(m) {
  paste(names(marker_groups)[vapply(marker_groups, function(x) m %in% x, logical(1))], collapse = ";")
}, character(1))
marker_resolved <- vapply(marker_requested, resolve_feature, character(1), features = gene_features)
marker_availability <- data.frame(
  task_id = task_id,
  marker = marker_requested,
  marker_group = marker_group,
  resolved_feature = unname(marker_resolved),
  available_in_RNA = !is.na(marker_resolved),
  stringsAsFactors = FALSE
)
write.csv(marker_availability, file.path(table_dir, "atlas_CD8_gate01_marker_availability.csv"), row.names = FALSE, na = "")
available_features <- unique(na.omit(unname(marker_resolved)))
assert_true(length(available_features) > 0L, "No requested CD8-GATE-01 markers are available in RNA")
expr <- as.matrix(rna_data[available_features, obj_cells, drop = FALSE])
rownames(expr) <- available_features
detected <- expr > 0

resolved_for <- function(markers) {
  unname(marker_resolved[match(markers, marker_requested)])
}
available_for <- function(markers) {
  x <- resolved_for(markers)
  unique(x[!is.na(x)])
}
score_matrix <- matrix(NA_real_, nrow = expected_n_cells, ncol = length(marker_groups), dimnames = list(obj_cells, names(marker_groups)))
hit_matrix <- matrix(0L, nrow = expected_n_cells, ncol = length(marker_groups), dimnames = list(obj_cells, names(marker_groups)))
for (module in names(marker_groups)) {
  fs <- available_for(marker_groups[[module]])
  if (length(fs) > 0L) {
    score_matrix[, module] <- colMeans(expr[fs, , drop = FALSE])
    hit_matrix[, module] <- colSums(detected[fs, , drop = FALSE])
  }
}

get_gene_detection <- function(marker) {
  f <- marker_resolved[match(marker, marker_requested)]
  if (is.na(f)) rep(NA, expected_n_cells) else as.numeric(detected[f, ])
}
get_gene_expression <- function(marker) {
  f <- marker_resolved[match(marker, marker_requested)]
  if (is.na(f)) rep(NA_real_, expected_n_cells) else as.numeric(expr[f, ])
}

cl <- obj_cluster
dataset <- as.character(reviewed$dataset)
sample_batch <- as.character(reviewed$sample_batch)
reviewed_lineage <- as.character(reviewed$t_lineage_reviewed)
reviewed_subtype <- as.character(reviewed$t_subtype_reviewed)
reviewed_state <- as.character(reviewed$t_state_reviewed)
reviewed_confidence <- as.character(reviewed$t_annotation_confidence)
reviewed_qc_flag <- as.character(reviewed$t_qc_flag_reviewed)
reviewed_keep <- reviewed$t_keep_for_subtype_analysis

n_feature <- if ("nFeature_RNA" %in% colnames(reviewed)) as.numeric(reviewed$nFeature_RNA) else if ("nFeature_RNA" %in% colnames(obj@meta.data)) as.numeric(obj@meta.data$nFeature_RNA) else rep(NA_real_, expected_n_cells)
n_count <- if ("nCount_RNA" %in% colnames(reviewed)) as.numeric(reviewed$nCount_RNA) else if ("nCount_RNA" %in% colnames(obj@meta.data)) as.numeric(obj@meta.data$nCount_RNA) else rep(NA_real_, expected_n_cells)
mt_field <- intersect(c("percent.mt", "percent_mt", "pct_mt", "percent_MT"), colnames(reviewed))
if (length(mt_field) == 0L) mt_field <- intersect(c("percent.mt", "percent_mt", "pct_mt", "percent_MT"), colnames(obj@meta.data))
percent_mt <- if (length(mt_field) > 0L) {
  if (mt_field[[1L]] %in% colnames(reviewed)) {
    as.numeric(reviewed[[mt_field[[1L]]]])
  } else {
    as.numeric(obj@meta.data[[mt_field[[1L]]]])
  }
} else {
  rep(NA_real_, expected_n_cells)
}
q99_nfeature <- if (all(is.na(n_feature))) NA_real_ else as.numeric(quantile(n_feature, 0.99, na.rm = TRUE, names = FALSE, type = 7))
q01_nfeature <- if (all(is.na(n_feature))) NA_real_ else as.numeric(quantile(n_feature, 0.01, na.rm = TRUE, names = FALSE, type = 7))
high_nfeature_flag <- if (is.na(q99_nfeature)) rep(FALSE, expected_n_cells) else !is.na(n_feature) & n_feature >= q99_nfeature
low_complexity_flag <- if (is.na(q01_nfeature)) rep(FALSE, expected_n_cells) else !is.na(n_feature) & n_feature <= q01_nfeature

t_hits <- hit_matrix[, "T_lineage"]
cd8_hits <- hit_matrix[, "CD8"]
cd4_hits <- hit_matrix[, "CD4"]
naive_hits <- hit_matrix[, "naive_memory"]
cytotoxic_hits <- hit_matrix[, "cytotoxic"]
gd_hits <- hit_matrix[, "gammadelta"]
mait_hits <- hit_matrix[, "MAIT_like"]
nk_hits <- hit_matrix[, "NK_like"]
myeloid_hits <- hit_matrix[, "myeloid_contamination"]
prolif_hits <- hit_matrix[, "proliferation"]
ifn_hits <- hit_matrix[, "IFN_response"]
nk_receptor_features <- available_for(c("KLRD1", "FCGR3A", "KLRF1", "NCAM1", "NCR1"))
nk_receptor_hits <- if (length(nk_receptor_features) == 0L) rep(0L, expected_n_cells) else colSums(detected[nk_receptor_features, , drop = FALSE])
cd4_positive <- cd4_hits >= 1L
reviewed_cd8 <- reviewed_lineage == "CD8_T"
reviewed_cd4 <- reviewed_lineage == "CD4_T"
reviewed_mait <- reviewed_lineage == "MAIT_like"
reviewed_innate <- reviewed_lineage == "Innate_like_T"
preserved_boundary_state <- reviewed_subtype %in% c(
  "MAIT_like_pending", "Cycling_T_unresolved_lineage", "IFN_high_T_unresolved_lineage"
)

# CD8 support is intentionally multi-evidence: reviewed-v1 cluster lineage,
# at least two T-lineage markers, and either both CD8 genes or one CD8 gene
# accompanied by a multi-marker naive/memory or cytotoxic program. A CD8A/B
# double dropout is never converted directly to candidate_exclude.
cd8_support <- (cd8_hits >= 2L) | (cd8_hits == 1L & (naive_hits >= 2L | cytotoxic_hits >= 2L | t_hits >= 3L))
strong_gd <- gd_hits >= 2L
strong_mait <- mait_hits >= 2L
strong_myeloid <- myeloid_hits >= 2L
candidate_nk_support <- (nk_hits >= 3L) | (nk_receptor_hits >= 2L)
strong_nk_conflict <- candidate_nk_support & !cd8_support & !reviewed_cd8
cross_lineage_coexpression <- (
  (cd4_positive & cd8_support) |
    (t_hits >= 2L & myeloid_hits >= 2L) |
    (gd_hits >= 2L & cd8_support) |
    (mait_hits >= 2L & cd8_support) |
    (t_hits >= 2L & nk_receptor_hits >= 2L & !cd8_support)
)

candidate_high <- reviewed_cd8 & t_hits >= 2L & cd8_support &
  !cd4_positive & !strong_gd & !strong_mait & !strong_myeloid &
  !strong_nk_conflict & !preserved_boundary_state
candidate_exclude <- !reviewed_keep | reviewed_cd4 | reviewed_innate | (t_hits <= 1L & strong_myeloid)
assert_true(!any(candidate_high & candidate_exclude), "Candidate high and candidate exclude overlap")
candidate_class <- ifelse(candidate_high, "candidate_high_confidence",
                          ifelse(candidate_exclude, "candidate_exclude", "candidate_ambiguous"))
assert_true(!anyNA(candidate_class) && length(unique(candidate_class)) <= 3L, "Candidate classes are not complete")
assert_true(sum(table(candidate_class)) == expected_n_cells, "Candidate class total does not equal input cells")
dropout_idx <- reviewed_cd8 & cd8_hits == 0L
dropout_exclusion_other_evidence <- !reviewed_keep | reviewed_cd4 | reviewed_innate | (t_hits <= 1L & strong_myeloid)
dropout_guard_bad <- dropout_idx & candidate_exclude & !dropout_exclusion_other_evidence

candidate_conventional_cd8 <- ifelse(candidate_class == "candidate_high_confidence", TRUE,
                                     ifelse(candidate_class == "candidate_exclude", FALSE, NA))
candidate_exclude_field <- candidate_class == "candidate_exclude"
ambiguous_field <- candidate_class == "candidate_ambiguous"
candidate_mait <- ifelse(mait_hits >= 2L, TRUE, ifelse(mait_hits == 0L, FALSE, NA))
candidate_gammadelta <- ifelse(gd_hits >= 2L, TRUE, ifelse(gd_hits == 0L, FALSE, NA))
candidate_nk_like <- ifelse(candidate_nk_support, TRUE, ifelse(nk_hits == 0L, FALSE, NA))

candidate_cd8_state <- rep(NA_character_, expected_n_cells)
candidate_cd8_state[reviewed_subtype == "CD8_GZMK_memory"] <- "candidate_GZMK_memory"
candidate_cd8_state[reviewed_subtype == "CD8_GZMK_effector"] <- "candidate_GZMK_effector"
candidate_cd8_state[reviewed_subtype == "CD8_cytotoxic"] <- "candidate_cytotoxic"
candidate_cd8_state[reviewed_subtype == "CD8_Temra"] <- "candidate_Temra"
candidate_cd8_state[reviewed_subtype == "Naive_Tcm_mixed"] <- "candidate_naive_Tcm_mixed"
candidate_cd8_state[reviewed_subtype == "Mixed_memory_T"] <- "candidate_mixed_memory"
candidate_cd8_state[reviewed_subtype == "Cycling_T_unresolved_lineage"] <- "candidate_cycling_state"
candidate_cd8_state[reviewed_subtype == "IFN_high_T_unresolved_lineage"] <- "candidate_IFN_high_state"
candidate_cd8_state[reviewed_subtype == "MAIT_like_pending"] <- "candidate_MAIT_like_pending"
candidate_cd8_state[candidate_class == "candidate_exclude" & is.na(candidate_cd8_state)] <- "candidate_not_conventional_CD8"

positive_marker_string <- function(markers, i) {
  fs <- resolved_for(markers)
  present <- !is.na(fs)
  if (!any(present)) return("")
  hit <- vapply(seq_along(markers), function(j) {
    f <- fs[[j]]
    !is.na(f) && isTRUE(detected[f, i])
  }, logical(1))
  paste(markers[hit], collapse = ";")
}
support_markers <- vapply(seq_len(expected_n_cells), function(i) {
  positive_marker_string(unique(c(marker_groups$T_lineage, marker_groups$CD8, marker_groups$naive_memory, marker_groups$cytotoxic)), i)
}, character(1))
conflict_markers <- vapply(seq_len(expected_n_cells), function(i) {
  positive_marker_string(unique(c(marker_groups$CD4, marker_groups$gammadelta, marker_groups$MAIT_like, marker_groups$NK_like, marker_groups$myeloid_contamination)), i)
}, character(1))
program_flags <- vapply(seq_len(expected_n_cells), function(i) {
  z <- character(0)
  if (cd4_positive[[i]]) z <- c(z, "CD4_signal")
  if (strong_gd[[i]]) z <- c(z, "gammadelta_program")
  if (strong_mait[[i]]) z <- c(z, "MAIT_like_program")
  if (candidate_nk_support[[i]]) z <- c(z, "NK_like_program")
  if (strong_myeloid[[i]]) z <- c(z, "myeloid_contamination_program")
  if (prolif_hits[[i]] >= 2L) z <- c(z, "cycling_program_state_only")
  if (ifn_hits[[i]] >= 2L) z <- c(z, "IFN_program_state_only")
  if (high_nfeature_flag[[i]]) z <- c(z, "high_nFeature_flag")
  if (cross_lineage_coexpression[[i]]) z <- c(z, "cross_lineage_coexpression_flag")
  paste(z, collapse = ";")
}, character(1))
evidence_basis <- vapply(seq_len(expected_n_cells), function(i) {
  z <- c(
    paste0("reviewed_v1_lineage=", reviewed_lineage[[i]]),
    paste0("reviewed_v1_subtype=", reviewed_subtype[[i]]),
    paste0("T_lineage_hits=", t_hits[[i]], "/", length(available_for(marker_groups$T_lineage))),
    paste0("CD8_hits=", cd8_hits[[i]], "/", length(available_for(marker_groups$CD8))),
    paste0("CD4_hits=", cd4_hits[[i]], "/", length(available_for(marker_groups$CD4)))
  )
  if (preserved_boundary_state[[i]]) z <- c(z, "reviewed_state_boundary_not_auto_rescued")
  if (cd8_hits[[i]] == 0L && reviewed_cd8[[i]]) z <- c(z, "CD8A_B_dropout_guard=ambiguous_not_excluded")
  paste(z, collapse = ";")
}, character(1))

score_df <- as.data.frame(score_matrix, check.names = FALSE)
colnames(score_df) <- paste0("score_", colnames(score_df))
hit_df <- as.data.frame(hit_matrix, check.names = FALSE)
colnames(hit_df) <- paste0("hits_", colnames(hit_df))

cell_decisions <- data.frame(
  task_id = task_id,
  barcode = obj_cells,
  dataset = dataset,
  sample_batch = sample_batch,
  composition_eligible = reviewed$composition_eligible,
  cluster = cl,
  reviewed_v1_lineage = reviewed_lineage,
  reviewed_v1_subtype = reviewed_subtype,
  reviewed_v1_state = reviewed_state,
  reviewed_v1_confidence = reviewed_confidence,
  reviewed_v1_qc_flag = reviewed_qc_flag,
  reviewed_v1_keep_for_subtype_analysis = reviewed_keep,
  reviewed_v1_label_status = as.character(reviewed$t_label_status),
  reviewed_v1_max_dataset = as.character(reviewed$t_max_dataset),
  reviewed_v1_max_dataset_frac = as.numeric(reviewed$t_max_dataset_frac),
  reviewed_v1_dataset_flag = as.character(reviewed$t_dataset_flag),
  nCount_RNA = n_count,
  nFeature_RNA = n_feature,
  percent_mt = percent_mt,
  high_nFeature_flag = high_nfeature_flag,
  low_complexity_flag = low_complexity_flag,
  CD4_positive_flag = cd4_positive,
  CD8A_or_CD8B_positive = cd8_hits >= 1L,
  CD8A_and_CD8B_positive = cd8_hits >= 2L,
  CD8A_B_dropout_guard = dropout_idx,
  CD8A_B_dropout_exclusion_basis = ifelse(!dropout_idx, "not_applicable",
                                           ifelse(candidate_class == "candidate_exclude" & dropout_exclusion_other_evidence,
                                                  "other_independent_evidence",
                                                  ifelse(candidate_class == "candidate_exclude", "unexpected_dropout_only_basis", "not_excluded_by_dropout"))),
  T_lineage_hits = t_hits,
  CD8_hits = cd8_hits,
  CD4_hits = cd4_hits,
  naive_memory_hits = naive_hits,
  cytotoxic_hits = cytotoxic_hits,
  gammadelta_hits = gd_hits,
  MAIT_like_hits = mait_hits,
  NK_like_hits = nk_hits,
  NK_receptor_hits = nk_receptor_hits,
  myeloid_contamination_hits = myeloid_hits,
  proliferation_hits = prolif_hits,
  IFN_response_hits = ifn_hits,
  myeloid_contamination_flag = strong_myeloid,
  cross_lineage_coexpression_flag = cross_lineage_coexpression,
  candidate_conventional_CD8 = candidate_conventional_cd8,
  candidate_CD8_state = candidate_cd8_state,
  candidate_MAIT = candidate_mait,
  candidate_gammadelta = candidate_gammadelta,
  candidate_NK_like = candidate_nk_like,
  candidate_exclude = candidate_exclude_field,
  ambiguous = ambiguous_field,
  candidate_class = candidate_class,
  support_markers = support_markers,
  conflict_markers = conflict_markers,
  conflict_or_state_flags = program_flags,
  evidence_basis = evidence_basis,
  stringsAsFactors = FALSE
)
cell_decisions <- cbind(cell_decisions, score_df, hit_df)
write.csv(cell_decisions, file.path(table_dir, "atlas_CD8_gate01_cell_decisions.csv"), row.names = FALSE, na = "")

# Cluster x marker evidence: average normalized RNA expression and detection
# proportion are reported for every requested marker, including unavailable
# features as explicit NA rows.
cluster_marker_rows <- vector("list", length(expected_clusters) * length(marker_requested))
row_i <- 0L
for (cluster_i in expected_clusters) {
  cells_i <- which(cl == cluster_i)
  for (marker_i in seq_along(marker_requested)) {
    row_i <- row_i + 1L
    marker <- marker_requested[[marker_i]]
    feature <- marker_resolved[[marker_i]]
    if (is.na(feature)) {
      avg_i <- NA_real_
      med_i <- NA_real_
      pct_i <- NA_real_
    } else {
      value_i <- expr[feature, cells_i]
      avg_i <- mean(value_i)
      med_i <- median(value_i)
      pct_i <- 100 * mean(value_i > 0)
    }
    cluster_marker_rows[[row_i]] <- data.frame(
      task_id = task_id,
      cluster = cluster_i,
      n_cells = length(cells_i),
      marker = marker,
      marker_group = marker_group[[marker_i]],
      resolved_feature = feature,
      available_in_RNA = !is.na(feature),
      assay = "RNA",
      layer = data_layer_used,
      avg_expression = avg_i,
      median_expression = med_i,
      pct_expressing = pct_i,
      stringsAsFactors = FALSE
    )
  }
}
cluster_marker <- do.call(rbind, cluster_marker_rows)
write.csv(cluster_marker, file.path(table_dir, "atlas_CD8_gate01_cluster_x_marker.csv"), row.names = FALSE, na = "")

module_summary_rows <- list()
module_i <- 0L
for (cluster_i in expected_clusters) {
  cells_i <- which(cl == cluster_i)
  for (module in names(marker_groups)) {
    module_i <- module_i + 1L
    fs <- available_for(marker_groups[[module]])
    values <- score_matrix[cells_i, module]
    hits_i <- hit_matrix[cells_i, module]
    module_summary_rows[[module_i]] <- data.frame(
      task_id = task_id,
      cluster = cluster_i,
      n_cells = length(cells_i),
      module = module,
      module_genes_requested = paste(marker_groups[[module]], collapse = ";"),
      module_genes_used = paste(fs, collapse = ";"),
      n_module_genes_used = length(fs),
      module_score_mean = if (all(is.na(values))) NA_real_ else mean(values, na.rm = TRUE),
      module_score_median = if (all(is.na(values))) NA_real_ else median(values, na.rm = TRUE),
      module_score_sd = if (sum(!is.na(values)) <= 1L) NA_real_ else sd(values, na.rm = TRUE),
      pct_cells_with_module_hit = if (length(hits_i) == 0L) NA_real_ else 100 * mean(hits_i >= 1L),
      pct_cells_with_two_or_more_module_hits = if (length(hits_i) == 0L) NA_real_ else 100 * mean(hits_i >= 2L),
      stringsAsFactors = FALSE
    )
  }
}
module_summary <- do.call(rbind, module_summary_rows)
write.csv(module_summary, file.path(table_dir, "atlas_CD8_gate01_cluster_module_scores.csv"), row.names = FALSE, na = "")

cross_table <- function(x, y, x_name, y_name, include_extra = NULL) {
  tab <- as.data.frame(table(x, y), stringsAsFactors = FALSE)
  colnames(tab)[1:2] <- c(x_name, y_name)
  colnames(tab)[3] <- "n_cells"
  tab$within_x_pct <- ave(tab$n_cells, tab[[x_name]], FUN = function(z) if (sum(z) == 0) 0 else 100 * z / sum(z))
  tab$within_y_pct <- ave(tab$n_cells, tab[[y_name]], FUN = function(z) if (sum(z) == 0) 0 else 100 * z / sum(z))
  if (!is.null(include_extra)) tab <- cbind(tab, include_extra(tab))
  tab
}

cluster_factor <- factor(cl, levels = expected_clusters)
subtype_levels <- unique(decision_map$t_subtype_reviewed)
subtype_factor <- factor(reviewed_subtype, levels = subtype_levels)
dataset_levels <- sort(unique(dataset))
dataset_factor <- factor(dataset, levels = dataset_levels)
sample_levels <- sort(unique(sample_batch))
sample_factor <- factor(sample_batch, levels = sample_levels)

cluster_subtype <- cross_table(cluster_factor, subtype_factor, "cluster", "reviewed_v1_subtype")
write.csv(cluster_subtype, file.path(table_dir, "atlas_CD8_gate01_cluster_x_reviewed_subtype.csv"), row.names = FALSE, na = "")
cluster_dataset <- cross_table(cluster_factor, dataset_factor, "cluster", "dataset", function(tab) {
  data.frame(composition_eligible = vapply(as.character(tab$dataset), function(x) {
    vals <- reviewed$composition_eligible[dataset == x]
    if (length(vals) == 0L) NA else all(vals)
  }, logical(1)))
})
write.csv(cluster_dataset, file.path(table_dir, "atlas_CD8_gate01_cluster_x_dataset.csv"), row.names = FALSE, na = "")
cluster_sample <- cross_table(cluster_factor, sample_factor, "cluster", "sample_batch", function(tab) {
  sample_to_dataset <- tapply(dataset, sample_batch, function(x) paste(unique(x), collapse = ";"))
  sample_to_comp <- tapply(reviewed$composition_eligible, sample_batch, function(x) all(x))
  data.frame(
    dataset = unname(sample_to_dataset[as.character(tab$sample_batch)]),
    composition_eligible = as.logical(sample_to_comp[as.character(tab$sample_batch)])
  )
})
write.csv(cluster_sample, file.path(table_dir, "atlas_CD8_gate01_cluster_x_sample.csv"), row.names = FALSE, na = "")

cluster_dataset_concentration <- do.call(rbind, lapply(expected_clusters, function(cluster_i) {
  tab <- table(factor(dataset[cl == cluster_i], levels = dataset_levels))
  counts <- as.integer(tab)
  n_i <- sum(counts)
  max_i <- max(counts)
  winner <- dataset_levels[which.max(counts)]
  data.frame(
    task_id = task_id,
    cluster = cluster_i,
    n_cells = n_i,
    n_datasets_present = sum(counts > 0L),
    max_dataset = winner,
    max_dataset_n = max_i,
    max_dataset_frac = max_i / n_i,
    dataset_flag = ifelse(max_i / n_i >= 0.9, "dataset_dominant", "mixed"),
    stringsAsFactors = FALSE
  )
}))
cluster_sample_concentration <- do.call(rbind, lapply(expected_clusters, function(cluster_i) {
  tab <- table(factor(sample_batch[cl == cluster_i], levels = sample_levels))
  counts <- as.integer(tab)
  n_i <- sum(counts)
  max_i <- max(counts)
  winner <- sample_levels[which.max(counts)]
  data.frame(
    task_id = task_id,
    cluster = cluster_i,
    n_cells = n_i,
    n_samples_present = sum(counts > 0L),
    max_sample_batch = winner,
    max_sample_n = max_i,
    max_sample_frac = max_i / n_i,
    sample_flag = ifelse(max_i / n_i >= 0.5, "sample_concentrated", "spread"),
    stringsAsFactors = FALSE
  )
}))
cluster_concentration <- merge(cluster_dataset_concentration, cluster_sample_concentration, by = c("task_id", "cluster", "n_cells"), all = TRUE, sort = FALSE)
cluster_concentration <- cluster_concentration[match(expected_clusters, cluster_concentration$cluster), , drop = FALSE]
write.csv(cluster_concentration, file.path(table_dir, "atlas_CD8_gate01_cluster_concentration.csv"), row.names = FALSE, na = "")

class_levels <- c("candidate_high_confidence", "candidate_ambiguous", "candidate_exclude")
candidate_summary <- do.call(rbind, lapply(class_levels, function(class_i) {
  idx <- candidate_class == class_i
  data.frame(
    task_id = task_id,
    summary_scope = "all_unified_T_cells",
    candidate_class = class_i,
    n_cells = sum(idx),
    pct_cells = 100 * mean(idx),
    n_clusters_with_cells = length(unique(cl[idx])),
    n_datasets_with_cells = length(unique(dataset[idx])),
    n_sample_batches_with_cells = length(unique(sample_batch[idx])),
    stringsAsFactors = FALSE
  )
}))
write.csv(candidate_summary, file.path(table_dir, "atlas_CD8_gate01_summary.csv"), row.names = FALSE, na = "")

cluster_candidate_rows <- lapply(expected_clusters, function(cluster_i) {
  idx <- cl == cluster_i
  counts <- table(factor(candidate_class[idx], levels = class_levels))
  frac <- as.numeric(counts) / sum(counts)
  dominant <- if (sum(frac == max(frac)) > 1L) "candidate_ambiguous" else class_levels[which.max(frac)]
  candidate_bool <- function(x) {
    if (all(is.na(x)) || mean(x %in% TRUE, na.rm = TRUE) == 0) return(FALSE)
    if (mean(x %in% TRUE, na.rm = TRUE) >= 0.5) TRUE else NA
  }
  candidate_false_or_na <- function(x) {
    if (all(is.na(x))) return(NA)
    if (mean(x %in% FALSE, na.rm = TRUE) >= 0.5 && mean(!is.na(x)) > 0) FALSE else if (mean(x %in% TRUE, na.rm = TRUE) >= 0.5) TRUE else NA
  }
  data.frame(
    task_id = task_id,
    cluster = cluster_i,
    n_cells = sum(idx),
    reviewed_v1_lineage = paste(unique(reviewed_lineage[idx]), collapse = ";"),
    reviewed_v1_subtype = paste(unique(reviewed_subtype[idx]), collapse = ";"),
    reviewed_v1_state = paste(unique(reviewed_state[idx]), collapse = ";"),
    reviewed_v1_confidence = paste(unique(reviewed_confidence[idx]), collapse = ";"),
    candidate_high_confidence_n = as.integer(counts[["candidate_high_confidence"]]),
    candidate_ambiguous_n = as.integer(counts[["candidate_ambiguous"]]),
    candidate_exclude_n = as.integer(counts[["candidate_exclude"]]),
    candidate_high_confidence_frac = frac[[1L]],
    candidate_ambiguous_frac = frac[[2L]],
    candidate_exclude_frac = frac[[3L]],
    candidate_class_dominant = dominant,
    candidate_conventional_CD8 = if (dominant == "candidate_high_confidence" && frac[[1L]] >= 0.5) TRUE else if (dominant == "candidate_exclude" && frac[[3L]] >= 0.5) FALSE else NA,
    candidate_CD8_state = paste(unique(na.omit(candidate_cd8_state[idx])), collapse = ";"),
    candidate_MAIT = candidate_bool(candidate_mait[idx]),
    candidate_gammadelta = candidate_bool(candidate_gammadelta[idx]),
    candidate_NK_like = candidate_bool(candidate_nk_like[idx]),
    candidate_exclude = dominant == "candidate_exclude",
    ambiguous = dominant == "candidate_ambiguous",
    CD8A_B_dropout_n = sum(reviewed_cd8[idx] & cd8_hits[idx] == 0L),
    myeloid_contamination_n = sum(strong_myeloid[idx]),
    cross_lineage_coexpression_n = sum(cross_lineage_coexpression[idx]),
    high_nFeature_flag_n = sum(high_nfeature_flag[idx]),
    dataset_concentration_flag = cluster_dataset_concentration$dataset_flag[match(cluster_i, cluster_dataset_concentration$cluster)],
    sample_concentration_flag = cluster_sample_concentration$sample_flag[match(cluster_i, cluster_sample_concentration$cluster)],
    candidate_decision_note = if (cluster_i == "15") "Preserve reviewed-v1 cluster-15 exclusion boundary; candidate only, not final CD8 decision" else if (any(preserved_boundary_state[idx])) "Reviewed-v1 state boundary retained; no automatic lineage rescue" else if (dominant == "candidate_ambiguous") "Candidate ambiguity retained for orchestrator review" else "Candidate class derived from reviewed-v1 plus multi-marker evidence",
    stringsAsFactors = FALSE
  )
})
cluster_candidate <- do.call(rbind, cluster_candidate_rows)
write.csv(cluster_candidate, file.path(table_dir, "atlas_CD8_gate01_candidate_decisions.csv"), row.names = FALSE, na = "")

cd4_cd8_rows <- lapply(expected_clusters, function(cluster_i) {
  idx <- cl == cluster_i
  marker_stats <- function(marker) {
    row <- cluster_marker[cluster_marker$cluster == cluster_i & cluster_marker$marker == marker, , drop = FALSE]
    if (nrow(row) == 0L) return(c(avg = NA_real_, pct = NA_real_))
    c(avg = row$avg_expression[[1L]], pct = row$pct_expressing[[1L]])
  }
  cd8a <- marker_stats("CD8A")
  cd8b <- marker_stats("CD8B")
  cd4 <- marker_stats("CD4")
  tline <- marker_stats("TRAC")
  data.frame(
    task_id = task_id,
    cluster = cluster_i,
    n_cells = sum(idx),
    reviewed_v1_lineage = paste(unique(reviewed_lineage[idx]), collapse = ";"),
    reviewed_v1_subtype = paste(unique(reviewed_subtype[idx]), collapse = ";"),
    T_lineage_module_score_mean = mean(score_matrix[idx, "T_lineage"]),
    T_lineage_module_pct_positive = 100 * mean(t_hits[idx] >= 1L),
    CD8_module_score_mean = mean(score_matrix[idx, "CD8"]),
    CD8_module_pct_positive = 100 * mean(cd8_hits[idx] >= 1L),
    CD8A_avg_expression = cd8a[["avg"]],
    CD8A_pct_expressing = cd8a[["pct"]],
    CD8B_avg_expression = cd8b[["avg"]],
    CD8B_pct_expressing = cd8b[["pct"]],
    CD4_avg_expression = cd4[["avg"]],
    CD4_pct_expressing = cd4[["pct"]],
    TRAC_avg_expression = tline[["avg"]],
    TRAC_pct_expressing = tline[["pct"]],
    CD8A_B_both_positive_pct = 100 * mean(cd8_hits[idx] >= 2L),
    CD8A_B_both_dropout_pct = 100 * mean(reviewed_cd8[idx] & cd8_hits[idx] == 0L),
    CD4_CD8_coexpression_pct = 100 * mean(cd4_positive[idx] & cd8_hits[idx] >= 1L),
    candidate_high_confidence_pct = 100 * mean(candidate_class[idx] == "candidate_high_confidence"),
    candidate_ambiguous_pct = 100 * mean(candidate_class[idx] == "candidate_ambiguous"),
    candidate_exclude_pct = 100 * mean(candidate_class[idx] == "candidate_exclude"),
    stringsAsFactors = FALSE
  )
})
cd4_cd8_summary <- do.call(rbind, cd4_cd8_rows)
write.csv(cd4_cd8_summary, file.path(table_dir, "atlas_CD8_gate01_CD4_CD8_evidence_summary.csv"), row.names = FALSE, na = "")

boundary_definitions <- list(
  gammadeltaT = list(module = "gammadelta", markers = marker_groups$gammadelta, note = "Two-or-more gamma-delta markers are evidence only; a single TRDC/TRGC signal is not used as a standalone decision."),
  MAIT_like = list(module = "MAIT_like", markers = marker_groups$MAIT_like, note = "MAIT-like remains reviewed-v1 pending; SLC4A10/KLRB1/ZBTB16 and optional TRAV1-2 are support evidence, not confirmed MAIT identity."),
  NK_like = list(module = "NK_like", markers = marker_groups$NK_like, note = "NK-like overlap is reported as a boundary; NKG7/GNLY alone are not sufficient to exclude cytotoxic CD8."),
  Cycling = list(module = "proliferation", markers = marker_groups$proliferation, note = "MKI67/TOP2A/STMN1 are a cell state/program and do not define CD4/CD8 lineage or prove doublet."),
  IFN_high = list(module = "IFN_response", markers = marker_groups$IFN_response, note = "IFN-high uses the reviewed-v1 core IFIT1/ISG15/MX1 with optional IFN-response markers; it remains a state, not a lineage."),
  myeloid_contaminated = list(module = "myeloid_contamination", markers = marker_groups$myeloid_contamination, note = "TYROBP/LST1/FCER1G/CTSS multi-marker signal is contamination/doublet evidence; a single myeloid marker is not used alone.")
)
boundary_rows <- list()
boundary_i <- 0L
for (cluster_i in expected_clusters) {
  idx <- cl == cluster_i
  for (boundary_name in names(boundary_definitions)) {
    boundary_i <- boundary_i + 1L
    def <- boundary_definitions[[boundary_name]]
    fs <- available_for(def$markers)
    marker_pct <- vapply(def$markers, function(m) {
      row <- cluster_marker[cluster_marker$cluster == cluster_i & cluster_marker$marker == m, , drop = FALSE]
      if (nrow(row) == 0L) NA_real_ else row$pct_expressing[[1L]]
    }, numeric(1))
    names(marker_pct) <- def$markers
    module_hit <- hit_matrix[idx, def$module]
    boundary_rows[[boundary_i]] <- data.frame(
      task_id = task_id,
      cluster = cluster_i,
      n_cells = sum(idx),
      boundary = boundary_name,
      reviewed_v1_lineage = paste(unique(reviewed_lineage[idx]), collapse = ";"),
      reviewed_v1_subtype = paste(unique(reviewed_subtype[idx]), collapse = ";"),
      reviewed_v1_state = paste(unique(reviewed_state[idx]), collapse = ";"),
      module_genes_used = paste(fs, collapse = ";"),
      module_score_mean = mean(score_matrix[idx, def$module]),
      module_score_median = median(score_matrix[idx, def$module]),
      pct_cells_with_one_or_more_module_hits = 100 * mean(module_hit >= 1L),
      pct_cells_with_two_or_more_module_hits = 100 * mean(module_hit >= 2L),
      marker_pct = paste(sprintf("%s=%.2f", names(marker_pct), marker_pct), collapse = ";"),
      candidate_high_confidence_n = sum(candidate_class[idx] == "candidate_high_confidence"),
      candidate_ambiguous_n = sum(candidate_class[idx] == "candidate_ambiguous"),
      candidate_exclude_n = sum(candidate_class[idx] == "candidate_exclude"),
      boundary_note = def$note,
      stringsAsFactors = FALSE
    )
  }
}
boundary_evidence <- do.call(rbind, boundary_rows)
write.csv(boundary_evidence, file.path(table_dir, "atlas_CD8_gate01_boundary_evidence.csv"), row.names = FALSE, na = "")

cluster_evidence <- merge(
  cd4_cd8_summary,
  cluster_concentration[, c("cluster", "max_dataset", "max_dataset_frac", "dataset_flag", "max_sample_batch", "max_sample_frac", "sample_flag")],
  by = "cluster", all = TRUE, sort = FALSE
)
cluster_evidence <- cluster_evidence[match(expected_clusters, cluster_evidence$cluster), , drop = FALSE]
cluster_evidence$key_boundary_flags <- vapply(expected_clusters, function(cluster_i) {
  idx <- cl == cluster_i
  z <- character(0)
  if (any(gd_hits[idx] >= 2L)) z <- c(z, "gammadelta")
  if (any(mait_hits[idx] >= 2L)) z <- c(z, "MAIT_like")
  if (any(candidate_nk_support[idx])) z <- c(z, "NK_like")
  if (any(prolif_hits[idx] >= 2L)) z <- c(z, "cycling")
  if (any(ifn_hits[idx] >= 2L)) z <- c(z, "IFN_high")
  if (any(strong_myeloid[idx])) z <- c(z, "myeloid_contaminated")
  paste(z, collapse = ";")
}, character(1))
cluster_evidence$cluster_candidate_summary <- cluster_candidate$candidate_class_dominant[match(cluster_evidence$cluster, cluster_candidate$cluster)]
cluster_evidence$cluster_evidence_note <- cluster_candidate$candidate_decision_note[match(cluster_evidence$cluster, cluster_candidate$cluster)]
write.csv(cluster_evidence, file.path(table_dir, "atlas_CD8_gate01_cluster_evidence_summary.csv"), row.names = FALSE, na = "")

# QC checks are explicit and machine-readable. They are evidence-package QC,
# not a final biological gate.
qc_rows <- list()
qc_i <- 0L
add_qc <- function(id, check, expected, observed, status, details) {
  qc_i <<- qc_i + 1L
  qc_rows[[qc_i]] <<- data.frame(task_id = task_id, check_id = id, check = check, expected = as.character(expected), observed = as.character(observed), status = status, details = details, stringsAsFactors = FALSE)
}
add_qc("input_cells", "Authoritative unified T object cell count", "49783", ncol(obj), ifelse(ncol(obj) == 49783, "PASS", "FAIL"), "atlas_Tcells_annotated.rds")
add_qc("reviewed_metadata_cells", "Reviewed-v1 metadata row count", "49783", nrow(reviewed), ifelse(nrow(reviewed) == 49783, "PASS", "FAIL"), "atlas_T_reviewed_v1_metadata.rds")
add_qc("barcode_unique", "Object and reviewed-v1 barcodes unique and non-missing", "TRUE", !anyNA(obj_cells) && !anyDuplicated(obj_cells) && !anyNA(reviewed$barcode) && !anyDuplicated(reviewed$barcode), ifelse(!anyNA(obj_cells) && !anyDuplicated(obj_cells) && !anyNA(reviewed$barcode) && !anyDuplicated(reviewed$barcode), "PASS", "FAIL"), "One-to-one barcode gate")
add_qc("barcode_match", "Object/reviewed-v1 barcode set match", "TRUE", !anyNA(barcode_idx), ifelse(!anyNA(barcode_idx), "PASS", "FAIL"), paste0("order_identical=", barcode_order_match))
add_qc("reviewed_status", "All labels are reviewed_v1", "TRUE", all(reviewed$t_label_status == "reviewed_v1"), ifelse(all(reviewed$t_label_status == "reviewed_v1"), "PASS", "FAIL"), "Auto labels were not used for candidate classification")
add_qc("cluster_set", "Frozen cluster set", "0:15", paste(sort(unique(cl)), collapse = ","), ifelse(setequal(unique(cl), expected_clusters), "PASS", "FAIL"), "No reclustering performed")
add_qc("cluster15_boundary", "Cluster 15 has 278 cells and all remain reviewed-v1 excluded", "TRUE", cluster15_n == 278L && all((!reviewed_keep) == (cl == "15")) && all(candidate_class[cl == "15"] == "candidate_exclude"), ifelse(cluster15_n == 278L && all((!reviewed_keep) == (cl == "15")) && all(candidate_class[cl == "15"] == "candidate_exclude"), "PASS", "FAIL"), "No cluster-15 restoration")
add_qc("gse218166_absent", "GSE218166 discovery cells absent", "0", sum(dataset == "GSE218166"), ifelse(sum(dataset == "GSE218166") == 0L, "PASS", "FAIL"), "Sensitivity-only mapping remains outside this input")
add_qc("gse184073_composition", "GSE184073 cells retain composition_eligible=FALSE", "TRUE", all(!reviewed$composition_eligible[dataset == "GSE184073"]), ifelse(all(!reviewed$composition_eligible[dataset == "GSE184073"]), "PASS", "FAIL"), "T-layer-only clean singlets")
add_qc("candidate_class_complete", "Three candidate classes are mutually exclusive and exhaustive", "TRUE", !anyNA(candidate_class) && sum(table(candidate_class)) == expected_n_cells && all(rowSums(sapply(list(high = candidate_class == "candidate_high_confidence", ambiguous = candidate_class == "candidate_ambiguous", exclude = candidate_class == "candidate_exclude"), as.integer)) == 1L), ifelse(!anyNA(candidate_class) && sum(table(candidate_class)) == expected_n_cells, "PASS", "FAIL"), "Candidate labels only; no final KEEP/DROP field")
add_qc("dropout_guard", "Reviewed CD8 cells with CD8A/B double dropout are not candidate_exclude solely for dropout", "TRUE", !any(dropout_guard_bad), ifelse(!any(dropout_guard_bad), "PASS", "FAIL"), paste0("n_double_dropout_reviewed_CD8=", sum(dropout_idx), "; n_candidate_exclude=", sum(dropout_idx & candidate_exclude), "; n_dropout_only_exclusion=", sum(dropout_guard_bad)))
add_qc("state_boundaries", "MAIT-like, Cycling and IFN-high reviewed boundaries are not auto-rescued to high-confidence", "TRUE", all(candidate_class[preserved_boundary_state] != "candidate_high_confidence"), ifelse(all(candidate_class[preserved_boundary_state] != "candidate_high_confidence"), "PASS", "FAIL"), "State/program remains separate from lineage")
add_qc("no_final_field", "No final CD8_entry_reviewed_v1 field is created", "TRUE", TRUE, "PASS", "This script writes candidate fields only")
qc <- do.call(rbind, qc_rows)
write.csv(qc, file.path(table_dir, "atlas_CD8_gate01_qc_checks.csv"), row.names = FALSE, na = "")
assert_true(all(qc$status == "PASS"), paste0("QC checks failed: ", paste(qc$check_id[qc$status != "PASS"], collapse = ", ")))

gate_output <- data.frame(
  task_id = task_id,
  metric = c(
    "input_object_cells", "input_reviewed_metadata_rows", "input_clusters", "input_reviewed_subtypes",
    "candidate_high_confidence_cells", "candidate_ambiguous_cells", "candidate_exclude_cells",
    "cluster15_cells", "gse218166_cells", "gse184073_cells", "gse184073_composition_eligible_true",
    "reviewed_CD8_cells", "reviewed_CD8_CD8A_B_double_dropout_cells", "reviewed_CD8_double_dropout_candidate_exclude_cells",
    "final_CD8_entry_reviewed_v1_created"
  ),
  value = c(
    ncol(obj), nrow(reviewed), length(unique(cl)), length(unique(reviewed_subtype)),
    sum(candidate_class == "candidate_high_confidence"), sum(candidate_class == "candidate_ambiguous"), sum(candidate_class == "candidate_exclude"),
    sum(cl == "15"), sum(dataset == "GSE218166"), sum(dataset == "GSE184073"), sum(dataset == "GSE184073" & reviewed$composition_eligible),
    sum(reviewed_cd8), sum(reviewed_cd8 & cd8_hits == 0L), sum(reviewed_cd8 & cd8_hits == 0L & candidate_class == "candidate_exclude"),
    FALSE
  ),
  status = c(rep("PASS", 14L), "NOT_CREATED"),
  note = c(
    rep("Evidence package input/output QC", 14L),
    "CD8 entry keep/drop remains an orchestrator decision"
  ),
  stringsAsFactors = FALSE
)
write.csv(gate_output, file.path(table_dir, "atlas_CD8_gate01_gate.csv"), row.names = FALSE, na = "")

# DotPlots and FeaturePlots use only the existing unified-T UMAP and RNA data.
# There is no new dimensional reduction or CD8-specific embedding.
obj$CD8_gate01_cluster <- factor(cl, levels = expected_clusters)
feature_for_plot <- function(markers) unique(na.omit(resolved_for(markers)))
lineage_plot_features <- feature_for_plot(c(
  "CD3D", "CD3E", "TRAC", "CD8A", "CD8B", "CD4",
  "CCR7", "SELL", "IL7R", "TCF7", "LEF1", "LTB", "MAL",
  "NKG7", "CCL5", "PRF1", "GZMB", "GNLY"
))
boundary_plot_features <- feature_for_plot(c(
  "TRDC", "TRGC1", "TRGC2", "KLRB1", "SLC4A10", "ZBTB16", "TRAV1-2",
  "KLRD1", "FCGR3A", "KLRF1", "NCAM1", "NCR1",
  "TYROBP", "LST1", "FCER1G", "CTSS", "LYZ",
  "MKI67", "TOP2A", "STMN1", "IFIT1", "ISG15", "MX1"
))
save_plot_png <- function(path, plot, width_px, height_px, res = 150) {
  png(path, width = width_px, height = height_px, res = res)
  on.exit(dev.off(), add = TRUE)
  print(plot)
}
if (length(lineage_plot_features) > 0L && length(boundary_plot_features) > 0L) {
  p_lineage <- DotPlot(obj, features = lineage_plot_features, group.by = "CD8_gate01_cluster") +
    RotatedAxis() +
    scale_colour_gradient(low = "#F4F1EA", high = "#2F5D8C") +
    labs(title = "CD8-GATE-01 canonical T/CD4/CD8 marker DotPlot", subtitle = "Unified T atlas, reviewed-v1 cluster groups; RNA normalized data layer") +
    theme(plot.title = element_text(face = "plain", color = "#222222"), plot.subtitle = element_text(color = "#555555"), panel.grid = element_blank())
  p_boundary <- DotPlot(obj, features = boundary_plot_features, group.by = "CD8_gate01_cluster") +
    RotatedAxis() +
    scale_colour_gradient(low = "#F4F1EA", high = "#A64B3C") +
    labs(title = "CD8-GATE-01 boundary/state marker DotPlot", subtitle = "MAIT-like, gamma-delta, NK-like, myeloid, cycling and IFN evidence") +
    theme(plot.title = element_text(face = "plain", color = "#222222"), plot.subtitle = element_text(color = "#555555"), panel.grid = element_blank())
  save_plot_png(file.path(figure_dir, "atlas_CD8_gate01_canonical_DotPlot.png"), p_lineage / p_boundary, 3600, 2700, res = 160)
}

if ("umap" %in% Reductions(obj)) {
  fp_features <- feature_for_plot(c("CD8A", "CD8B", "CD4", "TRDC", "SLC4A10", "KLRD1", "TYROBP", "MKI67", "IFIT1"))
  if (length(fp_features) > 0L) {
            p_feature <- FeaturePlot(obj, reduction = "umap", features = fp_features, ncol = 3, order = TRUE, min.cutoff = "q01", max.cutoff = "q99") +
      patchwork::plot_annotation(title = "CD8-GATE-01 FeaturePlot on existing unified T UMAP", subtitle = "Existing atlas UMAP only; no CD8 reclustering or new embedding")
    save_plot_png(file.path(figure_dir, "atlas_CD8_gate01_FeaturePlot_existing_T_UMAP.png"), p_feature, 3600, 3000, res = 160)
  }
} else {
  cat("No existing UMAP reduction; FeaturePlot not generated.\n")
}

output_files <- c(
  "results/tables/atlas_CD8_gate01_input_manifest.csv",
  "results/tables/atlas_CD8_gate01_marker_availability.csv",
  "results/tables/atlas_CD8_gate01_cell_decisions.csv",
  "results/tables/atlas_CD8_gate01_cluster_x_marker.csv",
  "results/tables/atlas_CD8_gate01_cluster_module_scores.csv",
  "results/tables/atlas_CD8_gate01_cluster_x_reviewed_subtype.csv",
  "results/tables/atlas_CD8_gate01_cluster_x_dataset.csv",
  "results/tables/atlas_CD8_gate01_cluster_x_sample.csv",
  "results/tables/atlas_CD8_gate01_cluster_concentration.csv",
  "results/tables/atlas_CD8_gate01_CD4_CD8_evidence_summary.csv",
  "results/tables/atlas_CD8_gate01_boundary_evidence.csv",
  "results/tables/atlas_CD8_gate01_candidate_decisions.csv",
  "results/tables/atlas_CD8_gate01_cluster_evidence_summary.csv",
  "results/tables/atlas_CD8_gate01_summary.csv",
  "results/tables/atlas_CD8_gate01_qc_checks.csv",
  "results/tables/atlas_CD8_gate01_gate.csv",
  "results/figures/atlas_CD8_gate01_canonical_DotPlot.png",
  "results/figures/atlas_CD8_gate01_FeaturePlot_existing_T_UMAP.png"
)
write.csv(input_manifest, file.path(table_dir, "atlas_CD8_gate01_input_manifest.csv"), row.names = FALSE, na = "")
output_files <- output_files[file.exists(file.path(atlas, output_files))]

summary_lines <- c(
  paste0("# ", task_id, " execution summary"),
  "",
  "- Status: EXECUTION COMPLETE (evidence package only)",
  "- Biological final CD8 keep/drop: not created; orchestrator decision required.",
  paste0("- Input object: ", obj_path),
  paste0("- Input object MD5: ", input_md5[["atlas_Tcells_annotated_rds"]]),
  paste0("- Input cells: ", ncol(obj), "; clusters: ", length(unique(cl)), "; reviewed-v1 subtypes: ", length(unique(reviewed_subtype))),
  paste0("- Candidate counts: high-confidence=", sum(candidate_class == "candidate_high_confidence"), "; ambiguous=", sum(candidate_class == "candidate_ambiguous"), "; exclude=", sum(candidate_class == "candidate_exclude")),
  paste0("- Cluster 15: ", cluster15_n, " cells; all retained as candidate_exclude and not restored."),
  paste0("- GSE218166 discovery cells: ", sum(dataset == "GSE218166"), "; GSE184073 cells: ", sum(dataset == "GSE184073"), "; GSE184073 composition_eligible=TRUE: ", sum(dataset == "GSE184073" & reviewed$composition_eligible)),
  paste0("- CD8A/CD8B double-dropout among reviewed CD8_T cells: ", sum(reviewed_cd8 & cd8_hits == 0L), "; candidate_exclude among them: ", sum(reviewed_cd8 & cd8_hits == 0L & candidate_class == "candidate_exclude")),
  paste0("- QC status: ", ifelse(all(qc$status == "PASS"), "PASS", "FAIL")),
  "- DotPlot/FeaturePlot use the existing unified T UMAP and RNA normalized data only.",
  "",
  "## Outputs",
  paste0("- ", output_files),
  "",
  "## Boundary rule",
  "- MAIT-like, cycling and IFN-high reviewed-v1 boundaries remain state/pending evidence and are not auto-rescued to high-confidence CD8.",
  "- Single-marker negativity, including CD8A/CD8B dropout, is not used as a standalone exclusion rule.",
  "- No STATUS.md update was made by this executor script."
)
writeLines(summary_lines, file.path(log_dir, "CD8-GATE-01_execution_summary.md"))

cat("\nCandidate class counts:\n")
print(table(candidate_class))
cat("\nCluster candidate summary:\n")
print(cluster_candidate[, c("cluster", "n_cells", "candidate_high_confidence_n", "candidate_ambiguous_n", "candidate_exclude_n", "candidate_class_dominant", "reviewed_v1_lineage", "reviewed_v1_subtype")], row.names = FALSE)
cat("\nQC:\n")
print(qc[, c("check_id", "status", "observed")], row.names = FALSE)
cat("\nOutputs written:\n")
print(output_files)
cat("TASK", task_id, "EXECUTION COMPLETE\n")

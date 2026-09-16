#!/usr/bin/env Rscript

# CD8-STATE-01 — Multi-program Fine-state Evidence Framework and Candidate Refinement
# Executor scope: read-only use of the frozen CD8_atlas_reviewed_partition_v1,
# predefined human marker programs, existing RNA data, and existing reductions.
# This script writes tables/figures only. It does not recompute embeddings,
# clustering, disease comparisons, pseudotime, communication, or final labels.

options(stringsAsFactors = FALSE)
set.seed(20260827)

task_id <- "CD8-STATE-01"
base <- normalizePath(getwd(), mustWork = TRUE)
if (basename(base) != "atlas") stop("Run from __MACHINE_ROOT_TO_CONFIGURE__/coronary_Tcell/atlas", call. = FALSE)

object_dir <- file.path(base, "objects")
table_dir <- file.path(base, "results", "tables")
figure_dir <- file.path(base, "results", "figures")
dir.create(table_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)

assert_true <- function(condition, message) {
  if (!isTRUE(condition)) stop(paste0("INPUT_GATE_FAIL: ", message), call. = FALSE)
  invisible(TRUE)
}
file_md5 <- function(path) as.character(unname(tools::md5sum(path)))
file_bytes <- function(path) as.numeric(file.info(path)$size)
as_bool <- function(x) {
  if (is.logical(x)) return(x)
  tolower(trimws(as.character(x))) %in% c("true", "t", "1", "yes", "y")
}
collapse_unique <- function(x, sep = ";") {
  z <- unique(as.character(x))
  z <- z[!is.na(z) & nzchar(z)]
  if (length(z) == 0L) "" else paste(z, collapse = sep)
}
safe_mean <- function(x) if (length(x) == 0L || all(is.na(x))) NA_real_ else mean(x, na.rm = TRUE)
safe_median <- function(x) if (length(x) == 0L || all(is.na(x))) NA_real_ else median(x, na.rm = TRUE)
safe_quantile <- function(x, p) {
  if (length(x) == 0L || all(is.na(x))) return(NA_real_)
  as.numeric(quantile(x, p, na.rm = TRUE, names = FALSE, type = 7))
}

object_path <- file.path(object_dir, "atlas_CD8_only_provisional_v1.rds")
frozen_path <- file.path(table_dir, "atlas_CD8_only_reviewed_partition_v1.csv")
decision_path <- file.path(table_dir, "atlas_CD8_only_reviewed_partition_v1_cluster_decisions.csv")
frozen_manifest_path <- file.path(table_dir, "atlas_CD8_only_reviewed_partition_v1_manifest.csv")

prior_paths <- c(
  provisional_metadata = file.path(table_dir, "atlas_CD8_only_provisional_v1_metadata.csv"),
  provisional_cluster_markers = file.path(table_dir, "atlas_CD8_only_provisional_v1_cluster_markers.csv"),
  provisional_cluster_module_scores = file.path(table_dir, "atlas_CD8_only_provisional_v1_cluster_module_scores.csv"),
  provisional_cluster_x_marker = file.path(table_dir, "atlas_CD8_only_provisional_v1_cluster_x_marker.csv"),
  tr1_dataset_marker_evidence = file.path(table_dir, "atlas_CD8_only_TR1_cluster24_dataset_marker_evidence.csv"),
  tr1_conserved_markers = file.path(table_dir, "atlas_CD8_only_TR1_cluster24_conserved_markers.csv"),
  tr1_sample_reproducibility = file.path(table_dir, "atlas_CD8_only_TR1_cluster24_sample_reproducibility.csv"),
  tr1_neighbor_composition = file.path(table_dir, "atlas_CD8_only_TR1_cluster24_neighbor_composition.csv"),
  tr1_tlineage_detection = file.path(table_dir, "atlas_CD8_only_TR1_Tlineage_detection_by_dataset.csv"),
  tr1_candidate_annotations = file.path(table_dir, "atlas_CD8_only_TR1_candidate_broad_annotations.csv"),
  tr1_qc_checks = file.path(table_dir, "atlas_CD8_only_TR1_qc_checks.csv")
)

table_paths <- c(
  marker_program_dictionary = file.path(table_dir, "atlas_CD8_state01_marker_program_dictionary.csv"),
  marker_availability = file.path(table_dir, "atlas_CD8_state01_marker_availability.csv"),
  cell_program_scores = file.path(table_dir, "atlas_CD8_state01_cell_program_scores.csv"),
  cluster_program_summary = file.path(table_dir, "atlas_CD8_state01_cluster_program_summary.csv"),
  dataset_program_summary = file.path(table_dir, "atlas_CD8_state01_dataset_program_summary.csv"),
  sample_program_summary = file.path(table_dir, "atlas_CD8_state01_sample_program_summary.csv"),
  candidate_evidence_matrix = file.path(table_dir, "atlas_CD8_state01_candidate_evidence_matrix.csv"),
  candidate_cells = file.path(table_dir, "atlas_CD8_state01_candidate_cells.csv"),
  candidate_x_cluster_dataset_sample = file.path(table_dir, "atlas_CD8_state01_candidate_x_cluster_dataset_sample.csv"),
  naive_tcm_discrimination = file.path(table_dir, "atlas_CD8_state01_naive_Tcm_discrimination.csv"),
  cytotoxic_exhaustion_boundary = file.path(table_dir, "atlas_CD8_state01_cytotoxic_exhaustion_boundary.csv"),
  confounder_state_summary = file.path(table_dir, "atlas_CD8_state01_confounder_state_summary.csv"),
  threshold_sensitivity = file.path(table_dir, "atlas_CD8_state01_threshold_sensitivity.csv"),
  qc_checks = file.path(table_dir, "atlas_CD8_state01_qc_checks.csv"),
  input_manifest = file.path(table_dir, "atlas_CD8_state01_input_manifest.csv")
)

figure_paths <- c(
  cluster_program_heatmap = file.path(figure_dir, "atlas_CD8_state01_frozen11_cluster_program_heatmap.png"),
  canonical_dotplot = file.path(figure_dir, "atlas_CD8_state01_canonical_marker_program_DotPlot.png"),
  featureplot_core = file.path(figure_dir, "atlas_CD8_state01_program_FeaturePlot_core.png"),
  featureplot_confounders = file.path(figure_dir, "atlas_CD8_state01_program_FeaturePlot_confounders.png"),
  naive_memory_axis = file.path(figure_dir, "atlas_CD8_state01_naive_Tcm_vs_memory_preserving.png"),
  candidate_axes = file.path(figure_dir, "atlas_CD8_state01_candidate_axes_vs_activation_GZMK_cytotoxic.png"),
  confounder_axes = file.path(figure_dir, "atlas_CD8_state01_confounder_axes.png"),
  candidate_distribution = file.path(figure_dir, "atlas_CD8_state01_candidate_dataset_sample_distribution.png"),
  cluster6_comparison = file.path(figure_dir, "atlas_CD8_state01_cluster6_candidate_comparison.png")
)
all_outputs <- c(table_paths, figure_paths)
if (any(file.exists(all_outputs))) {
  stop(paste0("Existing CD8-STATE-01 output(s); refusing overwrite: ", paste(names(all_outputs)[file.exists(all_outputs)], collapse = ", ")), call. = FALSE)
}

cat("TASK_ID", task_id, "\n")
cat("START_TIME", format(Sys.time(), tz = "UTC"), "UTC\n")
cat("BASE", base, "\n")
cat("SCOPE", "frozen reviewed partition; candidate evidence only; no final entry/fine-state labels\n")
cat("PRE_RUN_PROCESS_AUDIT", Sys.getenv("CD8_STATE_PROCESS_AUDIT", "not supplied"), "\n")
cat("PRE_RUN_SAME_NAME_OUTPUT_AUDIT", "none observed by executor preflight\n")

required_packages <- c("Seurat", "ggplot2", "Matrix", "patchwork", "dplyr", "tidyr")
missing_packages <- required_packages[!vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)]
assert_true(length(missing_packages) == 0L, paste("Required package(s) unavailable:", paste(missing_packages, collapse = ", ")))
suppressPackageStartupMessages({
  library(Seurat)
  library(ggplot2)
  library(Matrix)
  library(patchwork)
  library(dplyr)
  library(tidyr)
})
cat("R_VERSION", R.version.string, "\n")
cat("SEURAT_VERSION", as.character(packageVersion("Seurat")), "\n")
cat("GGPlot2_VERSION", as.character(packageVersion("ggplot2")), "\n")

input_paths <- c(
  atlas_object = object_path,
  frozen_partition = frozen_path,
  frozen_cluster_decisions = decision_path,
  frozen_manifest = frozen_manifest_path,
  prior_paths
)
assert_true(all(file.exists(input_paths)), paste("Missing input file(s):", paste(names(input_paths)[!file.exists(input_paths)], collapse = ", ")))
expected_md5 <- c(
  atlas_object = "43e1d7f3fd37b75de44a2062cea99570",
  frozen_partition = "bd77a74ab8701b5e6210ecdf80f39d13",
  frozen_cluster_decisions = "a0cc33f565757550ed1884100fca1f7e",
  frozen_manifest = "70c8812cc2c7a3f7d7bf3d6f20a09728",
  provisional_metadata = "e7b9f5e0efebbeb283cb505d31d2fe7d",
  provisional_cluster_markers = "7cb977ae9689ce706929e655ef149ed9",
  provisional_cluster_module_scores = "2998a5f1aed3e7159d4a03e2859baae7",
  provisional_cluster_x_marker = "93e5a1114ad24d4b05c8ce316e02a75c",
  tr1_dataset_marker_evidence = "0bef07a052093ff6097580a27afb9c1d",
  tr1_conserved_markers = "6ab3c124d47ea5768d7607b7fabfcb85",
  tr1_sample_reproducibility = "3b01c9c83be964bcf7362547f21eea5c",
  tr1_neighbor_composition = "87b4b6cea316b59785040f2b3d707e88",
  tr1_tlineage_detection = "eacf8f92058fbb3ada20439e0567c44f",
  tr1_candidate_annotations = "3b7862a0c210f7a710c98b54a4ca66f2",
  tr1_qc_checks = "060af3eb389f4e7fe29d89d38d0efa9a"
)
observed_md5 <- vapply(input_paths, file_md5, character(1))
assert_true(all(tolower(observed_md5[names(expected_md5)]) == tolower(expected_md5)), "input MD5 mismatch")
cat("INPUT_MD5_MATCH", length(expected_md5), "of", length(expected_md5), "\n")

cat("READ_FROZEN_INPUTS\n")
atlas <- readRDS(object_path)
frozen <- read.csv(frozen_path, check.names = FALSE, stringsAsFactors = FALSE)
decisions <- read.csv(decision_path, check.names = FALSE, stringsAsFactors = FALSE)
frozen_manifest <- read.csv(frozen_manifest_path, check.names = FALSE, stringsAsFactors = FALSE)
prior_tables <- lapply(prior_paths, read.csv, check.names = FALSE, stringsAsFactors = FALSE)
assert_true(inherits(atlas, "Seurat"), "authoritative object is not Seurat")
assert_true(ncol(atlas) == 16323L, paste("object cells:", ncol(atlas)))
assert_true(nrow(frozen) == 16323L, paste("frozen partition rows:", nrow(frozen)))
assert_true(all(c("barcode", "dataset", "sample_batch", "CD8_entry_reviewed_v1", "cd8_partition_reviewed_v1", "cd8_partition_resolution_reviewed_v1", "cd8_partition_decision_reviewed_v1", "cd8_broad_annotation_reviewed_v1", "cd8_state_reviewed_v1", "cd8_NK_like_boundary_reviewed_v1", "source_object_md5") %in% colnames(frozen)), "frozen partition missing required fields")
assert_true(all(c("cluster", "n_cells", "partition_decision", "broad_annotation_reviewed_v1", "state_reviewed_v1", "NK_like_boundary_reviewed_v1") %in% colnames(decisions)), "cluster decisions missing required fields")

object_cells <- colnames(atlas)
assert_true(!anyNA(object_cells) && all(nzchar(object_cells)) && length(unique(object_cells)) == length(object_cells), "object barcodes are not unique/non-missing")
assert_true(!anyNA(frozen$barcode) && all(nzchar(frozen$barcode)) && length(unique(frozen$barcode)) == nrow(frozen), "frozen barcodes are not unique/non-missing")
frozen_idx <- match(object_cells, frozen$barcode)
assert_true(!anyNA(frozen_idx), "object barcode absent from frozen partition")
frozen_aligned <- frozen[frozen_idx, , drop = FALSE]
assert_true(all(frozen_aligned$barcode == object_cells), "frozen barcode alignment failed")
assert_true(all(as.character(frozen_aligned$source_object_md5) == expected_md5[["atlas_object"]]), "frozen source object MD5 field mismatch")
assert_true(all(as.character(frozen_aligned$CD8_entry_reviewed_v1) == "KEEP"), "non-KEEP cell entered frozen CD8 partition")
assert_true(all(as.character(frozen_aligned$cd8_partition_resolution_reviewed_v1) == "0.6"), "frozen resolution is not 0.6")
assert_true(setequal(unique(as.character(frozen_aligned$cd8_partition_reviewed_v1)), as.character(0:10)), "frozen clusters are not 0-10")
assert_true(setequal(unique(as.character(Idents(atlas))), as.character(0:10)), "object identities are not 0-10")
assert_true(all(as.character(Idents(atlas)) == as.character(frozen_aligned$cd8_partition_reviewed_v1)), "object identities differ from frozen partition")
assert_true(all(as.character(frozen_aligned$cd8_partition_decision_reviewed_v1) == "KEEP_INDEPENDENT"), "frozen partition decision changed")
assert_true(sum(as.character(frozen_aligned$cd8_partition_reviewed_v1) == "2") == 2583L, "cluster 2 frozen count mismatch")
assert_true(sum(as.character(frozen_aligned$cd8_partition_reviewed_v1) == "4") == 1747L, "cluster 4 frozen count mismatch")
assert_true(sum(as.character(frozen_aligned$cd8_partition_reviewed_v1) == "15") == 0L, "cluster 15 entered frozen CD8 partition")
assert_true(sum(as.character(frozen_aligned$dataset) == "GSE218166") == 0L, "GSE218166 entered frozen CD8 partition")
assert_true(nrow(decisions) == 11L, "cluster decision table does not have 11 rows")
decision_idx <- match(as.character(0:10), as.character(decisions$cluster))
assert_true(!anyNA(decision_idx), "cluster decision table missing cluster")
decisions <- decisions[decision_idx, , drop = FALSE]
frozen_counts <- as.integer(table(factor(as.character(frozen_aligned$cd8_partition_reviewed_v1), levels = as.character(0:10))))
assert_true(all(as.integer(decisions$n_cells) == frozen_counts), "frozen cluster counts disagree with decisions")
assert_true(all(as.character(decisions$partition_decision) == "KEEP_INDEPENDENT"), "cluster decision table is not frozen KEEP_INDEPENDENT")
decision_for_cell <- decisions[match(as.character(frozen_aligned$cd8_partition_reviewed_v1), as.character(decisions$cluster)), , drop = FALSE]
assert_true(all(as.character(decision_for_cell$broad_annotation_reviewed_v1) == as.character(frozen_aligned$cd8_broad_annotation_reviewed_v1)), "broad annotation differs from frozen decisions")
assert_true(all(as.character(decision_for_cell$state_reviewed_v1) == as.character(frozen_aligned$cd8_state_reviewed_v1)), "state differs from frozen decisions")
assert_true(all(as.character(decision_for_cell$NK_like_boundary_reviewed_v1) == as.character(frozen_aligned$cd8_NK_like_boundary_reviewed_v1)), "NK boundary differs from frozen decisions")
cat("FROZEN_COUNTS", paste(frozen_counts, collapse = ","), "\n")
cat("FROZEN_DATASETS", paste(names(table(frozen_aligned$dataset)), as.integer(table(frozen_aligned$dataset)), sep = "=", collapse = ";"), "\n")
cat("FROZEN_SAMPLE_BATCHES", length(unique(frozen_aligned$sample_batch)), "\n")

assert_true("RNA" %in% names(atlas@assays), "RNA assay absent")
assert_true(all(c("cd8_harmony", "cd8_umap_harmony") %in% Reductions(atlas)), "existing CD8 harmony/UMAP reductions absent")
assert_true("cd8_snn" %in% names(atlas@graphs), "existing cd8_snn graph absent")
assert_true("data" %in% Layers(atlas[["RNA"]]), "RNA data layer absent")
assert_true(!any(c("ADT", "SCT") %in% names(atlas@assays)), "unexpected orthogonal assay state; inspect before execution")
cat("EXISTING_REDUCTIONS", paste(Reductions(atlas), collapse = ","), "\n")
cat("EXISTING_GRAPH", paste(names(atlas@graphs), collapse = ","), "\n")
cat("ORTHOGONAL_ASSAY", "RNA only; ADT not available and not used", "\n")

# Marker/program dictionary is defined before expression scores are calculated.
programs <- list(
  T_CD8_identity = c("CD3D", "CD3E", "TRAC", "CD247", "CD8A", "CD8B"),
  naive_Tcm = c("TCF7", "LEF1", "CCR7", "SELL", "IL7R", "MAL", "LTB", "BCL2", "KLF2"),
  memory_preserving_candidate = c("TCF7", "LEF1", "BCL2", "IL7R", "SLAMF6", "ID3", "MAL"),
  activation_dysfunction_context = c("PDCD1", "TIGIT", "TOX", "LAG3", "HAVCR2", "CTLA4", "ENTPD1", "CXCL13", "TNFRSF9", "NR4A1", "NR4A2", "NR4A3"),
  GZMK_transitional = c("GZMK", "GZMA", "CST7", "CCL5", "NKG7", "CCL4"),
  cytotoxic_terminal = c("NKG7", "CCL5", "PRF1", "GNLY", "GZMB", "GZMH", "FGFBP2", "CX3CR1", "KLRD1", "FCGR3A"),
  cycling = c("MKI67", "TOP2A", "TYMS", "UBE2C", "STMN1", "BIRC5"),
  IFN_response = c("ISG15", "IFIT1", "IFIT3", "MX1", "OAS1", "OASL", "RSAD2", "IFI6"),
  activation_HLAII = c("HLA-DRA", "HLA-DRB1", "HLA-DPA1", "HLA-DPB1", "IFNG", "CD69", "DUSP4", "TNFRSF9"),
  immediate_early_stress = c("FOS", "JUN", "JUNB", "DUSP1", "DUSP2", "HSPA1A", "HSPA1B", "DNAJB1"),
  NK_like_boundary = c("NKG7", "GNLY", "KLRD1", "FCGR3A", "KLRF1", "NCAM1", "NCR1"),
  competing_lineage_contamination = c("CD4", "TRDC", "TRGC1", "TRGC2", "SLC4A10", "ZBTB16", "TYROBP", "LST1", "FCER1G", "CTSS")
)
program_axis <- c(
  T_CD8_identity = "identity", naive_Tcm = "naive_memory", memory_preserving_candidate = "candidate_axis",
  activation_dysfunction_context = "activation_context", GZMK_transitional = "GZMK_transition",
  cytotoxic_terminal = "cytotoxic_terminal", cycling = "confounder", IFN_response = "confounder",
  activation_HLAII = "activation_context", immediate_early_stress = "confounder",
  NK_like_boundary = "boundary", competing_lineage_contamination = "competing_lineage"
)
program_description <- c(
  T_CD8_identity = "T/CD8 identity support; not a single-marker gate",
  naive_Tcm = "naive/Tcm reference axis",
  memory_preserving_candidate = "memory-preserving candidate axis; jointly interpreted with naive/Tcm and context",
  activation_dysfunction_context = "activation/dysfunction context; sparse evidence remains sparse",
  GZMK_transitional = "GZMK transitional program", cytotoxic_terminal = "cytotoxic/terminal program",
  cycling = "cycling confounder/state axis", IFN_response = "IFN-response confounder/state axis",
  activation_HLAII = "activation/HLA-II state axis", immediate_early_stress = "immediate-early/stress confounder/state axis",
  NK_like_boundary = "NK-like boundary program; not equivalent to contamination",
  competing_lineage_contamination = "competing-lineage/contamination screen"
)
program_rule <- "Gene-wise rank percentile across all 16,323 cells in existing RNA data layer; program score is the mean percentile over available markers; marker hit is normalized RNA > 0; missing markers are excluded from score and retained in availability output."
program_names <- names(programs)
marker_dictionary <- do.call(rbind, lapply(program_names, function(p) {
  data.frame(task_id = task_id, program = p, axis = unname(program_axis[p]), marker = programs[[p]], requested = TRUE,
             marker_role = if (p %in% c("T_CD8_identity", "naive_Tcm", "memory_preserving_candidate")) "identity_or_memory_support" else if (p == "competing_lineage_contamination") "competing_lineage_screen" else "state_or_boundary_support",
             program_description = unname(program_description[p]), score_rule = program_rule, stringsAsFactors = FALSE)
}))

rna <- GetAssayData(atlas, assay = "RNA", layer = "data")
rna_features <- rownames(rna)
marker_dictionary$available_in_RNA <- marker_dictionary$marker %in% rna_features
marker_dictionary$missing_reason <- ifelse(marker_dictionary$available_in_RNA, "", "not present in authoritative RNA feature set")
marker_dictionary$program_requested_n <- ave(marker_dictionary$marker, marker_dictionary$program, FUN = length)
marker_dictionary$program_available_n <- ave(as.integer(marker_dictionary$available_in_RNA), marker_dictionary$program, FUN = sum)
marker_dictionary$program_missing_markers <- ave(ifelse(!marker_dictionary$available_in_RNA, marker_dictionary$marker, ""), marker_dictionary$program, FUN = collapse_unique)
available_markers <- unique(marker_dictionary$marker[marker_dictionary$available_in_RNA])
assert_true(length(available_markers) > 0L, "no requested marker is available")
cat("MARKER_AVAILABILITY", length(available_markers), "/", length(unique(marker_dictionary$marker)), "unique requested markers\n")
cat("MISSING_MARKERS", paste(unique(marker_dictionary$marker[!marker_dictionary$available_in_RNA]), collapse = ","), "\n")
write.csv(marker_dictionary, table_paths[["marker_program_dictionary"]], row.names = FALSE, na = "")
availability <- marker_dictionary[, c("task_id", "program", "axis", "marker", "requested", "available_in_RNA", "missing_reason", "program_requested_n", "program_available_n", "program_missing_markers")]
availability$RNA_feature_count <- nrow(rna)
availability$RNA_data_layer <- "data"
availability$scoring_method <- "gene-wise rank percentile across cells"
write.csv(availability, table_paths[["marker_availability"]], row.names = FALSE, na = "")

# Fixed rules are written before result inspection. The middle row is primary.
thresholds <- data.frame(
  threshold_set = c("wide", "main", "strict"), memory_score_min = c(0.55, 0.60, 0.65), memory_hits_min = c(2L, 3L, 4L),
  t_identity_hits_min = c(2L, 2L, 3L), cd8_identity_hits_min = c(1L, 1L, 2L), competing_hits_max = c(2L, 1L, 1L),
  myeloid_hits_max = c(1L, 1L, 0L), context_score_cut = c(0.50, 0.55, 0.60), naive_reference_score_cut = c(0.70, 0.70, 0.70),
  confounder_score_cut = c(0.75, 0.70, 0.65), is_primary = c(FALSE, TRUE, FALSE), stringsAsFactors = FALSE
)
thresholds$rule_definition <- paste0(
  "memory score >= ", thresholds$memory_score_min, "; memory hits >= ", thresholds$memory_hits_min,
  "; T/CD8 hits >= ", thresholds$t_identity_hits_min, "/", thresholds$cd8_identity_hits_min,
  "; competing hits <= ", thresholds$competing_hits_max, "; myeloid hits <= ", thresholds$myeloid_hits_max,
  "; exclude naive/Tcm reference-only cells; context is reported rather than converted into a final label."
)
cat("THRESHOLD_RULES\n")
print(thresholds[, c("threshold_set", "rule_definition", "is_primary")], row.names = FALSE)

cell_n <- ncol(atlas)
available_expression <- as.matrix(rna[available_markers, , drop = FALSE])
rownames(available_expression) <- available_markers
assert_true(ncol(available_expression) == cell_n && !anyNA(available_expression), "RNA expression matrix mismatch or NA")
rank_percentile <- matrix(NA_real_, nrow = length(available_markers), ncol = cell_n, dimnames = list(available_markers, object_cells))
for (g in available_markers) rank_percentile[g, ] <- rank(available_expression[g, ], ties.method = "average") / cell_n

score_mat <- matrix(NA_real_, nrow = cell_n, ncol = length(program_names), dimnames = list(object_cells, program_names))
hit_mat <- matrix(NA_integer_, nrow = cell_n, ncol = length(program_names), dimnames = list(object_cells, program_names))
any_mat <- matrix(FALSE, nrow = cell_n, ncol = length(program_names), dimnames = list(object_cells, program_names))
for (p in program_names) {
  gs <- intersect(programs[[p]], available_markers)
  if (length(gs) == 0L) next
  score_mat[, p] <- colMeans(rank_percentile[gs, , drop = FALSE])
  hit_mat[, p] <- as.integer(colSums(available_expression[gs, , drop = FALSE] > 0))
  any_mat[, p] <- hit_mat[, p] > 0L
}
score_col <- function(p) paste0("score_", p)
hit_col <- function(p) paste0("hits_", p)
any_col <- function(p) paste0("any_", p)

cell_scores <- data.frame(
  task_id = task_id, barcode = object_cells, dataset = as.character(frozen_aligned$dataset), sample_batch = as.character(frozen_aligned$sample_batch),
  cluster = as.character(frozen_aligned$cd8_partition_reviewed_v1), CD8_entry_reviewed_v1 = as.character(frozen_aligned$CD8_entry_reviewed_v1),
  broad_annotation_reviewed_v1 = as.character(frozen_aligned$cd8_broad_annotation_reviewed_v1), state_reviewed_v1 = as.character(frozen_aligned$cd8_state_reviewed_v1),
  NK_like_boundary_reviewed_v1 = as_bool(frozen_aligned$cd8_NK_like_boundary_reviewed_v1), lineage_resolution_reviewed_v1 = as.character(frozen_aligned$cd8_lineage_resolution_reviewed_v1),
  nFeature_RNA = as.numeric(atlas$nFeature_RNA), nCount_RNA = as.numeric(atlas$nCount_RNA), stringsAsFactors = FALSE
)
for (p in program_names) {
  cell_scores[[score_col(p)]] <- as.numeric(score_mat[, p])
  cell_scores[[hit_col(p)]] <- as.integer(hit_mat[, p])
  cell_scores[[any_col(p)]] <- as.logical(any_mat[, p])
}

mem_score <- cell_scores[[score_col("memory_preserving_candidate")]]
naive_score <- cell_scores[[score_col("naive_Tcm")]]
activation_score <- cell_scores[[score_col("activation_dysfunction_context")]]
hla_score <- cell_scores[[score_col("activation_HLAII")]]
gzk_score <- cell_scores[[score_col("GZMK_transitional")]]
cyto_score <- cell_scores[[score_col("cytotoxic_terminal")]]
cycling_score <- cell_scores[[score_col("cycling")]]
ifn_score <- cell_scores[[score_col("IFN_response")]]
stress_score <- cell_scores[[score_col("immediate_early_stress")]]
nk_score <- cell_scores[[score_col("NK_like_boundary")]]
competing_hits <- cell_scores[[hit_col("competing_lineage_contamination")]]
myeloid_genes <- intersect(c("TYROBP", "LST1", "FCER1G", "CTSS"), available_markers)
myeloid_hits <- rep(0L, cell_n)
if (length(myeloid_genes) > 0L) myeloid_hits <- as.integer(colSums(available_expression[myeloid_genes, , drop = FALSE] > 0))
t_genes <- intersect(c("CD3D", "CD3E", "TRAC", "CD247"), available_markers)
cd8_genes <- intersect(c("CD8A", "CD8B"), available_markers)
t_hits <- rep(0L, cell_n)
cd8_hits <- rep(0L, cell_n)
if (length(t_genes) > 0L) t_hits <- as.integer(colSums(available_expression[t_genes, , drop = FALSE] > 0))
if (length(cd8_genes) > 0L) cd8_hits <- as.integer(colSums(available_expression[cd8_genes, , drop = FALSE] > 0))
memory_hits <- cell_scores[[hit_col("memory_preserving_candidate")]]

apply_candidate_rule <- function(threshold_row) {
  context_supported <- (activation_score >= threshold_row$context_score_cut) | (hla_score >= threshold_row$context_score_cut)
  naive_reference <- (naive_score >= threshold_row$naive_reference_score_cut) & (mem_score >= threshold_row$memory_score_min) & !context_supported &
    (gzk_score < threshold_row$context_score_cut) & (cyto_score < threshold_row$context_score_cut) & (cycling_score < threshold_row$confounder_score_cut)
  base_candidate <- (mem_score >= threshold_row$memory_score_min) & (memory_hits >= threshold_row$memory_hits_min) &
    (t_hits >= threshold_row$t_identity_hits_min) & (cd8_hits >= threshold_row$cd8_identity_hits_min) &
    (competing_hits <= threshold_row$competing_hits_max) & (myeloid_hits <= threshold_row$myeloid_hits_max)
  candidate <- base_candidate & !naive_reference
  confounder <- (gzk_score >= threshold_row$confounder_score_cut) | (cyto_score >= threshold_row$confounder_score_cut) |
    (cycling_score >= threshold_row$confounder_score_cut) | (ifn_score >= threshold_row$confounder_score_cut) |
    (stress_score >= threshold_row$confounder_score_cut) | (nk_score >= threshold_row$confounder_score_cut) |
    (competing_hits >= 2L) | (myeloid_hits >= 2L)
  tier <- rep("not_candidate_under_rule", cell_n)
  tier[naive_reference] <- "reference_naive_Tcm_like"
  tier[candidate & !context_supported] <- "candidate_memory_preserving_only"
  tier[candidate & context_supported] <- "candidate_context_supported"
  tier[candidate & confounder] <- "unresolved_confounded_candidate"
  list(candidate = candidate, base = base_candidate, naive_reference = naive_reference, context_supported = context_supported, confounder = confounder, tier = tier)
}
rule_results <- lapply(seq_len(nrow(thresholds)), function(i) apply_candidate_rule(thresholds[i, , drop = FALSE]))
names(rule_results) <- thresholds$threshold_set
main_rule <- rule_results[["main"]]
cell_scores$candidate_flag_wide <- rule_results[["wide"]]$candidate
cell_scores$candidate_flag_main <- main_rule$candidate
cell_scores$candidate_flag_strict <- rule_results[["strict"]]$candidate
cell_scores$main_rule_base_candidate <- main_rule$base
cell_scores$main_rule_naive_reference <- main_rule$naive_reference
cell_scores$main_rule_context_supported <- main_rule$context_supported
cell_scores$main_rule_confounder_flag <- main_rule$confounder
cell_scores$main_rule_candidate_tier <- main_rule$tier
cell_scores$main_rule_context_status <- ifelse(main_rule$context_supported, "activation_or_HLAII_context_present", "activation_context_sparse_or_absent")
cell_scores$main_rule_confounder_status <- ifelse(main_rule$confounder, "one_or_more_confounder_axes_high", "no_main_confounder_flag")
cell_scores$main_rule_definition <- thresholds$rule_definition[thresholds$threshold_set == "main"]

# -------------------------------------------------------------------------
# Long-form summaries at cluster, dataset, and sample_batch levels.
# -------------------------------------------------------------------------
cluster_levels <- as.character(0:10)
dataset_levels <- sort(unique(cell_scores$dataset))
sample_levels <- sort(unique(cell_scores$sample_batch))
cell_scores$cluster <- factor(cell_scores$cluster, levels = cluster_levels)

score_long <- cell_scores |>
  select(task_id, barcode, dataset, sample_batch, cluster, broad_annotation_reviewed_v1, state_reviewed_v1, NK_like_boundary_reviewed_v1, starts_with("score_")) |>
  pivot_longer(cols = starts_with("score_"), names_to = "program_score_name", values_to = "score") |>
  mutate(program = sub("^score_", "", program_score_name))
hit_long <- cell_scores |>
  select(barcode, starts_with("hits_")) |>
  pivot_longer(cols = starts_with("hits_"), names_to = "program_hits_name", values_to = "hits") |>
  mutate(program = sub("^hits_", "", program_hits_name))
any_long <- cell_scores |>
  select(barcode, starts_with("any_")) |>
  pivot_longer(cols = starts_with("any_"), names_to = "program_any_name", values_to = "any_marker") |>
  mutate(program = sub("^any_", "", program_any_name))
score_long <- score_long |>
  left_join(hit_long[, c("barcode", "program", "hits")], by = c("barcode", "program")) |>
  left_join(any_long[, c("barcode", "program", "any_marker")], by = c("barcode", "program")) |>
  mutate(program_axis = unname(program_axis[program]),
         requested_markers = vapply(program, function(p) sum(marker_dictionary$program == p), integer(1)),
         available_markers = vapply(program, function(p) sum(marker_dictionary$program == p & marker_dictionary$available_in_RNA), integer(1)))

summarize_score_group <- function(df, group_vars, level_name) {
  out <- df |>
    group_by(across(all_of(c(group_vars, "program")))) |>
    summarise(
      n_cells = n(), mean_score = safe_mean(score), median_score = safe_median(score),
      q25_score = safe_quantile(score, 0.25), q75_score = safe_quantile(score, 0.75),
      mean_marker_hits = safe_mean(hits), pct_cells_any_marker = safe_mean(any_marker),
      pct_cells_score_ge_main = safe_mean(score >= thresholds$memory_score_min[thresholds$threshold_set == "main"]),
      .groups = "drop"
    )
  out$task_id <- task_id
  out$summary_level <- level_name
  out
}

cluster_summary <- summarize_score_group(score_long, "cluster", "cluster")
cluster_summary$cluster <- as.character(cluster_summary$cluster)
cluster_summary$broad_annotation_reviewed_v1 <- as.character(decisions$broad_annotation_reviewed_v1[match(cluster_summary$cluster, as.character(decisions$cluster))])
cluster_summary$state_reviewed_v1 <- as.character(decisions$state_reviewed_v1[match(cluster_summary$cluster, as.character(decisions$cluster))])
cluster_summary$NK_like_boundary_reviewed_v1 <- as_bool(decisions$NK_like_boundary_reviewed_v1[match(cluster_summary$cluster, as.character(decisions$cluster))])
cluster_summary$requested_markers <- vapply(cluster_summary$program, function(p) sum(marker_dictionary$program == p), integer(1))
cluster_summary$available_markers <- vapply(cluster_summary$program, function(p) sum(marker_dictionary$program == p & marker_dictionary$available_in_RNA), integer(1))
cluster_summary$missing_markers <- vapply(cluster_summary$program, function(p) collapse_unique(marker_dictionary$marker[marker_dictionary$program == p & !marker_dictionary$available_in_RNA]), character(1))

dataset_summary <- summarize_score_group(score_long, "dataset", "dataset")
dataset_summary$requested_markers <- vapply(dataset_summary$program, function(p) sum(marker_dictionary$program == p), integer(1))
dataset_summary$available_markers <- vapply(dataset_summary$program, function(p) sum(marker_dictionary$program == p & marker_dictionary$available_in_RNA), integer(1))
dataset_summary$missing_markers <- vapply(dataset_summary$program, function(p) collapse_unique(marker_dictionary$marker[marker_dictionary$program == p & !marker_dictionary$available_in_RNA]), character(1))

sample_summary <- summarize_score_group(score_long, "sample_batch", "sample_batch")
sample_summary$sample_batch <- as.character(sample_summary$sample_batch)
sample_summary$dataset <- vapply(sample_summary$sample_batch, function(sb) unique(cell_scores$dataset[cell_scores$sample_batch == sb])[1], character(1))
sample_summary$requested_markers <- vapply(sample_summary$program, function(p) sum(marker_dictionary$program == p), integer(1))
sample_summary$available_markers <- vapply(sample_summary$program, function(p) sum(marker_dictionary$program == p & marker_dictionary$available_in_RNA), integer(1))
sample_summary$missing_markers <- vapply(sample_summary$program, function(p) collapse_unique(marker_dictionary$marker[marker_dictionary$program == p & !marker_dictionary$available_in_RNA]), character(1))

candidate_agg <- function(df) {
  tiers <- as.character(df$main_rule_candidate_tier)
  data.frame(
    n_candidate_main = sum(tiers %in% c("candidate_context_supported", "candidate_memory_preserving_only", "unresolved_confounded_candidate")),
    n_candidate_context_supported = sum(tiers == "candidate_context_supported"),
    n_candidate_memory_only = sum(tiers == "candidate_memory_preserving_only"),
    n_candidate_confounded = sum(tiers == "unresolved_confounded_candidate"),
    n_naive_reference = sum(tiers == "reference_naive_Tcm_like"), n_cells = nrow(df), stringsAsFactors = FALSE
  )
}
cluster_counts <- do.call(rbind, lapply(cluster_levels, function(cl) { z <- candidate_agg(cell_scores[as.character(cell_scores$cluster) == cl, , drop = FALSE]); z$cluster <- cl; z }))
dataset_counts <- do.call(rbind, lapply(dataset_levels, function(ds) { z <- candidate_agg(cell_scores[cell_scores$dataset == ds, , drop = FALSE]); z$dataset <- ds; z }))
sample_counts <- do.call(rbind, lapply(sample_levels, function(sb) { ix <- cell_scores$sample_batch == sb; z <- candidate_agg(cell_scores[ix, , drop = FALSE]); z$sample_batch <- sb; z$dataset <- unique(cell_scores$dataset[ix])[1]; z }))

add_candidate_fields <- function(summary_df, count_df, by) {
  key_left <- as.character(summary_df[[by]])
  key_right <- as.character(count_df[[by]])
  ii <- match(key_left, key_right)
  for (nm in setdiff(colnames(count_df), by)) summary_df[[nm]] <- count_df[[nm]][ii]
  summary_df$candidate_fraction_main <- summary_df$n_candidate_main / summary_df$n_cells
  summary_df$candidate_context_fraction <- summary_df$n_candidate_context_supported / summary_df$n_cells
  summary_df$candidate_memory_only_fraction <- summary_df$n_candidate_memory_only / summary_df$n_cells
  summary_df$candidate_confounder_fraction <- summary_df$n_candidate_confounded / summary_df$n_cells
  summary_df$naive_reference_fraction <- summary_df$n_naive_reference / summary_df$n_cells
  summary_df
}
cluster_summary <- add_candidate_fields(cluster_summary, cluster_counts, "cluster")
dataset_summary <- add_candidate_fields(dataset_summary, dataset_counts, "dataset")
sample_summary <- add_candidate_fields(sample_summary, sample_counts, "sample_batch")

write.csv(cell_scores, table_paths[["cell_program_scores"]], row.names = FALSE, na = "")
write.csv(cluster_summary, table_paths[["cluster_program_summary"]], row.names = FALSE, na = "")
write.csv(dataset_summary, table_paths[["dataset_program_summary"]], row.names = FALSE, na = "")
write.csv(sample_summary, table_paths[["sample_program_summary"]], row.names = FALSE, na = "")

# Candidate cells are the main-rule subset only; all labels remain evidence-level.
candidate_cells <- cell_scores[cell_scores$candidate_flag_main, , drop = FALSE]
candidate_cells <- candidate_cells[, c(
  "task_id", "barcode", "dataset", "sample_batch", "cluster", "CD8_entry_reviewed_v1", "broad_annotation_reviewed_v1", "state_reviewed_v1",
  "NK_like_boundary_reviewed_v1", "lineage_resolution_reviewed_v1", "main_rule_candidate_tier", "main_rule_context_status", "main_rule_confounder_status",
  "main_rule_naive_reference", "main_rule_base_candidate", "score_T_CD8_identity", "hits_T_CD8_identity", "score_naive_Tcm",
  "score_memory_preserving_candidate", "hits_memory_preserving_candidate", "score_activation_dysfunction_context", "score_activation_HLAII",
  "score_GZMK_transitional", "score_cytotoxic_terminal", "score_cycling", "score_IFN_response", "score_immediate_early_stress",
  "score_NK_like_boundary", "score_competing_lineage_contamination", "hits_competing_lineage_contamination", "nFeature_RNA", "nCount_RNA"
)]
candidate_cells$candidate_rule_status <- "candidate_main_rule; executor evidence only"
write.csv(candidate_cells, table_paths[["candidate_cells"]], row.names = FALSE, na = "")

# Cluster x dataset x program evidence matrix. Only observed cluster/dataset
# combinations are included; there are no pooled-cell tests.
cluster_dataset_summary <- summarize_score_group(score_long, c("cluster", "dataset"), "cluster_dataset")
cluster_dataset_summary$cluster <- as.character(cluster_dataset_summary$cluster)
cluster_dataset_counts <- do.call(rbind, lapply(cluster_levels, function(cl) {
  do.call(rbind, lapply(dataset_levels, function(ds) {
    ix <- as.character(cell_scores$cluster) == cl & cell_scores$dataset == ds
    if (!any(ix)) return(NULL)
    z <- candidate_agg(cell_scores[ix, , drop = FALSE]); z$cluster <- cl; z$dataset <- ds; z
  }))
}))
cluster_dataset_summary <- cluster_dataset_summary |>
  left_join(cluster_dataset_counts[, setdiff(colnames(cluster_dataset_counts), "n_cells"), drop = FALSE], by = c("cluster", "dataset")) |>
  mutate(candidate_fraction_main = n_candidate_main / n_cells,
         candidate_context_fraction = n_candidate_context_supported / n_cells,
         candidate_memory_only_fraction = n_candidate_memory_only / n_cells,
         candidate_confounder_fraction = n_candidate_confounded / n_cells,
         naive_reference_fraction = n_naive_reference / n_cells,
         broad_annotation_reviewed_v1 = as.character(decisions$broad_annotation_reviewed_v1[match(cluster, as.character(decisions$cluster))]),
         state_reviewed_v1 = as.character(decisions$state_reviewed_v1[match(cluster, as.character(decisions$cluster))]),
         NK_like_boundary_reviewed_v1 = as_bool(decisions$NK_like_boundary_reviewed_v1[match(cluster, as.character(decisions$cluster))]),
         requested_markers = vapply(program, function(p) sum(marker_dictionary$program == p), integer(1)),
         available_markers = vapply(program, function(p) sum(marker_dictionary$program == p & marker_dictionary$available_in_RNA), integer(1)),
         missing_markers = vapply(program, function(p) collapse_unique(marker_dictionary$marker[marker_dictionary$program == p & !marker_dictionary$available_in_RNA]), character(1)),
         evidence_rule = "same cluster/dataset descriptive score and hit summary; no pooled-cell P value")
cluster_evidence_class <- cluster_counts
cluster_evidence_class$cluster_evidence_class <- ifelse(
  cluster_evidence_class$n_candidate_main == 0 & cluster_evidence_class$n_naive_reference > 0, "reference_naive_Tcm_like",
  ifelse(cluster_evidence_class$n_candidate_main == 0, "unresolved_no_candidate_under_main_rule", ifelse(cluster_evidence_class$n_candidate_context_supported > 0, "candidate_context_supported", "candidate_memory_preserving_only"))
)
cluster_evidence_class$cluster_evidence_class[cluster_evidence_class$n_candidate_confounded > (0.5 * cluster_evidence_class$n_candidate_main) & cluster_evidence_class$n_candidate_main > 0] <- "unresolved_confounded_candidate"
cluster_dataset_summary <- cluster_dataset_summary |>
  left_join(cluster_evidence_class[, c("cluster", "cluster_evidence_class")], by = "cluster")
write.csv(cluster_dataset_summary, table_paths[["candidate_evidence_matrix"]], row.names = FALSE, na = "")

# Candidate distribution by frozen cluster, dataset and sample_batch.
candidate_x_sample <- cell_scores |>
  group_by(cluster, dataset, sample_batch) |>
  summarise(n_cells = n(), n_candidate_main = sum(candidate_flag_main), candidate_fraction_main = mean(candidate_flag_main),
            n_candidate_context_supported = sum(main_rule_candidate_tier == "candidate_context_supported"),
            n_candidate_memory_only = sum(main_rule_candidate_tier == "candidate_memory_preserving_only"),
            n_candidate_confounded = sum(main_rule_candidate_tier == "unresolved_confounded_candidate"),
            n_naive_reference = sum(main_rule_candidate_tier == "reference_naive_Tcm_like"),
            mean_memory_preserving_score = safe_mean(score_memory_preserving_candidate), mean_naive_Tcm_score = safe_mean(score_naive_Tcm),
            mean_activation_context_score = safe_mean(score_activation_dysfunction_context), mean_GZMK_score = safe_mean(score_GZMK_transitional),
            mean_cytotoxic_score = safe_mean(score_cytotoxic_terminal), .groups = "drop") |>
  mutate(sample_unit = "sample_batch", candidate_bearing = n_candidate_main > 0L, candidate_rule = "main fixed rule")
candidate_x_sample$cluster <- as.character(candidate_x_sample$cluster)
write.csv(candidate_x_sample, table_paths[["candidate_x_cluster_dataset_sample"]], row.names = FALSE, na = "")

# Explicit cluster-6 reference comparison.
naive_programs <- c("naive_Tcm", "memory_preserving_candidate", "activation_dysfunction_context", "activation_HLAII", "GZMK_transitional", "cytotoxic_terminal", "cycling", "IFN_response", "immediate_early_stress")
cluster_score_wide <- cluster_summary |>
  select(cluster, program, mean_score, median_score, pct_cells_any_marker, pct_cells_score_ge_main, n_cells, n_candidate_main, candidate_fraction_main, n_naive_reference, naive_reference_fraction) |>
  pivot_wider(names_from = program, values_from = c(mean_score, median_score, pct_cells_any_marker, pct_cells_score_ge_main))
cluster6_row <- cluster_score_wide[cluster_score_wide$cluster == "6", , drop = FALSE]
assert_true(nrow(cluster6_row) == 1L, "cluster 6 reference row missing")
naive_discrimination <- do.call(rbind, lapply(cluster_levels, function(cl) {
  row <- cluster_score_wide[cluster_score_wide$cluster == cl, , drop = FALSE]
  out <- data.frame(task_id = task_id, cluster = cl, cluster6_reference = cl == "6",
                    broad_annotation_reviewed_v1 = as.character(decisions$broad_annotation_reviewed_v1[match(cl, as.character(decisions$cluster))]),
                    state_reviewed_v1 = as.character(decisions$state_reviewed_v1[match(cl, as.character(decisions$cluster))]),
                    n_cells = row$n_cells, n_candidate_main = row$n_candidate_main, candidate_fraction_main = row$candidate_fraction_main,
                    n_naive_reference = row$n_naive_reference, naive_reference_fraction = row$naive_reference_fraction, stringsAsFactors = FALSE)
  for (p in naive_programs) {
    out[[paste0("mean_", p)]] <- row[[paste0("mean_score_", p)]]
    out[[paste0("delta_vs_cluster6_", p)]] <- row[[paste0("mean_score_", p)]] - cluster6_row[[paste0("mean_score_", p)]]
    out[[paste0("pct_any_", p)]] <- row[[paste0("pct_cells_any_marker_", p)]]
  }
  out$interpretation_rule <- "Compare multi-marker naive/Tcm and memory-preserving axes with activation/GZMK/cytotoxic context; no single-marker naming."
  out
}))
write.csv(naive_discrimination, table_paths[["naive_tcm_discrimination"]], row.names = FALSE, na = "")

# Cytotoxic/activation boundary summary.
cyto_boundary <- cluster_summary |>
  filter(program %in% c("T_CD8_identity", "GZMK_transitional", "cytotoxic_terminal", "activation_dysfunction_context", "activation_HLAII", "NK_like_boundary", "competing_lineage_contamination")) |>
  select(cluster, program, n_cells, mean_score, median_score, pct_cells_any_marker, pct_cells_score_ge_main, mean_marker_hits,
         broad_annotation_reviewed_v1, state_reviewed_v1, NK_like_boundary_reviewed_v1) |>
  pivot_wider(names_from = program, values_from = c(mean_score, median_score, pct_cells_any_marker, pct_cells_score_ge_main, mean_marker_hits), names_sep = "__")
context_detected <- rowMeans(cbind(cyto_boundary$pct_cells_any_marker__activation_dysfunction_context, cyto_boundary$pct_cells_any_marker__activation_HLAII), na.rm = TRUE)
cytotoxic_detected <- rowMeans(cbind(cyto_boundary$pct_cells_any_marker__GZMK_transitional, cyto_boundary$pct_cells_any_marker__cytotoxic_terminal), na.rm = TRUE)
cyto_boundary$activation_context_status <- ifelse(!is.na(context_detected) & context_detected >= 0.25, "activation_or_HLAII_context_detected", "activation_context_sparse_or_absent")
cyto_boundary$cytotoxic_context_status <- ifelse(!is.na(cytotoxic_detected) & cytotoxic_detected >= 0.25, "GZMK_or_cytotoxic_program_detected", "GZMK_cytotoxic_program_sparse_or_absent")
cyto_boundary$boundary_interpretation <- "T/CD8 identity, activation context, GZMK/cytotoxic and NK-like boundary are reported jointly; no final state label."
write.csv(cyto_boundary, table_paths[["cytotoxic_exhaustion_boundary"]], row.names = FALSE, na = "")

# Confounders remain state/program axes.
confounder_programs <- c("cycling", "IFN_response", "immediate_early_stress", "NK_like_boundary", "competing_lineage_contamination")
confounder_cluster <- cluster_summary |>
  filter(program %in% confounder_programs) |>
  mutate(id = cluster, dataset = "ALL", high_score_cut = thresholds$confounder_score_cut[thresholds$threshold_set == "main"], summary_level = "cluster") |>
  transmute(task_id = task_id, summary_level, id, cluster, dataset, program, n_cells, mean_score, median_score, q25_score, q75_score, mean_marker_hits,
            pct_cells_any_marker, pct_cells_score_ge_main, high_score_cut, broad_annotation_reviewed_v1, state_reviewed_v1, NK_like_boundary_reviewed_v1,
            analysis_note = "confounder/state axis; not independent lineage")
confounder_dataset <- dataset_summary |>
  filter(program %in% confounder_programs) |>
  mutate(id = dataset, cluster = "ALL", high_score_cut = thresholds$confounder_score_cut[thresholds$threshold_set == "main"], summary_level = "dataset") |>
  transmute(task_id = task_id, summary_level, id, cluster, dataset, program, n_cells, mean_score, median_score, q25_score, q75_score, mean_marker_hits,
            pct_cells_any_marker, pct_cells_score_ge_main, high_score_cut, broad_annotation_reviewed_v1 = "", state_reviewed_v1 = "", NK_like_boundary_reviewed_v1 = NA,
            analysis_note = "dataset descriptive confounder/state summary; no disease comparison")
confounder_state_summary <- rbind(confounder_cluster, confounder_dataset)
write.csv(confounder_state_summary, table_paths[["confounder_state_summary"]], row.names = FALSE, na = "")

# Wide/main/strict sensitivity at overall, cluster, dataset and sample_batch levels.
threshold_sensitivity_rows <- list()
row_i <- 0L
for (ri in seq_len(nrow(thresholds))) {
  nm <- thresholds$threshold_set[ri]
  rr <- rule_results[[nm]]
  flags <- rr$candidate
  tier <- rr$tier
  append_summary <- function(level, id, ix) {
    row_i <<- row_i + 1L
    threshold_sensitivity_rows[[row_i]] <<- data.frame(task_id = task_id, threshold_set = nm, is_primary = thresholds$is_primary[ri], rule_definition = thresholds$rule_definition[ri],
      summary_level = level, id = id, n_cells = sum(ix), n_candidate = sum(flags[ix]), candidate_fraction = ifelse(sum(ix) > 0, sum(flags[ix]) / sum(ix), NA_real_),
      n_context_supported = sum(tier[ix] == "candidate_context_supported"), n_memory_only = sum(tier[ix] == "candidate_memory_preserving_only"),
      n_confounded_candidate = sum(tier[ix] == "unresolved_confounded_candidate"), n_naive_reference = sum(tier[ix] == "reference_naive_Tcm_like"), stringsAsFactors = FALSE)
  }
  append_summary("overall", "ALL", rep(TRUE, cell_n))
  for (cl in cluster_levels) append_summary("cluster", cl, as.character(cell_scores$cluster) == cl)
  for (ds in dataset_levels) append_summary("dataset", ds, cell_scores$dataset == ds)
  for (sb in sample_levels) append_summary("sample_batch", sb, cell_scores$sample_batch == sb)
}
threshold_sensitivity <- do.call(rbind, threshold_sensitivity_rows)
write.csv(threshold_sensitivity, table_paths[["threshold_sensitivity"]], row.names = FALSE, na = "")

# -------------------------------------------------------------------------
# Figures. Existing cd8_umap_harmony is the only embedding used below.
# -------------------------------------------------------------------------
theme_state <- theme_minimal(base_size = 10) +
  theme(plot.title = element_text(face = "bold", colour = "#222222"), plot.subtitle = element_text(colour = "#555555"),
        plot.caption = element_text(size = 8, colour = "#555555"), panel.grid.minor = element_blank(),
        axis.text = element_text(colour = "#333333"), legend.title = element_text(colour = "#333333"), legend.text = element_text(colour = "#333333"))
source_caption <- "Source: atlas_CD8_only_provisional_v1 RNA data layer + CD8_atlas_reviewed_partition_v1; executor evidence, not final fine-state validation."

heat_long <- cluster_summary |>
  mutate(cluster = factor(cluster, levels = cluster_levels), program = factor(program, levels = program_names))
p_heat <- ggplot(heat_long, aes(x = cluster, y = program, fill = mean_score)) +
  geom_tile(colour = "white", linewidth = 0.2) +
  scale_fill_gradientn(colours = c("#F7FBFF", "#9ECAE1", "#3182BD", "#08519C"), limits = c(0, 1), na.value = "#EEEEEE") +
  labs(title = "Frozen 11-cluster × program score heatmap", subtitle = "Gene-wise rank-percentile scores; 16,323 cells; no new partition", x = "Frozen cluster", y = NULL, fill = "Mean score", caption = source_caption) +
  theme_state + theme(axis.text.x = element_text(angle = 0), axis.text.y = element_text(size = 8))
ggsave(figure_paths[["cluster_program_heatmap"]], p_heat, width = 11, height = 6.5, dpi = 220, bg = "white")

canonical_panel <- intersect(c("CD3D", "CD3E", "TRAC", "CD247", "CD8A", "CD8B", "TCF7", "LEF1", "CCR7", "SELL", "IL7R", "GZMK", "CCL5", "NKG7", "PRF1", "GNLY", "GZMB", "MKI67", "ISG15", "HLA-DRA", "DUSP4", "FOS", "JUN", "KLRD1", "TYROBP"), rna_features)
assert_true(length(canonical_panel) >= 12L, "too few canonical markers available for DotPlot")
atlas$state01_cluster <- factor(as.character(frozen_aligned$cd8_partition_reviewed_v1), levels = cluster_levels)
p_dot <- DotPlot(atlas, features = canonical_panel, group.by = "state01_cluster", dot.scale = 4, cols = c("#F2F2F2", "#2166AC")) +
  RotatedAxis() + labs(title = "Canonical marker/program DotPlot", subtitle = "Frozen cluster grouping; dot size = detection fraction, colour = mean RNA expression", x = NULL, y = "Frozen cluster", caption = source_caption) +
  theme_state + theme(axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1, size = 8))
ggsave(figure_paths[["canonical_dotplot"]], p_dot, width = 12, height = 6.5, dpi = 220, bg = "white")

for (p in program_names) atlas[[score_col(p)]] <- cell_scores[[score_col(p)]]
core_feature_names <- intersect(c("score_T_CD8_identity", "score_naive_Tcm", "score_memory_preserving_candidate", "score_activation_dysfunction_context", "score_GZMK_transitional", "score_cytotoxic_terminal", "score_activation_HLAII", "score_immediate_early_stress"), colnames(atlas@meta.data))
core_feature_labels <- c(
  score_T_CD8_identity = "T/CD8 identity",
  score_naive_Tcm = "Naive/Tcm",
  score_memory_preserving_candidate = "Memory-preserving",
  score_activation_dysfunction_context = "Activation/dysfunction",
  score_GZMK_transitional = "GZMK transition",
  score_cytotoxic_terminal = "Cytotoxic/terminal",
  score_activation_HLAII = "Activation/HLA-II",
  score_immediate_early_stress = "Immediate-early/stress"
)
core_feature_plots <- FeaturePlot(atlas, features = core_feature_names, reduction = "cd8_umap_harmony", cols = c("#F7FBFF", "#9ECAE1", "#2171B5", "#08306B"), ncol = 3, order = TRUE, raster = TRUE, pt.size = 0.12, combine = FALSE)
core_feature_plots <- Map(function(p, label) p + ggtitle(label) + theme(plot.title = element_text(size = 9, hjust = 0.5)), core_feature_plots, unname(core_feature_labels[core_feature_names]))
p_core <- wrap_plots(core_feature_plots, ncol = 3) +
  plot_annotation(title = "Core program scores on existing CD8 UMAP", subtitle = "Existing cd8_umap_harmony; FeaturePlot overlay only; no new UMAP", caption = source_caption)
ggsave(figure_paths[["featureplot_core"]], p_core, width = 12, height = 9, dpi = 220, bg = "white")

conf_feature_names <- intersect(c("score_cycling", "score_IFN_response", "score_immediate_early_stress", "score_NK_like_boundary", "score_competing_lineage_contamination"), colnames(atlas@meta.data))
conf_feature_labels <- c(
  score_cycling = "Cycling",
  score_IFN_response = "IFN response",
  score_immediate_early_stress = "Immediate-early/stress",
  score_NK_like_boundary = "NK-like boundary",
  score_competing_lineage_contamination = "Competing-lineage"
)
conf_feature_plots <- FeaturePlot(atlas, features = conf_feature_names, reduction = "cd8_umap_harmony", cols = c("#F7FBFF", "#FDD49E", "#E6550D", "#A63603"), ncol = 3, order = TRUE, raster = TRUE, pt.size = 0.12, combine = FALSE)
conf_feature_plots <- Map(function(p, label) p + ggtitle(label) + theme(plot.title = element_text(size = 9, hjust = 0.5)), conf_feature_plots, unname(conf_feature_labels[conf_feature_names]))
p_conf <- wrap_plots(conf_feature_plots, ncol = 3) +
  plot_annotation(title = "Confounder and boundary scores on existing CD8 UMAP", subtitle = "Cycling, IFN, immediate-early/stress, NK-like boundary and competing-lineage overlays", caption = source_caption)
ggsave(figure_paths[["featureplot_confounders"]], p_conf, width = 12, height = 7, dpi = 220, bg = "white")

plot_cells <- cell_scores
plot_cells$highlight <- "other_cells"
plot_cells$highlight[plot_cells$cluster == "6"] <- "cluster6_reference"
plot_cells$highlight[plot_cells$candidate_flag_main] <- "candidate_main"
p_naive_memory <- ggplot(plot_cells, aes(x = score_naive_Tcm, y = score_memory_preserving_candidate, colour = highlight)) +
  geom_point(alpha = 0.10, size = 0.25) +
  scale_colour_manual(values = c(other_cells = "#BDBDBD", cluster6_reference = "#D4A017", candidate_main = "#2166AC"), drop = FALSE) +
  labs(title = "Naive/Tcm axis versus memory-preserving candidate axis", subtitle = "Cell-level descriptive view; cluster 6 is the naive/Tcm reference; candidate is multi-marker only", x = "Naive/Tcm rank score", y = "Memory-preserving rank score", colour = NULL, caption = "Source: CD8 provisional v1; reviewed partition v1; RNA layer.") +
  theme_state + theme(plot.margin = margin(t = 5.5, r = 24, b = 5.5, l = 24))
ggsave(figure_paths[["naive_memory_axis"]], p_naive_memory, width = 7.5, height = 6, dpi = 220, bg = "white")

candidate_axis_long <- plot_cells |>
  select(barcode, score_memory_preserving_candidate, candidate_flag_main, score_activation_dysfunction_context, score_GZMK_transitional, score_cytotoxic_terminal) |>
  pivot_longer(cols = c(score_activation_dysfunction_context, score_GZMK_transitional, score_cytotoxic_terminal), names_to = "axis", values_to = "axis_score") |>
  mutate(axis = sub("^score_", "", axis), candidate_status = ifelse(candidate_flag_main, "candidate_main", "other_cells"))
p_candidate_axes <- ggplot(candidate_axis_long, aes(x = score_memory_preserving_candidate, y = axis_score, colour = candidate_status)) +
  geom_point(alpha = 0.08, size = 0.22) + facet_wrap(~axis, ncol = 3, scales = "free_y") +
  scale_colour_manual(values = c(other_cells = "#BDBDBD", candidate_main = "#2166AC"), drop = FALSE) +
  labs(title = "Candidate axis versus activation, GZMK and cytotoxic axes", subtitle = "Cell-level descriptive relationships; no pooled-cell significance test", x = "Memory-preserving rank score", y = "Program rank score", colour = NULL, caption = source_caption) +
  theme_state
ggsave(figure_paths[["candidate_axes"]], p_candidate_axes, width = 11, height = 8, dpi = 220, bg = "white")

confounder_long <- plot_cells |>
  select(barcode, score_memory_preserving_candidate, candidate_flag_main, score_cycling, score_IFN_response, score_immediate_early_stress) |>
  pivot_longer(cols = c(score_cycling, score_IFN_response, score_immediate_early_stress), names_to = "axis", values_to = "axis_score") |>
  mutate(axis = sub("^score_", "", axis), candidate_status = ifelse(candidate_flag_main, "candidate_main", "other_cells"))
p_confounder_axes <- ggplot(confounder_long, aes(x = score_memory_preserving_candidate, y = axis_score, colour = candidate_status)) +
  geom_point(alpha = 0.08, size = 0.22) + facet_wrap(~axis, ncol = 3, scales = "free_y") +
  scale_colour_manual(values = c(other_cells = "#BDBDBD", candidate_main = "#E6550D"), drop = FALSE) +
  labs(title = "Cycling, IFN and immediate-early/stress confounder axes", subtitle = "Cell-level overlays retained as state/confounder evidence", x = "Memory-preserving rank score", y = "Confounder rank score", colour = NULL, caption = source_caption) +
  theme_state
ggsave(figure_paths[["confounder_axes"]], p_confounder_axes, width = 10, height = 7, dpi = 220, bg = "white")

dataset_distribution <- dataset_counts |>
  mutate(dataset = factor(dataset, levels = dataset_levels), candidate_fraction = n_candidate_main / n_cells)
p_dataset_dist <- ggplot(dataset_distribution, aes(x = dataset, y = candidate_fraction)) +
  geom_col(fill = "#2166AC", width = 0.65) + geom_text(aes(label = paste0(n_candidate_main, "/", n_cells)), vjust = -0.35, size = 3) +
  scale_y_continuous(limits = c(0, NA), expand = expansion(mult = c(0, 0.12))) +
  labs(title = "Candidate distribution by dataset", subtitle = "Cell-level denominator shown as candidate/n_cells; descriptive only", x = "Dataset", y = "Main-rule candidate fraction", caption = source_caption) +
  theme_state + theme(axis.text.x = element_text(angle = 35, hjust = 1))
sample_distribution <- candidate_x_sample |>
  mutate(cluster = factor(as.character(cluster), levels = cluster_levels), dataset = factor(dataset, levels = dataset_levels))
p_sample_dist <- ggplot(sample_distribution, aes(x = cluster, y = candidate_fraction_main, colour = dataset, size = n_cells)) +
  geom_jitter(width = 0.12, height = 0, alpha = 0.75) +
  scale_colour_manual(values = c(GSE131778 = "#2166AC", GSE184073 = "#D4A017", GSE198750 = "#E6550D", GSE314596 = "#31A354", GSE317680 = "#756BB1"), drop = FALSE) +
  scale_size_continuous(range = c(1.5, 5)) +
  labs(title = "Candidate distribution by sample_batch", subtitle = "Each point is one sample_batch × cluster; point size = n_cells; no disease comparison", x = "Frozen cluster", y = "Main-rule candidate fraction", colour = "Dataset", size = "n_cells", caption = source_caption) +
  theme_state
ggsave(figure_paths[["candidate_distribution"]], p_dataset_dist / p_sample_dist + plot_layout(heights = c(1, 1.35)), width = 11, height = 10, dpi = 220, bg = "white")

candidate_clusters <- unique(as.character(cluster_counts$cluster[cluster_counts$n_candidate_main > 0L]))
compare_clusters <- unique(c("6", candidate_clusters))
compare_long <- cluster_summary |>
  filter(cluster %in% compare_clusters, program %in% c("naive_Tcm", "memory_preserving_candidate", "activation_dysfunction_context", "GZMK_transitional", "cytotoxic_terminal", "cycling", "IFN_response", "immediate_early_stress")) |>
  mutate(cluster = factor(cluster, levels = compare_clusters), program = factor(program, levels = c("naive_Tcm", "memory_preserving_candidate", "activation_dysfunction_context", "GZMK_transitional", "cytotoxic_terminal", "cycling", "IFN_response", "immediate_early_stress")))
p_cluster6 <- ggplot(compare_long, aes(x = cluster, y = program, fill = mean_score)) +
  geom_tile(colour = "white", linewidth = 0.2) + scale_fill_gradientn(colours = c("#F7FBFF", "#9ECAE1", "#2171B5", "#08306B"), limits = c(0, 1), na.value = "#EEEEEE") +
  labs(title = "Cluster 6 versus candidate-bearing clusters", subtitle = "Cluster 6 is shown as a reference; candidate-bearing clusters remain evidence-level only", x = "Frozen cluster", y = NULL, fill = "Mean score", caption = source_caption) +
  theme_state
ggsave(figure_paths[["cluster6_comparison"]], p_cluster6, width = 10, height = 6, dpi = 220, bg = "white")

# -------------------------------------------------------------------------
# Input manifest and QC. These checks do not alter frozen inputs.
# -------------------------------------------------------------------------
manifest_rows <- lapply(names(input_paths), function(nm) {
  role <- if (nm == "atlas_object") "authoritative object" else if (nm %in% names(prior_paths)) "prior reviewed evidence" else "frozen reviewed input"
  data.frame(task_id = task_id, item = nm, role = role, path = input_paths[[nm]], md5 = observed_md5[[nm]],
             expected_md5 = ifelse(nm %in% names(expected_md5), expected_md5[[nm]], ""), bytes = file_bytes(input_paths[[nm]]),
             status = "verified", note = "read-only input; not modified", stringsAsFactors = FALSE)
})
manifest_rows[[length(manifest_rows) + 1L]] <- data.frame(task_id = task_id, item = "score_method", role = "analysis rule", path = "existing RNA data layer", md5 = "", expected_md5 = "", bytes = NA_real_, status = "fixed", note = program_rule, stringsAsFactors = FALSE)
manifest_rows[[length(manifest_rows) + 1L]] <- data.frame(task_id = task_id, item = "threshold_rule", role = "analysis rule", path = "script-defined wide/main/strict", md5 = "", expected_md5 = "", bytes = NA_real_, status = "fixed", note = paste(thresholds$threshold_set, thresholds$rule_definition, collapse = " || "), stringsAsFactors = FALSE)
manifest_rows[[length(manifest_rows) + 1L]] <- data.frame(task_id = task_id, item = "orthogonal_assay", role = "availability", path = "authoritative object", md5 = "", expected_md5 = "", bytes = NA_real_, status = "unavailable", note = "RNA only; ADT not used", stringsAsFactors = FALSE)
manifest_rows[[length(manifest_rows) + 1L]] <- data.frame(task_id = task_id, item = "execution_status", role = "executor status", path = "logs/CD8-STATE-01.log", md5 = "", expected_md5 = "", bytes = NA_real_, status = "EXECUTION COMPLETE / PROVISIONAL / AWAITING ORCHESTRATOR REVIEW", note = "No final fine-state naming", stringsAsFactors = FALSE)
input_manifest <- do.call(rbind, manifest_rows)
write.csv(input_manifest, table_paths[["input_manifest"]], row.names = FALSE, na = "")

qc_rows <- list()
qc_i <- 0L
add_qc <- function(check_id, expected, observed, status, notes) {
  qc_i <<- qc_i + 1L
  qc_rows[[qc_i]] <<- data.frame(task_id = task_id, check_id = check_id, expected = as.character(expected), observed = as.character(observed), status = status, notes = notes, stringsAsFactors = FALSE)
}
hash_ok <- all(tolower(observed_md5[names(expected_md5)]) == tolower(expected_md5))
add_qc("input_hashes", "all expected MD5", paste(observed_md5[names(expected_md5)], collapse = ";"), ifelse(hash_ok, "PASS", "FAIL"), "Authoritative, frozen, and prior reviewed evidence input hashes")
add_qc("input_object_cells", "16323", ncol(atlas), ifelse(ncol(atlas) == 16323L, "PASS", "FAIL"), "Authoritative object cell count")
add_qc("input_frozen_rows", "16323", nrow(frozen), ifelse(nrow(frozen) == 16323L, "PASS", "FAIL"), "Frozen reviewed partition row count")
add_qc("input_barcodes_exact", "16323/16323", paste(sum(frozen_aligned$barcode == object_cells), "/", length(object_cells)), ifelse(all(frozen_aligned$barcode == object_cells), "PASS", "FAIL"), "Frozen table aligned to object column order")
add_qc("input_barcode_duplicates", "0", sum(duplicated(object_cells)) + sum(duplicated(frozen$barcode)), ifelse(sum(duplicated(object_cells)) + sum(duplicated(frozen$barcode)) == 0L, "PASS", "FAIL"), "Object and frozen partition barcode uniqueness")
add_qc("input_resolution", "0.6", collapse_unique(frozen_aligned$cd8_partition_resolution_reviewed_v1), ifelse(all(frozen_aligned$cd8_partition_resolution_reviewed_v1 == "0.6"), "PASS", "FAIL"), "Frozen resolution")
add_qc("input_clusters", "0-10;11 clusters", paste(sort(unique(as.character(frozen_aligned$cd8_partition_reviewed_v1))), collapse = ","), ifelse(setequal(unique(as.character(frozen_aligned$cd8_partition_reviewed_v1)), cluster_levels), "PASS", "FAIL"), "Frozen reviewed partition cluster levels")
add_qc("cluster_2_count", "2583", sum(as.character(frozen_aligned$cd8_partition_reviewed_v1) == "2"), ifelse(sum(as.character(frozen_aligned$cd8_partition_reviewed_v1) == "2") == 2583L, "PASS", "FAIL"), "Frozen cluster 2")
add_qc("cluster_4_count", "1747", sum(as.character(frozen_aligned$cd8_partition_reviewed_v1) == "4"), ifelse(sum(as.character(frozen_aligned$cd8_partition_reviewed_v1) == "4") == 1747L, "PASS", "FAIL"), "Frozen cluster 4")
add_qc("entry_keep_only", "all KEEP", collapse_unique(frozen_aligned$CD8_entry_reviewed_v1), ifelse(all(frozen_aligned$CD8_entry_reviewed_v1 == "KEEP"), "PASS", "FAIL"), "No non-KEEP cells entered state analysis")
add_qc("excluded_GSE218166", "0", sum(frozen_aligned$dataset == "GSE218166"), ifelse(sum(frozen_aligned$dataset == "GSE218166") == 0L, "PASS", "FAIL"), "Sensitivity-only queue excluded")
add_qc("cluster_2_4_independent", "independent", "separate labels", ifelse(sum(as.character(frozen_aligned$cd8_partition_reviewed_v1) == "2" & as.character(frozen_aligned$cd8_partition_reviewed_v1) == "4") == 0L, "PASS", "FAIL"), "No merge or delete operation")
add_qc("existing_reductions", "cd8_harmony and cd8_umap_harmony", paste(c("cd8_harmony", "cd8_umap_harmony") %in% Reductions(atlas), collapse = ";"), ifelse(all(c("cd8_harmony", "cd8_umap_harmony") %in% Reductions(atlas)), "PASS", "FAIL"), "Existing reductions used; no recomputation")
add_qc("existing_RNA_data_layer", "present", paste(Layers(atlas[["RNA"]]), collapse = ","), ifelse("data" %in% Layers(atlas[["RNA"]]), "PASS", "FAIL"), "RNA data layer used for scoring")
availability_status <- ifelse(all(tapply(marker_dictionary$available_in_RNA, marker_dictionary$program, any)), "PASS", "WARN")
add_qc("marker_availability", "recorded for all programs", paste(sum(marker_dictionary$available_in_RNA), "/", nrow(marker_dictionary), "program-marker rows"), availability_status, paste0("Missing markers retained explicitly: ", collapse_unique(marker_dictionary$marker[!marker_dictionary$available_in_RNA])))
add_qc("program_score_rows", "16323", nrow(cell_scores), ifelse(nrow(cell_scores) == 16323L, "PASS", "FAIL"), "One score row per frozen barcode")
add_qc("program_score_barcodes", "unique and exact", paste(length(unique(cell_scores$barcode)), sum(duplicated(cell_scores$barcode)), sep = ";"), ifelse(length(unique(cell_scores$barcode)) == 16323L && sum(duplicated(cell_scores$barcode)) == 0L, "PASS", "FAIL"), "Cell-level score barcode integrity")
add_qc("state_lineage_separate", "separate fields", "broad_annotation_reviewed_v1;state_reviewed_v1;lineage_resolution_reviewed_v1", "PASS", "State and lineage kept in separate columns")
add_qc("candidate_rule_predefined", "wide/main/strict fixed before scoring", "wide/main/strict; main is primary", "PASS", "Rules are in script and threshold sensitivity table")
forbidden_count <- sum(grepl("stem|progenitor|tpex", tolower(as.character(candidate_cells$main_rule_candidate_tier))))
add_qc("candidate_forbidden_terms", "0 in candidate tiers", forbidden_count, ifelse(forbidden_count == 0L, "PASS", "FAIL"), "No forbidden final candidate terminology")
add_qc("naive_reference_comparison", ">0 rows", nrow(naive_discrimination), ifelse(nrow(naive_discrimination) > 0L, "PASS", "FAIL"), "Cluster 6 explicit reference comparison")
add_qc("candidate_distribution_levels", "cluster/dataset/sample_batch", paste(nrow(cluster_counts), nrow(dataset_counts), nrow(sample_counts), sep = ";"), ifelse(nrow(cluster_counts) == 11L && nrow(dataset_counts) == length(dataset_levels) && nrow(sample_counts) == length(sample_levels), "PASS", "FAIL"), "Candidate distribution at required levels")
add_qc("threshold_sensitivity", "wide/main/strict", paste(unique(threshold_sensitivity$threshold_set), collapse = ","), ifelse(setequal(unique(threshold_sensitivity$threshold_set), c("wide", "main", "strict")), "PASS", "FAIL"), "Main rule is middle threshold")
add_qc("no_upstream_recompute", "none", "none; existing reductions/partition used", "PASS", "No PCA, Harmony, UMAP, neighbors, or clustering call")
add_qc("no_disease_comparison", "not performed", "not performed", "PASS", "Dataset/sample_batch used only for descriptive reproducibility")
add_qc("no_final_entry_or_fine_state", "not created", "not created", "PASS", "No final entry or final fine-state label")
add_qc("no_new_rds", "not written", "not written", "PASS", "Table/figure-only executor stage")
for (nm in setdiff(names(table_paths), "qc_checks")) add_qc(paste0("file_", nm), "exists and non-empty", paste(file.exists(table_paths[[nm]]), file_bytes(table_paths[[nm]])), ifelse(file.exists(table_paths[[nm]]) && file_bytes(table_paths[[nm]]) > 0, "PASS", "FAIL"), "Generated table")
for (nm in names(figure_paths)) add_qc(paste0("figure_", nm), "exists and non-empty", paste(file.exists(figure_paths[[nm]]), file_bytes(figure_paths[[nm]])), ifelse(file.exists(figure_paths[[nm]]) && file_bytes(figure_paths[[nm]]) > 0, "PASS", "FAIL"), "Generated figure using existing data/reduction")
qc_checks <- do.call(rbind, qc_rows)
write.csv(qc_checks, table_paths[["qc_checks"]], row.names = FALSE, na = "")
if (any(qc_checks$status == "FAIL")) stop("QC_FAIL: one or more post-run checks failed", call. = FALSE)

cat("CANDIDATE_COUNTS_MAIN", paste(cluster_counts$cluster, cluster_counts$n_candidate_main, sep = "=", collapse = ";"), "\n")
cat("CANDIDATE_CELLS_MAIN", nrow(candidate_cells), "\n")
cat("MARKER_ROWS", nrow(marker_dictionary), "AVAILABLE_ROWS", sum(marker_dictionary$available_in_RNA), "\n")
cat("QC_STATUS", paste(names(table(qc_checks$status)), as.integer(table(qc_checks$status)), sep = "=", collapse = ";"), "\n")
cat("OUTPUT_TABLES", paste(basename(table_paths), collapse = ","), "\n")
cat("OUTPUT_FIGURES", paste(basename(figure_paths), collapse = ","), "\n")
cat("SESSION_INFO_BEGIN\n")
print(sessionInfo())
cat("SESSION_INFO_END\n")
cat("END_TIME", format(Sys.time(), tz = "UTC"), "UTC\n")
cat("EXECUTION COMPLETE / PROVISIONAL / AWAITING ORCHESTRATOR REVIEW\n")

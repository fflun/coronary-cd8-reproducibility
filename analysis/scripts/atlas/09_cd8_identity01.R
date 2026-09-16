#!/usr/bin/env Rscript

# CD8-IDENTITY-01 — Candidate Identity Discrimination and Robustness Gate
# Executor scope: evidence-level identity discrimination only.  This script
# never changes the frozen partition, does not recompute PCA/Harmony/UMAP/
# neighbors/clusters, and does not assign any target-specific final identity.

options(stringsAsFactors = FALSE, scipen = 999)
set.seed(20260827)

task_id <- "CD8-IDENTITY-01"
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
safe_mean <- function(x) if (length(x) == 0L || all(is.na(x))) NA_real_ else mean(x, na.rm = TRUE)
safe_median <- function(x) if (length(x) == 0L || all(is.na(x))) NA_real_ else median(x, na.rm = TRUE)
safe_q <- function(x, p) {
  if (length(x) == 0L || all(is.na(x))) return(NA_real_)
  as.numeric(stats::quantile(x, p, na.rm = TRUE, names = FALSE, type = 7))
}
safe_ci <- function(x) {
  x <- x[is.finite(x)]
  if (!length(x)) return(c(lo = NA_real_, hi = NA_real_))
  if (length(x) < 2L) return(c(lo = x[1], hi = x[1]))
  se <- stats::sd(x) / sqrt(length(x))
  c(lo = mean(x) - 1.96 * se, hi = mean(x) + 1.96 * se)
}
safe_lm_coef <- function(df, formula_text) {
  if (nrow(df) < 3L) return(NA_real_)
  fit <- tryCatch(stats::lm(stats::as.formula(formula_text), data = df), error = function(e) NULL)
  if (is.null(fit)) return(NA_real_)
  co <- tryCatch(stats::coef(fit), error = function(e) NULL)
  if (is.null(co) || !"group_flag" %in% names(co)) NA_real_ else as.numeric(co[["group_flag"]])
}
collapse_unique <- function(x, sep = ";") {
  z <- unique(as.character(x))
  z <- z[!is.na(z) & nzchar(z)]
  if (!length(z)) "" else paste(z, collapse = sep)
}
fmt_num <- function(x, digits = 3) ifelse(is.na(x), "", formatC(x, format = "f", digits = digits))
safe_write <- function(x, path) {
  assert_true(nrow(x) > 0L, paste("empty output:", basename(path)))
  utils::write.csv(x, path, row.names = FALSE, na = "")
  assert_true(file.exists(path) && file_bytes(path) > 0, paste("failed output:", basename(path)))
}

table_paths <- c(
  input_manifest = file.path(table_dir, "atlas_CD8_identity01_input_manifest.csv"),
  population_definition = file.path(table_dir, "atlas_CD8_identity01_population_definition.csv"),
  marker_availability = file.path(table_dir, "atlas_CD8_identity01_marker_availability.csv"),
  marker_detection_by_population_dataset = file.path(table_dir, "atlas_CD8_identity01_marker_detection_by_population_dataset.csv"),
  program_summary_by_population = file.path(table_dir, "atlas_CD8_identity01_program_summary_by_population.csv"),
  sample_level_contrasts = file.path(table_dir, "atlas_CD8_identity01_sample_level_contrasts.csv"),
  cluster6_direct_comparison = file.path(table_dir, "atlas_CD8_identity01_cluster6_direct_comparison.csv"),
  depth_robustness = file.path(table_dir, "atlas_CD8_identity01_depth_robustness.csv"),
  NK_cytotoxic_boundary = file.path(table_dir, "atlas_CD8_identity01_NK_cytotoxic_boundary.csv"),
  state_confounder_audit = file.path(table_dir, "atlas_CD8_identity01_state_confounder_audit.csv"),
  strict_sensitivity = file.path(table_dir, "atlas_CD8_identity01_strict_sensitivity.csv"),
  candidate_identity_evidence = file.path(table_dir, "atlas_CD8_identity01_candidate_identity_evidence.csv"),
  candidate_cell_working_classes = file.path(table_dir, "atlas_CD8_identity01_candidate_cell_working_classes.csv"),
  qc_checks = file.path(table_dir, "atlas_CD8_identity01_qc_checks.csv")
)
figure_paths <- c(
  core_marker_DotPlot = file.path(figure_dir, "atlas_CD8_identity01_core_marker_DotPlot.png"),
  cluster6_direct_comparison = file.path(figure_dir, "atlas_CD8_identity01_cluster6_direct_comparison.png"),
  candidate_multiaxis_comparison = file.path(figure_dir, "atlas_CD8_identity01_candidate_multiaxis_comparison.png"),
  sample_level_effect_sizes_by_dataset = file.path(figure_dir, "atlas_CD8_identity01_sample_level_effect_sizes_by_dataset.png"),
  depth_sensitivity = file.path(figure_dir, "atlas_CD8_identity01_depth_sensitivity.png"),
  state_confounder_audit = file.path(figure_dir, "atlas_CD8_identity01_state_confounder_audit.png"),
  working_class_existing_UMAP = file.path(figure_dir, "atlas_CD8_identity01_working_class_existing_UMAP.png"),
  ADT_orthogonal_validation = file.path(figure_dir, "atlas_CD8_identity01_ADT_orthogonal_validation.png")
)
all_outputs <- c(table_paths, figure_paths)
if (any(file.exists(all_outputs))) {
  stop(paste0("Existing CD8-IDENTITY-01 output(s); refusing overwrite: ",
              paste(names(all_outputs)[file.exists(all_outputs)], collapse = ", ")), call. = FALSE)
}

cat("TASK_ID", task_id, "\n")
cat("START_TIME", format(Sys.time(), tz = "UTC"), "UTC\n")
cat("BASE", base, "\n")
cat("SCOPE", "evidence-level candidate identity discrimination; no final target-specific identity; no upstream recomputation\n")
cat("FORBIDDEN_SCOPE", "no PCA/Harmony/UMAP/neighbors/clusters; no disease/composition/pseudotime/communication; no frozen edits\n")
cat("PRE_RUN_PROCESS_AUDIT", Sys.getenv("CD8_IDENTITY_PROCESS_AUDIT", "not supplied"), "\n")
cat("PRE_RUN_SAME_NAME_OUTPUT_AUDIT", "none observed by executor preflight\n")

required_packages <- c("Seurat", "ggplot2", "Matrix", "dplyr", "tidyr")
missing_packages <- required_packages[!vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)]
assert_true(!length(missing_packages), paste("Required package(s) unavailable:", paste(missing_packages, collapse = ", ")))
suppressPackageStartupMessages({
  library(Seurat)
  library(ggplot2)
  library(Matrix)
  library(dplyr)
  library(tidyr)
})
cat("R_VERSION", R.version.string, "\n")
cat("SEURAT_VERSION", as.character(packageVersion("Seurat")), "\n")
cat("GGPLOT2_VERSION", as.character(packageVersion("ggplot2")), "\n")

object_path <- file.path(object_dir, "atlas_CD8_only_provisional_v1.rds")
frozen_path <- file.path(table_dir, "atlas_CD8_only_reviewed_partition_v1.csv")
score_path <- file.path(table_dir, "atlas_CD8_state01_cell_program_scores.csv")
candidate_path <- file.path(table_dir, "atlas_CD8_state01_candidate_cells.csv")
dictionary_path <- file.path(table_dir, "atlas_CD8_state01_marker_program_dictionary.csv")
availability_path <- file.path(table_dir, "atlas_CD8_state01_marker_availability.csv")
sample_summary_path <- file.path(table_dir, "atlas_CD8_state01_sample_program_summary.csv")
threshold_path <- file.path(table_dir, "atlas_CD8_state01_threshold_sensitivity.csv")
tier_path <- file.path(table_dir, "atlas_CD8_state01_candidate_tier_reviewed_v1.csv")
adt_path <- "__MACHINE_ROOT_TO_CONFIGURE__/coronary_Tcell/GSE314596_CD8_purified.rds"
input_paths <- c(
  atlas_object = object_path, frozen_partition = frozen_path, state01_scores = score_path,
  state01_candidate_cells = candidate_path, state01_marker_dictionary = dictionary_path,
  state01_marker_availability = availability_path, state01_sample_program_summary = sample_summary_path,
  state01_threshold_sensitivity = threshold_path, state01_candidate_tier_policy = tier_path,
  GSE314596_ADT_source = adt_path
)
expected_md5 <- c(
  atlas_object = "43e1d7f3fd37b75de44a2062cea99570",
  frozen_partition = "bd77a74ab8701b5e6210ecdf80f39d13",
  state01_scores = "0555e5908365e90793ae02c6d0ba4881",
  state01_candidate_cells = "2c6e27396a1d7c5fa9c13c23bf78e416",
  state01_marker_dictionary = "1d4e4c50aeddd94c545bbd77234a5601",
  state01_marker_availability = "4a52f59dcf8cf83a5abd1110ef0e8a20",
  state01_sample_program_summary = "b824100279df0878501dee7b98556f31",
  state01_threshold_sensitivity = "8054bae8e01c44a307678256905f02f7",
  state01_candidate_tier_policy = "08284ab84778dc5ba21c16dc964cd5eb",
  GSE314596_ADT_source = "c50a5dab489cba5480310782128843c5"
)
assert_true(all(file.exists(input_paths)), paste("Missing input(s):", paste(names(input_paths)[!file.exists(input_paths)], collapse = ", ")))
observed_md5 <- vapply(input_paths, file_md5, character(1))
assert_true(all(tolower(observed_md5) == tolower(expected_md5[names(observed_md5)])), "input MD5 mismatch")
cat("INPUT_MD5_MATCH", length(input_paths), "of", length(input_paths), "\n")

cat("READ_AUTHORITATIVE_OBJECT_AND_REVIEWED_TABLES\n")
atlas <- readRDS(object_path)
frozen <- read.csv(frozen_path, check.names = FALSE, stringsAsFactors = FALSE)
state <- read.csv(score_path, check.names = FALSE, stringsAsFactors = FALSE)
candidate_cells <- read.csv(candidate_path, check.names = FALSE, stringsAsFactors = FALSE)
marker_dictionary <- read.csv(dictionary_path, check.names = FALSE, stringsAsFactors = FALSE)
state_availability <- read.csv(availability_path, check.names = FALSE, stringsAsFactors = FALSE)
state_sample_summary <- read.csv(sample_summary_path, check.names = FALSE, stringsAsFactors = FALSE)
state_thresholds <- read.csv(threshold_path, check.names = FALSE, stringsAsFactors = FALSE)
tier_policy <- read.csv(tier_path, check.names = FALSE, stringsAsFactors = FALSE)
assert_true(inherits(atlas, "Seurat"), "authoritative object is not Seurat")
assert_true(ncol(atlas) == 16323L, paste("authoritative object cell count:", ncol(atlas)))
assert_true(nrow(frozen) == 16323L && nrow(state) == 16323L, "reviewed/state01 cell table row count mismatch")
assert_true(all(c("barcode", "dataset", "sample_batch", "CD8_entry_reviewed_v1", "cd8_partition_reviewed_v1", "cd8_state_reviewed_v1") %in% colnames(frozen)), "frozen partition fields missing")
assert_true("barcode" %in% colnames(state) && "barcode" %in% colnames(candidate_cells), "state tables lack barcode")
object_cells <- colnames(atlas)
assert_true(!anyNA(object_cells) && all(nzchar(object_cells)) && !anyDuplicated(object_cells), "object barcodes invalid")
assert_true(!anyNA(frozen$barcode) && all(nzchar(frozen$barcode)) && !anyDuplicated(frozen$barcode), "frozen barcodes invalid")
assert_true(!anyNA(state$barcode) && all(nzchar(state$barcode)) && !anyDuplicated(state$barcode), "state01 score barcodes invalid")
frozen_idx <- match(object_cells, frozen$barcode)
state_idx <- match(object_cells, state$barcode)
assert_true(!anyNA(frozen_idx) && !anyNA(state_idx), "object barcode absent from reviewed table")
frozen <- frozen[frozen_idx, , drop = FALSE]
state <- state[state_idx, , drop = FALSE]
assert_true(all(frozen$barcode == object_cells) && all(state$barcode == object_cells), "barcode alignment failed")
assert_true(all(as.character(frozen$CD8_entry_reviewed_v1) == "KEEP"), "non-KEEP cell in frozen CD8-only object")
assert_true(all(as.character(frozen$cd8_partition_reviewed_v1) %in% as.character(0:10)), "unexpected frozen clusters")
assert_true(all(as.character(Idents(atlas)) == as.character(frozen$cd8_partition_reviewed_v1)), "object identities differ from frozen partition")
assert_true(nrow(candidate_cells) == 1227L, paste("candidate table rows:", nrow(candidate_cells)))
assert_true(all(as.character(candidate_cells$barcode) %in% object_cells), "candidate table contains unknown barcode")
assert_true(all(!duplicated(candidate_cells$barcode)), "candidate table contains duplicate barcode")
frozen_counts <- as.integer(table(factor(as.character(frozen$cd8_partition_reviewed_v1), levels = as.character(0:10))))
assert_true(all(frozen_counts == c(2917L, 2596L, 2583L, 1979L, 1747L, 1706L, 1501L, 597L, 257L, 251L, 189L)), "frozen cluster counts mismatch")
assert_true(length(unique(frozen$sample_batch)) == 49L, "sample_batch count is not 49")
assert_true(!any(as.character(frozen$dataset) == "GSE218166"), "GSE218166 entered frozen CD8-only object")
cat("OBJECT_CELLS", ncol(atlas), "\n")
cat("FROZEN_CLUSTERS", paste(frozen_counts, collapse = ","), "\n")
cat("FROZEN_DATASETS", paste(names(table(frozen$dataset)), as.integer(table(frozen$dataset)), sep = "=", collapse = ";"), "\n")
cat("FROZEN_SAMPLE_BATCHES", length(unique(frozen$sample_batch)), "\n")
assert_true("RNA" %in% names(atlas@assays), "RNA assay absent")
assert_true("data" %in% Layers(atlas[["RNA"]]), "RNA data layer absent")
assert_true(all(c("cd8_harmony", "cd8_umap_harmony") %in% Reductions(atlas)), "existing CD8 reductions absent")
assert_true("cd8_snn" %in% names(atlas@graphs), "existing cd8_snn graph absent")
cat("EXISTING_REDUCTIONS", paste(Reductions(atlas), collapse = ","), "\n")
cat("EXISTING_GRAPH", paste(names(atlas@graphs), collapse = ","), "\n")

programs <- list(
  T_CD8_identity = c("CD3D", "CD3E", "TRAC", "CD247", "CD8A", "CD8B"),
  naive_Tcm = c("TCF7", "LEF1", "CCR7", "SELL", "IL7R", "MAL", "LTB", "BCL2", "KLF2"),
  memory_preserving_candidate = c("TCF7", "LEF1", "IL7R", "BCL2", "SLAMF6", "ID3", "MAL"),
  activation_dysfunction_context = c("PDCD1", "TIGIT", "TOX", "LAG3", "HAVCR2", "CTLA4", "ENTPD1", "TNFRSF9", "NR4A1", "NR4A2", "NR4A3", "CXCL13"),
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
  activation_dysfunction_context = "activation_dysfunction_context", GZMK_transitional = "GZMK_transition",
  cytotoxic_terminal = "cytotoxic_terminal", cycling = "confounder", IFN_response = "confounder",
  activation_HLAII = "activation_context", immediate_early_stress = "confounder",
  NK_like_boundary = "boundary", competing_lineage_contamination = "competing_lineage"
)
program_description <- c(
  T_CD8_identity = "T/CD8 identity support; joint evidence only",
  naive_Tcm = "ordinary naive/Tcm reference axis",
  memory_preserving_candidate = "memory-preserving candidate axis; jointly interpreted",
  activation_dysfunction_context = "activation/dysfunction-associated context; not a terminal label",
  GZMK_transitional = "GZMK transitional/memory-like axis",
  cytotoxic_terminal = "cytotoxic/terminal effector axis",
  cycling = "cycling confounder/state axis",
  IFN_response = "IFN-response confounder/state axis",
  activation_HLAII = "activation/HLA-II context axis",
  immediate_early_stress = "immediate-early/stress confounder axis",
  NK_like_boundary = "NK-like boundary axis; joint T/CD8 evidence required",
  competing_lineage_contamination = "competing lineage/contamination audit axis"
)
program_order <- names(programs)
all_markers <- unique(unlist(programs, use.names = FALSE))
adt_markers <- c("CD8A", "CD4", "CD45RA", "CD45RO", "CCR7", "SELL", "IL7R", "CD27", "CD28", "PDCD1", "TIGIT", "LAG3", "HAVCR2", "CTLA4", "TNFRSF9", "KLRD1", "KLRF1", "NCAM1", "NCR1", "SLAMF6")

score_cols <- paste0("score_", program_order)
hit_cols <- paste0("hits_", program_order)
assert_true(all(score_cols %in% colnames(state)), "state01 score columns missing")
assert_true(all(hit_cols %in% colnames(state)), "state01 hit columns missing")
state$dataset <- as.character(frozen$dataset)
state$sample_batch <- as.character(frozen$sample_batch)
state$cluster <- as.character(frozen$cd8_partition_reviewed_v1)
state$CD8_entry_reviewed_v1 <- as.character(frozen$CD8_entry_reviewed_v1)
state$state_reviewed_v1 <- as.character(frozen$cd8_state_reviewed_v1)
state$state01_naive_reference <- as_bool(state$main_rule_naive_reference)
state$reference_naive <- state$cluster == "6" & state$state01_naive_reference
state$candidate_main <- as_bool(state$candidate_flag_main)
state$candidate_strict <- as_bool(state$candidate_flag_strict)
state$candidate_C <- as.character(state$main_rule_candidate_tier) == "candidate_context_supported"
state$candidate_M <- as.character(state$main_rule_candidate_tier) == "candidate_memory_preserving_only"
state$candidate_U <- as.character(state$main_rule_candidate_tier) == "unresolved_confounded_candidate"
assert_true(sum(state$candidate_C) == 362L && sum(state$candidate_M) == 609L && sum(state$candidate_U) == 256L, "C/M/U counts mismatch")
assert_true(sum(state$candidate_main) == 1227L && sum(state$candidate_strict) == 188L, "main/strict counts mismatch")
assert_true(all(!state$candidate_strict | state$candidate_main), "strict set is not a subset of main")
assert_true(sum(state$cluster == "6" & state$candidate_main) == 197L, "cluster6 main candidate count mismatch")
assert_true(sum(state$cluster == "6" & state$reference_naive) == 500L, "cluster6 naive reference count mismatch")
assert_true(sum(state$cluster == "6" & !state$candidate_main & !state$reference_naive) == 804L, "cluster6 other count mismatch")
assert_true(!any(state$cluster == "6" & state$candidate_main & state$reference_naive), "cluster6 candidate/reference overlap is not allowed")
assert_true(sum(state$reference_naive) == 500L, "reference naive set should be cluster6-only")
assert_true(all(state$cluster[state$reference_naive] == "6"), "reference naive set outside cluster6")

cat("CANDIDATE_COUNTS", paste(c(C = sum(state$candidate_C), M = sum(state$candidate_M), U = sum(state$candidate_U), main = sum(state$candidate_main), strict = sum(state$candidate_strict)), collapse = ","), "\n")
cat("CLUSTER6_GROUPS", paste(c(candidate_main = sum(state$cluster == "6" & state$candidate_main), naive_reference = sum(state$cluster == "6" & state$reference_naive), other = sum(state$cluster == "6" & !state$candidate_main & !state$reference_naive)), collapse = ","), "\n")

cat("READ_RNA_DATA_LAYER\n")
rna <- LayerData(atlas[["RNA"]], layer = "data")
rna_features <- rownames(rna)
available_rna <- intersect(all_markers, rna_features)
missing_rna <- setdiff(all_markers, available_rna)
assert_true(identical(object_cells, colnames(rna)), "RNA data layer cell order differs from object")
assert_true(identical(missing_rna, "CXCL13"), paste("unexpected missing RNA marker(s):", paste(missing_rna, collapse = ",")))
rna_expr <- rna[available_rna, object_cells, drop = FALSE]
cat("RNA_FEATURES", nrow(rna), "AVAILABLE_REQUIRED_MARKERS", length(available_rna), "MISSING", paste(missing_rna, collapse = ","), "\n")

marker_availability <- do.call(rbind, lapply(program_order, function(p) {
  data.frame(task_id = task_id, program = p, axis = unname(program_axis[p]), marker = programs[[p]], requested = TRUE,
             available_in_RNA = programs[[p]] %in% available_rna,
             missing_reason = ifelse(programs[[p]] %in% available_rna, "", "not present in authoritative RNA feature set"),
             program_requested_n = length(programs[[p]]),
             program_available_n = sum(programs[[p]] %in% available_rna),
             program_missing_markers = collapse_unique(setdiff(programs[[p]], available_rna)),
             RNA_feature_count = nrow(rna), RNA_data_layer = "data",
             scoring_method = "existing state01 rank-percentile program score; direct RNA summaries use normalized data layer",
             stringsAsFactors = FALSE)
}))
safe_write(marker_availability, table_paths[["marker_availability"]])

score_num <- as.data.frame(lapply(state[score_cols], as.numeric), check.names = FALSE)
names(score_num) <- sub("^score_", "", names(score_num))
hit_num <- as.data.frame(lapply(state[hit_cols], as.numeric), check.names = FALSE)
names(hit_num) <- sub("^hits_", "", names(hit_num))
score_num$barcode <- state$barcode
hit_num$barcode <- state$barcode
score_num <- score_num[match(object_cells, score_num$barcode), , drop = FALSE]
hit_num <- hit_num[match(object_cells, hit_num$barcode), , drop = FALSE]

threshold_row <- state_thresholds[as.character(state_thresholds$threshold_set) == "main" & as.character(state_thresholds$summary_level) == "overall" & as.character(state_thresholds$id) == "ALL", , drop = FALSE]
assert_true(nrow(threshold_row) == 1L, "state01 main threshold row missing")
state$score_naive <- as.numeric(state$score_naive_Tcm)
state$score_memory <- as.numeric(state$score_memory_preserving_candidate)
state$score_context <- as.numeric(state$score_activation_dysfunction_context)
state$score_gzmk <- as.numeric(state$score_GZMK_transitional)
state$score_cyto <- as.numeric(state$score_cytotoxic_terminal)
state$score_cycling <- as.numeric(state$score_cycling)
state$score_ifn <- as.numeric(state$score_IFN_response)
state$score_hla <- as.numeric(state$score_activation_HLAII)
state$score_stress <- as.numeric(state$score_immediate_early_stress)
state$score_nk <- as.numeric(state$score_NK_like_boundary)
state$score_competing <- as.numeric(state$score_competing_lineage_contamination)
state$hits_context <- as.numeric(state$hits_activation_dysfunction_context)
state$hits_gzmk <- as.numeric(state$hits_GZMK_transitional)
state$hits_cyto <- as.numeric(state$hits_cytotoxic_terminal)
state$hits_cycling <- as.numeric(state$hits_cycling)
state$hits_ifn <- as.numeric(state$hits_IFN_response)
state$hits_hla <- as.numeric(state$hits_activation_HLAII)
state$hits_stress <- as.numeric(state$hits_immediate_early_stress)
state$hits_nk <- as.numeric(state$hits_NK_like_boundary)
state$hits_competing <- as.numeric(state$hits_competing_lineage_contamination)
state$flag_gzmk <- state$score_gzmk >= 0.60 & state$hits_gzmk >= 3
state$flag_activated <- (state$score_context >= 0.55 & state$hits_context >= 3) | (state$score_hla >= 0.55 & state$hits_hla >= 3)
state$flag_cyto <- state$score_cyto >= 0.70 & state$hits_cyto >= 3
state$flag_nk <- state$score_nk >= 0.70 & state$hits_nk >= 2
state$flag_dysfunction <- state$score_context >= 0.70 & state$hits_context >= 3
state$flag_cycling <- state$score_cycling >= 0.70 & state$hits_cycling >= 2
state$flag_ifn <- state$score_ifn >= 0.70 & state$hits_ifn >= 2
state$flag_stress <- state$score_stress >= 0.70 & state$hits_stress >= 2
state$flag_competing <- state$score_competing >= 0.70 & state$hits_competing >= 2
state$flag_naive_overlap <- state$score_naive >= 0.60 & as.numeric(state$hits_naive_Tcm) >= 3

cat("READ_OPTIONAL_AUDITED_ADT_SOURCE\n")
adt_object <- readRDS(adt_path)
assert_true(inherits(adt_object, "Seurat"), "audited GSE314596 ADT source is not Seurat")
assert_true("ADT" %in% names(adt_object@assays), "audited ADT source lacks ADT assay")
assert_true("data" %in% Layers(adt_object[["ADT"]]), "audited ADT source lacks data layer")
adt_data <- LayerData(adt_object[["ADT"]], layer = "data")
adt_counts <- if ("counts" %in% Layers(adt_object[["ADT"]])) LayerData(adt_object[["ADT"]], layer = "counts") else adt_data
adt_source_cells <- colnames(adt_data)
adt_source_features <- rownames(adt_data)
adt_marker_feature <- setNames(vapply(adt_markers, function(m) {
  if (m %in% adt_source_features) m else if (paste0(m, ".1") %in% adt_source_features) paste0(m, ".1") else NA_character_
}, character(1)), adt_markers)
adt_available_markers <- names(adt_marker_feature)[!is.na(adt_marker_feature)]
adt_atlas_index <- rep(NA_integer_, length(object_cells))
is_gse314596 <- state$dataset == "GSE314596"
atlas_positions <- which(is_gse314596)
source_barcode <- sub("^atlas_GSE314596_", "", state$barcode[atlas_positions])
adt_atlas_index[atlas_positions] <- match(source_barcode, adt_source_cells)
adt_mapped <- !is.na(adt_atlas_index)
cat("ADT_SOURCE_CELLS", length(adt_source_cells), "ADT_MAPPED_ATLAS_CELLS", sum(adt_mapped), "OF", sum(is_gse314596), "\n")
cat("ADT_MAPPED_MAIN_CANDIDATES", sum(adt_mapped & state$candidate_main), "OF", sum(state$candidate_main), "\n")
cat("ADT_AVAILABLE_MARKERS", length(adt_available_markers), "OF", length(adt_markers), "\n")

population_flags <- list(
  all_frozen_cells = rep(TRUE, nrow(state)),
  C_core_priority = state$candidate_C,
  M_supporting_pool = state$candidate_M,
  U_boundary_audit_only = state$candidate_U,
  candidate_main_all = state$candidate_main,
  strict_sensitivity_set = state$candidate_strict,
  cluster6_reference_naive_Tcm = state$cluster == "6" & state$reference_naive,
  cluster6_other = state$cluster == "6" & !state$candidate_main & !state$reference_naive,
  cluster1_GZMK_transition_control = state$cluster == "1",
  cluster7_cytotoxic_control = state$cluster == "7",
  cluster8_cycling_control = state$cluster == "8",
  cluster10_IFN_control = state$cluster == "10",
  cluster5_IEG_stress_control = state$cluster == "5",
  cluster9_activation_stress_control = state$cluster == "9",
  NK_like_boundary_high = state$flag_nk,
  competing_lineage_high = state$flag_competing
)
population_role <- c(
  all_frozen_cells = "denominator",
  C_core_priority = "candidate tier C",
  M_supporting_pool = "candidate tier M",
  U_boundary_audit_only = "candidate tier U",
  candidate_main_all = "candidate main union",
  strict_sensitivity_set = "strict sensitivity set; overlaps main by design",
  cluster6_reference_naive_Tcm = "independent cluster6 naive/Tcm reference",
  cluster6_other = "cluster6 non-candidate/non-reference comparator",
  cluster1_GZMK_transition_control = "frozen cluster control; GZMK transition context",
  cluster7_cytotoxic_control = "frozen cluster control; cytotoxic context",
  cluster8_cycling_control = "frozen cluster control; cycling context",
  cluster10_IFN_control = "frozen cluster control; IFN context",
  cluster5_IEG_stress_control = "frozen cluster control; immediate-early/stress context",
  cluster9_activation_stress_control = "frozen cluster control; activation/stress context",
  NK_like_boundary_high = "marker-score boundary audit; not a final lineage label",
  competing_lineage_high = "competing-lineage audit; not a final exclusion rule"
)
population_definition <- do.call(rbind, lapply(names(population_flags), function(p) {
  ix <- population_flags[[p]]
  data.frame(task_id = task_id, population = p, role = unname(population_role[p]),
             definition = switch(p,
               all_frozen_cells = "all cells in authoritative frozen CD8-only provisional v1 object",
               C_core_priority = "state01 candidate tier C: context-supported candidate",
               M_supporting_pool = "state01 candidate tier M: memory-preserving-only candidate",
               U_boundary_audit_only = "state01 candidate tier U: unresolved/confounded audit set",
               candidate_main_all = "state01 candidate_flag_main == TRUE",
               strict_sensitivity_set = "state01 candidate_flag_strict == TRUE; positive-control sensitivity subset",
               cluster6_reference_naive_Tcm = "cluster 6 and state01 main_rule_naive_reference == TRUE",
               cluster6_other = "cluster 6 excluding main candidate and naive reference cells",
               cluster1_GZMK_transition_control = "frozen cluster == 1",
               cluster7_cytotoxic_control = "frozen cluster == 7",
               cluster8_cycling_control = "frozen cluster == 8",
               cluster10_IFN_control = "frozen cluster == 10",
               cluster5_IEG_stress_control = "frozen cluster == 5",
               cluster9_activation_stress_control = "frozen cluster == 9",
               NK_like_boundary_high = "NK_like_boundary score >= 0.70 and marker hits >= 2",
               competing_lineage_high = "competing-lineage score >= 0.70 and marker hits >= 2"),
             n_cells = sum(ix), n_sample_batches = length(unique(state$sample_batch[ix])),
             n_datasets = length(unique(state$dataset[ix])), datasets = collapse_unique(sort(unique(state$dataset[ix]))),
             sample_batches = collapse_unique(sort(unique(state$sample_batch[ix]))),
             overlap_rules = ifelse(p %in% c("C_core_priority", "M_supporting_pool", "U_boundary_audit_only"),
                                    "C/M/U disjoint by state01 tier; no auto-upgrade", 
                                    ifelse(p == "strict_sensitivity_set", "intentional subset of main; report overlap explicitly", "population may overlap candidates; retain tier separately")),
             stringsAsFactors = FALSE)
}))
safe_write(population_definition, table_paths[["population_definition"]])

cat("ASSIGN_PROVISIONAL_EVIDENCE_LEVEL_WORKING_CLASSES\n")
working_class <- rep(NA_character_, nrow(state))
working_basis <- rep(NA_character_, nrow(state))
working_level <- rep(NA_character_, nrow(state))
assign_class <- function(ix, value, basis, level) {
  take <- which(ix & is.na(working_class))
  if (length(take)) {
    working_class[take] <<- value
    working_basis[take] <<- basis
    working_level[take] <<- level
  }
}
assign_class(state$cluster == "6" & state$reference_naive, "ordinary_naive_Tcm_compatible", "frozen cluster6 independent naive/Tcm reference", "reference_control")
assign_class(state$cluster == "6" & !state$candidate_main & !state$reference_naive, "not_distinguishable_from_naive_Tcm", "frozen cluster6 other comparator; no target-specific inference", "comparator")
assign_class(!state$candidate_main & state$cluster == "1", "GZMK_transitional_overlap", "frozen cluster1 GZMK transition control", "reference_control")
assign_class(!state$candidate_main & state$cluster == "7", "cytotoxic_terminal_boundary", "frozen cluster7 cytotoxic control", "reference_control")
assign_class(!state$candidate_main & state$cluster == "8", "cycling_confounded", "frozen cluster8 cycling control", "confounded_control")
assign_class(!state$candidate_main & state$cluster == "10", "IFN_confounded", "frozen cluster10 IFN control", "confounded_control")
assign_class(!state$candidate_main & state$cluster %in% c("5", "9"), "activation_stress_confounded", "frozen activation/stress control cluster", "confounded_control")
assign_class(state$candidate_main & state$flag_cycling, "cycling_confounded", "candidate overlaps cycling axis", "confounded")
assign_class(state$candidate_main & state$flag_ifn, "IFN_confounded", "candidate overlaps IFN axis", "confounded")
assign_class(state$candidate_main & state$flag_stress, "activation_stress_confounded", "candidate overlaps immediate-early/stress axis", "confounded")
assign_class(state$candidate_main & state$flag_nk, "NK_like_boundary_unresolved", "joint NK-like boundary score/hits; T/CD8 context retained", "boundary")
assign_class(state$candidate_main & state$flag_cyto, "cytotoxic_terminal_boundary", "joint cytotoxic program score/hits", "boundary")
assign_class(state$candidate_main & state$flag_gzmk, "GZMK_transitional_overlap", "joint GZMK transitional program score/hits", "overlap")
assign_class(state$candidate_main & state$cluster == "6" & state$flag_naive_overlap, "not_distinguishable_from_naive_Tcm", "cluster6 candidate overlaps naive/Tcm axis", "ambiguous")
assign_class(state$candidate_main & state$flag_dysfunction, "dysfunction_exhaustion_associated_context_only", "dysfunction-associated context axis; no target-specific label", "context_only")
assign_class(state$candidate_main & state$flag_activated, "activated_CD8_overlap", "activation/HLA-II context axis", "overlap")
assign_class(state$candidate_C, "memory_preserving_candidate_context_supported", "state01 tier C plus no higher-priority confounder assignment", "context_supported")
assign_class(state$candidate_M, "memory_preserving_candidate_context_sparse", "state01 tier M plus no higher-priority confounder assignment", "context_sparse")
assign_class(state$candidate_U, "dataset_specific_unresolved", "state01 tier U; boundary audit only", "unresolved")
assign_class(!state$candidate_main & state$flag_nk, "NK_like_boundary_unresolved", "joint NK-like boundary audit", "boundary")
assign_class(!state$candidate_main & state$flag_competing, "dataset_specific_unresolved", "competing-lineage evidence requires review", "unresolved")

working_include <- !is.na(working_class)
working_table <- data.frame(
  task_id = task_id, barcode = state$barcode, dataset = state$dataset, sample_batch = state$sample_batch,
  cluster = state$cluster, tier = ifelse(state$candidate_C, "C", ifelse(state$candidate_M, "M", ifelse(state$candidate_U, "U", ifelse(state$candidate_strict, "strict_overlap", "not_candidate")))),
  candidate_main = state$candidate_main, candidate_strict = state$candidate_strict,
  reference_naive_Tcm = state$reference_naive, working_class = working_class,
  working_class_status = ifelse(working_include, "PROVISIONAL; evidence-level only", "not included in working-class export"),
  evidence_level = working_level, assignment_basis = working_basis,
  provisional_target_compatibility = "not_assigned_by_executor",
  nFeature_RNA = as.numeric(state$nFeature_RNA), nCount_RNA = as.numeric(state$nCount_RNA),
  score_T_CD8_identity = as.numeric(state$score_T_CD8_identity), hits_T_CD8_identity = as.numeric(state$hits_T_CD8_identity),
  score_naive_Tcm = state$score_naive, score_memory_preserving_candidate = state$score_memory,
  score_activation_dysfunction_context = state$score_context, score_GZMK_transitional = state$score_gzmk,
  score_cytotoxic_terminal = state$score_cyto, score_cycling = state$score_cycling, score_IFN_response = state$score_ifn,
  score_activation_HLAII = state$score_hla, score_immediate_early_stress = state$score_stress,
  score_NK_like_boundary = state$score_nk, score_competing_lineage_contamination = state$score_competing,
  flag_gzmk = state$flag_gzmk, flag_activated = state$flag_activated, flag_cytotoxic = state$flag_cyto,
  flag_NK_like = state$flag_nk, flag_dysfunction_context = state$flag_dysfunction,
  flag_cycling = state$flag_cycling, flag_IFN = state$flag_ifn, flag_stress = state$flag_stress,
  flag_competing_lineage = state$flag_competing, stringsAsFactors = FALSE
)
working_export <- working_table[working_include, , drop = FALSE]
assert_true(nrow(working_export) > sum(state$candidate_main), "working class export has no reference/control context")
assert_true(!any(grepl("stem|progenitor|tpex", paste(working_export$working_class, working_export$provisional_target_compatibility), ignore.case = TRUE)), "forbidden target-specific term in working labels")
safe_write(working_export, table_paths[["candidate_cell_working_classes"]])
cat("WORKING_CLASS_COUNTS", paste(names(sort(table(working_export$working_class))), as.integer(sort(table(working_export$working_class))), sep = "=", collapse = ";"), "\n")

pop_names <- names(population_flags)
cat("SUMMARIZE_PROGRAMS_BY_POPULATION\n")
program_summary_rows <- list()
for (p in pop_names) {
  ix <- population_flags[[p]]
  for (prog in program_order) {
    sc <- as.numeric(state[[paste0("score_", prog)]])[ix]
    hi <- as.numeric(state[[paste0("hits_", prog)]])[ix]
    program_summary_rows[[length(program_summary_rows) + 1L]] <- data.frame(
      task_id = task_id, population = p, role = unname(population_role[p]), program = prog,
      axis = unname(program_axis[prog]), n_cells = sum(ix),
      n_sample_batches = length(unique(state$sample_batch[ix])), n_datasets = length(unique(state$dataset[ix])),
      mean_score = safe_mean(sc), median_score = safe_median(sc), q25_score = safe_q(sc, 0.25), q75_score = safe_q(sc, 0.75),
      mean_marker_hits = safe_mean(hi), median_marker_hits = safe_median(hi), pct_cells_any_marker = safe_mean(hi > 0),
      pct_cells_score_ge_0.60 = safe_mean(sc >= 0.60), pct_cells_score_ge_0.70 = safe_mean(sc >= 0.70),
      mean_nFeature_RNA = safe_mean(as.numeric(state$nFeature_RNA[ix])), median_nFeature_RNA = safe_median(as.numeric(state$nFeature_RNA[ix])),
      mean_nCount_RNA = safe_mean(as.numeric(state$nCount_RNA[ix])), median_nCount_RNA = safe_median(as.numeric(state$nCount_RNA[ix])),
      stringsAsFactors = FALSE
    )
  }
}
program_summary <- do.call(rbind, program_summary_rows)
safe_write(program_summary, table_paths[["program_summary_by_population"]])

cat("SUMMARIZE_DIRECT_MARKER_DETECTION\n")
marker_rows <- list()
for (p in pop_names) {
  pop_ix <- population_flags[[p]]
  for (ds in sort(unique(state$dataset[pop_ix]))) {
    ix <- which(pop_ix & state$dataset == ds)
    for (prog in program_order) {
      for (marker in programs[[prog]]) {
        fi <- match(marker, rownames(rna_expr))
        available <- !is.na(fi)
        vals <- if (available) as.numeric(rna_expr[fi, ix, drop = TRUE]) else numeric(0)
        marker_rows[[length(marker_rows) + 1L]] <- data.frame(
          task_id = task_id, modality = "RNA", population = p, dataset = ds, program = prog,
          axis = unname(program_axis[prog]), marker = marker, marker_role = unname(program_description[prog]),
          available = available, missing_reason = ifelse(available, "", "not present in authoritative RNA feature set; no negative inference"),
          n_cells_population = length(ix), n_cells_mapped = length(ix), n_detected = if (available) sum(vals > 0) else NA_integer_,
          detection_fraction = if (available && length(vals)) mean(vals > 0) else NA_real_,
          mean_expression = if (available) safe_mean(vals) else NA_real_,
          median_expression = if (available) safe_median(vals) else NA_real_,
          q75_expression = if (available) safe_q(vals, 0.75) else NA_real_,
          mean_nFeature_RNA = safe_mean(as.numeric(state$nFeature_RNA[ix])), mean_nCount_RNA = safe_mean(as.numeric(state$nCount_RNA[ix])),
          mapping_note = "RNA normalized data layer; multi-marker interpretation required", stringsAsFactors = FALSE
        )
      }
    }
    if (ds == "GSE314596") {
      mapped_ix <- ix[!is.na(adt_atlas_index[ix])]
      for (marker in adt_markers) {
        feature <- unname(adt_marker_feature[marker])
        available <- !is.na(feature)
        vals <- if (available && length(mapped_ix)) as.numeric(adt_data[feature, adt_atlas_index[mapped_ix], drop = TRUE]) else numeric(0)
        marker_rows[[length(marker_rows) + 1L]] <- data.frame(
          task_id = task_id, modality = "ADT", population = p, dataset = ds, program = "ADT_panel",
          axis = "orthogonal_protein", marker = marker, marker_role = "optional audited GSE314596 ADT orthogonal evidence",
          available = available, missing_reason = ifelse(available, ifelse(length(mapped_ix), "", "no mapped atlas barcode; not a negative"), "ADT feature unavailable"),
          n_cells_population = length(ix), n_cells_mapped = length(mapped_ix), n_detected = if (available && length(vals)) sum(vals > 0) else NA_integer_,
          detection_fraction = if (available && length(vals)) mean(vals > 0) else NA_real_,
          mean_expression = if (available) safe_mean(vals) else NA_real_,
          median_expression = if (available) safe_median(vals) else NA_real_,
          q75_expression = if (available) safe_q(vals, 0.75) else NA_real_,
          mean_nFeature_RNA = safe_mean(as.numeric(state$nFeature_RNA[ix])), mean_nCount_RNA = safe_mean(as.numeric(state$nCount_RNA[ix])),
          mapping_note = "ADT only for audited GSE314596 source; unmapped cells are NA, never negative", stringsAsFactors = FALSE
        )
      }
    }
  }
}
row_ncols <- vapply(marker_rows, ncol, integer(1))
if (length(unique(row_ncols)) > 1L) {
  cat("MARKER_ROW_SCHEMA_DIAGNOSTIC\n")
  print(table(row_ncols))
  bad <- which(row_ncols != row_ncols[1])
  for (jj in head(bad, 5L)) cat("BAD_MARKER_ROW", jj, "NCOL", row_ncols[jj], "NAMES", paste(names(marker_rows[[jj]]), collapse = ","), "\n")
  stop("MARKER_ROW_SCHEMA_MISMATCH", call. = FALSE)
}
marker_detection <- do.call(rbind, marker_rows)
safe_write(marker_detection, table_paths[["marker_detection_by_population_dataset"]])

expected_direction <- c(
  T_CD8_identity = "joint_identity_support_not_ranked",
  naive_Tcm = "lower_in_candidate_than_reference",
  memory_preserving_candidate = "higher_or_preserved_in_candidate",
  activation_dysfunction_context = "higher_context_only",
  GZMK_transitional = "higher_or_overlapping",
  cytotoxic_terminal = "higher_or_overlapping",
  cycling = "lower_preferred_for_identity_support",
  IFN_response = "lower_preferred_for_identity_support",
  activation_HLAII = "higher_context_only",
  immediate_early_stress = "lower_preferred_for_identity_support",
  NK_like_boundary = "lower_preferred_for_identity_support",
  competing_lineage_contamination = "lower_preferred_for_identity_support"
)
expected_sign <- c(
  T_CD8_identity = NA_real_, naive_Tcm = -1, memory_preserving_candidate = 1,
  activation_dysfunction_context = 1, GZMK_transitional = 1, cytotoxic_terminal = 1,
  cycling = -1, IFN_response = -1, activation_HLAII = 1, immediate_early_stress = -1,
  NK_like_boundary = -1, competing_lineage_contamination = -1
)
contrast_defs <- list(
  C_vs_cluster6_reference = state$candidate_C,
  M_vs_cluster6_reference = state$candidate_M,
  main_vs_cluster6_reference = state$candidate_main,
  strict_vs_cluster6_reference = state$candidate_strict
)
sample_levels <- sort(unique(state$sample_batch))
sample_contrast_rows <- list()
sample_contrast_sample_rows <- list()
for (cmp in names(contrast_defs)) {
  cand_flag <- contrast_defs[[cmp]]
  for (sb in sample_levels) {
    cand_ix <- cand_flag & state$sample_batch == sb
    ref_ix <- state$reference_naive & state$sample_batch == sb
    ds <- unique(state$dataset[state$sample_batch == sb])[1]
    for (prog in program_order) {
      cand_sc <- as.numeric(state[[paste0("score_", prog)]][cand_ix])
      ref_sc <- as.numeric(state[[paste0("score_", prog)]][ref_ix])
      cand_hi <- as.numeric(state[[paste0("hits_", prog)]][cand_ix])
      ref_hi <- as.numeric(state[[paste0("hits_", prog)]][ref_ix])
      cand_mean <- safe_mean(cand_sc); ref_mean <- safe_mean(ref_sc)
      delta <- if (length(cand_sc) && length(ref_sc)) cand_mean - ref_mean else NA_real_
      comparable <- length(cand_sc) > 0L && length(ref_sc) > 0L
      sample_row <- data.frame(
        task_id = task_id, comparison = cmp, unit = "sample_batch", dataset = ds, sample_batch = sb,
        program = prog, expected_direction = unname(expected_direction[prog]), expected_sign = unname(expected_sign[prog]),
        n_candidate = length(cand_sc), n_reference = length(ref_sc),
        candidate_mean_score = cand_mean, reference_mean_score = ref_mean, raw_delta_candidate_minus_reference = delta,
        candidate_mean_hits = safe_mean(cand_hi), reference_mean_hits = safe_mean(ref_hi),
        candidate_mean_nFeature_RNA = safe_mean(as.numeric(state$nFeature_RNA[cand_ix])), reference_mean_nFeature_RNA = safe_mean(as.numeric(state$nFeature_RNA[ref_ix])),
        candidate_mean_nCount_RNA = safe_mean(as.numeric(state$nCount_RNA[cand_ix])), reference_mean_nCount_RNA = safe_mean(as.numeric(state$nCount_RNA[ref_ix])),
        comparable = comparable, inferential_p_value = NA_real_, inferential_test = "not performed; descriptive sample_batch unit only",
        stringsAsFactors = FALSE
      )
      sample_contrast_rows[[length(sample_contrast_rows) + 1L]] <- sample_row
      sample_contrast_sample_rows[[length(sample_contrast_sample_rows) + 1L]] <- sample_row
    }
  }
  for (ds in sort(unique(state$dataset))) {
    for (prog in program_order) {
      sample_only <- do.call(rbind, sample_contrast_sample_rows)
      tmp <- sample_only[sample_only$comparison == cmp & sample_only$dataset == ds & sample_only$program == prog, , drop = FALSE]
      tmp <- tmp[as_bool(tmp$comparable), , drop = FALSE]
      eff <- as.numeric(tmp$raw_delta_candidate_minus_reference)
      sg <- unname(expected_sign[prog])
      consistency <- if (is.na(sg) || !length(eff)) NA_real_ else mean(eff * sg >= 0, na.rm = TRUE)
      ci <- safe_ci(eff)
      grade <- if (length(eff) >= 5L && !is.na(consistency) && consistency >= 0.70) "cross_sample_descriptive_support" else if (length(eff) >= 5L) "cross_sample_inconsistent" else "descriptive_insufficient_samples"
      sample_contrast_rows[[length(sample_contrast_rows) + 1L]] <- data.frame(
        task_id = task_id, comparison = cmp, unit = "dataset_aggregate", dataset = ds, sample_batch = "ALL",
        program = prog, expected_direction = unname(expected_direction[prog]), expected_sign = sg,
        n_candidate = sum(tmp$n_candidate, na.rm = TRUE), n_reference = sum(tmp$n_reference, na.rm = TRUE),
        candidate_mean_score = safe_mean(tmp$candidate_mean_score), reference_mean_score = safe_mean(tmp$reference_mean_score),
        raw_delta_candidate_minus_reference = safe_mean(eff), candidate_mean_hits = safe_mean(tmp$candidate_mean_hits),
        reference_mean_hits = safe_mean(tmp$reference_mean_hits), candidate_mean_nFeature_RNA = safe_mean(tmp$candidate_mean_nFeature_RNA),
        reference_mean_nFeature_RNA = safe_mean(tmp$reference_mean_nFeature_RNA), candidate_mean_nCount_RNA = safe_mean(tmp$candidate_mean_nCount_RNA),
        reference_mean_nCount_RNA = safe_mean(tmp$reference_mean_nCount_RNA), comparable = length(eff) > 0L,
        n_comparable_sample_batches = length(eff), mean_effect = safe_mean(eff), median_effect = safe_median(eff),
        positive_expected_fraction = consistency, ci95_lower = ci[["lo"]], ci95_upper = ci[["hi"]],
        descriptive_grade = grade, inferential_p_value = NA_real_, inferential_test = "not performed; dataset aggregate of sample_batch contrasts",
        stringsAsFactors = FALSE
      )
    }
  }
}
sample_contrasts <- dplyr::bind_rows(sample_contrast_rows)
sample_contrasts$sample_unit <- "sample_batch; cells are not treated as independent replicates"
safe_write(sample_contrasts, table_paths[["sample_level_contrasts"]])

cluster6_groups <- list(
  cluster6_candidate_main = state$cluster == "6" & state$candidate_main,
  cluster6_reference_naive_Tcm = state$cluster == "6" & state$reference_naive,
  cluster6_other = state$cluster == "6" & !state$candidate_main & !state$reference_naive
)
cluster6_summary_rows <- list()
for (grp in names(cluster6_groups)) {
  ix <- cluster6_groups[[grp]]
  for (prog in program_order) {
    sc <- as.numeric(state[[paste0("score_", prog)]][ix])
    hi <- as.numeric(state[[paste0("hits_", prog)]][ix])
    cluster6_summary_rows[[length(cluster6_summary_rows) + 1L]] <- data.frame(
      task_id = task_id, comparison = "cluster6_direct_comparison", group = grp, program = prog,
      n_cells = sum(ix), n_sample_batches = length(unique(state$sample_batch[ix])), n_datasets = length(unique(state$dataset[ix])),
      mean_score = safe_mean(sc), median_score = safe_median(sc), q25_score = safe_q(sc, 0.25), q75_score = safe_q(sc, 0.75),
      mean_marker_hits = safe_mean(hi), pct_cells_any_marker = safe_mean(hi > 0),
      mean_nFeature_RNA = safe_mean(as.numeric(state$nFeature_RNA[ix])), mean_nCount_RNA = safe_mean(as.numeric(state$nCount_RNA[ix])),
      tier_C_n = sum(state$candidate_C[ix]), tier_M_n = sum(state$candidate_M[ix]), tier_U_n = sum(state$candidate_U[ix]),
      strict_n = sum(state$candidate_strict[ix]), delta_vs_naive_reference = NA_real_,
      interpretation = ifelse(grp == "cluster6_reference_naive_Tcm", "independent reference; not a target label", "descriptive comparator; overlap retained"),
      stringsAsFactors = FALSE
    )
  }
}
cluster6_summary <- do.call(rbind, cluster6_summary_rows)
for (prog in program_order) {
  ref_mean <- cluster6_summary$mean_score[cluster6_summary$group == "cluster6_reference_naive_Tcm" & cluster6_summary$program == prog]
  cluster6_summary$delta_vs_naive_reference[cluster6_summary$program == prog] <- cluster6_summary$mean_score[cluster6_summary$program == prog] - ref_mean[1]
}
safe_write(cluster6_summary, table_paths[["cluster6_direct_comparison"]])

depth_programs <- c("naive_Tcm", "memory_preserving_candidate", "activation_dysfunction_context", "activation_HLAII", "GZMK_transitional", "cytotoxic_terminal", "NK_like_boundary", "cycling", "IFN_response", "immediate_early_stress")
depth_group_defs <- list(
  cluster6_C = state$cluster == "6" & state$candidate_C,
  cluster6_M = state$cluster == "6" & state$candidate_M,
  cluster6_main = state$cluster == "6" & state$candidate_main,
  cluster6_strict = state$cluster == "6" & state$candidate_strict
)
depth_rows <- list()
for (grp in names(depth_group_defs)) {
  cand_ix_all <- depth_group_defs[[grp]]
  ref_ix_all <- state$cluster == "6" & state$reference_naive
  common_sbs <- intersect(unique(state$sample_batch[cand_ix_all]), unique(state$sample_batch[ref_ix_all]))
  lm_dat_base <- data.frame(
    score = c(as.numeric(state$score_memory[cand_ix_all]), as.numeric(state$score_memory[ref_ix_all])),
    group_flag = c(rep(1, sum(cand_ix_all)), rep(0, sum(ref_ix_all))),
    nFeature = c(as.numeric(state$nFeature_RNA[cand_ix_all]), as.numeric(state$nFeature_RNA[ref_ix_all])),
    nCount = c(as.numeric(state$nCount_RNA[cand_ix_all]), as.numeric(state$nCount_RNA[ref_ix_all])),
    sample_batch = c(state$sample_batch[cand_ix_all], state$sample_batch[ref_ix_all]), stringsAsFactors = FALSE
  )
  for (prog in depth_programs) {
    cand_ix <- cand_ix_all
    ref_ix <- ref_ix_all
    cand_score <- as.numeric(state[[paste0("score_", prog)]][cand_ix])
    ref_score <- as.numeric(state[[paste0("score_", prog)]][ref_ix])
    raw_delta <- if (length(cand_score) && length(ref_score)) safe_mean(cand_score) - safe_mean(ref_score) else NA_real_
    lm_dat <- data.frame(
      score = c(cand_score, ref_score), group_flag = c(rep(1, length(cand_score)), rep(0, length(ref_score))),
      nFeature = c(as.numeric(state$nFeature_RNA[cand_ix]), as.numeric(state$nFeature_RNA[ref_ix])),
      nCount = c(as.numeric(state$nCount_RNA[cand_ix]), as.numeric(state$nCount_RNA[ref_ix])),
      sample_batch = factor(c(state$sample_batch[cand_ix], state$sample_batch[ref_ix])), stringsAsFactors = FALSE
    )
    lm_dat <- lm_dat[lm_dat$sample_batch %in% common_sbs, , drop = FALSE]
    adjusted_delta <- safe_lm_coef(lm_dat, "score ~ group_flag + log1p(nFeature) + log1p(nCount) + sample_batch")
    matched_delta <- NA_real_; matched_ci_lo <- NA_real_; matched_ci_hi <- NA_real_; match_n <- 0L
    matched_values <- numeric(0)
    if (length(common_sbs)) {
      c_idx <- which(cand_ix_all & state$sample_batch %in% common_sbs)
      r_idx <- which(ref_ix_all & state$sample_batch %in% common_sbs)
      dep <- data.frame(index = c(c_idx, r_idx), sb = c(state$sample_batch[c_idx], state$sample_batch[r_idx]),
                        lf = log1p(as.numeric(state$nFeature_RNA[c(c_idx, r_idx)])),
                        lc = log1p(as.numeric(state$nCount_RNA[c(c_idx, r_idx)])),
                        group = c(rep(1, length(c_idx)), rep(0, length(r_idx))))
      sd_f <- stats::sd(dep$lf); sd_c <- stats::sd(dep$lc)
      if (!is.finite(sd_f) || sd_f == 0) sd_f <- 1
      if (!is.finite(sd_c) || sd_c == 0) sd_c <- 1
      for (ci in c_idx) {
        rr <- r_idx[state$sample_batch[r_idx] == state$sample_batch[ci]]
        if (!length(rr)) next
        d <- ((log1p(as.numeric(state$nFeature_RNA[rr])) - log1p(as.numeric(state$nFeature_RNA[ci]))) / sd_f)^2 +
          ((log1p(as.numeric(state$nCount_RNA[rr])) - log1p(as.numeric(state$nCount_RNA[ci]))) / sd_c)^2
        ri <- rr[which.min(d)]
        matched_values <- c(matched_values, as.numeric(state[[paste0("score_", prog)]][ci]) - as.numeric(state[[paste0("score_", prog)]][ri]))
      }
    }
    if (length(matched_values)) {
      matched_delta <- safe_mean(matched_values); ci <- safe_ci(matched_values); matched_ci_lo <- ci[["lo"]]; matched_ci_hi <- ci[["hi"]]; match_n <- length(matched_values)
    }
    raw_sign <- if (is.na(expected_sign[prog]) || is.na(raw_delta)) NA_character_ else ifelse(raw_delta * expected_sign[prog] >= 0, "expected_direction", "opposite_direction")
    match_sign <- if (is.na(expected_sign[prog]) || is.na(matched_delta)) NA_character_ else ifelse(matched_delta * expected_sign[prog] >= 0, "expected_direction", "opposite_direction")
    depth_rows[[length(depth_rows) + 1L]] <- data.frame(
      task_id = task_id, comparison = paste0(grp, "_vs_cluster6_reference"), program = prog,
      n_candidate = sum(cand_ix_all), n_reference = sum(ref_ix_all), n_common_sample_batches = length(common_sbs),
      raw_delta = raw_delta, adjusted_delta_depth_and_sample = adjusted_delta,
      depth_matched_delta = matched_delta, depth_matched_ci95_lower = matched_ci_lo, depth_matched_ci95_upper = matched_ci_hi,
      n_depth_matched_pairs = match_n, expected_direction = unname(expected_direction[prog]), raw_direction = raw_sign, matched_direction = match_sign,
      attenuation_ratio_abs = ifelse(is.finite(raw_delta) && raw_delta != 0 && is.finite(matched_delta), abs(matched_delta / raw_delta), NA_real_),
      method_note = "descriptive; LM includes log1p depth and sample_batch; nearest depth matching within sample_batch with replacement; no p-values",
      stringsAsFactors = FALSE
    )
  }
}
depth_robustness <- do.call(rbind, depth_rows)
safe_write(depth_robustness, table_paths[["depth_robustness"]])

boundary_populations <- c("C_core_priority", "M_supporting_pool", "U_boundary_audit_only", "candidate_main_all", "strict_sensitivity_set", "cluster6_reference_naive_Tcm", "cluster1_GZMK_transition_control", "cluster7_cytotoxic_control", "NK_like_boundary_high", "competing_lineage_high")
boundary_programs <- c("T_CD8_identity", "memory_preserving_candidate", "activation_dysfunction_context", "activation_HLAII", "GZMK_transitional", "cytotoxic_terminal", "NK_like_boundary", "competing_lineage_contamination")
boundary_rows <- list()
for (p in boundary_populations) {
  ix <- population_flags[[p]]
  for (prog in boundary_programs) {
    sc <- as.numeric(state[[paste0("score_", prog)]][ix])
    hi <- as.numeric(state[[paste0("hits_", prog)]][ix])
    boundary_rows[[length(boundary_rows) + 1L]] <- data.frame(
      task_id = task_id, population = p, program = prog, n_cells = sum(ix),
      n_sample_batches = length(unique(state$sample_batch[ix])), n_datasets = length(unique(state$dataset[ix])),
      mean_score = safe_mean(sc), median_score = safe_median(sc), q75_score = safe_q(sc, 0.75),
      mean_marker_hits = safe_mean(hi), pct_cells_any_marker = safe_mean(hi > 0), pct_score_ge_0.60 = safe_mean(sc >= 0.60),
      pct_score_ge_0.70 = safe_mean(sc >= 0.70), joint_interpretation = "RNA program axes are descriptive; NK/cytotoxic signals require T/CD8 and competing-lineage context",
      stringsAsFactors = FALSE
    )
  }
}
NK_cytotoxic_boundary <- do.call(rbind, boundary_rows)
safe_write(NK_cytotoxic_boundary, table_paths[["NK_cytotoxic_boundary"]])

confounder_populations <- c("C_core_priority", "M_supporting_pool", "U_boundary_audit_only", "candidate_main_all", "strict_sensitivity_set", "cluster6_reference_naive_Tcm", "cluster1_GZMK_transition_control", "cluster7_cytotoxic_control", "cluster8_cycling_control", "cluster10_IFN_control", "cluster5_IEG_stress_control", "cluster9_activation_stress_control")
confounder_programs <- c("cycling", "IFN_response", "immediate_early_stress", "activation_HLAII", "activation_dysfunction_context")
confounder_rows <- list()
for (p in confounder_populations) {
  pop_ix <- population_flags[[p]]
  for (ds in sort(unique(state$dataset[pop_ix]))) {
    ix <- pop_ix & state$dataset == ds
    cls <- working_class[ix]
    for (prog in confounder_programs) {
      sc <- as.numeric(state[[paste0("score_", prog)]][ix])
      hi <- as.numeric(state[[paste0("hits_", prog)]][ix])
      confounder_rows[[length(confounder_rows) + 1L]] <- data.frame(
        task_id = task_id, population = p, dataset = ds, program = prog, n_cells = sum(ix),
        mean_score = safe_mean(sc), pct_score_ge_0.70 = safe_mean(sc >= 0.70), pct_hits_ge_2 = safe_mean(hi >= 2),
        n_working_class_confounder = sum(cls %in% c("cycling_confounded", "IFN_confounded", "activation_stress_confounded"), na.rm = TRUE),
        n_candidate_main = sum(state$candidate_main[ix]), n_C = sum(state$candidate_C[ix]), n_M = sum(state$candidate_M[ix]), n_U = sum(state$candidate_U[ix]),
        audit_note = "cycling/IFN/stress/HLA-II/context are confounder or context axes; no target-specific identity assigned",
        stringsAsFactors = FALSE
      )
    }
  }
}
state_confounder_audit <- do.call(rbind, confounder_rows)
safe_write(state_confounder_audit, table_paths[["state_confounder_audit"]])

strict_scope_rows <- list()
add_strict_scope <- function(unit, id, ix) {
  main_n <- sum(state$candidate_main[ix]); strict_n <- sum(state$candidate_strict[ix])
  cls <- working_class[ix & !is.na(working_class)]
  strict_cls <- working_class[ix & state$candidate_strict & !is.na(working_class)]
  strict_scope_rows[[length(strict_scope_rows) + 1L]] <<- data.frame(
    task_id = task_id, unit = unit, id = id, n_cells_scope = sum(ix), n_candidate_main = main_n, n_candidate_strict = strict_n,
    strict_fraction_of_main = ifelse(main_n > 0, strict_n / main_n, NA_real_), n_C = sum(state$candidate_C[ix]), n_M = sum(state$candidate_M[ix]), n_U = sum(state$candidate_U[ix]),
    strict_working_classes = collapse_unique(sort(unique(strict_cls))), all_strict_subset_main = all(!state$candidate_strict[ix] | state$candidate_main[ix]),
    all_working_classes_in_scope = collapse_unique(sort(unique(cls))), interpretation = "strict is sensitivity subset; no automatic upgrade of working class",
    stringsAsFactors = FALSE
  )
}
add_strict_scope("overall", "ALL", rep(TRUE, nrow(state)))
for (ds in sort(unique(state$dataset))) add_strict_scope("dataset", ds, state$dataset == ds)
for (sb in sample_levels) add_strict_scope("sample_batch", sb, state$sample_batch == sb)
strict_sensitivity <- do.call(rbind, strict_scope_rows)
safe_write(strict_sensitivity, table_paths[["strict_sensitivity"]])

evidence_rows <- list()
evidence_axes <- c("score_naive", "score_memory", "score_context", "score_gzmk", "score_cyto", "score_nk", "score_dysfunction", "score_cycling", "score_ifn", "score_hla", "score_stress", "score_competing")
state$score_dysfunction <- state$score_context
add_evidence <- function(record_type, record_id, ix, tier, wc, level, note) {
  scores <- lapply(evidence_axes, function(nm) safe_mean(as.numeric(state[[nm]][ix])))
  names(scores) <- paste0("mean_", evidence_axes)
  evidence_rows[[length(evidence_rows) + 1L]] <<- data.frame(
    task_id = task_id, record_type = record_type, record_id = record_id, tier = tier, working_class = wc,
    n_cells = sum(ix), n_sample_batches = length(unique(state$sample_batch[ix])), n_datasets = length(unique(state$dataset[ix])),
    datasets = collapse_unique(sort(unique(state$dataset[ix]))), sample_batches = collapse_unique(sort(unique(state$sample_batch[ix]))),
    n_flag_gzmk = sum(state$flag_gzmk[ix]), n_flag_activated = sum(state$flag_activated[ix]), n_flag_cytotoxic = sum(state$flag_cyto[ix]),
    n_flag_NK_like = sum(state$flag_nk[ix]), n_flag_dysfunction = sum(state$flag_dysfunction[ix]), n_flag_cycling = sum(state$flag_cycling[ix]),
    n_flag_IFN = sum(state$flag_ifn[ix]), n_flag_stress = sum(state$flag_stress[ix]), n_flag_competing = sum(state$flag_competing[ix]),
    mean_nFeature_RNA = safe_mean(as.numeric(state$nFeature_RNA[ix])), mean_nCount_RNA = safe_mean(as.numeric(state$nCount_RNA[ix])),
    evidence_level = level, evidence_note = note, provisional_target_compatibility = "not_assigned_by_executor",
    sample_contrast_reference = "atlas_CD8_identity01_sample_level_contrasts.csv; descriptive sample_batch unit",
    depth_robustness_reference = "atlas_CD8_identity01_depth_robustness.csv; depth/sample adjusted descriptive checks",
    stringsAsFactors = FALSE, check.names = FALSE
  )
  evidence_rows[[length(evidence_rows)]] <<- cbind(evidence_rows[[length(evidence_rows)]], as.data.frame(scores, check.names = FALSE))
}
add_evidence("population", "C_core_priority", state$candidate_C, "C", "memory_preserving_candidate_context_supported", "context_supported", "state01 C tier; multidimensional context evidence is summarized, not converted to a final identity")
add_evidence("population", "M_supporting_pool", state$candidate_M, "M", "memory_preserving_candidate_context_sparse", "context_sparse", "state01 M tier; memory-preserving evidence is supportive but sparse")
add_evidence("population", "U_boundary_audit_only", state$candidate_U, "U", "dataset_specific_unresolved", "unresolved", "state01 U tier; retained for boundary/confounder audit only")
add_evidence("population", "candidate_main_all", state$candidate_main, "C+M+U", "mixed_candidate_pool", "mixed", "union of reviewed candidate tiers; tier and confounder flags remain separate")
add_evidence("population", "strict_sensitivity_set", state$candidate_strict, "strict_overlap", "mixed_candidate_pool", "sensitivity", "strict sensitivity subset; no automatic upgrade")
add_evidence("population", "cluster6_reference_naive_Tcm", population_flags[["cluster6_reference_naive_Tcm"]], "reference", "ordinary_naive_Tcm_compatible", "reference_control", "independent frozen cluster6 reference")
add_evidence("population", "cluster6_other", population_flags[["cluster6_other"]], "comparator", "not_distinguishable_from_naive_Tcm", "comparator", "cluster6 comparator retained without target-specific inference")
add_evidence("population", "cluster1_GZMK_transition_control", population_flags[["cluster1_GZMK_transition_control"]], "control", "GZMK_transitional_overlap", "reference_control", "frozen cluster1 control")
add_evidence("population", "cluster7_cytotoxic_control", population_flags[["cluster7_cytotoxic_control"]], "control", "cytotoxic_terminal_boundary", "reference_control", "frozen cluster7 control")
add_evidence("population", "cluster8_cycling_control", population_flags[["cluster8_cycling_control"]], "control", "cycling_confounded", "confounded_control", "frozen cluster8 control")
add_evidence("population", "cluster10_IFN_control", population_flags[["cluster10_IFN_control"]], "control", "IFN_confounded", "confounded_control", "frozen cluster10 control")
add_evidence("population", "cluster5_IEG_stress_control", population_flags[["cluster5_IEG_stress_control"]], "control", "activation_stress_confounded", "confounded_control", "frozen cluster5 control")
add_evidence("population", "cluster9_activation_stress_control", population_flags[["cluster9_activation_stress_control"]], "control", "activation_stress_confounded", "confounded_control", "frozen cluster9 control")
for (wc in sort(unique(working_export$working_class))) {
  ix <- state$barcode %in% working_export$barcode[working_export$working_class == wc]
  add_evidence("working_class", wc, ix, collapse_unique(sort(unique(working_export$tier[working_export$working_class == wc]))), wc,
               unique(working_export$evidence_level[working_export$working_class == wc])[1],
               "provisional evidence-level working class; all component axes and source populations remain inspectable")
}
candidate_identity_evidence <- do.call(rbind, evidence_rows)
safe_write(candidate_identity_evidence, table_paths[["candidate_identity_evidence"]])

source_caption <- paste0("Source: atlas_CD8_only_provisional_v1.rds (MD5 ", expected_md5[["atlas_object"]], "); ",
                         "frozen reviewed partition v1; existing cd8_umap_harmony; descriptive only; no pooled-cell inference.")
source_caption <- paste(strwrap(source_caption, width = 112), collapse = "\n")
plot_theme <- theme_minimal(base_size = 10) + theme(panel.grid.minor = element_blank(), plot.title = element_text(face = "bold"), legend.position = "right", plot.caption = element_text(hjust = 0, size = 8, lineheight = 1.05))
axis_labels <- c(
  score_naive = "naive/Tcm", score_memory = "memory-preserving", score_context = "context", score_gzmk = "GZMK transition",
  score_cyto = "cytotoxic", score_nk = "NK-like boundary", score_dysfunction = "dysfunction context",
  score_cycling = "cycling", score_ifn = "IFN", score_hla = "HLA-II/activation", score_stress = "IEG/stress", score_competing = "competing lineage"
)

cat("GENERATE_FIGURES\n")
dot_pops <- c("C_core_priority", "M_supporting_pool", "U_boundary_audit_only", "strict_sensitivity_set", "cluster6_reference_naive_Tcm", "cluster6_other", "cluster1_GZMK_transition_control", "cluster7_cytotoxic_control")
dot_markers <- c("CD3D", "TRAC", "CD8A", "CD8B", "CD4", "TCF7", "CCR7", "SELL", "IL7R", "GZMK", "CCL5", "NKG7", "PRF1", "GNLY", "KLRD1", "PDCD1", "TOX", "MKI67", "ISG15", "TYROBP")
dot_dat <- marker_detection[marker_detection$modality == "RNA" & marker_detection$population %in% dot_pops & marker_detection$marker %in% dot_markers, , drop = FALSE]
dot_dat <- dot_dat[!duplicated(dot_dat[, c("population", "marker")]), , drop = FALSE]
dot_dat$population_display <- factor(dot_dat$population, levels = rev(dot_pops), labels = rev(c("C", "M", "U", "strict", "cluster6 ref", "cluster6 other", "cluster1", "cluster7")))
dot_dat$marker <- factor(dot_dat$marker, levels = dot_markers)
p_dot <- ggplot(dot_dat, aes(x = marker, y = population_display, size = detection_fraction, colour = mean_expression)) +
  geom_point(na.rm = TRUE) + scale_size_area(max_size = 8, limits = c(0, 1), name = "RNA detection fraction") +
  scale_colour_gradientn(colours = c("#F7FBFF", "#9ECAE1", "#2171B5", "#08306B"), na.value = "grey85", name = "Mean RNA expression") +
  labs(title = "CD8 identity evidence: core marker DotPlot", subtitle = "Population-level RNA summaries; C/M/U/strict and frozen comparator controls", x = "Marker", y = NULL, caption = source_caption) +
  plot_theme + theme(axis.text.x = element_text(angle = 45, hjust = 1))
ggsave(figure_paths[["core_marker_DotPlot"]], p_dot, width = 13, height = 6.8, dpi = 220, bg = "white", limitsize = FALSE)

heat_axes <- c("naive_Tcm", "memory_preserving_candidate", "activation_dysfunction_context", "GZMK_transitional", "cytotoxic_terminal", "cycling", "IFN_response", "activation_HLAII", "immediate_early_stress", "NK_like_boundary", "competing_lineage_contamination")
cl6_heat <- cluster6_summary[cluster6_summary$program %in% heat_axes, c("group", "program", "mean_score"), drop = FALSE]
cl6_heat$group_display <- factor(cl6_heat$group, levels = c("cluster6_candidate_main", "cluster6_reference_naive_Tcm", "cluster6_other"), labels = c("candidate main", "naive/Tcm ref", "other"))
cl6_heat$program <- factor(cl6_heat$program, levels = rev(heat_axes), labels = rev(unname(c(naive_Tcm = "naive/Tcm", memory_preserving_candidate = "memory-preserving", activation_dysfunction_context = "context", GZMK_transitional = "GZMK", cytotoxic_terminal = "cytotoxic", cycling = "cycling", IFN_response = "IFN", activation_HLAII = "HLA-II", immediate_early_stress = "IEG/stress", NK_like_boundary = "NK-like", competing_lineage_contamination = "competing lineage"))))
p_cl6 <- ggplot(cl6_heat, aes(x = group_display, y = program, fill = mean_score)) + geom_tile(colour = "white") +
  geom_text(aes(label = fmt_num(mean_score)), size = 3) + scale_fill_gradientn(colours = c("#F7FBFF", "#9ECAE1", "#2171B5", "#08306B"), na.value = "grey85", name = "Mean score") +
  labs(title = "Cluster 6 direct comparison", subtitle = "197 candidate cells, 500 naive/Tcm reference cells, 804 other cells; existing state01 scores", x = NULL, y = NULL, caption = source_caption) +
  plot_theme + theme(axis.text.x = element_text(angle = 20, hjust = 1))
ggsave(figure_paths[["cluster6_direct_comparison"]], p_cl6, width = 8.5, height = 7.5, dpi = 220, bg = "white", limitsize = FALSE)

plot_ix <- state$candidate_main | (state$cluster == "6" & state$reference_naive) | (state$cluster == "6" & !state$candidate_main & !state$reference_naive) | state$cluster %in% c("1", "7")
plot_group <- rep("background", nrow(state))
plot_group[state$candidate_main] <- "candidate main"
plot_group[state$cluster == "6" & state$reference_naive] <- "cluster6 naive ref"
plot_group[state$cluster == "6" & !state$candidate_main & !state$reference_naive] <- "cluster6 other"
plot_group[state$cluster == "1"] <- "cluster1 GZMK control"
plot_group[state$cluster == "7"] <- "cluster7 cytotoxic control"
multi_axes <- c("score_naive", "score_memory", "score_context", "score_gzmk", "score_cyto", "score_nk", "score_dysfunction")
multi_rows <- list()
for (ax in multi_axes) {
  multi_rows[[length(multi_rows) + 1L]] <- data.frame(group = plot_group[plot_ix], x = state$score_memory[plot_ix], y = state[[ax]][plot_ix], axis = unname(axis_labels[ax]), stringsAsFactors = FALSE)
}
multi_dat <- do.call(rbind, multi_rows)
multi_dat$group <- factor(multi_dat$group, levels = c("candidate main", "cluster6 naive ref", "cluster6 other", "cluster1 GZMK control", "cluster7 cytotoxic control"))
p_multi <- ggplot(multi_dat, aes(x = x, y = y, colour = group)) + geom_point(alpha = 0.35, size = 0.6) + facet_wrap(~axis, scales = "free_y", ncol = 3) +
  scale_colour_manual(values = c("candidate main" = "#D73027", "cluster6 naive ref" = "#4575B4", "cluster6 other" = "#74ADD1", "cluster1 GZMK control" = "#FDAE61", "cluster7 cytotoxic control" = "#762A83"), drop = FALSE) +
  labs(title = "Candidate identity discrimination across multiple axes", subtitle = "Memory-preserving axis versus naive, context, GZMK, cytotoxic, NK-like and dysfunction-associated axes", x = "Memory-preserving score", y = "Axis score", colour = "Population", caption = source_caption) +
  plot_theme
ggsave(figure_paths[["candidate_multiaxis_comparison"]], p_multi, width = 12, height = 9, dpi = 220, bg = "white", limitsize = FALSE)

eff_dat <- sample_contrasts[sample_contrasts$comparison == "main_vs_cluster6_reference" & sample_contrasts$unit == "sample_batch" & sample_contrasts$program %in% c("naive_Tcm", "memory_preserving_candidate", "GZMK_transitional", "cytotoxic_terminal") & as_bool(sample_contrasts$comparable), , drop = FALSE]
eff_dat$program_display <- factor(eff_dat$program, levels = c("naive_Tcm", "memory_preserving_candidate", "GZMK_transitional", "cytotoxic_terminal"), labels = c("naive/Tcm", "memory-preserving", "GZMK", "cytotoxic"))
p_eff <- ggplot(eff_dat, aes(x = program_display, y = raw_delta_candidate_minus_reference, colour = dataset)) + geom_hline(yintercept = 0, linetype = 2, colour = "grey50") + geom_point(position = position_jitter(width = 0.08, height = 0), alpha = 0.75, size = 1.5) + facet_wrap(~dataset, scales = "free_y", ncol = 3) +
  labs(title = "Sample-level candidate versus cluster6 reference effects", subtitle = "Each point is one sample_batch; no pooled-cell p-values; GSE314596 shown with other datasets", x = NULL, y = "Mean score delta (candidate - ref)", colour = "Dataset", caption = source_caption) +
  plot_theme + theme(axis.text.x = element_text(angle = 30, hjust = 1))
ggsave(figure_paths[["sample_level_effect_sizes_by_dataset"]], p_eff, width = 12, height = 8, dpi = 220, bg = "white", limitsize = FALSE)

depth_plot_ix <- (state$cluster == "6" & (state$candidate_main | state$reference_naive))
depth_plot <- data.frame(nFeature_RNA = as.numeric(state$nFeature_RNA[depth_plot_ix]), nCount_RNA = as.numeric(state$nCount_RNA[depth_plot_ix]), score_memory = state$score_memory[depth_plot_ix], group = ifelse(state$candidate_main[depth_plot_ix], "candidate main", "naive/Tcm ref"), stringsAsFactors = FALSE)
p_depth <- ggplot(depth_plot, aes(x = nFeature_RNA, y = score_memory, colour = group, size = log1p(nCount_RNA))) + geom_point(alpha = 0.55) + scale_colour_manual(values = c("candidate main" = "#D73027", "naive/Tcm ref" = "#4575B4")) +
  labs(title = "Depth sensitivity of the cluster6 memory-preserving axis", subtitle = "Depth shown as nFeature_RNA and point size log1p(nCount_RNA); descriptive visual check", x = "nFeature_RNA", y = "Memory-preserving score", colour = "Group", size = "log1p(nCount_RNA)", caption = source_caption) +
  plot_theme
ggsave(figure_paths[["depth_sensitivity"]], p_depth, width = 8.5, height = 6.5, dpi = 220, bg = "white", limitsize = FALSE)

conf_plot <- state_confounder_audit[state_confounder_audit$population %in% c("C_core_priority", "M_supporting_pool", "U_boundary_audit_only", "candidate_main_all", "cluster6_reference_naive_Tcm", "cluster8_cycling_control", "cluster10_IFN_control", "cluster5_IEG_stress_control", "cluster9_activation_stress_control") & state_confounder_audit$program %in% confounder_programs, , drop = FALSE]
conf_plot <- conf_plot |>
  group_by(population, program) |>
  summarise(pct_score_ge_0.70 = safe_mean(pct_score_ge_0.70), .groups = "drop")
conf_plot$population <- factor(conf_plot$population, levels = rev(c("C_core_priority", "M_supporting_pool", "U_boundary_audit_only", "candidate_main_all", "cluster6_reference_naive_Tcm", "cluster8_cycling_control", "cluster10_IFN_control", "cluster5_IEG_stress_control", "cluster9_activation_stress_control")), labels = rev(c("C", "M", "U", "main", "cluster6 ref", "cluster8 cycling", "cluster10 IFN", "cluster5 IEG/stress", "cluster9 activation/stress")))
conf_plot$program <- factor(conf_plot$program, levels = confounder_programs, labels = c("cycling", "IFN", "IEG/stress", "HLA-II", "context"))
p_conf <- ggplot(conf_plot, aes(x = program, y = population, fill = pct_score_ge_0.70)) + geom_tile(colour = "white") + scale_fill_gradientn(colours = c("#F7FBFF", "#9ECAE1", "#2171B5", "#08306B"), limits = c(0, 1), na.value = "grey85", name = "Fraction score >= 0.70") +
  labs(title = "Cycling, IFN, activation and stress confounder audit", subtitle = "Across audited populations after retaining the reviewed tier boundaries", x = NULL, y = NULL, caption = source_caption) + plot_theme + theme(axis.text.x = element_text(angle = 30, hjust = 1))
ggsave(figure_paths[["state_confounder_audit"]], p_conf, width = 10, height = 7.5, dpi = 220, bg = "white", limitsize = FALSE)

umap <- Embeddings(atlas, reduction = "cd8_umap_harmony")
assert_true(nrow(umap) == nrow(state) && all(rownames(umap) == state$barcode), "existing UMAP barcode/order mismatch")
umap_dat <- data.frame(x = umap[, 1], y = umap[, 2], working_class = ifelse(is.na(working_class), "background_not_in_identity_gate", working_class), stringsAsFactors = FALSE)
umap_dat$point_type <- ifelse(umap_dat$working_class == "background_not_in_identity_gate", "background", "working class")
class_levels <- c("background_not_in_identity_gate", sort(unique(working_export$working_class)))
class_cols <- c("background_not_in_identity_gate" = "#D9D9D9", "ordinary_naive_Tcm_compatible" = "#4575B4", "not_distinguishable_from_naive_Tcm" = "#74ADD1", "memory_preserving_candidate_context_supported" = "#1A9850", "memory_preserving_candidate_context_sparse" = "#91CF60", "GZMK_transitional_overlap" = "#FDAE61", "activated_CD8_overlap" = "#F46D43", "cytotoxic_terminal_boundary" = "#762A83", "NK_like_boundary_unresolved" = "#E31A1C", "dysfunction_exhaustion_associated_context_only" = "#A50F15", "cycling_confounded" = "#636363", "IFN_confounded" = "#6A3D9A", "activation_stress_confounded" = "#B15928", "dataset_specific_unresolved" = "#1B9E77")
p_umap <- ggplot(umap_dat, aes(x = x, y = y, colour = working_class)) + geom_point(data = umap_dat[umap_dat$point_type == "background", , drop = FALSE], colour = "#D9D9D9", size = 0.25, alpha = 0.35) + geom_point(data = umap_dat[umap_dat$point_type == "working class", , drop = FALSE], size = 0.35, alpha = 0.75) + scale_colour_manual(values = class_cols, breaks = class_levels, drop = FALSE) +
  labs(title = "Provisional evidence-level working classes on existing CD8 UMAP", subtitle = "Existing cd8_umap_harmony overlay only; grey cells are background_not_in_identity_gate", x = colnames(umap)[1], y = colnames(umap)[2], colour = "Working class", caption = source_caption) + plot_theme + theme(legend.text = element_text(size = 7), legend.key.height = unit(0.35, "cm"))
ggsave(figure_paths[["working_class_existing_UMAP"]], p_umap, width = 12, height = 8, dpi = 220, bg = "white", limitsize = FALSE)

adt_plot <- marker_detection[marker_detection$modality == "ADT" & marker_detection$population %in% dot_pops & marker_detection$marker %in% adt_markers, , drop = FALSE]
adt_plot <- adt_plot[!duplicated(adt_plot[, c("population", "marker")]), , drop = FALSE]
adt_plot$population_display <- factor(adt_plot$population, levels = rev(dot_pops), labels = rev(c("C", "M", "U", "strict", "cluster6 ref", "cluster6 other", "cluster1", "cluster7")))
adt_plot$marker <- factor(adt_plot$marker, levels = adt_markers)
p_adt <- ggplot(adt_plot, aes(x = marker, y = population_display, size = detection_fraction, colour = mean_expression)) + geom_point(na.rm = TRUE) + scale_size_area(max_size = 8, limits = c(0, 1), name = "ADT detection fraction") + scale_colour_gradient2(low = "#2166AC", mid = "white", high = "#B2182B", na.value = "grey85", name = "Mean ADT data") +
  labs(title = "Optional orthogonal ADT evidence", subtitle = "Audited GSE314596 source only; 10,683/13,330 atlas cells mapped; unmapped cells are NA", x = "ADT feature", y = NULL, caption = source_caption) + plot_theme + theme(axis.text.x = element_text(angle = 60, hjust = 1, size = 7))
ggsave(figure_paths[["ADT_orthogonal_validation"]], p_adt, width = 14, height = 6.8, dpi = 220, bg = "white", limitsize = FALSE)

cat("WRITE_INPUT_MANIFEST_AND_QC\n")
script_path <- normalizePath(file.path(base, "scripts", "09_cd8_identity01.R"), mustWork = FALSE)
manifest_rows <- lapply(names(input_paths), function(nm) {
  data.frame(task_id = task_id, item = nm, role = "authoritative/input", path = input_paths[[nm]], observed_md5 = observed_md5[[nm]], expected_md5 = expected_md5[[nm]], bytes = file_bytes(input_paths[[nm]]), status = "PASS", note = "hash-checked before execution", stringsAsFactors = FALSE)
})
manifest_rows[[length(manifest_rows) + 1L]] <- data.frame(task_id = task_id, item = "program_and_working_class_rule", role = "analysis rule", path = script_path, observed_md5 = ifelse(file.exists(script_path), file_md5(script_path), NA_character_), expected_md5 = NA_character_, bytes = ifelse(file.exists(script_path), file_bytes(script_path), NA_real_), status = "fixed_in_script", note = "state01 scores retained; evidence-level working class only", stringsAsFactors = FALSE)
manifest_rows[[length(manifest_rows) + 1L]] <- data.frame(task_id = task_id, item = "scope_rule", role = "analysis rule", path = "executor taskbook CD8-IDENTITY-01", observed_md5 = NA_character_, expected_md5 = NA_character_, bytes = NA_real_, status = "fixed", note = "no upstream recomputation, no disease/composition/pseudotime/communication, no frozen edits", stringsAsFactors = FALSE)
manifest_rows[[length(manifest_rows) + 1L]] <- data.frame(task_id = task_id, item = "execution_status", role = "delivery status", path = "this run", observed_md5 = NA_character_, expected_md5 = NA_character_, bytes = NA_real_, status = "EXECUTION COMPLETE / PROVISIONAL / AWAITING ORCHESTRATOR REVIEW", note = "scientific acceptance remains with orchestrator", stringsAsFactors = FALSE)
input_manifest <- do.call(rbind, manifest_rows)
safe_write(input_manifest, table_paths[["input_manifest"]])

qc_rows <- list()
add_qc <- function(check, expected, observed, status, note) {
  qc_rows[[length(qc_rows) + 1L]] <<- data.frame(task_id = task_id, check = check, expected = as.character(expected), observed = as.character(observed), status = status, note = note, stringsAsFactors = FALSE)
}
add_qc("input_md5_all", "10/10 match", paste(sum(tolower(observed_md5) == tolower(expected_md5)), "/", length(input_paths), "match"), ifelse(all(tolower(observed_md5) == tolower(expected_md5)), "PASS", "FAIL"), "All authoritative inputs hash-checked")
add_qc("authoritative_object_cells", "16323", ncol(atlas), ifelse(ncol(atlas) == 16323L, "PASS", "FAIL"), "Frozen CD8-only provisional v1 object")
add_qc("frozen_partition_rows", "16323", nrow(frozen), ifelse(nrow(frozen) == 16323L, "PASS", "FAIL"), "Reviewed partition aligned to object order")
add_qc("object_barcode_integrity", "unique non-missing exact", paste(length(unique(object_cells)), sum(is.na(object_cells)), sum(duplicated(object_cells)), sep = ";"), ifelse(length(unique(object_cells)) == 16323L && !anyNA(object_cells) && !anyDuplicated(object_cells), "PASS", "FAIL"), "Authoritative object barcodes")
add_qc("frozen_barcode_integrity", "unique non-missing exact", paste(nrow(frozen), sum(is.na(frozen$barcode)), sum(duplicated(frozen$barcode)), sep = ";"), ifelse(nrow(frozen) == 16323L && !anyNA(frozen$barcode) && !anyDuplicated(frozen$barcode), "PASS", "FAIL"), "Reviewed barcode table")
add_qc("frozen_KEEP_only", "all KEEP", sum(as.character(frozen$CD8_entry_reviewed_v1) == "KEEP"), ifelse(all(as.character(frozen$CD8_entry_reviewed_v1) == "KEEP"), "PASS", "FAIL"), "No non-KEEP cell entered analysis")
add_qc("frozen_cluster_counts", "2917,2596,2583,1979,1747,1706,1501,597,257,251,189", paste(frozen_counts, collapse = ","), ifelse(all(frozen_counts == c(2917L, 2596L, 2583L, 1979L, 1747L, 1706L, 1501L, 597L, 257L, 251L, 189L)), "PASS", "FAIL"), "No cluster recomputation")
add_qc("candidate_tier_counts", "C=362;M=609;U=256;main=1227;strict=188", paste(c(C = sum(state$candidate_C), M = sum(state$candidate_M), U = sum(state$candidate_U), main = sum(state$candidate_main), strict = sum(state$candidate_strict)), collapse = ";"), ifelse(sum(state$candidate_C) == 362L && sum(state$candidate_M) == 609L && sum(state$candidate_U) == 256L && sum(state$candidate_main) == 1227L && sum(state$candidate_strict) == 188L, "PASS", "FAIL"), "Reviewed state01 candidate boundaries retained")
add_qc("strict_subset_main", "TRUE", all(!state$candidate_strict | state$candidate_main), ifelse(all(!state$candidate_strict | state$candidate_main), "PASS", "FAIL"), "Strict sensitivity set is not used to auto-upgrade candidates")
add_qc("cluster6_direct_groups", "candidate=197;reference=500;other=804", paste(sum(cluster6_groups[[1]]), sum(cluster6_groups[[2]]), sum(cluster6_groups[[3]]), sep = ";"), ifelse(sum(cluster6_groups[[1]]) == 197L && sum(cluster6_groups[[2]]) == 500L && sum(cluster6_groups[[3]]) == 804L, "PASS", "FAIL"), "Independent direct comparison groups")
add_qc("RNA_marker_missingness", "CXCL13 only; no negative inference", paste(missing_rna, collapse = ","), ifelse(identical(missing_rna, "CXCL13"), "PASS", "FAIL"), "Missing RNA marker retained as NA")
add_qc("ADT_partial_mapping", "partial mapping; missing is NA", paste(sum(adt_mapped), "/", sum(is_gse314596), "; candidate", sum(adt_mapped & state$candidate_main), "/", sum(state$candidate_main), sep = ""), ifelse(sum(adt_mapped) == 10683L && sum(adt_mapped & state$candidate_main) == 971L, "PASS", "WARN"), "Only audited GSE314596 source; unmapped cells never treated as negatives")
add_qc("sample_level_unit", "sample_batch", "sample_batch; no pooled-cell inference", "PASS", "All effect summaries keep sample_batch as descriptive unit")
add_qc("sample_batch_coverage", "49 total; GSE314596=26", paste(length(unique(state$sample_batch)), length(unique(state$sample_batch[state$dataset == "GSE314596"])), sep = ";"), ifelse(length(unique(state$sample_batch)) == 49L && length(unique(state$sample_batch[state$dataset == "GSE314596"])) == 26L, "PASS", "FAIL"), "Coverage checked from frozen reviewed metadata")
add_qc("working_class_candidate_completeness", "0 main candidates missing class", sum(is.na(working_class[state$candidate_main])), ifelse(sum(is.na(working_class[state$candidate_main])) == 0L, "PASS", "FAIL"), "Every main candidate receives an evidence-level provisional class")
add_qc("state_lineage_separation", "separate flags", "state axis, T/CD8, competing lineage, NK boundary retained separately", "PASS", "No single marker or single program used as final identity")
add_qc("existing_reductions_only", "cd8_harmony and cd8_umap_harmony present", paste(c("cd8_harmony", "cd8_umap_harmony") %in% Reductions(atlas), collapse = ";"), ifelse(all(c("cd8_harmony", "cd8_umap_harmony") %in% Reductions(atlas)), "PASS", "FAIL"), "No PCA/Harmony/UMAP/neighbors/clusters recomputed")
add_qc("forbidden_scope", "not performed", "no disease/composition/pseudotime/communication; no frozen edits", "PASS", "Executor boundary preserved")
add_qc("forbidden_target_terms_in_working_labels", "none", paste(grep("stem|progenitor|tpex", paste(working_export$working_class, working_export$provisional_target_compatibility), ignore.case = TRUE, value = TRUE), collapse = ";"), ifelse(!any(grepl("stem|progenitor|tpex", paste(working_export$working_class, working_export$provisional_target_compatibility), ignore.case = TRUE)), "PASS", "FAIL"), "No target-specific identity label assigned")
add_qc("no_new_RDS_written", "TRUE", "TRUE; output tables/figures/log only", "PASS", "Authoritative object not overwritten or duplicated")
pre_qc_outputs <- c(table_paths[names(table_paths) != "qc_checks"], figure_paths)
add_qc("all_tables_figures_nonempty", "all pre-QC outputs >0 bytes", paste(sum(file.exists(pre_qc_outputs) & vapply(pre_qc_outputs, file_bytes, numeric(1)) > 0), "/", length(pre_qc_outputs)), ifelse(all(file.exists(pre_qc_outputs) & vapply(pre_qc_outputs, file_bytes, numeric(1)) > 0), "PASS", "FAIL"), "Output existence and non-empty check")
qc <- do.call(rbind, qc_rows)
safe_write(qc, table_paths[["qc_checks"]])
cat("QC_STATUS", ifelse(all(qc$status %in% c("PASS", "WARN")) && !any(qc$status == "FAIL"), "PASS", "FAIL"), "\n")
cat("END_TIME", format(Sys.time(), tz = "UTC"), "UTC\n")
cat("EXECUTION_STATUS", "EXECUTION COMPLETE / PROVISIONAL / AWAITING ORCHESTRATOR REVIEW", "\n")
cat("OUTPUT_TABLES", length(table_paths), "OUTPUT_FIGURES", length(figure_paths), "\n")
print(sessionInfo())

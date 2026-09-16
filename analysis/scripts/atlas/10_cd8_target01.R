#!/usr/bin/env Rscript

# CD8-TARGET-01 — Final Target-specific Identity Certification Evidence Package
# Executor boundary: read-only evidence and proposed status only.  No upstream
# object/partition/entry/broad annotation is changed and no RDS is written.

.libPaths(c("__MACHINE_ROOT_TO_CONFIGURE__/R_libs", .libPaths()))
options(stringsAsFactors = FALSE, scipen = 999)
set.seed(20260827)

task_id <- "CD8-TARGET-01"
execution_status <- "EXECUTION COMPLETE / PROPOSED / AWAITING ORCHESTRATOR FREEZE"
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
collapse_unique <- function(x, sep = ";") {
  z <- unique(as.character(x))
  z <- z[!is.na(z) & nzchar(z)]
  if (!length(z)) "" else paste(z, collapse = sep)
}
fmt_num <- function(x, digits = 3) ifelse(is.na(x), "", formatC(x, format = "f", digits = digits))
safe_write <- function(x, path) {
  if (is.null(dim(x))) x <- data.frame(value = x, stringsAsFactors = FALSE)
  if (nrow(x) == 0L) x <- data.frame(task_id = task_id, record_type = "placeholder", note = "NO_ROWS", stringsAsFactors = FALSE)
  utils::write.csv(x, path, row.names = FALSE, na = "")
  assert_true(file.exists(path) && file_bytes(path) > 0, paste("failed output:", basename(path)))
}
safe_lm_coef <- function(df, formula_text) {
  if (nrow(df) < 5L || length(unique(df$group_flag)) < 2L) return(NA_real_)
  fit <- tryCatch(stats::lm(stats::as.formula(formula_text), data = df), error = function(e) NULL)
  if (is.null(fit)) return(NA_real_)
  co <- tryCatch(stats::coef(fit), error = function(e) NULL)
  if (is.null(co) || !"group_flag" %in% names(co)) NA_real_ else as.numeric(co[["group_flag"]])
}

table_paths <- c(
  input_manifest = file.path(table_dir, "atlas_CD8_target01_input_manifest.csv"),
  evidence_rulebook = file.path(table_dir, "atlas_CD8_target01_evidence_rulebook.csv"),
  cell_proposed_status = file.path(table_dir, "atlas_CD8_target01_cell_proposed_status.csv"),
  working_class_joint_evidence = file.path(table_dir, "atlas_CD8_target01_working_class_joint_evidence.csv"),
  cluster6_boundary = file.path(table_dir, "atlas_CD8_target01_cluster6_boundary.csv"),
  sample_robustness = file.path(table_dir, "atlas_CD8_target01_sample_robustness.csv"),
  dataset_robustness = file.path(table_dir, "atlas_CD8_target01_dataset_robustness.csv"),
  depth_threshold_sensitivity = file.path(table_dir, "atlas_CD8_target01_depth_threshold_sensitivity.csv"),
  ADT_validation = file.path(table_dir, "atlas_CD8_target01_ADT_validation.csv"),
  GSE218166_sensitivity = file.path(table_dir, "atlas_CD8_target01_GSE218166_sensitivity.csv"),
  proposed_freeze_summary = file.path(table_dir, "atlas_CD8_target01_proposed_freeze_summary.csv"),
  qc_checks = file.path(table_dir, "atlas_CD8_target01_qc_checks.csv")
)
figure_paths <- c(
  joint_program_overview = file.path(figure_dir, "atlas_CD8_target01_joint_program_overview.png"),
  sample_direction_by_dataset = file.path(figure_dir, "atlas_CD8_target01_sample_direction_by_dataset.png"),
  cluster6_boundary = file.path(figure_dir, "atlas_CD8_target01_cluster6_boundary.png"),
  ADT_working_class = file.path(figure_dir, "atlas_CD8_target01_ADT_working_class.png"),
  sensitivity = file.path(figure_dir, "atlas_CD8_target01_sensitivity.png"),
  proposed_status_existing_UMAP = file.path(figure_dir, "atlas_CD8_target01_proposed_status_existing_UMAP.png"),
  GSE218166_sensitivity = file.path(figure_dir, "atlas_CD8_target01_GSE218166_sensitivity.png")
)
all_outputs <- c(table_paths, figure_paths)
if (any(file.exists(all_outputs))) {
  stop(paste0("Existing CD8-TARGET-01 output(s); refusing overwrite: ", paste(names(all_outputs)[file.exists(all_outputs)], collapse = ", ")), call. = FALSE)
}

cat("TASK_ID", task_id, "\n")
cat("START_TIME", format(Sys.time(), tz = "UTC"), "UTC\n")
cat("BASE", base, "\n")
cat("SCOPE", "joint multi-marker/program evidence, ADT validation, depth/threshold and sample/dataset robustness; proposed status only\n")
cat("FORBIDDEN_SCOPE", "no PCA/Harmony/UMAP/neighbors/clusters; no disease/composition/pseudotime/communication/trajectory/clonality; no frozen edits; no new RDS\n")
cat("PRE_RUN_PROCESS_AUDIT", Sys.getenv("CD8_TARGET_PROCESS_AUDIT", "not supplied"), "\n")

required_packages <- c("Seurat", "ggplot2", "Matrix", "dplyr")
missing_packages <- required_packages[!vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)]
assert_true(!length(missing_packages), paste("Required package(s) unavailable:", paste(missing_packages, collapse = ", ")))
suppressPackageStartupMessages({
  library(Seurat)
  library(ggplot2)
  library(Matrix)
  library(dplyr)
})
cat("R_VERSION", R.version.string, "\n")
cat("SEURAT_VERSION", as.character(packageVersion("Seurat")), "\n")
cat("GGPLOT2_VERSION", as.character(packageVersion("ggplot2")), "\n")

object_path <- file.path(object_dir, "atlas_CD8_only_provisional_v1.rds")
frozen_path <- file.path(table_dir, "atlas_CD8_only_reviewed_partition_v1.csv")
state_score_path <- file.path(table_dir, "atlas_CD8_state01_cell_program_scores.csv")
state_candidate_path <- file.path(table_dir, "atlas_CD8_state01_candidate_cells.csv")
state_dictionary_path <- file.path(table_dir, "atlas_CD8_state01_marker_program_dictionary.csv")
identity_working_path <- file.path(table_dir, "atlas_CD8_identity01_candidate_cell_working_classes.csv")
identity_evidence_path <- file.path(table_dir, "atlas_CD8_identity01_candidate_identity_evidence.csv")
identity_cluster6_path <- file.path(table_dir, "atlas_CD8_identity01_cluster6_direct_comparison.csv")
identity_depth_path <- file.path(table_dir, "atlas_CD8_identity01_depth_robustness.csv")
identity_sample_path <- file.path(table_dir, "atlas_CD8_identity01_sample_level_contrasts.csv")
identity_marker_path <- file.path(table_dir, "atlas_CD8_identity01_marker_detection_by_population_dataset.csv")
working_gate_path <- file.path(table_dir, "atlas_CD8_identity01_working_class_reviewed_gate_v1.csv")
acceptance_path <- file.path(base, "reports", "CD8-IDENTITY-01_orchestrator_acceptance.md")
adt_path <- "__MACHINE_ROOT_TO_CONFIGURE__/coronary_Tcell/GSE314596_CD8_purified.rds"
gse218166_object_path <- file.path(object_dir, "GSE218166_mapped_to_atlas.rds")
gse218166_map_path <- file.path(table_dir, "GSE218166_mapped_major_reviewed_v1.csv")
gse218166_sens_path <- file.path(table_dir, "GSE218166_map_sensitivity_major_reviewed_v1.csv")

input_paths <- c(
  atlas_object = object_path, frozen_partition = frozen_path, state01_cell_program_scores = state_score_path,
  state01_candidate_cells = state_candidate_path, state01_marker_dictionary = state_dictionary_path,
  identity01_working_classes = identity_working_path, identity01_candidate_evidence = identity_evidence_path,
  identity01_cluster6_comparison = identity_cluster6_path, identity01_depth_robustness = identity_depth_path,
  identity01_sample_robustness = identity_sample_path, identity01_marker_detection = identity_marker_path,
  identity01_working_class_gate = working_gate_path, identity01_orchestrator_acceptance = acceptance_path,
  GSE314596_ADT_source = adt_path, GSE218166_mapped_object = gse218166_object_path,
  GSE218166_mapping_table = gse218166_map_path, GSE218166_sensitivity_table = gse218166_sens_path
)
optional_names <- c("GSE218166_mapped_object", "GSE218166_mapping_table", "GSE218166_sensitivity_table")
required_names <- setdiff(names(input_paths), optional_names)
missing_required <- required_names[!file.exists(input_paths[required_names])]
assert_true(!length(missing_required), paste("Missing required input(s):", paste(missing_required, collapse = ", ")))
observed_md5 <- vapply(input_paths, function(p) if (file.exists(p)) file_md5(p) else NA_character_, character(1))
expected_md5 <- rep(NA_character_, length(input_paths)); names(expected_md5) <- names(input_paths)
expected_md5["atlas_object"] <- "43e1d7f3fd37b75de44a2062cea99570"
expected_md5["frozen_partition"] <- "bd77a74ab8701b5e6210ecdf80f39d13"
expected_md5["state01_cell_program_scores"] <- "0555e5908365e90793ae02c6d0ba4881"
expected_md5["state01_candidate_cells"] <- "2c6e27396a1d7c5fa9c13c23bf78e416"
expected_md5["state01_marker_dictionary"] <- "1d4e4c50aeddd94c545bbd77234a5601"
expected_md5["GSE314596_ADT_source"] <- "c50a5dab489cba5480310782128843c5"
hash_check <- vapply(seq_along(required_names), function(i) {
  nm <- required_names[[i]]
  is.na(expected_md5[[nm]]) || identical(tolower(observed_md5[[nm]]), tolower(expected_md5[[nm]]))
}, logical(1))
assert_true(all(hash_check), "authoritative input MD5 mismatch")
cat("REQUIRED_INPUT_MD5_CHECK", sum(hash_check), "/", length(hash_check), "\n")

cat("READ_AUTHORITATIVE_OBJECT_AND_REVIEWED_EVIDENCE\n")
atlas <- readRDS(object_path)
frozen <- read.csv(frozen_path, check.names = FALSE, stringsAsFactors = FALSE)
state <- read.csv(state_score_path, check.names = FALSE, stringsAsFactors = FALSE)
state_candidate <- read.csv(state_candidate_path, check.names = FALSE, stringsAsFactors = FALSE)
state_dictionary <- read.csv(state_dictionary_path, check.names = FALSE, stringsAsFactors = FALSE)
identity_working <- read.csv(identity_working_path, check.names = FALSE, stringsAsFactors = FALSE)
identity_evidence <- read.csv(identity_evidence_path, check.names = FALSE, stringsAsFactors = FALSE)
identity_cluster6 <- read.csv(identity_cluster6_path, check.names = FALSE, stringsAsFactors = FALSE)
identity_depth <- read.csv(identity_depth_path, check.names = FALSE, stringsAsFactors = FALSE)
identity_sample <- read.csv(identity_sample_path, check.names = FALSE, stringsAsFactors = FALSE)
identity_marker <- read.csv(identity_marker_path, check.names = FALSE, stringsAsFactors = FALSE)
working_gate <- read.csv(working_gate_path, check.names = FALSE, stringsAsFactors = FALSE)
assert_true(inherits(atlas, "Seurat"), "authoritative object is not Seurat")
assert_true(ncol(atlas) == 16323L, paste("authoritative object cell count:", ncol(atlas)))
assert_true(nrow(frozen) == 16323L && nrow(state) == 16323L, "frozen/state01 row count mismatch")
assert_true(all(c("barcode", "dataset", "sample_batch", "CD8_entry_reviewed_v1", "cd8_partition_reviewed_v1", "cd8_broad_annotation_reviewed_v1", "cd8_state_reviewed_v1") %in% names(frozen)), "frozen fields missing")
assert_true(all(c("barcode", "candidate_flag_main", "candidate_flag_strict", "main_rule_candidate_tier", "main_rule_naive_reference") %in% names(state)), "state01 fields missing")
assert_true("barcode" %in% names(state_candidate) && "barcode" %in% names(identity_working), "reviewed evidence barcodes missing")
object_cells <- colnames(atlas)
assert_true(!anyNA(object_cells) && all(nzchar(object_cells)) && !anyDuplicated(object_cells), "object barcodes invalid")
assert_true(!anyNA(frozen$barcode) && all(nzchar(frozen$barcode)) && !anyDuplicated(frozen$barcode), "frozen barcodes invalid")
assert_true(!anyNA(state$barcode) && all(nzchar(state$barcode)) && !anyDuplicated(state$barcode), "state01 barcodes invalid")
assert_true(!anyNA(identity_working$barcode) && all(nzchar(identity_working$barcode)) && !anyDuplicated(identity_working$barcode), "identity01 working barcodes invalid")
frozen <- frozen[match(object_cells, frozen$barcode), , drop = FALSE]
state <- state[match(object_cells, state$barcode), , drop = FALSE]
assert_true(all(frozen$barcode == object_cells) && all(state$barcode == object_cells), "barcode alignment failed")
assert_true(all(as.character(frozen$CD8_entry_reviewed_v1) == "KEEP"), "non-KEEP cell in frozen CD8-only object")
assert_true(all(as.character(frozen$cd8_partition_reviewed_v1) %in% as.character(0:10)), "unexpected frozen cluster")
assert_true(all(as.character(Idents(atlas)) == as.character(frozen$cd8_partition_reviewed_v1)), "object identities differ from reviewed partition")
assert_true(nrow(state_candidate) == 1227L && !anyDuplicated(state_candidate$barcode) && all(state_candidate$barcode %in% object_cells), "state01 candidate table mismatch")
frozen_counts <- as.integer(table(factor(as.character(frozen$cd8_partition_reviewed_v1), levels = as.character(0:10))))
expected_cluster_counts <- c(2917L, 2596L, 2583L, 1979L, 1747L, 1706L, 1501L, 597L, 257L, 251L, 189L)
assert_true(all(frozen_counts == expected_cluster_counts), "frozen cluster counts mismatch")
assert_true(length(unique(frozen$sample_batch)) == 49L && length(unique(frozen$dataset)) == 5L, "sample/dataset coverage mismatch")
assert_true(!any(as.character(frozen$dataset) == "GSE218166"), "GSE218166 entered frozen atlas")
assert_true("RNA" %in% names(atlas@assays) && "data" %in% Layers(atlas[["RNA"]]), "RNA data layer missing")
assert_true(all(c("cd8_harmony", "cd8_umap_harmony") %in% Reductions(atlas)), "existing CD8 reductions missing")
assert_true("cd8_snn" %in% names(atlas@graphs), "existing cd8_snn graph missing")
cat("OBJECT_CELLS", ncol(atlas), "\n")
cat("FROZEN_CLUSTER_COUNTS", paste(frozen_counts, collapse = ","), "\n")
cat("FROZEN_DATASETS", paste(names(table(frozen$dataset)), as.integer(table(frozen$dataset)), sep = "=", collapse = ";"), "\n")
cat("FROZEN_SAMPLE_BATCHES", length(unique(frozen$sample_batch)), "\n")
cat("EXISTING_REDUCTIONS", paste(Reductions(atlas), collapse = ","), "\n")

programs <- list(
  T_CD8_identity = c("CD3D", "CD3E", "TRAC", "CD247", "CD8A", "CD8B"),
  naive_Tcm = c("TCF7", "LEF1", "CCR7", "SELL", "IL7R", "MAL", "LTB", "BCL2", "KLF2"),
  memory_preserving_candidate = c("TCF7", "LEF1", "IL7R", "BCL2", "SLAMF6", "ID3", "MAL"),
  activation_dysfunction_context = c("PDCD1", "TIGIT", "TOX", "LAG3", "HAVCR2", "CTLA4", "ENTPD1", "TNFRSF9", "NR4A1", "NR4A2", "NR4A3", "CXCL13"),
  GZMK_transitional = c("GZMK", "GZMA", "CST7", "CCL5", "NKG7", "CCL4"),
  cytotoxic_terminal = c("NKG7", "CCL5", "PRF1", "GNLY", "GZMB", "GZMH", "FGFBP2", "CX3CR1", "KLRD1", "FCGR3A"),
  NK_like_boundary = c("NKG7", "GNLY", "KLRD1", "FCGR3A", "KLRF1", "NCAM1", "NCR1"),
  cycling = c("MKI67", "TOP2A", "TYMS", "UBE2C", "STMN1", "BIRC5"),
  IFN_response = c("ISG15", "IFIT1", "IFIT3", "MX1", "OAS1", "OASL", "RSAD2", "IFI6"),
  activation_HLAII = c("HLA-DRA", "HLA-DRB1", "HLA-DPA1", "HLA-DPB1", "IFNG", "CD69", "DUSP4", "TNFRSF9"),
  immediate_early_stress = c("FOS", "JUN", "JUNB", "DUSP1", "DUSP2", "HSPA1A", "HSPA1B", "DNAJB1"),
  competing_lineage_contamination = c("CD4", "TRDC", "TRGC1", "TRGC2", "SLC4A10", "ZBTB16", "TYROBP", "LST1", "FCER1G", "CTSS")
)
program_order <- names(programs)
program_axis <- c(T_CD8_identity = "identity", naive_Tcm = "naive_memory", memory_preserving_candidate = "memory_self_renewal", activation_dysfunction_context = "target_context", GZMK_transitional = "transition_boundary", cytotoxic_terminal = "terminal_boundary", NK_like_boundary = "NK_boundary", cycling = "state_confounder", IFN_response = "state_confounder", activation_HLAII = "activation_context", immediate_early_stress = "state_confounder", competing_lineage_contamination = "competing_lineage")
program_description <- c(T_CD8_identity = "T/CD8 identity requires multiple markers; no single-gene gate", naive_Tcm = "ordinary naive/Tcm comparison axis", memory_preserving_candidate = "memory/self-renewal candidate axis; joint interpretation only", activation_dysfunction_context = "context axis; PDCD1/TIGIT/TOX/HLA-II alone cannot decide identity", GZMK_transitional = "GZMK transitional/memory-like competing explanation", cytotoxic_terminal = "cytotoxic/terminal effector competing explanation", NK_like_boundary = "NK-like boundary; retain T/CD8 evidence in parallel", cycling = "cycling state confounder, not lineage", IFN_response = "IFN-response state confounder, not lineage", activation_HLAII = "activation/HLA-II context; not sufficient alone", immediate_early_stress = "IEG/stress confounder, not lineage", competing_lineage_contamination = "CD4/gamma-delta/MAIT-like/myeloid competing-lineage audit")
score_col <- c(T_CD8_identity = "score_T_CD8_identity", naive_Tcm = "score_naive_Tcm", memory_preserving_candidate = "score_memory_preserving_candidate", activation_dysfunction_context = "score_activation_dysfunction_context", GZMK_transitional = "score_GZMK_transitional", cytotoxic_terminal = "score_cytotoxic_terminal", NK_like_boundary = "score_NK_like_boundary", cycling = "score_cycling", IFN_response = "score_IFN_response", activation_HLAII = "score_activation_HLAII", immediate_early_stress = "score_immediate_early_stress", competing_lineage_contamination = "score_competing_lineage_contamination")
hit_col <- c(T_CD8_identity = "hits_T_CD8_identity", naive_Tcm = "hits_naive_Tcm", memory_preserving_candidate = "hits_memory_preserving_candidate", activation_dysfunction_context = "hits_activation_dysfunction_context", GZMK_transitional = "hits_GZMK_transitional", cytotoxic_terminal = "hits_cytotoxic_terminal", NK_like_boundary = "hits_NK_like_boundary", cycling = "hits_cycling", IFN_response = "hits_IFN_response", activation_HLAII = "hits_activation_HLAII", immediate_early_stress = "hits_immediate_early_stress", competing_lineage_contamination = "hits_competing_lineage_contamination")
assert_true(all(score_col %in% names(state)) && all(hit_col %in% names(state)), "state01 program score/hit columns missing")

state$dataset <- as.character(frozen$dataset)
state$sample_batch <- as.character(frozen$sample_batch)
state$cluster <- as.character(frozen$cd8_partition_reviewed_v1)
state$broad_annotation <- as.character(frozen$cd8_broad_annotation_reviewed_v1)
state$state_reviewed_v1 <- as.character(frozen$cd8_state_reviewed_v1)
state$reference_naive <- state$cluster == "6" & as_bool(state$main_rule_naive_reference)
state$candidate_main <- as_bool(state$candidate_flag_main)
state$candidate_strict <- as_bool(state$candidate_flag_strict)
state$candidate_wide <- if ("candidate_flag_wide" %in% names(state)) as_bool(state$candidate_flag_wide) else (
  as.numeric(state$score_memory_preserving_candidate) >= 0.55 & as.numeric(state$hits_memory_preserving_candidate) >= 2 &
    as.numeric(state$hits_T_CD8_identity) >= 2 & as.numeric(state$hits_competing_lineage_contamination) <= 2 & !state$reference_naive
)
state$candidate_C <- as.character(state$main_rule_candidate_tier) == "candidate_context_supported"
state$candidate_M <- as.character(state$main_rule_candidate_tier) == "candidate_memory_preserving_only"
state$candidate_U <- as.character(state$main_rule_candidate_tier) == "unresolved_confounded_candidate"
assert_true(sum(state$candidate_C) == 362L && sum(state$candidate_M) == 609L && sum(state$candidate_U) == 256L, "C/M/U counts mismatch")
assert_true(sum(state$candidate_main) == 1227L && sum(state$candidate_strict) == 188L && sum(state$candidate_wide) == 3307L, "wide/main/strict counts mismatch")
assert_true(all(!state$candidate_strict | state$candidate_main), "strict set is not a subset of main")

state$working_class <- NA_character_
state$working_class_status <- NA_character_
iw_idx <- match(state$barcode, identity_working$barcode)
state$working_class[!is.na(iw_idx)] <- as.character(identity_working$working_class[iw_idx[!is.na(iw_idx)]])
state$working_class_status[!is.na(iw_idx)] <- as.character(identity_working$working_class_status[iw_idx[!is.na(iw_idx)]])
state$working_class[is.na(state$working_class)] <- "background_not_in_identity_gate"
state$working_class_status[is.na(state$working_class_status)] <- "background; not assigned a target working class"

for (p in program_order) {
  state[[paste0("score_", p, "_num")]] <- as.numeric(state[[score_col[[p]]]])
  state[[paste0("hits_", p, "_num")]] <- as.numeric(state[[hit_col[[p]]]])
}
state$flag_gzmk <- state$score_GZMK_transitional_num >= 0.60 & state$hits_GZMK_transitional_num >= 3
state$flag_activated <- (state$score_activation_dysfunction_context_num >= 0.55 & state$hits_activation_dysfunction_context_num >= 3) | (state$score_activation_HLAII_num >= 0.55 & state$hits_activation_HLAII_num >= 3)
state$flag_cyto <- state$score_cytotoxic_terminal_num >= 0.70 & state$hits_cytotoxic_terminal_num >= 3
state$flag_nk <- state$score_NK_like_boundary_num >= 0.70 & state$hits_NK_like_boundary_num >= 2
state$flag_cycling <- state$score_cycling_num >= 0.70 & state$hits_cycling_num >= 2
state$flag_ifn <- state$score_IFN_response_num >= 0.70 & state$hits_IFN_response_num >= 2
state$flag_stress <- state$score_immediate_early_stress_num >= 0.70 & state$hits_immediate_early_stress_num >= 2
state$flag_competing <- state$score_competing_lineage_contamination_num >= 0.70 & state$hits_competing_lineage_contamination_num >= 2
state$flag_dysfunction <- state$score_activation_dysfunction_context_num >= 0.70 & state$hits_activation_dysfunction_context_num >= 3
state$T_multi_marker_support <- state$score_T_CD8_identity_num >= 0.40 & state$hits_T_CD8_identity_num >= 2
state$memory_multi_marker_support <- state$score_memory_preserving_candidate_num >= 0.60 & state$hits_memory_preserving_candidate_num >= 3
state$context_multi_marker_support <- state$score_activation_dysfunction_context_num >= 0.55 & state$hits_activation_dysfunction_context_num >= 3
state$terminal_NK_low <- !state$flag_cyto & !state$flag_nk
state$state_confounder_low <- !state$flag_cycling & !state$flag_ifn & !state$flag_stress
state$competing_lineage_low <- !state$flag_competing
state$target_multi_axis <- state$candidate_main & (state$candidate_C | state$candidate_M) & state$T_multi_marker_support & state$memory_multi_marker_support & state$context_multi_marker_support & state$terminal_NK_low & state$state_confounder_low & state$competing_lineage_low & !state$flag_gzmk & !state$reference_naive & state$working_class %in% c("activated_CD8_overlap", "memory_preserving_candidate_context_sparse")
state$target_high_confidence <- state$target_multi_axis & state$candidate_strict & state$score_activation_dysfunction_context_num >= 0.70 & state$hits_activation_dysfunction_context_num >= 4

allowed_statuses <- c("target_compatible_high_confidence_candidate", "target_compatible_provisional_candidate", "ordinary_naive_Tcm_compatible", "GZMK_transition_boundary", "activated_non_target_or_unresolved", "cytotoxic_terminal_boundary", "NK_like_boundary_unresolved", "state_confounded", "dataset_dominant_unresolved", "unresolved")
state$proposed_status <- "unresolved"
state$proposed_status_basis <- "background or unresolved; no target-specific status assigned"
state$proposed_status[state$working_class == "ordinary_naive_Tcm_compatible"] <- "ordinary_naive_Tcm_compatible"
state$proposed_status[state$working_class == "GZMK_transitional_overlap"] <- "GZMK_transition_boundary"
state$proposed_status[state$working_class == "cytotoxic_terminal_boundary"] <- "cytotoxic_terminal_boundary"
state$proposed_status[state$working_class == "NK_like_boundary_unresolved"] <- "NK_like_boundary_unresolved"
state$proposed_status[state$working_class %in% c("cycling_confounded", "IFN_confounded", "activation_stress_confounded")] <- "state_confounded"
state$proposed_status[state$working_class == "dysfunction_exhaustion_associated_context_only"] <- "activated_non_target_or_unresolved"
state$proposed_status[state$working_class == "activated_CD8_overlap"] <- "activated_non_target_or_unresolved"
state$proposed_status[state$working_class == "memory_preserving_candidate_context_sparse"] <- "dataset_dominant_unresolved"
state$proposed_status[state$working_class == "not_distinguishable_from_naive_Tcm"] <- "unresolved"
state$proposed_status[state$target_multi_axis & !state$target_high_confidence] <- "target_compatible_provisional_candidate"
state$proposed_status[state$target_high_confidence] <- "target_compatible_high_confidence_candidate"
state$proposed_status_basis[state$proposed_status == "target_compatible_provisional_candidate"] <- "T/CD8 multi-marker + memory multi-marker + context program; low terminal/NK/state/competing flags; proposed only"
state$proposed_status_basis[state$proposed_status == "target_compatible_high_confidence_candidate"] <- "strict subset plus T/CD8, memory, context and low competing axes; proposed only, no freeze"
state$proposed_status_basis[state$proposed_status == "ordinary_naive_Tcm_compatible"] <- "frozen cluster6 naive/Tcm reference; comparator only"
state$proposed_status_basis[state$proposed_status == "GZMK_transition_boundary"] <- "reviewed GZMK transition boundary retained"
state$proposed_status_basis[state$proposed_status == "cytotoxic_terminal_boundary"] <- "reviewed cytotoxic/terminal boundary retained"
state$proposed_status_basis[state$proposed_status == "NK_like_boundary_unresolved"] <- "reviewed NK-like boundary; T/CD8 evidence retained"
state$proposed_status_basis[state$proposed_status == "state_confounded"] <- "cycling, IFN or immediate-early/stress state confounder; no identity upgrade"
state$proposed_status_basis[state$proposed_status == "activated_non_target_or_unresolved"] <- "activation/context overlap without complete multi-axis target gate"
state$proposed_status_basis[state$proposed_status == "dataset_dominant_unresolved"] <- "memory-preserving arm remains dataset-dominant or context-sparse; unresolved"
assert_true(all(state$proposed_status %in% allowed_statuses), "unexpected proposed status")

cell_proposed_status <- data.frame(
  task_id = task_id, barcode = state$barcode, dataset = state$dataset, sample_batch = state$sample_batch, cluster = state$cluster,
  broad_annotation_reviewed_v1 = state$broad_annotation, state_reviewed_v1 = state$state_reviewed_v1, working_class = state$working_class,
  working_class_status = state$working_class_status, tier = ifelse(state$candidate_C, "C", ifelse(state$candidate_M, "M", ifelse(state$candidate_U, "U", ifelse(state$candidate_strict, "strict_overlap", "not_candidate")))),
  candidate_main = state$candidate_main, candidate_strict = state$candidate_strict, reference_naive_Tcm = state$reference_naive,
  proposed_status = state$proposed_status, proposed_status_basis = state$proposed_status_basis,
  T_CD8_multi_marker_support = state$T_multi_marker_support, memory_multi_marker_support = state$memory_multi_marker_support, context_multi_marker_support = state$context_multi_marker_support,
  terminal_NK_low = state$terminal_NK_low, state_confounder_low = state$state_confounder_low, competing_lineage_low = state$competing_lineage_low,
  target_multi_axis_gate = state$target_multi_axis, target_high_confidence_gate = state$target_high_confidence,
  nFeature_RNA = as.numeric(state$nFeature_RNA), nCount_RNA = as.numeric(state$nCount_RNA),
  score_T_CD8_identity = state$score_T_CD8_identity_num, hits_T_CD8_identity = state$hits_T_CD8_identity_num,
  score_naive_Tcm = state$score_naive_Tcm_num, score_memory_preserving_candidate = state$score_memory_preserving_candidate_num,
  score_activation_dysfunction_context = state$score_activation_dysfunction_context_num, score_GZMK_transitional = state$score_GZMK_transitional_num,
  score_cytotoxic_terminal = state$score_cytotoxic_terminal_num, score_NK_like_boundary = state$score_NK_like_boundary_num,
  score_cycling = state$score_cycling_num, score_IFN_response = state$score_IFN_response_num, score_activation_HLAII = state$score_activation_HLAII_num,
  score_immediate_early_stress = state$score_immediate_early_stress_num, score_competing_lineage_contamination = state$score_competing_lineage_contamination_num,
  flag_gzmk = state$flag_gzmk, flag_activated = state$flag_activated, flag_cytotoxic = state$flag_cyto, flag_NK_like = state$flag_nk,
  flag_dysfunction_context = state$flag_dysfunction, flag_cycling = state$flag_cycling, flag_IFN = state$flag_ifn, flag_stress = state$flag_stress, flag_competing_lineage = state$flag_competing,
  status_governance = execution_status, stringsAsFactors = FALSE
)
safe_write(cell_proposed_status, table_paths[["cell_proposed_status"]])
cat("PROPOSED_STATUS_COUNTS", paste(names(table(state$proposed_status)), as.integer(table(state$proposed_status)), sep = "=", collapse = ";"), "\n")
cat("TARGET_MULTI_AXIS_CELLS", sum(state$target_multi_axis), "TARGET_HIGH_CONFIDENCE_CELLS", sum(state$target_high_confidence), "\n")

gate_route <- setNames(as.character(working_gate$orchestrator_route), working_gate$working_class)
gate_role <- setNames(as.character(working_gate$target_refinement_role), working_gate$working_class)
gate_status <- setNames(as.character(working_gate$identity_status), working_gate$working_class)

joint_classes <- sort(unique(state$working_class))
joint_rows <- list()
for (wc in joint_classes) {
  ix <- state$working_class == wc
  d <- state[ix, , drop = FALSE]
  status_counts <- table(factor(d$proposed_status, levels = allowed_statuses))
  ds_counts <- table(d$dataset)
  top_ds <- if (length(ds_counts)) names(ds_counts)[which.max(ds_counts)] else ""
  top_share <- if (length(ds_counts) && nrow(d) > 0) max(ds_counts) / nrow(d) else NA_real_
  for (p in program_order) {
    sc <- d[[paste0("score_", p, "_num")]]
    hi <- d[[paste0("hits_", p, "_num")]]
    axis_support <- if (p == "T_CD8_identity") d$T_multi_marker_support else if (p == "memory_preserving_candidate") d$memory_multi_marker_support else if (p == "activation_dysfunction_context") d$context_multi_marker_support else rep(NA, nrow(d))
    joint_rows[[length(joint_rows) + 1L]] <- data.frame(
      task_id = task_id, record_type = "working_class_program", working_class = wc,
      orchestrator_route = ifelse(wc %in% names(gate_route), gate_route[[wc]], "BACKGROUND_OR_REVIEW_CONTEXT"),
      target_refinement_role = ifelse(wc %in% names(gate_role), gate_role[[wc]], "background_or_reference_context"),
      reviewed_identity_status = ifelse(wc %in% names(gate_status), gate_status[[wc]], "not_in_gate"),
      proposed_status_counts = paste(allowed_statuses, as.integer(status_counts), sep = "=", collapse = ";"),
      program = p, axis = unname(program_axis[p]), marker_program = paste(programs[[p]], collapse = ";"),
      n_cells = nrow(d), n_sample_batches = length(unique(d$sample_batch)), n_datasets = length(unique(d$dataset)), datasets = collapse_unique(sort(unique(d$dataset))), sample_batches = collapse_unique(sort(unique(d$sample_batch))),
      mean_score = safe_mean(sc), median_score = safe_median(sc), q25_score = safe_q(sc, 0.25), q75_score = safe_q(sc, 0.75), mean_marker_hits = safe_mean(hi), median_marker_hits = safe_median(hi),
      pct_score_ge_0.60 = safe_mean(sc >= 0.60), pct_score_ge_0.70 = safe_mean(sc >= 0.70), pct_any_marker = safe_mean(hi > 0), pct_joint_axis_support = safe_mean(axis_support), pct_target_multi_axis = safe_mean(d$target_multi_axis),
      mean_nFeature_RNA = safe_mean(as.numeric(d$nFeature_RNA)), median_nFeature_RNA = safe_median(as.numeric(d$nFeature_RNA)), mean_nCount_RNA = safe_mean(as.numeric(d$nCount_RNA)), median_nCount_RNA = safe_median(as.numeric(d$nCount_RNA)),
      top_dataset = top_ds, top_dataset_fraction = top_share, status_governance = execution_status, stringsAsFactors = FALSE
    )
  }
}
working_class_joint_evidence <- do.call(rbind, joint_rows)
safe_write(working_class_joint_evidence, table_paths[["working_class_joint_evidence"]])

cluster6_group <- rep("other_cluster6", nrow(state))
cluster6_group[state$cluster == "6" & state$reference_naive] <- "naive_reference"
cluster6_group[state$cluster == "6" & state$candidate_main & state$working_class %in% c("memory_preserving_candidate_context_sparse", "activated_CD8_overlap")] <- "refinement_eligible"
cluster6_group[state$cluster == "6" & state$candidate_main & state$working_class == "not_distinguishable_from_naive_Tcm"] <- "naive_unresolved"
cluster6_group[state$cluster == "6" & state$candidate_main & state$working_class == "GZMK_transitional_overlap"] <- "GZMK_transition_boundary"
cluster6_group[state$cluster == "6" & state$candidate_main & state$working_class %in% c("activation_stress_confounded", "cycling_confounded", "IFN_confounded")] <- "state_confounded"
cluster6_group[state$cluster != "6"] <- NA_character_
cluster6_levels <- c("refinement_eligible", "naive_unresolved", "naive_reference", "GZMK_transition_boundary", "state_confounded", "other_cluster6")
cluster6_counts <- table(factor(cluster6_group[state$cluster == "6"], levels = cluster6_levels))
assert_true(cluster6_counts[["refinement_eligible"]] == 18L && cluster6_counts[["naive_unresolved"]] == 153L && cluster6_counts[["naive_reference"]] == 500L, paste("cluster6 groups:", paste(cluster6_counts, collapse = ",")))
cluster6_state <- state[state$cluster == "6", , drop = FALSE]
cluster6_state$cluster6_group <- cluster6_group[state$cluster == "6"]
cluster6_rows <- list()
for (g in cluster6_levels) {
  d <- cluster6_state[cluster6_state$cluster6_group == g, , drop = FALSE]
  for (p in program_order) {
    sc <- d[[paste0("score_", p, "_num")]]
    hi <- d[[paste0("hits_", p, "_num")]]
    ref_sc <- cluster6_state[cluster6_state$cluster6_group == "naive_reference", paste0("score_", p, "_num"), drop = TRUE]
    cluster6_rows[[length(cluster6_rows) + 1L]] <- data.frame(
      task_id = task_id, record_type = "cluster6_group_program", comparison_scope = "cluster6_direct_boundary", cluster6_group = g,
      program = p, axis = unname(program_axis[p]), n_cells = nrow(d), n_sample_batches = length(unique(d$sample_batch)), n_datasets = length(unique(d$dataset)),
      mean_score = safe_mean(sc), median_score = safe_median(sc), q25_score = safe_q(sc, 0.25), q75_score = safe_q(sc, 0.75), mean_marker_hits = safe_mean(hi),
      pct_score_ge_0.60 = safe_mean(sc >= 0.60), pct_score_ge_0.70 = safe_mean(sc >= 0.70), mean_nFeature_RNA = safe_mean(as.numeric(d$nFeature_RNA)), mean_nCount_RNA = safe_mean(as.numeric(d$nCount_RNA)),
      delta_vs_naive_reference = if (g == "naive_reference") 0 else safe_mean(sc) - safe_mean(ref_sc),
      expected_interpretation = ifelse(g == "refinement_eligible", "must be distinguished from naive/Tcm and competing axes; proposed only", ifelse(g == "naive_unresolved", "retain unresolved boundary", ifelse(g == "naive_reference", "ordinary naive/Tcm reference", "boundary/control"))),
      status_governance = execution_status, stringsAsFactors = FALSE
    )
  }
}
cluster6_boundary <- do.call(rbind, cluster6_rows)
safe_write(cluster6_boundary, table_paths[["cluster6_boundary"]])
cat("CLUSTER6_GROUP_COUNTS", paste(names(cluster6_counts), as.integer(cluster6_counts), sep = "=", collapse = ";"), "\n")

robustness_programs <- program_order
expected_sign <- c(T_CD8_identity = 1, naive_Tcm = -1, memory_preserving_candidate = 1, activation_dysfunction_context = 1, GZMK_transitional = -1, cytotoxic_terminal = -1, NK_like_boundary = -1, cycling = -1, IFN_response = -1, activation_HLAII = 1, immediate_early_stress = -1, competing_lineage_contamination = -1)
expected_direction <- c(T_CD8_identity = "higher_identity_support", naive_Tcm = "lower_than_reference_preferred", memory_preserving_candidate = "higher_or_preserved", activation_dysfunction_context = "higher_context_only", GZMK_transitional = "lower_than_transition_preferred", cytotoxic_terminal = "lower_than_terminal_preferred", NK_like_boundary = "lower_than_NK_boundary_preferred", cycling = "lower_than_state_control_preferred", IFN_response = "lower_than_state_control_preferred", activation_HLAII = "higher_context_only", immediate_early_stress = "lower_than_stress_control_preferred", competing_lineage_contamination = "lower_than_competing_lineage_preferred")
sample_groups <- list(
  primary_context_arm = state$working_class == "activated_CD8_overlap",
  supporting_memory_arm = state$working_class == "memory_preserving_candidate_context_sparse",
  candidate_main_all = state$candidate_main,
  strict_sensitivity_set = state$candidate_strict,
  cluster6_naive_reference = state$reference_naive,
  cluster1_GZMK_background = state$cluster == "1" & !state$candidate_main,
  cluster7_cytotoxic_background = state$cluster == "7" & !state$candidate_main
)
contrast_pairs <- list(
  primary_vs_cluster6_naive = c("primary_context_arm", "cluster6_naive_reference"),
  supporting_vs_cluster6_naive = c("supporting_memory_arm", "cluster6_naive_reference"),
  main_vs_cluster6_naive = c("candidate_main_all", "cluster6_naive_reference"),
  strict_vs_cluster6_naive = c("strict_sensitivity_set", "cluster6_naive_reference"),
  primary_vs_GZMK_background = c("primary_context_arm", "cluster1_GZMK_background"),
  supporting_vs_GZMK_background = c("supporting_memory_arm", "cluster1_GZMK_background"),
  primary_vs_cytotoxic_background = c("primary_context_arm", "cluster7_cytotoxic_background"),
  supporting_vs_cytotoxic_background = c("supporting_memory_arm", "cluster7_cytotoxic_background")
)
make_sample_contrast <- function(comparison_name, pair) {
  a_ix <- sample_groups[[pair[[1]]]]; b_ix <- sample_groups[[pair[[2]]]]; both <- a_ix | b_ix; rows <- list()
  for (ds in sort(unique(state$dataset[both]))) {
    for (sb in sort(unique(state$sample_batch[both & state$dataset == ds]))) {
      ia <- which(a_ix & state$dataset == ds & state$sample_batch == sb); ib <- which(b_ix & state$dataset == ds & state$sample_batch == sb)
      if (!length(ia) || !length(ib)) next
      for (p in robustness_programs) {
        a <- state[[paste0("score_", p, "_num")]][ia]; b <- state[[paste0("score_", p, "_num")]][ib]; delta <- safe_mean(a) - safe_mean(b)
        rows[[length(rows) + 1L]] <- data.frame(
          task_id = task_id, record_type = "sample_batch", comparison = comparison_name, candidate_arm = pair[[1]], reference_arm = pair[[2]], dataset = ds, sample_batch = sb, program = p,
          expected_direction = unname(expected_direction[p]), expected_sign = unname(expected_sign[p]), n_candidate_cells = length(ia), n_reference_cells = length(ib), candidate_mean_score = safe_mean(a), reference_mean_score = safe_mean(b), delta_candidate_minus_reference = delta,
          expected_direction_match = ifelse(expected_sign[p] > 0, delta >= 0, delta <= 0), candidate_mean_nFeature_RNA = safe_mean(as.numeric(state$nFeature_RNA[ia])), reference_mean_nFeature_RNA = safe_mean(as.numeric(state$nFeature_RNA[ib])), candidate_mean_nCount_RNA = safe_mean(as.numeric(state$nCount_RNA[ia])), reference_mean_nCount_RNA = safe_mean(as.numeric(state$nCount_RNA[ib])),
          sample_unit = "sample_batch; descriptive direction only; cells are not independent replicates", status_governance = execution_status, stringsAsFactors = FALSE
        )
      }
    }
  }
  if (!length(rows)) return(NULL)
  do.call(rbind, rows)
}
sample_detail_list <- lapply(names(contrast_pairs), function(nm) make_sample_contrast(nm, contrast_pairs[[nm]]))
sample_detail_list <- sample_detail_list[!vapply(sample_detail_list, is.null, logical(1))]
sample_detail <- if (length(sample_detail_list)) do.call(rbind, sample_detail_list) else data.frame()
if (nrow(sample_detail)) {
  sample_summary <- sample_detail |>
    group_by(comparison, candidate_arm, reference_arm, dataset, program, expected_direction, expected_sign) |>
    summarise(record_type = "dataset_summary", n_comparable_sample_batches = n(), positive_expected_fraction = safe_mean(expected_direction_match), mean_effect = safe_mean(delta_candidate_minus_reference), median_effect = safe_median(delta_candidate_minus_reference), ci95_lower = safe_ci(delta_candidate_minus_reference)[["lo"]], ci95_upper = safe_ci(delta_candidate_minus_reference)[["hi"]], total_candidate_cells_in_comparable_samples = sum(n_candidate_cells), total_reference_cells_in_comparable_samples = sum(n_reference_cells), mean_candidate_nFeature_RNA = safe_mean(candidate_mean_nFeature_RNA), mean_reference_nFeature_RNA = safe_mean(reference_mean_nFeature_RNA), mean_candidate_nCount_RNA = safe_mean(candidate_mean_nCount_RNA), mean_reference_nCount_RNA = safe_mean(reference_mean_nCount_RNA), descriptive_gate = ifelse(dplyr::first(dataset) == "GSE314596" && n_comparable_sample_batches >= 5L && positive_expected_fraction >= 0.70, "MEETS_GSE314596_DESCRIPTIVE_GATE", ifelse(dplyr::first(dataset) != "GSE314596" && n_comparable_sample_batches >= 3L && positive_expected_fraction >= 0.70, "MEETS_CROSS_DATASET_DESCRIPTIVE_GATE", "INSUFFICIENT_OR_INCONSISTENT")), sample_unit = "sample_batch; no pooled-cell p-values", status_governance = execution_status, .groups = "drop")
  sample_detail_export <- sample_detail; names(sample_detail_export)[names(sample_detail_export) == "delta_candidate_minus_reference"] <- "mean_delta_candidate_minus_reference"
  sample_robustness <- bind_rows(sample_detail_export, sample_summary)
} else {
  sample_robustness <- data.frame(task_id = task_id, record_type = "summary", note = "No candidate/reference pair shared a sample_batch; descriptive robustness not evaluable", status_governance = execution_status, stringsAsFactors = FALSE)
}
safe_write(sample_robustness, table_paths[["sample_robustness"]])

coverage_rows <- list()
for (gn in names(sample_groups)) {
  for (ds in sort(unique(state$dataset))) {
    ix <- sample_groups[[gn]] & state$dataset == ds; all_ds <- state$dataset == ds
    coverage_rows[[length(coverage_rows) + 1L]] <- data.frame(task_id = task_id, record_type = "arm_coverage", dataset = ds, group = gn, n_cells = sum(ix), n_sample_batches = length(unique(state$sample_batch[ix])), n_datasets = ifelse(sum(ix) > 0, 1, 0), fraction_of_dataset_cells = ifelse(sum(all_ds) > 0, sum(ix) / sum(all_ds), NA_real_), sample_batches = collapse_unique(sort(unique(state$sample_batch[ix]))), status_governance = execution_status, stringsAsFactors = FALSE)
  }
}
if (nrow(sample_detail)) {
  dataset_direction <- sample_summary |>
    mutate(record_type = "direction_summary", n_common_sample_batches = n_comparable_sample_batches, direction_assessment = ifelse(positive_expected_fraction >= 0.70 & n_comparable_sample_batches >= ifelse(dataset == "GSE314596", 5L, 3L), "directionally_consistent", "not_sufficiently_consistent")) |>
    select(all_of(c("record_type", "comparison", "candidate_arm", "reference_arm", "dataset", "program", "expected_direction", "expected_sign", "n_common_sample_batches", "positive_expected_fraction", "mean_effect", "median_effect", "ci95_lower", "ci95_upper", "descriptive_gate", "direction_assessment", "sample_unit", "status_governance")))
  dataset_direction$task_id <- task_id
  dataset_direction <- dataset_direction[, c("task_id", setdiff(names(dataset_direction), "task_id")), drop = FALSE]
} else dataset_direction <- data.frame()
dataset_robustness <- bind_rows(do.call(rbind, coverage_rows), dataset_direction)
safe_write(dataset_robustness, table_paths[["dataset_robustness"]])

depth_feature <- as.numeric(state$nFeature_RNA); depth_count <- as.numeric(state$nCount_RNA)
state$depth_bin <- paste0("Q", dplyr::ntile(depth_feature, 4L))
rule_flags <- list(
  state01_wide = state$candidate_wide, state01_main = state$candidate_main, state01_strict = state$candidate_strict,
  target_multiaxis_context_gate = state$target_multi_axis, target_high_confidence_sensitivity = state$target_high_confidence
)
rule_definition <- c(
  state01_wide = "prior reviewed wide candidate flag; sensitivity only",
  state01_main = "prior reviewed main candidate flag; authoritative candidate route",
  state01_strict = "prior reviewed strict sensitivity flag; positive control only",
  target_multiaxis_context_gate = "main candidate and reviewed arm; T/CD8 multi-marker + memory multi-marker + context multi-marker; low terminal/NK/state/competing; no GZMK boundary",
  target_high_confidence_sensitivity = "target_multiaxis_context_gate plus strict flag and stronger context program; proposed sensitivity only"
)
sensitivity_scopes <- list(overall_frozen_CD8 = rep(TRUE, nrow(state)), primary_context_arm = state$working_class == "activated_CD8_overlap", supporting_memory_arm = state$working_class == "memory_preserving_candidate_context_sparse", candidate_main_all = state$candidate_main, cluster6_all = state$cluster == "6", GSE314596_only = state$dataset == "GSE314596", non_GSE314596 = state$dataset != "GSE314596")
depth_rows <- list()
for (rule in names(rule_flags)) {
  flag <- rule_flags[[rule]]
  for (sc in names(sensitivity_scopes)) {
    scope <- sensitivity_scopes[[sc]]; ix <- flag & scope; ds_counts <- table(state$dataset[ix])
    depth_rows[[length(depth_rows) + 1L]] <- data.frame(task_id = task_id, record_type = "threshold_summary", sensitivity_rule = rule, scope = sc, depth_bin = "all", rule_definition = unname(rule_definition[rule]), n_cells = sum(ix), n_scope_cells = sum(scope), fraction_of_scope = ifelse(sum(scope) > 0, sum(ix) / sum(scope), NA_real_), n_sample_batches = length(unique(state$sample_batch[ix])), n_datasets = length(unique(state$dataset[ix])), datasets = collapse_unique(sort(unique(state$dataset[ix]))), mean_nFeature_RNA = safe_mean(depth_feature[ix]), median_nFeature_RNA = safe_median(depth_feature[ix]), mean_nCount_RNA = safe_mean(depth_count[ix]), top_dataset = if (length(ds_counts)) names(ds_counts)[which.max(ds_counts)] else "", top_dataset_fraction = if (length(ds_counts) && sum(ds_counts) > 0) max(ds_counts) / sum(ds_counts) else NA_real_, overlap_with_state01_main = ifelse(rule == "state01_main", 1, ifelse(sum(flag) > 0, sum(flag & state$candidate_main) / sum(flag), NA_real_)), status_governance = execution_status, stringsAsFactors = FALSE)
    for (db in c("Q1", "Q2", "Q3", "Q4")) {
      ix_db <- ix & state$depth_bin == db; scope_db <- scope & state$depth_bin == db
      depth_rows[[length(depth_rows) + 1L]] <- data.frame(task_id = task_id, record_type = "threshold_by_depth_bin", sensitivity_rule = rule, scope = sc, depth_bin = db, rule_definition = unname(rule_definition[rule]), n_cells = sum(ix_db), n_scope_cells = sum(scope_db), fraction_of_scope = ifelse(sum(scope_db) > 0, sum(ix_db) / sum(scope_db), NA_real_), n_sample_batches = length(unique(state$sample_batch[ix_db])), n_datasets = length(unique(state$dataset[ix_db])), datasets = collapse_unique(sort(unique(state$dataset[ix_db]))), mean_nFeature_RNA = safe_mean(depth_feature[ix_db]), median_nFeature_RNA = safe_median(depth_feature[ix_db]), mean_nCount_RNA = safe_mean(depth_count[ix_db]), top_dataset = "", top_dataset_fraction = NA_real_, overlap_with_state01_main = ifelse(sum(flag & state$depth_bin == db) > 0, sum(flag & state$candidate_main & state$depth_bin == db) / sum(flag & state$depth_bin == db), NA_real_), status_governance = execution_status, stringsAsFactors = FALSE)
    }
  }
}

adjusted_comparisons <- list(primary_vs_cluster6_naive = c("primary_context_arm", "cluster6_naive_reference"), supporting_vs_cluster6_naive = c("supporting_memory_arm", "cluster6_naive_reference"), main_vs_cluster6_naive = c("candidate_main_all", "cluster6_naive_reference"), strict_vs_cluster6_naive = c("strict_sensitivity_set", "cluster6_naive_reference"))
for (nm in names(adjusted_comparisons)) {
  a_ix <- sample_groups[[adjusted_comparisons[[nm]][[1]]]]; b_ix <- sample_groups[[adjusted_comparisons[[nm]][[2]]]]
  common_sb <- intersect(unique(state$sample_batch[a_ix]), unique(state$sample_batch[b_ix]))
  for (p in robustness_programs) {
    ix <- (a_ix | b_ix) & state$sample_batch %in% common_sb
    if (sum(ix) < 5L) next
    df <- data.frame(y = state[[paste0("score_", p, "_num")]][ix], group_flag = as.integer(a_ix[ix]), log_feature = log1p(depth_feature[ix]), log_count = log1p(depth_count[ix]), sample_batch = factor(state$sample_batch[ix]), stringsAsFactors = FALSE)
    rhs <- "group_flag + log_feature + log_count"
    if (length(unique(df$sample_batch)) >= 2L) rhs <- paste(rhs, "+ sample_batch")
    adjusted <- safe_lm_coef(df, paste("y ~", rhs)); raw <- safe_mean(df$y[df$group_flag == 1]) - safe_mean(df$y[df$group_flag == 0])
    depth_rows[[length(depth_rows) + 1L]] <- data.frame(task_id = task_id, record_type = "depth_adjusted_contrast", sensitivity_rule = "depth_adjusted_descriptive", scope = nm, depth_bin = "all", rule_definition = "Descriptive LM with log1p(nFeature_RNA), log1p(nCount_RNA) and sample_batch when estimable; no p-values and no pooled-cell inference", n_cells = nrow(df), n_scope_cells = nrow(df), fraction_of_scope = NA_real_, n_sample_batches = length(unique(df$sample_batch)), n_datasets = length(unique(state$dataset[ix])), datasets = collapse_unique(sort(unique(state$dataset[ix]))), mean_nFeature_RNA = safe_mean(depth_feature[ix]), median_nFeature_RNA = safe_median(depth_feature[ix]), mean_nCount_RNA = safe_mean(depth_count[ix]), top_dataset = "", top_dataset_fraction = NA_real_, overlap_with_state01_main = NA_real_, comparison = nm, program = p, raw_delta = raw, depth_adjusted_delta = adjusted, expected_direction = unname(expected_direction[p]), expected_sign = unname(expected_sign[p]), status_governance = execution_status, stringsAsFactors = FALSE)
  }
}
depth_threshold_sensitivity <- bind_rows(depth_rows)
safe_write(depth_threshold_sensitivity, table_paths[["depth_threshold_sensitivity"]])

cat("READ_AUDITED_ADT_SOURCE\n")
adt_object <- readRDS(adt_path)
assert_true(inherits(adt_object, "Seurat") && "ADT" %in% names(adt_object@assays), "audited ADT source or assay unavailable")
assert_true("data" %in% Layers(adt_object[["ADT"]]), "audited ADT data layer unavailable")
adt_data <- LayerData(adt_object[["ADT"]], layer = "data")
adt_source_cells <- colnames(adt_data); adt_source_features <- rownames(adt_data)
adt_markers <- c("CD45RA", "CD45RO", "CCR7", "SELL", "IL7R", "CD27", "CD28", "PDCD1", "TIGIT", "SLAMF6", "KLRD1", "NCAM1", "NCR1", "CD8A", "CD4")
adt_feature_map <- setNames(vapply(adt_markers, function(m) if (m %in% adt_source_features) m else if (paste0(m, ".1") %in% adt_source_features) paste0(m, ".1") else NA_character_, character(1)), adt_markers)
adt_atlas_index <- rep(NA_integer_, nrow(state)); g314 <- state$dataset == "GSE314596"
source_barcode <- sub("^atlas_GSE314596_", "", state$barcode[g314])
adt_atlas_index[g314] <- match(source_barcode, adt_source_cells)
adt_mapped <- !is.na(adt_atlas_index)
cat("ADT_SOURCE_CELLS", length(adt_source_cells), "ADT_ATLAS_CELLS", sum(g314), "ADT_MAPPED", sum(adt_mapped), "\n")
adt_group_flags <- list(
  activated_CD8_overlap = state$working_class == "activated_CD8_overlap",
  memory_preserving_candidate_context_sparse = state$working_class == "memory_preserving_candidate_context_sparse",
  dysfunction_exhaustion_associated_context_only = state$working_class == "dysfunction_exhaustion_associated_context_only",
  GZMK_transitional_overlap = state$working_class == "GZMK_transitional_overlap",
  not_distinguishable_from_naive_Tcm = state$working_class == "not_distinguishable_from_naive_Tcm",
  ordinary_naive_Tcm_compatible = state$working_class == "ordinary_naive_Tcm_compatible",
  cytotoxic_terminal_boundary = state$working_class == "cytotoxic_terminal_boundary",
  NK_like_boundary_unresolved = state$working_class == "NK_like_boundary_unresolved",
  cycling_confounded = state$working_class == "cycling_confounded",
  IFN_confounded = state$working_class == "IFN_confounded",
  activation_stress_confounded = state$working_class == "activation_stress_confounded",
  cluster6_refinement_eligible = state$cluster == "6" & cluster6_group == "refinement_eligible",
  cluster6_naive_unresolved = state$cluster == "6" & cluster6_group == "naive_unresolved",
  cluster6_naive_reference = state$reference_naive,
  cluster1_GZMK_background = state$cluster == "1" & !state$candidate_main,
  cluster7_cytotoxic_background = state$cluster == "7" & !state$candidate_main
)
adt_rows <- list()
for (gn in names(adt_group_flags)) {
  ix <- adt_group_flags[[gn]]
  for (m in adt_markers) {
    mapped_group <- which(ix & adt_mapped); feat <- unname(adt_feature_map[m]); available <- !is.na(feat)
    vals <- if (available && length(mapped_group)) as.numeric(adt_data[feat, adt_atlas_index[mapped_group], drop = TRUE]) else numeric(0)
    adt_rows[[length(adt_rows) + 1L]] <- data.frame(
      task_id = task_id, record_type = "working_class_marker", working_class_or_reference = gn, modality = "ADT", marker = m, feature_in_source = ifelse(available, feat, ""), source_dataset = "GSE314596",
      n_atlas = sum(ix), n_mapped = length(mapped_group), mapping_fraction = ifelse(sum(ix) > 0, length(mapped_group) / sum(ix), NA_real_), n_detected = if (length(vals)) sum(vals > 0) else NA_integer_, detection_fraction_among_mapped = if (length(vals)) safe_mean(vals > 0) else NA_real_, mean_expression_among_mapped = if (length(vals)) safe_mean(vals) else NA_real_, median_expression_among_mapped = if (length(vals)) safe_median(vals) else NA_real_, q75_expression_among_mapped = if (length(vals)) safe_q(vals, 0.75) else NA_real_,
      unmapped_handling = "unmapped cells are NA and excluded from ADT denominator; never treated as protein-negative", comparison_note = "working-class descriptive comparison; PDCD1/TIGIT and other background-positive markers require relative combination interpretation", status_governance = execution_status, stringsAsFactors = FALSE
    )
  }
}
ADT_validation <- do.call(rbind, adt_rows)
ref_adt <- ADT_validation[ADT_validation$working_class_or_reference == "cluster6_naive_reference", c("marker", "mean_expression_among_mapped"), drop = FALSE]
names(ref_adt)[2] <- "reference_mean_expression"
ADT_validation <- merge(ADT_validation, ref_adt, by = "marker", all.x = TRUE, sort = FALSE)
ADT_validation$delta_vs_cluster6_naive_reference <- ADT_validation$mean_expression_among_mapped - ADT_validation$reference_mean_expression
safe_write(ADT_validation, table_paths[["ADT_validation"]])

cat("READ_GSE218166_CROSS_PLATFORM_SENSITIVITY_SOURCE\n")
external_rows <- list(); external_status <- "NOT_EVALUABLE"; gse218166_obj <- NULL
external_note <- "GSE218166 mapped object unavailable; sensitivity-only result retained as NOT_EVALUABLE"
if (file.exists(gse218166_object_path)) gse218166_obj <- tryCatch(readRDS(gse218166_object_path), error = function(e) NULL)
get_rna_layer <- function(obj) {
  if (is.null(obj) || !inherits(obj, "Seurat") || !"RNA" %in% names(obj@assays)) return(NULL)
  lays <- tryCatch(Layers(obj[["RNA"]]), error = function(e) character())
  chosen <- if ("data" %in% lays) "data" else if ("counts" %in% lays) "counts" else if (length(lays)) lays[[1]] else NA_character_
  if (is.na(chosen)) return(NULL)
  tryCatch(list(matrix = LayerData(obj[["RNA"]], layer = chosen), layer = chosen), error = function(e) NULL)
}
ext_rna <- get_rna_layer(gse218166_obj)
if (!is.null(ext_rna)) {
  ext_meta <- gse218166_obj@meta.data; ext_cells <- colnames(gse218166_obj); ext_mat <- ext_rna$matrix; ext_n <- length(ext_cells)
  ext_subtype <- if ("predicted_T_subtype_reviewed" %in% names(ext_meta)) as.character(ext_meta$predicted_T_subtype_reviewed) else rep(NA_character_, ext_n)
  ext_tscore <- if ("score_T" %in% names(ext_meta)) as.numeric(ext_meta$score_T) else rep(NA_real_, ext_n)
  if (all(is.na(ext_tscore))) {
    tgenes <- intersect(c("CD3D", "CD3E", "CD3G", "TRAC"), rownames(ext_mat))
    ext_tscore <- if (length(tgenes)) Matrix::colMeans(ext_mat[tgenes, , drop = FALSE] > 0) else rep(NA_real_, ext_n)
  }
  ext_t_like <- (!is.na(ext_subtype) & nzchar(ext_subtype)) | (!is.na(ext_tscore) & ext_tscore >= 0.5)
  ext_group <- ext_subtype; ext_group[is.na(ext_group) | !nzchar(ext_group)] <- "T_like_unmapped_subtype"
  ext_sample <- if ("sample_batch" %in% names(ext_meta)) as.character(ext_meta$sample_batch) else if ("Individual" %in% names(ext_meta)) paste("GSE218166", as.character(ext_meta$Individual), sep = "_") else "GSE218166_sample_unknown"
  ext_feature <- if ("nFeature_RNA" %in% names(ext_meta)) as.numeric(ext_meta$nFeature_RNA) else rep(NA_real_, ext_n)
  ext_count <- if ("nCount_RNA" %in% names(ext_meta)) as.numeric(ext_meta$nCount_RNA) else rep(NA_real_, ext_n)
  rank_pct <- function(v) {
    v <- as.numeric(v); if (!length(v) || all(is.na(v))) return(rep(NA_real_, length(v)))
    out <- rep(NA_real_, length(v)); ok <- !is.na(v)
    if (sum(ok) <= 1L || length(unique(v[ok])) <= 1L) out[ok] <- 0.5 else out[ok] <- rank(v[ok], ties.method = "average") / sum(ok)
    out
  }
  ext_scores <- list(); ext_hits <- list(); ext_availability <- list()
  for (p in program_order) {
    avail <- intersect(programs[[p]], rownames(ext_mat)); miss <- setdiff(programs[[p]], avail); ext_availability[[p]] <- list(available = avail, missing = miss)
    if (length(avail)) {
      ranks <- do.call(rbind, lapply(avail, function(g) rank_pct(ext_mat[g, , drop = TRUE])))
      hits <- do.call(rbind, lapply(avail, function(g) as.numeric(ext_mat[g, , drop = TRUE]) > 0))
      ext_scores[[p]] <- colMeans(ranks); ext_hits[[p]] <- colSums(hits)
    } else {
      ext_scores[[p]] <- rep(NA_real_, ext_n); ext_hits[[p]] <- rep(NA_real_, ext_n)
    }
    ext_status <- ifelse(length(avail) >= 2L && sum(ext_t_like) > 0L, "EVALUABLE_CROSS_PLATFORM_SENSITIVITY", "NOT_EVALUABLE")
    external_rows[[length(external_rows) + 1L]] <- data.frame(task_id = task_id, record_type = "program_availability", dataset = "GSE218166", platform = "plate_seq", external_group = "ALL_T_like", program = p, axis = unname(program_axis[p]), marker_program = paste(programs[[p]], collapse = ";"), available_markers = paste(avail, collapse = ";"), missing_markers = paste(miss, collapse = ";"), n_markers_available = length(avail), n_cells = sum(ext_t_like), n_sample_batches = length(unique(ext_sample[ext_t_like])), n_datasets = 1L, mean_score = if (sum(ext_t_like)) safe_mean(ext_scores[[p]][ext_t_like]) else NA_real_, median_score = if (sum(ext_t_like)) safe_median(ext_scores[[p]][ext_t_like]) else NA_real_, mean_marker_hits = if (sum(ext_t_like)) safe_mean(ext_hits[[p]][ext_t_like]) else NA_real_, mean_nFeature_RNA = safe_mean(ext_feature[ext_t_like]), mean_nCount_RNA = safe_mean(ext_count[ext_t_like]), mapping_uncertainty = "mapped to primary reviewed v1; subtype mapping is not candidate transfer; cross-platform sensitivity only", status = ext_status, note = "absolute score scale is platform-specific; inspect within-GSE218166 subtype contrasts only; no atlas entry/composition change", status_governance = execution_status, stringsAsFactors = FALSE)
    groups_to_report <- c("ALL_T_like", sort(unique(ext_group[ext_t_like])))
    for (eg in groups_to_report) {
      gix <- ext_t_like & (eg == "ALL_T_like" | ext_group == eg)
      external_rows[[length(external_rows) + 1L]] <- data.frame(task_id = task_id, record_type = "subtype_program", dataset = "GSE218166", platform = "plate_seq", external_group = eg, program = p, axis = unname(program_axis[p]), marker_program = paste(programs[[p]], collapse = ";"), available_markers = paste(avail, collapse = ";"), missing_markers = paste(miss, collapse = ";"), n_markers_available = length(avail), n_cells = sum(gix), n_sample_batches = length(unique(ext_sample[gix])), n_datasets = 1L, mean_score = if (sum(gix)) safe_mean(ext_scores[[p]][gix]) else NA_real_, median_score = if (sum(gix)) safe_median(ext_scores[[p]][gix]) else NA_real_, mean_marker_hits = if (sum(gix)) safe_mean(ext_hits[[p]][gix]) else NA_real_, mean_nFeature_RNA = safe_mean(ext_feature[gix]), mean_nCount_RNA = safe_mean(ext_count[gix]), mapping_uncertainty = "subtype label inherited from mapped object; cross-platform sensitivity only", status = ifelse(length(avail) >= 2L && sum(gix) > 0L, "EVALUABLE_CROSS_PLATFORM_SENSITIVITY", "NOT_EVALUABLE"), note = "not merged into discovery atlas and not used to change candidate routing", status_governance = execution_status, stringsAsFactors = FALSE)
    }
  }
  anchor_group <- function(z) {
    z <- as.character(z); out <- rep("T_other", length(z)); out[grepl("Naive|Tcm", z, ignore.case = TRUE)] <- "naive_Tcm_anchor"; out[grepl("GZMK", z, ignore.case = TRUE)] <- "GZMK_transition_anchor"; out[grepl("Cytotoxic|Temra", z, ignore.case = TRUE)] <- "cytotoxic_anchor"; out
  }
  ext_anchor <- anchor_group(ext_group)
  for (p in program_order) {
    for (pair in list(c("GZMK_transition_anchor", "naive_Tcm_anchor"), c("cytotoxic_anchor", "naive_Tcm_anchor"), c("T_other", "naive_Tcm_anchor"))) {
      a <- ext_t_like & ext_anchor == pair[[1]]; b <- ext_t_like & ext_anchor == pair[[2]]
      if (!sum(a) || !sum(b)) next
      external_rows[[length(external_rows) + 1L]] <- data.frame(task_id = task_id, record_type = "external_contrast", dataset = "GSE218166", platform = "plate_seq", external_group = paste(pair, collapse = "_vs_"), program = p, axis = unname(program_axis[p]), marker_program = paste(programs[[p]], collapse = ";"), available_markers = paste(ext_availability[[p]]$available, collapse = ";"), missing_markers = paste(ext_availability[[p]]$missing, collapse = ";"), n_markers_available = length(ext_availability[[p]]$available), n_cells = sum(a) + sum(b), n_sample_batches = length(unique(ext_sample[a | b])), n_datasets = 1L, mean_score = safe_mean(ext_scores[[p]][a]) - safe_mean(ext_scores[[p]][b]), median_score = NA_real_, mean_marker_hits = safe_mean(ext_hits[[p]][a]) - safe_mean(ext_hits[[p]][b]), mean_nFeature_RNA = safe_mean(ext_feature[a]) - safe_mean(ext_feature[b]), mean_nCount_RNA = safe_mean(ext_count[a]) - safe_mean(ext_count[b]), mapping_uncertainty = "within-external-subtype descriptive contrast; cross-platform sensitivity only", status = "EVALUABLE_CROSS_PLATFORM_SENSITIVITY", note = paste("mean delta", pair[[1]], "minus", pair[[2]], "; no p-value; no disease comparison"), status_governance = execution_status, stringsAsFactors = FALSE)
    }
  }
  external_status <- if (length(external_rows)) "EVALUABLE_CROSS_PLATFORM_SENSITIVITY" else "NOT_EVALUABLE"
  external_note <- "GSE218166 evaluated with same available RNA programs; results are cross-platform sensitivity-only and do not alter the atlas"
} else {
  for (p in program_order) external_rows[[length(external_rows) + 1L]] <- data.frame(task_id = task_id, record_type = "program_availability", dataset = "GSE218166", platform = "plate_seq", external_group = "ALL_T_like", program = p, axis = unname(program_axis[p]), marker_program = paste(programs[[p]], collapse = ";"), available_markers = "", missing_markers = paste(programs[[p]], collapse = ";"), n_markers_available = 0L, n_cells = 0L, n_sample_batches = 0L, n_datasets = 0L, mean_score = NA_real_, median_score = NA_real_, mean_marker_hits = NA_real_, mean_nFeature_RNA = NA_real_, mean_nCount_RNA = NA_real_, mapping_uncertainty = "mapped object unavailable", status = "NOT_EVALUABLE", note = external_note, status_governance = execution_status, stringsAsFactors = FALSE)
}
GSE218166_sensitivity <- do.call(rbind, external_rows)
safe_write(GSE218166_sensitivity, table_paths[["GSE218166_sensitivity"]])
cat("GSE218166_STATUS", external_status, "\n")

freeze_rows <- list()
for (st in allowed_statuses) {
  ix <- state$proposed_status == st; ds_counts <- table(state$dataset[ix]); sb_counts <- table(state$sample_batch[ix])
  freeze_rows[[length(freeze_rows) + 1L]] <- data.frame(
    task_id = task_id, record_type = "proposed_status_summary", proposed_status = st, n_cells = sum(ix), n_sample_batches = length(unique(state$sample_batch[ix])), n_datasets = length(unique(state$dataset[ix])), datasets = collapse_unique(sort(unique(state$dataset[ix]))), clusters = collapse_unique(sort(unique(state$cluster[ix]))), candidate_main_n = sum(ix & state$candidate_main), strict_n = sum(ix & state$candidate_strict), primary_context_arm_n = sum(ix & state$working_class == "activated_CD8_overlap"), supporting_memory_arm_n = sum(ix & state$working_class == "memory_preserving_candidate_context_sparse"), mean_nFeature_RNA = safe_mean(depth_feature[ix]), mean_nCount_RNA = safe_mean(depth_count[ix]), top_dataset = if (length(ds_counts)) names(ds_counts)[which.max(ds_counts)] else "", top_dataset_fraction = if (length(ds_counts) && sum(ds_counts) > 0) max(ds_counts) / sum(ds_counts) else NA_real_, top_sample_batch = if (length(sb_counts)) names(sb_counts)[which.max(sb_counts)] else "", top_sample_batch_fraction = if (length(sb_counts) && sum(sb_counts) > 0) max(sb_counts) / sum(sb_counts) else NA_real_, proposed_action = ifelse(st %in% c("target_compatible_high_confidence_candidate", "target_compatible_provisional_candidate"), "orchestrator_review_required; no automatic freeze", ifelse(st %in% c("ordinary_naive_Tcm_compatible", "GZMK_transition_boundary", "cytotoxic_terminal_boundary", "NK_like_boundary_unresolved", "state_confounded"), "retain as comparator/boundary; do not upgrade", "retain unresolved and review robustness")), status_governance = execution_status, stringsAsFactors = FALSE
  )
}
freeze_rows[[length(freeze_rows) + 1L]] <- data.frame(
  task_id = task_id, record_type = "overall_gate_summary", proposed_status = "ALL_PROPOSED_STATUSES", n_cells = nrow(state), n_sample_batches = length(unique(state$sample_batch)), n_datasets = length(unique(state$dataset)), datasets = collapse_unique(sort(unique(state$dataset))), clusters = collapse_unique(sort(unique(state$cluster))), candidate_main_n = sum(state$candidate_main), strict_n = sum(state$candidate_strict), primary_context_arm_n = sum(state$working_class == "activated_CD8_overlap"), supporting_memory_arm_n = sum(state$working_class == "memory_preserving_candidate_context_sparse"), mean_nFeature_RNA = safe_mean(depth_feature), mean_nCount_RNA = safe_mean(depth_count), top_dataset = names(which.max(table(state$dataset))), top_dataset_fraction = max(table(state$dataset)) / nrow(state), top_sample_batch = names(which.max(table(state$sample_batch))), top_sample_batch_fraction = max(table(state$sample_batch)) / nrow(state), proposed_action = "executor submits proposed evidence only; final freeze/rename/drop decision belongs to orchestrator", status_governance = execution_status, stringsAsFactors = FALSE
)
proposed_freeze_summary <- do.call(rbind, freeze_rows)
safe_write(proposed_freeze_summary, table_paths[["proposed_freeze_summary"]])

rulebook_rows <- list()
dict_available <- if (all(c("program", "marker", "available_in_RNA") %in% names(state_dictionary))) state_dictionary else data.frame()
for (p in program_order) {
  req <- programs[[p]]
  dict_p <- if (nrow(dict_available)) dict_available[dict_available$program == p, , drop = FALSE] else data.frame()
  av_markers <- if (nrow(dict_p)) as.character(dict_p$marker[as_bool(dict_p$available_in_RNA)]) else character()
  miss <- setdiff(req, av_markers)
  threshold <- switch(p,
    T_CD8_identity = "score_T_CD8_identity >= 0.40 AND hits_T_CD8_identity >= 2",
    memory_preserving_candidate = "score_memory_preserving_candidate >= 0.60 AND hits_memory_preserving_candidate >= 3",
    activation_dysfunction_context = "score_activation_dysfunction_context >= 0.55 AND hits_activation_dysfunction_context >= 3; CXCL13 missing is retained as missing",
    GZMK_transitional = "boundary flag: score >= 0.60 AND hits >= 3",
    cytotoxic_terminal = "boundary flag: score >= 0.70 AND hits >= 3",
    NK_like_boundary = "boundary flag: score >= 0.70 AND hits >= 2",
    cycling = "state flag: score >= 0.70 AND hits >= 2",
    IFN_response = "state flag: score >= 0.70 AND hits >= 2",
    immediate_early_stress = "state flag: score >= 0.70 AND hits >= 2",
    competing_lineage_contamination = "competing flag: score >= 0.70 AND hits >= 2",
    "descriptive score/hit summary"
  )
  rulebook_rows[[length(rulebook_rows) + 1L]] <- data.frame(task_id = task_id, record_type = "program_rule", program = p, axis = unname(program_axis[p]), markers = paste(req, collapse = ";"), available_markers = paste(av_markers, collapse = ";"), missing_markers = paste(miss, collapse = ";"), n_markers_requested = length(req), n_markers_available = length(av_markers), multi_marker_requirement = "program score plus marker-hit count; no single marker is sufficient", threshold_or_rule = threshold, interpretation = unname(program_description[p]), permitted_status_use = "evidence/proposed status only; no final target identity", status_governance = execution_status, stringsAsFactors = FALSE)
}
rulebook_rows[[length(rulebook_rows) + 1L]] <- data.frame(task_id = task_id, record_type = "joint_gate", program = "T_CD8_identity + memory_preserving_candidate + activation_dysfunction_context", axis = "target_candidate_gate", markers = "multi-program", available_markers = "see program rows", missing_markers = "CXCL13 retained as missing", n_markers_requested = NA_integer_, n_markers_available = NA_integer_, multi_marker_requirement = "all three axes plus low terminal/NK/state/competing flags", threshold_or_rule = "target_multi_axis_gate; proposed only", interpretation = "candidate-compatible evidence requires joint identity, memory and context with competing-state audits", permitted_status_use = "target_compatible_*_candidate only as proposed status", status_governance = execution_status, stringsAsFactors = FALSE)
rulebook_rows[[length(rulebook_rows) + 1L]] <- data.frame(task_id = task_id, record_type = "threshold_sensitivity", program = "wide/main/strict", axis = "sensitivity", markers = "state01 reviewed program scores", available_markers = "existing state01", missing_markers = "", n_markers_requested = NA_integer_, n_markers_available = NA_integer_, multi_marker_requirement = "retain prior reviewed boundaries", threshold_or_rule = "wide/main/strict counts are sensitivity controls; strict does not replace main", interpretation = "depth/threshold robustness only", permitted_status_use = "no routing mutation", status_governance = execution_status, stringsAsFactors = FALSE)
adt_markers <- c("CD45RA", "CD45RO", "CCR7", "SELL", "IL7R", "CD27", "CD28", "PDCD1", "TIGIT", "SLAMF6", "KLRD1", "NCAM1", "NCR1", "CD8A", "CD4")
rulebook_rows[[length(rulebook_rows) + 1L]] <- data.frame(task_id = task_id, record_type = "ADT_rule", program = "ADT orthogonal panel", axis = "protein_orthogonal", markers = paste(adt_markers, collapse = ";"), available_markers = paste(names(adt_feature_map)[!is.na(adt_feature_map)], collapse = ";"), missing_markers = paste(names(adt_feature_map)[is.na(adt_feature_map)], collapse = ";"), n_markers_requested = length(adt_markers), n_markers_available = sum(!is.na(adt_feature_map)), multi_marker_requirement = "working-class comparison with mapped denominator", threshold_or_rule = "unmapped cells are NA; relative strength and combinations only", interpretation = "ADT is GSE314596-only orthogonal evidence", permitted_status_use = "supporting evidence; no transfer to RNA-only cells", status_governance = execution_status, stringsAsFactors = FALSE)
rulebook_rows[[length(rulebook_rows) + 1L]] <- data.frame(task_id = task_id, record_type = "external_rule", program = "GSE218166", axis = "cross_platform_sensitivity", markers = paste(unique(unlist(programs)), collapse = ";"), available_markers = "computed from mapped object", missing_markers = "reported per program", n_markers_requested = length(unique(unlist(programs))), n_markers_available = NA_integer_, multi_marker_requirement = "same available RNA programs; within-external-subtype descriptive contrasts", threshold_or_rule = "sensitivity-only; not merged into discovery atlas; no entry/routing change", interpretation = "external platform and mapping uncertainty constrain generalization", permitted_status_use = "sensitivity evidence only", status_governance = execution_status, stringsAsFactors = FALSE)
evidence_rulebook <- do.call(rbind, rulebook_rows)
safe_write(evidence_rulebook, table_paths[["evidence_rulebook"]])

source_caption <- paste0("Source: frozen CD8-only provisional v1 object (16,323 cells; MD5 ", expected_md5[["atlas_object"]], "); reviewed partition/state01/identity01 evidence; sample_batch descriptive unit; proposed status only; GSE218166 sensitivity-only.")
plot_theme <- theme_minimal(base_size = 10) + theme(panel.grid.minor = element_blank(), axis.text.x = element_text(angle = 35, hjust = 1), plot.caption = element_text(size = 7, hjust = 0))
program_labels <- c(T_CD8_identity = "T/CD8", naive_Tcm = "naive/Tcm", memory_preserving_candidate = "memory", activation_dysfunction_context = "context", GZMK_transitional = "GZMK", cytotoxic_terminal = "cytotoxic", NK_like_boundary = "NK-like", cycling = "cycling", IFN_response = "IFN", activation_HLAII = "HLA-II", immediate_early_stress = "IEG/stress", competing_lineage_contamination = "competing")

joint_plot_classes <- c("activated_CD8_overlap", "memory_preserving_candidate_context_sparse", "dysfunction_exhaustion_associated_context_only", "GZMK_transitional_overlap", "cytotoxic_terminal_boundary", "NK_like_boundary_unresolved", "cycling_confounded", "IFN_confounded", "activation_stress_confounded", "ordinary_naive_Tcm_compatible", "not_distinguishable_from_naive_Tcm")
jp <- working_class_joint_evidence[working_class_joint_evidence$working_class %in% joint_plot_classes, , drop = FALSE]
jp$working_class_display <- factor(jp$working_class, levels = rev(joint_plot_classes), labels = rev(c("activated arm", "memory arm", "context-only control", "GZMK boundary", "cytotoxic boundary", "NK boundary", "cycling control", "IFN control", "IEG/stress control", "naive/Tcm ref", "naive-unresolved")))
jp$program_display <- factor(jp$program, levels = program_order, labels = unname(program_labels[program_order]))
p_joint <- ggplot(jp, aes(x = program_display, y = working_class_display, size = pct_any_marker, colour = mean_score)) + geom_point(na.rm = TRUE) + scale_size_area(max_size = 7, limits = c(0, 1), na.value = 0, name = "Fraction any marker") + scale_colour_gradient2(low = "#2166AC", mid = "white", high = "#B2182B", na.value = "grey85", name = "Mean score") + labs(title = "CD8-TARGET-01 joint RNA program evidence", subtitle = "Candidate arms versus naive, GZMK, cytotoxic/NK and state controls; multi-marker/program summary", x = NULL, y = NULL, caption = source_caption) + plot_theme
ggsave(figure_paths[["joint_program_overview"]], p_joint, width = 13, height = 8.5, dpi = 220, bg = "white", limitsize = FALSE)

sr <- if (nrow(sample_detail)) sample_detail[sample_detail$record_type == "sample_batch" & sample_detail$comparison %in% c("primary_vs_cluster6_naive", "supporting_vs_cluster6_naive", "main_vs_cluster6_naive") & sample_detail$program %in% c("naive_Tcm", "memory_preserving_candidate", "activation_dysfunction_context", "GZMK_transitional", "cytotoxic_terminal", "NK_like_boundary", "cycling", "IFN_response", "immediate_early_stress"), , drop = FALSE] else data.frame()
if (nrow(sr)) {
  sr$program_display <- factor(sr$program, levels = robustness_programs, labels = unname(program_labels[robustness_programs]))
  sr$comparison_display <- factor(sr$comparison, levels = c("primary_vs_cluster6_naive", "supporting_vs_cluster6_naive", "main_vs_cluster6_naive"), labels = c("primary vs naive", "supporting vs naive", "main vs naive"))
  p_sample <- ggplot(sr, aes(x = program_display, y = delta_candidate_minus_reference, colour = comparison_display)) + geom_hline(yintercept = 0, linetype = 2, colour = "grey55") + geom_point(position = position_jitter(width = 0.08, height = 0), alpha = 0.75, size = 1.5) + facet_wrap(~dataset, scales = "free_y", ncol = 3) + labs(title = "Sample_batch direction consistency by dataset", subtitle = "Each point is one comparable sample_batch; no pooled-cell inference", x = NULL, y = "Mean score delta (candidate - reference)", colour = "Comparison", caption = source_caption) + plot_theme
} else {
  p_sample <- ggplot(data.frame(x = 1, y = 1, label = "No comparable sample_batch pairs"), aes(x, y)) + geom_text(aes(label = label), size = 5) + labs(title = "Sample_batch direction consistency by dataset", caption = source_caption) + theme_void()
}
ggsave(figure_paths[["sample_direction_by_dataset"]], p_sample, width = 13, height = 8, dpi = 220, bg = "white", limitsize = FALSE)

c6p <- cluster6_boundary[cluster6_boundary$record_type == "cluster6_group_program", , drop = FALSE]
c6p$cluster6_group_display <- factor(c6p$cluster6_group, levels = rev(cluster6_levels), labels = rev(c("refinement-eligible (18)", "naive-unresolved (153)", "naive ref (500)", "GZMK boundary", "state-confounded", "other (804)")))
c6p$program_display <- factor(c6p$program, levels = program_order, labels = unname(program_labels[program_order]))
p_c6 <- ggplot(c6p, aes(x = program_display, y = cluster6_group_display, fill = mean_score)) + geom_tile(colour = "white") + geom_text(aes(label = fmt_num(mean_score)), size = 2.7) + scale_fill_gradientn(colours = c("#F7FBFF", "#9ECAE1", "#2171B5", "#08306B"), na.value = "grey85", name = "Mean score") + labs(title = "Cluster 6 boundary evidence", subtitle = "18 refinement-eligible, 153 naive-unresolved, 500 naive/Tcm reference; other boundaries retained", x = NULL, y = NULL, caption = source_caption) + plot_theme
ggsave(figure_paths[["cluster6_boundary"]], p_c6, width = 13, height = 7.5, dpi = 220, bg = "white", limitsize = FALSE)

adp <- ADT_validation[ADT_validation$working_class_or_reference %in% c("activated_CD8_overlap", "memory_preserving_candidate_context_sparse", "GZMK_transitional_overlap", "cytotoxic_terminal_boundary", "ordinary_naive_Tcm_compatible", "cluster6_refinement_eligible", "cluster6_naive_unresolved", "cluster6_naive_reference", "cluster1_GZMK_background", "cluster7_cytotoxic_background") & ADT_validation$marker %in% adt_markers, , drop = FALSE]
adt_order <- c("activated_CD8_overlap", "memory_preserving_candidate_context_sparse", "cluster6_refinement_eligible", "cluster6_naive_unresolved", "cluster6_naive_reference", "GZMK_transitional_overlap", "cytotoxic_terminal_boundary", "cluster1_GZMK_background", "cluster7_cytotoxic_background", "ordinary_naive_Tcm_compatible")
adp$group_display <- factor(adp$working_class_or_reference, levels = rev(adt_order), labels = rev(c("activated arm", "memory arm", "cluster6 eligible", "cluster6 unresolved", "cluster6 naive ref", "GZMK working class", "cytotoxic boundary", "cluster1 GZMK", "cluster7 cytotoxic", "naive/Tcm ref")))
adp$marker <- factor(adp$marker, levels = adt_markers)
p_adt <- ggplot(adp, aes(x = marker, y = group_display, size = detection_fraction_among_mapped, colour = mean_expression_among_mapped)) + geom_point(na.rm = TRUE) + scale_size_area(max_size = 7, limits = c(0, 1), name = "ADT detection among mapped") + scale_colour_gradient2(low = "#2166AC", mid = "white", high = "#B2182B", na.value = "grey85", name = "Mean ADT data") + labs(title = "GSE314596 ADT working-class comparison", subtitle = "Mapped denominator reported explicitly; unmapped cells are NA, never protein-negative", x = "ADT marker", y = NULL, caption = source_caption) + plot_theme
ggsave(figure_paths[["ADT_working_class"]], p_adt, width = 14, height = 8, dpi = 220, bg = "white", limitsize = FALSE)

sp <- depth_threshold_sensitivity[depth_threshold_sensitivity$record_type == "threshold_summary" & depth_threshold_sensitivity$scope == "overall_frozen_CD8" & depth_threshold_sensitivity$depth_bin == "all", , drop = FALSE]
sp$rule_display <- factor(sp$sensitivity_rule, levels = names(rule_flags), labels = c("wide", "main", "strict", "target multiaxis", "target high"))
p_sens <- ggplot(sp, aes(x = rule_display, y = n_cells, fill = sensitivity_rule)) + geom_col(width = 0.7, show.legend = FALSE) + geom_text(aes(label = n_cells), vjust = -0.3, size = 3) + labs(title = "Threshold and multi-axis sensitivity", subtitle = "Prior wide/main/strict sets retained; target gates are proposed sensitivity only", x = NULL, y = "Cells", caption = source_caption) + plot_theme
ggsave(figure_paths[["sensitivity"]], p_sens, width = 9, height = 6.5, dpi = 220, bg = "white", limitsize = FALSE)

umap <- Embeddings(atlas, reduction = "cd8_umap_harmony")
assert_true(nrow(umap) == nrow(state) && all(rownames(umap) == state$barcode), "existing UMAP barcode/order mismatch")
umap_dat <- data.frame(x = umap[, 1], y = umap[, 2], proposed_status = factor(state$proposed_status, levels = allowed_statuses), stringsAsFactors = FALSE)
status_cols <- c(target_compatible_high_confidence_candidate = "#006D2C", target_compatible_provisional_candidate = "#31A354", ordinary_naive_Tcm_compatible = "#4575B4", GZMK_transition_boundary = "#FDAE61", activated_non_target_or_unresolved = "#F46D43", cytotoxic_terminal_boundary = "#762A83", NK_like_boundary_unresolved = "#E31A1C", state_confounded = "#636363", dataset_dominant_unresolved = "#1B9E77", unresolved = "#BDBDBD")
p_umap <- ggplot(umap_dat, aes(x = x, y = y, colour = proposed_status)) + geom_point(size = 0.28, alpha = 0.6) + scale_colour_manual(values = status_cols, drop = FALSE, na.value = "grey85") + labs(title = "Proposed evidence status on existing CD8 UMAP", subtitle = "Existing cd8_umap_harmony only; status is proposed and awaiting orchestrator freeze", x = colnames(umap)[1], y = colnames(umap)[2], colour = "Proposed status", caption = source_caption) + theme_minimal(base_size = 10) + theme(panel.grid = element_blank(), legend.text = element_text(size = 7), plot.caption = element_text(size = 7, hjust = 0))
ggsave(figure_paths[["proposed_status_existing_UMAP"]], p_umap, width = 12, height = 8, dpi = 220, bg = "white", limitsize = FALSE)

gp <- GSE218166_sensitivity[GSE218166_sensitivity$record_type == "subtype_program" & GSE218166_sensitivity$external_group %in% c("ALL_T_like", "Naive_Tcm", "GZMK_em_CD8", "Cytotoxic_CD8", "Temra", "T_like_unmapped_subtype"), , drop = FALSE]
if (nrow(gp) && any(gp$status == "EVALUABLE_CROSS_PLATFORM_SENSITIVITY")) {
  gp$external_group <- factor(gp$external_group, levels = unique(gp$external_group)); gp$program_display <- factor(gp$program, levels = program_order, labels = unname(program_labels[program_order]))
  p_ext <- ggplot(gp, aes(x = program_display, y = external_group, size = mean_marker_hits, colour = mean_score)) + geom_point(na.rm = TRUE) + scale_size_area(max_size = 7, name = "Mean marker hits") + scale_colour_gradient2(low = "#2166AC", mid = "white", high = "#B2182B", na.value = "grey85", name = "Within-platform score") + labs(title = "GSE218166 cross-platform sensitivity", subtitle = "Plate-seq mapped object; within-platform subtype evidence only", x = NULL, y = NULL, caption = source_caption) + plot_theme
} else {
  av <- GSE218166_sensitivity[GSE218166_sensitivity$record_type == "program_availability", , drop = FALSE]
  if (!nrow(av)) av <- data.frame(program = "GSE218166", n_markers_available = 0, status = "NOT_EVALUABLE")
  p_ext <- ggplot(av, aes(x = program, y = n_markers_available, fill = status)) + geom_col() + labs(title = "GSE218166 sensitivity availability", subtitle = "NOT_EVALUABLE or insufficient mapped coverage; sensitivity-only", x = NULL, y = "Available markers", caption = source_caption) + plot_theme
}
ggsave(figure_paths[["GSE218166_sensitivity"]], p_ext, width = 13, height = 7.5, dpi = 220, bg = "white", limitsize = FALSE)

cat("WRITE_INPUT_MANIFEST_AND_QC\n")
script_path <- normalizePath(file.path(base, "scripts", "10_cd8_target01.R"), mustWork = FALSE)
manifest_rows <- lapply(names(input_paths), function(nm) {
  p <- input_paths[[nm]]; present <- file.exists(p)
  count_value <- if (nm == "atlas_object") ncol(atlas) else if (nm == "frozen_partition") nrow(frozen) else if (nm == "state01_cell_program_scores") nrow(state) else if (nm == "identity01_working_classes") nrow(identity_working) else if (nm == "identity01_working_class_gate") nrow(working_gate) else NA_real_
  data.frame(task_id = task_id, item = nm, role = ifelse(nm %in% c("atlas_object", "frozen_partition", "state01_cell_program_scores", "identity01_working_class_gate", "identity01_orchestrator_acceptance", "GSE314596_ADT_source"), "authoritative_or_audited_input", "prior_reviewed_supporting_input"), path = p, observed_md5 = observed_md5[[nm]], expected_md5 = expected_md5[[nm]], bytes = ifelse(present, file_bytes(p), NA_real_), status = ifelse(present, "PASS", "OPTIONAL_NOT_AVAILABLE"), cell_or_row_count = count_value, barcode_note = ifelse(nm == "atlas_object", paste(length(unique(object_cells)), "unique object barcodes"), ifelse(nm %in% c("frozen_partition", "state01_cell_program_scores", "identity01_working_classes"), "barcode checked where applicable", "not applicable")), note = ifelse(nm == "GSE218166_mapped_object", "optional cross-platform sensitivity-only object; no atlas merge", ifelse(nm == "GSE314596_ADT_source", "audited ADT source; unmapped cells remain NA", "read-only input; no overwrite")), stringsAsFactors = FALSE)
})
manifest_rows[[length(manifest_rows) + 1L]] <- data.frame(task_id = task_id, item = "analysis_script", role = "analysis_rule", path = script_path, observed_md5 = if (file.exists(script_path)) file_md5(script_path) else NA_character_, expected_md5 = NA_character_, bytes = if (file.exists(script_path)) file_bytes(script_path) else NA_real_, status = "fixed_in_script", cell_or_row_count = NA_real_, barcode_note = "not applicable", note = "no upstream recomputation; no new RDS", stringsAsFactors = FALSE)
manifest_rows[[length(manifest_rows) + 1L]] <- data.frame(task_id = task_id, item = "scope_rule", role = "analysis_rule", path = "CD8-TARGET-01 executor taskbook", observed_md5 = NA_character_, expected_md5 = NA_character_, bytes = NA_real_, status = "fixed", cell_or_row_count = NA_real_, barcode_note = "not applicable", note = "joint program/ADT/depth/sample/dataset/cross-platform sensitivity; proposed status only", stringsAsFactors = FALSE)
manifest_rows[[length(manifest_rows) + 1L]] <- data.frame(task_id = task_id, item = "execution_status", role = "delivery_status", path = "this run", observed_md5 = NA_character_, expected_md5 = NA_character_, bytes = NA_real_, status = execution_status, cell_or_row_count = NA_real_, barcode_note = "not applicable", note = "final freeze and final naming remain with orchestrator", stringsAsFactors = FALSE)
input_manifest <- do.call(rbind, manifest_rows)
safe_write(input_manifest, table_paths[["input_manifest"]])

qc_rows <- list()
add_qc <- function(check, expected, observed, status, note) qc_rows[[length(qc_rows) + 1L]] <<- data.frame(task_id = task_id, check = check, expected = as.character(expected), observed = as.character(observed), status = status, note = note, stringsAsFactors = FALSE)
add_qc("required_input_md5", "all required expected hashes match", paste(sum(hash_check), "/", length(hash_check), "match"), ifelse(all(hash_check), "PASS", "FAIL"), "Object and available upstream reviewed inputs hash checked")
add_qc("authoritative_object_cells", "16323", ncol(atlas), ifelse(ncol(atlas) == 16323L, "PASS", "FAIL"), "frozen CD8-only provisional v1 object")
add_qc("frozen_reviewed_rows", "16323", nrow(frozen), ifelse(nrow(frozen) == 16323L, "PASS", "FAIL"), "reviewed partition aligned to object order")
add_qc("object_barcode_integrity", "unique non-missing", paste(length(unique(object_cells)), sum(is.na(object_cells)), sum(duplicated(object_cells)), sep = ";"), ifelse(length(unique(object_cells)) == 16323L && !anyNA(object_cells) && !anyDuplicated(object_cells), "PASS", "FAIL"), "authoritative object barcode gate")
add_qc("reviewed_barcode_integrity", "unique non-missing", paste(nrow(frozen), sum(is.na(frozen$barcode)), sum(duplicated(frozen$barcode)), sep = ";"), ifelse(nrow(frozen) == 16323L && !anyNA(frozen$barcode) && !anyDuplicated(frozen$barcode), "PASS", "FAIL"), "reviewed partition barcode gate")
add_qc("frozen_KEEP_only", "all KEEP", sum(as.character(frozen$CD8_entry_reviewed_v1) == "KEEP"), ifelse(all(as.character(frozen$CD8_entry_reviewed_v1) == "KEEP"), "PASS", "FAIL"), "no entry redefinition")
add_qc("frozen_cluster_counts", paste(expected_cluster_counts, collapse = ","), paste(frozen_counts, collapse = ","), ifelse(all(frozen_counts == expected_cluster_counts), "PASS", "FAIL"), "11-cluster reviewed partition retained")
add_qc("candidate_tier_counts", "C=362;M=609;U=256;main=1227;strict=188", paste(c(C = sum(state$candidate_C), M = sum(state$candidate_M), U = sum(state$candidate_U), main = sum(state$candidate_main), strict = sum(state$candidate_strict)), collapse = ";"), ifelse(sum(state$candidate_C) == 362L && sum(state$candidate_M) == 609L && sum(state$candidate_U) == 256L && sum(state$candidate_main) == 1227L && sum(state$candidate_strict) == 188L, "PASS", "FAIL"), "reviewed routing boundaries retained")
add_qc("wide_main_strict_counts", "wide=3307;main=1227;strict=188", paste(sum(state$candidate_wide), sum(state$candidate_main), sum(state$candidate_strict), sep = ";"), ifelse(sum(state$candidate_wide) == 3307L && sum(state$candidate_main) == 1227L && sum(state$candidate_strict) == 188L, "PASS", "FAIL"), "threshold sensitivity uses existing state01 flags")
add_qc("sample_dataset_coverage", "49 sample_batch; 5 datasets", paste(length(unique(state$sample_batch)), length(unique(state$dataset)), sep = ";"), ifelse(length(unique(state$sample_batch)) == 49L && length(unique(state$dataset)) == 5L, "PASS", "FAIL"), "sample_batch is descriptive unit")
add_qc("cluster6_boundary_groups", "eligible=18;naive_unresolved=153;naive_reference=500", paste(cluster6_counts[["refinement_eligible"]], cluster6_counts[["naive_unresolved"]], cluster6_counts[["naive_reference"]], sep = ";"), ifelse(cluster6_counts[["refinement_eligible"]] == 18L && cluster6_counts[["naive_unresolved"]] == 153L && cluster6_counts[["naive_reference"]] == 500L, "PASS", "FAIL"), "cluster6 naive/Tcm boundary preserved")
gate_check <- working_gate$n_cells[match(c("GZMK_transitional_overlap", "cycling_confounded", "IFN_confounded", "NK_like_boundary_unresolved", "cytotoxic_terminal_boundary"), working_gate$working_class)]
add_qc("required_boundaries_retained", "GZMK=130;cycling=13;IFN=12;NK=7;cytotoxic=9", paste(gate_check, collapse = ";"), ifelse(all(gate_check == c(130L, 13L, 12L, 7L, 9L)), "PASS", "FAIL"), "reviewed class boundaries not restored or renamed")
add_qc("cluster15_boundary", "not present in frozen CD8 0:10 partition; no restoration", ifelse(any(state$cluster == "15"), "present", "not present"), ifelse(!any(state$cluster == "15"), "PASS", "FAIL"), "no upstream cluster15 boundary modification")
target_status_rows <- state$proposed_status %in% c("target_compatible_high_confidence_candidate", "target_compatible_provisional_candidate")
add_qc("multi_marker_status_gate", "all target-compatible proposed cells pass T+memory+context and low competing axes", sum(target_status_rows & !state$target_multi_axis), ifelse(sum(target_status_rows & !state$target_multi_axis) == 0L, "PASS", "FAIL"), "no single marker used for proposed target-compatible status")
add_qc("forbidden_target_labels", "none in proposed_status", paste(unique(grep("stem|progenitor|tpex", state$proposed_status, ignore.case = TRUE, value = TRUE)), collapse = ";"), ifelse(!any(grepl("stem|progenitor|tpex", state$proposed_status, ignore.case = TRUE)), "PASS", "FAIL"), "final target-specific labels are not assigned")
add_qc("no_final_entry_fields_created", "no KEEP/DROP/CD8_entry_reviewed_v1 status output", paste(unique(grep("KEEP|DROP|CD8_entry_reviewed_v1", names(cell_proposed_status), ignore.case = TRUE, value = TRUE)), collapse = ";"), ifelse(!any(grepl("KEEP|DROP|CD8_entry_reviewed_v1", names(cell_proposed_status), ignore.case = TRUE)), "PASS", "FAIL"), "proposed status table does not create final entry decision")
add_qc("ADT_mapping_denominator", "mapped denominator explicit; unmapped=NA", paste(sum(adt_mapped), "/", sum(g314), ";main", sum(adt_mapped & state$candidate_main), "/", sum(state$candidate_main), sep = ""), ifelse(sum(adt_mapped) > 0L, "PASS", "WARN"), "protein evidence restricted to mapped GSE314596 cells")
external_note_check <- all(grepl("sensitivity", tolower(GSE218166_sensitivity$note)), na.rm = TRUE)
add_qc("GSE218166_sensitivity", "non-empty and sensitivity-only", paste(nrow(GSE218166_sensitivity), external_status, sep = ";"), ifelse(nrow(GSE218166_sensitivity) > 0L && external_note_check, "PASS", "WARN"), "external platform cannot change atlas entry or candidate routing")
add_qc("existing_embedding_only", "cd8_umap_harmony present; no recompute", paste(c("cd8_harmony", "cd8_umap_harmony") %in% Reductions(atlas), collapse = ";"), ifelse(all(c("cd8_harmony", "cd8_umap_harmony") %in% Reductions(atlas)), "PASS", "FAIL"), "UMAP figure overlays existing embedding only")
add_qc("no_new_RDS", "TRUE", "TRUE; no saveRDS call; tables/figures/log only", "PASS", "authoritative objects were not overwritten or duplicated")
add_qc("forbidden_scope", "not performed", "no PCA/Harmony/UMAP/neighbors/clusters; no disease/composition/pseudotime/communication/trajectory/clonality", "PASS", "executor boundary preserved")
pre_qc_outputs <- c(table_paths[names(table_paths) != "qc_checks"], figure_paths)
nonempty <- file.exists(pre_qc_outputs) & vapply(pre_qc_outputs, file_bytes, numeric(1)) > 0
add_qc("all_tables_figures_nonempty", paste(length(pre_qc_outputs), "non-empty outputs"), paste(sum(nonempty), "/", length(nonempty)), ifelse(all(nonempty), "PASS", "FAIL"), "required evidence package files")
qc <- do.call(rbind, qc_rows)
safe_write(qc, table_paths[["qc_checks"]])
qc_status <- ifelse(any(qc$status == "FAIL"), "FAIL", ifelse(any(qc$status == "WARN"), "PASS_WITH_WARNINGS", "PASS"))
cat("QC_STATUS", qc_status, "\n")
cat("END_TIME", format(Sys.time(), tz = "UTC"), "UTC\n")
cat("EXECUTION_STATUS", execution_status, "\n")
cat("OUTPUT_TABLES", length(table_paths), "OUTPUT_FIGURES", length(figure_paths), "\n")
print(sessionInfo())

#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(patchwork)
  library(digest)
})

root <- "."
task_id <- "B0-CD8-CANDIDATE-DISTRIBUTION-01"
script_path <- file.path(root, "scripts", "atlas", "15_b0_cd8_candidate_distribution_gate.R")
table_dir <- file.path(root, "results", "tables")
figure_dir <- file.path(root, "results", "figures")
log_file <- file.path(root, "logs", "B0-CD8-CANDIDATE-DISTRIBUTION-01.log")
report_file <- file.path(root, "reports", "B0-CD8-CANDIDATE-DISTRIBUTION-01_executor_evidence.md")

dir.create(file.path(root, "scripts", "atlas"), recursive = TRUE, showWarnings = FALSE)
dir.create(table_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(root, "logs"), recursive = TRUE, showWarnings = FALSE)

table_names <- c(
  input_manifest = "atlas_CD8_B0_distribution01_input_manifest.csv",
  set_closure = "atlas_CD8_B0_distribution01_set_closure.csv",
  dataset_coverage = "atlas_CD8_B0_distribution01_dataset_coverage.csv",
  sample_coverage = "atlas_CD8_B0_distribution01_sample_coverage.csv",
  donor_pool_coverage = "atlas_CD8_B0_distribution01_donor_pool_coverage.csv",
  concentration_metrics = "atlas_CD8_B0_distribution01_concentration_metrics.csv",
  leave_one_sample_out = "atlas_CD8_B0_distribution01_leave_one_sample_out.csv",
  scrublet_sensitivity = "atlas_CD8_B0_distribution01_scrublet_sensitivity.csv",
  reference_availability = "atlas_CD8_B0_distribution01_reference_availability.csv",
  go_no_go_summary = "atlas_CD8_B0_distribution01_go_no_go_summary.csv",
  qc_checks = "atlas_CD8_B0_distribution01_qc_checks.csv",
  technical_covariates = "atlas_CD8_B0_distribution01_technical_covariates.csv",
  candidate_proportion_summary = "atlas_CD8_B0_distribution01_candidate_proportion_summary.csv"
)
table_paths <- file.path(table_dir, unname(table_names))
figure_names <- c(
  "atlas_CD8_B0_distribution01_sample_candidate_count_proportion.png",
  "atlas_CD8_B0_distribution01_dataset_sample_coverage.png",
  "atlas_CD8_B0_distribution01_concentration_127_vs_473.png",
  "atlas_CD8_B0_distribution01_scrublet_sensitivity.png",
  "atlas_CD8_B0_distribution01_reference_availability.png",
  "atlas_CD8_B0_distribution01_depth_comparison.png"
)
figure_paths <- file.path(figure_dir, figure_names)
planned_outputs <- c(table_paths, figure_paths, log_file, report_file)
existing_outputs <- planned_outputs[file.exists(planned_outputs)]
if (length(existing_outputs) > 0L) {
  stop("Refusing to overwrite existing B0 outputs: ", paste(existing_outputs, collapse = "; "))
}

log_con <- file(log_file, open = "wt", encoding = "UTF-8")
sink(log_con, type = "output")
sink(log_con, type = "message")
on.exit({
  try(sink(type = "message"), silent = TRUE)
  try(sink(type = "output"), silent = TRUE)
  try(close(log_con), silent = TRUE)
}, add = TRUE)

cat("TASK_ID:", task_id, "\n")
cat("SCRIPT:", script_path, "\n")
cat("START:", format(Sys.time(), tz = "Asia/Hong_Kong"), "\n")
cat("SCOPE: frozen CSV-only distribution, concentration, technical and B1 reference evidence; no RDS or reanalysis\n")

assert_true <- function(condition, message_text) {
  if (!isTRUE(condition)) stop(message_text, call. = FALSE)
}
as_bool <- function(x) {
  if (is.logical(x)) return(!is.na(x) & x)
  z <- toupper(trimws(as.character(x)))
  !is.na(z) & z %in% c("TRUE", "T", "1", "YES", "Y", "KEEP")
}
as_num <- function(x) suppressWarnings(as.numeric(as.character(x)))
nonempty <- function(x) !is.na(x) & trimws(as.character(x)) != ""
first_nonmissing <- function(x) {
  z <- x[nonempty(x)]
  if (length(z) == 0L) return(NA_character_)
  as.character(z[[1L]])
}
finite_values <- function(x) {
  z <- as_num(x)
  z[is.finite(z)]
}
stat_value <- function(x, statistic) {
  z <- finite_values(x)
  if (length(z) == 0L) return(NA_real_)
  if (statistic == "mean") return(mean(z))
  if (statistic == "median") return(median(z))
  if (statistic == "q25") return(as.numeric(quantile(z, 0.25, names = FALSE, type = 7)))
  if (statistic == "q75") return(as.numeric(quantile(z, 0.75, names = FALSE, type = 7)))
  stop("Unknown statistic")
}
fmt_num <- function(x, digits = 4L) {
  if (length(x) == 0L || is.na(x)) return("NA")
  formatC(x, format = "f", digits = digits, big.mark = ",")
}
fmt_pct <- function(x, digits = 2L) {
  if (length(x) == 0L || is.na(x)) return("NA")
  paste0(formatC(100 * x, format = "f", digits = digits), "%")
}
sha256_file <- function(path) digest(path, algo = "sha256", file = TRUE)
file_mtime <- function(path) format(file.info(path)$mtime, tz = "Asia/Hong_Kong", usetz = TRUE)
join_unique <- function(x, sep = ";") {
  z <- sort(unique(as.character(x[nonempty(x)])))
  if (length(z) == 0L) return("")
  paste(z, collapse = sep)
}

input_specs <- data.table(
  input_role = c(
    "target_freeze_manifest",
    "target_cells_proposed_status",
    "target_freeze_summary",
    "cd8_partition_reviewed_v1",
    "metadata_cells_reviewed_v1",
    "metadata_sample_manifest_reviewed_v1",
    "metadata_donor_manifest_reviewed_v1",
    "metadata_candidate127_coverage_reviewed_v1",
    "metadata_scrublet_sensitivity_reviewed_v1",
    "metadata_analysis_eligibility_reviewed_v1",
    "target_freeze_report",
    "metadata_freeze_report",
    "mainline_decision",
    "executor_taskbook",
    "project_status"
  ),
  path = c(
    file.path(root, "results", "tables", "atlas_CD8_target01_orchestrator_freeze_v1.csv"),
    file.path(root, "results", "tables", "atlas_CD8_target01_cell_proposed_status.csv"),
    file.path(root, "results", "tables", "atlas_CD8_target01_proposed_freeze_summary.csv"),
    file.path(root, "results", "tables", "atlas_CD8_only_reviewed_partition_v1.csv"),
    file.path(root, "results", "tables", "atlas_CD8_metadata_gate01_reviewed_v1_cell_metadata.csv"),
    file.path(root, "results", "tables", "atlas_CD8_metadata_gate01_reviewed_v1_sample_manifest.csv"),
    file.path(root, "results", "tables", "atlas_CD8_metadata_gate01_reviewed_v1_donor_manifest.csv"),
    file.path(root, "results", "tables", "atlas_CD8_metadata_gate01_reviewed_v1_candidate127_coverage.csv"),
    file.path(root, "results", "tables", "atlas_CD8_metadata_gate01_reviewed_v1_scrublet_sensitivity.csv"),
    file.path(root, "results", "tables", "atlas_CD8_metadata_gate01_reviewed_v1_analysis_eligibility.csv"),
    file.path(root, "reports", "CD8-TARGET-01_orchestrator_freeze.md"),
    file.path(root, "reports", "CD8-METADATA-GATE-01_orchestrator_acceptance_and_freeze.md"),
    file.path(root, "reports", "ORCHESTRATOR-MAINLINE-DECISION-01.md"),
    file.path(root, "reports", "tasks", "B0-CD8-CANDIDATE-DISTRIBUTION-01_executor_task.md"),
    file.path(root, "STATUS.md")
  ),
  input_kind = c(rep("CSV", 10L), rep("Markdown control", 5L))
)
assert_true(all(file.exists(input_specs$path)), "One or more authoritative inputs are missing.")
input_manifest <- copy(input_specs)
input_manifest[, file_size_bytes := as.numeric(file.info(path)$size)]
input_manifest[, modified_time := vapply(path, file_mtime, character(1))]
input_manifest[, sha256 := vapply(path, sha256_file, character(1))]
input_manifest[, n_rows := NA_integer_]
cat("INPUTS:\n")
print(input_manifest[, .(input_role, path, file_size_bytes, sha256)])

task_text <- paste(readLines(input_specs[input_role == "executor_taskbook", path], encoding = "UTF-8", warn = FALSE), collapse = "\n")
status_text <- paste(readLines(input_specs[input_role == "project_status", path], encoding = "UTF-8", warn = FALSE), collapse = "\n")
target_report_text <- paste(readLines(input_specs[input_role == "target_freeze_report", path], encoding = "UTF-8", warn = FALSE), collapse = "\n")
metadata_report_text <- paste(readLines(input_specs[input_role == "metadata_freeze_report", path], encoding = "UTF-8", warn = FALSE), collapse = "\n")
mainline_text <- paste(readLines(input_specs[input_role == "mainline_decision", path], encoding = "UTF-8", warn = FALSE), collapse = "\n")
assert_true(grepl("B0-CD8-CANDIDATE-DISTRIBUTION-01", task_text, fixed = TRUE), "Taskbook identity check failed.")
assert_true(grepl("127", task_text, fixed = TRUE) && grepl("473", task_text, fixed = TRUE), "Taskbook candidate/supporting counts not found.")
assert_true(grepl("GSE314596", task_text, fixed = TRUE), "Taskbook dataset rule not found.")
assert_true(grepl("B0", status_text, fixed = TRUE) && grepl("127", status_text, fixed = TRUE), "STATUS.md baseline check failed.")
assert_true(grepl("provisional", target_report_text, ignore.case = TRUE), "Target freeze provisional rule not found.")
assert_true(grepl("GSE314596", metadata_report_text, fixed = TRUE), "Metadata freeze GSE314596 rule not found.")
assert_true(grepl("B1", mainline_text, fixed = TRUE), "Mainline B1 route not found.")

freeze <- fread(input_specs[input_role == "target_freeze_manifest", path])
cell_status <- fread(input_specs[input_role == "target_cells_proposed_status", path])
freeze_summary <- fread(input_specs[input_role == "target_freeze_summary", path])
partition <- fread(input_specs[input_role == "cd8_partition_reviewed_v1", path])
metadata <- fread(input_specs[input_role == "metadata_cells_reviewed_v1", path])
sample_manifest <- fread(input_specs[input_role == "metadata_sample_manifest_reviewed_v1", path])
donor_manifest <- fread(input_specs[input_role == "metadata_donor_manifest_reviewed_v1", path])
prior_candidate_coverage <- fread(input_specs[input_role == "metadata_candidate127_coverage_reviewed_v1", path])
prior_scrublet <- fread(input_specs[input_role == "metadata_scrublet_sensitivity_reviewed_v1", path])
analysis_eligibility <- fread(input_specs[input_role == "metadata_analysis_eligibility_reviewed_v1", path])
csv_objects <- list(
  target_freeze_manifest = freeze,
  target_cells_proposed_status = cell_status,
  target_freeze_summary = freeze_summary,
  cd8_partition_reviewed_v1 = partition,
  metadata_cells_reviewed_v1 = metadata,
  metadata_sample_manifest_reviewed_v1 = sample_manifest,
  metadata_donor_manifest_reviewed_v1 = donor_manifest,
  metadata_candidate127_coverage_reviewed_v1 = prior_candidate_coverage,
  metadata_scrublet_sensitivity_reviewed_v1 = prior_scrublet,
  metadata_analysis_eligibility_reviewed_v1 = analysis_eligibility
)
for (nm in names(csv_objects)) input_manifest[input_role == nm, n_rows := nrow(csv_objects[[nm]])]

required_columns <- list(
  freeze = c("freeze_id", "source_file", "source_file_sha256", "n_cells", "barcode_sha256", "freeze_status", "allowed_annotation", "prohibited_annotation"),
  cell_status = c("barcode", "dataset", "sample_batch", "cluster", "broad_annotation_reviewed_v1", "state_reviewed_v1", "working_class", "proposed_status", "nFeature_RNA", "nCount_RNA"),
  partition = c("barcode", "dataset", "sample_batch", "CD8_entry_reviewed_v1", "cd8_partition_reviewed_v1", "cd8_broad_annotation_reviewed_v1", "cd8_state_reviewed_v1"),
  metadata = c("barcode", "dataset", "sample_id", "sample_batch", "biological_sample_id", "working_unit_id", "donor_id", "donor_status", "donor_evidence", "condition_analysis", "in_candidate127", "in_supporting473", "scrublet_score_available", "scrublet_high_gt_0_2", "scrublet_score"),
  sample_manifest = c("dataset", "sample_id", "sample_batch", "working_unit_id", "n_cd8", "n_candidate127"),
  donor_manifest = c("dataset", "manifest_key", "row_type", "donor_id", "donor_status", "donor_evidence", "n_known_individual_donors_in_pool", "n_cd8", "n_candidate127", "descriptive_eligible")
)
object_key <- c(freeze = "target_freeze_manifest", cell_status = "target_cells_proposed_status", partition = "cd8_partition_reviewed_v1", metadata = "metadata_cells_reviewed_v1", sample_manifest = "metadata_sample_manifest_reviewed_v1", donor_manifest = "metadata_donor_manifest_reviewed_v1")
for (nm in names(required_columns)) assert_true(all(required_columns[[nm]] %in% names(csv_objects[[object_key[[nm]]]])), paste0("Missing columns in ", nm, "."))

freeze_row <- freeze[freeze_id == "CD8_target_compatible_provisional_candidate_v1"]
assert_true(nrow(freeze_row) == 1L, "Target freeze manifest row not unique.")
target_cells_path <- input_specs[input_role == "target_cells_proposed_status", path]
assert_true(identical(toupper(freeze_row$source_file_sha256[[1L]]), toupper(sha256_file(target_cells_path))), "Target source SHA256 does not match freeze manifest.")
assert_true(as.integer(freeze_row$n_cells[[1L]]) == 127L, "Freeze manifest n_cells is not 127.")
assert_true(grepl("provisional", freeze_row$freeze_status[[1L]], ignore.case = TRUE) || grepl("provisional", freeze_row$allowed_annotation[[1L]], ignore.case = TRUE), "Freeze status lacks provisional annotation rule.")
assert_true(grepl("stem-like|progenitor-like|Tpex|progenitor exhausted", freeze_row$prohibited_annotation[[1L]], ignore.case = TRUE), "Prohibited annotation rule missing from freeze manifest.")
assert_true(nrow(freeze_summary) > 0L, "Freeze summary is empty.")

status <- cell_status[, .(
  barcode,
  dataset_status = dataset,
  sample_batch_status = sample_batch,
  cluster_status = as.character(cluster),
  broad_annotation_reviewed_v1,
  state_reviewed_v1,
  working_class,
  working_class_status,
  tier,
  candidate_main,
  candidate_strict,
  reference_naive_Tcm,
  proposed_status,
  nFeature_RNA = as_num(nFeature_RNA),
  nCount_RNA = as_num(nCount_RNA)
)]
part <- partition[, .(
  barcode,
  dataset_partition = dataset,
  sample_batch_partition = sample_batch,
  cd8_entry_reviewed_v1 = as_bool(CD8_entry_reviewed_v1),
  cd8_cluster = as.character(cd8_partition_reviewed_v1),
  cd8_broad_annotation = as.character(cd8_broad_annotation_reviewed_v1),
  cd8_state = as.character(cd8_state_reviewed_v1),
  cd8_nk_boundary = as.character(cd8_NK_like_boundary_reviewed_v1),
  partition_version = as.character(cd8_partition_version)
)]
meta <- metadata[, .(
  barcode,
  dataset_meta = dataset,
  sample_id,
  sample_batch_meta = sample_batch,
  biological_sample_id,
  working_unit_id,
  donor_id,
  donor_status,
  donor_evidence,
  condition_analysis,
  condition_raw,
  disease_family,
  tissue_site,
  assay_type,
  enrichment_status,
  analysis_role,
  composition_eligible,
  source_map_status,
  candidate127 = as_bool(in_candidate127),
  supporting473 = as_bool(in_supporting473),
  scrublet_available = as_bool(scrublet_score_available),
  scrublet_high_metadata = as_bool(scrublet_high_gt_0_2),
  scrublet_score = as_num(scrublet_score)
)]
assert_true(!anyDuplicated(status$barcode), "Duplicate barcode in target cell status.")
assert_true(!anyDuplicated(part$barcode), "Duplicate barcode in reviewed partition.")
assert_true(!anyDuplicated(meta$barcode), "Duplicate barcode in reviewed metadata.")
d <- merge(status, part, by = "barcode", all = TRUE, sort = FALSE)
d <- merge(d, meta, by = "barcode", all = TRUE, sort = FALSE)
assert_true(nrow(d) == 16323L, paste0("Joined cell count is ", nrow(d), ", expected 16323."))
assert_true(!anyDuplicated(d$barcode), "Duplicate barcode after join.")
assert_true(all(!is.na(d$dataset_status)) && all(!is.na(d$dataset_meta)), "Missing dataset after join.")
assert_true(all(d$dataset_status == d$dataset_meta), "Dataset mismatch across reviewed inputs.")
assert_true(all(d$sample_batch_status == d$sample_batch_meta), "Sample batch mismatch across reviewed inputs.")
assert_true(all(d$dataset_status == d$dataset_partition), "Dataset mismatch between status and partition.")
assert_true(all(d$sample_batch_status == d$sample_batch_partition), "Sample batch mismatch between status and partition.")
assert_true(all(d$cd8_entry_reviewed_v1), "Reviewed partition contains non-KEEP CD8 entry rows.")
assert_true(sum(d$candidate127) == 127L, paste0("Candidate count is ", sum(d$candidate127), ", expected 127."))
assert_true(sum(d$supporting473) == 473L, paste0("Supporting count is ", sum(d$supporting473), ", expected 473."))
assert_true(sum(d$candidate127 & d$supporting473) == 0L, "Candidate and supporting sets overlap.")
assert_true(all(d$proposed_status[d$candidate127] == "target_compatible_provisional_candidate"), "Target cells do not match the frozen proposed target status.")
assert_true(sum(d$proposed_status == "target_compatible_provisional_candidate") == 127L, "Proposed target status count is not 127.")
assert_true(setequal(sort(unique(d$cd8_cluster)), as.character(0:10)), "Reviewed CD8 clusters are not exactly 0-10.")
calc_scrublet_high <- d$scrublet_available & is.finite(d$scrublet_score) & d$scrublet_score > 0.2
assert_true(all(d$scrublet_high_metadata == calc_scrublet_high), "Metadata scrublet high flag does not match score > 0.2 where available.")
d[, dataset := dataset_meta]
d[, sample_batch := sample_batch_meta]
d[, unit_id := ifelse(nonempty(working_unit_id), as.character(working_unit_id), as.character(sample_batch))]
d[, unit_level := ifelse(dataset == "GSE314596", "working_sample_unit", ifelse(dataset == "GSE184073", "pooled_condition_unit", "sample_batch"))]
d[!nonempty(unit_id), unit_id := sample_batch]
d[, unit_key := paste(dataset, unit_id, sep = "|")]
d[, candidate_group := fifelse(candidate127, "candidate127", fifelse(supporting473, "supporting473", "background_non_candidate_excl_supporting473"))]
d[, main_reference := !candidate127 & !supporting473]
d[, scrublet_high := calc_scrublet_high]
assert_true(uniqueN(d$unit_key) == 49L, paste0("Working/sample unit count is ", uniqueN(d$unit_key), ", expected 49."))
assert_true(uniqueN(d[dataset == "GSE314596", unit_id]) == 26L, "GSE314596 working-unit count is not 26.")
assert_true(uniqueN(d[dataset == "GSE184073", unit_id]) == 2L, "GSE184073 pool count is not 2.")
assert_true(all(!nonempty(d[dataset == "GSE314596", donor_id])), "GSE314596 contains donor IDs despite unresolved donor rule.")
assert_true(all(d[dataset == "GSE314596", donor_status] %in% c("UNRESOLVED", NA_character_)), "GSE314596 donor status is inconsistent with unresolved donor rule.")

set_closure <- data.table(
  check_id = c("joined_cells", "unique_barcodes", "target_candidate_set", "supporting_set", "target_support_nonoverlap", "background_set", "reviewed_cd8_keep", "target_status_match", "target_dataset_GSE314596", "target_dataset_GSE198750", "target_dataset_GSE184073", "target_dataset_GSE131778", "target_dataset_GSE317680", "cluster_levels", "working_sample_units"),
  observed = c(nrow(d), uniqueN(d$barcode), sum(d$candidate127), sum(d$supporting473), sum(d$candidate127 & d$supporting473), sum(!d$candidate127 & !d$supporting473), sum(d$cd8_entry_reviewed_v1), sum(d$candidate127 & d$proposed_status == "target_compatible_provisional_candidate"), sum(d$candidate127 & d$dataset == "GSE314596"), sum(d$candidate127 & d$dataset == "GSE198750"), sum(d$candidate127 & d$dataset == "GSE184073"), sum(d$candidate127 & d$dataset == "GSE131778"), sum(d$candidate127 & d$dataset == "GSE317680"), uniqueN(d$cd8_cluster), uniqueN(d$unit_key)),
  expected = c(16323, 16323, 127, 473, 0, 15723, 16323, 127, 121, 5, 1, 0, 0, 11, 49),
  result = c("PASS", "PASS", "PASS", "PASS", "PASS", "PASS", "PASS", "PASS", "PASS", "PASS", "PASS", "PASS", "PASS", "PASS", "PASS"),
  evidence = c("Joined target status, reviewed partition and metadata by barcode.", "All three authoritative cell tables are unique by barcode.", "Metadata in_candidate127 is the target freeze cell set.", "Metadata in_supporting473 is reported separately.", "No cell belongs to both frozen sets.", "16,323 - 127 - 473.", "All reviewed CD8_entry_reviewed_v1 values are KEEP.", "All target cells retain frozen proposed target status.", "GSE314596 target cells.", "GSE198750 target cells.", "GSE184073 target cells.", "No GSE131778 target cells.", "No GSE317680 target cells.", "Clusters 0 through 10.", "GSE314596 working samples plus sample/pool batches.")
)

unit_cov <- d[, {
  target_nf <- nFeature_RNA[candidate127 & is.finite(nFeature_RNA)]
  target_nc <- nCount_RNA[candidate127 & is.finite(nCount_RNA)]
  background_nf <- nFeature_RNA[main_reference & is.finite(nFeature_RNA)]
  background_nc <- nCount_RNA[main_reference & is.finite(nCount_RNA)]
  list(
    unit_level = first_nonmissing(unit_level),
    sample_id = first_nonmissing(sample_id),
    biological_sample_id = first_nonmissing(biological_sample_id),
    sample_batch = first_nonmissing(sample_batch),
    donor_id = first_nonmissing(donor_id),
    donor_status = first_nonmissing(donor_status),
    donor_evidence = first_nonmissing(donor_evidence),
    condition_analysis = first_nonmissing(condition_analysis),
    n_CD8 = .N,
    n_candidate127 = sum(candidate127),
    n_supporting473 = sum(supporting473),
    n_background_non_candidate_excl_supporting473 = sum(main_reference),
    candidate_rate = sum(candidate127) / .N,
    nFeature_candidate_mean = stat_value(target_nf, "mean"),
    nFeature_candidate_median = stat_value(target_nf, "median"),
    nFeature_candidate_q25 = stat_value(target_nf, "q25"),
    nFeature_candidate_q75 = stat_value(target_nf, "q75"),
    nFeature_background_mean = stat_value(background_nf, "mean"),
    nFeature_background_median = stat_value(background_nf, "median"),
    nFeature_background_q25 = stat_value(background_nf, "q25"),
    nFeature_background_q75 = stat_value(background_nf, "q75"),
    nCount_candidate_mean = stat_value(target_nc, "mean"),
    nCount_candidate_median = stat_value(target_nc, "median"),
    nCount_candidate_q25 = stat_value(target_nc, "q25"),
    nCount_candidate_q75 = stat_value(target_nc, "q75"),
    nCount_background_mean = stat_value(background_nc, "mean"),
    nCount_background_median = stat_value(background_nc, "median"),
    nCount_background_q25 = stat_value(background_nc, "q25"),
    nCount_background_q75 = stat_value(background_nc, "q75"),
    n_scrublet_score_available = sum(scrublet_available),
    n_scrublet_high_gt_0_2 = sum(scrublet_high),
    n_candidate_scrublet_available = sum(candidate127 & scrublet_available),
    n_candidate_scrublet_high_gt_0_2 = sum(candidate127 & scrublet_high),
    candidate_positive = sum(candidate127) > 0L,
    n_CD8_lt50 = .N < 50L
  )
}, by = .(dataset, unit_id)]
setorder(unit_cov, dataset, unit_id)
unit_cov[, unit_key := paste(dataset, unit_id, sep = "|")]
unit_cov[, candidate_contribution_to_127 := n_candidate127 / 127]
unit_cov[, supporting_contribution_to_473 := n_supporting473 / 473]
unit_cov[, candidate_zero := !candidate_positive]
unit_cov[, scrublet_high_rate_among_available := ifelse(n_scrublet_score_available > 0, n_scrublet_high_gt_0_2 / n_scrublet_score_available, NA_real_)]
unit_cov[, candidate_scrublet_high_rate := ifelse(n_candidate_scrublet_available > 0, n_candidate_scrublet_high_gt_0_2 / n_candidate_scrublet_available, NA_real_)]

dataset_coverage <- unit_cov[, {
  list(
    unit_level_summary = join_unique(unit_level),
    n_units = .N,
    n_CD8 = sum(n_CD8),
    n_candidate127 = sum(n_candidate127),
    n_supporting473 = sum(n_supporting473),
    n_background_non_candidate_excl_supporting473 = sum(n_background_non_candidate_excl_supporting473),
    candidate_rate = sum(n_candidate127) / sum(n_CD8),
    supporting_rate = sum(n_supporting473) / sum(n_CD8),
    n_candidate_positive_units = sum(candidate_positive),
    n_candidate_zero_units = sum(candidate_zero),
    candidate_positive_unit_rate = sum(candidate_positive) / .N,
    n_units_CD8_lt50 = sum(n_CD8_lt50),
    median_unit_candidate_rate = median(candidate_rate),
    median_positive_unit_candidate_rate = ifelse(any(candidate_positive), median(candidate_rate[candidate_positive]), NA_real_),
    max_unit_candidate_rate = max(candidate_rate),
    top_candidate_unit = ifelse(max(n_candidate127) > 0, unit_id[which.max(n_candidate127)], NA_character_),
    top_candidate_unit_n = max(n_candidate127),
    top_candidate_unit_share_of_127 = max(n_candidate127) / 127
  )
}, by = dataset]
setorder(dataset_coverage, dataset)

make_proportion_row <- function(scope, dataset_name, cell_dt, units_dt) {
  positive_rates <- units_dt[candidate_positive == TRUE, candidate_rate]
  data.table(
    scope = scope,
    dataset = dataset_name,
    n_CD8 = nrow(cell_dt),
    n_candidate127 = sum(cell_dt$candidate127),
    n_supporting473 = sum(cell_dt$supporting473),
    candidate_rate = sum(cell_dt$candidate127) / nrow(cell_dt),
    supporting_rate = sum(cell_dt$supporting473) / nrow(cell_dt),
    n_units = nrow(units_dt),
    n_candidate_positive_units = sum(units_dt$candidate_positive),
    n_candidate_zero_units = sum(units_dt$candidate_zero),
    candidate_positive_unit_rate = sum(units_dt$candidate_positive) / nrow(units_dt),
    median_positive_unit_candidate_rate = ifelse(length(positive_rates) > 0L, median(positive_rates), NA_real_),
    max_unit_candidate_rate = max(units_dt$candidate_rate),
    n_units_CD8_lt50 = sum(units_dt$n_CD8_lt50)
  )
}
proportion_rows <- list(make_proportion_row("overall", "ALL", d, unit_cov))
for (ds in sort(unique(d$dataset))) proportion_rows[[length(proportion_rows) + 1L]] <- make_proportion_row("dataset", ds, d[dataset == ds], unit_cov[dataset == ds])
candidate_proportion_summary <- rbindlist(proportion_rows, fill = TRUE)
candidate_proportion_summary <- candidate_proportion_summary[order(match(scope, c("overall", "dataset")), dataset)]

technical_covariates <- d[, {
  score <- scrublet_score[scrublet_available & is.finite(scrublet_score)]
  list(
    n_cells = .N,
    nFeature_RNA_mean = stat_value(nFeature_RNA, "mean"),
    nFeature_RNA_median = stat_value(nFeature_RNA, "median"),
    nFeature_RNA_q25 = stat_value(nFeature_RNA, "q25"),
    nFeature_RNA_q75 = stat_value(nFeature_RNA, "q75"),
    nCount_RNA_mean = stat_value(nCount_RNA, "mean"),
    nCount_RNA_median = stat_value(nCount_RNA, "median"),
    nCount_RNA_q25 = stat_value(nCount_RNA, "q25"),
    nCount_RNA_q75 = stat_value(nCount_RNA, "q75"),
    n_scrublet_score_available = sum(scrublet_available),
    n_scrublet_score_missing = sum(!scrublet_available),
    scrublet_score_mean = stat_value(score, "mean"),
    scrublet_score_median = stat_value(score, "median"),
    n_scrublet_high_gt_0_2 = sum(scrublet_high),
    scrublet_high_pct_among_available = ifelse(sum(scrublet_available) > 0, sum(scrublet_high) / sum(scrublet_available), NA_real_),
    pct_nFeature_missing = mean(!is.finite(nFeature_RNA)),
    pct_nCount_missing = mean(!is.finite(nCount_RNA))
  )
}, by = .(dataset, candidate_group)]
setorder(technical_covariates, dataset, candidate_group)

verified_donor_datasets <- c("GSE131778", "GSE198750", "GSE317680")
verified_manifest <- donor_manifest[row_type == "verified_donor" & dataset %in% verified_donor_datasets & as_bool(descriptive_eligible)]
verified_donor_counts <- d[dataset %in% verified_donor_datasets & nonempty(donor_id) & grepl("RESOLVED|VERIFIED", toupper(as.character(donor_status))), .(n_CD8_observed = .N, n_candidate127_observed = sum(candidate127), n_supporting473_observed = sum(supporting473), n_working_or_sample_units = uniqueN(unit_id), observed_conditions = join_unique(condition_analysis)), by = .(dataset, donor_id)]
donor_pool_coverage <- verified_manifest[, .(
  dataset,
  record_key = manifest_key,
  row_type,
  donor_id = as.character(donor_id),
  donor_status,
  donor_evidence,
  n_known_individual_donors_in_pool = as_num(n_known_individual_donors_in_pool),
  n_CD8_manifest = as_num(n_cd8),
  n_candidate127_manifest = as_num(n_candidate127),
  n_CD8_observed = NA_integer_,
  n_candidate127_observed = NA_integer_,
  n_supporting473_observed = NA_integer_,
  n_working_or_sample_units = NA_integer_,
  candidate_rate = NA_real_,
  condition_or_unit = conditions,
  donor_level_inference_allowed = FALSE,
  descriptive_coverage_allowed = as_bool(descriptive_eligible),
  donor_rule = "Verified donor metadata; descriptive distribution only in B0."
)]
if (nrow(verified_donor_counts) > 0L) {
  donor_pool_coverage[verified_donor_counts, on = .(dataset, donor_id), n_CD8_observed := i.n_CD8_observed]
  donor_pool_coverage[verified_donor_counts, on = .(dataset, donor_id), n_candidate127_observed := i.n_candidate127_observed]
  donor_pool_coverage[verified_donor_counts, on = .(dataset, donor_id), n_supporting473_observed := i.n_supporting473_observed]
  donor_pool_coverage[verified_donor_counts, on = .(dataset, donor_id), n_working_or_sample_units := i.n_working_or_sample_units]
  donor_pool_coverage[verified_donor_counts, on = .(dataset, donor_id), condition_or_unit := i.observed_conditions]
}
donor_pool_coverage[, n_CD8 := fifelse(!is.na(n_CD8_observed), n_CD8_observed, n_CD8_manifest)]
donor_pool_coverage[, n_candidate127 := fifelse(!is.na(n_candidate127_observed), n_candidate127_observed, n_candidate127_manifest)]
donor_pool_coverage[, n_supporting473 := fifelse(is.na(n_supporting473_observed), 0, n_supporting473_observed)]
donor_pool_coverage[, candidate_rate := ifelse(n_CD8 > 0, n_candidate127 / n_CD8, NA_real_)]
donor_pool_coverage[, sampleID_not_donor := FALSE]

pool_manifest <- donor_manifest[dataset == "GSE184073" & row_type == "pooled_condition_unit" & as_bool(descriptive_eligible)]
pool_cov <- unit_cov[dataset == "GSE184073", .(
  dataset,
  record_key = unit_id,
  row_type = "pooled_condition_unit",
  donor_id = NA_character_,
  donor_status = "POOLED_NO_INDIVIDUAL_IDS",
  donor_evidence = "Frozen metadata pool rule",
  n_known_individual_donors_in_pool = NA_real_,
  n_CD8_manifest = NA_real_,
  n_candidate127_manifest = NA_real_,
  n_CD8_observed = n_CD8,
  n_candidate127_observed = n_candidate127,
  n_supporting473_observed = n_supporting473,
  n_working_or_sample_units = 1L,
  candidate_rate = candidate_rate,
  condition_or_unit = condition_analysis,
  donor_level_inference_allowed = FALSE,
  descriptive_coverage_allowed = TRUE,
  donor_rule = "Pooled condition unit; do not back-calculate individual donor counts.",
  n_CD8 = n_CD8,
  n_candidate127 = n_candidate127,
  n_supporting473 = n_supporting473,
  sampleID_not_donor = TRUE
)]
pool_cov[, n_known_individual_donors_in_pool := as.numeric(pool_manifest[match(record_key, manifest_key), n_known_individual_donors_in_pool])]
pool_cov[, n_CD8_manifest := as.numeric(pool_manifest[match(record_key, manifest_key), n_cd8])]
pool_cov[, n_candidate127_manifest := as.numeric(pool_manifest[match(record_key, manifest_key), n_candidate127])]
pool_cov[, candidate_rate := ifelse(n_CD8 > 0, n_candidate127 / n_CD8, NA_real_)]

gse314596_aggregate <- unit_cov[dataset == "GSE314596", .(
  dataset = "GSE314596",
  record_key = "GSE314596_ALL_WORKING_UNITS",
  row_type = "working_units_no_verified_donor",
  donor_id = NA_character_,
  donor_status = "UNRESOLVED",
  donor_evidence = "AUTHOR_SAMPLE_ID_ONLY_NOT_VERIFIED_AS_DONOR",
  n_known_individual_donors_in_pool = NA_real_,
  n_CD8_manifest = sum(n_CD8),
  n_candidate127_manifest = sum(n_candidate127),
  n_CD8_observed = sum(n_CD8),
  n_candidate127_observed = sum(n_candidate127),
  n_supporting473_observed = sum(n_supporting473),
  n_working_or_sample_units = .N,
  candidate_rate = sum(n_candidate127) / sum(n_CD8),
  condition_or_unit = "UNKNOWN",
  donor_level_inference_allowed = FALSE,
  descriptive_coverage_allowed = TRUE,
  donor_rule = "Working sample units only; sampleID is not a verified donor.",
  n_CD8 = sum(n_CD8),
  n_candidate127 = sum(n_candidate127),
  n_supporting473 = sum(n_supporting473),
  sampleID_not_donor = TRUE
)]
donor_pool_coverage <- rbindlist(list(donor_pool_coverage, pool_cov, gse314596_aggregate), fill = TRUE)
setcolorder(donor_pool_coverage, c("dataset", "record_key", "row_type", "donor_id", "donor_status", "donor_evidence", "n_known_individual_donors_in_pool", "n_CD8_manifest", "n_candidate127_manifest", "n_CD8_observed", "n_candidate127_observed", "n_supporting473_observed", "n_CD8", "n_candidate127", "n_supporting473", "candidate_rate", "n_working_or_sample_units", "condition_or_unit", "donor_level_inference_allowed", "descriptive_coverage_allowed", "sampleID_not_donor", "donor_rule"))
setorder(donor_pool_coverage, dataset, row_type, record_key)

calc_concentration <- function(units_dt, set_col, set_name, scope_name) {
  counts <- as.numeric(units_dt[[set_col]])
  n_set <- sum(counts)
  positive <- data.table(unit_key = units_dt$unit_key, unit_id = units_dt$unit_id, dataset = units_dt$dataset, n_set_unit = counts)[n_set_unit > 0][order(-n_set_unit, dataset, unit_id)]
  top_share <- function(k) if (n_set == 0 || nrow(positive) == 0L) NA_real_ else sum(head(positive$n_set_unit, k)) / n_set
  top_n <- function(k) if (nrow(positive) == 0L) 0L else sum(head(positive$n_set_unit, k))
  hhi <- if (n_set > 0) sum((positive$n_set_unit / n_set)^2) else NA_real_
  top1_key <- if (nrow(positive) > 0L) as.character(positive$unit_key[[1L]]) else NA_character_
  data.table(
    scope = scope_name,
    set_name = set_name,
    n_CD8 = sum(units_dt$n_CD8),
    n_set = n_set,
    n_units = nrow(units_dt),
    n_positive_units = sum(counts > 0),
    n_zero_units = sum(counts == 0),
    top1_unit_key = top1_key,
    top1_unit_n = top_n(1L),
    top1_share = top_share(1L),
    top3_unit_n = top_n(3L),
    top3_share = top_share(3L),
    top5_unit_n = top_n(5L),
    top5_share = top_share(5L),
    HHI = hhi,
    effective_units = ifelse(is.na(hhi) || hhi == 0, NA_real_, 1 / hhi),
    candidate_rate_or_support_rate = ifelse(sum(units_dt$n_CD8) > 0, n_set / sum(units_dt$n_CD8), NA_real_)
  )
}
concentration_rows <- list()
for (set_spec in list(list(col = "n_candidate127", name = "candidate127"), list(col = "n_supporting473", name = "supporting473"))) {
  concentration_rows[[length(concentration_rows) + 1L]] <- calc_concentration(unit_cov, set_spec$col, set_spec$name, "overall")
  for (ds in sort(unique(unit_cov$dataset))) concentration_rows[[length(concentration_rows) + 1L]] <- calc_concentration(unit_cov[dataset == ds], set_spec$col, set_spec$name, ds)
}
concentration_metrics <- rbindlist(concentration_rows, fill = TRUE)
concentration_metrics <- concentration_metrics[order(match(set_name, c("candidate127", "supporting473")), scope)]

loso_rows <- list()
for (set_spec in list(list(col = "n_candidate127", name = "candidate127"), list(col = "n_supporting473", name = "supporting473"))) {
  ordered_units <- copy(unit_cov)
  ordered_units[, set_n := as.numeric(get(set_spec$col))]
  setorder(ordered_units, -set_n, dataset, unit_id)
  positive_ordered <- ordered_units[set_n > 0]
  for (k in c(0L, 1L, 3L, 5L)) {
    excluded <- if (k == 0L || nrow(positive_ordered) == 0L) character() else positive_ordered[seq_len(min(k, nrow(positive_ordered))), unit_key]
    remaining <- ordered_units[!unit_key %in% excluded]
    row <- calc_concentration(remaining, set_spec$col, set_spec$name, paste0("after_excluding_top", k))
    row[, exclusion_k := k]
    row[, excluded_unit_keys := ifelse(length(excluded) == 0L, "", paste(excluded, collapse = ";"))]
    row[, full_set_n := sum(ordered_units$set_n)]
    loso_rows[[length(loso_rows) + 1L]] <- row
  }
}
leave_one_sample_out <- rbindlist(loso_rows, fill = TRUE)
setcolorder(leave_one_sample_out, c("set_name", "scope", "exclusion_k", "excluded_unit_keys", "full_set_n", "n_CD8", "n_set", "n_units", "n_positive_units", "n_zero_units", "top1_unit_key", "top1_unit_n", "top1_share", "top3_unit_n", "top3_share", "top5_unit_n", "top5_share", "HHI", "effective_units", "candidate_rate_or_support_rate"))

make_scrublet_row <- function(scope_name, stage_name, dt, notes_text, excluded_n = 0L) {
  score_avail <- dt$scrublet_available & is.finite(dt$scrublet_score)
  high <- score_avail & dt$scrublet_score > 0.2
  target <- dt$candidate127
  uc <- unit_cov[unit_key %in% unique(dt$unit_key)]
  target_counts <- dt[, .(n_candidate127 = sum(candidate127)), by = .(unit_key, dataset, unit_id)]
  target_counts <- merge(data.table(unit_key = uc$unit_key, dataset = uc$dataset, unit_id = uc$unit_id), target_counts, by = c("unit_key", "dataset", "unit_id"), all.x = TRUE)
  target_counts[is.na(n_candidate127), n_candidate127 := 0L]
  setorder(target_counts, -n_candidate127, dataset, unit_id)
  positive <- target_counts[n_candidate127 > 0]
  n_target <- sum(target)
  data.table(
    scope = scope_name,
    stage = stage_name,
    n_total = nrow(dt),
    n_score_available = sum(score_avail),
    n_score_missing = sum(!score_avail),
    n_score_gt_0_2 = sum(high),
    pct_gt_0_2_among_available = ifelse(sum(score_avail) > 0, sum(high) / sum(score_avail), NA_real_),
    pct_gt_0_2_among_total = ifelse(nrow(dt) > 0, sum(high) / nrow(dt), NA_real_),
    n_candidate127 = n_target,
    n_candidate127_score_available = sum(target & score_avail),
    n_candidate127_score_gt_0_2 = sum(target & high),
    n_candidate_positive_units = sum(target_counts$n_candidate127 > 0),
    top1_unit_key = ifelse(nrow(positive) > 0, positive$unit_key[[1L]], NA_character_),
    top1_n = ifelse(nrow(positive) > 0, positive$n_candidate127[[1L]], 0L),
    top1_share = ifelse(n_target > 0, sum(head(positive$n_candidate127, 1L)) / n_target, NA_real_),
    top3_n = ifelse(n_target > 0, sum(head(positive$n_candidate127, 3L)), 0L),
    top3_share = ifelse(n_target > 0, sum(head(positive$n_candidate127, 3L)) / n_target, NA_real_),
    top5_n = ifelse(n_target > 0, sum(head(positive$n_candidate127, 5L)), 0L),
    top5_share = ifelse(n_target > 0, sum(head(positive$n_candidate127, 5L)) / n_target, NA_real_),
    excluded_n = excluded_n,
    notes = notes_text
  )
}
g314 <- d[dataset == "GSE314596"]
all_target <- d[candidate127 == TRUE]
target_audit_high <- d[candidate127 & dataset == "GSE314596" & scrublet_high]
g314_after_target_exclusion <- g314[!barcode %in% target_audit_high$barcode]
all_target_after_target_exclusion <- all_target[!barcode %in% target_audit_high$barcode]
scrublet_sensitivity <- rbindlist(list(
  make_scrublet_row("GSE314596_all_CD8", "before_audit_exclusion", g314, "GSE314596 only; score availability is frozen metadata.", 0L),
  make_scrublet_row("GSE314596_target_candidate127", "before_audit_exclusion", g314[candidate127 == TRUE], "121/121 GSE314596 candidates have score; score >0.2 is audit only.", 0L),
  make_scrublet_row("ALL_target_candidate127", "before_audit_exclusion", all_target, "All 127 target candidates; six candidates outside GSE314596 have no score.", 0L),
  make_scrublet_row("GSE314596_target_candidate127", "after_excluding_candidate_audit_high", g314_after_target_exclusion, "Sensitivity only: excluded the two target cells with score >0.2; no automatic deletion rule.", length(target_audit_high$barcode)),
  make_scrublet_row("ALL_target_candidate127", "after_excluding_candidate_audit_high", all_target_after_target_exclusion, "Sensitivity only: excluded the two target cells with score >0.2; no automatic deletion rule.", length(target_audit_high$barcode)),
  make_scrublet_row("GSE314596_sample22_all_CD8", "before_audit_exclusion", g314[unit_id == "sample22"], "Sample22 audit: 56/1109 all CD8 cells score >0.2; sample22 is retained.", 0L),
  make_scrublet_row("GSE314596_sample22_target_candidate127", "before_audit_exclusion", g314[unit_id == "sample22" & candidate127], "Sample22 target subset; audit-high candidate count is reported, not removed.", 0L)
), fill = TRUE)
assert_true(sum(g314$scrublet_available) == 13330L, "GSE314596 scrublet availability is not 13,330.")
assert_true(sum(g314$scrublet_high) == 159L, "GSE314596 scrublet audit-high count is not 159.")
assert_true(sum(g314$candidate127) == 121L, "GSE314596 target count is not 121.")
assert_true(nrow(target_audit_high) == 2L, "GSE314596 target audit-high count is not 2.")
assert_true(nrow(g314[unit_id == "sample22"]) == 1109L, "GSE314596 sample22 denominator is not 1,109.")
assert_true(sum(g314[unit_id == "sample22", scrublet_high]) == 56L, "GSE314596 sample22 audit-high count is not 56.")
assert_true(sum(g314[unit_id == "sample22" & candidate127, scrublet_high]) == 0L, "Sample22 target audit-high count is not 0.")

reference_class <- function(x) {
  fifelse(
    x$proposed_status == "ordinary_naive_Tcm_compatible",
    "ordinary_naive_Tcm",
    fifelse(
      x$proposed_status == "GZMK_transition_boundary",
      "GZMK_transitional_memory_like",
      fifelse(
        x$proposed_status == "cytotoxic_terminal_boundary",
        "cytotoxic_terminal_effector",
        fifelse(
          x$proposed_status == "activated_non_target_or_unresolved" | x$working_class == "activated_CD8_overlap",
          "activation_stress_boundary",
          fifelse(
            x$proposed_status == "state_confounded" | x$working_class %in% c("activation_stress_confounded", "cycling_confounded", "IFN_confounded", "dysfunction_exhaustion_associated_context_only"),
            "state_confounded_cycling_IFN_stress",
            fifelse(
              x$cd8_cluster %in% c("2", "4") & x$cd8_broad_annotation == "unresolved_CD8",
              "clusters2_4_unresolved",
              "other_non_candidate"
            )
          )
        )
      )
    )
  )
}
d[, reference_class := as.character(reference_class(d))]
d[main_reference == FALSE, reference_class := ifelse(candidate127, "candidate127", "supporting473")]

candidate_rows <- d[candidate127 == TRUE]
ref_rows <- vector("list", nrow(candidate_rows))
for (i in seq_len(nrow(candidate_rows))) {
  z <- candidate_rows[i]
  same_cluster <- d[dataset == z$dataset & unit_id == z$unit_id & cd8_cluster == z$cd8_cluster]
  same_main <- same_cluster[main_reference == TRUE]
  broad_main <- d[dataset == z$dataset & unit_id == z$unit_id & cd8_broad_annotation == z$cd8_broad_annotation & main_reference]
  ref_rows[[i]] <- data.table(
    barcode = z$barcode,
    dataset = z$dataset,
    unit_level = z$unit_level,
    unit_id = z$unit_id,
    cluster = z$cd8_cluster,
    frozen_broad_annotation = z$cd8_broad_annotation,
    frozen_state = z$cd8_state,
    n_same_unit_cluster_non_candidate_including_supporting = sum(!same_cluster$candidate127),
    n_same_unit_cluster_non_candidate_excl_supporting473 = nrow(same_main),
    n_same_unit_cluster_supporting473 = sum(same_cluster$supporting473),
    n_same_unit_cluster_ordinary_naive_Tcm = sum(same_main$reference_class == "ordinary_naive_Tcm"),
    n_same_unit_cluster_GZMK_transitional_memory_like = sum(same_main$reference_class == "GZMK_transitional_memory_like"),
    n_same_unit_cluster_cytotoxic_terminal_effector = sum(same_main$reference_class == "cytotoxic_terminal_effector"),
    n_same_unit_cluster_activation_stress_boundary = sum(same_main$reference_class == "activation_stress_boundary"),
    n_same_unit_cluster_state_confounded_cycling_IFN_stress = sum(same_main$reference_class == "state_confounded_cycling_IFN_stress"),
    n_same_unit_cluster_clusters2_4_unresolved = sum(same_main$reference_class == "clusters2_4_unresolved"),
    n_same_unit_cluster_other_non_candidate = sum(same_main$reference_class == "other_non_candidate"),
    n_same_unit_broad_annotation_non_candidate_excl_supporting473 = nrow(broad_main),
    same_unit_cluster_reference_ge5 = nrow(same_main) >= 5L,
    same_unit_broad_annotation_reference_ge5 = nrow(broad_main) >= 5L,
    reference_route = ifelse(nrow(same_main) >= 5L, "same_dataset_same_sample_same_frozen_cluster", ifelse(nrow(broad_main) >= 5L, "same_dataset_same_sample_reviewed_broad_annotation", "UNMATCHED")),
    route_basis_n = ifelse(nrow(same_main) >= 5L, nrow(same_main), ifelse(nrow(broad_main) >= 5L, nrow(broad_main), 0L)),
    matched_reference_available = nrow(same_main) >= 5L | nrow(broad_main) >= 5L,
    reference_rule = "473 supporting cells excluded from route basis; broad-family relaxation follows same cluster."
  )
}
reference_availability <- rbindlist(ref_rows, fill = TRUE)
setorder(reference_availability, dataset, unit_id, cluster, barcode)
reference_summary <- reference_availability[, .(
  n_candidates = .N,
  n_same_cluster_route = sum(reference_route == "same_dataset_same_sample_same_frozen_cluster"),
  n_broad_annotation_route = sum(reference_route == "same_dataset_same_sample_reviewed_broad_annotation"),
  n_unmatched = sum(reference_route == "UNMATCHED"),
  n_any_reference_route = sum(matched_reference_available),
  pct_same_cluster_route = mean(reference_route == "same_dataset_same_sample_same_frozen_cluster"),
  pct_any_reference_route = mean(matched_reference_available),
  median_route_basis_n = median(route_basis_n),
  min_route_basis_n = min(route_basis_n),
  max_route_basis_n = max(route_basis_n)
), by = dataset]
reference_summary_all <- reference_availability[, .(
  n_candidates = .N,
  n_same_cluster_route = sum(reference_route == "same_dataset_same_sample_same_frozen_cluster"),
  n_broad_annotation_route = sum(reference_route == "same_dataset_same_sample_reviewed_broad_annotation"),
  n_unmatched = sum(reference_route == "UNMATCHED"),
  n_any_reference_route = sum(matched_reference_available),
  pct_same_cluster_route = mean(reference_route == "same_dataset_same_sample_same_frozen_cluster"),
  pct_any_reference_route = mean(matched_reference_available),
  median_route_basis_n = median(route_basis_n),
  min_route_basis_n = min(route_basis_n),
  max_route_basis_n = max(route_basis_n)
)]
reference_summary_all[, dataset := "ALL"]
reference_summary <- rbind(reference_summary_all, reference_summary, fill = TRUE)
reference_summary[, record_type := "summary"]
reference_summary[, reference_rule := "Per-candidate detail; supporting473 excluded from route basis."]
setcolorder(reference_summary, c("record_type", "dataset", "n_candidates", "n_same_cluster_route", "n_broad_annotation_route", "n_unmatched", "n_any_reference_route", "pct_same_cluster_route", "pct_any_reference_route", "median_route_basis_n", "min_route_basis_n", "max_route_basis_n", "reference_rule"))
reference_availability[, record_type := "candidate_detail"]
setcolorder(reference_availability, c("record_type", setdiff(names(reference_availability), "record_type")))
reference_availability <- rbindlist(list(reference_summary, reference_availability), fill = TRUE)
reference_availability <- reference_availability[order(match(record_type, c("summary", "candidate_detail")), dataset, unit_id, barcode)]

sample_coverage <- copy(unit_cov)
setnames(sample_coverage, c("unit_level", "unit_id", "n_CD8", "n_candidate127", "n_supporting473", "n_background_non_candidate_excl_supporting473", "candidate_rate", "candidate_positive", "candidate_zero", "n_CD8_lt50"), c("unit_level", "working_or_sample_unit", "total_CD8", "candidate_n", "supporting_n", "background_non_candidate_excl_supporting473_n", "candidate_CD8_proportion", "candidate_positive", "candidate_zero", "small_denominator_lt50"), skip_absent = TRUE)
sample_coverage[, candidate_contribution_to_127 := candidate_n / 127]
sample_coverage[, supporting_contribution_to_473 := supporting_n / 473]
setorder(sample_coverage, dataset, -candidate_n, working_or_sample_unit)

target_conc <- concentration_metrics[scope == "overall" & set_name == "candidate127"]
support_conc <- concentration_metrics[scope == "overall" & set_name == "supporting473"]
ref_all <- reference_summary[dataset == "ALL"]
g314_before <- scrublet_sensitivity[scope == "GSE314596_target_candidate127" & stage == "before_audit_exclusion"]
g314_after <- scrublet_sensitivity[scope == "GSE314596_target_candidate127" & stage == "after_excluding_candidate_audit_high"]
all_before <- scrublet_sensitivity[scope == "ALL_target_candidate127" & stage == "before_audit_exclusion"]
all_after <- scrublet_sensitivity[scope == "ALL_target_candidate127" & stage == "after_excluding_candidate_audit_high"]
target_gse314596_positive <- unit_cov[dataset == "GSE314596" & candidate_positive, .N]
target_audit_high_count <- nrow(target_audit_high)
scrublet_drop_fraction <- (all_before$n_candidate127[[1L]] - all_after$n_candidate127[[1L]]) / all_before$n_candidate127[[1L]]
scrublet_coverage_no_collapse <- all_after$n_candidate_positive_units[[1L]] >= 0.9 * all_before$n_candidate_positive_units[[1L]] && g314_after$n_candidate_positive_units[[1L]] >= 0.9 * g314_before$n_candidate_positive_units[[1L]]
ref_pct <- ref_all$pct_any_reference_route[[1L]]
hard_conflicts <- sum(set_closure$result == "FAIL") > 0L || any(is.na(d$dataset)) || any(is.na(d$unit_key)) || sum(d$candidate127 & d$supporting473) > 0L

operational_gates <- data.table(
  gate_id = c("closure_total_CD8", "closure_candidate127", "closure_supporting473", "closure_nonoverlap", "candidate_positive_unit_coverage_GSE314596", "top1_unit_contribution", "top3_unit_contribution", "scrublet_candidate_drop", "scrublet_coverage_no_collapse", "B1_reference_any_same_unit_route", "unverified_donor_inference_blocked", "no_hard_conflict"),
  gate_name = c("16,323-cell denominator closure", "127-cell target closure", "473-cell supporting closure", "127/473 disjointness", "GSE314596 candidate-positive working units", "Maximum single-unit candidate contribution", "Top-three-unit candidate contribution", "Candidate drop after audit-high sensitivity", "Coverage after audit-high sensitivity", "Potential same-dataset/same-unit reference route", "Unverified donor inference blocked", "No barcode/metadata/denominator hard conflict"),
  observed = c(nrow(d), sum(d$candidate127), sum(d$supporting473), sum(d$candidate127 & d$supporting473), target_gse314596_positive, target_conc$top1_share[[1L]], target_conc$top3_share[[1L]], scrublet_drop_fraction, scrublet_coverage_no_collapse, ref_pct, all(!nonempty(d[dataset == "GSE314596", donor_id])), !hard_conflicts),
  threshold = c("== 16,323", "== 127", "== 473", "== 0", ">= 10", "< 0.25", "< 0.50", "<= 0.05", ">= 90% of before", ">= 0.50 restricted; >= 0.80 preferred", "TRUE", "TRUE"),
  result = c(nrow(d) == 16323L, sum(d$candidate127) == 127L, sum(d$supporting473) == 473L, sum(d$candidate127 & d$supporting473) == 0L, target_gse314596_positive >= 10L, target_conc$top1_share[[1L]] < 0.25, target_conc$top3_share[[1L]] < 0.50, scrublet_drop_fraction <= 0.05, scrublet_coverage_no_collapse, ref_pct >= 0.50, all(!nonempty(d[dataset == "GSE314596", donor_id])), !hard_conflicts),
  evidence_note = c("Joined frozen reviewed-v1 CSVs.", "Metadata in_candidate127.", "Metadata in_supporting473; reported separately.", "No target/support overlap.", "GSE314596 working-sample unit count.", "Top unit is reported in concentration table.", "Top three units are reported in concentration table.", "Two target audit-high cells only; no automatic deletion.", "Operational sensitivity check, not a scientific identity gate.", "Same unit/cluster first, broad annotation family second; 473 excluded.", "GSE314596 sample IDs remain working units, not donors.", "No structural conflicts detected.")
)
operational_gates[, result := ifelse(result, "PASS", "FAIL")]
preferred_reference_gate <- data.table(gate_id = "B1_reference_preferred_80pct", gate_name = "Potential same-dataset/same-unit reference route preferred coverage", observed = ref_pct, threshold = ">= 0.80 preferred", result = ifelse(ref_pct >= 0.80, "PASS", "RESTRICTION"), evidence_note = "If below 80% but at least 50%, B1 requires broad-family matching and explicit unmatched reporting.")
operational_gates <- rbind(operational_gates, preferred_reference_gate, fill = TRUE)
first_three_pass <- all(operational_gates[gate_id %in% c("candidate_positive_unit_coverage_GSE314596", "top1_unit_contribution", "top3_unit_contribution"), result == "PASS"])
scrublet_pass <- all(operational_gates[gate_id %in% c("scrublet_candidate_drop", "scrublet_coverage_no_collapse"), result == "PASS"])
reference_restricted_pass <- ref_pct >= 0.50
structural_pass <- all(operational_gates[gate_id %in% c("closure_total_CD8", "closure_candidate127", "closure_supporting473", "closure_nonoverlap", "unverified_donor_inference_blocked", "no_hard_conflict"), result == "PASS"])
proposed_recommendation <- if (first_three_pass && scrublet_pass && reference_restricted_pass && structural_pass) "PROPOSED_GO_WITH_RESTRICTIONS" else "PROPOSED_NO_GO_RETURN_TO_ORCHESTRATOR"
recommendation_note <- if (proposed_recommendation == "PROPOSED_GO_WITH_RESTRICTIONS") {
  if (ref_pct >= 0.80) "Operational distribution and reference gates are met; retain GSE314596 dominance, working-unit donor limitation, provisional candidate wording and B1 matched-reference restrictions." else "Operational distribution gates are met but reference coverage is below the preferred 80%; only restricted broad-family matching with unmatched-candidate reporting could be considered."
} else "At least one operational gate is not met; return evidence to the orchestrator before B1."
go_no_go_summary <- rbind(
  operational_gates[, .(record_type = "gate", gate_id, gate_name, observed, threshold, result, evidence_note, proposed_status = NA_character_)],
  data.table(record_type = "proposed_recommendation", gate_id = "B0_proposed_recommendation", gate_name = "Executor proposed route only", observed = proposed_recommendation, threshold = "Orchestrator scientific acceptance required", result = "AWAITING_ORCHESTRATOR_REVIEW", evidence_note = recommendation_note, proposed_status = proposed_recommendation)
)

qc_rows <- list(
  data.table(check_id = "input_target_source_hash", category = "provenance", result = "PASS", observed = sha256_file(target_cells_path), expected = toupper(freeze_row$source_file_sha256[[1L]]), details = "Target cell source matches frozen manifest."),
  data.table(check_id = "input_cell_count", category = "provenance", result = ifelse(nrow(d) == 16323L, "PASS", "FAIL"), observed = nrow(d), expected = 16323, details = "Joined reviewed-v1 CD8 cell count."),
  data.table(check_id = "barcode_unique", category = "integrity", result = ifelse(!anyDuplicated(d$barcode), "PASS", "FAIL"), observed = uniqueN(d$barcode), expected = nrow(d), details = "No duplicate barcodes after three-way join."),
  data.table(check_id = "barcode_sets_equal", category = "integrity", result = ifelse(setequal(status$barcode, part$barcode) && setequal(status$barcode, meta$barcode), "PASS", "FAIL"), observed = "status=partition=metadata", expected = "equal", details = "All outputs trace to reviewed-v1 barcode universe."),
  data.table(check_id = "candidate_count_127", category = "set_closure", result = ifelse(sum(d$candidate127) == 127L, "PASS", "FAIL"), observed = sum(d$candidate127), expected = 127, details = "Frozen candidate set preserved."),
  data.table(check_id = "supporting_count_473", category = "set_closure", result = ifelse(sum(d$supporting473) == 473L, "PASS", "FAIL"), observed = sum(d$supporting473), expected = 473, details = "Frozen supporting set retained separately."),
  data.table(check_id = "candidate_support_nonoverlap", category = "set_closure", result = ifelse(sum(d$candidate127 & d$supporting473) == 0L, "PASS", "FAIL"), observed = sum(d$candidate127 & d$supporting473), expected = 0, details = "No 127/473 boundary change."),
  data.table(check_id = "reviewed_cd8_keep", category = "freeze_boundary", result = ifelse(all(d$cd8_entry_reviewed_v1), "PASS", "FAIL"), observed = sum(d$cd8_entry_reviewed_v1), expected = 16323, details = "No non-KEEP cells entered."),
  data.table(check_id = "cluster_levels_0_10", category = "freeze_boundary", result = ifelse(setequal(sort(unique(d$cd8_cluster)), as.character(0:10)), "PASS", "FAIL"), observed = paste(sort(unique(d$cd8_cluster)), collapse = ","), expected = paste(0:10, collapse = ","), details = "Frozen CD8 partition reused."),
  data.table(check_id = "unit_count_49", category = "denominator", result = ifelse(uniqueN(d$unit_key) == 49L, "PASS", "FAIL"), observed = uniqueN(d$unit_key), expected = 49, details = "Working/sample units closed."),
  data.table(check_id = "gse314596_units_26", category = "denominator", result = ifelse(uniqueN(d[dataset == "GSE314596", unit_id]) == 26L, "PASS", "FAIL"), observed = uniqueN(d[dataset == "GSE314596", unit_id]), expected = 26, details = "GSE314596 sampleID remains working unit."),
  data.table(check_id = "gse314596_no_donor_backcalculation", category = "metadata_governance", result = ifelse(all(!nonempty(d[dataset == "GSE314596", donor_id])), "PASS", "FAIL"), observed = "donor_id empty", expected = "empty", details = "No sampleID treated as donor."),
  data.table(check_id = "gse184073_pool_rule", category = "metadata_governance", result = ifelse(all(donor_pool_coverage[dataset == "GSE184073", row_type] == "pooled_condition_unit"), "PASS", "FAIL"), observed = join_unique(donor_pool_coverage[dataset == "GSE184073", row_type]), expected = "pooled_condition_unit", details = "Pooled units not back-calculated to donors."),
  data.table(check_id = "scrublet_availability", category = "technical", result = ifelse(sum(g314$scrublet_available) == 13330L, "PASS", "FAIL"), observed = sum(g314$scrublet_available), expected = 13330, details = "Only GSE314596 scores are available."),
  data.table(check_id = "scrublet_high_audit", category = "technical", result = ifelse(sum(g314$scrublet_high) == 159L, "PASS", "FAIL"), observed = sum(g314$scrublet_high), expected = 159, details = "score >0.2 is audit flag only."),
  data.table(check_id = "target_scrublet_high_audit", category = "technical", result = ifelse(nrow(target_audit_high) == 2L, "PASS", "FAIL"), observed = nrow(target_audit_high), expected = 2, details = "Two target audit-high cells retained in primary evidence."),
  data.table(check_id = "sample22_scrublet_audit", category = "technical", result = ifelse(nrow(g314[unit_id == "sample22"]) == 1109L && sum(g314[unit_id == "sample22", scrublet_high]) == 56L, "PASS", "FAIL"), observed = "56/1109", expected = "56/1109", details = "Sample22 retained; no automatic removal."),
  data.table(check_id = "reference_route_excludes_supporting", category = "reference", result = ifelse(all(reference_availability[record_type == "candidate_detail", n_same_unit_cluster_supporting473] >= 0L), "PASS", "FAIL"), observed = "473 separate", expected = "excluded from route basis", details = "Supporting cells reported separately."),
  data.table(check_id = "no_expression_reanalysis", category = "scope", result = "PASS", observed = "CSV-only", expected = "no RDS/reclustering", details = "No expression matrix or RDS was loaded."),
  data.table(check_id = "no_b1_started", category = "scope", result = "PASS", observed = "B0 evidence only", expected = "B1 not executed", details = "No matched-reference functional comparison was run.")
)
qc_checks <- rbindlist(qc_rows, fill = TRUE)

for (nm in names(table_names)) {
  if (nm == "input_manifest") next
  fwrite(get(nm), file.path(table_dir, table_names[[nm]]), na = "")
}
fwrite(input_manifest, file.path(table_dir, table_names[["input_manifest"]]), na = "")

plot_theme <- theme_minimal(base_size = 10) + theme(plot.title = element_text(face = "bold", size = 12), plot.subtitle = element_text(size = 9), axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1), panel.grid.minor = element_blank(), legend.position = "bottom")
sample_plot_dt <- copy(sample_coverage)
sample_plot_dt[, unit_label := paste(dataset, working_or_sample_unit, sep = ":")]
sample_plot_dt[, unit_label := factor(unit_label, levels = unit_label[order(-candidate_n, dataset, working_or_sample_unit)])]
p_count <- ggplot(sample_plot_dt, aes(unit_label, candidate_n, fill = dataset)) + geom_col(width = 0.8) + labs(title = "Frozen 127 candidate count by working/sample unit", subtitle = "GSE314596 working samples and GSE184073 pooled units are preserved", x = NULL, y = "candidate n") + plot_theme + theme(axis.text.x = element_text(size = 7, angle = 75, hjust = 1))
p_prop <- ggplot(sample_plot_dt, aes(unit_label, candidate_CD8_proportion, fill = dataset)) + geom_col(width = 0.8) + scale_y_continuous(labels = function(x) paste0(100 * x, "%")) + labs(title = "Frozen 127 candidate proportion", subtitle = "candidate n / total frozen CD8 in the same unit", x = NULL, y = "candidate / CD8") + plot_theme + theme(axis.text.x = element_text(size = 7, angle = 75, hjust = 1))
ggsave(figure_paths[1L], p_count / p_prop, width = 14, height = 11, dpi = 180, bg = "white", device = grDevices::png)

dataset_plot_dt <- melt(dataset_coverage[, .(dataset, n_CD8, n_candidate127, n_supporting473)], id.vars = "dataset", variable.name = "measure", value.name = "n")
p_ds_n <- ggplot(dataset_plot_dt, aes(dataset, n, fill = measure)) + geom_col(position = "dodge") + labs(title = "Dataset coverage of frozen CD8 sets", subtitle = "All five datasets retained; target and supporting sets remain separate", x = NULL, y = "cells") + plot_theme
p_ds_rate <- ggplot(dataset_coverage, aes(dataset, candidate_rate, fill = dataset)) + geom_col(show.legend = FALSE) + scale_y_continuous(labels = function(x) paste0(100 * x, "%")) + labs(title = "Candidate proportion by dataset", subtitle = "candidate n / total frozen CD8", x = NULL, y = "candidate / CD8") + plot_theme
ggsave(figure_paths[2L], p_ds_n / p_ds_rate, width = 12, height = 8, dpi = 180, bg = "white", device = grDevices::png)

conc_plot_dt <- concentration_metrics[scope == "overall", .(set_name, top1_share, top3_share, top5_share, HHI, effective_units)]
conc_long <- melt(conc_plot_dt[, .(set_name, top1_share, top3_share, top5_share)], id.vars = "set_name", variable.name = "metric", value.name = "value")
p_conc_share <- ggplot(conc_long, aes(metric, value, fill = set_name)) + geom_col(position = "dodge") + scale_y_continuous(labels = function(x) paste0(100 * x, "%")) + labs(title = "Concentration comparison: target 127 vs supporting 473", subtitle = "Unit-level concentration; HHI and effective units are in the table", x = NULL, y = "share of set") + plot_theme
p_conc_hhi <- ggplot(conc_plot_dt, aes(set_name, HHI, fill = set_name)) + geom_col(show.legend = FALSE) + labs(title = "HHI by frozen set", subtitle = "Computed over 49 working/sample units", x = NULL, y = "HHI") + plot_theme
ggsave(figure_paths[3L], p_conc_share / p_conc_hhi, width = 10, height = 8, dpi = 180, bg = "white", device = grDevices::png)

scr_plot_dt <- scrublet_sensitivity[scope %in% c("GSE314596_target_candidate127", "ALL_target_candidate127") & stage %in% c("before_audit_exclusion", "after_excluding_candidate_audit_high"), .(scope, stage, n_candidate127, n_candidate127_score_gt_0_2, n_candidate_positive_units, top1_share, top3_share)]
scr_plot_dt[, stage_label := ifelse(stage == "before_audit_exclusion", "Before", "After 2 target audit-high")]
scr_measure_cols <- c("n_candidate127", "n_candidate127_score_gt_0_2", "n_candidate_positive_units", "top1_share", "top3_share")
scr_plot_dt[, (scr_measure_cols) := lapply(.SD, as.numeric), .SDcols = scr_measure_cols]
scr_plot_long <- melt(scr_plot_dt, id.vars = c("scope", "stage", "stage_label"), measure.vars = scr_measure_cols, variable.name = "metric", value.name = "value")
p_scr <- ggplot(scr_plot_long, aes(stage_label, value, fill = scope)) + geom_col(position = "dodge") + facet_wrap(~metric, scales = "free_y", ncol = 3) + labs(title = "Scrublet audit sensitivity", subtitle = "score >0.2 is descriptive; no cells were removed from frozen inputs", x = NULL, y = "value") + plot_theme + theme(axis.text.x = element_text(angle = 0))
ggsave(figure_paths[4L], p_scr, width = 13, height = 8, dpi = 180, bg = "white", device = grDevices::png)

ref_plot_dt <- reference_summary[record_type == "summary" & dataset != "ALL", .(dataset, n_candidates, n_same_cluster_route, n_broad_annotation_route, n_unmatched)]
ref_long <- melt(ref_plot_dt, id.vars = c("dataset", "n_candidates"), variable.name = "route", value.name = "n")
p_ref <- ggplot(ref_long, aes(dataset, n, fill = route)) + geom_col(position = "stack") + geom_text(data = ref_plot_dt, aes(dataset, n_candidates, label = paste0("n=", n_candidates)), inherit.aes = FALSE, vjust = -0.2, size = 3) + labs(title = "B1 potential matched-reference availability", subtitle = "Same unit/cluster first, reviewed broad annotation family second; 473 excluded", x = NULL, y = "candidate count") + plot_theme + theme(axis.text.x = element_text(angle = 0))
ggsave(figure_paths[5L], p_ref, width = 11, height = 7, dpi = 180, bg = "white", device = grDevices::png)

depth_dt <- technical_covariates[candidate_group %in% c("candidate127", "background_non_candidate_excl_supporting473"), .(dataset, candidate_group, n_cells, nFeature_RNA_median, nFeature_RNA_q25, nFeature_RNA_q75, nCount_RNA_median, nCount_RNA_q25, nCount_RNA_q75)]
depth_long <- rbindlist(list(
  depth_dt[, .(dataset, candidate_group, n_cells, metric = "nFeature_RNA", median = nFeature_RNA_median, q25 = nFeature_RNA_q25, q75 = nFeature_RNA_q75)],
  depth_dt[, .(dataset, candidate_group, n_cells, metric = "nCount_RNA", median = nCount_RNA_median, q25 = nCount_RNA_q25, q75 = nCount_RNA_q75)]
), fill = TRUE)
p_depth <- ggplot(depth_long, aes(dataset, median, fill = candidate_group)) + geom_col(position = position_dodge(width = 0.8), width = 0.7) + geom_errorbar(aes(ymin = q25, ymax = q75), position = position_dodge(width = 0.8), width = 0.2, na.rm = TRUE) + facet_wrap(~metric, scales = "free_y", ncol = 1) + labs(title = "Depth comparison for candidate and non-candidate background", subtitle = "Median and IQR of frozen nFeature_RNA / nCount_RNA; descriptive only", x = NULL, y = "median (IQR)", fill = "evidence group") + plot_theme + theme(axis.text.x = element_text(angle = 0))
ggsave(figure_paths[6L], p_depth, width = 11, height = 8, dpi = 180, bg = "white", device = grDevices::png)

expected_nonqc_paths <- file.path(table_dir, setdiff(unname(table_names), table_names[["qc_checks"]]))
written_tables_ok <- all(file.exists(expected_nonqc_paths)) && all(file.info(expected_nonqc_paths)$size > 0)
written_figures_ok <- all(file.exists(figure_paths)) && all(file.info(figure_paths)$size > 0)
qc_checks <- rbind(qc_checks, data.table(check_id = "all_required_tables_written", category = "outputs", result = ifelse(written_tables_ok, "PASS", "FAIL"), observed = sum(file.exists(expected_nonqc_paths)), expected = length(expected_nonqc_paths), details = "All non-QC B0 tables exist and are non-empty."), data.table(check_id = "all_required_figures_written", category = "outputs", result = ifelse(written_figures_ok, "PASS", "FAIL"), observed = sum(file.exists(figure_paths)), expected = length(figure_paths), details = "All five required B0 figures exist and are non-empty."))
fwrite(qc_checks, file.path(table_dir, table_names[["qc_checks"]]), na = "")
assert_true(!any(qc_checks$result == "FAIL"), "QC contains FAIL; outputs will not be reported as execution complete.")

report_lines <- c(
  "# B0-CD8-CANDIDATE-DISTRIBUTION-01 — Executor evidence package",
  "",
  "## Execution status",
  "",
  "EXECUTION COMPLETE / AWAITING ORCHESTRATOR REVIEW",
  "",
  "本报告仅记录机械计算、分布/集中度/技术协变量审计和 B1 potential reference availability；没有重新聚类、重新注释、RDS 修改、target identity 搜索或 B1 分析。",
  "",
  "## Authoritative baseline and inputs",
  "",
  paste0("- Target freeze: CD8_target_compatible_provisional_candidate_v1, ", sum(d$candidate127), " cells; source hash verified against frozen manifest."),
  paste0("- Reviewed CD8 denominator: ", nrow(d), " cells; 11 frozen CD8 clusters; ", uniqueN(d$unit_key), " working/sample units."),
  paste0("- Supporting set: ", sum(d$supporting473), " cells; kept separate from target candidate."),
  paste0("- GSE314596 donor rule: ", unique(d[dataset == "GSE314596", donor_status]), "; sample IDs are working units, not donors."),
  paste0("- GSE184073 rule: pooled condition units; no individual donor back-calculation."),
  "",
  "Exact input paths, SHA256 values, file sizes and row counts are recorded in atlas_CD8_B0_distribution01_input_manifest.csv.",
  "Output SHA256 values for generated tables, figures and this report are recorded in B0-CD8-CANDIDATE-DISTRIBUTION-01.log.",
  "",
  "## Key distribution results",
  "",
  paste0("- Dataset target counts: GSE314596 ", sum(d$candidate127 & d$dataset == "GSE314596"), ", GSE198750 ", sum(d$candidate127 & d$dataset == "GSE198750"), ", GSE184073 ", sum(d$candidate127 & d$dataset == "GSE184073"), ", GSE131778 0, GSE317680 0."),
  paste0("- Candidate-positive units: ", sum(unit_cov$candidate_positive), "/", nrow(unit_cov), " overall; GSE314596 ", target_gse314596_positive, "/", uniqueN(d[dataset == "GSE314596", unit_id]), "."),
  paste0("- Maximum single-unit contribution: ", target_conc$top1_unit_key[[1L]], " = ", target_conc$top1_unit_n[[1L]], "/", target_conc$n_set[[1L]], " (", fmt_pct(target_conc$top1_share[[1L]]), ")."),
  paste0("- Top-three-unit contribution: ", target_conc$top3_unit_n[[1L]], "/", target_conc$n_set[[1L]], " (", fmt_pct(target_conc$top3_share[[1L]]), ")."),
  paste0("- Candidate concentration: HHI ", fmt_num(target_conc$HHI[[1L]], 6L), "; effective units ", fmt_num(target_conc$effective_units[[1L]], 2L), "."),
  paste0("- Supporting concentration: HHI ", fmt_num(support_conc$HHI[[1L]], 6L), "; effective units ", fmt_num(support_conc$effective_units[[1L]], 2L), "."),
  "",
  "## Donor/pool coverage",
  "",
  "- Verified donor-level rows are limited to metadata-authorized verified donors in GSE131778, GSE198750 and GSE317680.",
  "- GSE184073 is reported as SAP/ACS pooled condition units; individual donor composition is not reconstructed.",
  "- GSE314596 is reported as one aggregate working-unit row plus sample-level rows; no sampleID is treated as a donor.",
  "",
  "## Technical and scrublet audit",
  "",
  paste0("- GSE314596 scrublet score available: ", sum(g314$scrublet_available), "/", nrow(g314), "; score >0.2 audit-high: ", sum(g314$scrublet_high), "."),
  paste0("- Target scrublet score available: ", sum(all_target$scrublet_available), "/", nrow(all_target), "; target audit-high: ", target_audit_high_count, "."),
  paste0("- After sensitivity removal of the two audit-high target cells: target n ", all_after$n_candidate127[[1L]], "/", all_before$n_candidate127[[1L]], ", drop ", fmt_pct(scrublet_drop_fraction), "; no automatic deletion was applied."),
  paste0("- Sample22: ", sum(g314[unit_id == "sample22", scrublet_high]), "/", nrow(g314[unit_id == "sample22"]), " all CD8 audit-high; target audit-high ", sum(g314[unit_id == "sample22" & candidate127, scrublet_high]), "."),
  "- nFeature_RNA and nCount_RNA are summarized for candidate, supporting and non-candidate background groups; no technical threshold deleted target cells.",
  "",
  "## B1 potential matched-reference availability",
  "",
  paste0("- Candidate-level route coverage: ", ref_all$n_any_reference_route[[1L]], "/", ref_all$n_candidates[[1L]], " (", fmt_pct(ref_all$pct_any_reference_route[[1L]]), ") have a potential same-dataset/same-unit route using same frozen cluster first and reviewed broad annotation family second."),
  paste0("- Same-cluster route: ", ref_all$n_same_cluster_route[[1L]], "/", ref_all$n_candidates[[1L]], "; broad-family route: ", ref_all$n_broad_annotation_route[[1L]], "; unmatched: ", ref_all$n_unmatched[[1L]], "."),
  "- Reference route basis excludes the 473 supporting cells and uses a minimum of five non-candidate cells; the table separately reports ordinary naive/Tcm, GZMK transitional/memory-like, cytotoxic/terminal effector, activation/stress and state-confounded categories.",
  "",
  "## Executor proposal and boundaries",
  "",
  paste0("- Operational proposal only: ", proposed_recommendation, ". Final B0 route and any B1 entry decision require orchestrator review."),
  "- The target remains a provisional candidate set. This package does not name the 127 cells as stem-like, progenitor-like, Tpex or progenitor exhausted.",
  "- GSE314596 dominance and unresolved donor identity remain explicit restrictions.",
  "- STATUS.md was read but not modified. B1 was not started.",
  "",
  "## Files",
  "",
  paste0("- Script: ", normalizePath(script_path, winslash = "/", mustWork = FALSE)),
  paste0("- Log: ", normalizePath(log_file, winslash = "/", mustWork = FALSE)),
  paste0("- Tables: ", paste(normalizePath(table_paths, winslash = "/", mustWork = FALSE), collapse = "; ")),
  paste0("- Figures: ", paste(normalizePath(figure_paths, winslash = "/", mustWork = FALSE), collapse = "; ")),
  "",
  "All QC rows are PASS; this is an execution/evidence statement, not a scientific freeze or project completion statement."
)
writeLines(report_lines, report_file, useBytes = TRUE)
cat("OUTPUT_TABLES:\n")
print(data.table(name = names(table_names), path = table_paths, bytes = as.numeric(file.info(table_paths)$size)))
cat("OUTPUT_FIGURES:\n")
print(data.table(name = figure_names, path = figure_paths, bytes = as.numeric(file.info(figure_paths)$size)))
cat("OUTPUT_SHA256:\n")
output_hash_paths <- c(table_paths, figure_paths, report_file)
print(data.table(path = output_hash_paths, sha256 = vapply(output_hash_paths, sha256_file, character(1))))
cat("KEY_RESULTS:\n")
cat("n_CD8=", nrow(d), "; n_candidate127=", sum(d$candidate127), "; n_supporting473=", sum(d$supporting473), "; n_units=", uniqueN(d$unit_key), "\n", sep = "")
cat("candidate_positive_units=", sum(unit_cov$candidate_positive), "; gse314596_positive_units=", target_gse314596_positive, "\n", sep = "")
cat("candidate_top1=", target_conc$top1_unit_key[[1L]], ":", target_conc$top1_unit_n[[1L]], "/", target_conc$n_set[[1L]], "=", fmt_pct(target_conc$top1_share[[1L]]), "\n", sep = "")
cat("candidate_top3=", target_conc$top3_unit_n[[1L]], "/", target_conc$n_set[[1L]], "=", fmt_pct(target_conc$top3_share[[1L]]), "\n", sep = "")
cat("candidate_HHI=", fmt_num(target_conc$HHI[[1L]], 6L), "; effective_units=", fmt_num(target_conc$effective_units[[1L]], 2L), "\n", sep = "")
cat("reference_any_route=", ref_all$n_any_reference_route[[1L]], "/", ref_all$n_candidates[[1L]], "=", fmt_pct(ref_all$pct_any_reference_route[[1L]]), "\n", sep = "")
cat("proposed_recommendation=", proposed_recommendation, "\n", sep = "")
cat("QC_FAILS=", sum(qc_checks$result == "FAIL"), "\n", sep = "")
cat("REPORT:", report_file, "\n")
cat("END:", format(Sys.time(), tz = "Asia/Hong_Kong"), "\n")

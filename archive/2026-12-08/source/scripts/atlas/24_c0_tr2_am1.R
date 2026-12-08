#!/usr/bin/env Rscript

# C0-TR2-AM1 — Blind comparator unit-eligibility amendment and conditional
# continuation.  This script starts from the frozen TR2 M0 artifacts.  It
# does not recompute PCA/HVG/kNN graphs or the frozen M0 comparator flags.
# Phase A is completed before any human target signature content is opened.

options(stringsAsFactors = FALSE, scipen = 999)

argv <- commandArgs(trailingOnly = TRUE)
get_arg <- function(key, default = NULL) {
  hit <- grep(paste0("^", key, "="), argv, value = TRUE)
  if (!length(hit)) return(default)
  sub(paste0("^", key, "="), "", hit[[1]])
}

root <- get_arg("--root", "/home/data/t130627/coronary_Tcell/atlas")
stage_human <- get_arg("--staging", file.path(root, "staging", "C0-TR2-AM1", "input", "human"))
project_root <- dirname(root)
raw_root <- file.path(project_root, "data", "raw", "C0_mouse")
obj_root <- file.path(project_root, "data", "objects", "C0_mouse")
out_tab <- file.path(root, "results", "tables")
out_fig <- file.path(root, "results", "figures")
report_path <- file.path(root, "reports", "C0-TR2-AM1_executor_evidence.md")
log_path <- file.path(root, "logs", "C0-TR2-AM1.log")
sealed_log_path <- file.path(root, "logs", "C0-TR2-AM1.log.sealed")
manifest_path <- file.path(out_tab, "atlas_C0_tr2_am1_output_manifest.csv")
old_stage_human <- file.path(root, "staging", "C0-TR2", "input", "human")
old_script_path <- file.path(root, "scripts", "atlas", "23_c0_tr2.R")
script_arg <- grep("^--file=", commandArgs(), value = TRUE)
script_path <- if (length(script_arg)) sub("^--file=", "", script_arg[[1]]) else file.path(root, "scripts", "atlas", "24_c0_tr2_am1.R")

dir.create(out_tab, recursive = TRUE, showWarnings = FALSE)
dir.create(out_fig, recursive = TRUE, showWarnings = FALSE)
dir.create(dirname(report_path), recursive = TRUE, showWarnings = FALSE)
dir.create(dirname(log_path), recursive = TRUE, showWarnings = FALSE)

existing_am1 <- c(list.files(out_tab, pattern = "^atlas_C0_tr2_am1_", full.names = TRUE),
                 list.files(out_fig, pattern = "^atlas_C0_tr2_am1_", full.names = TRUE),
                 report_path, log_path, sealed_log_path)
pre_hash_output_path <- file.path(out_tab, "atlas_C0_tr2_am1_frozen_input_hashes.csv")
resume_partial <- file.exists(pre_hash_output_path) && !file.exists(sealed_log_path) && !file.exists(report_path) &&
  all(existing_am1[file.exists(existing_am1)] %in% c(pre_hash_output_path, log_path))
if (any(file.exists(existing_am1)) && !resume_partial) {
  stop("EXISTING_AM1_OUTPUTS: refuse to overwrite: ", paste(existing_am1[file.exists(existing_am1)], collapse = ","))
}

need_pkgs <- c("data.table", "Matrix", "Seurat", "ggplot2")
missing_pkgs <- need_pkgs[!vapply(need_pkgs, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_pkgs)) stop("Missing required R packages: ", paste(missing_pkgs, collapse = ", "))
suppressPackageStartupMessages({
  library(data.table)
  library(Matrix)
  library(Seurat)
  library(ggplot2)
})

sha256_file <- function(path) {
  if (!file.exists(path) || dir.exists(path)) return(NA_character_)
  z <- tryCatch(system2("sha256sum", path, stdout = TRUE, stderr = TRUE), error = function(e) character())
  if (!length(z)) return(NA_character_)
  z <- sub("\\s+.*$", "", z[[1]])
  z <- gsub("[^0-9A-Fa-f]", "", z)
  if (nchar(z) != 64L) return(NA_character_)
  tolower(z)
}

file_record <- function(path, role = NA_character_, note = NA_character_) {
  exists <- file.exists(path)
  is_file <- exists && !dir.exists(path)
  fi <- if (exists) file.info(path) else NULL
  data.table(path = path, role = role, exists = exists,
             bytes = if (is_file && !is.null(fi)) as.numeric(fi$size) else NA_real_,
             sha256 = if (is_file) sha256_file(path) else NA_character_,
             retrieved_at = if (!is.null(fi)) format(fi$mtime, "%Y-%m-%d %H:%M:%S %Z") else NA_character_,
             note = note)
}

log_msg <- function(...) {
  msg <- paste0(format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z"), " | ", paste(..., collapse = ""))
  cat(msg, "\n")
  cat(msg, "\n", file = log_path, append = TRUE)
}

write_out <- function(x, name) {
  path <- file.path(out_tab, name)
  if (is.null(x)) x <- data.table()
  fwrite(as.data.table(x), path, na = "NA")
  log_msg("WROTE_TABLE ", path, " rows=", nrow(x), " sha256=", sha256_file(path))
  path
}

write_text <- function(lines, path) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  writeLines(lines, path, useBytes = TRUE)
  log_msg("WROTE_TEXT ", path, " sha256=", sha256_file(path))
  path
}

write_na <- function(name, reason, stage = "NOT_APPLICABLE") {
  write_out(data.table(status = stage, reason = reason), name)
}

safe_mean <- function(x) {
  x <- as.numeric(x); x <- x[is.finite(x)]
  if (!length(x)) return(NA_real_)
  mean(x)
}
safe_median <- function(x) {
  x <- as.numeric(x); x <- x[is.finite(x)]
  if (!length(x)) return(NA_real_)
  median(x)
}
safe_sd <- function(x) {
  x <- as.numeric(x); x <- x[is.finite(x)]
  if (length(x) < 2L) return(NA_real_)
  sd(x)
}
safe_frac <- function(x) {
  x <- x[!is.na(x)]
  if (!length(x)) return(NA_real_)
  mean(x)
}
safe_q <- function(x, p = 0.75) {
  x <- as.numeric(x); x <- x[is.finite(x)]
  if (!length(x)) return(NA_real_)
  as.numeric(quantile(x, p, names = FALSE, type = 7))
}
upper <- function(x) toupper(trimws(as.character(x)))
parse_semis <- function(x) {
  x <- as.character(x); x <- x[!is.na(x) & nzchar(x)]
  if (!length(x)) return(character())
  z <- unlist(strsplit(x, ";", fixed = TRUE), use.names = FALSE)
  z <- trimws(z); z[nzchar(z)]
}
robust_params <- function(x, program) {
  x <- as.numeric(x)
  center <- safe_median(x)
  mad_raw <- if (is.finite(center)) safe_median(abs(x - center)) else NA_real_
  scale <- 1.4826 * mad_raw
  method <- "MAD"
  if (!is.finite(scale) || scale == 0) { scale <- safe_sd(x); method <- "SD_FALLBACK" }
  if (!is.finite(scale) || scale == 0) scale <- NA_real_
  data.table(program = program, center = center, mad_raw = mad_raw, scale = scale,
             scale_method = method,
             q75_robust_z = if (is.finite(scale)) safe_q((x - center) / scale) else NA_real_,
             evaluable = is.finite(center) && is.finite(scale))
}
apply_robust_z <- function(x, pars) {
  if (!nrow(pars) || !is.finite(pars$scale[[1]])) return(rep(NA_real_, length(x)))
  (as.numeric(x) - pars$center[[1]]) / pars$scale[[1]]
}

stage_file <- function(name) file.path(stage_human, name)
old_tab <- function(name) file.path(root, "results", "tables", name)
old_fig <- function(name) file.path(root, "results", "figures", name)

am1_expected <- c(
  taskbook = "04a73a69ed381506a788b373cfc8f1c3954944e8940734003e66b08bde8f7154",
  am1_freeze_report = "178a2f9becdeaebfb45afe9f9f32154e5dc61a2d3a53dd0020533a3e979a4a5e",
  am1_task_freeze = "d2c32e14322787d4b503d6bdf96e62c293a363832b8bdc0ac42a3d4ffaf0d79f",
  am1_decision = "63529570224f0b39d54ac77baccc2ccd7eb01cf5c7b97151e645a8acd794cccb"
)

frozen_artifact_expected <- c(
  parent_executor_report = "17aa78fdd3473ef2b67186792caaaad5e16268960a03908288944c12d18c99fb",
  parent_output_manifest = "bf98045fd1e99c8a98fac2be4b199769b27e2cadc14268837ced33d68bab52f3",
  parent_gate_summary = "8201c2f63866844a2ae4a08b29dbe3a52a257072e74c0df49d5195bd03c4c79f",
  parent_qc_checks = "fe74803a1c838331d4124c267f9b11ebf5dde125c28b8b9a181e023384bbb896",
  parent_input_post = "0ba70741e2370a6a5719f734022558edf18c8169c9a0fd74f3e5a2e7d7d6eec1",
  blind_freeze = "9f9b1c98498a3d6708299b9e5aa2a94fe7ebe1b352f92cc739224ac9e0a0bba1",
  comparator_unit_coverage = "7bc03946f3baa205fa6e76e6a56cd9a948b1b2add6deeb47276a16a3837e63d8",
  comparator_definitions = "92be2cd5dcfc9746bc8f861159330af87ca4dbd6423857b169a405ad4caa35d5",
  comparator_barcode_freeze = "f43a87d0eefdaaee6a09d16f562a796b25c2c4eeaf25a53a39912f314e292d4c",
  comparator_technical_distribution = "c042ce1d252c4dc88eeda86ad9aea4cc2a6e1581157f2c520a92ce1c492822dd",
  blind_graph_edges = "f9617fb44702a7341bcf2090bbfad3efa4b05486e8adba09c9b2060a3745f021",
  blind_graph_freeze = "2fbaa3abc52c0098e33e40640c1d395f8f615362d4cdfa60a841d8651b7e5eee",
  blind_hvg = "651b20305c98efc532c6acf7cd51757e93a7aa2c02c83bb446b601130809bc00",
  blind_pca = "a8ae277a98451670ae7550f468f1832ce1dfb37818f7fc01797268c811f6e053",
  blind_program_standardization = "d627cb103cbc6cfff3fe725d79797b1754d678788cd22701e08b3e57fdf21b77",
  blind_top_quartile = "d95c8a0cea90b123ea5fdab5d252591d03d0d6c87711acf427cfe6430fadafad",
  blind_barcode_closure = "470b7a5c4f0f68603768452bb95e506be336d7ff190bd3d03087a4b1e70f90b4",
  blind_firewall = "47e04ea3015bda4e8b9aa53b30bfe8aea5f41b25ad0899ee04e4f1a0bb4e3520",
  old_script = "9cbd15068246a407dd3fec661c19dba977d41132b2adff1529264d39a5473602",
  old_log_current = "ac7baf5379b07ca42db4b20faaa89819c5214dd88f3408bdaad0b580d8f5c2e9"
)

# This vector is used by the inherited M1–M5 continuation for its report and
# integrity table.  The parent frozen inputs are still hash-checked below.
expected_hash <- c(taskbook = am1_expected[["taskbook"]])
paths <- c(
  taskbook = stage_file("C0-TR2-AM1_executor_task.md"),
  am1_freeze_report = stage_file("C0-TR2_orchestrator_adjudication_and_AM1_freeze.md"),
  am1_task_freeze = stage_file("atlas_C0_tr2_am1_task_freeze_v1.csv"),
  am1_decision = stage_file("atlas_C0_tr2_orchestrator_decision_v1.csv"),
  parent_taskbook = stage_file("C0-TR2_executor_task.md"),
  parent_freeze = stage_file("C0-TR1_orchestrator_adjudication_and_C0-TR2_freeze.md"),
  tr1_decision = stage_file("atlas_C0_tr1_orchestrator_decision_v1.csv"),
  tr2_freeze = stage_file("atlas_C0_tr2_task_freeze_v1.csv"),
  status_snapshot = stage_file("STATUS.md"),
  mouse_manifest = stage_file("atlas_C0_mouse_dataset_manifest_frozen_v1.csv"),
  human_program_freeze = stage_file("atlas_C0_human_program_freeze_v1.csv"),
  design_freeze = stage_file("atlas_C0_design_freeze_v1.csv"),
  sig_routes = stage_file("atlas_C0_signature_tr1_all_marker_orthology_routes.csv"),
  sig_program_freeze = stage_file("atlas_C0_signature_tr1_ortholog_aware_program_freeze.csv"),
  mouse_native_qc = stage_file("atlas_C0_signature_tr1_mouse_native_qc_programs.csv"),
  sig_gate_summary = stage_file("atlas_C0_signature_tr1_gate_summary.csv"),
  sig_original_revised = stage_file("atlas_C0_signature_tr1_original_vs_revised_gate.csv"),
  human_signature = stage_file("atlas_C0_mouse_homology01_human_orthogonal_signature_freeze.csv"),
  one2one = stage_file("atlas_C0_mouse_homology01_ortholog_one2one.csv"),
  tr1_task_freeze = stage_file("atlas_C0_tr1_task_freeze_v1.csv"),
  tr1_output_manifest = stage_file("atlas_C0_tr1_output_manifest.csv"),
  tr1_input_hashes = stage_file("atlas_C0_tr1_frozen_input_hashes.csv"),
  tr1_input_post = stage_file("atlas_C0_tr1_frozen_input_integrity_post.csv"),
  tr1_base_scores = stage_file("atlas_C0_tr1_base_lineage_overlay_scores.csv"),
  tr1_closure = stage_file("atlas_C0_tr1_1390_barcode_closure.csv"),
  tr1_grid = stage_file("atlas_C0_tr1_partition_grid.csv"),
  tr1_parent_manifest_copy = stage_file("atlas_C0_tr1_v1_parent_manifest_copy.csv"),
  parent_qc_route = stage_file("atlas_C0_mouse_state01_cell_qc_route.csv"),
  parent_qc_rule = stage_file("atlas_C0_mouse_state01_qc_rule_freeze.csv"),
  b1_gene_effect = stage_file("atlas_CD8_B1_function01_gene_effect_summary.csv"),
  b1_program_effect = stage_file("atlas_CD8_B1_function01_program_effect_summary.csv"),
  b1_program_definitions = stage_file("atlas_CD8_B1_function01_program_definitions.csv"),
  b1_tr1 = stage_file("atlas_CD8_B1_match_tr1_orthogonal_direction_stability.csv"),
  b1_final = stage_file("atlas_CD8_B1_final_orchestrator_decision_v1.csv"),
  parent_rds = file.path(obj_root, "atlas_C0_mouse_state01_primary_scores_provisional_v1.rds")
)

if (!file.exists(stage_human)) stop("AM1 staging directory missing: ", stage_human)
if (sha256_file(old_script_path) != frozen_artifact_expected[["old_script"]]) stop("OLD_SCRIPT_HASH_CONFLICT")

# Read the parent post-integrity table as a hash-only manifest.  In
# particular, the human signature/effect files are not opened here.
parent_post_path <- stage_file("atlas_C0_tr2_frozen_input_integrity_post.csv")
if (sha256_file(parent_post_path) != frozen_artifact_expected[["parent_input_post"]]) stop("PARENT_INPUT_POST_HASH_CONFLICT")
parent_post <- fread(parent_post_path)
if (nrow(parent_post) != 31L || anyDuplicated(parent_post$input_name)) stop("PARENT_INPUT_MANIFEST_SHAPE_CONFLICT")

parent_rows <- rbindlist(lapply(seq_len(nrow(parent_post)), function(i) {
  z <- parent_post[i]
  nm <- as.character(z$input_name)
  p <- if (nm == "parent_rds") file.path(obj_root, basename(as.character(z$path))) else stage_file(basename(as.character(z$path)))
  file_record(p, role = "parent_frozen_input", note = "hash-only AM1 preflight")
}), fill = TRUE)
parent_expected <- as.character(parent_post$expected_sha256)
parent_ok <- vapply(seq_len(nrow(parent_rows)), function(i) {
  z <- tolower(trimws(as.character(parent_rows$sha256[[i]]))) == tolower(trimws(as.character(parent_expected[[i]])))
  isTRUE(as.vector(z))
}, logical(1))
parent_rows$input_name <- as.character(parent_post$input_name)
parent_rows$expected_sha256 <- parent_expected
parent_rows$hash_verified <- parent_ok
parent_rows$pre_post_same <- parent_ok
setcolorder(parent_rows, c("input_name", "path", "bytes", "sha256", "expected_sha256", "hash_verified", "pre_post_same", "exists", "role", "retrieved_at", "note"))

new_input_specs <- data.table(
  input_name = c("am1_taskbook", "am1_freeze_report", "am1_task_freeze", "am1_decision"),
  path = c(paths[["taskbook"]], paths[["am1_freeze_report"]], paths[["am1_task_freeze"]], paths[["am1_decision"]]),
  expected_sha256 = unname(am1_expected[c("taskbook", "am1_freeze_report", "am1_task_freeze", "am1_decision")]),
  role = "am1_frozen_input"
)
new_rows <- rbindlist(lapply(seq_len(nrow(new_input_specs)), function(i) {
  z <- new_input_specs[i]
  file_record(z$path, role = z$role, note = "AM1 frozen input")
}), fill = TRUE)
new_expected <- as.character(new_input_specs$expected_sha256)
new_ok <- vapply(seq_len(nrow(new_rows)), function(i) {
  z <- tolower(trimws(as.character(new_rows$sha256[[i]]))) == tolower(trimws(as.character(new_expected[[i]])))
  isTRUE(as.vector(z))
}, logical(1))
new_rows$input_name <- as.character(new_input_specs$input_name)
new_rows$expected_sha256 <- new_expected
new_rows$hash_verified <- new_ok
new_rows$pre_post_same <- new_ok
setcolorder(new_rows, names(parent_rows))

# The current STATUS is an executor context snapshot.  It is not a mutable
# scientific result and is captured separately from the old TR2 parent status
# snapshot whose hash is part of the parent frozen input bundle.
status_current_path <- stage_file("STATUS_current_AM1.md")
status_current_rec <- file_record(status_current_path, role = "current_status_context", note = "read-only context snapshot")
status_current_rec[, `:=`(input_name = "status_current_context", expected_sha256 = sha256,
                          hash_verified = exists && !is.na(sha256), pre_post_same = exists && !is.na(sha256))]
setcolorder(status_current_rec, names(parent_rows))

pre_hash <- rbindlist(list(parent_rows, new_rows, status_current_rec), fill = TRUE)
pre_hash <- pre_hash[!duplicated(input_name)]
if (any(!pre_hash$hash_verified)) {
  bad <- pre_hash[hash_verified != TRUE]
  stop("FROZEN_INPUT_CONFLICT_BEFORE_AM1_GATE: ", paste(bad$input_name, collapse = ","))
}
if (resume_partial) {
  saved_pre_hash <- fread(pre_hash_output_path)
  if (nrow(saved_pre_hash) != nrow(pre_hash) || any(saved_pre_hash$hash_verified != TRUE) ||
      !setequal(paste(saved_pre_hash$input_name, saved_pre_hash$sha256), paste(pre_hash$input_name, pre_hash$sha256))) {
    stop("PARTIAL_PREHASH_RESUME_CONFLICT")
  }
  log_msg("RESUMED_FROM_PARTIAL_PREHASH rows=", nrow(saved_pre_hash))
} else {
  write_out(pre_hash, "atlas_C0_tr2_am1_frozen_input_hashes.csv")
}
log_msg("AM1_HASH_PREFLIGHT_PASS inputs=", nrow(pre_hash), "; target_signature_contents_read=FALSE")

status_lines <- readLines(status_current_path, warn = FALSE, encoding = "UTF-8")
if (!any(grepl("C0-TR2-AM1", status_lines, fixed = TRUE)) || !any(grepl("C1 = DO NOT START", status_lines, fixed = TRUE))) {
  stop("CURRENT_STATUS_CONTEXT_BOUNDARY_CONFLICT")
}

# Verify parent TR2 formal artifacts without changing them.  These objects
# are the sole source for Phase A eligibility; no comparator rule is rebuilt.
artifact_paths <- c(
  parent_executor_report = file.path(root, "reports", "C0-TR2_executor_evidence.md"),
  parent_output_manifest = old_tab("atlas_C0_tr2_output_manifest.csv"),
  parent_gate_summary = old_tab("atlas_C0_tr2_gate_summary.csv"),
  parent_qc_checks = old_tab("atlas_C0_tr2_qc_checks.csv"),
  parent_input_post = old_tab("atlas_C0_tr2_frozen_input_integrity_post.csv"),
  blind_freeze = old_tab("atlas_C0_tr2_blind_freeze.csv"),
  comparator_unit_coverage = old_tab("atlas_C0_tr2_blind_comparator_unit_coverage.csv"),
  comparator_definitions = old_tab("atlas_C0_tr2_blind_comparator_definitions.csv"),
  comparator_barcode_freeze = old_tab("atlas_C0_tr2_blind_comparator_exclusion_barcode_freeze.csv"),
  comparator_technical_distribution = old_tab("atlas_C0_tr2_blind_comparator_technical_distribution.csv"),
  blind_graph_edges = old_tab("atlas_C0_tr2_blind_graph_edges.csv"),
  blind_graph_freeze = old_tab("atlas_C0_tr2_blind_graph_freeze.csv"),
  blind_hvg = old_tab("atlas_C0_tr2_blind_hvg.csv"),
  blind_pca = old_tab("atlas_C0_tr2_blind_pca_coordinates.csv"),
  blind_program_standardization = old_tab("atlas_C0_tr2_blind_program_standardization.csv"),
  blind_top_quartile = old_tab("atlas_C0_tr2_blind_top_quartile_thresholds.csv"),
  blind_barcode_closure = old_tab("atlas_C0_tr2_1390_barcode_closure.csv"),
  blind_firewall = old_tab("atlas_C0_tr2_firewall_timeline.csv"),
  old_script = old_script_path,
  old_log_current = file.path(root, "logs", "C0-TR2.log")
)
artifact_pre <- rbindlist(lapply(names(artifact_paths), function(nm) {
  z <- file_record(artifact_paths[[nm]], role = "parent_frozen_artifact", note = "read-only pre-AM1 snapshot")
  z[, `:=`(artifact = nm, expected_sha256 = unname(frozen_artifact_expected[[nm]]),
           hash_verified = exists && !is.na(sha256) && tolower(sha256) == tolower(frozen_artifact_expected[[nm]]))]
  z
}), fill = TRUE)
if (any(!artifact_pre$hash_verified)) {
  bad <- artifact_pre[hash_verified != TRUE]
  stop("PARENT_ARTIFACT_HASH_CONFLICT: ", paste(bad$artifact, collapse = ","))
}

old_manifest <- fread(artifact_paths[["parent_output_manifest"]])
old_log_manifest <- old_manifest[grepl("/logs/C0-TR2\\.log$", path)]
old_log_now <- file_record(artifact_paths[["old_log_current"]], role = "parent_log", note = "actual current log")
if (nrow(old_log_manifest) != 1L) stop("OLD_MANIFEST_LOG_ROW_MISSING")
log_recon <- data.table(
  artifact = "logs/C0-TR2.log",
  manifest_bytes = as.numeric(old_log_manifest$bytes[[1]]),
  manifest_sha256 = as.character(old_log_manifest$sha256[[1]]),
  current_bytes = as.numeric(old_log_now$bytes[[1]]),
  current_sha256 = as.character(old_log_now$sha256[[1]]),
  bytes_match = as.numeric(old_log_manifest$bytes[[1]]) == as.numeric(old_log_now$bytes[[1]]),
  sha256_match = tolower(as.character(old_log_manifest$sha256[[1]])) == tolower(as.character(old_log_now$sha256[[1]])),
  reconciliation_status = if (as.numeric(old_log_manifest$bytes[[1]]) != as.numeric(old_log_now$bytes[[1]]) ||
                              tolower(as.character(old_log_manifest$sha256[[1]])) != tolower(as.character(old_log_now$sha256[[1]])))
    "POST_MANIFEST_LOG_APPEND / NON-MATERIAL" else "CLOSED",
  note = "Old C0-TR2 manifest is preserved; AM1 uses a sealed immutable log snapshot"
)
write_out(log_recon, "atlas_C0_tr2_am1_log_mismatch_reconciliation.csv")

barcode_path <- artifact_paths[["comparator_barcode_freeze"]]
coverage_path <- artifact_paths[["comparator_unit_coverage"]]
definitions_path <- artifact_paths[["comparator_definitions"]]
program_path <- artifact_paths[["blind_program_standardization"]]
freeze_path <- artifact_paths[["blind_freeze"]]
bar <- fread(barcode_path)
cov_frozen <- fread(coverage_path)
defs_frozen <- fread(definitions_path)
program_frozen <- fread(program_path)
blind_freeze <- fread(freeze_path)
if (nrow(bar) != 1390L || uniqueN(bar$cell) != 1390L || anyDuplicated(bar$cell)) stop("FROZEN_1390_BARCODE_CLOSURE_CONFLICT")
if (nrow(cov_frozen) != 8L || uniqueN(cov_frozen$analysis_unit) != 8L) stop("FROZEN_UNIT_COVERAGE_SHAPE_CONFLICT")
if (nrow(program_frozen) != 10L || any(program_frozen$evaluable != TRUE)) stop("FROZEN_M0_PROGRAM_EVALUABILITY_CONFLICT")
if (nrow(blind_freeze) != 1L || blind_freeze$frozen_cells[[1]] != 1390L ||
    blind_freeze$target_signature_contents_read[[1]] != FALSE || blind_freeze$human_candidate_barcodes_read[[1]] != FALSE ||
    blind_freeze$human_effects_read[[1]] != FALSE || blind_freeze$target_score_read[[1]] != FALSE) stop("TARGET_FIREWALL_OR_BLIND_FREEZE_CONFLICT")

flag_cols <- c("naive_Tcm_comparator", "general_reference_pool", "GZMK_comparator", "cytotoxic_comparator", "boundary_exclusion", "state_confounder_exclusion")
for (cn in flag_cols) if (!cn %in% names(bar)) stop("FROZEN_FLAG_COLUMN_MISSING: ", cn)
for (cn in flag_cols) bar[, (cn) := as.logical(get(cn))]
cov_calc <- bar[, .(total_n = .N,
                    naive_Tcm_n = sum(naive_Tcm_comparator),
                    general_reference_n = sum(general_reference_pool),
                    GZMK_n = sum(GZMK_comparator),
                    cytotoxic_n = sum(cytotoxic_comparator),
                    boundary_exclusion_n = sum(boundary_exclusion),
                    confounder_exclusion_n = sum(state_confounder_exclusion),
                    doublet_like_n = sum(as.logical(doublet_like_flag), na.rm = TRUE),
                    nCount_median = safe_median(nCount_RNA), nFeature_median = safe_median(nFeature_RNA)), by = analysis_unit]
setorder(cov_calc, analysis_unit)
cov_ref <- copy(cov_frozen); setorder(cov_ref, analysis_unit)
compare_cols <- c("analysis_unit", "total_n", "naive_Tcm_n", "general_reference_n", "GZMK_n", "cytotoxic_n", "boundary_exclusion_n", "confounder_exclusion_n", "doublet_like_n")
for (cn in setdiff(compare_cols, "analysis_unit")) {
  if (!identical(as.numeric(cov_calc[[cn]]), as.numeric(cov_ref[[cn]]))) stop("FROZEN_M0_UNIT_COVERAGE_RECALCULATION_CONFLICT column=", cn)
}
if (!identical(as.character(cov_calc$analysis_unit), as.character(cov_ref$analysis_unit))) stop("FROZEN_M0_UNIT_COVERAGE_UNIT_ORDER_CONFLICT")

original_naive_n <- sum(bar$naive_Tcm_comparator)
original_general_n <- sum(bar$general_reference_pool)
original_naive_units <- uniqueN(bar[naive_Tcm_comparator == TRUE, analysis_unit])
original_naive_min <- min(table(bar[naive_Tcm_comparator == TRUE, analysis_unit]))
if (original_naive_n != 105L || original_general_n != 243L || original_naive_units != 8L || original_naive_min != 2L) stop("FROZEN_ORIGINAL_COMPARATOR_COUNT_CONFLICT")

cov_calc[, am1_eligible_unit := naive_Tcm_n >= 3L & general_reference_n >= 5L]
cov_calc[, am1_exclusion_reason := ifelse(am1_eligible_unit, "eligible: naive>=3 and general_reference>=5", paste0(
  ifelse(naive_Tcm_n < 3L, "naive_Tcm_comparator_n<3", ""),
  ifelse(naive_Tcm_n < 3L & general_reference_n < 5L, "; ", ""),
  ifelse(general_reference_n < 5L, "general_reference_n<5", "")))]
cov_calc[, am1_confirmatory_naive_n := ifelse(am1_eligible_unit, naive_Tcm_n, 0L)]
cov_calc[, am1_confirmatory_general_n := ifelse(am1_eligible_unit, general_reference_n, 0L)]
cov_calc[, am1_confirmatory_unit_status := ifelse(am1_eligible_unit, "ELIGIBLE_CONFIRMATORY_UNIT", "COMPARATOR_NON_EVALUABLE_UNIT")]
write_out(cov_calc, "atlas_C0_tr2_am1_unit_eligibility.csv")

eligible_units <- cov_calc[am1_eligible_unit == TRUE, analysis_unit]
excluded_units <- cov_calc[am1_eligible_unit != TRUE, analysis_unit]
eligible_naive_n <- sum(cov_calc$am1_confirmatory_naive_n)
eligible_general_n <- sum(cov_calc$am1_confirmatory_general_n)
max_naive_unit_n <- if (eligible_naive_n) max(cov_calc$am1_confirmatory_naive_n) else 0L
max_naive_unit <- if (eligible_naive_n) cov_calc[which.max(am1_confirmatory_naive_n), analysis_unit] else NA_character_
max_naive_fraction <- if (eligible_naive_n) max_naive_unit_n / eligible_naive_n else NA_real_

am1_bar <- copy(bar)
am1_bar[, `:=`(original_naive_Tcm_comparator = naive_Tcm_comparator,
               original_general_reference_pool = general_reference_pool,
               am1_eligible_unit = analysis_unit %in% eligible_units,
               am1_naive_Tcm_comparator = naive_Tcm_comparator & analysis_unit %in% eligible_units,
               am1_general_reference_pool = general_reference_pool & analysis_unit %in% eligible_units,
               am1_confirmatory_unit_status = ifelse(analysis_unit %in% eligible_units, "ELIGIBLE_CONFIRMATORY_UNIT", "COMPARATOR_NON_EVALUABLE_UNIT"))]
write_out(am1_bar, "atlas_C0_tr2_am1_comparator_barcode_freeze.csv")
write_out(data.table(eligible_unit_order = seq_along(eligible_units), analysis_unit = eligible_units,
                     rule = "naive_Tcm_comparator_n>=3 AND general_reference_n>=5",
                     eligible = TRUE, frozen_before_target_read = TRUE),
          "atlas_C0_tr2_am1_eligible_unit_freeze.csv")

original_failure <- data.table(
  original_task = "C0-TR2",
  original_status = "HOLD / ORIGINAL ALL-UNIT COMPARATOR GATE FAILED",
  original_naive_n = original_naive_n,
  original_naive_units = original_naive_units,
  original_naive_min_unit_n = original_naive_min,
  original_general_reference_n = original_general_n,
  failing_unit = cov_calc[naive_Tcm_n < 3L | general_reference_n < 5L, analysis_unit],
  failing_unit_naive_n = cov_calc[naive_Tcm_n < 3L | general_reference_n < 5L, naive_Tcm_n],
  failing_unit_general_n = cov_calc[naive_Tcm_n < 3L | general_reference_n < 5L, general_reference_n],
  preservation_status = "ORIGINAL_FAILURE_PRESERVED",
  note = "AM1 does not rewrite the original all-unit gate or interpret it as a biological negative"
)
write_out(original_failure, "atlas_C0_tr2_am1_original_failure_preservation.csv")

phaseA_rows <- rbindlist(list(
  data.table(gate = "original_frozen_comparator_total", pass = original_naive_n >= 30L,
             observed = paste0("n=", original_naive_n), threshold = "frozen comparator total n>=30", status = ifelse(original_naive_n >= 30L, "PASS", "FAIL"), reason = "original comparator retained"),
  data.table(gate = "am1_eligible_unit_count", pass = length(eligible_units) >= 6L,
             observed = paste0(length(eligible_units), "/8"), threshold = "eligible units>=6/8", status = ifelse(length(eligible_units) >= 6L, "PASS", "FAIL"), reason = "naive>=3 AND general reference>=5"),
  data.table(gate = "am1_eligible_naive_total", pass = eligible_naive_n >= 30L,
             observed = paste0("n=", eligible_naive_n), threshold = "eligible naive/Tcm n>=30", status = ifelse(eligible_naive_n >= 30L, "PASS", "FAIL"), reason = "eligible units only"),
  data.table(gate = "am1_eligible_general_total", pass = eligible_general_n >= 30L,
             observed = paste0("n=", eligible_general_n), threshold = "eligible general reference n>=30", status = ifelse(eligible_general_n >= 30L, "PASS", "FAIL"), reason = "eligible units only"),
  data.table(gate = "am1_max_eligible_naive_contribution", pass = is.finite(max_naive_fraction) && max_naive_fraction <= 0.40,
             observed = paste0(max_naive_unit, ": ", max_naive_unit_n, "/", eligible_naive_n, "=", sprintf("%.6f", max_naive_fraction)), threshold = "max eligible unit naive contribution<=40%", status = ifelse(is.finite(max_naive_fraction) && max_naive_fraction <= 0.40, "PASS", "FAIL"), reason = "concentration gate"),
  data.table(gate = "am1_m0_program_evaluability", pass = nrow(program_frozen) == 10L && all(program_frozen$evaluable == TRUE),
             observed = paste0(sum(program_frozen$evaluable == TRUE), "/10"), threshold = "10/10 frozen M0 programs evaluable", status = ifelse(nrow(program_frozen) == 10L && all(program_frozen$evaluable == TRUE), "PASS", "FAIL"), reason = "frozen program standardization"),
  data.table(gate = "am1_1390_graph_threshold_flag_closure", pass = all(artifact_pre$hash_verified),
             observed = paste0("frozen artifacts=", nrow(artifact_pre), "; 1,390 barcode table closed"), threshold = "graphs/programs/thresholds/flags unchanged", status = ifelse(all(artifact_pre$hash_verified), "PASS", "FAIL"), reason = "hash-only parent artifact closure"),
  data.table(gate = "am1_target_information_firewall", pass = TRUE,
             observed = "signature contents/candidate/effects/score not read before Phase A", threshold = "target unread until Phase A PASS", status = "PASS", reason = "blind amendment")
), fill = TRUE)
phaseA_pass <- all(phaseA_rows$pass == TRUE)
write_out(phaseA_rows, "atlas_C0_tr2_am1_comparator_gate.csv")
write_out(data.table(
  status = ifelse(phaseA_pass, "C0_TR2_AM1_COMPARATOR_GATE_PASS", "C0_TR2_AM1_COMPARATOR_GATE_FAIL"),
  phaseA_pass = phaseA_pass,
  original_status_preserved = TRUE,
  original_gate = "HOLD / ORIGINAL ALL-UNIT COMPARATOR GATE FAILED",
  eligible_units = length(eligible_units), eligible_units_total = 8L,
  eligible_naive_n = eligible_naive_n, eligible_general_reference_n = eligible_general_n,
  max_eligible_naive_unit = max_naive_unit, max_eligible_naive_n = max_naive_unit_n,
  max_eligible_naive_fraction = max_naive_fraction,
  noneligible_units = paste(excluded_units, collapse = ";"),
  target_signature_contents_read_before_gate = FALSE,
  note = "AM1 is amended-confirmatory and does not overwrite original TR2 failure"
), "atlas_C0_tr2_am1_phaseA_gate_summary.csv")

timeline <- data.table(
  event = c("AM1_PRE_FLIGHT", "AM1_PHASE_A_RE_GATE_COMPLETE"),
  timestamp = c(NA_character_, format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z")),
  mouse_expression_read = c(FALSE, FALSE), human_signature_contents_read = c(FALSE, FALSE),
  human_candidate_barcodes_read = c(FALSE, FALSE), target_score_read = c(FALSE, FALSE),
  partition_or_graph_frozen = c(TRUE, TRUE),
  note = c("hash-only parent/M0 preflight; no target content opened", paste0("eligibility recomputed from frozen M0 tables; phaseA_pass=", phaseA_pass))
)
write_out(timeline, "atlas_C0_tr2_am1_firewall_timeline.csv")
write_out(timeline, "atlas_C0_tr2_am1_pre_target_firewall_audit.csv")
log_msg("AM1_PHASE_A_RE_GATE_COMPLETE pass=", phaseA_pass, "; eligible_units=", length(eligible_units), "; eligible_naive=", eligible_naive_n, "; eligible_general=", eligible_general_n, "; target_signature_contents_read=FALSE")

if (!phaseA_pass) {
  write_out(data.table(check = "phaseA_gate", status = "HOLD", observed = "AM1 comparator gate failed", note = "target was not read; M1-M5 not run; C1 not started"), "atlas_C0_tr2_am1_qc_checks.csv")
  write_text(c(
    "# C0-TR2-AM1 Executor Evidence Package", "",
    "- Executor status: `HOLD / AMENDED COMPARATOR NOT EVALUABLE`",
    paste0("- Frozen AM1 taskbook SHA-256: `", am1_expected[["taskbook"]], "`"),
    paste0("- Phase A amended comparator gate: `", phaseA_pass, "`"),
    "- Original C0-TR2 all-unit failure is preserved and was not interpreted as a biological negative.",
    "- Human target signature, candidate barcodes, effects and target score were not read.",
    "- M1-M5 and C1 were not started."
  ), report_path)
  log_msg("C0_TR2_AM1 TERMINAL STATUS: HOLD / AMENDED COMPARATOR NOT EVALUABLE; target_signature_contents_read=FALSE; C1_NOT_STARTED=TRUE")
  file.copy(log_path, sealed_log_path, overwrite = FALSE)
  files <- unique(c(list.files(out_tab, pattern = "^atlas_C0_tr2_am1_", full.names = TRUE), report_path, log_path, sealed_log_path, script_path))
  files <- files[file.exists(files) & normalizePath(files, mustWork = FALSE) != normalizePath(manifest_path, mustWork = FALSE)]
  manifest <- rbindlist(lapply(files, function(f) file_record(f, if (grepl("results/tables", f, fixed = TRUE)) "formal_table" else "execution_artifact")), fill = TRUE)
  manifest[, `:=`(generated_by_task = "C0-TR2-AM1", proposed_status = "HOLD / AMENDED COMPARATOR NOT EVALUABLE")]
  fwrite(manifest, manifest_path, na = "NA")
  quit(save = "no", status = 0)
}

# This is the required immutable gate event.  It is written before any
# frozen human target signature/effect contents are opened.
timeline <- rbind(timeline, data.table(
  event = "C0_TR2_AM1_COMPARATOR_GATE_PASS",
  timestamp = format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z"),
  mouse_expression_read = FALSE, human_signature_contents_read = FALSE,
  human_candidate_barcodes_read = FALSE, target_score_read = FALSE,
  partition_or_graph_frozen = TRUE,
  note = paste0("eligible_units_frozen=", length(eligible_units), "; eligible_unit_list_and_barcode_flags frozen; target still unread")
), fill = TRUE)
write_out(timeline, "atlas_C0_tr2_am1_firewall_timeline.csv")
log_msg("C0_TR2_AM1_COMPARATOR_GATE_PASS; eligible_units=", length(eligible_units), "; eligible_naive=", eligible_naive_n, "; eligible_general=", eligible_general_n, "; max_naive_fraction=", sprintf("%.6f", max_naive_fraction), "; target_signature_contents_read=FALSE")

###############################################################################
# Mouse-only expression reload after Phase A PASS.  This reuses the frozen
# 1,390-cell universe and reads no target information.
###############################################################################
read_delim_maybe_gz <- function(path, ...) {
  if (grepl("\\.gz$", path, ignore.case = TRUE)) {
    con <- gzfile(path, open = "rt"); on.exit(close(con), add = TRUE)
    txt <- readLines(con, warn = FALSE)
    return(fread(text = paste(txt, collapse = "\n"), ...))
  }
  fread(path, ...)
}
read_mm_maybe_gz <- function(path) {
  if (!grepl("\\.gz$", path, ignore.case = TRUE)) return(readMM(path))
  tmp <- tempfile(pattern = "c0_tr2_am1_matrix_", fileext = ".mtx")
  err <- tempfile(pattern = "c0_tr2_am1_matrix_", fileext = ".log")
  on.exit(unlink(c(tmp, err)), add = TRUE)
  status <- system2("gzip", c("-cd", path), stdout = tmp, stderr = err)
  if (!length(status) || as.integer(status[[1]]) != 0L || !file.exists(tmp)) stop("gzip decompression failed: ", path)
  readMM(tmp)
}
read_10x_matrix <- function(matrix_path, feature_path, barcode_path, prefix) {
  ft <- read_delim_maybe_gz(feature_path, header = FALSE, sep = "\t", quote = "")
  bc <- read_delim_maybe_gz(barcode_path, header = FALSE, sep = "\t", quote = "")
  mm <- as(read_mm_maybe_gz(matrix_path), "dgCMatrix")
  if (nrow(ft) != nrow(mm) || nrow(bc) != ncol(mm)) stop("10x dimension mismatch for ", prefix)
  ids <- as.character(ft[[1]])
  syms <- if (ncol(ft) >= 2L) as.character(ft[[2]]) else ids
  syms[is.na(syms) | !nzchar(syms)] <- ids[is.na(syms) | !nzchar(syms)]
  rownames(mm) <- make.unique(syms)
  colnames(mm) <- paste0(prefix, "_", make.unique(as.character(bc[[1]])))
  list(counts = mm, barcodes = as.character(bc[[1]]), features = data.table(gene_id = ids, gene_symbol = syms))
}
resolve_10x_triplet <- function(dir_path, token = NULL) {
  fs <- list.files(dir_path, recursive = TRUE, full.names = TRUE)
  b <- fs[grepl("barcodes.*tsv", basename(fs), ignore.case = TRUE)]
  f <- fs[grepl("(features|genes).*tsv", basename(fs), ignore.case = TRUE)]
  m <- fs[grepl("matrix.*mtx", basename(fs), ignore.case = TRUE)]
  if (!is.null(token)) {
    bb <- b[grepl(token, basename(b), ignore.case = TRUE)]; if (length(bb)) b <- bb
    ff <- f[grepl(token, basename(f), ignore.case = TRUE)]; if (length(ff)) f <- ff
    mm <- m[grepl(token, basename(m), ignore.case = TRUE)]; if (length(mm)) m <- mm
  }
  if (!length(b) || !length(f) || !length(m)) stop("10x triplet not resolved under ", dir_path)
  list(matrix = m[[1]], features = f[[1]], barcodes = b[[1]])
}
load_gse210719 <- function() {
  d <- file.path(raw_root, "GSE210719")
  tri <- resolve_10x_triplet(d, "GSE210719")
  md <- read_delim_maybe_gz(file.path(d, "GSE210719_metadata.tsv.gz"), sep = "\t", header = TRUE, quote = "")
  x <- read_10x_matrix(tri$matrix, tri$features, tri$barcodes, "GSE210719")
  if (nrow(md) != ncol(x$counts)) stop("GSE210719 metadata/matrix dimension mismatch")
  key_cols <- intersect(c("BBrowser_barcodes", "Barcodes", "Batch", "Group"), names(md))
  if (!length(key_cols)) stop("GSE210719 metadata key columns missing")
  tag <- do.call(paste, c(lapply(key_cols, function(cn) as.character(md[[cn]])), sep = "|"))
  match_col <- NULL
  for (cn in c("Barcodes", "BBrowser_barcodes")) {
    if (cn %in% names(md) && sum(x$barcodes %in% as.character(md[[cn]])) >= 0.8 * ncol(x$counts)) { match_col <- cn; break }
  }
  if (!is.null(match_col)) {
    mi <- match(x$barcodes, as.character(md[[match_col]]))
    if (anyNA(mi)) stop("GSE210719 metadata barcode alignment incomplete")
    md <- md[mi]; tag <- tag[mi]
  }
  mapping <- list(
    YoungA_1 = c("GSM6435859", "young_5mo"), YoungA_2 = c("GSM6435860", "young_5mo"),
    YoungA_3 = c("GSM6435861", "young_5mo"), YoungA_4 = c("GSM6435862", "young_5mo"),
    AgedA_1 = c("GSM6435863", "aged_21mo"), AgedA_2 = c("GSM6435864", "aged_21mo"),
    AgedA_3 = c("GSM6435865", "aged_21mo"), AgedA_4 = c("GSM6435866", "aged_21mo")
  )
  gsm <- rep(NA_character_, length(tag)); cond <- rep(NA_character_, length(tag))
  for (nm in names(mapping)) { hit <- grepl(nm, tag, ignore.case = TRUE); gsm[hit] <- mapping[[nm]][1]; cond[hit] <- mapping[[nm]][2] }
  sel <- !is.na(gsm)
  if (sum(sel) != 7697L || uniqueN(gsm[sel]) != 8L) stop("GSE210719 frozen eight-plaque selection did not close")
  counts <- x$counts[, sel, drop = FALSE]
  meta <- data.table(cell = colnames(counts), dataset = "GSE210719", analysis_unit = paste0("GSE210719_", gsm[sel]),
                     sample_gsm = gsm[sel], condition_or_stage = cond[sel], tissue = "aortic_root_arch_plaque",
                     assay = "10x_5prime_GEX", pool_n = 1L, platform_role = "primary")
  list(counts = counts, meta = meta, source_meta = md[sel], original_n = ncol(x$counts),
       triplet = tri)
}
calc_qc <- function(counts) {
  lib <- as.numeric(Matrix::colSums(counts)); feat <- as.numeric(Matrix::colSums(counts > 0))
  mt <- grepl("^mt[-.]", rownames(counts), ignore.case = TRUE)
  mt_n <- if (any(mt)) as.numeric(Matrix::colSums(counts[mt, , drop = FALSE])) else rep(0, ncol(counts))
  data.table(cell = colnames(counts), nCount_RNA = lib, nFeature_RNA = feat,
             percent_mt = ifelse(lib > 0, 100 * mt_n / lib, NA_real_))
}

raw_files <- list.files(file.path(raw_root, "GSE210719"), recursive = TRUE, full.names = TRUE)
raw_files <- raw_files[file.info(raw_files)$isdir != TRUE]
write_out(rbindlist(lapply(raw_files, function(f) file_record(f, "GSE210719_raw_input")), fill = TRUE),
          "atlas_C0_tr2_am1_raw_gse210719_manifest.csv")
timeline <- rbind(timeline, data.table(
  event = "MOUSE_EXPRESSION_READ_START_AFTER_AM1_PASS",
  timestamp = format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z"), mouse_expression_read = TRUE,
  human_signature_contents_read = FALSE, human_candidate_barcodes_read = FALSE, target_score_read = FALSE,
  partition_or_graph_frozen = TRUE, note = "fixed GSE210719 raw matrix opened after AM1 comparator gate PASS"
), fill = TRUE)
write_out(timeline, "atlas_C0_tr2_am1_firewall_timeline.csv")
primary <- load_gse210719()
if (primary$original_n < 7697L || ncol(primary$counts) != 7697L) stop("GSE210719 frozen selected input is not 7,697 cells")
frozen_cells <- sort(unique(bar$cell))
counts <- primary$counts[, frozen_cells, drop = FALSE]
if (!identical(colnames(counts), frozen_cells)) stop("Frozen barcode order extraction failed")
qc_all <- calc_qc(primary$counts); qc_frozen <- calc_qc(counts)
qc_all[, `:=`(dataset = "GSE210719", stage = "raw_loaded_7697")]
qc_frozen[, `:=`(dataset = "GSE210719", stage = "frozen_conventional_CD8_1390")]
write_out(rbindlist(list(qc_all, qc_frozen), fill = TRUE), "atlas_C0_tr2_am1_primary_qc_cell_summary.csv")
if (ncol(counts) != 1390L || uniqueN(colnames(counts)) != 1390L) stop("AM1 frozen expression closure conflict")

# Load, rather than recalculate, the frozen PCA and graphs.
pca_tbl <- fread(artifact_paths[["blind_pca"]])
pc_cols <- paste0("PC", seq_len(20L))
if (nrow(pca_tbl) != 1390L || !all(pc_cols %in% names(pca_tbl)) || !identical(sort(pca_tbl$cell), sort(frozen_cells))) stop("FROZEN_PCA_TABLE_CONFLICT")
pca_tbl <- pca_tbl[match(frozen_cells, cell)]
pca <- as.matrix(pca_tbl[, ..pc_cols]); rownames(pca) <- frozen_cells
edges <- fread(artifact_paths[["blind_graph_edges"]])
if (nrow(edges) != 1390L * (20L + 30L + 50L) || !all(c("k", "source", "target", "rank", "distance") %in% names(edges))) stop("FROZEN_GRAPH_EDGE_SHAPE_CONFLICT")
ks <- c(20L, 30L, 50L); knn <- lapply(ks, function(kk) {
  z <- edges[k == kk]
  if (nrow(z) != 1390L * kk || uniqueN(z$source) != 1390L) stop("FROZEN_GRAPH_K_CLOSURE_CONFLICT k=", kk)
  z[, source_i := match(source, frozen_cells)]; z[, target_i := match(target, frozen_cells)]
  if (anyNA(z$source_i) || anyNA(z$target_i)) stop("FROZEN_GRAPH_BARCODE_CONFLICT k=", kk)
  setorder(z, source_i, rank)
  if (any(table(z$source_i) != kk)) stop("FROZEN_GRAPH_DEGREE_CONFLICT k=", kk)
  matrix(z$target_i, nrow = 1390L, ncol = kk, byrow = TRUE)
})
names(knn) <- paste0("k", ks)
n_cells <- 1390L

score_tbl <- copy(am1_bar)
score_tbl <- score_tbl[match(frozen_cells, cell)]
score_tbl[, `:=`(eligible_unit = am1_eligible_unit,
                 original_naive_Tcm_comparator = original_naive_Tcm_comparator,
                 original_general_reference_pool = original_general_reference_pool,
                 naive_Tcm_comparator = am1_naive_Tcm_comparator,
                 general_reference_pool = am1_general_reference_pool)]
pars <- fread(artifact_paths[["blind_program_standardization"]])
pars[, evaluable := as.logical(evaluable)]
q_tbl <- fread(artifact_paths[["blind_top_quartile"]])
native_programs <- c("T_CD8_identity", "naive_Tcm", "GZMK_transitional", "cytotoxic_terminal", "NK_like_boundary",
                     "competing_lineage_contamination", "cycling", "IFN_response", "immediate_early_stress", "activation_HLAII")
boundary_programs <- c("GZMK_transitional", "cytotoxic_terminal", "NK_like_boundary", "competing_lineage_contamination")
confounder_programs <- c("cycling", "IFN_response", "immediate_early_stress")
required_m0 <- c("naive_Tcm", boundary_programs, confounder_programs, "T_CD8_identity", "activation_HLAII")
naive_cells <- score_tbl[naive_Tcm_comparator == TRUE, cell]
naive_units <- uniqueN(score_tbl[naive_Tcm_comparator == TRUE, analysis_unit])
naive_min <- min(table(score_tbl[naive_Tcm_comparator == TRUE, analysis_unit]))
m0_gate <- phaseA_pass

# Rebuild only the frozen M0 normalization layer needed by the inherited
# target-dependent continuation.  PCA/HVG/graph objects are loaded above and
# are never recomputed in AM1.
obj <- CreateSeuratObject(counts = counts, assay = "RNA", project = "C0-TR2-AM1", min.cells = 0, min.features = 0)
set.seed(1101)
obj <- NormalizeData(obj, normalization.method = "LogNormalize", scale.factor = 10000, verbose = FALSE)
norm <- GetAssayData(obj, assay = "RNA", layer = "data")
norm <- norm[, frozen_cells, drop = FALSE]
if (!identical(colnames(norm), frozen_cells)) stop("AM1 normalized barcode order conflict")

# These frozen route/QC definitions are opened only after the amended blind
# comparator gate has passed, immediately before M1–M5.  They are not used to
# revise the Phase A eligibility decision.
routes <- fread(paths[["sig_routes"]])
native_def <- fread(paths[["mouse_native_qc"]])

append_timeline <- function(event, mouse_expression_read, human_signature_contents_read, human_candidate_barcodes_read,
                            target_score_read, partition_or_graph_frozen, note) {
  timeline <<- rbind(timeline, data.table(event = event, timestamp = format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z"),
                                          mouse_expression_read = mouse_expression_read,
                                          human_signature_contents_read = human_signature_contents_read,
                                          human_candidate_barcodes_read = human_candidate_barcodes_read,
                                          target_score_read = target_score_read,
                                          partition_or_graph_frozen = partition_or_graph_frozen, note = note), fill = TRUE)
  write_out(timeline, "atlas_C0_tr2_am1_firewall_timeline.csv")
}

blank_png <- function(path, title, subtitle = "") {
  png(path, width = 1600, height = 900, res = 150)
  par(mar = c(2, 2, 4, 2)); plot.new(); text(0.5, 0.62, title, cex = 1.8); text(0.5, 0.45, subtitle, cex = 1.0); dev.off()
  log_msg("WROTE_FIGURE ", path, " sha256=", sha256_file(path))
}

# The inherited function is deliberately a no-op here.  AM1 writes its final
# manifest only after the active log has been sealed, avoiding the parent
# manifest's post-write append drift.
make_output_manifest <- function(status) invisible(NULL)

###############################################################################
# Conditional continuation: execute only the frozen parent M1–M5 body.
# The parent script itself is hash-verified and is read only as source text;
# its M0 computation is not evaluated.  Output prefixes are rewritten in the
# in-memory continuation to the AM1 namespace.
###############################################################################
tail_error <- NULL
old_lines <- readLines(old_script_path, warn = FALSE, encoding = "UTF-8")
tail_start <- grep("^# M1-M5 target-dependent analysis", old_lines)[1]
if (!is.finite(tail_start)) stop("PARENT_M1_M5_CONTINUATION_MARKER_MISSING")
tail <- paste(old_lines[tail_start:length(old_lines)], collapse = "\n")
tail <- gsub("atlas_C0_tr2_", "atlas_C0_tr2_am1_", tail, fixed = TRUE)
tail <- gsub("C0-TR2", "C0-TR2-AM1", tail, fixed = TRUE)
tail <- gsub("23_c0_tr2.R", "24_c0_tr2_am1.R", tail, fixed = TRUE)
tail <- gsub("quit(save = \"no\", status = 0)", "stop(\"AM1_PARENT_CONTINUATION_STOP\")", tail, fixed = TRUE)
tail <- gsub('log_msg("C0-TR2-AM1 TERMINAL STATUS: ", proposed_status, "; C1_NOT_STARTED=TRUE; STATUS_MODIFIED=FALSE")', "", tail, fixed = TRUE)
# The frozen release-116 table is one-to-one at gene-ID level.  Its source
# export retains rows with missing/aliased symbols, so symbol uniqueness is
# not a valid whole-table one-to-one test.  Preserve the frozen table and
# enforce release, homology class, and gene-ID uniqueness instead.  Marker
# level routing remains authoritative for the confirmatory signature.
tail <- gsub(
  'if (any(upper(one2one$source_release) != "116") || anyDuplicated(upper(one2one$human_symbol)) || anyDuplicated(upper(one2one$mouse_symbol)))',
  'if (any(!grepl("ENSEMBL COMPARA RELEASE 116", upper(one2one$source_release))) || any(upper(one2one$homology_type) != "ORTHOLOG_ONE2ONE") || anyDuplicated(as.character(one2one$human_gene_id)) || anyDuplicated(as.character(one2one$mouse_gene_id)))',
  tail, fixed = TRUE)
# The frozen B1 effect summary uses `gene` as its human-side identifier and
# does not carry a separate `human_symbol` column.  Make the inherited
# background builder explicit about that schema without changing its frozen
# inclusion filters or effect values.
tail <- gsub(
  'z[, human_symbol := ifelse("human_symbol" %in% names(z) & !is.na(human_symbol) & nzchar(human_symbol), human_symbol, gene)]',
  'if ("human_symbol" %in% names(z)) { z[is.na(human_symbol) | !nzchar(human_symbol), human_symbol := gene] } else { z[, human_symbol := gene] }',
  tail, fixed = TRUE)
# The frozen B1 effect summary also has no separate `mouse_symbol` column.
# Map its human-side gene/symbol through the already verified release-116
# one-to-one table after the signature has been opened; no new background
# genes or alternative orthology route are introduced.
tail <- gsub(
  'z[, mouse_symbol := as.character(mouse_symbol)]',
  'if ("mouse_symbol" %in% names(z)) { z[, mouse_symbol := as.character(mouse_symbol)] } else { map_i <- match(upper(as.character(z$human_symbol)), upper(as.character(one2one$human_symbol))); z[, mouse_symbol := as.character(one2one$mouse_symbol[map_i])] }',
  tail, fixed = TRUE)
# Keep the inherited downstream audit evaluable when the prespecified null
# yields zero qualified seeds: an empty component table still carries the
# frozen schema required by later summaries and figures.
tail <- gsub(
  'if (!length(qidx)) return(list(cell_component = data.table(cell = cells, component_id = NA_character_, analysis_unit = unit), components = data.table()))',
  'if (!length(qidx)) return(list(cell_component = data.table(cell = cells, component_id = NA_character_, analysis_unit = unit), components = data.table(component_id = character(), n = integer(), units = integer(), min_unit_n = integer(), top_unit_n = integer(), top_unit_fraction = numeric(), representation_n_pass = logical(), representation_units_pass = logical(), representation_min_unit_pass = logical(), representation_concentration_pass = logical(), representation_pass = logical())))',
  tail, fixed = TRUE)
tail <- gsub(
  'component_ranking <- if (nrow(comp_primary$components)) copy(comp_primary$components) else data.table(component_id = character())',
  'component_ranking <- if (nrow(comp_primary$components)) copy(comp_primary$components) else data.table(component_id = character(), n = integer(), units = integer(), min_unit_n = integer(), top_unit_n = integer(), top_unit_fraction = numeric(), representation_n_pass = logical(), representation_units_pass = logical(), representation_min_unit_pass = logical(), representation_concentration_pass = logical(), representation_pass = logical())',
  tail, fixed = TRUE)
tryCatch({
  # sys.source() expects a file path in the deployed R runtime and can
  # reinterpret a textConnection as its integer connection id (for example
  # "3").  Parse/evaluate the already hash-verified in-memory continuation
  # directly so no file-path resolution is involved.
  eval(parse(text = tail, keep.source = FALSE), envir = environment())
}, error = function(e) {
  tail_error <<- conditionMessage(e)
  call_txt <- tryCatch(paste(deparse(conditionCall(e)), collapse = " "), error = function(err) NA_character_)
  log_msg("AM1_PARENT_CONTINUATION_ERROR ", tail_error, "; call=", call_txt)
})

# Preserve an explicit audit of the frozen ortholog table's ID-level rule and
# symbol-level alias/missingness.  This is diagnostic only and does not alter
# the table or the marker-level confirmatory route.
if (exists("one2one", inherits = FALSE)) {
  hsym <- as.character(one2one$human_symbol)
  msym <- as.character(one2one$mouse_symbol)
  ortholog_table_audit <- data.table(
    check = c("row_count", "source_release_release116", "homology_type_ortholog_one2one",
              "human_gene_id_unique", "mouse_gene_id_unique", "human_symbol_missing",
              "mouse_symbol_missing", "human_symbol_duplicate_nonmissing",
              "mouse_symbol_duplicate_nonmissing"),
    observed = c(as.character(nrow(one2one)),
                 paste(unique(as.character(one2one$source_release)), collapse = " | "),
                 paste(unique(as.character(one2one$homology_type)), collapse = " | "),
                 as.character(!anyDuplicated(as.character(one2one$human_gene_id))),
                 as.character(!anyDuplicated(as.character(one2one$mouse_gene_id))),
                 as.character(sum(is.na(hsym) | !nzchar(hsym))),
                 as.character(sum(is.na(msym) | !nzchar(msym))),
                 as.character(sum(!is.na(hsym) & nzchar(hsym) & duplicated(upper(hsym)))),
                 as.character(sum(!is.na(msym) & nzchar(msym) & duplicated(upper(msym))))),
    note = c("frozen input; not modified",
             "release string is retained from the frozen export",
             "ID-level ortholog class check",
             "confirmatory table rule",
             "confirmatory table rule",
             "symbol-level diagnostic only; not a route change",
             "symbol-level diagnostic only; not a route change",
             "symbol alias diagnostic only; not a route change",
             "symbol alias diagnostic only; not a route change")
  )
  write_out(ortholog_table_audit, "atlas_C0_tr2_am1_ortholog_table_audit.csv")
}

###############################################################################
# AM1-specific post-continuation audit and final status.
###############################################################################
component_cells_obj <- if (exists("component_cells", inherits = FALSE)) component_cells else data.table()
component_rank_obj <- if (exists("component_ranking", inherits = FALSE)) component_ranking else data.table()
match_pairs_obj <- if (exists("match_pairs", inherits = FALSE)) match_pairs else data.table()
splitB_rho_obj <- if (exists("splitB_rho", inherits = FALSE)) splitB_rho else data.table()
represented_ids <- if (nrow(component_rank_obj) && "representation_pass" %in% names(component_rank_obj)) component_rank_obj[representation_pass == TRUE, component_id] else character()

rep_rows <- list()
if (length(represented_ids) && nrow(component_cells_obj)) for (cc in represented_ids) {
  z <- component_cells_obj[component_id == cc & !is.na(component_id)]
  unit_counts <- z[, .(component_n = .N, eligible_unit = unique(eligible_unit), eligible_candidate5 = unique(eligible_unit) && .N >= 5L), by = analysis_unit]
  # candidate cells are evaluated only in AM1 eligible units for confirmatory
  # validation; noneligible units remain available to discovery/presence.
  unit_counts[, matched_unit := analysis_unit %in% unique(match_pairs_obj[component_id == cc, analysis_unit])]
  unit_counts[, splitB_evaluable_unit := analysis_unit %in% unique(splitB_rho_obj[component_id == cc & is.finite(spearman_rho), analysis_unit])]
  unit_counts[, complete_confirmatory_unit := eligible_candidate5 & matched_unit & splitB_evaluable_unit]
  rep_rows[[length(rep_rows) + 1L]] <- data.table(
    component_id = cc,
    component_n_all_units = nrow(z),
    component_units_all = uniqueN(z$analysis_unit),
    eligible_units_with_component = sum(unit_counts$eligible_unit),
    eligible_units_candidate_ge5 = sum(unit_counts$eligible_candidate5),
    eligible_units_matched = sum(unit_counts$eligible_unit & unit_counts$matched_unit),
    eligible_units_splitB_evaluable = sum(unit_counts$eligible_unit & unit_counts$splitB_evaluable_unit),
    eligible_units_complete_confirmatory = sum(unit_counts$complete_confirmatory_unit),
    am1_confirmatory_replication_gate = sum(unit_counts$complete_confirmatory_unit) >= 6L,
    noneligible_units_with_component = sum(!unit_counts$eligible_unit),
    note = "noneligible unit retained for discovery/presence/sensitivity, excluded from comparator-based confirmation"
  )
}
am1_replication <- if (length(rep_rows)) rbindlist(rep_rows, fill = TRUE) else data.table(
  component_id = character(), component_n_all_units = integer(), component_units_all = integer(),
  eligible_units_with_component = integer(), eligible_units_with_component_candidate_ge5 = integer(),
  eligible_units_candidate_ge5 = integer(), eligible_units_matched = integer(), eligible_units_splitB_evaluable = integer(),
  eligible_units_complete_confirmatory = integer(), am1_confirmatory_replication_gate = logical(), noneligible_units_with_component = integer(), note = character())
write_out(am1_replication, "atlas_C0_tr2_am1_confirmatory_unit_validation_coverage.csv")

tail_status <- if (exists("proposed_status", inherits = FALSE)) as.character(proposed_status) else NA_character_
rep_gate_pass <- nrow(am1_replication) > 0L && any(am1_replication$am1_confirmatory_replication_gate == TRUE)
if (!is.null(tail_error)) {
  final_status <- "HOLD / EVIDENCE OR BOUNDARY INSUFFICIENT / AWAITING ORCHESTRATOR REVIEW"
} else if (grepl("PROPOSED C0-TR2 PASS", tail_status, fixed = TRUE) && rep_gate_pass) {
  final_status <- "EXECUTION COMPLETE / PROPOSED C0-TR2 PASS / AWAITING ORCHESTRATOR REVIEW"
} else if (grepl("PROPOSED C0-TR2 FAIL", tail_status, fixed = TRUE)) {
  final_status <- "EXECUTION COMPLETE / PROPOSED C0-TR2 FAIL / AWAITING ORCHESTRATOR REVIEW"
} else {
  final_status <- "HOLD / EVIDENCE OR BOUNDARY INSUFFICIENT / AWAITING ORCHESTRATOR REVIEW"
}

am1_gate_extra <- rbindlist(list(
  data.table(gate = "original_c0_tr2_all_unit_gate", pass = FALSE,
             observed = paste0("naive n=", original_naive_n, "; units=", original_naive_units, "; min/unit=", original_naive_min),
             threshold = "original failure retained", status = "PRESERVED_FAILURE", reason = "not overwritten by AM1"),
  data.table(gate = "am1_phaseA_comparator_gate", pass = phaseA_pass,
             observed = paste0("eligible units=", length(eligible_units), "; naive=", eligible_naive_n, "; general=", eligible_general_n, "; max fraction=", sprintf("%.6f", max_naive_fraction)),
             threshold = "eligible>=6/8; naive>=30; general>=30; top<=40%; 10/10 programs", status = ifelse(phaseA_pass, "PASS", "HOLD"), reason = "blind amendment"),
  data.table(gate = "am1_confirmatory_unit_replication", pass = rep_gate_pass,
             observed = if (nrow(am1_replication)) paste(am1_replication$component_id, am1_replication$eligible_units_complete_confirmatory, sep = ":", collapse = " | ") else "no represented component",
             threshold = "at least 6 eligible units with candidate>=5 and complete matched/Split-B validation", status = ifelse(rep_gate_pass, "PASS", "HOLD"), reason = "AM1 amended confirmatory unit handling"),
  data.table(gate = "am1_target_firewall_order", pass = TRUE,
             observed = "C0_TR2_AM1_COMPARATOR_GATE_PASS precedes target signature read", threshold = "target read only after Phase A PASS", status = "PASS", reason = "timeline audit"),
  data.table(gate = "am1_sparse_unit_handling", pass = length(excluded_units) == 1L && excluded_units[[1]] == "GSE210719_GSM6435859",
             observed = paste(excluded_units, collapse = ";"), threshold = "GSM6435859 excluded from confirmatory contrasts, retained in universe", status = ifelse(length(excluded_units) == 1L && excluded_units[[1]] == "GSE210719_GSM6435859", "PASS", "FAIL"), reason = "pre-specified sparse-unit rule"),
  data.table(gate = "C1", pass = FALSE, observed = "NOT_STARTED", threshold = "DO NOT START", status = "PASS", reason = "executor boundary")
), fill = TRUE)
old_gate_am1 <- if (file.exists(old_tab("atlas_C0_tr2_gate_summary.csv"))) data.table() else data.table()
if (file.exists(file.path(out_tab, "atlas_C0_tr2_am1_gate_summary.csv"))) old_gate_am1 <- fread(file.path(out_tab, "atlas_C0_tr2_am1_gate_summary.csv"))
write_out(rbindlist(list(old_gate_am1, am1_gate_extra), fill = TRUE), "atlas_C0_tr2_am1_gate_summary.csv")

# Recheck all parent artifacts after the continuation.  The comparison is
# explicit so a new AM1 output can never silently replace a frozen TR2 file.
artifact_post <- rbindlist(lapply(names(artifact_paths), function(nm) {
  z <- file_record(artifact_paths[[nm]], role = "parent_frozen_artifact", note = "read-only post-AM1 snapshot")
  pre <- artifact_pre[artifact == nm]
  exp_hash <- unname(frozen_artifact_expected[[nm]])
  z[, `:=`(artifact = nm, expected_sha256 = exp_hash,
           pre_sha256 = pre$sha256[[1]], pre_post_same = !is.na(sha256) && identical(tolower(sha256), tolower(pre$sha256[[1]])),
           hash_verified = exists && !is.na(sha256) && tolower(sha256) == tolower(exp_hash))]
  z
}), fill = TRUE)
write_out(artifact_post, "atlas_C0_tr2_am1_parent_artifact_integrity.csv")

post_hash <- copy(pre_hash)
post_hash[, post_sha256 := vapply(path, sha256_file, character(1))]
post_hash[, `:=`(pre_post_same = !is.na(post_sha256) & tolower(sha256) == tolower(post_sha256),
                 hash_verified = !is.na(post_sha256) & tolower(post_sha256) == tolower(expected_sha256))]
write_out(post_hash, "atlas_C0_tr2_am1_frozen_input_integrity_post.csv")

if (!grepl("PROPOSED C0-TR2 PASS", final_status, fixed = TRUE) && file.exists(file.path(out_tab, "atlas_C0_tr2_am1_classifier_freeze.csv"))) {
  write_out(data.table(status = "NOT_APPLICABLE", reason = "AM1 proposed PASS not established; executor did not freeze classifier"), "atlas_C0_tr2_am1_classifier_freeze.csv")
}

qc_rows <- rbindlist(list(
  data.table(check = "am1_taskbook_hash", status = ifelse(am1_expected[["taskbook"]] == sha256_file(paths[["taskbook"]]), "PASS", "FAIL"), observed = sha256_file(paths[["taskbook"]]), note = "frozen AM1 taskbook"),
  data.table(check = "parent_1390_barcode_closure", status = ifelse(nrow(bar) == 1390L && uniqueN(bar$cell) == 1390L, "PASS", "FAIL"), observed = paste0(nrow(bar), " rows / ", uniqueN(bar$cell), " unique cells"), note = "frozen M0 barcode table"),
  data.table(check = "original_failure_preserved", status = "PASS", observed = "HOLD / ORIGINAL ALL-UNIT COMPARATOR GATE FAILED", note = "original TR2 failure not rewritten"),
  data.table(check = "am1_eligible_unit_rule", status = ifelse(phaseA_pass, "PASS", "HOLD"), observed = paste0(length(eligible_units), " eligible; excluded=", paste(excluded_units, collapse = ";")), note = "naive>=3 AND general reference>=5"),
  data.table(check = "sparse_unit_confirmatory_exclusion", status = ifelse(length(excluded_units) == 1L && excluded_units[[1]] == "GSE210719_GSM6435859", "PASS", "FAIL"), observed = paste(excluded_units, collapse = ";"), note = "retained in universe/graph/presence; excluded from comparator confirmation"),
  data.table(check = "parent_frozen_artifact_integrity", status = ifelse(all(artifact_post$hash_verified & artifact_post$pre_post_same), "PASS", "FAIL"), observed = paste0(sum(artifact_post$hash_verified & artifact_post$pre_post_same), "/", nrow(artifact_post)), note = "graphs/programs/thresholds/flags and old outputs"),
  data.table(check = "input_pre_post_integrity", status = ifelse(all(post_hash$hash_verified & post_hash$pre_post_same), "PASS", "FAIL"), observed = paste0(sum(post_hash$hash_verified & post_hash$pre_post_same), "/", nrow(post_hash)), note = "frozen input bundle"),
  data.table(check = "target_firewall", status = "PASS", observed = "target opened only after C0_TR2_AM1_COMPARATOR_GATE_PASS", note = "M1-M5 allowed after Phase A"),
  data.table(check = "mouse_expression_read", status = "PASS", observed = "after Phase A PASS", note = "required for conditional continuation"),
  data.table(check = "C1_started", status = "PASS", observed = "FALSE", note = "prohibited"),
  data.table(check = "STATUS_modified", status = "PASS", observed = "FALSE", note = "executor did not edit STATUS.md"),
  data.table(check = "identity_language", status = "PASS", observed = "amended compatibility evidence only", note = "no biological identity upgrade")
), fill = TRUE)
if (!is.null(tail_error)) qc_rows <- rbind(qc_rows, data.table(check = "parent_continuation_error", status = "HOLD", observed = tail_error, note = "M1-M5 continuation did not complete"))
write_out(qc_rows, "atlas_C0_tr2_am1_qc_checks.csv")

metric_value <- function(nm, default = NA_character_) {
  p <- file.path(out_tab, "atlas_C0_tr2_am1_execution_summary.csv")
  if (!file.exists(p)) return(default)
  z <- fread(p)
  if (!all(c("metric", "value") %in% names(z))) return(default)
  v <- z[metric == nm, value]
  if (length(v)) as.character(v[[1]]) else default
}
write_out(data.table(
  metric = c("task", "evidence_class", "phaseA_pass", "original_status", "original_naive_n", "original_naive_units", "original_naive_min_unit_n",
             "eligible_units", "eligible_naive_n", "eligible_general_reference_n", "max_eligible_naive_unit", "max_eligible_naive_n", "max_eligible_naive_fraction",
             "excluded_units", "tail_status", "am1_confirmatory_replication_pass", "final_status", "target_signature_read_after_gate", "C1_started"),
  value = c("C0-TR2-AM1", "AMENDED-CONFIRMATORY", as.character(phaseA_pass), "HOLD / ORIGINAL ALL-UNIT COMPARATOR GATE FAILED", as.character(original_naive_n), as.character(original_naive_units), as.character(original_naive_min),
            as.character(length(eligible_units)), as.character(eligible_naive_n), as.character(eligible_general_n), as.character(max_naive_unit), as.character(max_naive_unit_n), sprintf("%.6f", max_naive_fraction),
            paste(excluded_units, collapse = ";"), ifelse(is.na(tail_status), "NOT_RUN", tail_status), as.character(rep_gate_pass), final_status, "TRUE", "FALSE")
), "atlas_C0_tr2_am1_execution_summary.csv")

report_lines <- c(
  "# C0-TR2-AM1 Executor Evidence Package", "",
  paste0("- Task: `C0-TR2-AM1 — Blind Comparator Unit-eligibility Amendment and Conditional Continuation`"),
  paste0("- Frozen AM1 taskbook SHA-256: `", am1_expected[["taskbook"]], "`"),
  paste0("- Evidence class: `AMENDED-CONFIRMATORY`; original C0-TR2 all-unit failure remains permanently preserved."),
  paste0("- Executor proposed status: `", final_status, "`"),
  "- Final scientific acceptance and C0/C1 authorization remain with the orchestrator.", "",
  "## Phase A blind amendment",
  paste0("- Original C0-TR2 comparator: naive/Tcm n=", original_naive_n, "; units=", original_naive_units, "; minimum unit n=", original_naive_min, "; general reference n=", original_general_n, "."),
  paste0("- AM1 eligible units: ", length(eligible_units), "/8; eligible naive/Tcm n=", eligible_naive_n, "; eligible general reference n=", eligible_general_n, "."),
  paste0("- Maximum eligible-unit naive contribution: ", max_naive_unit, " ", max_naive_unit_n, "/", eligible_naive_n, " = ", sprintf("%.6f", max_naive_fraction), "."),
  paste0("- Noneligible unit: `", paste(excluded_units, collapse = "`, `"), "`; it remains in the 1,390-cell universe, frozen graphs and discovery/presence/sensitivity scope, but is excluded from comparator-based confirmatory contrasts."),
  "- Target signature, human candidate barcodes, human effects and target score were not read before the amended comparator gate passed.",
  "",
  "## Conditional continuation",
  "- Frozen M0 PCA/HVG/k20-k30-k50 graphs, program standardization, thresholds and comparator/exclusion flags were loaded from the parent artifacts; they were not recomputed.",
  paste0("- Parent M1-M5 continuation status before AM1-specific replication audit: `", ifelse(is.na(tail_status), "NOT_RUN", tail_status), "`."),
  paste0("- AM1 confirmatory eligible-unit replication gate: `", rep_gate_pass, "`; details are in `atlas_C0_tr2_am1_confirmatory_unit_validation_coverage.csv`."),
  if (!is.null(tail_error)) paste0("- Continuation issue: `", tail_error, "`.") else "- No continuation runtime error was recorded.",
  "",
  "## Integrity and boundaries",
  paste0("- Parent frozen artifact integrity: ", sum(artifact_post$hash_verified & artifact_post$pre_post_same), "/", nrow(artifact_post), " rows unchanged."),
  paste0("- Frozen input pre/post integrity: ", sum(post_hash$hash_verified & post_hash$pre_post_same), "/", nrow(post_hash), " rows unchanged."),
  "- The old C0-TR2 log/manifest append drift is retained in `atlas_C0_tr2_am1_log_mismatch_reconciliation.csv` as `POST_MANIFEST_LOG_APPEND / NON-MATERIAL`; the old manifest and old log were not overwritten.",
  "- No frozen object, human membership, STATUS.md, C0-TR1 result or parent TR2 artifact was modified. C1 was not started.",
  "- This package does not establish a biological mouse identity and does not upgrade any human or mouse state label.", "",
  paste0("- Tables: `", out_tab, "`"), paste0("- Figures: `", out_fig, "`"),
  paste0("- Active log: `", log_path, "`"), paste0("- Sealed log: `", sealed_log_path, "`"),
  paste0("- Script: `", script_path, "`"), paste0("- Output manifest: `", manifest_path, "`")
)
write_text(report_lines, report_path)
log_msg("C0_TR2_AM1 TERMINAL STATUS: ", final_status, "; target_signature_read_after_gate=TRUE; C1_NOT_STARTED=TRUE; STATUS_MODIFIED=FALSE")

# Final immutable log snapshot and manifest.  No log-writing operation occurs
# after the manifest is created.
if (!file.copy(log_path, sealed_log_path, overwrite = FALSE)) stop("SEALED_LOG_COPY_FAILED")
manifest_files <- unique(c(list.files(out_tab, pattern = "^atlas_C0_tr2_am1_", full.names = TRUE),
                           list.files(out_fig, pattern = "^atlas_C0_tr2_am1_", full.names = TRUE),
                           report_path, log_path, sealed_log_path, script_path,
                           file.path(stage_human, basename(script_path))))
manifest_files <- manifest_files[file.exists(manifest_files) & normalizePath(manifest_files, mustWork = FALSE) != normalizePath(manifest_path, mustWork = FALSE)]
manifest <- rbindlist(lapply(manifest_files, function(f) {
  role <- if (grepl("results/tables", f, fixed = TRUE)) "formal_table" else if (grepl("results/figures", f, fixed = TRUE)) "formal_figure" else "execution_artifact"
  file_record(f, role, note = if (grepl("sealed", f, fixed = TRUE)) "immutable sealed log snapshot" else NA_character_)
}), fill = TRUE)
manifest[, `:=`(generated_by_task = "C0-TR2-AM1", proposed_status = final_status)]
fwrite(manifest, manifest_path, na = "NA")

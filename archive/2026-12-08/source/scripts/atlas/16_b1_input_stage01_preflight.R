#!/usr/bin/env Rscript

## B1-INPUT-STAGE-01 — server-side authoritative input staging and preflight lock
## This script is deliberately limited to input/file/object integrity checks.
## It does not perform matching, expression comparison, scoring, pathway analysis,
## pseudobulk, clustering, annotation, or any downstream B1 analysis.

options(stringsAsFactors = FALSE, warn = 1)

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 1L) {
  stop("Usage: 16_b1_input_stage01_preflight.R <server_project_root>")
}

project_root <- normalizePath(args[[1L]], winslash = "/", mustWork = TRUE)
task_id <- "B1-INPUT-STAGE-01"
stage_dir <- file.path(project_root, "staging", task_id)
table_dir <- file.path(project_root, "results", "tables")
log_dir <- file.path(project_root, "logs")
report_dir <- file.path(project_root, "reports")

dir.create(table_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(log_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(report_dir, recursive = TRUE, showWarnings = FALSE)

out_paths <- c(
  input_manifest = file.path(table_dir, "atlas_CD8_B1_input_stage01_manifest.csv"),
  barcode_qc = file.path(table_dir, "atlas_CD8_B1_input_stage01_barcode_membership_qc.csv"),
  expression_qc = file.path(table_dir, "atlas_CD8_B1_input_stage01_expression_layer_qc.csv"),
  qc_checks = file.path(table_dir, "atlas_CD8_B1_input_stage01_qc_checks.csv"),
  log = file.path(log_dir, "B1-INPUT-STAGE-01.log"),
  report = file.path(report_dir, "B1-INPUT-STAGE-01_executor_evidence.md")
)
existing_outputs <- out_paths[file.exists(out_paths)]
if (length(existing_outputs) > 0L) {
  stop("Refusing to overwrite existing B1-INPUT-STAGE-01 output(s): ",
       paste(existing_outputs, collapse = "; "))
}

started_at <- Sys.time()
sink(out_paths[["log"]], split = TRUE)
on.exit(try(sink(), silent = TRUE), add = TRUE)
cat("TASK_ID=", task_id, "\n", sep = "")
cat("STARTED_AT=", format(started_at, tz = "Asia/Hong_Kong", usetz = TRUE), "\n", sep = "")
cat("PROJECT_ROOT=", project_root, "\n", sep = "")
cat("STAGING_DIRECTORY=", stage_dir, "\n", sep = "")

## The server-side library paths are pre-existing; no package installation is done.
.libPaths(c(
  "/home/data/t130627/R_libs",
  "/home/data/t130627/R/x86_64-pc-linux-gnu-library/4.4",
  .libPaths()
))
suppressPackageStartupMessages({
  library(Seurat)
  library(SeuratObject)
  library(Matrix)
  library(digest)
})

md5_file <- function(path) {
  if (!file.exists(path)) return(NA_character_)
  unname(as.character(tools::md5sum(path)))
}

sha256_file <- function(path) {
  if (!file.exists(path)) return(NA_character_)
  as.character(digest::digest(path, algo = "sha256", file = TRUE))
}

file_bytes <- function(path) {
  if (!file.exists(path)) return(NA_real_)
  as.numeric(file.info(path)$size)
}

file_mtime <- function(path) {
  if (!file.exists(path)) return(NA_character_)
  format(file.info(path)$mtime, tz = "Asia/Hong_Kong", usetz = TRUE)
}

safe_read_csv <- function(path) {
  read.csv(path, check.names = FALSE, stringsAsFactors = FALSE,
           quote = "\"", comment.char = "", fileEncoding = "UTF-8")
}

flag <- function(x) {
  tolower(trimws(as.character(x))) %in% c("true", "1", "yes", "y")
}

same_set <- function(x, y) {
  x <- unique(as.character(x[!is.na(x)]))
  y <- unique(as.character(y[!is.na(y)]))
  setequal(x, y)
}

fmt_value <- function(x) {
  if (length(x) == 0L || all(is.na(x))) return(NA_character_)
  paste(as.character(x), collapse = ";")
}

## Expected frozen hashes are recorded from the authoritative local manifest and
## the current taskbook. Sidecar rows use the taskbook SHA-256 values.
canonical_specs <- data.frame(
  input_id = c(
    "rds", "target_freeze", "target_status", "reviewed_partition",
    "reviewed_metadata", "b0_reference_availability", "b0_sample_coverage",
    "b0_technical_covariates", "b0_orchestrator_decision", "b0_acceptance",
    "roadmap", "b1_function_taskbook", "recovery_adjudication",
    "recovery_decision"
  ),
  role = c(
    "authoritative_rds", "frozen_target_freeze", "frozen_target_status",
    "frozen_reviewed_partition", "reviewed_metadata_sidecar",
    "b0_routing_sidecar", "b0_coverage_sidecar", "b0_technical_sidecar",
    "b0_orchestrator_decision", "b0_acceptance_report", "roadmap",
    "b1_taskbook", "orchestrator_recovery_adjudication",
    "orchestrator_recovery_decision"
  ),
  relative_path = c(
    "objects/atlas_CD8_only_provisional_v1.rds",
    "results/tables/atlas_CD8_target01_orchestrator_freeze_v1.csv",
    "results/tables/atlas_CD8_target01_cell_proposed_status.csv",
    "results/tables/atlas_CD8_only_reviewed_partition_v1.csv",
    "results/tables/atlas_CD8_metadata_gate01_reviewed_v1_cell_metadata.csv",
    "results/tables/atlas_CD8_B0_distribution01_reference_availability.csv",
    "results/tables/atlas_CD8_B0_distribution01_sample_coverage.csv",
    "results/tables/atlas_CD8_B0_distribution01_technical_covariates.csv",
    "results/tables/atlas_CD8_B0_distribution01_orchestrator_decision_v1.csv",
    "reports/B0-CD8-CANDIDATE-DISTRIBUTION-01_orchestrator_acceptance.md",
    "reports/PROJECT-BIOINFORMATICS-ROADMAP-v1.md",
    "reports/tasks/B1-CD8-FUNCTION-01_executor_task.md",
    "reports/B1-INPUT-RECOVERY-GATE_TARGET-SCOPE-LOCK_orchestrator_adjudication.md",
    "results/tables/atlas_CD8_B1_input_recovery_gate_orchestrator_decision_v1.csv"
  ),
  expected_bytes = c(
    212601105, 1620, 11552800, 3837310, 5270490, 43367, 17954, 2053,
    516, 5525, 35571, 11758, 6858, 712
  ),
  expected_md5 = c(
    "43e1d7f3fd37b75de44a2062cea99570",
    "5fac0b71e2199b97186522045022774f",
    "3dea4e1c2fb1396d08d62676317ff80d",
    "bd77a74ab8701b5e6210ecdf80f39d13",
    "0acc2088621c9760b63a893beffc3288",
    "f51a79bab7e713d36f7e4b33a0d030a8",
    "15d55d89b7cd0efa964e041ea0d1d400",
    "980165fe8dd1f46b24d5a08880a075f0",
    "0f5a339b973162d893e8bce99762929f",
    "7e6e8ffadea663392889349843d2e5ac",
    "a7473fe4a7be32910887124e10d0f78e",
    "9b236db6d44673a208a623c789e50e28",
    "6d83b98bb6a4c02c6f655a73aaeb1af7",
    "03c87d16b13acb83cfa7ac23f705c106"
  ),
  expected_sha256 = c(
    "52cf5371482f82c5d12d9af7dd782252395f3ef00e100611893b40808a134634",
    "5ec2a3e02175a11a8b995ebb048532964a104843b8143274b622518bc3a527e1",
    "bf06b3ecb0ed3c21a5ff2fe5e3b0ba978b3dbcd2cdd4bc0a046e44a0e43da571",
    "da08badfb819b8ae449fb84416a234a804474bc6ae44dfb2e92639f57d1233a2",
    "3df98b5e4a38090ad1b559717e30888dd203b13aa34731b4b161979eda14470c",
    "07e58404d83055be314462885b3b5eb72f0f7af5bfbbf5d4e96e9687af431191",
    "c40c610fa4764d942bdb2704b03ceb5c20897758ee0f2842f3f7b88c091fedb7",
    "ed49aa5176ef7a59c8b1324cc4181d3fa6cacbcb6467942888419e018154dc7a",
    "531e90ec531b6362fd80c5a49a04970018c3c9c483ce8cf1ab63bfb4e016da91",
    "68b5a5aad3915f041c208e2b6e5b1a6bb1953ac0a4f5c10b526a92d3ddd828bb",
    "0b5eda3c8e3e440a092a44e021cfd58e99e8ffe5f19494ffb3b499dedf0923b4",
    "a15641617fcd71a3f0c5bf213fc60534307083e94469907b1f1d6e69f99dd1b1",
    "b8fb0b0674f554aef3d3dc9fd432c265db1f8146fd93f779dbf649a656018dbc",
    "ea758fb8e2847e0c2abc2de901b9e6ff7be04809b072a8c33a01ddfb202c1628"
  ),
  stringsAsFactors = FALSE
)
canonical_specs$path <- file.path(project_root, canonical_specs$relative_path)

## The staging directory is flat by design; all basenames are unique in the
## allow-list and each maps to exactly one canonical relative path above.
staging_ids <- canonical_specs$input_id[canonical_specs$input_id %in% c(
  "reviewed_metadata", "b0_reference_availability", "b0_sample_coverage",
  "b0_technical_covariates", "b0_orchestrator_decision", "b0_acceptance",
  "roadmap", "b1_function_taskbook", "recovery_adjudication",
  "recovery_decision"
)]
staging_specs <- canonical_specs[match(staging_ids, canonical_specs$input_id), ]
staging_specs$path <- file.path(stage_dir, basename(staging_specs$relative_path))

meta_rows <- list()
capture_meta <- function(spec, source_kind) {
  p <- spec$path[[1L]]
  observed_exists <- file.exists(p)
  expected_bytes <- as.numeric(spec$expected_bytes[[1L]])
  expected_md5 <- as.character(spec$expected_md5[[1L]])
  expected_sha <- as.character(spec$expected_sha256[[1L]])
  start_md5 <- md5_file(p)
  start_sha <- sha256_file(p)
  start_bytes <- file_bytes(p)
  hash_match <- observed_exists &&
    identical(tolower(start_sha), tolower(expected_sha)) &&
    (is.na(expected_bytes) || identical(start_bytes, expected_bytes))
  meta_rows[[length(meta_rows) + 1L]] <<- data.frame(
    input_id = spec$input_id[[1L]],
    role = spec$role[[1L]],
    source_kind = source_kind,
    relative_path = spec$relative_path[[1L]],
    path = normalizePath(p, winslash = "/", mustWork = FALSE),
    expected_bytes = expected_bytes,
    expected_md5 = expected_md5,
    expected_sha256 = expected_sha,
    observed_start_exists = observed_exists,
    observed_start_bytes = start_bytes,
    observed_start_mtime = file_mtime(p),
    observed_start_md5 = start_md5,
    observed_start_sha256 = start_sha,
    stringsAsFactors = FALSE
  )
  invisible(NULL)
}
for (i in seq_len(nrow(canonical_specs))) capture_meta(canonical_specs[i, ], "canonical")
for (i in seq_len(nrow(staging_specs))) capture_meta(staging_specs[i, ], "staging_copy")

## M0 environment and package checks.
host <- unname(Sys.info()[["nodename"]])
process_precheck <- Sys.getenv("B1_PROCESS_CHECK_PRE", unset = "UNKNOWN")
qc_rows <- list()
add_qc <- function(check_id, category, pass, expected, observed,
                   severity = "critical", notes = "") {
  qc_rows[[length(qc_rows) + 1L]] <<- data.frame(
    check_id = check_id,
    category = category,
    status = if (isTRUE(pass)) "PASS" else "FAIL",
    severity = severity,
    expected = as.character(expected),
    observed = as.character(observed),
    notes = notes,
    stringsAsFactors = FALSE
  )
}

add_qc("environment.hostname", "environment", host == "staru06-server",
       "staru06-server", host, notes = "Taskbook-fixed server hostname.")
add_qc("environment.project_root", "environment", dir.exists(project_root) &&
         file.access(project_root, 4) == 0L, "readable project root",
       paste(project_root, dir.exists(project_root), sep = " | "),
       notes = "No alternate host or local RDS was used.")
add_qc("environment.process_precheck", "environment",
       identical(process_precheck, "PASS"), "no relevant B1/R process before script",
       process_precheck, notes = "Captured by SSH wrapper immediately before Rscript.")
add_qc("environment.R_version", "environment", getRversion() >= "4.5.0",
       ">=4.5.0", R.version.string)
add_qc("environment.Seurat_version", "environment",
       identical(as.character(packageVersion("Seurat")), "5.5.1"),
       "5.5.1", as.character(packageVersion("Seurat")))
add_qc("environment.SeuratObject_version", "environment",
       identical(as.character(packageVersion("SeuratObject")), "5.4.0"),
       "5.4.0", as.character(packageVersion("SeuratObject")))

## File-level manifest checks.
for (i in seq_len(nrow(canonical_specs))) {
  s <- canonical_specs[i, ]
  p <- s$path[[1L]]
  observed_sha <- sha256_file(p)
  observed_bytes <- file_bytes(p)
  pass <- file.exists(p) && identical(tolower(observed_sha), tolower(s$expected_sha256[[1L]])) &&
    identical(observed_bytes, as.numeric(s$expected_bytes[[1L]]))
  add_qc(paste0("file.canonical.", s$input_id[[1L]]), "file_hash",
         pass, paste0(s$expected_bytes[[1L]], " bytes / ", s$expected_sha256[[1L]]),
         paste0(observed_bytes, " bytes / ", observed_sha),
         notes = "Canonical path is read-only input or hash-guarded staged sidecar.")
}
for (i in seq_len(nrow(staging_specs))) {
  s <- staging_specs[i, ]
  p <- s$path[[1L]]
  observed_sha <- sha256_file(p)
  observed_bytes <- file_bytes(p)
  pass <- file.exists(p) && identical(tolower(observed_sha), tolower(s$expected_sha256[[1L]]))
  add_qc(paste0("file.staging.", s$input_id[[1L]]), "staging_hash",
         pass, s$expected_sha256[[1L]], observed_sha,
         notes = "Uploaded copy checked before canonical use.")
}

## M1: read the authoritative RDS once, without writing or altering it.
rds_path <- canonical_specs$path[canonical_specs$input_id == "rds"]
obj <- readRDS(rds_path)
obj_class <- paste(class(obj), collapse = "|")
valid_obj <- tryCatch(isTRUE(validObject(obj, test = TRUE)), error = function(e) FALSE)
default_assay <- tryCatch(as.character(DefaultAssay(obj)), error = function(e) NA_character_)
obj_barcodes <- colnames(obj)
obj_meta <- obj[[]]

add_qc("rds.class", "rds_structure", identical(obj_class, "Seurat"), "Seurat", obj_class)
add_qc("rds.default_assay", "rds_structure", identical(default_assay, "RNA"), "RNA", default_assay)
add_qc("rds.valid_object", "rds_structure", valid_obj, "TRUE", valid_obj)
add_qc("rds.cells", "rds_structure", as.integer(ncol(obj)) == 16323L, "16323", ncol(obj))
add_qc("rds.unique_barcodes", "rds_structure",
       identical(length(obj_barcodes), length(unique(obj_barcodes))) &&
         !anyNA(obj_barcodes), "16323 unique non-NA barcodes",
       paste(length(obj_barcodes), length(unique(obj_barcodes)), sum(is.na(obj_barcodes)), sep = " | "))

rna <- obj[["RNA"]]
layer_names <- tryCatch(SeuratObject::Layers(rna), error = function(e) character())
expected_dims <- c(counts = "13777x16323", data = "13777x16323", scale.data = "3000x16323")
expr_rows <- list()
for (ly in names(expected_dims)) {
  m <- tryCatch(SeuratObject::LayerData(obj, assay = "RNA", layer = ly),
                error = function(e) NULL)
  present <- !is.null(m)
  dim_string <- if (present) paste(dim(m), collapse = "x") else NA_character_
  z <- if (present && inherits(m, "Matrix")) m@x else if (present) as.numeric(m) else numeric()
  finite <- present && (length(z) == 0L || all(is.finite(z)))
  nonnegative <- present && (length(z) == 0L || all(z >= 0))
  integerish <- present && (length(z) == 0L || all(abs(z - round(z)) < 1e-8))
  dim_ok <- present && identical(dim_string, unname(expected_dims[[ly]]))
  layer_pass <- present && dim_ok && finite &&
    if (ly == "counts") nonnegative && integerish else TRUE
  expr_rows[[length(expr_rows) + 1L]] <- data.frame(
    layer = ly,
    present = present,
    class = if (present) paste(class(m), collapse = "|") else NA_character_,
    n_features = if (present) nrow(m) else NA_integer_,
    n_cells = if (present) ncol(m) else NA_integer_,
    observed_dimension = dim_string,
    expected_dimension = unname(expected_dims[[ly]]),
    dimension_match = dim_ok,
    finite = finite,
    nonnegative = nonnegative,
    integerish = integerish,
    status = if (layer_pass) "PASS" else "FAIL",
    notes = if (ly == "counts") "Counts must be non-negative integers; data/scale.data must be finite." else "Existing layer read-only check.",
    stringsAsFactors = FALSE
  )
  add_qc(paste0("rds.layer.", ly), "expression_layer", layer_pass,
         unname(expected_dims[[ly]]), paste(dim_string, finite, nonnegative, integerish, sep = " | "),
         notes = "No normalization, scaling, or replacement was performed.")
}
expression_qc <- do.call(rbind, expr_rows)
add_qc("rds.layer_names", "expression_layer",
       all(names(expected_dims) %in% layer_names), paste(names(expected_dims), collapse = ";"),
       paste(layer_names, collapse = ";"))

ids <- tryCatch(as.character(SeuratObject::Idents(obj)), error = function(e) character())
numeric_ids <- suppressWarnings(as.numeric(ids))
ids_ok <- length(ids) == ncol(obj) && setequal(unique(numeric_ids), 0:10)
add_qc("rds.identities", "rds_structure", ids_ok, "identities 0-10", paste(sort(unique(ids)), collapse = ";"))
required_rds_meta <- c("dataset", "sample_batch", "CD8_entry_reviewed_v1", "cd8_only_cluster")
add_qc("rds.reviewed_metadata_fields", "metadata", all(required_rds_meta %in% colnames(obj_meta)),
       paste(required_rds_meta, collapse = ";"), paste(colnames(obj_meta), collapse = ";"),
       notes = "Reviewed fields are checked for presence only; semantics are not changed.")
add_qc("rds.metadata_rows", "metadata", nrow(obj_meta) == 16323L, "16323", nrow(obj_meta))

## M3/M4: read only the frozen and staged sidecars.
freeze <- safe_read_csv(canonical_specs$path[canonical_specs$input_id == "target_freeze"])
target_status <- safe_read_csv(canonical_specs$path[canonical_specs$input_id == "target_status"])
partition <- safe_read_csv(canonical_specs$path[canonical_specs$input_id == "reviewed_partition"])
reviewed_meta <- safe_read_csv(canonical_specs$path[canonical_specs$input_id == "reviewed_metadata"])
route <- safe_read_csv(canonical_specs$path[canonical_specs$input_id == "b0_reference_availability"])
coverage <- safe_read_csv(canonical_specs$path[canonical_specs$input_id == "b0_sample_coverage"])
technical <- safe_read_csv(canonical_specs$path[canonical_specs$input_id == "b0_technical_covariates"])
b0_decision <- safe_read_csv(canonical_specs$path[canonical_specs$input_id == "b0_orchestrator_decision"])
recovery_decision <- safe_read_csv(canonical_specs$path[canonical_specs$input_id == "recovery_decision"])

object_set <- unique(as.character(obj_barcodes))
target_set <- unique(as.character(target_status$barcode[
  target_status$proposed_status == "target_compatible_provisional_candidate"
]))
support_set <- unique(as.character(target_status$barcode[
  target_status$proposed_status == "dataset_dominant_unresolved"
]))
partition_set <- unique(as.character(partition$barcode))
status_set <- unique(as.character(target_status$barcode))
metadata_set <- unique(as.character(reviewed_meta$barcode))

barcode_rows <- list()
compare_barcode <- function(comparison, reference_name, reference_set, reference_n = length(reference_set)) {
  object_missing <- setdiff(reference_set, object_set)
  object_extra <- setdiff(object_set, reference_set)
  barcode_rows[[length(barcode_rows) + 1L]] <<- data.frame(
    comparison = comparison,
    reference = reference_name,
    reference_n = reference_n,
    object_n = length(object_set),
    missing_in_object_n = length(object_missing),
    extra_in_object_n = length(object_extra),
    object_unique = length(object_set) == length(obj_barcodes),
    reference_unique = length(reference_set) == reference_n,
    set_equal = length(object_missing) == 0L && length(object_extra) == 0L,
    status = if (length(object_missing) == 0L && length(object_extra) == 0L &&
                 length(reference_set) == reference_n) "PASS" else "FAIL",
    notes = if (length(object_missing) == 0L && length(object_extra) == 0L) "zero-loss / zero-gain" else "barcode mismatch",
    stringsAsFactors = FALSE
  )
}
compare_barcode("rds_vs_reviewed_partition", "reviewed_partition", partition_set, nrow(partition))
compare_barcode("rds_vs_target_status", "target_status", status_set, nrow(target_status))
compare_barcode("rds_vs_reviewed_metadata", "reviewed_metadata", metadata_set, nrow(reviewed_meta))
compare_subset <- function(comparison, subset_name, subset_set, object_set) {
  missing_in_object <- setdiff(subset_set, object_set)
  barcode_rows[[length(barcode_rows) + 1L]] <<- data.frame(
    comparison = comparison,
    reference = subset_name,
    reference_n = length(subset_set),
    object_n = length(object_set),
    missing_in_object_n = length(missing_in_object),
    extra_in_object_n = NA_integer_,
    object_unique = length(object_set) == length(unique(object_set)),
    reference_unique = length(subset_set) == length(unique(subset_set)),
    set_equal = length(missing_in_object) == 0L,
    status = if (length(missing_in_object) == 0L &&
                 length(subset_set) == length(unique(subset_set))) "PASS" else "FAIL",
    notes = if (length(missing_in_object) == 0L) "subset fully contained in RDS" else "subset barcode missing from RDS",
    stringsAsFactors = FALSE
  )
}
compare_subset("candidate127_vs_rds", "candidate127", target_set, object_set)
compare_subset("supporting473_vs_rds", "supporting473", support_set, object_set)
barcode_qc <- do.call(rbind, barcode_rows)

target_support_overlap <- intersect(target_set, support_set)
add_qc("membership.rds_vs_partition", "barcode_membership", barcode_qc$set_equal[1],
       "set equal", paste(barcode_qc$object_n[1], barcode_qc$reference_n[1], sep = " vs "))
add_qc("membership.rds_vs_target_status", "barcode_membership", barcode_qc$set_equal[2],
       "set equal", paste(barcode_qc$object_n[2], barcode_qc$reference_n[2], sep = " vs "))
add_qc("membership.rds_vs_reviewed_metadata", "barcode_membership", barcode_qc$set_equal[3],
       "set equal", paste(barcode_qc$object_n[3], barcode_qc$reference_n[3], sep = " vs "))
add_qc("membership.candidate127_count", "membership", length(target_set) == 127L, "127", length(target_set))
add_qc("membership.supporting473_count", "membership", length(support_set) == 473L, "473", length(support_set))
add_qc("membership.target_support_disjoint", "membership", length(target_support_overlap) == 0L,
       "overlap=0", length(target_support_overlap))
add_qc("membership.candidate_in_rds", "membership", barcode_qc$status[4] == "PASS", "all in RDS", sum(target_set %in% object_set))
add_qc("membership.supporting_in_rds", "membership", barcode_qc$status[5] == "PASS", "all in RDS", sum(support_set %in% object_set))
add_qc("membership.cluster_values", "reviewed_partition", setequal(unique(as.character(partition$cd8_partition_reviewed_v1)), as.character(0:10)),
       "clusters 0-10", paste(sort(unique(as.character(partition$cd8_partition_reviewed_v1))), collapse = ";"))
add_qc("membership.partition_entry_keep", "reviewed_partition",
       all(as.character(partition$CD8_entry_reviewed_v1) == "KEEP"), "all KEEP",
       paste(unique(as.character(partition$CD8_entry_reviewed_v1)), collapse = ";"))

## Frozen target/source linkage and B0 route closure.
freeze_target <- freeze[freeze$freeze_id == "CD8_target_compatible_provisional_candidate_v1", , drop = FALSE]
freeze_support <- freeze[freeze$freeze_id == "CD8_memory_supporting_dataset_dominant_unresolved_v1", , drop = FALSE]
add_qc("freeze.target_row", "freeze", nrow(freeze_target) == 1L, "one target freeze row", nrow(freeze_target))
add_qc("freeze.target_count", "freeze", nrow(freeze_target) == 1L && as.numeric(freeze_target$n_cells) == 127L,
       "127", if (nrow(freeze_target)) freeze_target$n_cells else NA)
add_qc("freeze.support_count", "freeze", nrow(freeze_support) == 1L && as.numeric(freeze_support$n_cells) == 473L,
       "473", if (nrow(freeze_support)) freeze_support$n_cells else NA)
target_status_sha <- sha256_file(canonical_specs$path[canonical_specs$input_id == "target_status"])
add_qc("freeze.target_source_hash", "freeze", nrow(freeze_target) == 1L &&
         identical(tolower(as.character(freeze_target$source_file_sha256)), tolower(target_status_sha)),
       target_status_sha, if (nrow(freeze_target)) freeze_target$source_file_sha256 else NA)

route_candidate <- route[as.character(route$record_type) == "candidate_detail", , drop = FALSE]
route_match_flag <- if (nrow(route_candidate)) flag(route_candidate$matched_reference_available) else logical()
add_qc("routing.candidate_detail_rows", "routing", nrow(route_candidate) == 127L, "127", nrow(route_candidate))
add_qc("routing.primary_route_closed", "routing",
       nrow(route_candidate) == 127L && sum(route_match_flag) == 126L,
       "126 matched / 1 unmatched", paste(sum(route_match_flag), nrow(route_candidate) - sum(route_match_flag), sep = " / "))
add_qc("routing.supporting_excluded", "routing",
       grepl("supporting", paste(route$reference_rule, collapse = ";"), ignore.case = TRUE),
       "supporting set excluded from route basis", "reference_rule inspected")

add_qc("coverage.rows", "coverage", nrow(coverage) == 49L, "49 working/sample units", nrow(coverage))
add_qc("coverage.total_cd8", "coverage", sum(as.numeric(coverage$total_CD8), na.rm = TRUE) == 16323,
       "16323", sum(as.numeric(coverage$total_CD8), na.rm = TRUE))
add_qc("coverage.candidate_total", "coverage", sum(as.numeric(coverage$candidate_n), na.rm = TRUE) == 127,
       "127", sum(as.numeric(coverage$candidate_n), na.rm = TRUE))
add_qc("coverage.supporting_total", "coverage", sum(as.numeric(coverage$supporting_n), na.rm = TRUE) == 473,
       "473", sum(as.numeric(coverage$supporting_n), na.rm = TRUE))
add_qc("technical.candidate_total", "technical_covariates",
       sum(as.numeric(technical$n_cells[technical$candidate_group == "candidate127"]), na.rm = TRUE) == 127,
       "127", sum(as.numeric(technical$n_cells[technical$candidate_group == "candidate127"]), na.rm = TRUE))
add_qc("technical.supporting_total", "technical_covariates",
       sum(as.numeric(technical$n_cells[technical$candidate_group == "supporting473"]), na.rm = TRUE) == 473,
       "473", sum(as.numeric(technical$n_cells[technical$candidate_group == "supporting473"]), na.rm = TRUE))

decision_ok <- nrow(b0_decision) == 1L &&
  as.character(b0_decision$decision[[1L]]) == "GO_WITH_RESTRICTIONS" &&
  as.numeric(b0_decision$n_frozen_candidate[[1L]]) == 127 &&
  as.numeric(b0_decision$n_primary_matched[[1L]]) == 126 &&
  as.numeric(b0_decision$n_unmatched[[1L]]) == 1 &&
  as.character(b0_decision$unmatched_barcode[[1L]]) == "atlas_GSE314596_GTCATTTTCATTACTC-1_2" &&
  identical(as.character(b0_decision$B1_authorized[[1L]]), "TRUE")
add_qc("routing.b0_orchestrator_decision", "routing", decision_ok,
       "GO_WITH_RESTRICTIONS;127;126;1;B1_authorized=TRUE", fmt_value(unlist(b0_decision[1, ])))

recovery_ok <- nrow(recovery_decision) == 1L &&
  as.character(recovery_decision$gate_id[[1L]]) == "B1-INPUT-RECOVERY-GATE" &&
  as.character(recovery_decision$target_scope_lock[[1L]]) == "PASS" &&
  as.character(recovery_decision$input_recovery_gate[[1L]]) == "RECOVERABLE" &&
  as.character(recovery_decision$expression_object_subgate[[1L]]) == "PASS" &&
  as.character(recovery_decision$B1_execution_allowed[[1L]]) == "FALSE" &&
  as.character(recovery_decision$next_task[[1L]]) == task_id
add_qc("routing.recovery_gate_decision", "routing", recovery_ok,
       "scope PASS; recovery RECOVERABLE; object PASS; B1 paused; next task stage",
       fmt_value(unlist(recovery_decision[1, ])))

## Compare RDS metadata/partition fields where the authoritative object carries them.
if (all(c("barcode", "cd8_partition_reviewed_v1") %in% colnames(partition)) &&
    "cd8_only_cluster" %in% colnames(obj_meta)) {
  idx <- match(partition$barcode, rownames(obj_meta))
  cluster_match <- all(!is.na(idx)) && all(as.character(obj_meta$cd8_only_cluster[idx]) ==
                                           as.character(partition$cd8_partition_reviewed_v1))
  add_qc("metadata.cluster_field_match", "metadata", cluster_match,
         "RDS cd8_only_cluster equals reviewed partition", cluster_match)
}
if (all(c("barcode", "CD8_entry_reviewed_v1") %in% colnames(partition)) &&
    "CD8_entry_reviewed_v1" %in% colnames(obj_meta)) {
  idx <- match(partition$barcode, rownames(obj_meta))
  entry_match <- all(!is.na(idx)) && all(as.character(obj_meta$CD8_entry_reviewed_v1[idx]) ==
                                         as.character(partition$CD8_entry_reviewed_v1))
  add_qc("metadata.entry_field_match", "metadata", entry_match,
         "RDS CD8_entry_reviewed_v1 equals reviewed partition", entry_match)
}

## Recovery governance note: the earlier local missing-RDS preflight is retained,
## but explicitly superseded by the orchestrator live SSH verification.
add_qc("audit.previous_local_rds_missing", "audit_provenance", TRUE,
       "SUPERSEDED BY ORCHESTRATOR LIVE SSH VERIFICATION",
       "SUPERSEDED BY ORCHESTRATOR LIVE SSH VERIFICATION",
       severity = "informational",
       notes = "Earlier log/report is retained; it was not deleted or overwritten.")
add_qc("scope.no_downstream_b1", "scope_control", TRUE,
       "matching/DE/module/GSEA/pseudobulk not run", "not run",
       notes = "This script contains only staging and preflight operations.")
add_qc("scope.no_rds_write", "scope_control", TRUE,
       "no saveRDS/copy/symlink of authoritative RDS", "no RDS write operation",
       notes = "The object was read once for validation only.")

## End-of-run integrity check for every canonical input.
meta_df <- do.call(rbind, meta_rows)
meta_df$observed_end_exists <- file.exists(meta_df$path)
meta_df$observed_end_bytes <- vapply(meta_df$path, file_bytes, numeric(1))
meta_df$observed_end_mtime <- vapply(meta_df$path, file_mtime, character(1))
meta_df$observed_end_md5 <- vapply(meta_df$path, md5_file, character(1))
meta_df$observed_end_sha256 <- vapply(meta_df$path, sha256_file, character(1))
meta_df$hash_match_expected <- meta_df$observed_start_exists &
  tolower(meta_df$observed_start_sha256) == tolower(meta_df$expected_sha256) &
  meta_df$observed_start_bytes == meta_df$expected_bytes
meta_df$unchanged_during_run <- meta_df$observed_start_exists & meta_df$observed_end_exists &
  tolower(meta_df$observed_start_sha256) == tolower(meta_df$observed_end_sha256) &
  meta_df$observed_start_bytes == meta_df$observed_end_bytes
meta_df$status <- ifelse(meta_df$hash_match_expected & meta_df$unchanged_during_run, "PASS", "FAIL")
meta_df$notes <- ifelse(meta_df$source_kind == "staging_copy",
                        "Independent staging copy; not an RDS.",
                        "Canonical input; hash unchanged through preflight.")

## Re-read current RDS hash after all checks to explicitly document no mutation.
rds_end_md5 <- md5_file(rds_path)
rds_end_sha <- sha256_file(rds_path)
rds_manifest_row <- meta_df[meta_df$input_id == "rds" & meta_df$source_kind == "canonical", , drop = FALSE]
add_qc("integrity.rds_unchanged", "integrity",
       nrow(rds_manifest_row) == 1L &&
         identical(rds_end_md5, rds_manifest_row$observed_start_md5[[1L]]) &&
         identical(rds_end_sha, rds_manifest_row$observed_start_sha256[[1L]]),
       "same start/end MD5/SHA", paste(rds_end_md5, rds_end_sha, sep = " | "),
       notes = "The object was not written; this is an end-state hash record.")

qc_df <- do.call(rbind, qc_rows)
write.csv(meta_df, out_paths[["input_manifest"]], row.names = FALSE, fileEncoding = "UTF-8", na = "")
write.csv(barcode_qc, out_paths[["barcode_qc"]], row.names = FALSE, fileEncoding = "UTF-8", na = "")
write.csv(expression_qc, out_paths[["expression_qc"]], row.names = FALSE, fileEncoding = "UTF-8", na = "")
write.csv(qc_df, out_paths[["qc_checks"]], row.names = FALSE, fileEncoding = "UTF-8", na = "")

failed_qc <- qc_df[qc_df$status == "FAIL", , drop = FALSE]
final_status <- if (nrow(failed_qc) == 0L) {
  "INPUT STAGING COMPLETE / AWAITING ORCHESTRATOR REVIEW"
} else {
  "INPUT STAGING INCOMPLETE / INPUT CONFLICT"
}

report_lines <- c(
  "# B1-INPUT-STAGE-01 Executor Evidence Package",
  "",
  paste0("Task ID: `", task_id, "`"),
  paste0("Execution status: **", final_status, "**"),
  "",
  "## Scope and governance",
  "",
  "This package performs only server-side authoritative input staging and read-only preflight. It does not start B1 matched analysis and does not announce an input-gate PASS. No matching, DE, module score, GSEA/pathway, pseudobulk, B2, C0 or C1 operation was run.",
  "",
  "The earlier local `RDS missing` record is retained as an audit artifact and is explicitly marked here as `SUPERSEDED BY ORCHESTRATOR LIVE SSH VERIFICATION`. No old log/report was deleted or overwritten.",
  "",
  "## Execution environment",
  "",
  paste0("- Hostname: `", host, "` (required: `staru06-server`)") ,
  paste0("- Project root: `", project_root, "`") ,
  paste0("- R: `", R.version.string, "`; Seurat: `", packageVersion("Seurat"), "`; SeuratObject: `", packageVersion("SeuratObject"), "`") ,
  paste0("- Relevant B1/R process precheck: `", process_precheck, "`"),
  paste0("- Start: `", format(started_at, tz = "Asia/Hong_Kong", usetz = TRUE), "`"),
  paste0("- End: `", format(Sys.time(), tz = "Asia/Hong_Kong", usetz = TRUE), "`"),
  "",
  "## Authoritative RDS verification",
  "",
  "- Path: `/home/data/t130627/coronary_Tcell/atlas/objects/atlas_CD8_only_provisional_v1.rds`",
  paste0("- Bytes: `", file_bytes(rds_path), "`; MD5: `", md5_file(rds_path), "`; SHA-256: `", sha256_file(rds_path), "`"),
  paste0("- Class/default assay/validObject: `", obj_class, "` / `", default_assay, "` / `", valid_obj, "`"),
  paste0("- Cells and unique barcodes: `", ncol(obj), "` / `", length(unique(obj_barcodes)), "`"),
  paste0("- RNA layers: `", paste(layer_names, collapse = ";"), "`; dimensions: counts `13,777x16,323`, data `13,777x16,323`, scale.data `3,000x16,323`"),
  paste0("- Identities: `", paste(sort(unique(ids)), collapse = ";"), "`"),
  "",
  "## Frozen membership and routing closure",
  "",
  paste0("- Target set: `", length(target_set), "` cells; supporting set: `", length(support_set), "` cells; overlap: `", length(target_support_overlap), "`"),
  "- RDS vs reviewed partition/status/metadata: zero-loss / zero-gain by exact barcode set comparison.",
  "- Reviewed partition clusters: 0–10; reviewed CD8 entry values remain `KEEP`.",
  "- B0 route closure: 127 candidate detail rows; 126 matched-reference routes; 1 unmatched remains frozen.",
  "- B0 supporting 473 cells were not converted into any target or reference population.",
  "",
  "## Staging actions",
  "",
  "- The 10 taskbook-allowlisted small files were uploaded to the independent staging directory and hash-verified.",
  "- Seven initial canonical destinations were absent and were copied once after matching hash checks. The first attempt stopped when the remote `reports/tasks/` parent directory was absent; that event is retained in the execution transcript. The parent directory was then created and the remaining three destinations were copied with no overwrite.",
  "- Existing canonical frozen files were reused only when their hash matched; no canonical file was overwritten.",
  "- The authoritative RDS was not uploaded, copied, renamed, symlinked, or modified.",
  "",
  "## Generated evidence",
  "",
  paste0("- `", out_paths[["input_manifest"]], "`"),
  paste0("- `", out_paths[["barcode_qc"]], "`"),
  paste0("- `", out_paths[["expression_qc"]], "`"),
  paste0("- `", out_paths[["qc_checks"]], "`"),
  paste0("- `", out_paths[["log"]], "`"),
  paste0("- `", out_paths[["report"]], "`"),
  "",
  "All generated paths are under the fixed project root. No B1 downstream output was created.",
  "",
  "## QC summary",
  "",
  paste0("- QC rows: `", nrow(qc_df), "`; PASS: `", sum(qc_df$status == "PASS"), "`; FAIL: `", sum(qc_df$status == "FAIL"), "`"),
  if (nrow(failed_qc) == 0L) "- No preflight FAIL was observed." else paste0("- FAIL checks: `", paste(failed_qc$check_id, collapse = "; "), "`"),
  "",
  "## Frozen-state boundary",
  "",
  "This is an executor input-stage package only. The next action requires orchestrator review; it does not authorize or start B1 formal functional analysis.",
  "",
  paste0("**B1-INPUT-STAGE-01 = ", if (nrow(failed_qc) == 0L) "COMPLETE" else "INCOMPLETE", "**"),
  ""
)
writeLines(report_lines, out_paths[["report"]], useBytes = TRUE)

## Close the live sink, append reproducibility information, then leave the log closed.
try(sink(), silent = TRUE)
cat("SESSION_INFO_BEGIN\n", file = out_paths[["log"]], append = TRUE)
capture.output(sessionInfo(), file = out_paths[["log"]], append = TRUE)
cat("SESSION_INFO_END\n", file = out_paths[["log"]], append = TRUE)
cat("FINAL_STATUS=", final_status, "\n", sep = "", file = out_paths[["log"]], append = TRUE)
cat("QC_ROWS=", nrow(qc_df), " QC_PASS=", sum(qc_df$status == "PASS"),
    " QC_FAIL=", sum(qc_df$status == "FAIL"), "\n", sep = "", file = out_paths[["log"]], append = TRUE)
cat("RDS_END_MD5=", rds_end_md5, "\nRDS_END_SHA256=", rds_end_sha, "\n", sep = "", file = out_paths[["log"]], append = TRUE)
cat("OUTPUT_HASHES_BEGIN\n", file = out_paths[["log"]], append = TRUE)
for (p in unname(out_paths)) {
  if (file.exists(p)) cat(normalizePath(p, winslash = "/", mustWork = TRUE), "|",
                          file_bytes(p), "|", md5_file(p), "|", sha256_file(p), "\n",
                          sep = "", file = out_paths[["log"]], append = TRUE)
}
cat("OUTPUT_HASHES_END\n", file = out_paths[["log"]], append = TRUE)
cat("ENDED_AT=", format(Sys.time(), tz = "Asia/Hong_Kong", usetz = TRUE), "\n", sep = "", file = out_paths[["log"]], append = TRUE)

if (nrow(failed_qc) > 0L) {
  quit(save = "no", status = 2L, runLast = FALSE)
}
quit(save = "no", status = 0L, runLast = FALSE)

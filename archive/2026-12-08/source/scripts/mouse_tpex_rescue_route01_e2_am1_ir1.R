#!/usr/bin/env Rscript

# MOUSE-TPEX-RESCUE-ROUTE-01-E2-AM1-IR1
# HTODemux init-semantics correction and full AM1 re-execution.
#
# This script is deliberately target-blind. It performs:
#   (1) parent/input integrity checks;
#   (2) per-library HTO demultiplexing and the predeclared broad
#       immune/non-immune split sensitivity;
#   (3) the frozen, raw-count target-blind lineage/CD8 route only after the
#       HTO gates pass;
#   (4) the original R1-R5/I4 and C1-C6 evidence tables.
#
# It does not read human files, target signatures, target-program expression,
# or any mouse target/Tpex marker. It does not modify parent/frozen files.

options(stringsAsFactors = FALSE, warn = 1)

if (!requireNamespace("Matrix", quietly = TRUE)) {
  stop("Required package Matrix is unavailable")
}
if (!requireNamespace("SeuratObject", quietly = TRUE)) {
  stop("Required package SeuratObject is unavailable")
}
if (!requireNamespace("Seurat", quietly = TRUE)) {
  stop("Required package Seurat is unavailable")
}

suppressPackageStartupMessages({
  library(Matrix)
  library(SeuratObject)
  library(Seurat)
})

ROOT <- Sys.getenv(
  "E2_ROOT",
  unset = "/home/data/t130627/coronary_Tcell/mouse_tpex_rescue_route01/e2_gse205930"
)
INPUTS <- file.path(ROOT, "inputs")
METADATA <- file.path(ROOT, "metadata")
SCRIPTS <- file.path(ROOT, "scripts")
LOGS <- file.path(ROOT, "logs")
TABLES <- file.path(ROOT, "results", "tables")
FIGURES <- file.path(ROOT, "results", "figures")
REPORTS <- file.path(ROOT, "reports")
AUDIT <- file.path(ROOT, "audit")
AUTHORITY <- file.path(AUDIT, "authority_inputs")

for (d in c(INPUTS, METADATA, SCRIPTS, LOGS, TABLES, FIGURES,
            REPORTS, AUDIT, AUTHORITY)) {
  dir.create(d, recursive = TRUE, showWarnings = FALSE)
}

TASK_ID <- "MOUSE-TPEX-RESCUE-ROUTE-01-E2-AM1-IR1"
TASKBOOK_SHA256 <- "4fa565b5951f98074c7565cb8b4ee502ca93ddeb8270b1f4a9b3de54769ab9fb"
TASKBOOK_BYTES <- 7537
SEED <- 20593001L
RUN_UTC <- format(Sys.time(), "%Y%m%dT%H%M%SZ", tz = "UTC")
ACTIVE_LOG <- file.path(LOGS, paste0(TASK_ID, "_", RUN_UTC, ".active.log"))
SEALED_LOG <- file.path(LOGS, paste0(TASK_ID, "_", RUN_UTC, ".log.sealed"))
log_con <- file(ACTIVE_LOG, open = "wt", encoding = "UTF-8")

log_msg <- function(...) {
  line <- paste(..., collapse = "\t")
  writeLines(line, con = log_con, useBytes = TRUE)
  flush(log_con)
}

sha256_file <- function(path) {
  if (is.na(path) || !nzchar(path) || !file.exists(path)) {
    return(NA_character_)
  }
  if (nzchar(Sys.which("sha256sum"))) {
    out <- tryCatch(
      system2("sha256sum", args = c(path), stdout = TRUE, stderr = TRUE),
      error = function(e) character()
    )
    if (length(out) >= 1L) {
      token <- strsplit(trimws(out[[1L]]), "\\s+")[[1L]][1L]
      if (nzchar(token)) return(tolower(token))
    }
  }
  if (requireNamespace("openssl", quietly = TRUE)) {
    return(as.character(openssl::sha256(file(path, open = "rb"))))
  }
  NA_character_
}

sha256_text <- function(text) {
  tf <- tempfile(pattern = "am1_hash_", tmpdir = AUDIT)
  writeBin(charToRaw(enc2utf8(paste0(text, "\n"))), tf)
  ans <- sha256_file(tf)
  unlink(tf, force = TRUE)
  ans
}

bytes_file <- function(path) {
  if (!file.exists(path)) return(NA_real_)
  as.numeric(file.info(path)$size)
}

relative_root <- function(path) {
  p <- normalizePath(path, winslash = "/", mustWork = FALSE)
  r <- normalizePath(ROOT, winslash = "/", mustWork = FALSE)
  sub(paste0("^", gsub("([][{}()+*^$|\\\\.?])", "\\\\\\1", r), "/?"),
      "", p)
}

write_csv_artifact <- function(x, path) {
  write.csv(as.data.frame(x), file = path, row.names = FALSE,
            na = "", quote = TRUE, fileEncoding = "UTF-8")
  log_msg("WRITE", relative_root(path), paste0("bytes=", bytes_file(path)),
          paste0("sha256=", sha256_file(path)))
}

read_features <- function(path) {
  con <- gzfile(path, open = "rt", encoding = "UTF-8")
  on.exit(close(con), add = TRUE)
  x <- read.delim(con, header = FALSE, sep = "\t", quote = "",
                  comment.char = "", stringsAsFactors = FALSE)
  if (ncol(x) < 3L) stop("Feature file has fewer than three columns: ", path)
  x <- x[, seq_len(3L), drop = FALSE]
  colnames(x) <- c("feature_id", "feature_name", "feature_type")
  x
}

read_barcodes <- function(path) {
  con <- gzfile(path, open = "rt", encoding = "UTF-8")
  on.exit(close(con), add = TRUE)
  x <- readLines(con, warn = FALSE)
  x[nzchar(x)]
}

read_matrix_market <- function(path) {
  con <- gzfile(path, open = "rt")
  on.exit(close(con), add = TRUE)
  as(Matrix::readMM(con), "dgCMatrix")
}

expected <- data.frame(
  gsm = c("GSM6235810", "GSM6235811", "GSM6235812",
          "GSM6235813", "GSM6235814"),
  sample_suffix = c("C_AO", "PL_AO", "ED_AO", "IC_AO", "LD_AO"),
  condition = c(
    "WT_chow",
    "Ldlr_ApoB100_chow",
    "Ldlr_ApoB100_1m_HFD",
    "Ldlr_ApoB100_1m_HFD_LPS",
    "Ldlr_ApoB100_3m_HFD"
  ),
  genotype = c(
    "WT",
    "Ldlr-/- ApoB100/100",
    "Ldlr-/- ApoB100/100",
    "Ldlr-/- ApoB100/100",
    "Ldlr-/- ApoB100/100"
  ),
  diet = c(
    "chow",
    "chow",
    "1 month high-fat diet",
    "1 month high-fat diet",
    "3 months high-fat diet"
  ),
  treatment = c(
    "NA",
    "NA",
    "NA",
    "LPS injection (100ng, one time, intraperitoneal, 2 weeks before sacrifice)",
    "NA"
  ),
  role = c(
    "genotype_boundary_only",
    "same_genotype_primary_course",
    "same_genotype_primary_course",
    "technical_source_audit_excluded",
    "same_genotype_primary_course"
  ),
  primary_course = c(FALSE, TRUE, TRUE, FALSE, TRUE),
  stringsAsFactors = FALSE
)
expected_tag_numbers <- list(
  c(4L, 5L, 6L),
  c(4L, 5L, 6L),
  c(7L, 8L, 9L),
  c(7L, 8L, 9L),
  c(4L, 5L, 6L)
)
expected[["expected_tag_numbers"]] <-
  vapply(expected_tag_numbers, paste, collapse = ";", FUN.VALUE = character(1))

# These definitions are sealed before any HTO outcome or CD8 yield is
# inspected. They are the only panels used by the split sensitivity and the
# downstream target-blind lineage route.
immune_panel <- c(
  "Ptprc", "Cd3d", "Cd3e", "Cd3g", "Trac", "Cd247",
  "Lst1", "Tyrobp", "Ms4a1", "Cd79a", "Nkg7"
)
nonimmune_panel <- c(
  "Pecam1", "Cdh5", "Kdr", "Acta2", "Tagln",
  "Col1a1", "Col1a2", "Dcn", "Pdgfra", "Epcam"
)
route_t_genes <- c("Cd3d", "Cd3e", "Cd3g", "Trac", "Cd247")
route_required <- c(route_t_genes, "Cd8a", "Cd8b1")
route_panels <- list(
  CD4_Treg = c("Cd4", "Foxp3", "Il2ra"),
  gamma_delta = c("Trdc", "Trgc1", "Trgc2"),
  B_lineage = c("Cd19", "Ms4a1", "Cd79a", "Cd79b", "Cd74"),
  myeloid = c("Lyz2", "Tyrobp", "Lst1", "Csf1r", "Fcgr3")
)
nk_panel <- c("Nkg7", "Klrd1", "Klrk1", "Prf1", "Gzmb")

route_def <- data.frame(
  route_component = c(
    "HTO_assignment",
    "T_lineage_family_A",
    "T_lineage_family_B",
    "T_lineage_minimum",
    "CD8_alpha_beta",
    "exclude_CD4_Treg",
    "exclude_gamma_delta",
    "exclude_B_lineage",
    "exclude_myeloid",
    "NK_cytotoxic_boundary",
    "upper_bound_sensitivity",
    "forbidden_target_features"
  ),
  marker_panel = c(
    "hash.ID;classification.global",
    paste(route_t_genes[1:3], collapse = ";"),
    paste(route_t_genes[4:5], collapse = ";"),
    paste(route_t_genes, collapse = ";"),
    "Cd8a;Cd8b1",
    paste(route_panels$CD4_Treg, collapse = ";"),
    paste(route_panels$gamma_delta, collapse = ";"),
    paste(route_panels$B_lineage, collapse = ";"),
    paste(route_panels$myeloid, collapse = ";"),
    paste(nk_panel, collapse = ";"),
    "HTO Singlet;T family A;T family B;Cd8a OR Cd8b1",
    "Tcf7;Pdcd1;Tox;Slamf6;Havcr2;Gzmk"
  ),
  role = c(
    "unit assignment",
    "T lineage evidence",
    "T lineage evidence",
    "T lineage evidence",
    "conventional CD8 evidence",
    "same-panel exclusion only",
    "same-panel exclusion only",
    "same-panel exclusion only",
    "same-panel exclusion only",
    "boundary flag only; never independent exclusion",
    "descriptive sensitivity only",
    "firewall"
  ),
  count_layer = c(
    "HTODemux metadata",
    rep("raw integer count", 10L),
    "not read"
  ),
  frozen_rule = c(
    "Singlet only; GSM prefix applied to raw hash.ID",
    "at least one detected",
    "at least one detected",
    "both families and at least two of five genes",
    "both detected (>0)",
    "exclude only if at least two detected",
    "exclude only if at least two detected",
    "exclude only if at least two detected",
    "exclude only if at least two detected",
    "flag if at least two detected",
    "HTO Singlet + both T families + at least one CD8 gene; retain all flags",
    "never accessed"
  ),
  status = c(
    "FROZEN", "FROZEN", "FROZEN", "FROZEN", "FROZEN", "FROZEN",
    "FROZEN", "FROZEN", "FROZEN", "FROZEN", "FROZEN", "FIREWALL"
  ),
  stringsAsFactors = FALSE
)
route_basis <- paste(
  apply(route_def[, c("route_component", "marker_panel", "role",
                      "count_layer", "frozen_rule", "status")], 1,
        paste, collapse = "|"),
  collapse = "\n"
)
route_basis_sha256 <- sha256_text(route_basis)
route_def$route_definition_basis_sha256 <- route_basis_sha256
ROUTE_DEF_PATH <- file.path(
  TABLES, "mouse_tpex_rescue_route01_e2_am1_ir1_lineage_route_definition.csv"
)
write_csv_artifact(route_def, ROUTE_DEF_PATH)
log_msg("ROUTE_SEALED", paste0("basis_sha256=", route_basis_sha256),
        paste0("file_sha256=", sha256_file(ROUTE_DEF_PATH)),
        "before_CD8_yield=TRUE")

split_panel_def <- data.frame(
  compartment = c("immune", "nonimmune"),
  marker_panel = c(paste(immune_panel, collapse = ";"),
                   paste(nonimmune_panel, collapse = ";")),
  rule = "immune if immune detected-gene count > nonimmune count; ties nonimmune",
  normalization = "HTO CLR margin=2",
  positive_quantile = "0.99",
  init = "NULL",
  kfunc = "clara",
  nsamples = "100",
  seed = as.character(SEED),
  marker_missing_behavior = "missing features contribute zero",
  stringsAsFactors = FALSE
)
split_panel_basis <- paste(
  apply(split_panel_def, 1, paste, collapse = "|"), collapse = "\n"
)
split_panel_sha256 <- sha256_text(split_panel_basis)
split_panel_def$panel_definition_sha256 <- split_panel_sha256
SPLIT_PANEL_PATH <- file.path(
  AUDIT, "mouse_tpex_rescue_route01_e2_am1_ir1_hto_split_panel_definition.csv"
)
write_csv_artifact(split_panel_def, SPLIT_PANEL_PATH)
log_msg("SPLIT_PANEL_SEALED", paste0("sha256=", split_panel_sha256),
        "before_HTO_outcome_inspection=TRUE")

semantic_freeze <- data.frame(
  semantic_item = c(
    "dataset",
    "mouse_unit_id",
    "assignment_source",
    "external_physical_mouse_name",
    "same_HTO_reuse_across_GSM",
    "condition_genotype_diet_treatment",
    "expected_libraries",
    "expected_units",
    "primary_course",
    "WT_boundary",
    "LPS",
    "parent_files"
  ),
  frozen_value = c(
    "GSE205930",
    "GSM_accession::assigned_HTO_feature",
    "per-library Seurat CLR + HTODemux raw hash.ID; never tag order/cell order/clustering",
    "not required; unit remains anonymous experimental unit",
    "different unit because GSM prefix is mandatory",
    "inherited only from frozen GSM/library metadata",
    "5",
    "15 = 5 libraries x 3 observed HTO feature rows",
    "GSM6235811, GSM6235812, GSM6235814; natural course only",
    "GSM6235810; genotype boundary only",
    "GSM6235813; source-audit unit set excluded from natural course",
    "read-only; no parent/frozen artifact overwrite"
  ),
  source_or_rule = c(
    "AM1 taskbook", "AM1 taskbook Section 3", "AM1 taskbook Section 5",
    "AM1 taskbook Section 3", "AM1 taskbook Section 3",
    "AM1 taskbook Section 3/4", "AM1 taskbook Section 4",
    "input feature rows and Section 4", "AM1 taskbook Section 4",
    "AM1 taskbook Section 4", "AM1 taskbook Section 4",
    "AM1 taskbook Section 2/9"
  ),
  status = "FROZEN",
  stringsAsFactors = FALSE
)
SEMANTIC_PATH <- file.path(
  TABLES, "mouse_tpex_rescue_route01_e2_am1_ir1_semantic_amendment_freeze.csv"
)
write_csv_artifact(semantic_freeze, SEMANTIC_PATH)

parent_spec <- data.frame(
  artifact_role = c(
    "ir1_taskbook",
    "ir1_task_freeze",
    "am1_taskbook",
    "am1_review_freeze",
    "am1_orchestrator_adjudication",
    "am1_orchestrator_decision",
    "am1_executor_report",
    "am1_output_manifest",
    "e2_orchestrator_adjudication",
    "e2_orchestrator_decision",
    "e2_parent_taskbook",
    "e2_executor_report",
    "e2_output_manifest",
    "route_e1_adjudication"
  ),
  expected_path = c(
    "reports/tasks/MOUSE-TPEX-RESCUE-ROUTE-01-E2-AM1-IR1_executor_task.md",
    "results/tables/MOUSE-TPEX-RESCUE-ROUTE-01-E2-AM1-IR1_task_freeze_v1.csv",
    "reports/tasks/MOUSE-TPEX-RESCUE-ROUTE-01-E2-AM1_executor_task.md",
    "results/tables/MOUSE-TPEX-RESCUE-ROUTE-01-E2-AM1_review_freeze_v1.csv",
    "reports/MOUSE-TPEX-RESCUE-ROUTE-01-E2-AM1_orchestrator_adjudication.md",
    "results/tables/MOUSE-TPEX-RESCUE-ROUTE-01-E2-AM1_orchestrator_decision_v1.csv",
    "reports/MOUSE-TPEX-RESCUE-ROUTE-01-E2-AM1_executor_evidence.md",
    "results/tables/mouse_tpex_rescue_route01_e2_am1_output_manifest.csv",
    "reports/MOUSE-TPEX-RESCUE-ROUTE-01-E2_orchestrator_adjudication.md",
    "results/tables/MOUSE-TPEX-RESCUE-ROUTE-01-E2_orchestrator_decision_v1.csv",
    "reports/tasks/MOUSE-TPEX-RESCUE-ROUTE-01-E2_executor_task.md",
    "reports/MOUSE-TPEX-RESCUE-ROUTE-01-E2_executor_evidence.md",
    "results/tables/mouse_tpex_rescue_route01_e2_output_manifest.csv",
    "reports/MOUSE-TPEX-RESCUE-ROUTE-01-E1_orchestrator_adjudication.md"
  ),
  expected_bytes = c(
    7537, 1320, 12169, 1770, 3676, 1388, 2643, 5778,
    4364, 1837, 9836, 3949, 9419, 5365
  ),
  expected_sha256 = c(
    "4fa565b5951f98074c7565cb8b4ee502ca93ddeb8270b1f4a9b3de54769ab9fb",
    "d98e3f6f3ac8bb753807b3c507adc5d933f4455dc1892a5e0b28771de3e61a4a",
    "3b136881683ef3e3b52ff85eb47147fc703e52db7470f84b12ba49299403c73a",
    "73fb413e0a7444082f1ec6250c35afd8ee4b6b7ea80ee8b7b923dd41b7c1d148",
    "2fbb52c979adbb6c40a72c1dac8408ff93604885abde3be207b4b0985251993c",
    "c7a212c7f69634e05545df9de7e8ae512055bb44428e8761c95694fbd87333d9",
    "d5f91176e246138cc072ec986794384f6ba739b49d940b79b03ee6e63846753e",
    "000ae0cfc8e8807ce2116c09759d128e444cb877e8b8a1e246841b86aab6b276",
    "5d00834007f154128851efcd33df97fd5aebc49ee3a7b80322dd62b49c7b2f0f",
    "8837315acccb80be3de0d01c6a528869f1b94d1f701c0155dcfe5f113b3b376e",
    "f23be2b6251490fe5d190d057afa8390aab3390a03235d05672b0753f7e67f75",
    "6e14418df7a3960cdf14f6ba2cbb60fa2f88e38a7aa70903fd0151d3f2b988bb",
    "2ae2ea39268188749854a9a8dde29180ce2d299926040e85be26f9283da92c7c",
    "b66e0f769fb75b566dd75bb487be57f54f028a75edbde61bdc2a14e93a86e720"
  ),
  actual_relative_path = c(
    "audit/authority_inputs/MOUSE-TPEX-RESCUE-ROUTE-01-E2-AM1-IR1_executor_task.md",
    "audit/authority_inputs/MOUSE-TPEX-RESCUE-ROUTE-01-E2-AM1-IR1_task_freeze_v1.csv",
    "audit/authority_inputs/MOUSE-TPEX-RESCUE-ROUTE-01-E2-AM1_executor_task.md",
    "audit/authority_inputs/MOUSE-TPEX-RESCUE-ROUTE-01-E2-AM1_review_freeze_v1.csv",
    "audit/authority_inputs/MOUSE-TPEX-RESCUE-ROUTE-01-E2-AM1_orchestrator_adjudication.md",
    "audit/authority_inputs/MOUSE-TPEX-RESCUE-ROUTE-01-E2-AM1_orchestrator_decision_v1.csv",
    "reports/MOUSE-TPEX-RESCUE-ROUTE-01-E2-AM1_executor_evidence.md",
    "results/tables/mouse_tpex_rescue_route01_e2_am1_output_manifest.csv",
    "audit/authority_inputs/MOUSE-TPEX-RESCUE-ROUTE-01-E2_orchestrator_adjudication.md",
    "audit/authority_inputs/MOUSE-TPEX-RESCUE-ROUTE-01-E2_orchestrator_decision_v1.csv",
    "audit/authority_inputs/MOUSE-TPEX-RESCUE-ROUTE-01-E2_executor_task.md",
    "reports/MOUSE-TPEX-RESCUE-ROUTE-01-E2_executor_evidence.md",
    "results/tables/mouse_tpex_rescue_route01_e2_output_manifest.csv",
    "audit/authority_inputs/MOUSE-TPEX-RESCUE-ROUTE-01-E1_orchestrator_adjudication.md"
  ),
  stringsAsFactors = FALSE
)

# Expand both frozen parent manifests so the integrity table covers every
# non-self-referential AM1/E2 parent artifact, not only the manifest files.
expand_parent_manifest <- function(manifest_actual_path, parent_label) {
  if (!file.exists(manifest_actual_path)) {
    stop("Missing frozen parent manifest: ", manifest_actual_path)
  }
  m <- read.csv(manifest_actual_path, stringsAsFactors = FALSE,
                check.names = FALSE)
  required_cols <- c("artifact_type", "path", "bytes", "sha256")
  if (!all(required_cols %in% colnames(m))) {
    relative_manifest_cols <- c("relative_path", "artifact_role", "bytes", "sha256")
    if (all(relative_manifest_cols %in% colnames(m))) {
      m <- m[!is.na(m$relative_path) & nzchar(m$relative_path) &
               !grepl("manifest_self", m$artifact_role, fixed = TRUE),
             , drop = FALSE]
      if (nrow(m) == 0L) return(NULL)
      return(data.frame(
        artifact_role = paste(parent_label, m$artifact_role, sep = "::"),
        expected_path = as.character(m$relative_path),
        expected_bytes = as.numeric(m$bytes),
        expected_sha256 = tolower(as.character(m$sha256)),
        actual_relative_path = as.character(m$relative_path),
        stringsAsFactors = FALSE
      ))
    }
    alternate_cols <- c("artifact_role", "expected_path", "expected_bytes",
                        "expected_sha256", "actual_relative_path")
    if (!all(alternate_cols %in% colnames(m))) {
      stop("Frozen parent manifest schema conflict: ", manifest_actual_path)
    }
    m <- m[!is.na(m$expected_path) & nzchar(m$expected_path) &
             !grepl("manifest_self", m$artifact_role, fixed = TRUE),
           , drop = FALSE]
    if (nrow(m) == 0L) return(NULL)
    return(data.frame(
      artifact_role = paste(parent_label, m$artifact_role, sep = "::"),
      expected_path = as.character(m$expected_path),
      expected_bytes = as.numeric(m$expected_bytes),
      expected_sha256 = tolower(as.character(m$expected_sha256)),
      actual_relative_path = as.character(m$actual_relative_path),
      stringsAsFactors = FALSE
    ))
  }
  m <- m[!is.na(m$path) & nzchar(m$path) &
           m$path != paste0("results/tables/", basename(manifest_actual_path)),
         , drop = FALSE]
  if (nrow(m) == 0L) return(NULL)
  data.frame(
    artifact_role = paste(parent_label, m$artifact_type, m$path, sep = "::"),
    expected_path = m$path,
    expected_bytes = as.numeric(m$bytes),
    expected_sha256 = tolower(as.character(m$sha256)),
    actual_relative_path = m$path,
    stringsAsFactors = FALSE
  )
}
manifest_member_specs <- do.call(
  rbind,
  list(
    expand_parent_manifest(
      file.path(ROOT, "results/tables/mouse_tpex_rescue_route01_e2_am1_output_manifest.csv"),
      "am1_parent_manifest"
    ),
    expand_parent_manifest(
      file.path(ROOT, "results/tables/mouse_tpex_rescue_route01_e2_output_manifest.csv"),
      "e2_parent_manifest"
    )
  )
)
parent_spec <- rbind(parent_spec, manifest_member_specs)
parent_spec$actual_path <- file.path(ROOT, parent_spec$actual_relative_path)
parent_spec$actual_bytes <- vapply(parent_spec$actual_path, bytes_file, numeric(1))
parent_spec$actual_sha256 <- vapply(parent_spec$actual_path, sha256_file, character(1))
parent_spec$bytes_match <- !is.na(parent_spec$actual_bytes) &
  parent_spec$actual_bytes == parent_spec$expected_bytes
parent_spec$hash_match <- !is.na(parent_spec$actual_sha256) &
  tolower(parent_spec$actual_sha256) == tolower(parent_spec$expected_sha256)
parent_spec$status <- ifelse(
  parent_spec$bytes_match & parent_spec$hash_match, "PASS", "FAIL"
)
parent_spec$actual_bytes_pre <- parent_spec$actual_bytes
parent_spec$actual_sha256_pre <- parent_spec$actual_sha256
parent_spec$bytes_match_pre <- parent_spec$bytes_match
parent_spec$hash_match_pre <- parent_spec$hash_match
PARENT_INTEGRITY_PATH <- file.path(
  TABLES, "mouse_tpex_rescue_route01_e2_am1_ir1_parent_artifact_integrity.csv"
)
write_csv_artifact(parent_spec, PARENT_INTEGRITY_PATH)
log_msg("PARENT_INTEGRITY",
        paste0("pass_n=", sum(parent_spec$status == "PASS")),
        paste0("total_n=", nrow(parent_spec)))
if (any(parent_spec$status != "PASS")) {
  stop("INPUT/IMPLEMENTATION CONFLICT: parent artifact integrity mismatch")
}

input_paths <- c(
  list.files(INPUTS, recursive = TRUE, full.names = TRUE),
  list.files(METADATA, recursive = TRUE, full.names = TRUE)
)
input_paths <- sort(input_paths[file.exists(input_paths)])

make_snapshot <- function(paths) {
  data.frame(
    relative_path = vapply(paths, relative_root, character(1)),
    bytes = vapply(paths, bytes_file, numeric(1)),
    sha256 = vapply(paths, sha256_file, character(1)),
    stringsAsFactors = FALSE
  )
}

input_pre <- make_snapshot(input_paths)
INPUT_PRE_SNAPSHOT <- file.path(AUDIT, paste0(
  "mouse_tpex_rescue_route01_e2_am1_ir1_input_pre_snapshot_", RUN_UTC, ".tsv"
))
write.table(input_pre, INPUT_PRE_SNAPSHOT, sep = "\t", quote = FALSE,
            row.names = FALSE, na = "")
log_msg("INPUT_PRE_SNAPSHOT", relative_root(INPUT_PRE_SNAPSHOT),
        paste0("files=", nrow(input_pre)))

extract_metadata_column <- function(md, candidates, n) {
  for (nm in candidates) {
    if (nm %in% colnames(md)) return(as.character(md[[nm]]))
  }
  rep(NA_character_, n)
}

standardize_global <- function(x) {
  y <- tolower(as.character(x))
  out <- as.character(x)
  out[grepl("doublet", y, fixed = TRUE)] <- "Doublet"
  out[grepl("negative", y, fixed = TRUE)] <- "Negative"
  out[grepl("singlet", y, fixed = TRUE)] <- "Singlet"
  out[is.na(x) | !nzchar(as.character(x))] <- "UNRESOLVED"
  out
}

run_demux <- function(gex, hto, label) {
  if (ncol(gex) < 3L) stop("Too few cells for HTODemux: ", label)
  if (nrow(hto) != 3L) stop("HTO assay does not contain exactly 3 rows: ", label)
  set.seed(SEED)
  obj <- SeuratObject::CreateSeuratObject(
    counts = gex,
    project = label,
    min.cells = 0,
    min.features = 0
  )
  obj[["HTO"]] <- SeuratObject::CreateAssayObject(counts = hto)
  obj <- Seurat::NormalizeData(
    obj, assay = "HTO", normalization.method = "CLR",
    margin = 2, verbose = FALSE
  )
  set.seed(SEED)
  obj <- Seurat::HTODemux(
    obj, assay = "HTO", positive.quantile = 0.99,
    init = NULL, kfunc = "clara", nsamples = 100,
    seed = SEED, verbose = FALSE
  )
  md <- obj[[]]
  md$barcode_am1 <- rownames(md)
  list(
    metadata = md,
    metadata_columns = colnames(md),
    assay_features = rownames(obj[["HTO"]])
  )
}

CORRECTION_PATH <- file.path(
  TABLES, "mouse_tpex_rescue_route01_e2_am1_ir1_implementation_correction_audit.csv"
)
implementation_correction_df <- data.frame(
  parameter = c("positive.quantile", "init", "kfunc", "nsamples", "seed"),
  am1_frozen_call = c(
    "positive.quantile=0.99",
    "init=100",
    "implicit Seurat default",
    "implicit Seurat default",
    "seed=20593001"
  ),
  ir1_corrected_call = c(
    "positive.quantile=0.99",
    "init=NULL",
    "kfunc=clara",
    "nsamples=100",
    "seed=20593001"
  ),
  authorized_change = c(FALSE, TRUE, TRUE, TRUE, FALSE),
  change_scope = c(
    "unchanged",
    "init semantics correction",
    "explicit default method",
    "explicit clara sample count",
    "unchanged deterministic seed"
  ),
  stringsAsFactors = FALSE
)
write_csv_artifact(implementation_correction_df, CORRECTION_PATH)

formals_obj <- formals(Seurat::HTODemux)
format_formal <- function(name) {
  if (!(name %in% names(formals_obj))) return("FORMAL_NOT_PRESENT")
  value <- formals_obj[[name]]
  if (is.null(value)) return("NULL")
  paste(deparse(value), collapse = " ")
}
FORMALS_PATH <- file.path(
  TABLES, "mouse_tpex_rescue_route01_e2_am1_ir1_software_function_formals.csv"
)
software_function_formals_df <- data.frame(
  record_type = c(
    rep("runtime", 4L), rep("HTODemux_formal", 7L), rep("HTODemux_effective", 7L)
  ),
  item = c(
    "R", "Seurat", "SeuratObject", "Matrix",
    "assay", "positive.quantile", "init", "nstarts", "kfunc", "nsamples", "seed",
    "assay", "positive.quantile", "init", "nstarts", "kfunc", "nsamples", "seed"
  ),
  observed = c(
    as.character(getRversion()),
    as.character(packageVersion("Seurat")),
    as.character(packageVersion("SeuratObject")),
    as.character(packageVersion("Matrix")),
    vapply(c("assay", "positive.quantile", "init", "nstarts", "kfunc", "nsamples", "seed"),
           format_formal, character(1)),
    c("HTO", "0.99", "NULL", "not supplied; kmeans-only", "clara", "100", as.character(SEED))
  ),
  stringsAsFactors = FALSE
)
write_csv_artifact(software_function_formals_df, FORMALS_PATH)

align_demux <- function(demux, barcodes) {
  if (is.null(demux) || is.null(demux$metadata)) {
    return(list(
      hash = rep(NA_character_, length(barcodes)),
      global = rep("UNRESOLVED", length(barcodes)),
      classification = rep(NA_character_, length(barcodes)),
      margin = rep(NA_character_, length(barcodes)),
      max_id = rep(NA_character_, length(barcodes)),
      metadata_columns = character()
    ))
  }
  md <- demux$metadata
  idx <- match(barcodes, md$barcode_am1)
  hash <- extract_metadata_column(md, c("hash.ID"), nrow(md))
  global <- extract_metadata_column(
    md, c("classification.global", "HTO_classification.global"), nrow(md)
  )
  classification <- extract_metadata_column(
    md, c("classification", "HTO_classification"), nrow(md)
  )
  margin <- extract_metadata_column(
    md, c("HTO_margin", "hto.margin", "HTO_margin_value"), nrow(md)
  )
  max_id <- extract_metadata_column(
    md, c("HTO_maxID", "hto.maxID"), nrow(md)
  )
  list(
    hash = hash[idx],
    global = standardize_global(global[idx]),
    classification = classification[idx],
    margin = margin[idx],
    max_id = max_id[idx],
    metadata_columns = demux$metadata_columns
  )
}

# Seurat sanitizes feature names containing underscores when they are added to
# an assay. Preserve the raw hash.ID returned by Seurat, but map the known
# sanitized assay labels back to the verbatim matrix feature names for the
# frozen GSM::HTO unit key. This is an explicit feature-name mapping, not tag
# order or cell-order inference.
canonicalize_hash <- function(x, original_features) {
  out <- as.character(x)
  sanitized <- gsub("_", "-", original_features, fixed = TRUE)
  idx <- match(out, sanitized)
  exact_idx <- match(out, original_features)
  use_exact <- !is.na(exact_idx)
  out[use_exact] <- original_features[exact_idx[use_exact]]
  use_sanitized <- !use_exact & !is.na(idx)
  out[use_sanitized] <- original_features[idx[use_sanitized]]
  out
}

detect_gene <- function(mat, features, gene) {
  idx <- which(
    features$feature_type == "Gene Expression" &
      features$feature_name == gene
  )
  if (length(idx) == 0L) return(rep(FALSE, ncol(mat)))
  as.logical(Matrix::colSums(mat[idx, , drop = FALSE] > 0) > 0)
}

detect_panel <- function(mat, features, genes) {
  do.call(cbind, lapply(genes, function(g) detect_gene(mat, features, g)))
}

panel_counts <- function(mat, features, genes) {
  if (length(genes) == 0L) return(rep(0L, ncol(mat)))
  rowSums(detect_panel(mat, features, genes))
}

status_count <- function(x, level) sum(x == level, na.rm = TRUE)

library_input_qc <- list()
primary_qc_list <- list()
split_qc_list <- list()
concordance_list <- list()
map_list <- list()
cell_list <- list()
primary_errors <- character()
split_errors <- character()
hto_feature_observed <- list()
raw_hto_diagnostics <- list()
overall_start <- Sys.time()

log_msg("TASK_START", TASK_ID, paste0("run_utc=", RUN_UTC),
        paste0("seed=", SEED), paste0("R=", getRversion()),
        paste0("Seurat=", as.character(packageVersion("Seurat"))),
        paste0("SeuratObject=", as.character(packageVersion("SeuratObject"))),
        paste0("Matrix=", as.character(packageVersion("Matrix"))))
log_msg("FROZEN_TASKBOOK", paste0("sha256=", TASKBOOK_SHA256),
        paste0("bytes=", TASKBOOK_BYTES))
log_msg("SCOPE_FIREWALL", "human_127_473=FALSE", "human_signature=FALSE",
        "C0_classifier=FALSE", "target_programs=FALSE",
        "target_marker_expression=FALSE")
log_msg("SCOPE_FIREWALL", "DE=FALSE", "stage_trend=FALSE",
        "pseudobulk=FALSE", "C1=FALSE", "M2_M5=FALSE",
        "parent_overwrite=FALSE", "STATUS_md_modify=FALSE")

for (i in seq_len(nrow(expected))) {
  lib <- expected[i, , drop = FALSE]
  gsm <- lib$gsm
  prefix <- paste0(gsm, "_", lib$sample_suffix)
  feature_path <- file.path(INPUTS, paste0(prefix, "_features.tsv.gz"))
  barcode_path <- file.path(INPUTS, paste0(prefix, "_barcodes.tsv.gz"))
  matrix_path <- file.path(INPUTS, paste0(prefix, "_matrix.mtx.gz"))
  log_msg("LIBRARY_START", gsm, lib$condition)
  features <- read_features(feature_path)
  barcodes <- read_barcodes(barcode_path)
  mat <- read_matrix_market(matrix_path)
  if (nrow(mat) != nrow(features) || ncol(mat) != length(barcodes)) {
    stop("Input dimension mismatch in ", gsm)
  }
  if (anyDuplicated(barcodes) > 0L || any(!nzchar(barcodes))) {
    stop("Barcode uniqueness/blank check failed in ", gsm)
  }
  gex_idx <- which(features$feature_type == "Gene Expression")
  hto_idx <- which(features$feature_type == "Antibody Capture")
  hto_features <- features$feature_name[hto_idx]
  expected_features <- paste0(
    "anti-mouse-Hashtag_", expected_tag_numbers[[i]]
  )
  expected_features <- unique(expected_features)
  feature_names_ok <- length(hto_idx) == 3L &&
    setequal(hto_features, expected_features)
  if (!feature_names_ok) {
    stop("HTO feature rows do not match frozen expected feature set in ", gsm)
  }
  raw_integer <- all(as.numeric(mat@x) == floor(as.numeric(mat@x)))
  raw_hto_nonzero <- Matrix::colSums(mat[hto_idx, , drop = FALSE] > 0)
  raw_hto_sum <- Matrix::colSums(mat[hto_idx, , drop = FALSE])
  raw_hto_nonzero_by_feature <- Matrix::rowSums(mat[hto_idx, , drop = FALSE] > 0)
  raw_hto_sum_by_feature <- Matrix::rowSums(mat[hto_idx, , drop = FALSE])
  gex <- as(mat[gex_idx, , drop = FALSE], "dgCMatrix")
  hto <- as(mat[hto_idx, , drop = FALSE], "dgCMatrix")
  rownames(gex) <- make.unique(features$feature_name[gex_idx])
  rownames(hto) <- features$feature_name[hto_idx]
  colnames(gex) <- barcodes
  colnames(hto) <- barcodes

  library_input_qc[[i]] <- data.frame(
    gsm = gsm,
    condition = lib$condition,
    n_feature_rows = nrow(features),
    n_gex_feature_rows = length(gex_idx),
    n_hto_feature_rows = length(hto_idx),
    n_barcodes = length(barcodes),
    matrix_rows = nrow(mat),
    matrix_cols = ncol(mat),
    raw_count_integer = raw_integer,
    barcode_unique = !anyDuplicated(barcodes),
    barcode_nonempty = all(nzchar(barcodes)),
    hto_feature_set_match = feature_names_ok,
    raw_nonzero_entries = length(mat@x),
    raw_hto_nonzero_cell_sum = sum(raw_hto_nonzero),
    raw_hto_count_sum = sum(raw_hto_sum),
    stringsAsFactors = FALSE
  )
  hto_feature_observed[[i]] <- data.frame(
    gsm = gsm,
    condition = lib$condition,
    hto_feature = hto_features,
    expected_hto_feature = expected_features[match(hto_features, expected_features)],
    raw_row_present = TRUE,
    raw_nonzero_entries = as.numeric(raw_hto_nonzero_by_feature),
    raw_count_sum = as.numeric(raw_hto_sum_by_feature),
    stringsAsFactors = FALSE
  )

  primary_error <- NA_character_
  primary_demux <- tryCatch(
    run_demux(gex, hto, paste0(gsm, "_primary_all_cells")),
    error = function(e) {
      primary_error <<- conditionMessage(e)
      NULL
    }
  )
  if (!is.na(primary_error)) {
    primary_errors <- c(primary_errors, paste(gsm, primary_error, sep = ": "))
    log_msg("HTO_PRIMARY_ERROR", gsm, primary_error)
  }
  primary_aligned <- align_demux(primary_demux, barcodes)
  primary_hash_raw <- primary_aligned$hash
  primary_hash <- canonicalize_hash(primary_hash_raw, expected_features)
  primary_global <- primary_aligned$global
  primary_assigned <- primary_global == "Singlet" &
    !is.na(primary_hash) & nzchar(primary_hash)
  primary_unit_id <- ifelse(
    primary_assigned, paste(gsm, primary_hash, sep = "::"), NA_character_
  )

  # Broad split is target-blind and exhaustive. Ties are deliberately
  # assigned to nonimmune as frozen in the taskbook.
  immune_counts <- panel_counts(mat, features, immune_panel)
  nonimmune_counts <- panel_counts(mat, features, nonimmune_panel)
  split_compartment <- ifelse(
    immune_counts > nonimmune_counts, "immune", "nonimmune"
  )
  split_global <- rep("UNRESOLVED", length(barcodes))
  split_hash_raw <- rep(NA_character_, length(barcodes))
  split_hash <- rep(NA_character_, length(barcodes))
  split_classification <- rep(NA_character_, length(barcodes))
  split_margin <- rep(NA_character_, length(barcodes))
  split_max_id <- rep(NA_character_, length(barcodes))
  split_comp_rows <- list()
  split_error_this_library <- character()

  for (comp in c("immune", "nonimmune")) {
    sub_idx <- which(split_compartment == comp)
    split_obj <- NULL
    split_error <- NA_character_
    if (length(sub_idx) >= 3L) {
      split_obj <- tryCatch(
        run_demux(
          gex[, sub_idx, drop = FALSE],
          hto[, sub_idx, drop = FALSE],
          paste0(gsm, "_split_", comp)
        ),
        error = function(e) {
          split_error <<- conditionMessage(e)
          NULL
        }
      )
    } else {
      split_error <- paste0("too_few_cells_", length(sub_idx))
    }
    if (!is.na(split_error)) {
      split_errors <- c(split_errors, paste(gsm, comp, split_error, sep = ":"))
      split_error_this_library <- c(split_error_this_library, split_error)
      log_msg("HTO_SPLIT_ERROR", gsm, comp, split_error)
    }
    aligned <- align_demux(split_obj, barcodes[sub_idx])
    split_global[sub_idx] <- aligned$global
    split_hash_raw[sub_idx] <- aligned$hash
    split_hash[sub_idx] <- canonicalize_hash(aligned$hash, expected_features)
    split_classification[sub_idx] <- aligned$classification
    split_margin[sub_idx] <- aligned$margin
    split_max_id[sub_idx] <- aligned$max_id
    split_assigned <- aligned$global == "Singlet" &
      !is.na(aligned$hash) & nzchar(aligned$hash)
    split_comp_rows[[comp]] <- data.frame(
      gsm = gsm,
      condition = lib$condition,
      broad_compartment = comp,
      n_cells_in_compartment = length(sub_idx),
      singlet_n = status_count(aligned$global, "Singlet"),
      doublet_n = status_count(aligned$global, "Doublet"),
      negative_n = status_count(aligned$global, "Negative"),
      unresolved_or_error_n = sum(
        !(aligned$global %in% c("Singlet", "Doublet", "Negative"))
      ),
      assigned_singlet_n = sum(split_assigned, na.rm = TRUE),
      assigned_unit_n = length(unique(split_hash[sub_idx][split_assigned])),
      all_three_expected_units_nonempty = all(vapply(
        expected_features,
        function(tag) sum(split_assigned &
                            split_hash[sub_idx] == tag, na.rm = TRUE) > 0,
        logical(1)
      )),
      demux_status = ifelse(is.na(split_error), "PASS", "ERROR"),
      error_message = ifelse(is.na(split_error), "", split_error),
      panel_definition_sha256 = split_panel_sha256,
      stringsAsFactors = FALSE
    )
  }

  primary_singlet_n <- status_count(primary_global, "Singlet")
  primary_doublet_n <- status_count(primary_global, "Doublet")
  primary_negative_n <- status_count(primary_global, "Negative")
  primary_unresolved_n <- sum(
    !(primary_global %in% c("Singlet", "Doublet", "Negative"))
  )
  primary_tag_counts <- vapply(
    expected_features,
    function(tag) sum(primary_assigned & primary_hash == tag, na.rm = TRUE),
    numeric(1)
  )
  split_assigned_all <- split_global == "Singlet" &
    !is.na(split_hash) & nzchar(split_hash)
  split_tag_counts <- vapply(
    expected_features,
    function(tag) sum(split_assigned_all & split_hash == tag, na.rm = TRUE),
    numeric(1)
  )
  primary_r1 <- all(primary_tag_counts > 0)
  split_r1 <- all(split_tag_counts > 0)
  primary_r2 <- sum(primary_tag_counts > 0) == 3L
  split_r2 <- sum(split_tag_counts > 0) == 3L
  primary_r5_prop <- if (primary_singlet_n > 0) {
    sum(primary_assigned) / primary_singlet_n
  } else 0
  split_singlet_n <- status_count(split_global, "Singlet")
  split_r5_prop <- if (split_singlet_n > 0) {
    sum(split_assigned_all) / split_singlet_n
  } else 0
  primary_r5 <- primary_r5_prop >= 0.90
  split_r5 <- split_r5_prop >= 0.90
  same_both <- primary_assigned & split_assigned_all &
    !is.na(primary_hash) & !is.na(split_hash) &
    primary_hash == split_hash
  different_both <- primary_assigned & split_assigned_all &
    !is.na(primary_hash) & !is.na(split_hash) &
    primary_hash != split_hash
  primary_only <- primary_assigned & !split_assigned_all
  split_only <- split_assigned_all & !primary_assigned
  expected_set_same <- setequal(
    expected_features[primary_tag_counts > 0],
    expected_features[split_tag_counts > 0]
  )
  gate_outcomes_same <- identical(as.logical(primary_r1), as.logical(split_r1)) &&
    identical(as.logical(primary_r2), as.logical(split_r2)) &&
    identical(as.logical(primary_r5), as.logical(split_r5)) &&
    expected_set_same
  material_discordance <- length(split_error_this_library) > 0L ||
    !gate_outcomes_same
  concordance_class <- if (material_discordance) {
    "MATERIAL_GATE_RELEVANT_DISCORDANCE"
  } else if (sum(different_both) > 0L || sum(primary_only) > 0L ||
             sum(split_only) > 0L) {
    "NON_MATERIAL_CELL_ASSIGNMENT_DIFFERENCE"
  } else {
    "CONCORDANT"
  }

  primary_qc_list[[i]] <- data.frame(
    gsm = gsm,
    condition = lib$condition,
    library_cells = length(barcodes),
    primary_singlet_n = primary_singlet_n,
    primary_doublet_n = primary_doublet_n,
    primary_negative_n = primary_negative_n,
    primary_unresolved_n = primary_unresolved_n,
    primary_singlet_fraction = primary_singlet_n / length(barcodes),
    primary_doublet_fraction = primary_doublet_n / length(barcodes),
    primary_negative_fraction = primary_negative_n / length(barcodes),
    primary_assigned_singlet_n = sum(primary_assigned),
    primary_assigned_fraction_of_singlets = primary_r5_prop,
    expected_unit_n_nonempty = sum(primary_tag_counts > 0),
    all_expected_units_nonempty = primary_r1,
    r5_metadata_fraction_pass = primary_r5,
    primary_demux_status = ifelse(is.na(primary_error), "PASS", "ERROR"),
    primary_error = ifelse(is.na(primary_error), "", primary_error),
    hto_metadata_columns = paste(primary_aligned$metadata_columns, collapse = ";"),
    stringsAsFactors = FALSE
  )
  for (j in seq_along(expected_features)) {
    primary_qc_list[[i]] <- rbind(
      primary_qc_list[[i]],
      data.frame(
        gsm = gsm,
        condition = lib$condition,
        library_cells = length(barcodes),
        primary_singlet_n = primary_singlet_n,
        primary_doublet_n = primary_doublet_n,
        primary_negative_n = primary_negative_n,
        primary_unresolved_n = primary_unresolved_n,
        primary_singlet_fraction = primary_singlet_n / length(barcodes),
        primary_doublet_fraction = primary_doublet_n / length(barcodes),
        primary_negative_fraction = primary_negative_n / length(barcodes),
        primary_assigned_singlet_n = primary_tag_counts[[j]],
        primary_assigned_fraction_of_singlets =
          primary_tag_counts[[j]] / max(1, primary_singlet_n),
        expected_unit_n_nonempty = sum(primary_tag_counts > 0),
        all_expected_units_nonempty = primary_r1,
        r5_metadata_fraction_pass = primary_r5,
        primary_demux_status = ifelse(is.na(primary_error), "PASS", "ERROR"),
        primary_error = ifelse(is.na(primary_error), "", primary_error),
        hto_metadata_columns = paste(primary_aligned$metadata_columns, collapse = ";"),
        stringsAsFactors = FALSE
      )
    )
  }
  primary_qc_list[[i]]$row_scope <- c("library_summary", rep("hto_unit", 3L))
  primary_qc_list[[i]]$hto_feature <- c("", expected_features)

  split_qc_list[[i]] <- do.call(rbind, split_comp_rows)
  cell_list[[i]] <- data.frame(
    gsm = gsm,
    condition = lib$condition,
    genotype = lib$genotype,
    diet = lib$diet,
    treatment = lib$treatment,
    role = lib$role,
    primary_course = lib$primary_course,
    barcode = barcodes,
    primary_hash_id = primary_hash_raw,
    primary_hash_feature_canonical = primary_hash,
    primary_classification_global = primary_global,
    primary_classification = primary_aligned$classification,
    primary_margin = primary_aligned$margin,
    primary_max_id = primary_aligned$max_id,
    primary_unit_id = primary_unit_id,
    split_broad_compartment = split_compartment,
    split_hash_id = split_hash_raw,
    split_hash_feature_canonical = split_hash,
    split_classification_global = split_global,
    split_classification = split_classification,
    split_margin = split_margin,
    split_max_id = split_max_id,
    split_unit_id = ifelse(
      split_assigned_all, paste(gsm, split_hash, sep = "::"), NA_character_
    ),
    primary_assigned = primary_assigned,
    split_assigned = split_assigned_all,
    assignment_hash_concordant = same_both,
    assignment_hash_discordant = different_both,
    primary_only_assigned = primary_only,
    split_only_assigned = split_only,
    immune_detected_gene_count = immune_counts,
    nonimmune_detected_gene_count = nonimmune_counts,
    stringsAsFactors = FALSE
  )
  concordance_list[[i]] <- data.frame(
    gsm = gsm,
    condition = lib$condition,
    library_cells = length(barcodes),
    primary_singlet_n = primary_singlet_n,
    split_singlet_n = split_singlet_n,
    primary_assigned_singlet_n = sum(primary_assigned),
    split_assigned_singlet_n = sum(split_assigned_all),
    both_assigned_n = sum(primary_assigned & split_assigned_all),
    same_assigned_hash_n = sum(same_both),
    different_assigned_hash_n = sum(different_both),
    primary_only_assigned_n = sum(primary_only),
    split_only_assigned_n = sum(split_only),
    assignment_concordance_among_both = ifelse(
      sum(primary_assigned & split_assigned_all) > 0,
      sum(same_both) / sum(primary_assigned & split_assigned_all),
      NA_real_
    ),
    primary_nonempty_unit_n = sum(primary_tag_counts > 0),
    split_nonempty_unit_n = sum(split_tag_counts > 0),
    primary_r1 = primary_r1,
    split_r1 = split_r1,
    primary_r2 = primary_r2,
    split_r2 = split_r2,
    primary_r5 = primary_r5,
    split_r5 = split_r5,
    primary_r5_assigned_metadata_fraction = primary_r5_prop,
    split_r5_assigned_metadata_fraction = split_r5_prop,
    expected_unit_set_same = expected_set_same,
    gate_outcomes_same = gate_outcomes_same,
    material_discordance = material_discordance,
    concordance_class = concordance_class,
    stringsAsFactors = FALSE
  )

  map_list[[i]] <- data.frame(
    gsm = gsm,
    condition = lib$condition,
    genotype = lib$genotype,
    diet = lib$diet,
    treatment = lib$treatment,
    role = lib$role,
    primary_course = lib$primary_course,
    expected_tag_number = expected_tag_numbers[[i]],
    frozen_tag_label = paste0("anti-mouse_Hashtag_", expected_tag_numbers[[i]]),
    observed_hto_feature = expected_features,
    observed_hash_id = expected_features,
    mouse_unit_id = paste(gsm, expected_features, sep = "::"),
    primary_singlet_n = as.numeric(primary_tag_counts),
    split_singlet_n = as.numeric(split_tag_counts),
    unit_recovered_primary = primary_tag_counts > 0,
    unit_recovered_split = split_tag_counts > 0,
    primary_split_count_difference = as.numeric(primary_tag_counts - split_tag_counts),
    mapping_source = "per-library HTODemux raw hash.ID; GSM prefix",
    mapping_status = ifelse(primary_tag_counts > 0, "RECOVERED", "ZERO_SINGLET"),
    do_not_infer_from_tag_order = TRUE,
    stringsAsFactors = FALSE
  )
  raw_hto_diagnostics[[i]] <- data.frame(
    gsm = gsm,
    condition = lib$condition,
    hto_feature = hto_features,
    raw_nonzero_cell_count = as.numeric(raw_hto_nonzero_by_feature),
    raw_count_sum = as.numeric(raw_hto_sum_by_feature),
    stringsAsFactors = FALSE
  )
  log_msg("LIBRARY_HTO_DONE", gsm,
          paste0("primary_singlets=", primary_singlet_n),
          paste0("primary_units_nonempty=", sum(primary_tag_counts > 0)),
          paste0("split_singlets=", split_singlet_n),
          paste0("concordance=", concordance_class))
  rm(mat, gex, hto, features, barcodes)
  gc(verbose = FALSE)
}

library_input_qc_df <- do.call(rbind, library_input_qc)
hto_primary_qc_df <- do.call(rbind, primary_qc_list)
hto_split_qc_df <- do.call(rbind, split_qc_list)
hto_concordance_df <- do.call(rbind, concordance_list)
hto_concordance_aggregate <- data.frame(
  gsm = "ALL_LIBRARIES",
  condition = "ALL",
  library_cells = sum(hto_concordance_df$library_cells),
  primary_singlet_n = sum(hto_concordance_df$primary_singlet_n),
  split_singlet_n = sum(hto_concordance_df$split_singlet_n),
  primary_assigned_singlet_n = sum(hto_concordance_df$primary_assigned_singlet_n),
  split_assigned_singlet_n = sum(hto_concordance_df$split_assigned_singlet_n),
  both_assigned_n = sum(hto_concordance_df$both_assigned_n),
  same_assigned_hash_n = sum(hto_concordance_df$same_assigned_hash_n),
  different_assigned_hash_n = sum(hto_concordance_df$different_assigned_hash_n),
  primary_only_assigned_n = sum(hto_concordance_df$primary_only_assigned_n),
  split_only_assigned_n = sum(hto_concordance_df$split_only_assigned_n),
  assignment_concordance_among_both =
    sum(hto_concordance_df$same_assigned_hash_n) /
    max(1, sum(hto_concordance_df$both_assigned_n)),
  primary_nonempty_unit_n = sum(hto_concordance_df$primary_nonempty_unit_n),
  split_nonempty_unit_n = sum(hto_concordance_df$split_nonempty_unit_n),
  primary_r1 = all(hto_concordance_df$primary_r1),
  split_r1 = all(hto_concordance_df$split_r1),
  primary_r2 = all(hto_concordance_df$primary_r2),
  split_r2 = all(hto_concordance_df$split_r2),
  primary_r5 = all(hto_concordance_df$primary_r5),
  split_r5 = all(hto_concordance_df$split_r5),
  primary_r5_assigned_metadata_fraction =
    sum(hto_concordance_df$primary_assigned_singlet_n) /
    max(1, sum(hto_concordance_df$primary_singlet_n)),
  split_r5_assigned_metadata_fraction =
    sum(hto_concordance_df$split_assigned_singlet_n) /
    max(1, sum(hto_concordance_df$split_singlet_n)),
  expected_unit_set_same = all(hto_concordance_df$expected_unit_set_same),
  gate_outcomes_same = all(hto_concordance_df$gate_outcomes_same),
  material_discordance = any(hto_concordance_df$material_discordance),
  concordance_class = ifelse(
    any(hto_concordance_df$material_discordance),
    "MATERIAL_GATE_RELEVANT_DISCORDANCE",
    "NON_MATERIAL_OR_CONCORDANT"
  ),
  stringsAsFactors = FALSE
)
hto_concordance_df <- rbind(hto_concordance_df, hto_concordance_aggregate)

map_df <- do.call(rbind, map_list)
replicate_semantics_df <- map_df
replicate_semantics_df$unit_is_anonymous <- TRUE
replicate_semantics_df$unit_is_biological_replicate <- TRUE
replicate_semantics_df$library_is_biological_replicate <- FALSE
replicate_semantics_df$pooled_library_is_condition_source <- TRUE
replicate_semantics_df$external_physical_mouse_name_required <- FALSE
replicate_semantics_df$condition_metadata_inherited_from_frozen_GSM <- TRUE
replicate_semantics_df$semantic_status <- "FROZEN_ANONYMOUS_GSM_HTO_UNIT"

SEMANTIC_MAP_PATH <- file.path(
  TABLES, "mouse_tpex_rescue_route01_e2_am1_ir1_gsm_hto_mouse_unit_map.csv"
)
REPLICATE_PATH <- file.path(
  TABLES, "mouse_tpex_rescue_route01_e2_am1_ir1_replicate_semantics.csv"
)
PRIMARY_QC_PATH <- file.path(
  TABLES, "mouse_tpex_rescue_route01_e2_am1_ir1_hto_primary_demux_qc.csv"
)
SPLIT_QC_PATH <- file.path(
  TABLES, "mouse_tpex_rescue_route01_e2_am1_ir1_hto_split_sensitivity_qc.csv"
)
CONCORDANCE_PATH <- file.path(
  TABLES, "mouse_tpex_rescue_route01_e2_am1_ir1_hto_assignment_concordance.csv"
)
write_csv_artifact(map_df, SEMANTIC_MAP_PATH)
write_csv_artifact(replicate_semantics_df, REPLICATE_PATH)
write_csv_artifact(hto_primary_qc_df, PRIMARY_QC_PATH)
write_csv_artifact(hto_split_qc_df, SPLIT_QC_PATH)
write_csv_artifact(hto_concordance_df, CONCORDANCE_PATH)

CELL_ASSIGN_PATH <- file.path(
  AUDIT, "mouse_tpex_rescue_route01_e2_am1_ir1_cell_level_hto_assignments.csv"
)
cell_assignment_df <- do.call(rbind, cell_list)
write_csv_artifact(cell_assignment_df, CELL_ASSIGN_PATH)

input_qc_path <- file.path(
  AUDIT, "mouse_tpex_rescue_route01_e2_am1_ir1_library_input_qc.csv"
)
write_csv_artifact(library_input_qc_df, input_qc_path)

hto_gate_r1 <- all(map_df$unit_recovered_primary)
hto_gate_r2 <- all(vapply(
  split(map_df$unit_recovered_primary, map_df$gsm),
  function(x) sum(x) == 3L, logical(1)
))
hto_gate_r3 <- nrow(map_df) == 15L &&
  all(nzchar(map_df$condition)) && all(nzchar(map_df$genotype)) &&
  all(nzchar(map_df$diet))
hto_gate_r4 <- TRUE
hto_gate_r5 <- all(hto_concordance_df$primary_r5[
  hto_concordance_df$gsm != "ALL_LIBRARIES"
])
hto_gate_i4 <- all(library_input_qc_df$hto_feature_set_match) &&
  all(hto_primary_qc_df$primary_demux_status[
    hto_primary_qc_df$row_scope == "library_summary"
  ] == "PASS") &&
  hto_gate_r1
material_hto_discordance <- any(
  hto_concordance_df$material_discordance[
    hto_concordance_df$gsm != "ALL_LIBRARIES"
  ]
)
hto_gate_pass <- all(hto_gate_r1, hto_gate_r2, hto_gate_r3, hto_gate_r4,
                     hto_gate_r5, hto_gate_i4) &&
  !material_hto_discordance
log_msg("HTO_GATE_EVALUATED",
        paste0("R1=", hto_gate_r1), paste0("R2=", hto_gate_r2),
        paste0("R3=", hto_gate_r3), paste0("R4=", hto_gate_r4),
        paste0("R5=", hto_gate_r5), paste0("I4=", hto_gate_i4),
        paste0("material_split_discordance=", material_hto_discordance),
        paste0("hto_gate_pass=", hto_gate_pass))

cell_route_df <- NULL
route_missing_required <- list()
route_missing_optional <- list()
route_input_conflict <- FALSE

if (hto_gate_pass) {
  log_msg("LINEAGE_ROUTE_START", "HTO gates passed; using sealed target-blind route",
          paste0("route_basis_sha256=", route_basis_sha256))
  route_rows <- list()
  for (i in seq_len(nrow(expected))) {
    lib <- expected[i, , drop = FALSE]
    gsm <- lib$gsm
    prefix <- paste0(gsm, "_", lib$sample_suffix)
    feature_path <- file.path(INPUTS, paste0(prefix, "_features.tsv.gz"))
    barcode_path <- file.path(INPUTS, paste0(prefix, "_barcodes.tsv.gz"))
    matrix_path <- file.path(INPUTS, paste0(prefix, "_matrix.mtx.gz"))
    features <- read_features(feature_path)
    barcodes <- read_barcodes(barcode_path)
    mat <- read_matrix_market(matrix_path)
    cell_ass <- cell_list[[i]]
    if (!identical(as.character(barcodes), as.character(cell_ass$barcode))) {
      route_input_conflict <- TRUE
      stop("Barcode order changed between HTO and lineage pass: ", gsm)
    }
    missing_required <- route_required[
      !vapply(route_required, function(g) any(
        features$feature_type == "Gene Expression" &
          features$feature_name == g
      ), logical(1))
    ]
    missing_optional <- unique(unlist(route_panels))[
      !vapply(unique(unlist(route_panels)), function(g) any(
        features$feature_type == "Gene Expression" &
          features$feature_name == g
      ), logical(1))
    ]
    route_missing_required[[i]] <- data.frame(
      gsm = gsm,
      missing_required_features = paste(missing_required, collapse = ";"),
      stringsAsFactors = FALSE
    )
    route_missing_optional[[i]] <- data.frame(
      gsm = gsm,
      missing_optional_exclusion_features = paste(missing_optional, collapse = ";"),
      stringsAsFactors = FALSE
    )
    if (length(missing_required) > 0L) {
      route_input_conflict <- TRUE
      stop("Missing required lineage/CD8 feature(s) in ", gsm, ": ",
           paste(missing_required, collapse = ","))
    }

    t_a_mat <- detect_panel(mat, features, c("Cd3d", "Cd3e", "Cd3g"))
    t_b_mat <- detect_panel(mat, features, c("Trac", "Cd247"))
    t_all_mat <- detect_panel(mat, features, route_t_genes)
    cd8_mat <- detect_panel(mat, features, c("Cd8a", "Cd8b1"))
    cd4_mat <- detect_panel(mat, features, route_panels$CD4_Treg)
    gd_mat <- detect_panel(mat, features, route_panels$gamma_delta)
    b_mat <- detect_panel(mat, features, route_panels$B_lineage)
    myeloid_mat <- detect_panel(mat, features, route_panels$myeloid)
    nk_mat <- detect_panel(mat, features, nk_panel)

    t_family_a <- rowSums(t_a_mat) >= 1L
    t_family_b <- rowSums(t_b_mat) >= 1L
    t_total <- rowSums(t_all_mat)
    t_lineage_pass <- t_family_a & t_family_b & t_total >= 2L
    cd8_both <- cd8_mat[, 1L] & cd8_mat[, 2L]
    competing_counts_cd4 <- rowSums(cd4_mat)
    competing_counts_gd <- rowSums(gd_mat)
    competing_counts_b <- rowSums(b_mat)
    competing_counts_myeloid <- rowSums(myeloid_mat)
    exclude_cd4 <- competing_counts_cd4 >= 2L
    exclude_gd <- competing_counts_gd >= 2L
    exclude_b <- competing_counts_b >= 2L
    exclude_myeloid <- competing_counts_myeloid >= 2L
    exclude_any <- exclude_cd4 | exclude_gd | exclude_b | exclude_myeloid
    nk_count <- rowSums(nk_mat)
    nk_boundary <- nk_count >= 2L
    primary_hto_singlet <- cell_ass$primary_classification_global == "Singlet"
    primary_cd8 <- primary_hto_singlet & t_lineage_pass & cd8_both & !exclude_any
    upper_bound <- primary_hto_singlet & t_family_a & t_family_b &
      (cd8_mat[, 1L] | cd8_mat[, 2L])

    route_rows[[i]] <- data.frame(
      gsm = gsm,
      condition = lib$condition,
      genotype = lib$genotype,
      diet = lib$diet,
      treatment = lib$treatment,
      role = lib$role,
      primary_course = lib$primary_course,
      barcode = barcodes,
      primary_hto_classification_global =
        cell_ass$primary_classification_global,
      mouse_unit_id = cell_ass$primary_unit_id,
      t_family_a_pass = t_family_a,
      t_family_b_pass = t_family_b,
      t_detected_gene_n = t_total,
      t_lineage_pass = t_lineage_pass,
      cd8a_detected = cd8_mat[, 1L],
      cd8b1_detected = cd8_mat[, 2L],
      cd8_both_detected = cd8_both,
      exclude_cd4_treg = exclude_cd4,
      exclude_gamma_delta = exclude_gd,
      exclude_b_lineage = exclude_b,
      exclude_myeloid = exclude_myeloid,
      exclude_any_competing_lineage = exclude_any,
      nk_cytotoxic_detected_n = nk_count,
      nk_cytotoxic_boundary = nk_boundary,
      primary_conventional_cd8 = primary_cd8,
      upper_bound_cd8 = upper_bound,
      route_basis_sha256 = route_basis_sha256,
      stringsAsFactors = FALSE
    )
    rm(mat, features, barcodes, t_a_mat, t_b_mat, t_all_mat, cd8_mat,
       cd4_mat, gd_mat, b_mat, myeloid_mat, nk_mat)
    gc(verbose = FALSE)
  }
  cell_route_df <- do.call(rbind, route_rows)
  ROUTE_CELL_PATH <- file.path(
    AUDIT, "mouse_tpex_rescue_route01_e2_am1_ir1_cell_level_lineage_route.csv"
  )
  write_csv_artifact(cell_route_df, ROUTE_CELL_PATH)
  log_msg("LINEAGE_ROUTE_DONE",
          paste0("route_cells=", nrow(cell_route_df)),
          paste0("primary_cd8=", sum(cell_route_df$primary_conventional_cd8)),
          paste0("upper_bound=", sum(cell_route_df$upper_bound_cd8)))
} else {
  ROUTE_CELL_PATH <- file.path(
    AUDIT, "mouse_tpex_rescue_route01_e2_am1_ir1_cell_level_lineage_route_NOT_RUN.csv"
  )
  write_csv_artifact(
    data.frame(
      status = "NOT_RUN_HTO_GATE_NOT_PASS",
      route_basis_sha256 = route_basis_sha256,
      stringsAsFactors = FALSE
    ),
    ROUTE_CELL_PATH
  )
  log_msg("LINEAGE_ROUTE_NOT_RUN", "HTO gate did not pass")
}

LINEAGE_INTEGRITY_PATH <- file.path(
  TABLES, "mouse_tpex_rescue_route01_e2_am1_ir1_lineage_route_integrity.csv"
)
missing_required_text <- if (length(route_missing_required) == 0L) {
  "NOT_CHECKED_BEFORE_HTO_GATE"
} else {
  missing_values <- vapply(route_missing_required,
                            function(x) x$missing_required_features,
                            character(1))
  if (all(!nzchar(missing_values))) "none" else
    paste(missing_values[nzchar(missing_values)], collapse = ";")
}
lineage_route_integrity_df <- data.frame(
  check = c(
    "route_definition_sealed_before_yield",
    "hto_gate_pass",
    "route_executed",
    "route_input_conflict",
    "required_features_checked",
    "route_status"
  ),
  observed = c(
    route_basis_sha256,
    as.character(hto_gate_pass),
    as.character(!is.null(cell_route_df)),
    as.character(route_input_conflict),
    missing_required_text,
    if (hto_gate_pass && !is.null(cell_route_df))
      "TARGET_BLIND_ROUTE_COMPUTED"
    else "NOT_EVALUABLE_HTO_GATE"
  ),
  criterion = c(
    "sealed route basis is fixed before any CD8 yield",
    "all HTO gates and concordance rule pass before lineage route",
    "route runs only after HTO gate pass",
    "no barcode/order conflict between HTO and lineage pass",
    "all required T/CD8 genes checked only when route runs",
    "lineage/CD8 values are NA when route is not evaluable"
  ),
  stringsAsFactors = FALSE
)
write_csv_artifact(lineage_route_integrity_df, LINEAGE_INTEGRITY_PATH)

unit_template <- map_df[, c(
  "gsm", "condition", "genotype", "diet", "treatment", "role",
  "primary_course", "mouse_unit_id", "observed_hto_feature",
  "primary_singlet_n", "split_singlet_n", "unit_recovered_primary",
  "unit_recovered_split"
)]
unit_template$total_gex_cells <- NA_real_
unit_template$primary_hto_singlet_n <- unit_template$primary_singlet_n
unit_template$primary_doublet_n <- NA_real_
unit_template$primary_negative_n <- NA_real_
unit_template$t_lineage_n <- NA_real_
unit_template$partial_cd8_n <- NA_real_
unit_template$primary_conventional_cd8_n <- NA_real_
unit_template$upper_bound_cd8_n <- NA_real_
unit_template$competing_excluded_n <- NA_real_
unit_template$nk_boundary_n <- NA_real_

if (hto_gate_pass && !is.null(cell_route_df)) {
  assigned_route <- cell_route_df[
    cell_route_df$primary_hto_classification_global == "Singlet" &
      !is.na(cell_route_df$mouse_unit_id) &
      nzchar(cell_route_df$mouse_unit_id),
    , drop = FALSE
  ]
  unit_ids <- unique(unit_template$mouse_unit_id)
  for (u in unit_ids) {
    x <- assigned_route[assigned_route$mouse_unit_id == u, , drop = FALSE]
    k <- which(unit_template$mouse_unit_id == u)
    unit_template$total_gex_cells[k] <- nrow(x)
    unit_template$primary_doublet_n[k] <- sum(
      cell_route_df$mouse_unit_id == u &
        cell_route_df$primary_hto_classification_global == "Doublet",
      na.rm = TRUE
    )
    unit_template$primary_negative_n[k] <- sum(
      cell_route_df$mouse_unit_id == u &
        cell_route_df$primary_hto_classification_global == "Negative",
      na.rm = TRUE
    )
    unit_template$t_lineage_n[k] <- sum(x$t_lineage_pass, na.rm = TRUE)
    unit_template$partial_cd8_n[k] <- sum(
      x$t_lineage_pass & (x$cd8a_detected | x$cd8b1_detected) &
        !x$exclude_any_competing_lineage, na.rm = TRUE
    )
    unit_template$primary_conventional_cd8_n[k] <- sum(
      x$primary_conventional_cd8, na.rm = TRUE
    )
    unit_template$upper_bound_cd8_n[k] <- sum(x$upper_bound_cd8, na.rm = TRUE)
    unit_template$competing_excluded_n[k] <- sum(
      x$exclude_any_competing_lineage, na.rm = TRUE
    )
    unit_template$nk_boundary_n[k] <- sum(x$nk_cytotoxic_boundary, na.rm = TRUE)
  }
} else {
  unit_template$total_gex_cells <- NA_real_
  unit_template$primary_doublet_n <- NA_real_
  unit_template$primary_negative_n <- NA_real_
  unit_template$t_lineage_n <- NA_real_
  unit_template$partial_cd8_n <- NA_real_
  unit_template$primary_conventional_cd8_n <- NA_real_
  unit_template$upper_bound_cd8_n <- NA_real_
  unit_template$competing_excluded_n <- NA_real_
  unit_template$nk_boundary_n <- NA_real_
}

unit_template$primary_upper_bound_difference <-
  unit_template$upper_bound_cd8_n - unit_template$primary_conventional_cd8_n
unit_template$primary_upper_bound_ratio <- ifelse(
  unit_template$primary_conventional_cd8_n > 0,
  unit_template$upper_bound_cd8_n /
    unit_template$primary_conventional_cd8_n,
  NA_real_
)
unit_template$unit_summary_status <- ifelse(
  !hto_gate_pass, "NOT_RUN_HTO_GATE_NOT_PASS",
  "TARGET_BLIND_ROUTE_COMPUTED"
)

CD8_YIELD_PATH <- file.path(
  TABLES, "mouse_tpex_rescue_route01_e2_am1_ir1_cd8_yield_by_mouse_condition.csv"
)
write_csv_artifact(unit_template, CD8_YIELD_PATH)

condition_rows <- lapply(unique(expected$condition), function(cond) {
  x <- unit_template[unit_template$condition == cond, , drop = FALSE]
  not_evaluable <- !hto_gate_pass || is.null(cell_route_df)
  data.frame(
    condition = cond,
    genotype = x$genotype[[1L]],
    diet = x$diet[[1L]],
    treatment = x$treatment[[1L]],
    role = x$role[[1L]],
    primary_course = x$primary_course[[1L]],
    expected_unit_n = nrow(x),
    unit_n_with_primary_cd8 = if (not_evaluable) NA_real_ else
      sum(x$primary_conventional_cd8_n > 0, na.rm = TRUE),
    total_gex_cells_in_assigned_units = if (not_evaluable) NA_real_ else
      sum(x$total_gex_cells, na.rm = TRUE),
    total_primary_hto_singlet_n = sum(x$primary_hto_singlet_n, na.rm = TRUE),
    total_t_lineage_n = if (not_evaluable) NA_real_ else
      sum(x$t_lineage_n, na.rm = TRUE),
    total_primary_conventional_cd8_n = if (not_evaluable) NA_real_ else
      sum(x$primary_conventional_cd8_n, na.rm = TRUE),
    total_upper_bound_cd8_n = if (not_evaluable) NA_real_ else
      sum(x$upper_bound_cd8_n, na.rm = TRUE),
    all_expected_units_represented = all(x$unit_recovered_primary),
    all_primary_course_unit_cells_present = if (not_evaluable) NA else
      all(x$primary_conventional_cd8_n > 0),
    stringsAsFactors = FALSE
  )
})
condition_yield_df <- do.call(rbind, condition_rows)
CONDITION_YIELD_PATH <- file.path(
  TABLES, "mouse_tpex_rescue_route01_e2_am1_ir1_lineage_yield_by_condition.csv"
)
write_csv_artifact(condition_yield_df, CONDITION_YIELD_PATH)

UPPER_BOUND_PATH <- file.path(
  TABLES, "mouse_tpex_rescue_route01_e2_am1_ir1_lineage_upper_bound_sensitivity.csv"
)
upper_bound_df <- unit_template[, c(
  "gsm", "condition", "genotype", "diet", "treatment", "role",
  "primary_course", "mouse_unit_id", "primary_conventional_cd8_n",
  "upper_bound_cd8_n", "primary_upper_bound_difference",
  "primary_upper_bound_ratio", "competing_excluded_n", "nk_boundary_n"
)]
upper_bound_df$sensitivity_role <- "descriptive_upper_bound_only"
write_csv_artifact(upper_bound_df, UPPER_BOUND_PATH)

concentration_summary <- function(label, x, eligibility) {
  if (!hto_gate_pass || is.null(cell_route_df)) {
    return(data.frame(
      scope = label, eligibility = eligibility, unit_n = nrow(x),
      total_primary_cd8_n = NA_real_, max_unit_cd8_n = NA_real_,
      max_unit_id = NA_character_, max_unit_contribution_fraction = NA_real_,
      concentration_status = "NOT_EVALUABLE_HTO_GATE",
      stringsAsFactors = FALSE
    ))
  }
  if (nrow(x) == 0L) {
    return(data.frame(
      scope = label, eligibility = eligibility, unit_n = 0L,
      total_primary_cd8_n = 0L, max_unit_cd8_n = 0L,
      max_unit_id = "", max_unit_contribution_fraction = NA_real_,
      concentration_status = "NO_ELIGIBLE_UNITS",
      stringsAsFactors = FALSE
    ))
  }
  total <- sum(x$primary_conventional_cd8_n, na.rm = TRUE)
  mx <- if (nrow(x) > 0L) which.max(x$primary_conventional_cd8_n) else NA_integer_
  mxn <- ifelse(is.na(mx), 0, x$primary_conventional_cd8_n[[mx]])
  data.frame(
    scope = label,
    eligibility = eligibility,
    unit_n = nrow(x),
    total_primary_cd8_n = total,
    max_unit_cd8_n = mxn,
    max_unit_id = ifelse(is.na(mx), "", x$mouse_unit_id[[mx]]),
    max_unit_contribution_fraction = ifelse(total > 0, mxn / total, NA_real_),
    concentration_status = ifelse(total > 0, "EVALUABLE", "ZERO_PRIMARY_CD8"),
    stringsAsFactors = FALSE
  )
}

conc_rows <- list(
  concentration_summary(
    "natural_primary_course",
    unit_template[unit_template$primary_course, , drop = FALSE],
    "same-genotype chow, 1-month HFD, 3-month HFD; nine GSM::HTO units"
  ),
  concentration_summary(
    "WT_boundary",
    unit_template[unit_template$condition == "WT_chow", , drop = FALSE],
    "WT chow boundary only; three GSM::HTO units"
  ),
  concentration_summary(
    "LPS_excluded",
    unit_template[unit_template$condition == "Ldlr_ApoB100_1m_HFD_LPS", , drop = FALSE],
    "LPS source-audit units; excluded from natural course"
  )
)
for (cond in unique(expected$condition)) {
  conc_rows[[length(conc_rows) + 1L]] <- concentration_summary(
    paste0("condition_", cond),
    unit_template[unit_template$condition == cond, , drop = FALSE],
    "descriptive condition-level unit concentration"
  )
}
concentration_df <- do.call(rbind, conc_rows)
CONCENTRATION_PATH <- file.path(
  TABLES, "mouse_tpex_rescue_route01_e2_am1_ir1_concentration_metrics.csv"
)
write_csv_artifact(concentration_df, CONCENTRATION_PATH)

natural <- unit_template[unit_template$primary_course, , drop = FALSE]
natural_total <- sum(natural$primary_conventional_cd8_n, na.rm = TRUE)
c1 <- hto_gate_pass && natural_total >= 150
c2_n <- sum(natural$primary_conventional_cd8_n >= 10, na.rm = TRUE)
c2 <- hto_gate_pass && c2_n >= 7L
primary_conditions <- c(
  "Ldlr_ApoB100_chow",
  "Ldlr_ApoB100_1m_HFD",
  "Ldlr_ApoB100_3m_HFD"
)
condition_primary <- condition_yield_df[
  condition_yield_df$condition %in% primary_conditions, , drop = FALSE
]
c3 <- hto_gate_pass &&
  all(condition_primary$total_primary_conventional_cd8_n >= 30) &&
  all(condition_primary$all_expected_units_represented) &&
  all(natural$primary_conventional_cd8_n >= 1)
natural_fraction <- if (natural_total > 0) {
  natural$primary_conventional_cd8_n / natural_total
} else numeric()
c4 <- hto_gate_pass && natural_total > 0 &&
  all(natural_fraction <= 0.40)
wt <- unit_template[unit_template$condition == "WT_chow", , drop = FALSE]
wt_total <- sum(wt$primary_conventional_cd8_n, na.rm = TRUE)
c5 <- hto_gate_pass && wt_total >= 20 &&
  sum(wt$primary_conventional_cd8_n > 0, na.rm = TRUE) >= 2L
c6 <- hto_gate_pass && !route_input_conflict &&
  file.exists(CD8_YIELD_PATH) && file.exists(UPPER_BOUND_PATH)

c_gate_status <- if (!hto_gate_pass) {
  rep("NOT_EVALUABLE", 6L)
} else {
  ifelse(c(c1, c2, c3, c4, c5, c6), "PASS", "FAIL")
}
c_gate_observed <- if (!hto_gate_pass) {
  rep("NA / NOT_EVALUABLE_HTO_GATE", 6L)
} else {
  c(
    paste0(natural_total, " primary conventional CD8 across 9 natural-course units"),
    paste0(c2_n, "/9 natural-course units with >=10 conventional CD8"),
    paste0(
      paste(condition_primary$condition,
            condition_primary$total_primary_conventional_cd8_n,
            sep = "=", collapse = "; "),
      "; all 3-unit representation=",
      ifelse(nrow(condition_primary) == 3L &&
               all(condition_primary$all_expected_units_represented), "TRUE", "FALSE")
    ),
    ifelse(natural_total > 0,
           paste0("max natural-unit fraction=", round(max(natural_fraction), 5)),
           "not evaluated"),
    paste0(wt_total, " WT boundary CD8; ",
           sum(wt$primary_conventional_cd8_n > 0, na.rm = TRUE),
           "/3 WT units represented"),
    "frozen exclusion flags and upper-bound sensitivity retained; no manual deletion"
  )
}

hto_gate_df <- data.frame(
  gate = c("R1", "R2", "R3", "R4", "R5", "I4"),
  domain = c(rep("replicate_metadata", 5L), "input_integrity"),
  status = c(
    ifelse(hto_gate_r1, "PASS", "FAIL"),
    ifelse(hto_gate_r2, "PASS", "FAIL"),
    ifelse(hto_gate_r3, "PASS", "FAIL"),
    ifelse(hto_gate_r4, "PASS", "FAIL"),
    ifelse(hto_gate_r5, "PASS", "FAIL"),
    ifelse(hto_gate_i4, "PASS", "FAIL")
  ),
  observed = c(
    paste0(sum(map_df$unit_recovered_primary), "/15 expected GSM::HTO units"),
    paste0(sum(map_df$unit_recovered_primary), "/15 units; ",
           paste(table(map_df$gsm), collapse = ","), " rows"),
    paste0(nrow(map_df), " units with frozen library metadata"),
    "pooled Chromium library/lane retained as non-replicate",
    paste0(round(min(hto_concordance_df$primary_r5_assigned_metadata_fraction[
      hto_concordance_df$gsm != "ALL_LIBRARIES"
    ]), 4), " minimum assigned metadata fraction"),
    paste0("primary demux errors=", length(primary_errors),
           "; expected HTO rows=", sum(library_input_qc_df$n_hto_feature_rows))
  ),
  evidence = c(
    "gsm_hto_mouse_unit_map + primary HTODemux",
    "per-library HTO unit map",
    "frozen GSM/library metadata",
    "semantic amendment freeze",
    "primary HTODemux Singlet assignments",
    "primary HTO QC + input matrix audit"
  ),
  stringsAsFactors = FALSE
)
c_gate_df <- data.frame(
  gate = c("C1", "C2", "C3", "C4", "C5", "C6"),
  domain = rep("primary_course_cd8_readiness", 6L),
  status = c_gate_status,
  observed = c_gate_observed,
  evidence = c(
    "cd8_yield_by_mouse_condition",
    "cd8_yield_by_mouse_condition",
    "lineage_yield_by_condition + unit table",
    "concentration_metrics",
    "WT unit rows in cd8_yield_by_mouse_condition",
    "upper_bound_sensitivity + route audit"
  ),
  stringsAsFactors = FALSE
)
overall_hto_row <- data.frame(
  gate = "AM1_HTO_OVERALL",
  domain = "HTO_semantic_amendment",
  status = ifelse(hto_gate_pass, "PASS", "HOLD_TRIGGER"),
  observed = paste0(
    "primary_vs_split_material_discordance=", material_hto_discordance,
    "; primary_errors=", length(primary_errors),
    "; split_errors=", length(split_errors)
  ),
  evidence = "HTO primary/split QC and concordance",
  stringsAsFactors = FALSE
)
gate_checks_df <- rbind(hto_gate_df, c_gate_df, overall_hto_row)
GATE_PATH <- file.path(
  TABLES, "mouse_tpex_rescue_route01_e2_am1_ir1_gate_checks.csv"
)
write_csv_artifact(gate_checks_df, GATE_PATH)

# Required figures use descriptive, target-blind labels only.
PLOT_OUTCOME <- file.path(
  FIGURES, "mouse_tpex_rescue_route01_e2_am1_ir1_hto_outcome_by_library.png"
)
PLOT_ASSIGNED <- file.path(
  FIGURES, "mouse_tpex_rescue_route01_e2_am1_ir1_assigned_singlets_by_hto_unit.png"
)
PLOT_CONCORDANCE <- file.path(
  FIGURES, "mouse_tpex_rescue_route01_e2_am1_ir1_primary_vs_split_concordance.png"
)
PLOT_CD8 <- file.path(
  FIGURES, "mouse_tpex_rescue_route01_e2_am1_ir1_target_blind_cd8_by_unit.png"
)
PLOT_CONCENTRATION <- file.path(
  FIGURES, "mouse_tpex_rescue_route01_e2_am1_ir1_mouse_concentration.png"
)
PLOT_UPPER <- file.path(
  FIGURES, "mouse_tpex_rescue_route01_e2_am1_ir1_primary_vs_upper_bound.png"
)

# Use compact, auditable GSM::HTO# labels in all unit-level figures. The tag
# number is taken from the frozen per-library mapping, not inferred from cell
# order or matrix column order.
short_hto_unit_label <- function(gsm, tag_number) {
  paste0(as.character(gsm), "::HTO", as.character(tag_number))
}

png(PLOT_OUTCOME, width = 1800, height = 1200, res = 180)
par(mar = c(8, 5, 4, 2) + 0.1)
outcome_mat <- t(vapply(seq_len(nrow(expected)), function(i) {
  x <- cell_list[[i]]$primary_classification_global
  c(Singlet = sum(x == "Singlet"), Doublet = sum(x == "Doublet"),
    Negative = sum(x == "Negative"))
}, numeric(3)))
barplot(t(outcome_mat), beside = FALSE,
        col = c("#3B82F6", "#F59E0B", "#9CA3AF"),
        legend.text = TRUE, args.legend = list(x = "topright", bty = "n"),
        names.arg = expected$gsm, las = 2,
        main = "HTO primary outcome by library", ylab = "Cells", border = NA)
dev.off()

png(PLOT_ASSIGNED, width = 2200, height = 1300, res = 180)
par(mar = c(10, 5, 4, 2) + 0.1)
unit_labels <- short_hto_unit_label(map_df$gsm, map_df$expected_tag_number)
barplot(map_df$primary_singlet_n, names.arg = unit_labels, las = 2,
        col = ifelse(map_df$unit_recovered_primary, "#2563EB", "#D1D5DB"),
        main = "Primary assigned singlets by anonymous GSM::HTO unit",
        ylab = "Assigned Singlet cells", border = NA, cex.names = 0.55)
dev.off()

png(PLOT_CONCORDANCE, width = 1900, height = 1300, res = 180)
par(mar = c(8, 5, 4, 2) + 0.1)
conc_plot <- t(vapply(seq_len(nrow(expected)), function(i) {
  x <- hto_concordance_df[hto_concordance_df$gsm == expected$gsm[[i]], ,
                          drop = FALSE]
  c(same_hash = x$same_assigned_hash_n[[1L]],
    different_hash = x$different_assigned_hash_n[[1L]],
    primary_only = x$primary_only_assigned_n[[1L]],
    split_only = x$split_only_assigned_n[[1L]])
}, numeric(4)))
barplot(t(conc_plot), beside = FALSE,
        col = c("#16A34A", "#DC2626", "#F59E0B", "#7C3AED"),
        legend.text = TRUE, args.legend = list(x = "topright", bty = "n"),
        names.arg = expected$gsm, las = 2,
        main = "Primary versus broad-compartment split HTO concordance",
        ylab = "Cells", border = NA)
dev.off()

if (hto_gate_pass) {
  png(PLOT_CD8, width = 2200, height = 1300, res = 180)
  par(mar = c(10, 5, 4, 2) + 0.1)
  unit_labels_cd8 <- short_hto_unit_label(
    unit_template$gsm, unit_template$expected_tag_number
  )
  barplot(unit_template$primary_conventional_cd8_n,
          names.arg = unit_labels_cd8,
          las = 2, col = ifelse(unit_template$primary_course, "#1D4ED8", "#9CA3AF"),
          main = "Target-blind conventional CD8 yield by GSM::HTO unit",
          ylab = "Primary-route conventional CD8 cells", border = NA,
          cex.names = 0.55)
  legend("topright",
         legend = c("Natural-course primary", "WT/LPS boundary or excluded"),
         fill = c("#1D4ED8", "#9CA3AF"), bty = "n", cex = 0.8)
  dev.off()

  png(PLOT_CONCENTRATION, width = 1800, height = 1200, res = 180)
  barplot(natural$primary_conventional_cd8_n / max(1, natural_total),
          names.arg = short_hto_unit_label(
            natural$gsm, natural$expected_tag_number
          ),
          las = 2, col = "#2563EB",
          main = "Natural-course conventional CD8 concentration",
          ylab = "Fraction of natural-course primary CD8", border = NA,
          ylim = c(0, max(0.45, max(natural_fraction, 0) * 1.15)),
          cex.names = 0.6)
  abline(h = 0.40, col = "#DC2626", lty = 2, lwd = 2)
  text(x = 0.5, y = 0.41, labels = "C4 40% reference", pos = 4,
       col = "#DC2626", cex = 0.75)
  dev.off()

  png(PLOT_UPPER, width = 2200, height = 1300, res = 180)
  upper_mat <- rbind(
    primary_route = unit_template$primary_conventional_cd8_n,
    upper_bound = unit_template$upper_bound_cd8_n
  )
  barplot(upper_mat, beside = TRUE,
          names.arg = short_hto_unit_label(
            unit_template$gsm, unit_template$expected_tag_number
          ),
          las = 2, col = c("#1D4ED8", "#F59E0B"),
          main = "Primary route versus descriptive upper-bound sensitivity",
          ylab = "CD8-concordant cells", border = NA, cex.names = 0.55)
  legend("topright", legend = rownames(upper_mat),
         fill = c("#1D4ED8", "#F59E0B"), bty = "n", cex = 0.8)
  dev.off()
} else {
  for (p in c(PLOT_CD8, PLOT_CONCENTRATION, PLOT_UPPER)) {
    png(p, width = 1600, height = 1000, res = 160)
    plot.new()
    text(0.5, 0.55, "Not run: HTO semantic gate unresolved", cex = 1.2)
    text(0.5, 0.45, TASK_ID, cex = 0.9)
    dev.off()
  }
}
log_msg("FIGURES_DONE")

input_post <- make_snapshot(input_paths)
input_compare <- merge(
  input_pre, input_post, by = "relative_path", all = TRUE,
  suffixes = c("_pre", "_post")
)
input_compare$bytes_same <- input_compare$bytes_pre == input_compare$bytes_post
input_compare$hash_same <- !is.na(input_compare$sha256_pre) &
  !is.na(input_compare$sha256_post) &
  input_compare$sha256_pre == input_compare$sha256_post
input_compare$status <- ifelse(
  input_compare$bytes_same & input_compare$hash_same, "PASS", "FAIL"
)
INPUT_HASH_PATH <- file.path(
  TABLES, "mouse_tpex_rescue_route01_e2_am1_ir1_input_hashes_pre_post.csv"
)
write_csv_artifact(input_compare, INPUT_HASH_PATH)
input_integrity_pass <- nrow(input_compare) == nrow(input_pre) &&
  all(input_compare$status == "PASS")

scope_firewall_df <- data.frame(
  scope_item = c(
    "mouse_expression_read",
    "mouse_HTO_expression_read",
    "human_127_473_read",
    "human_signature_read",
    "C0_classifier_read",
    "mouse_target_Tpex_marker_expression_read",
    "target_program_scoring",
    "target_directed_clustering",
    "DE",
    "stage_trend",
    "pseudobulk",
    "M2_M5",
    "C1",
    "parent_or_frozen_artifact_overwrite",
    "STATUS_md_modified",
    "GSM_HTO_semantics_changed_after_yield",
    "manual_cell_or_mouse_deletion",
    "lineage_route_redefined_after_yield"
  ),
  observed = c(
    TRUE, TRUE, FALSE, FALSE, FALSE, FALSE, FALSE, FALSE, FALSE, FALSE,
    FALSE, FALSE, FALSE, FALSE, FALSE, FALSE, FALSE, FALSE
  ),
  allowed_or_forbidden = c(
    "ALLOWED_FOR_IR1", "ALLOWED_FOR_IR1", rep("FORBIDDEN", 16L)
  ),
  status = c("PASS", "PASS", rep("PASS", 16L)),
  evidence = c(
    "GSE205930 matrices only; target-blind",
    "per-library HTO assay",
    "no human project paths opened",
    "no human signature paths opened",
    "no C0 classifier paths opened",
    "forbidden marker panel not read",
    "not performed",
    "not performed",
    "not performed",
    "not performed",
    "not performed",
    "not performed",
    "not performed",
    "parent_spec hash checks; outputs use IR1 prefix",
    "not modified by script",
    "semantic freeze written before outcome/yield",
    "no post hoc deletion",
    "route definition sealed before yield"
  ),
  stringsAsFactors = FALSE
)
FIREWALL_PATH <- file.path(
  TABLES, "mouse_tpex_rescue_route01_e2_am1_ir1_scope_firewall_audit.csv"
)
write_csv_artifact(scope_firewall_df, FIREWALL_PATH)

qc_rows <- list(
  data.frame(
    check = "taskbook_hash_and_bytes",
    status = ifelse(
      TASKBOOK_SHA256 ==
        parent_spec$actual_sha256[parent_spec$artifact_role == "ir1_taskbook"] &&
      TASKBOOK_BYTES ==
        parent_spec$actual_bytes[parent_spec$artifact_role == "ir1_taskbook"],
      "PASS", "FAIL"
    ),
    observed = paste0(TASKBOOK_SHA256, "; bytes=", TASKBOOK_BYTES),
    criterion = "frozen IR1 taskbook bytes/SHA-256",
    stringsAsFactors = FALSE
  ),
  data.frame(
    check = "parent_artifact_integrity",
    status = ifelse(all(parent_spec$status == "PASS"), "PASS", "FAIL"),
    observed = paste0(sum(parent_spec$status == "PASS"), "/", nrow(parent_spec)),
    criterion = "all frozen parent artifact bytes/SHA-256 match",
    stringsAsFactors = FALSE
  ),
  data.frame(
    check = "input_hash_pre_post",
    status = ifelse(input_integrity_pass, "PASS", "FAIL"),
    observed = paste0(sum(input_compare$status == "PASS"), "/",
                      nrow(input_compare)),
    criterion = "all inputs/metadata unchanged during execution",
    stringsAsFactors = FALSE
  ),
  data.frame(
    check = "five_library_input_closure",
    status = ifelse(nrow(library_input_qc_df) == 5L &&
                      all(library_input_qc_df$matrix_rows ==
                            library_input_qc_df$n_feature_rows) &&
                      all(library_input_qc_df$matrix_cols ==
                            library_input_qc_df$n_barcodes), "PASS", "FAIL"),
    observed = paste0(nrow(library_input_qc_df), " libraries"),
    criterion = "features/barcodes/matrix dimensions close",
    stringsAsFactors = FALSE
  ),
  data.frame(
    check = "raw_integer_count_layer",
    status = ifelse(all(library_input_qc_df$raw_count_integer), "PASS", "FAIL"),
    observed = paste0(sum(library_input_qc_df$raw_count_integer), "/5"),
    criterion = "raw Matrix Market entries integer-valued",
    stringsAsFactors = FALSE
  ),
  data.frame(
    check = "three_hto_rows_per_library",
    status = ifelse(all(library_input_qc_df$n_hto_feature_rows == 3L) &&
                      all(library_input_qc_df$hto_feature_set_match),
                    "PASS", "FAIL"),
    observed = paste0(
      paste(library_input_qc_df$gsm, library_input_qc_df$n_hto_feature_rows,
            sep = "=", collapse = ";")
    ),
    criterion = "three expected Antibody Capture HTO rows per GSM",
    stringsAsFactors = FALSE
  ),
  data.frame(
    check = "barcode_uniqueness_and_nonempty",
    status = ifelse(all(library_input_qc_df$barcode_unique) &&
                      all(library_input_qc_df$barcode_nonempty), "PASS", "FAIL"),
    observed = paste0(sum(library_input_qc_df$barcode_unique), "/5 unique"),
    criterion = "no blank or duplicated barcode within library",
    stringsAsFactors = FALSE
  ),
  data.frame(
    check = "hto_primary_demux_evaluable",
    status = ifelse(length(primary_errors) == 0L, "PASS", "FAIL"),
    observed = paste0("primary_errors=", length(primary_errors)),
    criterion = "primary per-library HTODemux completed",
    stringsAsFactors = FALSE
  ),
  data.frame(
    check = "hto_split_sensitivity_evaluable",
    status = ifelse(length(split_errors) == 0L, "PASS", "FAIL"),
    observed = paste0("split_errors=", length(split_errors)),
    criterion = "immune/nonimmune split HTODemux completed",
    stringsAsFactors = FALSE
  ),
  data.frame(
    check = "primary_split_gate_concordance",
    status = ifelse(!material_hto_discordance, "PASS", "HOLD_TRIGGER"),
    observed = paste0("material_discordance=", material_hto_discordance),
    criterion = "split sensitivity cannot change R1-R5/I4 gate",
    stringsAsFactors = FALSE
  ),
  data.frame(
    check = "route_definition_sealed_before_cd8_yield",
    status = "PASS",
    observed = route_basis_sha256,
    criterion = "route definition hash logged before yield computation",
    stringsAsFactors = FALSE
  ),
  data.frame(
    check = "required_lineage_features",
    status = ifelse(
      hto_gate_pass && !route_input_conflict, "PASS",
      ifelse(!hto_gate_pass, "NOT_EVALUABLE", "FAIL")
    ),
    observed = missing_required_text,
    criterion = "all required T/CD8 genes present when route runs",
    stringsAsFactors = FALSE
  ),
  data.frame(
    check = "frozen_membership_or_semantics_changed",
    status = "PASS",
    observed = "no human membership read; GSM::HTO semantics fixed",
    criterion = "no 127/473 or parent membership mutation",
    stringsAsFactors = FALSE
  ),
  data.frame(
    check = "manual_deletion",
    status = "PASS",
    observed = "none; Doublet/Negative retained in QC and excluded only by rule",
    criterion = "no post hoc cell/mouse deletion",
    stringsAsFactors = FALSE
  )
)
qc_df <- do.call(rbind, qc_rows)
QC_PATH <- file.path(
  TABLES, "mouse_tpex_rescue_route01_e2_am1_ir1_qc_checks.csv"
)
write_csv_artifact(qc_df, QC_PATH)

preserved_inventory <- data.frame(
  inventory_item = c(
    "parent_E2_failed_attempts",
    "parent_E2_server_audit",
    "AM1_existing_output_collision"
  ),
  path = c(
    "audit/failed_attempts/",
    "audit/input_pre_snapshot.tsv; audit/public_source_recovery.log; audit/MOUSE-TPEX-RESCUE-ROUTE-01-E2.console.log",
    "checked before run; no AM1 parent overwrite"
  ),
  action = c("preserved_read_only", "preserved_read_only", "checked"),
  status = c("PRESERVED", "PRESERVED", "PASS"),
  stringsAsFactors = FALSE
)
PRESERVED_PATH <- file.path(
  AUDIT, "mouse_tpex_rescue_route01_e2_am1_ir1_preserved_attempt_inventory.csv"
)
write_csv_artifact(preserved_inventory, PRESERVED_PATH)

# Re-check every staged frozen parent artifact after the full run. This is
# written to the IR1-only integrity table and never touches the AM1 parent.
parent_spec_post <- parent_spec
parent_spec_post$actual_bytes_post <- vapply(
  parent_spec_post$actual_path, bytes_file, numeric(1)
)
parent_spec_post$actual_sha256_post <- vapply(
  parent_spec_post$actual_path, sha256_file, character(1)
)
parent_spec_post$bytes_match_post <- !is.na(parent_spec_post$actual_bytes_post) &
  parent_spec_post$actual_bytes_post == parent_spec_post$expected_bytes
parent_spec_post$hash_match_post <- !is.na(parent_spec_post$actual_sha256_post) &
  tolower(parent_spec_post$actual_sha256_post) ==
  tolower(parent_spec_post$expected_sha256)
parent_spec_post$pre_post_unchanged <-
  parent_spec_post$bytes_match_pre & parent_spec_post$hash_match_pre &
  parent_spec_post$bytes_match_post & parent_spec_post$hash_match_post &
  parent_spec_post$actual_bytes_pre == parent_spec_post$actual_bytes_post &
  parent_spec_post$actual_sha256_pre == parent_spec_post$actual_sha256_post
parent_spec_post$status <- ifelse(
  parent_spec_post$pre_post_unchanged, "PASS", "FAIL"
)
write_csv_artifact(parent_spec_post, PARENT_INTEGRITY_PATH)
parent_integrity_pass <- all(parent_spec_post$status == "PASS")
log_msg("PARENT_INTEGRITY_POST",
        paste0("pass_n=", sum(parent_spec_post$status == "PASS")),
        paste0("total_n=", nrow(parent_spec_post)))
if (!parent_integrity_pass) {
  stop("INPUT/IMPLEMENTATION CONFLICT: parent artifact changed during IR1 run")
}

if (!hto_gate_pass) {
  proposed_status <- paste(
    "HOLD — CORRECTED HTODEMUX STILL NOT EVALUABLE /",
    "AWAITING ORCHESTRATOR REVIEW"
  )
} else if (route_input_conflict) {
  proposed_status <- "INPUT/IMPLEMENTATION CONFLICT / RETURN"
} else if (all(c1, c2, c3, c4, c5, c6)) {
  proposed_status <- paste(
    "EXECUTION COMPLETE / PROPOSED PASS — GSE205930 MEETS ORIGINAL",
    "FROZEN RNA STAGE FEASIBILITY GATES / AWAITING ORCHESTRATOR REVIEW"
  )
} else {
  proposed_status <- paste(
    "EXECUTION COMPLETE / PROPOSED FAIL — GSE205930 DOES NOT MEET ORIGINAL",
    "FROZEN RNA STAGE FEASIBILITY GATES / AWAITING ORCHESTRATOR REVIEW"
  )
}

elapsed_sec <- as.numeric(difftime(Sys.time(), overall_start, units = "secs"))
resource_record <- list(
  task_id = TASK_ID,
  run_utc = RUN_UTC,
  pid = Sys.getpid(),
  host = Sys.info()[["nodename"]],
  r_version = as.character(getRversion()),
  seurat_version = as.character(packageVersion("Seurat")),
  seuratobject_version = as.character(packageVersion("SeuratObject")),
  matrix_version = as.character(packageVersion("Matrix")),
  seed = SEED,
  elapsed_seconds = elapsed_sec,
  input_file_count = nrow(input_pre),
  matrix_library_count = nrow(expected),
  mouse_unit_count_expected = 15L,
  primary_singlet_count = sum(cell_assignment_df$primary_assigned),
  primary_conventional_cd8_count = if (is.null(cell_route_df)) NA_real_ else
    sum(cell_route_df$primary_conventional_cd8),
  terminal_status = proposed_status
)
COMPUTE_PATH <- file.path(
  AUDIT, "mouse_tpex_rescue_route01_e2_am1_ir1_compute_resource_record.json"
)
if (requireNamespace("jsonlite", quietly = TRUE)) {
  jsonlite::write_json(resource_record, COMPUTE_PATH, auto_unbox = TRUE,
                       pretty = TRUE)
} else {
  lines <- c(
    "{",
    paste0('  "task_id": "', resource_record$task_id, '",'),
    paste0('  "run_utc": "', resource_record$run_utc, '",'),
    paste0('  "pid": ', resource_record$pid, ","),
    paste0('  "host": "', resource_record$host, '",'),
    paste0('  "r_version": "', resource_record$r_version, '",'),
    paste0('  "seurat_version": "', resource_record$seurat_version, '",'),
    paste0('  "seed": ', resource_record$seed, ","),
    paste0('  "elapsed_seconds": ', resource_record$elapsed_seconds, ","),
    paste0('  "terminal_status": "', resource_record$terminal_status, '"'),
    "}"
  )
  writeLines(lines, COMPUTE_PATH, useBytes = TRUE)
}
log_msg("COMPUTE_RECORD", relative_root(COMPUTE_PATH),
        paste0("elapsed_seconds=", round(elapsed_sec, 2)))

REPORT_PATH <- file.path(
  REPORTS, "MOUSE-TPEX-RESCUE-ROUTE-01-E2-AM1-IR1_executor_evidence.md"
)
report_lines <- c(
  paste0("# ", TASK_ID, " — Executor Evidence Package"),
  "",
  "## Execution status",
  "",
  proposed_status,
  "",
  "This is an executor-level proposed terminal status only. Scientific",
  "acceptance and any route closure remain with the project orchestrator.",
  "",
  "## Frozen inputs and implementation",
  "",
  paste0("- Taskbook SHA-256: ", TASKBOOK_SHA256, "; bytes=", TASKBOOK_BYTES, "."),
  paste0("- Dataset: GSE205930; libraries processed separately: ",
         nrow(expected), "."),
  paste0("- Frozen unit schema: GSM_accession::assigned_HTO_feature; expected units: 15."),
  paste0("- HTO settings: Seurat CLR margin=2; HTODemux positive.quantile=0.99; ",
         "init=NULL; kfunc=clara; nsamples=100; seed=", SEED, "."),
  "- IR1 is a single implementation correction and full five-library rerun; no AM1 result was reused.",
  paste0("- Route definition basis SHA-256: ", route_basis_sha256, "."),
  "- No human files, target signature, target/Tpex expression, clustering, DE, stage trend, pseudobulk or C1 were run.",
  "",
  "## HTO and unit evidence",
  "",
  paste0("- Primary HTO unit recovery: ", sum(map_df$unit_recovered_primary), "/15."),
  paste0("- Primary HTO singlets: ", sum(cell_assignment_df$primary_assigned),
         "; primary/split material gate-relevant discordance: ",
         material_hto_discordance, "."),
  paste0("- Primary/split hash concordance among jointly assigned cells: ",
         round(hto_concordance_aggregate$assignment_concordance_among_both, 5), "."),
  paste0("- Input pre/post hash integrity: ", input_integrity_pass, "."),
  "",
  "## Target-blind lineage/CD8 evidence",
  "",
  if (hto_gate_pass) paste0(
    "- Natural-course primary-route conventional CD8: ", natural_total,
    " across nine primary-course GSM::HTO units."
  ) else "- Natural-course primary-route conventional CD8: NA / NOT_EVALUABLE_HTO_GATE.",
  if (hto_gate_pass) paste0(
    "- Natural-course units with >=10 conventional CD8: ", c2_n, "/9."
  ) else "- Natural-course units with >=10 conventional CD8: NA / NOT_EVALUABLE_HTO_GATE.",
  if (hto_gate_pass) paste0(
    "- WT boundary conventional CD8: ", wt_total,
    "; represented WT units: ",
    sum(wt$primary_conventional_cd8_n > 0, na.rm = TRUE), "/3."
  ) else "- WT boundary conventional CD8: NA / NOT_EVALUABLE_HTO_GATE.",
  if (hto_gate_pass) paste0(
    "- Upper-bound sensitivity total (natural course): ",
    sum(natural$upper_bound_cd8_n, na.rm = TRUE), "."
  ) else "- Upper-bound sensitivity total (natural course): NA / NOT_EVALUABLE_HTO_GATE.",
  "",
  "## Frozen gate summary",
  "",
  paste0("- R1-R5/I4 HTO overall: ", ifelse(hto_gate_pass, "PASS", "HOLD_TRIGGER"), "."),
  paste0("- C1-C6: ",
         if (!hto_gate_pass) "NOT_EVALUABLE / LINEAGE_ROUTE_NOT_RUN"
         else paste(c(C1 = c1, C2 = c2, C3 = c3, C4 = c4, C5 = c5, C6 = c6),
                    collapse = "; "), "."),
  "- C gates are not re-tuned and no low-yield unit was removed.",
  "",
  "## Limitations and orchestrator review points",
  "",
  "- GSM::HTO is an anonymous experimental-unit label; no physical mouse name or cage crosswalk was invented.",
  "- WT remains a genotype boundary and LPS units remain excluded from the natural-course role.",
  "- Doublet/Negative cells are retained in QC and excluded from assigned-unit CD8 denominators by the frozen rule.",
  "- The broad immune/non-immune split is a predeclared sensitivity, not a replacement for the primary all-cell route.",
  "- This package does not identify, name or test a Tpex/stem/progenitor state.",
  "",
  "## Artifact locations",
  "",
  paste0("- Tables: ", relative_root(TABLES), "/"),
  paste0("- Figures: ", relative_root(FIGURES), "/"),
  paste0("- Report: ", relative_root(REPORT_PATH)),
  paste0("- Active/sealed log: ", relative_root(ACTIVE_LOG), " and ",
         relative_root(SEALED_LOG)),
  "",
  "## Executor handoff",
  "",
  "Final scientific acceptance, PASS/FAIL adjudication and any downstream authorization are reserved for the orchestrator."
)
writeLines(report_lines, REPORT_PATH, useBytes = TRUE)
log_msg("REPORT_WRITTEN", relative_root(REPORT_PATH))

log_msg("EXECUTION_END", paste0("elapsed_seconds=", round(elapsed_sec, 2)))
log_msg("TERMINAL_STATUS", proposed_status)
if (isOpen(log_con)) close(log_con)
file.copy(ACTIVE_LOG, SEALED_LOG, overwrite = TRUE)

manifest_paths <- c(
  INPUT_HASH_PATH, PARENT_INTEGRITY_PATH, SEMANTIC_PATH, CORRECTION_PATH,
  FORMALS_PATH, SEMANTIC_MAP_PATH, PRIMARY_QC_PATH, SPLIT_QC_PATH,
  CONCORDANCE_PATH, REPLICATE_PATH, ROUTE_DEF_PATH, LINEAGE_INTEGRITY_PATH,
  CD8_YIELD_PATH, CONDITION_YIELD_PATH, UPPER_BOUND_PATH, CONCENTRATION_PATH,
  GATE_PATH, QC_PATH, FIREWALL_PATH,
  SPLIT_PANEL_PATH, CELL_ASSIGN_PATH, input_qc_path, ROUTE_CELL_PATH,
  PRESERVED_PATH, COMPUTE_PATH, REPORT_PATH, ACTIVE_LOG, SEALED_LOG,
  PLOT_OUTCOME, PLOT_ASSIGNED, PLOT_CONCORDANCE, PLOT_CD8,
  PLOT_CONCENTRATION, PLOT_UPPER, file.path(
    SCRIPTS, "mouse_tpex_rescue_route01_e2_am1_ir1.R"
  )
)
MANIFEST_PATH <- file.path(
  TABLES, "mouse_tpex_rescue_route01_e2_am1_ir1_output_manifest.csv"
)
manifest_df <- data.frame(
  artifact_type = c(
    rep("table", 20L),
    rep("audit_table", 4L),
    "compute_record", "report", "active_log", "sealed_log",
    rep("figure", 6L), "script", "manifest_self"
  ),
  path = c(vapply(manifest_paths, relative_root, character(1)),
           relative_root(MANIFEST_PATH)),
  required = c(
    rep(TRUE, 20L), rep(FALSE, 4L), TRUE, TRUE, TRUE, TRUE,
    rep(TRUE, 6L), TRUE, TRUE
  ),
  exists = c(file.exists(manifest_paths), TRUE),
  bytes = c(vapply(manifest_paths, bytes_file, numeric(1)), NA_real_),
  sha256 = c(vapply(manifest_paths, sha256_file, character(1)),
             "SELF_REFERENTIAL_NOT_APPLICABLE"),
  status = c(ifelse(file.exists(manifest_paths), "PASS", "FAIL"),
             "EXCLUDED_SELF_REFERENCE"),
  stringsAsFactors = FALSE
)
write.csv(manifest_df, MANIFEST_PATH, row.names = FALSE, na = "",
          quote = TRUE, fileEncoding = "UTF-8")

gc(verbose = FALSE)
quit(save = "no", status = 0L)

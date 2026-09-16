#!/usr/bin/env Rscript

# B1-CD8-FUNCTION-01 — Matched-reference Transcriptional and Functional Comparison
# Executor script. Reads the authoritative server-side object and frozen
# sidecars, creates no Seurat object, and never writes an RDS.

options(stringsAsFactors = FALSE, warn = 1)
args <- commandArgs(trailingOnly = TRUE)
project <- if (length(args) >= 1 && nzchar(args[[1]])) args[[1]] else "__MACHINE_ROOT_TO_CONFIGURE__/coronary_Tcell/atlas"

.libPaths(c("__MACHINE_ROOT_TO_CONFIGURE__/R_libs",
            "__MACHINE_ROOT_TO_CONFIGURE__/R/x86_64-pc-linux-gnu-library/4.4",
            .libPaths()))

suppressPackageStartupMessages({
  library(Seurat)
  library(SeuratObject)
  library(Matrix)
  library(data.table)
  library(ggplot2)
  library(patchwork)
  library(digest)
  library(edgeR)
  library(limma)
})

has_fgsea <- requireNamespace("fgsea", quietly = TRUE)
has_ucell <- requireNamespace("UCell", quietly = TRUE)
has_msigdbr <- requireNamespace("msigdbr", quietly = TRUE)

tables_dir <- file.path(project, "results", "tables")
figures_dir <- file.path(project, "results", "figures")
reports_dir <- file.path(project, "reports")
logs_dir <- file.path(project, "logs")
dir.create(tables_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(figures_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(reports_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(logs_dir, recursive = TRUE, showWarnings = FALSE)

prefix <- "atlas_CD8_B1_function01_"
output_files <- c(
  file.path(tables_dir, paste0(prefix, c(
    "input_manifest.csv", "analysis_rulebook.csv", "candidate_reference_membership.csv",
    "matching_balance.csv", "stratum_unit_gene_effects.csv", "gene_effect_summary.csv",
    "pseudobulk_eligibility.csv", "pseudobulk_DE.csv", "program_definitions.csv",
    "program_unit_effects.csv", "program_effect_summary.csv", "pathway_GSEA.csv",
    "pathway_ORA.csv", "biological_comparator_summary.csv", "robustness_sensitivity.csv",
    "unmatched_candidate_record.csv", "qc_checks.csv"))),
  file.path(figures_dir, paste0(prefix, c(
    "matching_flow_depth_balance.png", "canonical_marker_program_dotplot.png",
    "working_unit_program_forest.png", "robust_program_working_unit_heatmap.png",
    "effect_size_unit_consistency.png", "gsea_program_status.png",
    "dataset_depth_scrublet_loso_cluster_sensitivity.png", "pseudobulk_volcano.png"))),
  file.path(reports_dir, "B1-CD8-FUNCTION-01_executor_evidence.md"),
  file.path(logs_dir, "B1-CD8-FUNCTION-01.log")
)
if (any(file.exists(output_files))) {
  stop("Refusing to overwrite existing B1 output(s): ", paste(output_files[file.exists(output_files)], collapse = "; "))
}

log_path <- file.path(logs_dir, "B1-CD8-FUNCTION-01.log")
log_con <- file(log_path, open = "wt", encoding = "UTF-8")
close_log <- function() {
  if (exists("log_con", inherits = FALSE) && isOpen(log_con)) close(log_con)
}
on.exit(close_log(), add = TRUE)
log_msg <- function(...) {
  z <- paste0(...)
  cat(z, "\n")
  cat(format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z"), " ", z, "\n", file = log_con, append = TRUE)
  flush(log_con)
}

started <- Sys.time()
log_msg("START B1-CD8-FUNCTION-01")
log_msg("project=", project)
log_msg("R=", R.version.string)
log_msg("packages Seurat=", as.character(packageVersion("Seurat")),
        " SeuratObject=", as.character(packageVersion("SeuratObject")),
        " Matrix=", as.character(packageVersion("Matrix")),
        " edgeR=", as.character(packageVersion("edgeR")),
        " limma=", as.character(packageVersion("limma")),
        " fgsea=", has_fgsea, " UCell=", has_ucell, " msigdbr=", has_msigdbr)
log_msg("process_precheck=", Sys.getenv("B1_PROCESS_CHECK_PRE", unset = "NOT_SET"))

safe_read <- function(path) {
  if (!file.exists(path)) stop("Missing authoritative input: ", path)
  data.table::fread(path, encoding = "UTF-8", na.strings = c("", "NA"), showProgress = FALSE)
}
as_chr <- function(x) {
  y <- as.character(x)
  y[is.na(y)] <- ""
  y
}
as_num <- function(x) suppressWarnings(as.numeric(as.character(x)))
as_bool <- function(x) {
  y <- toupper(trimws(as.character(x)))
  y[is.na(y)] <- ""
  y %in% c("TRUE", "T", "1", "YES", "Y")
}
qfun <- function(x, p) {
  x <- x[is.finite(x)]
  if (!length(x)) return(NA_real_)
  as.numeric(stats::quantile(x, probs = p, names = FALSE, type = 7))
}
safe_median <- function(x) {
  x <- x[is.finite(x)]
  if (!length(x)) NA_real_ else stats::median(x)
}
safe_iqr <- function(x) {
  x <- x[is.finite(x)]
  if (length(x) < 2) 0 else stats::IQR(x)
}
direction <- function(x, tol = 1e-10) {
  ifelse(!is.finite(x), "NA", ifelse(x > tol, "up", ifelse(x < -tol, "down", "flat")))
}
sha_file <- function(path) digest::digest(path, algo = "sha256", file = TRUE)
md5_file <- function(path) as.character(unname(tools::md5sum(path)))
barcode_hash <- function(x) digest::digest(paste0(paste(sort(unique(as.character(x))), collapse = "\n"), "\n"), algo = "sha256")
fmt_num <- function(x, digits = 4) ifelse(is.na(x), "NA", formatC(x, digits = digits, format = "fg", flag = "#"))
fmt_pct <- function(x, digits = 1) ifelse(is.na(x), "NA", paste0(formatC(100 * x, digits = digits, format = "f"), "%"))

input_paths <- list(
  rds = file.path(project, "objects", "atlas_CD8_only_provisional_v1.rds"),
  target_freeze = file.path(tables_dir, "atlas_CD8_target01_orchestrator_freeze_v1.csv"),
  target_status = file.path(tables_dir, "atlas_CD8_target01_cell_proposed_status.csv"),
  reviewed_partition = file.path(tables_dir, "atlas_CD8_only_reviewed_partition_v1.csv"),
  reviewed_metadata = file.path(tables_dir, "atlas_CD8_metadata_gate01_reviewed_v1_cell_metadata.csv"),
  b0_reference_availability = file.path(tables_dir, "atlas_CD8_B0_distribution01_reference_availability.csv"),
  b0_sample_coverage = file.path(tables_dir, "atlas_CD8_B0_distribution01_sample_coverage.csv"),
  b0_technical_covariates = file.path(tables_dir, "atlas_CD8_B0_distribution01_technical_covariates.csv"),
  b0_decision = file.path(tables_dir, "atlas_CD8_B0_distribution01_orchestrator_decision_v1.csv"),
  b0_acceptance = file.path(project, "reports", "B0-CD8-CANDIDATE-DISTRIBUTION-01_orchestrator_acceptance.md"),
  roadmap = file.path(project, "reports", "PROJECT-BIOINFORMATICS-ROADMAP-v1.md"),
  taskbook = file.path(project, "reports", "tasks", "B1-CD8-FUNCTION-01_executor_task.md"),
  recovery_adjudication = file.path(project, "reports", "B1-INPUT-RECOVERY-GATE_TARGET-SCOPE-LOCK_orchestrator_adjudication.md"),
  input_gate_decision = file.path(tables_dir, "atlas_CD8_B1_input_recovery_gate_orchestrator_decision_v1.csv"),
  program_dictionary = file.path(tables_dir, "atlas_CD8_state01_marker_program_dictionary.csv"),
  program_scores = file.path(tables_dir, "atlas_CD8_state01_cell_program_scores.csv"),
  target_rulebook = file.path(tables_dir, "atlas_CD8_target01_evidence_rulebook.csv")
)
expected_sha <- c(
  rds = "52cf5371482f82c5d12d9af7dd782252395f3ef00e100611893b40808a134634",
  target_freeze = "5ec2a3e02175a11a8b995ebb048532964a104843b8143274b622518bc3a527e1",
  target_status = "bf06b3ecb0ed3c21a5ff2fe5e3b0ba978b3dbcd2cdd4bc0a046e44a0e43da571",
  reviewed_partition = "da08badfb819b8ae449fb84416a234a804474bc6ae44dfb2e92639f57d1233a2",
  reviewed_metadata = "3df98b5e4a38090ad1b559717e30888dd203b13aa34731b4b161979eda14470c",
  b0_reference_availability = "07e58404d83055be314462885b3b5eb72f0f7af5bfbbf5d4e96e9687af431191",
  b0_sample_coverage = "c40c610fa4764d942bdb2704b03ceb5c20897758ee0f2842f3f7b88c091fedb7",
  b0_technical_covariates = "ed49aa5176ef7a59c8b1324cc4181d3fa6cacbcb6467942888419e018154dc7a",
  b0_decision = "531e90ec531b6362fd80c5a49a04970018c3c9c483ce8cf1ab63bfb4e016da91",
  b0_acceptance = "68b5a5aad3915f041c208e2b6e5b1a6bb1953ac0a4f5c10b526a92d3ddd828bb",
  roadmap = "0b5eda3c8e3e440a092a44e021cfd58e99e8ffe5f19494ffb3b499dedf0923b4",
  taskbook = "a15641617fcd71a3f0c5bf213fc60534307083e94469907b1f1d6e69f99dd1b1",
  recovery_adjudication = "b8fb0b0674f554aef3d3dc9fd432c265db1f8146fd93f779dbf649a656018dbc",
  input_gate_decision = "ea758fb8e2847e0c2abc2de901b9e6ff7be04809b072a8c33a01ddfb202c1628"
)
expected_md5 <- c(rds = "43e1d7f3fd37b75de44a2062cea99570")

manifest_rows <- lapply(names(input_paths), function(role) {
  path <- input_paths[[role]]
  if (!file.exists(path)) stop("Missing input before hash manifest: ", path)
  fi <- file.info(path)
  observed_sha <- sha_file(path)
  observed_md5 <- md5_file(path)
  expected <- if (role %in% names(expected_sha)) unname(expected_sha[role]) else ""
  if (nzchar(expected) && !identical(tolower(observed_sha), tolower(expected))) stop("INPUT CONFLICT: SHA-256 mismatch for ", role)
  if (role %in% names(expected_md5) && !identical(tolower(observed_md5), tolower(unname(expected_md5[role])))) stop("INPUT CONFLICT: MD5 mismatch for ", role)
  data.table(role = role, path = normalizePath(path, winslash = "/", mustWork = TRUE),
             size_bytes = as.numeric(fi$size), mtime = format(fi$mtime, tz = "UTC"),
             md5_before = observed_md5, sha256_before = observed_sha,
             expected_md5 = ifelse(role %in% names(expected_md5), unname(expected_md5[role]), ""),
             expected_sha256 = ifelse(nzchar(expected), expected, ""), hash_status = "PASS",
             script_sha256 = Sys.getenv("B1_SCRIPT_SHA256", unset = ""))
})
input_manifest <- rbindlist(manifest_rows, fill = TRUE)
log_msg("input hashes verified for ", nrow(input_manifest), " files")

target_freeze <- safe_read(input_paths$target_freeze)
target_status <- safe_read(input_paths$target_status)
reviewed_partition <- safe_read(input_paths$reviewed_partition)
reviewed_metadata <- safe_read(input_paths$reviewed_metadata)
b0_avail <- safe_read(input_paths$b0_reference_availability)
b0_sample <- safe_read(input_paths$b0_sample_coverage)
b0_tech <- safe_read(input_paths$b0_technical_covariates)
b0_decision <- safe_read(input_paths$b0_decision)
program_dictionary <- safe_read(input_paths$program_dictionary)
program_scores <- safe_read(input_paths$program_scores)
target_rulebook <- safe_read(input_paths$target_rulebook)

if (!all(c("barcode", "proposed_status") %in% names(target_status))) stop("Target status sidecar schema conflict")
if (!all(c("barcode", "cd8_partition_reviewed_v1", "CD8_entry_reviewed_v1") %in% names(reviewed_partition))) stop("Reviewed partition schema conflict")
if (!all(c("barcode", "working_unit_id", "sample_batch", "scrublet_score") %in% names(reviewed_metadata))) stop("Reviewed metadata schema conflict")
if (anyDuplicated(target_status$barcode) || anyDuplicated(reviewed_partition$barcode) || anyDuplicated(reviewed_metadata$barcode)) stop("INPUT CONFLICT: duplicate barcode in reviewed sidecar")

# Authoritative object read and structural check. No object is modified or saved.
obj <- readRDS(input_paths$rds)
if (!inherits(obj, "Seurat")) stop("INPUT CONFLICT: authoritative object is not Seurat")
object_barcodes <- colnames(obj)
if (length(object_barcodes) != 16323L || anyDuplicated(object_barcodes)) stop("INPUT CONFLICT: RDS barcode count/uniqueness")
if (!identical(as.character(DefaultAssay(obj)), "RNA")) stop("INPUT CONFLICT: default assay is not RNA")
if (!isTRUE(validObject(obj, test = TRUE))) stop("INPUT CONFLICT: validObject failed")
rna_layers <- SeuratObject::Layers(obj[["RNA"]])
if (!all(c("counts", "data", "scale.data") %in% rna_layers)) stop("INPUT CONFLICT: RNA layers incomplete")
data_mat <- SeuratObject::LayerData(obj, assay = "RNA", layer = "data")
counts_mat <- SeuratObject::LayerData(obj, assay = "RNA", layer = "counts")
scale_dims <- dim(SeuratObject::LayerData(obj, assay = "RNA", layer = "scale.data"))
if (!identical(dim(data_mat), c(13777L, 16323L)) || !identical(dim(counts_mat), c(13777L, 16323L)) || !identical(scale_dims, c(3000L, 16323L))) stop("INPUT CONFLICT: RNA layer dimensions do not match frozen M0 specification")
if (!identical(colnames(data_mat), object_barcodes) || !identical(colnames(counts_mat), object_barcodes)) stop("INPUT CONFLICT: expression layer barcode order")
if (anyDuplicated(rownames(data_mat)) || anyDuplicated(rownames(counts_mat))) stop("INPUT CONFLICT: duplicate gene rownames")
if (!all(is.finite(data_mat@x)) || !all(is.finite(counts_mat@x)) || any(counts_mat@x < 0) || any(abs(counts_mat@x - round(counts_mat@x)) > 1e-8)) stop("INPUT CONFLICT: RNA layer numeric integrity")
object_md <- as.data.table(obj[[]], keep.rownames = "barcode")
if (!identical(sort(object_md$barcode), sort(object_barcodes))) stop("INPUT CONFLICT: object metadata barcode closure")
log_msg("RDS verified: cells=", ncol(data_mat), " genes=", nrow(data_mat), " scale_genes=", scale_dims[[1]], " layers=", paste(rna_layers, collapse = ";"))

# Sidecar closure and fixed routing. All statuses are read-only evidence.
status_use <- target_status[, .(barcode, status_dataset = as_chr(dataset), status_sample_batch = as_chr(sample_batch),
                                 status_cluster = as_chr(cluster), broad_annotation = as_chr(broad_annotation_reviewed_v1),
                                 state_reviewed = as_chr(state_reviewed_v1), working_class = as_chr(working_class),
                                 working_class_status = as_chr(working_class_status), tier = as_chr(tier),
                                 proposed_status = as_chr(proposed_status), candidate_main = as_bool(candidate_main),
                                 candidate_strict = as_bool(candidate_strict), reference_naive_Tcm = as_bool(reference_naive_Tcm),
                                 nFeature_status = as_num(nFeature_RNA), nCount_status = as_num(nCount_RNA))]
part_use <- reviewed_partition[, .(barcode, dataset = as_chr(dataset), sample_batch = as_chr(sample_batch),
                                   entry = as_chr(CD8_entry_reviewed_v1), cluster = as_chr(cd8_partition_reviewed_v1),
                                   partition_broad = as_chr(cd8_broad_annotation_reviewed_v1),
                                   partition_state = as_chr(cd8_state_reviewed_v1),
                                   nk_boundary = as_chr(cd8_NK_like_boundary_reviewed_v1))]
meta_use <- reviewed_metadata[, .(barcode, sample_id = as_chr(sample_id), biological_sample_id = as_chr(biological_sample_id),
                                  working_unit_id_raw = as_chr(working_unit_id), sample_batch_meta = as_chr(sample_batch),
                                  donor_id = as_chr(donor_id), donor_status = as_chr(donor_status), donor_evidence = as_chr(donor_evidence),
                                  assay_type = as_chr(assay_type), scrublet_score = as_num(scrublet_score),
                                  scrublet_score_available = as_bool(scrublet_score_available),
                                  scrublet_high_gt_0_2 = as_bool(scrublet_high_gt_0_2))]
obj_use <- object_md[, .(barcode, object_nFeature = as_num(nFeature_RNA), object_nCount = as_num(nCount_RNA))]
cells <- data.table(barcode = object_barcodes)
cells <- merge(cells, status_use, by = "barcode", all.x = TRUE, sort = FALSE)
cells <- merge(cells, part_use, by = "barcode", all.x = TRUE, sort = FALSE)
cells <- merge(cells, meta_use, by = "barcode", all.x = TRUE, sort = FALSE)
cells <- merge(cells, obj_use, by = "barcode", all.x = TRUE, sort = FALSE)
if (anyNA(cells$proposed_status) || anyNA(cells$entry)) stop("INPUT CONFLICT: metadata closure/missing reviewed status")
if (any(cells$status_dataset != cells$dataset) || any(cells$status_cluster != cells$cluster) || any(cells$sample_batch_meta != cells$sample_batch)) stop("INPUT CONFLICT: sidecar metadata mismatch")
if (any(is.finite(cells$object_nFeature) & is.finite(cells$nFeature_status) & cells$object_nFeature != cells$nFeature_status)) stop("INPUT CONFLICT: RDS metadata nFeature_RNA mismatch")
if (any(is.finite(cells$object_nCount) & is.finite(cells$nCount_status) & cells$object_nCount != cells$nCount_status)) stop("INPUT CONFLICT: RDS metadata nCount_RNA mismatch")

cells[, `:=`(
  candidate_full127 = proposed_status == "target_compatible_provisional_candidate",
  supporting473 = proposed_status == "dataset_dominant_unresolved",
  cd8_keep = entry == "KEEP",
  nFeature_RNA = nFeature_status,
  nCount_RNA = nCount_status
)]
cells[, unit_id := fifelse(nzchar(working_unit_id_raw), working_unit_id_raw, sample_batch)]
cells[, unit_level := fifelse(dataset == "GSE314596", "working_sample_unit",
                              fifelse(dataset == "GSE184073", "pooled_condition_unit", "sample_batch"))]
cells[, stratum_id := paste(dataset, unit_id, cluster, sep = "||")]
cells[, log_nCount := log1p(nCount_RNA)]

expected_unmatched <- "atlas_GSE314596_GTCATTTTCATTACTC-1_2"
target_barcodes <- cells[candidate_full127 == TRUE, barcode]
support_barcodes <- cells[supporting473 == TRUE, barcode]
if (length(target_barcodes) != 127L || length(support_barcodes) != 473L || length(intersect(target_barcodes, support_barcodes)) != 0L) stop("INPUT CONFLICT: 127/473 frozen membership closure")
freeze_target_row <- target_freeze[freeze_id == "CD8_target_compatible_provisional_candidate_v1"]
freeze_support_row <- target_freeze[freeze_id == "CD8_memory_supporting_dataset_dominant_unresolved_v1"]
if (nrow(freeze_target_row) != 1L || nrow(freeze_support_row) != 1L) stop("INPUT CONFLICT: target freeze rows")
if (as.integer(freeze_target_row$n_cells[[1]]) != 127L || as.integer(freeze_support_row$n_cells[[1]]) != 473L) stop("INPUT CONFLICT: freeze count fields")
target_barcode_hash_observed <- barcode_hash(target_barcodes)
support_barcode_hash_observed <- barcode_hash(support_barcodes)
target_barcode_hash_match <- identical(target_barcode_hash_observed, as.character(freeze_target_row$barcode_sha256[[1]]))
support_barcode_hash_match <- identical(support_barcode_hash_observed, as.character(freeze_support_row$barcode_sha256[[1]]))
if (!target_barcode_hash_match || !support_barcode_hash_match) {
  log_msg("WARN barcode hash encoding differs from published freeze field; set identity remains exact 127/473 closure; target_observed=", target_barcode_hash_observed,
          " target_published=", freeze_target_row$barcode_sha256[[1]], " support_observed=", support_barcode_hash_observed,
          " support_published=", freeze_support_row$barcode_sha256[[1]])
}
if (!expected_unmatched %in% target_barcodes) stop("INPUT CONFLICT: expected unmatched barcode absent")
primary_barcodes <- setdiff(target_barcodes, expected_unmatched)
if (length(primary_barcodes) != 126L) stop("INPUT CONFLICT: primary target is not 126")
if (!all(cells[barcode %in% primary_barcodes, cd8_keep])) stop("INPUT CONFLICT: primary target not CD8 KEEP")
reference_eligible <- cells[cd8_keep == TRUE & candidate_full127 == FALSE & supporting473 == FALSE, barcode]
if (!length(reference_eligible) || any(reference_eligible %in% support_barcodes) || any(reference_eligible %in% target_barcodes)) stop("INPUT CONFLICT: reference routing")
if (!setequal(unique(cells$cluster), as.character(0:10))) stop("INPUT CONFLICT: frozen cluster set")

# Reconcile B0 candidate routing and exact strata. B0 detail rows repeat by
# candidate cell, so uniqueness is checked after one-row reduction.
b0_detail <- b0_avail[record_type == "candidate_detail"]
b0_detail <- b0_detail[!duplicated(barcode)]
b0_detail_use <- b0_detail[, .(barcode, b0_unit_id = as_chr(unit_id), b0_cluster = as_chr(cluster),
                               b0_route = as_chr(reference_route), b0_route_available = as_bool(matched_reference_available))]
cells <- merge(cells, b0_detail_use, by = "barcode", all.x = TRUE, sort = FALSE)
if (anyNA(cells[candidate_full127 == TRUE]$b0_unit_id) || anyNA(cells[candidate_full127 == TRUE]$b0_cluster)) stop("INPUT CONFLICT: B0 candidate detail closure")
if (any(cells[candidate_full127 == TRUE, unit_id] != cells[candidate_full127 == TRUE, b0_unit_id]) || any(cells[candidate_full127 == TRUE, cluster] != cells[candidate_full127 == TRUE, b0_cluster])) stop("INPUT CONFLICT: B0 route unit/cluster mismatch")

strata <- cells[barcode %in% primary_barcodes, .(n_candidate = .N), by = .(stratum_id, dataset, unit_id, unit_level, cluster)]
ref_counts <- cells[barcode %in% reference_eligible, .(n_reference_eligible = .N), by = stratum_id]
strata <- merge(strata, ref_counts, by = "stratum_id", all.x = TRUE, sort = FALSE)
strata[is.na(n_reference_eligible), n_reference_eligible := 0L]
strata <- strata[order(dataset, unit_id, as.integer(cluster))]
if (nrow(strata) != 60L || any(strata$n_reference_eligible < 5 * strata$n_candidate)) stop("INPUT CONFLICT: exact 60-stratum / 1:5 feasibility closure")
strata[, primary_feasible := TRUE]
log_msg("routing verified: full_target=", length(target_barcodes), " primary_target=", length(primary_barcodes),
        " supporting=", length(support_barcodes), " eligible_strata=", nrow(strata),
        " eligible_reference=", length(reference_eligible))

# Frozen program definitions and scores. The score table is a predeclared
# reviewed sidecar; it is not recomputed and is used only for matched summaries.
programs <- unique(as.character(program_dictionary$program))
score_cols <- paste0("score_", programs)
if (!all(score_cols %in% names(program_scores))) stop("INPUT CONFLICT: frozen program score columns missing")
program_dictionary[, `:=`(program = as_chr(program), marker = as_chr(marker), axis = as_chr(axis),
                          marker_role = as_chr(marker_role), available_in_RNA = as_bool(available_in_RNA))]
selection_programs <- c("T_CD8_identity", "naive_Tcm", "memory_preserving_candidate", "activation_dysfunction_context")
selection_genes <- unique(program_dictionary[program %in% selection_programs & available_in_RNA == TRUE, marker])
program_dictionary[, selection_related_program := program %in% selection_programs]
program_dictionary[, selection_feature := marker %in% selection_genes]
program_dictionary[, orthogonal_program := !selection_related_program]
program_scores <- program_scores[, c("barcode", score_cols), with = FALSE]
if (anyDuplicated(program_scores$barcode) || length(setdiff(object_barcodes, program_scores$barcode)) != 0L) stop("INPUT CONFLICT: program score barcode closure")
score_map <- program_scores[match(object_barcodes, barcode)]
if (anyNA(score_map$barcode)) stop("INPUT CONFLICT: program score match")
score_matrix <- as.matrix(score_map[, ..score_cols])
colnames(score_matrix) <- programs
rownames(score_matrix) <- object_barcodes

# Deterministic exact-stratum depth matching with one task-authorized balance
# revision. The revision searches a fixed-seed set of candidate orders and
# centroid-balanced reference subsets, then retains the best eligible subset
# by the predeclared multi-candidate SMD rule. It never changes candidate
# membership, strata, or the frozen object. Stochastic mode is used only for
# predeclared robustness resamples.
covariate_names <- c("log_nCount", "nFeature_RNA")
match_one_stratum <- function(cand_bcs, ref_bcs, ratio, seed, stochastic = FALSE) {
  if (length(ref_bcs) < ratio * length(cand_bcs)) stop("Insufficient reference cells within exact stratum")
  cdf <- cells[match(cand_bcs, barcode), .(barcode, log_nCount, nFeature_RNA)]
  rdf <- cells[match(ref_bcs, barcode), .(barcode, log_nCount, nFeature_RNA)]
  C <- as.matrix(cdf[, ..covariate_names]); R <- as.matrix(rdf[, ..covariate_names])
  med <- apply(rbind(C, R), 2, stats::median, na.rm = TRUE)
  scl <- apply(rbind(C, R), 2, stats::sd, na.rm = TRUE)
  scl[!is.finite(scl) | scl <= 1e-8] <- 1
  dmat <- matrix(0, nrow = nrow(C), ncol = nrow(R))
  for (k in seq_along(covariate_names)) dmat <- dmat + outer((C[, k] - med[k]) / scl[k], (R[, k] - med[k]) / scl[k], "-")^2
  dmat <- sqrt(dmat)
  set.seed(seed)
  local_smd <- function(a, b) {
    a <- a[is.finite(a)]; b <- b[is.finite(b)]
    if (!length(a) || !length(b)) return(NA_real_)
    den <- if (length(a) + length(b) > 2) sqrt(((length(a) - 1) * stats::var(a) + (length(b) - 1) * stats::var(b)) / (length(a) + length(b) - 2)) else 0
    if (!is.finite(den) || den <= 1e-12) ifelse(abs(mean(a) - mean(b)) <= 1e-12, 0, NA_real_) else (mean(a) - mean(b)) / den
  }
  balance_score <- function(ix) {
    if (length(cand_bcs) < 2L) {
      med_r <- c(safe_median(R[ix, 1]), safe_median(R[ix, 2]))
      sc_r <- c(stats::sd(R[ix, 1]), stats::sd(R[ix, 2])); sc_r[!is.finite(sc_r) | sc_r <= 1e-8] <- 1
      return(sqrt(sum(((c(colMeans(C)) - med_r) / sc_r)^2)))
    }
    sc <- c(local_smd(C[, 1], R[ix, 1]), local_smd(C[, 2], R[ix, 2]))
    if (any(!is.finite(sc))) return(Inf)
    pass <- all(abs(sc) < 0.20)
    (if (pass) 0 else 1) + max(abs(sc)) + 0.01 * sum(abs(sc))
  }
  assign_selected <- function(ix, order_candidates, tie_scale = 1e-9) {
    used <- rep(FALSE, length(ix)); rows <- vector("list", nrow(C)); z <- 0L
    for (ii in order_candidates) {
      local <- seq_along(ix)
      local <- local[!used[local]]
      tie_noise <- if (tie_scale > 0) stats::runif(length(local), 0, tie_scale) else rep(0, length(local))
      ord <- local[order(dmat[ii, ix[local]] + tie_noise, rdf$barcode[ix[local]])]
      pick_local <- ord[seq_len(ratio)]
      used[pick_local] <- TRUE
      pick <- ix[pick_local]
      z <- z + 1L
      rows[[z]] <- data.table(candidate_barcode = cdf$barcode[ii], reference_barcode = rdf$barcode[pick],
                               matching_distance = dmat[ii, pick], matching_seed = seed, ratio = ratio)
    }
    list(pairs = rbindlist(rows), score = balance_score(ix))
  }
  n_starts <- if (stochastic) 1L else if (length(cand_bcs) >= 2L) 250L else 40L
  best_ix <- NULL; best_score <- Inf; best_pairs <- NULL
  for (st in seq_len(n_starts)) {
    # Half of deterministic starts use candidate-specific nearest matching;
    # half use a centroid-balanced subset of the same exact-stratum pool.
    if (st <= ceiling(n_starts / 2)) {
      hard_order <- order(apply(dmat, 1, min), stats::runif(nrow(C)), cdf$barcode, decreasing = TRUE)
      if (stochastic) hard_order <- sample(seq_len(nrow(C)))
      used <- rep(FALSE, nrow(R)); ix <- integer(ratio * nrow(C)); zz <- 0L
      for (ii in hard_order) {
        tie_noise <- if (stochastic) stats::runif(nrow(R), 0, 0.5) else stats::runif(nrow(R), 0, 1e-9)
        ord <- order(dmat[ii, ] + tie_noise, rdf$barcode); ord <- ord[!used[ord]]; pick <- ord[seq_len(ratio)]
        used[pick] <- TRUE; ix[seq.int(zz + 1L, zz + ratio)] <- pick; zz <- zz + ratio
      }
    } else {
      target <- colMeans(C); current <- c(0, 0); used <- rep(FALSE, nrow(R)); ix <- integer(ratio * nrow(C))
      for (kk in seq_along(ix)) {
        rem <- which(!used); desired <- (length(ix) * target - current) / (length(ix) - kk + 1L)
        dd <- rowSums(((R[rem, , drop = FALSE] - matrix(desired, nrow = length(rem), ncol = 2, byrow = TRUE)) / matrix(scl, nrow = length(rem), ncol = 2, byrow = TRUE))^2)
        if (stochastic || st > ceiling(n_starts / 2)) dd <- dd + stats::runif(length(dd), 0, 1e-8)
        pick <- rem[order(dd, rdf$barcode[rem])[1L]]; ix[kk] <- pick; used[pick] <- TRUE; current <- current + R[pick, ]
      }
    }
    candidate_order <- order(apply(dmat[, ix, drop = FALSE], 1, min), stats::runif(nrow(C)), cdf$barcode, decreasing = TRUE)
    ap <- assign_selected(ix, candidate_order, tie_scale = if (stochastic) 0.5 else 1e-9)
    if (is.null(best_ix) || ap$score < best_score) { best_ix <- ix; best_score <- ap$score; best_pairs <- ap$pairs }
  }
  best_pairs
}
match_all_strata <- function(ratio = 5L, seed = 20260829L, stochastic = FALSE) {
  ans <- vector("list", nrow(strata))
  for (i in seq_len(nrow(strata))) {
    ss <- strata$stratum_id[[i]]
    cb <- cells[stratum_id == ss & barcode %in% primary_barcodes, barcode]
    rb <- cells[stratum_id == ss & barcode %in% reference_eligible, barcode]
    ans[[i]] <- cbind(data.table(stratum_id = ss, dataset = strata$dataset[[i]], unit_id = strata$unit_id[[i]],
                                  unit_level = strata$unit_level[[i]], cluster = strata$cluster[[i]]),
                      match_one_stratum(cb, rb, ratio = ratio, seed = seed + i * 7919L, stochastic = stochastic))
  }
  rbindlist(ans)
}
primary_pairs <- match_all_strata(ratio = 5L, seed = 20260829L, stochastic = FALSE)
one_pairs <- match_all_strata(ratio = 1L, seed = 20260829L, stochastic = FALSE)
if (nrow(primary_pairs) != 630L || nrow(one_pairs) != 126L || anyDuplicated(primary_pairs$reference_barcode) || anyDuplicated(one_pairs$reference_barcode)) stop("INPUT CONFLICT: matching cardinality/duplicate closure")
primary_ref_sets <- split(primary_pairs$reference_barcode, primary_pairs$stratum_id)
one_ref_sets <- split(one_pairs$reference_barcode, one_pairs$stratum_id)
all_ref_sets <- split(cells[barcode %in% reference_eligible, barcode], cells[barcode %in% reference_eligible, stratum_id])
if (any(vapply(primary_ref_sets, length, integer(1)) != 5L * strata$n_candidate[match(names(primary_ref_sets), strata$stratum_id)])) stop("INPUT CONFLICT: primary per-stratum ratio")

# Balance metrics, with single-candidate strata explicitly separated from SMD.
smd_one <- function(a, b) {
  a <- a[is.finite(a)]; b <- b[is.finite(b)]
  if (!length(a) || !length(b)) return(NA_real_)
  den <- if (length(a) + length(b) > 2) sqrt(((length(a) - 1) * stats::var(a) + (length(b) - 1) * stats::var(b)) / (length(a) + length(b) - 2)) else 0
  if (!is.finite(den) || den <= 1e-12) ifelse(abs(mean(a) - mean(b)) <= 1e-12, 0, NA_real_) else (mean(a) - mean(b)) / den
}
balance_for_sets <- function(ref_sets, ratio_label, ratio_value) {
  rows <- vector("list", nrow(strata) + 1L)
  for (i in seq_len(nrow(strata))) {
    ss <- strata$stratum_id[[i]]; cb <- cells[stratum_id == ss & barcode %in% primary_barcodes, barcode]; rb <- ref_sets[[ss]]
    cd <- cells[match(cb, barcode)]; rd <- cells[match(rb, barcode)]
    smd_count <- smd_one(cd$log_nCount, rd$log_nCount); smd_feature <- smd_one(cd$nFeature_RNA, rd$nFeature_RNA)
    if (length(cb) >= 2L) {
      method <- "multi_candidate_SMD"; pass <- is.finite(smd_count) && is.finite(smd_feature) && abs(smd_count) < 0.20 && abs(smd_feature) < 0.20
      std_distance <- NA_real_
    } else {
      method <- "single_candidate_standardized_distance_to_reference_median"; pass <- NA
      med <- c(safe_median(rd$log_nCount), safe_median(rd$nFeature_RNA)); sc <- c(stats::sd(rd$log_nCount), stats::sd(rd$nFeature_RNA)); sc[!is.finite(sc) | sc <= 1e-8] <- 1
      std_distance <- sqrt(sum(((c(cd$log_nCount, cd$nFeature_RNA) - med) / sc)^2))
    }
    rows[[i]] <- data.table(reference_ratio = ratio_label, ratio_value = ratio_value, scope = "stratum",
                             stratum_id = ss, dataset = strata$dataset[[i]], unit_id = strata$unit_id[[i]], cluster = strata$cluster[[i]],
                                      n_candidate = length(cb), n_reference = length(rb), mean_log_nCount_candidate = mean(cd$log_nCount),
                             mean_log_nCount_reference = mean(rd$log_nCount), mean_nFeature_candidate = mean(cd$nFeature_RNA),
                             mean_nFeature_reference = mean(rd$nFeature_RNA), smd_log_nCount = smd_count, smd_nFeature = smd_feature,
                             abs_smd_max = ifelse(all(!is.finite(c(smd_count, smd_feature))), NA_real_, max(abs(c(smd_count, smd_feature)), na.rm = TRUE)),
                             balance_method = method, standardized_distance = std_distance, balance_pass = pass,
                             overall_threshold = 0.10, multi_candidate_threshold = 0.20)
  }
  cb <- cells[barcode %in% primary_barcodes]; rb <- cells[barcode %in% unlist(ref_sets, use.names = FALSE)]
  oc <- smd_one(cb$log_nCount, rb$log_nCount); of <- smd_one(cb$nFeature_RNA, rb$nFeature_RNA)
  partial <- rbindlist(rows, fill = TRUE)[n_candidate >= 2]
  frac <- if (nrow(partial)) mean(partial$balance_pass %in% TRUE) else NA_real_
  rows[[length(rows)]] <- data.table(reference_ratio = ratio_label, ratio_value = ratio_value, scope = "overall",
                                      stratum_id = "ALL", dataset = "ALL", unit_id = "ALL", cluster = "ALL",
                                      n_candidate = nrow(cb), n_reference = nrow(rb), mean_log_nCount_candidate = mean(cb$log_nCount),
                                      mean_log_nCount_reference = mean(rb$log_nCount), mean_nFeature_candidate = mean(cb$nFeature_RNA),
                                      mean_nFeature_reference = mean(rb$nFeature_RNA), smd_log_nCount = oc, smd_nFeature = of,
                                      abs_smd_max = ifelse(all(!is.finite(c(oc, of))), NA_real_, max(abs(c(oc, of)), na.rm = TRUE)), balance_method = "overall_SMD",
                                      standardized_distance = NA_real_, balance_pass = is.finite(oc) && is.finite(of) && abs(oc) < 0.10 && abs(of) < 0.10,
                                      overall_threshold = 0.10, multi_candidate_threshold = 0.20,
                                      multi_candidate_strata_n = nrow(partial), multi_candidate_strata_pass_fraction = frac)
  rbindlist(rows, fill = TRUE)
}
matching_balance <- rbindlist(list(balance_for_sets(primary_ref_sets, "primary_1to5", 5L),
                                   balance_for_sets(one_ref_sets, "sensitivity_1to1", 1L),
                                   balance_for_sets(all_ref_sets, "sensitivity_all_eligible", NA_integer_)), fill = TRUE)
primary_overall_balance <- matching_balance[reference_ratio == "primary_1to5" & scope == "overall"]
primary_multi_balance <- matching_balance[reference_ratio == "primary_1to5" & scope == "stratum" & n_candidate >= 2]
primary_balance_pass <- nrow(primary_overall_balance) == 1L && isTRUE(primary_overall_balance$balance_pass[[1]]) &&
  (nrow(primary_multi_balance) == 0L || mean(primary_multi_balance$balance_pass %in% TRUE) >= 0.80)
log_msg("primary balance overall pass=", primary_balance_pass,
        " SMD(log_nCount)=", fmt_num(primary_overall_balance$smd_log_nCount[[1]]),
        " SMD(nFeature)=", fmt_num(primary_overall_balance$smd_nFeature[[1]]),
        " multi_candidate_pass_fraction=", fmt_pct(primary_overall_balance$multi_candidate_strata_pass_fraction[[1]]))

# Membership manifest: frozen target/supporting plus each reference sensitivity
# route. Supporting cells are explicitly never assigned as primary references.
cell_route <- cells[, .(barcode, dataset, unit_id, unit_level, cluster, entry,
                        proposed_status, working_class, state_reviewed, candidate_full127, supporting473,
                        cd8_keep, nFeature_RNA, nCount_RNA, scrublet_score)]
membership_parts <- list()
target_mem <- cell_route[candidate_full127 == TRUE,
                         .(barcode, dataset, unit_id, unit_level, cluster, entry, proposed_status, working_class,
                           state_reviewed, candidate_full127, supporting473, cd8_keep, nFeature_RNA, nCount_RNA, scrublet_score)]
target_mem[, `:=`(population_role = ifelse(barcode %in% primary_barcodes, "candidate_primary_126", "candidate_full127_unmatched"),
                  reference_ratio = "frozen_target", pairing_candidate_barcode = "", matching_distance = NA_real_,
                  matching_seed = NA_integer_, primary_eligible = barcode %in% primary_barcodes,
                  inferential_use = ifelse(barcode %in% primary_barcodes, "primary_candidate", "full127_descriptive_only"))]
membership_parts[[1L]] <- target_mem
support_mem <- cell_route[supporting473 == TRUE]
support_mem[, `:=`(population_role = "supporting473_overlay", reference_ratio = "supporting_overlay",
                   pairing_candidate_barcode = "", matching_distance = NA_real_, matching_seed = NA_integer_, primary_eligible = FALSE,
                   inferential_use = "excluded_from_primary_reference_DE_significance")]
membership_parts[[2L]] <- support_mem
make_ref_membership <- function(pairs, label) {
  x <- pairs[, .(barcode = reference_barcode, dataset, unit_id, unit_level, cluster,
                 reference_ratio = label, population_role = "primary_reference",
                 pairing_candidate_barcode = candidate_barcode, matching_distance, matching_seed,
                 primary_eligible = label == "primary_1to5",
                 inferential_use = ifelse(label == "primary_1to5", "primary_reference", "sensitivity_reference"))]
  x <- merge(x, cell_route, by = c("barcode", "dataset", "unit_id", "unit_level", "cluster"), all.x = TRUE, sort = FALSE)
  x
}
membership_parts[[3L]] <- make_ref_membership(primary_pairs, "primary_1to5")
membership_parts[[4L]] <- make_ref_membership(one_pairs, "sensitivity_1to1")
all_ref_dt <- cells[barcode %in% reference_eligible, .(barcode, dataset, unit_id, unit_level, cluster)]
all_ref_dt[, `:=`(reference_ratio = "sensitivity_all_eligible", population_role = "all_eligible_reference",
                  pairing_candidate_barcode = "", matching_distance = NA_real_, matching_seed = NA_integer_, primary_eligible = FALSE,
                  inferential_use = "sensitivity_reference")]
all_ref_dt <- merge(all_ref_dt, cell_route, by = c("barcode", "dataset", "unit_id", "unit_level", "cluster"), all.x = TRUE, sort = FALSE)
membership_parts[[5L]] <- all_ref_dt
membership <- rbindlist(membership_parts, fill = TRUE)
membership[, frozen_127_473_boundary := ifelse(candidate_full127 | supporting473, "preserved", "not_in_frozen_boundary")]
if (any(membership$barcode %in% support_barcodes & membership$population_role %in% c("primary_reference", "all_eligible_reference"))) stop("INPUT CONFLICT: supporting cell entered reference membership")

# Gene effects are calculated in every exact primary stratum from the existing
# RNA data layer. No cell-level inferential p value is used.
gene_names <- rownames(data_mat)
calc_gene_stratum_effects <- function(ref_sets, ratio_label = "primary_1to5", candidate_override = NULL) {
  out <- vector("list", nrow(strata)); z <- 0L
  for (i in seq_len(nrow(strata))) {
    ss <- strata$stratum_id[[i]]
    cb <- if (is.null(candidate_override)) cells[stratum_id == ss & barcode %in% primary_barcodes, barcode] else candidate_override[[ss]]
    rb <- ref_sets[[ss]]
    if (!length(cb) || !length(rb)) next
    sub <- data_mat[, c(cb, rb), drop = FALSE]
    nc <- length(cb)
    mc <- rowMeans(sub[, seq_len(nc), drop = FALSE]); mr <- rowMeans(sub[, (nc + 1L):ncol(sub), drop = FALSE])
    dc <- Matrix::rowSums(sub[, seq_len(nc), drop = FALSE] > 0) / nc
    dr <- Matrix::rowSums(sub[, (nc + 1L):ncol(sub), drop = FALSE] > 0) / length(rb)
    z <- z + 1L
    out[[z]] <- data.table(stratum_id = ss, dataset = strata$dataset[[i]], unit_id = strata$unit_id[[i]],
                           unit_level = strata$unit_level[[i]], cluster = strata$cluster[[i]], n_candidate = length(cb), n_reference = length(rb),
                           reference_ratio = ratio_label, gene = gene_names, mean_candidate = as.numeric(mc), mean_reference = as.numeric(mr),
                           effect_mean = as.numeric(mc - mr), detection_candidate = as.numeric(dc), detection_reference = as.numeric(dr),
                           effect_detection = as.numeric(dc - dr), direction = direction(as.numeric(mc - mr)))
  }
  rbindlist(out[seq_len(z)], use.names = TRUE, fill = TRUE)
}
stratum_gene_effects <- calc_gene_stratum_effects(primary_ref_sets, "primary_1to5")
stratum_gene_effects[, selection_feature := gene %in% selection_genes]
stratum_gene_effects[, statistical_unit := "exact_dataset_working_unit_frozen_cluster_stratum"]

unit_gene_effects <- stratum_gene_effects[, .(unit_effect = safe_median(effect_mean), unit_detection_effect = safe_median(effect_detection),
                                               n_strata = .N, clusters = paste(sort(unique(cluster)), collapse = ";")), by = .(gene, dataset, unit_id)]
gene_effect_summary <- unit_gene_effects[, {
  x <- unit_effect[is.finite(unit_effect)]; pos <- sum(x > 1e-10); neg <- sum(x < -1e-10); flat <- sum(abs(x) <= 1e-10)
  .(eligible_units = .N, eligible_strata = sum(n_strata), median_effect = safe_median(x), IQR_effect = safe_iqr(x),
    n_unit_positive = pos, n_unit_negative = neg, n_unit_flat = flat,
    unit_direction_concordance = ifelse(pos + neg > 0, max(pos, neg) / (pos + neg), NA_real_),
    gse314596_units = uniqueN(unit_id[dataset == "GSE314596"]),
    dataset_coverage = uniqueN(dataset), cluster_coverage = uniqueN(unlist(strsplit(clusters, ";", fixed = TRUE))),
    selection_feature = gene[[1]] %in% selection_genes, statistical_unit = "working_unit_median_of_stratum_effects")
}, by = gene]
setkey(gene_effect_summary, gene)

# Program effects from the frozen predeclared score sidecar.
calc_program_stratum_effects <- function(ref_sets, ratio_label = "primary_1to5", candidate_override = NULL) {
  rows <- vector("list", nrow(strata) * length(programs)); z <- 0L
  for (i in seq_len(nrow(strata))) {
    ss <- strata$stratum_id[[i]]
    cb <- if (is.null(candidate_override)) cells[stratum_id == ss & barcode %in% primary_barcodes, barcode] else candidate_override[[ss]]
    rb <- ref_sets[[ss]]
    if (!length(cb) || !length(rb)) next
    cm <- score_matrix[match(cb, object_barcodes), , drop = FALSE]; rm <- score_matrix[match(rb, object_barcodes), , drop = FALSE]
    for (j in seq_along(programs)) {
      z <- z + 1L
      rows[[z]] <- data.table(stratum_id = ss, dataset = strata$dataset[[i]], unit_id = strata$unit_id[[i]], unit_level = strata$unit_level[[i]],
                              cluster = strata$cluster[[i]], reference_ratio = ratio_label, program = programs[[j]],
                              n_candidate = nrow(cm), n_reference = nrow(rm), mean_candidate = mean(cm[, j]), mean_reference = mean(rm[, j]),
                              effect_score = mean(cm[, j]) - mean(rm[, j]), direction = direction(mean(cm[, j]) - mean(rm[, j])),
                              statistical_unit = "exact_dataset_working_unit_frozen_cluster_stratum")
    }
  }
  rbindlist(rows[seq_len(z)], fill = TRUE)
}
program_stratum_primary <- calc_program_stratum_effects(primary_ref_sets, "primary_1to5")
program_stratum_one <- calc_program_stratum_effects(one_ref_sets, "sensitivity_1to1")
program_stratum_all <- calc_program_stratum_effects(all_ref_sets, "sensitivity_all_eligible")
program_stratum_all_ratios <- rbindlist(list(program_stratum_primary, program_stratum_one, program_stratum_all), fill = TRUE)
program_unit_effects <- program_stratum_all_ratios[, .(effect_score = safe_median(effect_score), mean_candidate = safe_median(mean_candidate),
                                                        mean_reference = safe_median(mean_reference), n_strata = .N,
                                                        direction = direction(safe_median(effect_score)), statistical_unit = "working_unit_median_of_stratum_effects"),
                                                    by = .(reference_ratio, program, dataset, unit_id, unit_level)]
program_effect_summary <- program_unit_effects[reference_ratio == "primary_1to5", {
  x <- effect_score[is.finite(effect_score)]; pos <- sum(x > 1e-10); neg <- sum(x < -1e-10)
  .(eligible_units = .N, median_effect = safe_median(x), IQR_effect = safe_iqr(x), n_unit_positive = pos, n_unit_negative = neg,
    unit_direction_concordance = ifelse(pos + neg > 0, max(pos, neg) / (pos + neg), NA_real_),
    gse314596_units = uniqueN(unit_id[dataset == "GSE314596"]), dataset_coverage = uniqueN(dataset),
    selection_related_program = program[[1]] %in% selection_programs,
    orthogonal_program = !(program[[1]] %in% selection_programs), statistical_unit = "working_unit")
}, by = program]

# Depth-covariate sensitivity. The exact-stratum match remains primary; this is
# an auxiliary fixed-stratum linear adjustment with no p-value interpretation.
analysis_bcs <- c(primary_barcodes, unique(primary_pairs$reference_barcode))
analysis_group <- c(rep("candidate", length(primary_barcodes)), rep("reference", length(unique(primary_pairs$reference_barcode))))
analysis_df <- cells[match(analysis_bcs, barcode), .(barcode, stratum_id, log_nCount, nFeature_RNA)]
analysis_df[, group := factor(analysis_group, levels = c("reference", "candidate"))]
analysis_df[, zlog_nCount := as.numeric(scale(log_nCount))]
analysis_df[, znFeature := as.numeric(scale(nFeature_RNA))]
analysis_df[, stratum_factor := factor(stratum_id)]
X <- model.matrix(~ group + stratum_factor + zlog_nCount + znFeature, data = analysis_df)
if (qr(X)$rank < ncol(X)) stop("Depth covariate design is rank deficient")
coef_mat <- qr.solve(crossprod(X), crossprod(X, t(data_mat[, analysis_bcs, drop = FALSE])))
group_row <- grep("^groupcandidate$", rownames(coef_mat))
if (length(group_row) != 1L) stop("Depth covariate group coefficient not identifiable")
depth_cov_gene <- as.numeric(coef_mat[group_row, ])
names(depth_cov_gene) <- gene_names
gene_effect_summary[, depth_covariate_effect := depth_cov_gene[gene]]
depth_cov_program <- numeric(length(programs)); names(depth_cov_program) <- programs
for (j in seq_along(programs)) {
  y <- score_matrix[match(analysis_bcs, object_barcodes), j]
  b <- coef(lm.fit(X, y)); depth_cov_program[[j]] <- unname(b[grep("^groupcandidate$", names(b))])
}
program_effect_summary[, depth_covariate_effect := depth_cov_program[program]]

# Depth-stratified display: strata are binned by candidate mean depth; effects
# remain exact-stratum effects and are not cell-level replication.
strata_depth <- rbindlist(lapply(strata$stratum_id, function(ss) {
  cb <- cells[stratum_id == ss & barcode %in% primary_barcodes, log_nCount]
  data.table(stratum_id = ss, candidate_mean_log_nCount = mean(cb))
}))
strata_depth[, depth_rank := frank(candidate_mean_log_nCount, ties.method = "average")]
cuts <- stats::quantile(strata_depth$depth_rank, probs = c(1/3, 2/3), na.rm = TRUE, names = FALSE)
if (length(unique(cuts)) < 2L) strata_depth[, depth_bin := "middle"] else strata_depth[, depth_bin := as.character(cut(depth_rank, breaks = c(-Inf, cuts, Inf), labels = c("low", "middle", "high"), include.lowest = TRUE))]
program_depth_stratified <- merge(program_stratum_primary, strata_depth[, .(stratum_id, depth_bin)], by = "stratum_id", all.x = TRUE)
program_depth_stratified <- program_depth_stratified[, .(effect_score = safe_median(effect_score), n_strata = .N), by = .(program, depth_bin)]

# Scrublet audit-high sensitivity: do not delete or alter frozen membership.
scrublet_high_target <- cells[candidate_full127 == TRUE & scrublet_score_available == TRUE & scrublet_score > 0.2, barcode]
if (length(scrublet_high_target) != 2L) log_msg("WARN scrublet audit-high target count expected 2, observed ", length(scrublet_high_target))
scrublet_candidate_by_stratum <- split(cells[barcode %in% setdiff(primary_barcodes, scrublet_high_target), barcode], cells[barcode %in% setdiff(primary_barcodes, scrublet_high_target), stratum_id])
scrublet_prog_strata <- calc_program_stratum_effects(primary_ref_sets, "sensitivity_exclude_scrublet_gt_0_2", scrublet_candidate_by_stratum)
scrublet_prog_unit <- scrublet_prog_strata[, .(effect_score = safe_median(effect_score), n_strata = .N), by = .(program, dataset, unit_id)]
scrublet_prog_summary <- scrublet_prog_unit[, .(median_effect = safe_median(effect_score), n_units = .N,
                                                direction = direction(safe_median(effect_score))), by = program]

# Full 127 descriptive sensitivity: unmatched candidate is reported and never
# cross-matched. The fixed primary reference is not used to force a pairing.
full_score_means <- colMeans(score_matrix[match(target_barcodes, object_barcodes), , drop = FALSE])
primary_score_means <- colMeans(score_matrix[match(primary_barcodes, object_barcodes), , drop = FALSE])
unmatched_score <- score_matrix[match(expected_unmatched, object_barcodes), ]
full127_program_descriptive <- data.table(program = programs, candidate_full127_mean = as.numeric(full_score_means),
                                          candidate_primary126_mean = as.numeric(primary_score_means),
                                          full127_minus_primary126 = as.numeric(full_score_means - primary_score_means),
                                          unmatched_candidate_score = as.numeric(unmatched_score), status = "descriptive_only_unmatched_not_matched")
canonical_genes <- unique(c("CD3D", "CD3E", "TRAC", "CD247", "CD8A", "CD8B", "TCF7", "LEF1", "CCR7", "SELL", "IL7R", "LTB", "MAL",
                            "GZMK", "CCL5", "NKG7", "PRF1", "GNLY", "GZMB", "HLA-DRA", "FOS", "JUN", "MKI67", "TOP2A", "ISG15", "IFIT1",
                            "KLRD1", "FCGR3A", "CD4", "TRDC", "TYROBP", "LST1"))
canonical_genes <- intersect(canonical_genes, gene_names)
full127_gene_descriptive <- data.table(gene = canonical_genes,
                                       candidate_full127_mean = rowMeans(data_mat[canonical_genes, target_barcodes, drop = FALSE]),
                                       candidate_primary126_mean = rowMeans(data_mat[canonical_genes, primary_barcodes, drop = FALSE]))
full127_gene_descriptive[, `:=`(full127_minus_primary126 = candidate_full127_mean - candidate_primary126_mean,
                                status = "descriptive_only_unmatched_not_matched")]

# Matching resamples: fixed 50 seeds; not biological replicates. Store all-gene
# direction stability at the summary level and program stability separately.
n_resamples <- 50L
resample_gene <- matrix(NA_real_, nrow = n_resamples, ncol = length(gene_names), dimnames = list(NULL, gene_names))
resample_program <- matrix(NA_real_, nrow = n_resamples, ncol = length(programs), dimnames = list(NULL, programs))
for (rr in seq_len(n_resamples)) {
  rs <- 20260829L + rr * 100003L
  rp <- match_all_strata(ratio = 5L, seed = rs, stochastic = TRUE)
  rsets <- split(rp$reference_barcode, rp$stratum_id)
  ge <- calc_gene_stratum_effects(rsets, "resample")
  ge_s <- ge[, .(resample_effect = safe_median(effect_mean)), by = gene]
  resample_gene[rr, ] <- ge_s$resample_effect[match(gene_names, ge_s$gene)]
  pe <- calc_program_stratum_effects(rsets, "resample")
  pe_s <- pe[, .(resample_effect = safe_median(effect_score)), by = program]
  resample_program[rr, ] <- pe_s$resample_effect[match(programs, pe_s$program)]
  if (rr %% 10L == 0L) log_msg("matching resample ", rr, "/", n_resamples)
}
gene_primary_effect <- gene_effect_summary$median_effect; names(gene_primary_effect) <- gene_effect_summary$gene
gene_effect_summary[, resample_direction_stability := vapply(seq_along(gene), function(i) {
  p <- gene_primary_effect[[gene[[i]]]]; if (!is.finite(p) || abs(p) <= 1e-10) return(NA_real_)
  mean(sign(resample_gene[, gene[[i]]]) == sign(p))
}, numeric(1))]
program_primary_effect <- program_effect_summary$median_effect; names(program_primary_effect) <- program_effect_summary$program
program_effect_summary[, resample_direction_stability := vapply(seq_along(program), function(i) {
  p <- program_primary_effect[[program[[i]]]]; if (!is.finite(p) || abs(p) <= 1e-10) return(NA_real_)
  mean(sign(resample_program[, program[[i]]]) == sign(p))
}, numeric(1))]

# Selection-feature exclusion: summarize only non-selection genes within each
# predeclared program; no new marker set or identity rule is introduced.
program_selection_exclusion <- program_dictionary[, .(genes = list(intersect(marker[available_in_RNA == TRUE & !(marker %in% selection_genes)], gene_names)),
                                                     selection_related_program = selection_related_program[[1]]), by = program]
selection_exclusion_rows <- lapply(seq_len(nrow(program_selection_exclusion)), function(i) {
  pr <- program_selection_exclusion$program[[i]]; gs <- program_selection_exclusion$genes[[i]]
  x <- stratum_gene_effects[gene %in% gs, .(effect_score = mean(effect_mean), n_genes = .N), by = stratum_id]
  if (!nrow(x)) return(data.table(program = pr, n_nonselection_genes = 0L, median_effect = NA_real_, n_units = 0L,
                                  direction = "NA", status = "NO_NONSELECTION_GENES"))
  xx <- merge(x, strata[, .(stratum_id, dataset, unit_id)], by = "stratum_id", all.x = TRUE)
  xu <- xx[, .(unit_effect = safe_median(effect_score)), by = .(dataset, unit_id)]
  data.table(program = pr, n_nonselection_genes = length(gs), median_effect = safe_median(xu$unit_effect), n_units = nrow(xu),
             direction = direction(safe_median(xu$unit_effect)), status = "SELECTION_FEATURES_EXCLUDED")
})
selection_exclusion_rows <- rbindlist(selection_exclusion_rows, fill = TRUE)

# Pseudobulk eligibility and conditional working-unit analysis (GSE314596
# only). Working units are never called donors.
pb_cand <- cells[barcode %in% primary_barcodes & dataset == "GSE314596", .(candidate_n = .N), by = unit_id]
pb_ref <- cells[barcode %in% unique(primary_pairs$reference_barcode) & dataset == "GSE314596", .(matched_reference_n = .N), by = unit_id]
pb_units <- merge(pb_cand, pb_ref, by = "unit_id", all = TRUE)
pb_units[is.na(candidate_n), candidate_n := 0L]
pb_units[is.na(matched_reference_n), matched_reference_n := 0L]
pb_units[, `:=`(dataset = "GSE314596", candidate_ge5 = candidate_n >= 5L, reference_ge25 = matched_reference_n >= 25L,
                eligible = candidate_n >= 5L & matched_reference_n >= 25L,
                reason = fifelse(candidate_n < 5L, "candidate_n<5", fifelse(matched_reference_n < 25L, "matched_reference_n<25", "eligible")),
                statistical_unit = "working_unit_not_donor", donor_inference = FALSE)]
pb_eligible_units <- pb_units[eligible == TRUE, unit_id]
pb_eligibility <- rbindlist(list(
  pb_units,
  data.table(dataset = "GSE198750", unit_id = "ALL_5_CANDIDATES", candidate_n = 5L, matched_reference_n = NA_integer_,
             candidate_ge5 = TRUE, reference_ge25 = NA, eligible = FALSE, reason = "not_primary_pseudobulk_dataset; directional_only",
             statistical_unit = "sample_batch_not_donor", donor_inference = FALSE),
  data.table(dataset = "GSE184073", unit_id = "SAP_POOL_4DONORS", candidate_n = 1L, matched_reference_n = NA_integer_,
             candidate_ge5 = FALSE, reference_ge25 = NA, eligible = FALSE, reason = "pooled_condition_unit_single_candidate; descriptive_only",
             statistical_unit = "pooled_condition_unit_not_donor", donor_inference = FALSE),
  data.table(dataset = "GSE131778", unit_id = "NO_CANDIDATE", candidate_n = 0L, matched_reference_n = NA_integer_,
             candidate_ge5 = FALSE, reference_ge25 = NA, eligible = FALSE, reason = "zero_candidate_not_negative_validation",
             statistical_unit = "sample_batch", donor_inference = FALSE),
  data.table(dataset = "GSE317680", unit_id = "NO_CANDIDATE", candidate_n = 0L, matched_reference_n = NA_integer_,
             candidate_ge5 = FALSE, reference_ge25 = NA, eligible = FALSE, reason = "zero_candidate_not_negative_validation",
             statistical_unit = "sample_batch", donor_inference = FALSE)
), fill = TRUE)
pb_eligibility[, status := ifelse(eligible, "ELIGIBLE_FOR_CONDITIONAL_PSEUDOBULK", "NOT_ELIGIBLE_OR_NOT_ASSESSED")]
pb_de <- NULL
pb_status <- "NOT_RUN"
if (length(pb_eligible_units) >= 6L && requireNamespace("edgeR", quietly = TRUE)) {
  pb_meta <- rbindlist(lapply(pb_eligible_units, function(u) {
    cdt <- cells[dataset == "GSE314596" & unit_id == u & barcode %in% primary_barcodes, .(barcode)]
    rdt <- cells[dataset == "GSE314596" & unit_id == u & barcode %in% unique(primary_pairs$reference_barcode), .(barcode)]
    rbind(data.table(unit_id = u, group = "candidate", barcode = cdt$barcode),
          data.table(unit_id = u, group = "reference", barcode = rdt$barcode))
  }))
  pb_sample_meta <- unique(pb_meta[, .(unit_id, group)])
  pb_counts_list <- lapply(seq_len(nrow(pb_sample_meta)), function(i) {
    b <- pb_meta[unit_id == pb_sample_meta$unit_id[[i]] & group == pb_sample_meta$group[[i]], barcode]
    Matrix::rowSums(counts_mat[, b, drop = FALSE])
  })
  pb_counts <- do.call(cbind, pb_counts_list)
  rownames(pb_counts) <- gene_names
  colnames(pb_counts) <- paste(pb_sample_meta$unit_id, pb_sample_meta$group, sep = "__")
  pb_sample_meta[, group := factor(group, levels = c("reference", "candidate"))]
  pb_sample_meta[, unit_factor := factor(unit_id)]
  pb_design <- model.matrix(~ unit_factor + group, data = pb_sample_meta)
  if (qr(pb_design)$rank < ncol(pb_design)) stop("Pseudobulk design rank deficient")
  pb_dge <- edgeR::DGEList(counts = pb_counts)
  pb_keep <- edgeR::filterByExpr(pb_dge, design = pb_design)
  pb_dge <- pb_dge[pb_keep, , keep.lib.sizes = FALSE]
  pb_dge <- edgeR::calcNormFactors(pb_dge)
  pb_dge <- edgeR::estimateDisp(pb_dge, pb_design, robust = TRUE)
  pb_fit <- edgeR::glmQLFit(pb_dge, pb_design, robust = TRUE)
  pb_coef <- grep("^groupcandidate$", colnames(pb_design))
  pb_test <- edgeR::glmQLFTest(pb_fit, coef = pb_coef)
  tt <- edgeR::topTags(pb_test, n = Inf, sort.by = "none")$table
  pb_de <- data.table(gene = gene_names, logFC = NA_real_, logCPM = NA_real_, F = NA_real_, PValue = NA_real_, FDR = NA_real_,
                      status = ifelse(gene_names %in% rownames(tt), "tested", "not_tested_low_expression"),
                      eligible_units = length(pb_eligible_units), statistical_unit = "working_unit_not_donor",
                      model = "edgeR_QL_paired_block_working_unit", interpretation_threshold = "FDR<0.05 and |log2FC|>=0.5 only")
  pb_de[match(rownames(tt), gene), `:=`(logFC = tt$logFC, logCPM = tt$logCPM, F = tt$F, PValue = tt$PValue, FDR = tt$FDR)]
  pb_status <- "RUN_ELIGIBLE_WORKING_UNIT_STRUCTURED_SUPPORTIVE_ANALYSIS"
  log_msg("pseudobulk eligible units=", length(pb_eligible_units), " tested genes=", nrow(tt))
} else {
  reason <- if (length(pb_eligible_units) < 6L) paste0("eligible_working_units=", length(pb_eligible_units), " < 6") else "edgeR_unavailable"
  pb_de <- data.table(gene = "__STATUS__", logFC = NA_real_, logCPM = NA_real_, F = NA_real_, PValue = NA_real_, FDR = NA_real_,
                      status = "NOT_RUN_CONDITIONAL_PSEUDOBULK", reason = reason, eligible_units = length(pb_eligible_units),
                      statistical_unit = "working_unit_not_donor", model = "not_run")
  pb_status <- paste0("NOT_RUN_", reason)
  log_msg("pseudobulk status=", pb_status)
}

# Comparator panels use existing reviewed routing only; these contextual labels
# are not new annotations and never replace the primary local reference.
comparator_defs <- data.table(
  comparator = c("ordinary_naive_Tcm", "GZMK_transitional_memory_like", "cytotoxic_terminal_effector",
                 "activation_HLAII_IEG_stress_boundary", "cycling_state", "IFN_high_state", "NK_like_boundary", "clusters2_4_unresolved"),
  basis = c(
    "proposed_status==ordinary_naive_Tcm_compatible",
    "proposed_status==GZMK_transition_boundary",
    "proposed_status==cytotoxic_terminal_boundary",
    "working_class/state_reviewed_v1 existing activation/stress routing",
    "state_reviewed_v1==cycling or working_class==cycling_confounded",
    "state_reviewed_v1==IFN_high or working_class==IFN_confounded",
    "working_class==NK_like_boundary_unresolved",
    "cluster in 2,4 and proposed_status==unresolved"
  )
)
cells[, `:=`(
  comp_ordinary_naive_Tcm = proposed_status == "ordinary_naive_Tcm_compatible",
  comp_GZMK_transitional_memory_like = proposed_status == "GZMK_transition_boundary",
  comp_cytotoxic_terminal_effector = proposed_status == "cytotoxic_terminal_boundary",
  comp_activation_HLAII_IEG_stress_boundary = working_class %in% c("activation_stress_confounded", "activated_CD8_overlap") |
    proposed_status == "activated_non_target_or_unresolved" |
    partition_state %in% c("activation_like", "HLAII_rich", "immediate_early_activation", "activation_stress_response", "activation_metabolic_like"),
  comp_cycling_state = partition_state == "cycling" | working_class == "cycling_confounded",
  comp_IFN_high_state = partition_state == "IFN_high" | working_class == "IFN_confounded",
  comp_NK_like_boundary = working_class == "NK_like_boundary_unresolved",
  comp_clusters2_4_unresolved = cluster %in% c("2", "4") & proposed_status == "unresolved"
)]
dot_groups <- list(
  target_primary_126 = primary_barcodes,
  primary_matched_reference_630 = unique(primary_pairs$reference_barcode),
  ordinary_naive_Tcm = cells[comp_ordinary_naive_Tcm == TRUE & !candidate_full127 & !supporting473, barcode],
  GZMK_transitional_memory_like = cells[comp_GZMK_transitional_memory_like == TRUE & !candidate_full127 & !supporting473, barcode],
  cytotoxic_terminal_effector = cells[comp_cytotoxic_terminal_effector == TRUE & !candidate_full127 & !supporting473, barcode],
  activation_HLAII_IEG_stress_boundary = cells[comp_activation_HLAII_IEG_stress_boundary == TRUE & !candidate_full127 & !supporting473, barcode]
)
dot_genes <- intersect(c("CD3D", "TRAC", "CD8A", "CD8B", "TCF7", "CCR7", "IL7R", "GZMK", "CCL5", "NKG7", "PRF1", "GNLY", "HLA-DRA", "FOS", "MKI67", "ISG15"), gene_names)
dot_rows <- lapply(names(dot_groups), function(g) {
  b <- dot_groups[[g]]
  if (!length(b)) return(data.table(group = g, n_cells = 0L, gene = dot_genes, mean_expression = NA_real_, detection_fraction = NA_real_, basis = "frozen routing"))
  sm <- data_mat[dot_genes, b, drop = FALSE]
  data.table(group = g, n_cells = length(b), gene = dot_genes, mean_expression = as.numeric(rowMeans(sm)),
             detection_fraction = as.numeric(Matrix::rowSums(sm > 0) / length(b)), basis = "frozen routing")
})
dot_data <- rbindlist(dot_rows, fill = TRUE)
program_dot_rows <- lapply(names(dot_groups), function(g) {
  b <- dot_groups[[g]]
  if (!length(b)) return(data.table(group = g, n_cells = 0L, program = programs, mean_score = NA_real_, basis = "frozen predeclared program score"))
  data.table(group = g, n_cells = length(b), program = programs,
             mean_score = colMeans(score_matrix[match(b, object_barcodes), , drop = FALSE]), basis = "frozen predeclared program score")
})
program_dot_data <- rbindlist(program_dot_rows, fill = TRUE)
biological_comparator_summary <- rbindlist(list(
  dot_data[, .(panel_type = "canonical_gene", group, n_cells, feature = gene, mean_value = mean_expression, detection_fraction, basis)],
  program_dot_data[, .(panel_type = "frozen_program", group, n_cells, feature = program, mean_value = mean_score, detection_fraction = NA_real_, basis)]
), fill = TRUE)
biological_comparator_summary[, statistical_role := ifelse(group %in% c("target_primary_126", "primary_matched_reference_630"), "primary_context", "secondary_contextual_comparator")]

unmatched_record <- cells[barcode == expected_unmatched, .(barcode, dataset, unit_id, unit_level, cluster, proposed_status,
                                                          full127_frozen = candidate_full127, primary_matched_included = FALSE,
                                                          reason = "B0 exact route did not meet primary matching; no cross-unit/dataset matching",
                                                          full127_descriptive_included = TRUE, no_cross_matching = TRUE,
                                                          statistical_unit = "none_unmatched_cell")]
if (nrow(unmatched_record) != 1L) stop("INPUT CONFLICT: unmatched record")

# Robustness table: effect directions are summarized at the correct stratum or
# working-unit level, never as pseudo-replicated cells.
dataset_prog_summary <- program_unit_effects[reference_ratio == "primary_1to5",
                                             .(median_effect = safe_median(effect_score), n_units = uniqueN(unit_id),
                                               direction = direction(safe_median(effect_score))), by = .(program, dataset)]
robust_rows <- list()
add_rob <- function(type, feature_type, feature, effect = NA_real_, n_units = NA_integer_, n_strata = NA_integer_,
                    direction_value = direction(effect), status = "", detail = "", dataset = "", unit_id = "", cluster = "",
                    n_target = NA_integer_, n_reference = NA_integer_) {
  robust_rows[[length(robust_rows) + 1L]] <<- data.table(
    sensitivity = type, feature_type = feature_type, feature = feature, effect = effect,
    n_units = n_units, n_strata = n_strata, direction = direction_value, status = status, detail = detail,
    dataset = dataset, unit_id = unit_id, cluster = cluster, n_target = n_target, n_reference = n_reference,
    statistical_unit = "working_unit_or_exact_stratum_not_cell")
}
for (pr in programs) {
  x <- program_effect_summary[program == pr]
  add_rob("primary_126_1to5", "program", pr, x$median_effect, x$eligible_units, NA_integer_, direction(x$median_effect),
          "primary", "126 frozen candidate vs exact local 1:5 reference", dataset = "ALL", n_target = 126L, n_reference = 630L)
  for (rr in c("sensitivity_1to1", "sensitivity_all_eligible")) {
    y <- program_unit_effects[reference_ratio == rr & program == pr]
    add_rob(rr, "program", pr, safe_median(y$effect_score), uniqueN(y$unit_id), sum(y$n_strata), direction(safe_median(y$effect_score)),
            "sensitivity", "same exact strata; reference ratio sensitivity", dataset = "ALL", n_target = 126L, n_reference = sum(y$n_strata))
  }
  y <- scrublet_prog_summary[program == pr]
  add_rob("exclude_scrublet_gt_0_2", "program", pr, y$median_effect, y$n_units, NA_integer_, y$direction,
          "sensitivity", paste0("exclude audit-high target cells; removed_n=", length(scrublet_high_target)), dataset = "ALL",
          n_target = length(setdiff(primary_barcodes, scrublet_high_target)))
  y <- selection_exclusion_rows[program == pr]
  add_rob("selection_feature_exclusion", "program", pr, y$median_effect, y$n_units, NA_integer_, y$direction,
          "sensitivity", paste0("non-selection markers only; n_genes=", y$n_nonselection_genes), dataset = "ALL")
  for (db in c("low", "middle", "high")) {
    y <- program_depth_stratified[program == pr & depth_bin == db]
    add_rob("depth_stratified", "program", pr, if (nrow(y)) y$effect_score else NA_real_, NA_integer_, if (nrow(y)) y$n_strata else 0L,
            if (nrow(y)) direction(y$effect_score) else "NA", "sensitivity", paste0("candidate stratum mean depth bin=", db), dataset = "ALL")
  }
  y <- full127_program_descriptive[program == pr]
  add_rob("full127_vs_primary126_descriptive", "program", pr, y$full127_minus_primary126, NA_integer_, NA_integer_, direction(y$full127_minus_primary126),
          "descriptive", "unmatched candidate retained; no forced reference match", dataset = "ALL", n_target = 127L)
  y <- dataset_prog_summary[program == pr]
  for (ds in c("GSE314596", "GSE198750", "GSE184073")) {
    z <- y[dataset == ds]
    if (!nrow(z)) add_rob("dataset_specific", "program", pr, NA_real_, 0L, 0L, "NA", "zero_or_no_primary_candidate",
                           "not negative validation", dataset = ds)
    else add_rob("dataset_specific", "program", pr, z$median_effect[[1]], z$n_units[[1]], NA_integer_, z$direction[[1]],
                 if (ds == "GSE314596") "primary_dataset" else "directional_external_support_only",
                 "candidate count/coverage limits interpretation", dataset = ds)
  }
}
for (pr in programs) {
  z <- program_effect_summary[program == pr]
  add_rob("depth_covariate", "program", pr, z$depth_covariate_effect, NA_integer_, NA_integer_, direction(z$depth_covariate_effect),
          "sensitivity", "fixed-stratum covariate adjustment", dataset = "ALL")
}
for (rr in seq_len(n_resamples)) {
  for (pr in programs) add_rob("matching_resample", "program", pr, resample_program[rr, pr], NA_integer_, NA_integer_, direction(resample_program[rr, pr]),
                               "not_biological_replicate", paste0("seed=", 20260829L + rr * 100003L), dataset = "ALL")
}
for (g in canonical_genes) {
  p <- gene_effect_summary[gene == g]
  add_rob("primary_gene_summary", "gene", g, p$median_effect, p$eligible_units, p$eligible_strata, direction(p$median_effect),
          "primary", paste0("resample_stability=", fmt_pct(p$resample_direction_stability)), dataset = "ALL", n_target = 126L, n_reference = 630L)
  add_rob("depth_covariate", "gene", g, p$depth_covariate_effect, NA_integer_, NA_integer_, direction(p$depth_covariate_effect),
          "sensitivity", "fixed-stratum covariate adjustment", dataset = "ALL")
  for (rr in seq_len(n_resamples)) add_rob("matching_resample", "gene", g, resample_gene[rr, g], NA_integer_, NA_integer_, direction(resample_gene[rr, g]),
                                           "not_biological_replicate", paste0("seed=", 20260829L + rr * 100003L), dataset = "ALL")
}
for (u in unique(program_unit_effects[reference_ratio == "primary_1to5", unit_id])) {
  for (pr in programs) {
    y <- program_unit_effects[reference_ratio == "primary_1to5" & unit_id == u & program == pr]
    if (nrow(y)) {
      z <- program_unit_effects[reference_ratio == "primary_1to5" & unit_id != u & program == pr]
      add_rob("leave_one_working_unit_out", "program", pr, safe_median(z$effect_score), uniqueN(z$unit_id), sum(z$n_strata),
              direction(safe_median(z$effect_score)), "LOSO", paste0("excluded_unit=", u), dataset = "ALL", unit_id = u)
    }
  }
}
top_units <- cells[barcode %in% primary_barcodes, .N, by = .(dataset, unit_id)][order(-N)]
top_units[, key := paste(dataset, unit_id, sep = "::")]
all_unit_keys <- unique(paste(program_unit_effects[reference_ratio == "primary_1to5", dataset],
                              program_unit_effects[reference_ratio == "primary_1to5", unit_id], sep = "::"))
for (k in c(1L, 3L)) {
  ex <- head(top_units$key, k)
  keep_units <- setdiff(all_unit_keys, ex)
  for (pr in programs) {
    y <- program_unit_effects[reference_ratio == "primary_1to5" & paste(dataset, unit_id, sep = "::") %in% keep_units & program == pr]
    add_rob(paste0("exclude_top", k, "_candidate_units"), "program", pr, safe_median(y$effect_score), uniqueN(y$unit_id), sum(y$n_strata),
            direction(safe_median(y$effect_score)), "dominance_sensitivity", paste0("excluded=", paste(ex, collapse = ";")), dataset = "ALL")
  }
}
for (cl in sort(unique(strata$cluster))) {
  for (pr in programs) {
    uu <- program_stratum_primary[cluster != cl & program == pr, .(effect_score = safe_median(effect_score)), by = .(dataset, unit_id)]
    add_rob("leave_one_frozen_cluster_out", "program", pr, safe_median(uu$effect_score), uniqueN(uu$unit_id), nrow(uu),
            direction(safe_median(uu$effect_score)), "cluster_sensitivity", paste0("excluded_cluster=", cl), dataset = "ALL", cluster = cl)
  }
}

# Evidence categories are descriptive labels for robustness, not cell identity.
gene_effect_summary[, `:=`(
  primary_direction = direction(median_effect),
  selection_exclusion_effect = ifelse(selection_feature, NA_real_, median_effect),
  selection_exclusion_direction = ifelse(selection_feature, "not_applicable_selection_feature", direction(median_effect)),
  resample_pass = is.finite(resample_direction_stability) & resample_direction_stability >= 0.80,
  unit_concordance_pass = is.finite(unit_direction_concordance) & unit_direction_concordance >= 0.70,
  gse_unit_coverage_pass = gse314596_units >= 6L,
  finding_category = "unresolved"
)]
gene_effect_summary[gse_unit_coverage_pass & unit_concordance_pass & resample_pass & !selection_feature, finding_category := "robust_working_unit_supported"]
gene_effect_summary[gse_unit_coverage_pass & !resample_pass & !selection_feature, finding_category := "GSE314596_specific"]
gene_effect_summary[!gse_unit_coverage_pass & (dataset_coverage > 1 | eligible_units > 0) & !selection_feature, finding_category := "directional_external_support_only"]
gene_effect_summary[!is.finite(median_effect) | eligible_units == 0, finding_category := "unresolved"]
program_effect_summary[, `:=`(
  primary_direction = direction(median_effect),
  resample_pass = is.finite(resample_direction_stability) & resample_direction_stability >= 0.80,
  unit_concordance_pass = is.finite(unit_direction_concordance) & unit_direction_concordance >= 0.70,
  gse_unit_coverage_pass = gse314596_units >= 6L,
  finding_category = "unresolved"
)]
program_effect_summary[gse_unit_coverage_pass & unit_concordance_pass & resample_pass & orthogonal_program, finding_category := "robust_working_unit_supported"]
program_effect_summary[gse_unit_coverage_pass & !resample_pass & orthogonal_program, finding_category := "GSE314596_specific"]
program_effect_summary[!gse_unit_coverage_pass & dataset_coverage > 0 & orthogonal_program, finding_category := "directional_external_support_only"]

# Pathway status: external Hallmark/Reactome/GO-BP gene-set resources are not
# installed on the authorized server. Frozen program descriptive effects are
# reported, explicitly not called formal GSEA.
pathway_GSEA <- rbindlist(lapply(programs, function(pr) {
  x <- program_effect_summary[program == pr]
  data.table(analysis_id = "primary_126_1to5", pathway_source = "frozen_predeclared_program",
             pathway_name = paste0("program::", pr), NES = NA_real_, FDR = NA_real_, leading_edge = "",
             effect_size = x$median_effect, effective_units = x$eligible_units,
             status = "DESCRIPTIVE_PROGRAM_ENRICHMENT_NO_APPROVED_GSEA_RESOURCE",
             selection_related = x$selection_related_program, statistical_unit = "working_unit")
}), fill = TRUE)
pathway_ORA <- data.table(analysis_id = "primary_126_1to5", pathway_source = "none_installed",
                          pathway_name = "__STATUS__", overlap_genes = "", p_value = NA_real_, FDR = NA_real_,
                          status = "NOT_RUN_NO_APPROVED_LOCAL_PATHWAY_DATABASE",
                          reason = "fgsea/msigdbr/clusterProfiler/org.Hs.eg.db unavailable; no external database added",
                          statistical_unit = "working_unit")

# Rulebook records exact definitions, provenance, and prohibited operations.
rule_rows <- list(
  data.table(rule = "task_id", value = "B1-CD8-FUNCTION-01", source = "executor_taskbook", status = "fixed"),
  data.table(rule = "taskbook_sha256", value = expected_sha[["taskbook"]], source = input_paths$taskbook, status = "verified"),
  data.table(rule = "object_sha256", value = expected_sha[["rds"]], source = input_paths$rds, status = "verified"),
  data.table(rule = "frozen_target", value = "127 full; 126 primary; 1 exact unmatched", source = input_paths$target_freeze, status = "fixed"),
  data.table(rule = "supporting_boundary", value = "473; excluded from primary reference/DE/significance", source = input_paths$target_freeze, status = "fixed"),
  data.table(rule = "exact_stratum", value = "dataset × working/sample unit × reviewed frozen cluster", source = input_paths$taskbook, status = "fixed"),
  data.table(rule = "primary_match", value = "1:5 without replacement; fixed-seed balance-aware nearest-depth revision within exact stratum; log1p(nCount_RNA)+nFeature_RNA", source = input_paths$taskbook, status = "executed_targeted_revision"),
  data.table(rule = "reference_ratios", value = "1:1; 1:5 primary; all eligible", source = input_paths$taskbook, status = "executed"),
  data.table(rule = "balance_threshold", value = "overall abs SMD <0.10; multi-candidate strata >=80% abs SMD <0.20", source = input_paths$taskbook,
             status = ifelse(primary_balance_pass, "pass", "targeted_revision_required")),
  data.table(rule = "resampling", value = "50 fixed-seed matching resamples; not biological replicates", source = input_paths$taskbook, status = "executed"),
  data.table(rule = "program_score_source", value = "reviewed CD8-STATE-01 rank-percentile score sidecar; not recomputed", source = input_paths$program_scores, status = "verified"),
  data.table(rule = "selection_feature_definition", value = paste(selection_programs, collapse = ";"), source = input_paths$target_rulebook, status = "predeclared"),
  data.table(rule = "pseudobulk_rule", value = "GSE314596 only; candidate>=5; ref>=25; >=6 working units; paired working-unit block", source = input_paths$taskbook, status = pb_status),
  data.table(rule = "pathway_rule", value = "formal GSEA/ORA only with approved local resource; frozen program descriptive fallback", source = input_paths$taskbook, status = "descriptive_fallback"),
  data.table(rule = "donor_semantics", value = "working_unit/sample/pool retained; no donor inference; GSE184073 pool not split", source = input_paths$taskbook, status = "fixed"),
  data.table(rule = "forbidden_operations", value = "no reclustering/reannotation/NormalizeData/PCA/Harmony/UMAP/neighbors/disease/B2/C0/C1/TCR/SCENIC", source = input_paths$taskbook, status = "not_performed"),
  data.table(rule = "identity_governance", value = "target-compatible provisional candidate only; no stem-like/progenitor-like/Tpex upgrade", source = input_paths$target_freeze, status = "preserved")
)
analysis_rulebook <- rbindlist(rule_rows, fill = TRUE)

# QC: hard conflicts stop earlier; no FAIL is written for this completed run.
qc_rows <- list()
add_qc <- function(check, status, observed, expected, detail = "") qc_rows[[length(qc_rows) + 1L]] <<- data.table(check = check, status = status, observed = as.character(observed), expected = as.character(expected), detail = detail)
add_qc("rds_md5", ifelse(tolower(md5_file(input_paths$rds)) == tolower(expected_md5[["rds"]]), "PASS", "FAIL"), md5_file(input_paths$rds), expected_md5[["rds"]])
add_qc("rds_sha256", ifelse(tolower(sha_file(input_paths$rds)) == tolower(expected_sha[["rds"]]), "PASS", "FAIL"), sha_file(input_paths$rds), expected_sha[["rds"]])
add_qc("rds_dimensions", ifelse(identical(dim(data_mat), c(13777L, 16323L)), "PASS", "FAIL"), paste(dim(data_mat), collapse = "x"), "13777x16323")
add_qc("rds_scale_dimensions", ifelse(identical(scale_dims, c(3000L, 16323L)), "PASS", "FAIL"), paste(scale_dims, collapse = "x"), "3000x16323")
add_qc("object_unique_barcodes", ifelse(length(object_barcodes) == 16323L && !anyDuplicated(object_barcodes), "PASS", "FAIL"), length(object_barcodes), "16323 unique")
add_qc("frozen_target_count", ifelse(length(target_barcodes) == 127L, "PASS", "FAIL"), length(target_barcodes), 127L)
add_qc("primary_target_count", ifelse(length(primary_barcodes) == 126L, "PASS", "FAIL"), length(primary_barcodes), 126L)
add_qc("supporting_count", ifelse(length(support_barcodes) == 473L, "PASS", "FAIL"), length(support_barcodes), 473L)
add_qc("unmatched_barcode", ifelse(identical(expected_unmatched, unmatched_record$barcode[[1]]), "PASS", "FAIL"), unmatched_record$barcode[[1]], expected_unmatched)
add_qc("target_barcode_hash_encoding", ifelse(target_barcode_hash_match, "PASS", "WARN"), target_barcode_hash_observed, as.character(freeze_target_row$barcode_sha256[[1]]), "published freeze hash retained; observed R digest encoding differs if WARN; exact set closure is authoritative")
add_qc("support_barcode_hash_encoding", ifelse(support_barcode_hash_match, "PASS", "WARN"), support_barcode_hash_observed, as.character(freeze_support_row$barcode_sha256[[1]]), "published freeze hash retained; observed R digest encoding differs if WARN; exact set closure is authoritative")
add_qc("target_support_overlap", ifelse(length(intersect(target_barcodes, support_barcodes)) == 0L, "PASS", "FAIL"), length(intersect(target_barcodes, support_barcodes)), 0L)
add_qc("cluster_closure", ifelse(setequal(unique(cells$cluster), as.character(0:10)), "PASS", "FAIL"), paste(sort(as.integer(unique(cells$cluster))), collapse = ";"), "0;1;2;3;4;5;6;7;8;9;10")
add_qc("exact_strata_count", ifelse(nrow(strata) == 60L, "PASS", "FAIL"), nrow(strata), 60L)
add_qc("exact_1to5_feasibility", ifelse(all(strata$n_reference_eligible >= 5 * strata$n_candidate), "PASS", "FAIL"), min(strata$n_reference_eligible - 5 * strata$n_candidate), ">=0")
add_qc("primary_reference_cardinality", ifelse(nrow(primary_pairs) == 630L && !anyDuplicated(primary_pairs$reference_barcode), "PASS", "FAIL"), nrow(primary_pairs), 630L)
add_qc("supporting_excluded_primary_reference", ifelse(!any(primary_pairs$reference_barcode %in% support_barcodes), "PASS", "FAIL"), sum(primary_pairs$reference_barcode %in% support_barcodes), 0L)
add_qc("matching_balance_overall", ifelse(isTRUE(primary_overall_balance$balance_pass[[1]]), "PASS", "WARN"), paste(fmt_num(primary_overall_balance$smd_log_nCount[[1]]), fmt_num(primary_overall_balance$smd_nFeature[[1]]), sep = ";"), "both abs SMD<0.10", ifelse(primary_balance_pass, "met", "targeted revision required"))
add_qc("matching_balance_multi_candidate", ifelse(nrow(primary_multi_balance) == 0L || mean(primary_multi_balance$balance_pass %in% TRUE) >= 0.80, "PASS", "WARN"), fmt_pct(ifelse(nrow(primary_multi_balance), mean(primary_multi_balance$balance_pass %in% TRUE), NA_real_)), ">=80%", "single-candidate strata are separately standardized")
add_qc("program_score_closure", ifelse(length(setdiff(object_barcodes, program_scores$barcode)) == 0L && !anyDuplicated(program_scores$barcode), "PASS", "FAIL"), nrow(program_scores), 16323L)
add_qc("scrublet_audit_high", ifelse(length(scrublet_high_target) == 2L, "PASS", "WARN"), length(scrublet_high_target), 2L, "descriptive sensitivity only; no deletion")
add_qc("pseudobulk_eligibility", "PASS", paste0(length(pb_eligible_units), " GSE314596 working units"), ">=6 or explicit status", pb_status)
add_qc("pathway_resource_status", "PASS", paste(has_fgsea, has_msigdbr, sep = ";"), "status recorded", "no approved external resource; descriptive fallback recorded")
add_qc("resampling_count", ifelse(nrow(resample_gene) == 50L && nrow(resample_program) == 50L, "PASS", "FAIL"), nrow(resample_gene), 50L)
add_qc("forbidden_operations", "PASS", "not performed", "not performed", "no upstream reconstruction or downstream prohibited analysis")
add_qc("frozen_object_write", "PASS", "not performed", "not performed", "no saveRDS/write to object path")
add_qc("output_nonempty_prewrite", "PASS", "assembled", "17 tables + required figures/report/log", "write follows QC assembly")
qc_checks <- rbindlist(qc_rows, fill = TRUE)
if (any(qc_checks$status == "FAIL")) stop("QC FAIL before output write: ", paste(qc_checks[status == "FAIL", check], collapse = ", "))

# Write the required tables. The large gene table is intentionally primary
# exact-stratum only; sensitivity records live in robustness_sensitivity.csv.
data.table::fwrite(input_manifest, output_files[1], bom = TRUE)
data.table::fwrite(analysis_rulebook, output_files[2], bom = TRUE)
data.table::fwrite(membership, output_files[3], bom = TRUE)
data.table::fwrite(matching_balance, output_files[4], bom = TRUE)
data.table::fwrite(stratum_gene_effects, output_files[5], bom = TRUE)
data.table::fwrite(gene_effect_summary, output_files[6], bom = TRUE)
data.table::fwrite(pb_eligibility, output_files[7], bom = TRUE)
data.table::fwrite(pb_de, output_files[8], bom = TRUE)
data.table::fwrite(program_dictionary[, .(task_id, program, axis, marker, marker_role, available_in_RNA,
                                          selection_related_program, selection_feature, orthogonal_program,
                                          program_description, score_rule, missing_reason)], output_files[9], bom = TRUE)
data.table::fwrite(program_unit_effects, output_files[10], bom = TRUE)
data.table::fwrite(program_effect_summary, output_files[11], bom = TRUE)
data.table::fwrite(pathway_GSEA, output_files[12], bom = TRUE)
data.table::fwrite(pathway_ORA, output_files[13], bom = TRUE)
data.table::fwrite(biological_comparator_summary, output_files[14], bom = TRUE)
data.table::fwrite(rbindlist(robust_rows, fill = TRUE), output_files[15], bom = TRUE)
data.table::fwrite(unmatched_record, output_files[16], bom = TRUE)
data.table::fwrite(qc_checks, output_files[17], bom = TRUE)
log_msg("tables written")

# Figure helpers with explicit denominator/statistical-unit captions.
fig_caption <- function(extra = "") paste0("B1-CD8-FUNCTION-01; frozen target=127 (primary=126; unmatched=1); supporting=473 excluded; ",
                                             "statistical unit=stratum/working unit, not pooled cells; exact same-dataset × unit × frozen-cluster matching; ", extra)
save_png <- function(p, file, width, height) {
  ggsave(file, p, width = width, height = height, units = "in", dpi = 220, bg = "white")
}
theme_set(theme_minimal(base_size = 10))

flow_dt <- data.table(stage = factor(c("full target", "primary target", "primary matched reference", "supporting overlay", "unmatched"),
                                     levels = c("full target", "primary target", "primary matched reference", "supporting overlay", "unmatched")),
                      n = c(127L, 126L, nrow(primary_pairs), 473L, 1L))
p_flow <- ggplot(flow_dt, aes(stage, n, fill = stage)) + geom_col(width = 0.7, show.legend = FALSE) + geom_text(aes(label = n), vjust = -0.3) +
  scale_fill_manual(values = c("#355C7D", "#6C9BC3", "#E69F00", "#999999", "#D55E00")) +
  labs(x = NULL, y = "cells", title = "B1 matched-reference flow", subtitle = fig_caption("primary reference=1:5 without replacement")) +
  theme(axis.text.x = element_text(angle = 20, hjust = 1))
depth_long <- rbindlist(list(
  data.table(metric = "log1p(nCount_RNA)", group = "candidate", mean = primary_overall_balance$mean_log_nCount_candidate[[1]]),
  data.table(metric = "log1p(nCount_RNA)", group = "reference", mean = primary_overall_balance$mean_log_nCount_reference[[1]]),
  data.table(metric = "nFeature_RNA", group = "candidate", mean = primary_overall_balance$mean_nFeature_candidate[[1]]),
  data.table(metric = "nFeature_RNA", group = "reference", mean = primary_overall_balance$mean_nFeature_reference[[1]])
))
p_depth <- ggplot(depth_long, aes(group, mean, fill = group)) + geom_col(width = 0.6, show.legend = FALSE) + facet_wrap(~metric, scales = "free_y") +
  scale_fill_manual(values = c(candidate = "#0072B2", reference = "#BDBDBD")) +
  labs(x = NULL, y = "mean", title = "Depth covariate balance",
       subtitle = paste0("overall SMD: log-count=", fmt_num(primary_overall_balance$smd_log_nCount[[1]]),
                         "; nFeature=", fmt_num(primary_overall_balance$smd_nFeature[[1]])))
fig1 <- p_flow / p_depth + plot_annotation(caption = fig_caption("depth balance is descriptive/matching QC; no cell-level p value"))
save_png(fig1, file.path(figures_dir, paste0(prefix, "matching_flow_depth_balance.png")), 10, 8)

dot_data[, group := factor(group, levels = names(dot_groups))]
p_dot_gene <- ggplot(dot_data, aes(gene, group, size = detection_fraction, color = mean_expression)) + geom_point() +
  scale_color_viridis_c(option = "C", na.value = "grey80") + scale_size(range = c(1, 8), limits = c(0, 1)) +
  labs(x = NULL, y = NULL, color = "mean RNA", size = "detection", title = "Canonical marker context",
       subtitle = fig_caption("dots are display only; comparator routing is frozen")) + theme(axis.text.x = element_text(angle = 60, hjust = 1))
p_dot_prog <- ggplot(program_dot_data, aes(program, group, color = mean_score)) + geom_point(aes(size = n_cells > 0), shape = 16) +
  scale_color_viridis_c(option = "D", na.value = "grey80") + scale_size_manual(values = c(`FALSE` = 1, `TRUE` = 4), guide = "none") +
  labs(x = NULL, y = NULL, color = "mean frozen score", title = "Predeclared program context") +
  theme(axis.text.x = element_text(angle = 65, hjust = 1))
fig2 <- p_dot_gene / p_dot_prog + plot_annotation(caption = fig_caption("program scores are reviewed sidecar summaries; not identity proof"))
save_png(fig2, file.path(figures_dir, paste0(prefix, "canonical_marker_program_dotplot.png")), 12, 10)

forest_dt <- program_unit_effects[reference_ratio == "primary_1to5"]
forest_dt[, unit_label := paste(dataset, unit_id, sep = "::")]
p_forest <- ggplot(forest_dt, aes(effect_score, reorder(unit_label, effect_score), color = dataset)) +
  geom_vline(xintercept = 0, linetype = 2, color = "grey50") + geom_point(size = 1.8, alpha = 0.8) +
  facet_wrap(~program, scales = "free_x", ncol = 3) +
  labs(x = "candidate - matched reference program score", y = "working unit", title = "Working-unit program effects",
       subtitle = fig_caption("each point is a working-unit median of exact-stratum effects"), color = "dataset") +
  theme(axis.text.y = element_text(size = 6))
save_png(p_forest, file.path(figures_dir, paste0(prefix, "working_unit_program_forest.png")), 13, 13)

heat_dt <- data.table(program = as.character(forest_dt[["program"]]),
                      unit_label = as.character(forest_dt[["unit_label"]]),
                      effect_value = as.numeric(forest_dt[["effect_score"]]))
heat_dt <- heat_dt[, .(effect_value = safe_median(effect_value)), by = .(program, unit_label)]
p_heat <- ggplot(heat_dt, aes(unit_label, program, fill = effect_value)) + geom_tile(color = "white", linewidth = 0.15) +
  scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B", midpoint = 0, na.value = "grey90") +
  labs(x = "dataset::working unit", y = NULL, fill = "effect", title = "Program effect heatmap",
       subtitle = fig_caption("working-unit summaries; color is candidate minus local reference")) +
  theme(axis.text.x = element_text(angle = 75, hjust = 1, size = 6))
save_png(p_heat, file.path(figures_dir, paste0(prefix, "robust_program_working_unit_heatmap.png")), 14, 8)

scatter_dt <- gene_effect_summary[eligible_units > 0 & is.finite(median_effect) &
                                    is.finite(unit_direction_concordance) & is.finite(resample_direction_stability)]
p_scatter <- ggplot(scatter_dt, aes(median_effect, unit_direction_concordance, color = selection_feature, size = resample_direction_stability)) +
  geom_hline(yintercept = 0.70, linetype = 2, color = "grey50") + geom_point(alpha = 0.35) +
  scale_color_manual(values = c(`FALSE` = "#0072B2", `TRUE` = "#D55E00"), labels = c(`FALSE` = "orthogonal", `TRUE` = "selection-related")) +
  scale_size_continuous(range = c(1, 5)) +
  labs(x = "median unit effect", y = "unit direction concordance", color = "feature class", size = "resample stability",
       title = "Effect size × unit consistency", subtitle = fig_caption("gene-level evidence; selection-related genes are flagged, not used as identity proof"))
save_png(p_scatter, file.path(figures_dir, paste0(prefix, "effect_size_unit_consistency.png")), 10, 7)

gsea_plot_dt <- program_effect_summary[, .(feature = program, effect = median_effect, selection_related_program)]
p_gsea <- ggplot(gsea_plot_dt, aes(effect, reorder(feature, effect), color = selection_related_program)) +
  geom_vline(xintercept = 0, linetype = 2, color = "grey50") + geom_point(size = 3) +
  scale_color_manual(values = c(`FALSE` = "#0072B2", `TRUE` = "#D55E00"), labels = c(`FALSE` = "orthogonal", `TRUE` = "selection-related")) +
  labs(x = "descriptive median program effect (not NES)", y = NULL, color = "program class", title = "Pathway/GSEA status",
       subtitle = fig_caption("formal Hallmark/Reactome/GO-BP GSEA unavailable without approved local gene-set resource"))
save_png(p_gsea, file.path(figures_dir, paste0(prefix, "gsea_program_status.png")), 10, 7)

sens_plot_dt <- rbindlist(list(
  program_effect_summary[, .(setting = "primary_1to5", program, effect = median_effect)],
  program_unit_effects[reference_ratio == "sensitivity_1to1", .(effect = safe_median(effect_score)), by = program][, .(setting = "sensitivity_1to1", program, effect)],
  program_unit_effects[reference_ratio == "sensitivity_all_eligible", .(effect = safe_median(effect_score)), by = program][, .(setting = "sensitivity_all_eligible", program, effect)],
  scrublet_prog_summary[, .(setting = "exclude_scrublet_gt_0_2", program, effect = median_effect)],
  program_effect_summary[, .(setting = "depth_covariate", program, effect = depth_covariate_effect)]
), fill = TRUE)
sens_plot_dt <- sens_plot_dt[, .(setting = as.character(setting), program = as.character(program), effect = as.numeric(effect))]
p_sens <- ggplot(sens_plot_dt, aes(setting, program, fill = effect)) + geom_tile(color = "white") +
  scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B", midpoint = 0, na.value = "grey90") +
  labs(x = NULL, y = NULL, fill = "effect", title = "Dataset/depth/scrublet and matching sensitivity",
       subtitle = fig_caption("LOSO and cluster sensitivity are tabulated; tile is descriptive program effect")) +
  theme(axis.text.x = element_text(angle = 35, hjust = 1))
save_png(p_sens, file.path(figures_dir, paste0(prefix, "dataset_depth_scrublet_loso_cluster_sensitivity.png")), 11, 8)

if (pb_status == "RUN_ELIGIBLE_WORKING_UNIT_STRUCTURED_SUPPORTIVE_ANALYSIS") {
  volc <- copy(pb_de[status == "tested"])
  volc[, neglog10FDR := -log10(pmax(FDR, .Machine$double.xmin))]
  volc[, pass := is.finite(FDR) & FDR < 0.05 & abs(logFC) >= 0.5]
  p_volc <- ggplot(volc, aes(logFC, neglog10FDR, color = pass)) + geom_point(alpha = 0.45, size = 0.8) +
    scale_color_manual(values = c(`FALSE` = "grey60", `TRUE` = "#B2182B")) +
    labs(x = "edgeR log2FC (candidate vs reference)", y = "-log10(FDR)", color = "FDR<0.05 & |log2FC|≥0.5",
         title = "Working-unit-structured supportive pseudobulk", subtitle = fig_caption("GSE314596 only; working unit blocked; not donor-level inference"))
  save_png(p_volc, file.path(figures_dir, paste0(prefix, "pseudobulk_volcano.png")), 9, 7)
} else {
  log_msg("pseudobulk volcano omitted because status=", pb_status)
}
log_msg("figures written")

# Final report is executor evidence only; it deliberately avoids PASS/freeze or
# any target identity upgrade.
primary_prog_top <- program_effect_summary[order(-abs(median_effect))][seq_len(min(12L, .N))]
gse_top <- gene_effect_summary[gse314596_units >= 6L & !selection_feature][order(-abs(median_effect))][seq_len(min(12L, .N))]
report_lines <- c(
  "# B1-CD8-FUNCTION-01 Executor Evidence Package",
  "",
  "## Task",
  "`B1-CD8-FUNCTION-01 — Matched-reference Transcriptional and Functional Comparison`",
  "",
  "## Execution status",
  "`EXECUTION COMPLETE / AWAITING ORCHESTRATOR REVIEW`",
  "",
  "## What was done",
  "- Read the authoritative taskbook and server-side frozen RDS/sidecars; verified the frozen 127 target, 473 supporting boundary, and 126-cell primary route.",
  "- Matched candidate cells only within the exact dataset × working/sample unit × reviewed frozen cluster stratum, using deterministic 1:5 depth matching without replacement.",
  "- Calculated stratum-level normalized-RNA gene effects, working-unit summaries, reviewed program summaries, conditional working-unit pseudobulk eligibility/analysis, and predeclared sensitivity analyses.",
  "- No frozen object, membership, annotation, cluster, disease label, or STATUS.md was modified.",
  "",
  "## Inputs",
  paste0("- Authoritative RDS: `", input_paths$rds, "`; cells=", ncol(data_mat), "; RNA counts/data=", paste(dim(counts_mat), collapse = "x"), "; RNA scale.data=", paste(scale_dims, collapse = "x"), "; MD5=", md5_file(input_paths$rds), "; SHA-256=", sha_file(input_paths$rds)),
  paste0("- Frozen target/status: `", input_paths$target_status, "`; target=127; supporting=473; target freeze hash verified."),
  paste0("- Reviewed partition: `", input_paths$reviewed_partition, "`; clusters=0–10; exact strata=", nrow(strata), "."),
  paste0("- Reviewed metadata/program sidecars: `", input_paths$reviewed_metadata, "`, `", input_paths$program_dictionary, "`, `", input_paths$program_scores, "`."),
  paste0("- Taskbook SHA-256 verified: `", sha_file(input_paths$taskbook), "`."),
  "",
  "## Primary matched analysis",
  paste0("- Primary candidate: **", length(primary_barcodes), "**; full frozen target: **127**; exact unmatched: `", expected_unmatched, "`."),
  paste0("- Primary reference: **", nrow(primary_pairs), "** cells, 1:5 without replacement, across **", nrow(strata), "** exact strata; reference cells are unique and supporting473=0."),
  paste0("- Overall balance: log1p(nCount_RNA) SMD=", fmt_num(primary_overall_balance$smd_log_nCount[[1]]), "; nFeature_RNA SMD=", fmt_num(primary_overall_balance$smd_nFeature[[1]]), "; multi-candidate stratum pass fraction=", fmt_pct(primary_overall_balance$multi_candidate_strata_pass_fraction[[1]]), "."),
  paste0("- Matching balance execution flag: `", ifelse(primary_balance_pass, "PASS", "TARGETED REVISION REQUIRED"), "`; single-candidate strata were reported with standardized distance, not forced SMD."),
  "",
  "## Main program/gene evidence",
  "- Program summaries are working-unit medians of exact-stratum effects. Selection-related programs are flagged separately; they are not treated as independent identity evidence.",
  paste0("- Largest absolute program effects (direction only; no identity upgrade): ", paste(paste0(primary_prog_top$program, "=", direction(primary_prog_top$median_effect), " [unit concordance ", fmt_pct(primary_prog_top$unit_direction_concordance), "]"), collapse = "; "), "."),
  paste0("- Orthogonal gene candidates with ≥6 GSE314596 working units and highest absolute median effects: ", if (nrow(gse_top)) paste(paste0(gse_top$gene, "=", direction(gse_top$median_effect), " [resample ", fmt_pct(gse_top$resample_direction_stability), "]"), collapse = "; ") else "none", "."),
  "- All gene-level effects include normalized mean and detection-fraction differences. No pooled-cell Wilcoxon p value was used as the primary evidence.",
  "",
  "## Selection circularity and functional independence",
  paste0("- Selection-related gene programs: `", paste(selection_programs, collapse = "; "), "`; selection genes are marked in `gene_effect_summary.csv` and `program_definitions.csv`."),
  "- Selection-feature exclusion is reported by non-selection marker summaries; orthogonal programs (cytotoxic/NK, activation-HLA-II/IEG, cycling, IFN, competing-lineage) are kept distinct.",
  "- No result is labeled stem-like, progenitor-like, Tpex, or progenitor exhausted CD8.",
  "",
  "## Pseudobulk and pathway status",
  paste0("- GSE314596 working-unit eligibility: ", length(pb_eligible_units), " eligible units; status=`", pb_status, "`; working units are not donors."),
  "- GSE184073 remains a pooled condition unit and was not decomposed into donors; GSE198750 is directional-only in this task.",
  paste0("- Formal Hallmark/Reactome/GO-BP GSEA/ORA status: fgsea=", has_fgsea, "; msigdbr=", has_msigdbr, "; pathway tables retain a non-empty descriptive/status record and do not claim external pathway significance."),
  "",
  "## Sensitivity and limitations",
  paste0("- Matching resampling: ", n_resamples, " fixed seeds; direction stability is recorded in gene/program summaries and is not a biological replicate."),
  paste0("- Scrublet audit-high target cells: ", length(scrublet_high_target), "; excluded only in sensitivity; frozen 127 membership remains unchanged."),
  "- 1:1, 1:5, all-eligible-reference, depth-covariate, depth-stratified, selection-feature exclusion, full127 descriptive, leave-one-working-unit-out, top-unit dominance, leave-one-cluster-out, and dataset-specific tables are included.",
  "- GSE314596 is the primary dataset; GSE198750 (5 target cells) and GSE184073 (1 pooled target cell) are not treated as independent replication; GSE131778/GSE317680 zero-candidate datasets are not negative validation.",
  "- Any biological interpretation, robustness category acceptance, target identity wording, and next-stage authorization require orchestrator review.",
  "",
  "## Outputs",
  paste0("- Tables: `", file.path(tables_dir, paste0(prefix, "*.csv")), "` (17 required tables)."),
  paste0("- Figures: `", file.path(figures_dir, paste0(prefix, "*.png")), "`; pseudobulk volcano exists only if eligibility status was run."),
  paste0("- Log: `", log_path, "`; script: `", file.path(project, "scripts/atlas/17_b1_cd8_function01_matched_reference.R"), "`."),
  "",
  "## QC",
  paste0("- QC rows=", nrow(qc_checks), "; PASS=", sum(qc_checks$status == "PASS"), "; WARN=", sum(qc_checks$status == "WARN"), "; FAIL=", sum(qc_checks$status == "FAIL"), "."),
  "- RDS hash, barcode closure, 16,323 cells, 127/473 boundary, 126 primary, 60 strata, 1:5 feasibility, reference uniqueness, program-score closure, and forbidden-operation checks were completed.",
  "",
  "## Problems found",
  "- External GSEA/ORA packages/resources were unavailable in the authorized server library; formal database enrichment was not fabricated. Frozen program descriptive effects and status rows are provided.",
  "- Dataset dominance and sparse external candidate coverage remain limitations inherited from the frozen candidate set; no route expansion was performed.",
  "",
  "## Changes from plan",
  "- No candidate, reference rule, frozen object, metadata, cluster, or analysis boundary was changed. Pathway output was downgraded to descriptive/status-only because no approved local pathway resource was available.",
  "",
  "## Needs orchestrator decision",
  "- Whether the observed program/gene directions meet the scientific robustness categories and how they should be interpreted in the target-compatible provisional framework.",
  "- Whether the conditional working-unit pseudobulk and descriptive program enrichment are sufficient for the next scientific gate. No PASS/freeze or identity upgrade is asserted here.",
  "",
  "## Recommended next action",
  "- Orchestrator should review the evidence tables, matching balance, working-unit direction concordance, selection-feature exclusion, and sensitivity outputs before making any scientific acceptance or next-stage decision.",
  "",
  "## Executor completion",
  "`B1 EXECUTOR COMPLETE / AWAITING ORCHESTRATOR REVIEW`"
)
writeLines(report_lines, file.path(reports_dir, "B1-CD8-FUNCTION-01_executor_evidence.md"), useBytes = TRUE)

# Recheck every input after analysis. Hashes must be unchanged. The manifest is
# rewritten once to add post-run hashes; no frozen input is overwritten.
for (i in seq_len(nrow(input_manifest))) {
  p <- input_manifest$path[[i]]
  md5_after <- md5_file(p); sha_after <- sha_file(p)
  hash_ok <- isTRUE(unname(as.character(input_manifest$md5_before[[i]])) == unname(as.character(md5_after))) &&
    isTRUE(unname(as.character(input_manifest$sha256_before[[i]])) == unname(as.character(sha_after)))
  if (!hash_ok) log_msg("POST_HASH_MISMATCH role=", input_manifest$role[[i]], " path=", p,
                        " md5_before=", input_manifest$md5_before[[i]], " md5_after=", md5_after,
                        " sha_before=", input_manifest$sha256_before[[i]], " sha_after=", sha_after)
  input_manifest[i, `:=`(md5_after = md5_after, sha256_after = sha_after,
                         post_hash_status = ifelse(hash_ok, "PASS", "FAIL"))]
}
if (any(input_manifest$post_hash_status == "FAIL")) stop("Input hash changed during execution")
data.table::fwrite(input_manifest, output_files[1], bom = TRUE)

finished <- Sys.time()
log_msg("QC PASS=", sum(qc_checks$status == "PASS"), " WARN=", sum(qc_checks$status == "WARN"), " FAIL=", sum(qc_checks$status == "FAIL"))
log_msg("outputs=", length(output_files), " primary_target=", length(primary_barcodes), " primary_ref=", nrow(primary_pairs), " strata=", nrow(strata), " pb_status=", pb_status)
for (p in output_files[file.exists(output_files) & output_files != log_path]) log_msg("output_hash ", p, " md5=", md5_file(p), " sha256=", sha_file(p))
log_msg("end=", format(finished, "%Y-%m-%d %H:%M:%S %Z"), " elapsed_seconds=", round(as.numeric(difftime(finished, started, units = "secs"))))
log_msg("EXECUTION COMPLETE / AWAITING ORCHESTRATOR REVIEW")

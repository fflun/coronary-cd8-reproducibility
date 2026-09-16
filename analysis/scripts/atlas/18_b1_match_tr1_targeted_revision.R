#!/usr/bin/env Rscript

# B1-MATCH-TR1 — Targeted Matching Balance Revision and Evidence Stability Check
# Executor-only script. It reads frozen inputs and writes only the TR1 prefix.
# It never saves/modifies a Seurat object or changes candidate/support membership.

options(stringsAsFactors = FALSE, warn = 1)
args <- commandArgs(trailingOnly = TRUE)
project <- if (length(args) >= 1L && nzchar(args[[1]])) args[[1]] else "__MACHINE_ROOT_TO_CONFIGURE__/coronary_Tcell/atlas"
.libPaths(c("__MACHINE_ROOT_TO_CONFIGURE__/R_libs", .libPaths()))
suppressPackageStartupMessages({
  library(Seurat)
  library(SeuratObject)
  library(Matrix)
  library(data.table)
  library(ggplot2)
  library(patchwork)
  library(digest)
  library(edgeR)
})

tables_dir <- file.path(project, "results", "tables")
figures_dir <- file.path(project, "results", "figures")
reports_dir <- file.path(project, "reports")
logs_dir <- file.path(project, "logs")
staging_dir <- file.path(project, "staging", "B1-MATCH-TR1")
prefix <- "atlas_CD8_B1_match_tr1_"
dir.create(tables_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(figures_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(reports_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(logs_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(staging_dir, recursive = TRUE, showWarnings = FALSE)

table_names <- c(
  "input_manifest.csv", "fixed_population_closure.csv",
  "reference_pool_overlap_diagnostics.csv", "matching_search_summary.csv",
  "candidate_reference_membership.csv", "matching_balance.csv",
  "failing_strata_v1_vs_tr1.csv", "stratum_unit_gene_effects.csv",
  "gene_effect_summary.csv", "program_unit_effects.csv",
  "program_effect_summary.csv", "pseudobulk_eligibility.csv",
  "pseudobulk_DE.csv", "robustness_sensitivity.csv",
  "orthogonal_direction_stability.csv",
  "imbalanced_strata_exclusion_sensitivity.csv",
  "v1_vs_tr1_effect_comparison.csv", "qc_checks.csv",
  "output_manifest.csv"
)
figure_names <- c(
  "matching_balance_v1_vs_tr1.png",
  "failing_strata_reference_overlap.png",
  "orthogonal_program_stability.png",
  "v1_vs_tr1_gene_program_effects.png",
  "imbalanced_strata_exclusion_sensitivity.png",
  "pseudobulk_v1_vs_tr1.png"
)
table_paths <- file.path(tables_dir, paste0(prefix, table_names))
figure_paths <- file.path(figures_dir, paste0(prefix, figure_names))
report_path <- file.path(reports_dir, "B1-MATCH-TR1_executor_evidence.md")
log_path <- file.path(logs_dir, "B1-MATCH-TR1.log")
script_path <- file.path(project, "scripts", "atlas", "18_b1_match_tr1_targeted_revision.R")
formal_outputs <- c(table_paths, figure_paths, report_path, log_path)
if (any(file.exists(formal_outputs))) {
  stop("Refusing to overwrite existing TR1 output(s): ",
       paste(formal_outputs[file.exists(formal_outputs)], collapse = "; "))
}

log_con <- file(log_path, open = "wt", encoding = "UTF-8")
close_log <- function() if (isOpen(log_con)) close(log_con)
on.exit(close_log(), add = TRUE)
log_msg <- function(...) {
  z <- paste0(...)
  cat(z, "\n")
  cat(format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z"), " ", z, "\n",
      file = log_con, append = TRUE)
  flush(log_con)
}
started <- Sys.time()
log_msg("START B1-MATCH-TR1")
log_msg("project=", project, " host=", Sys.info()[["nodename"]])
log_msg("R=", R.version.string,
        " Seurat=", packageVersion("Seurat"),
        " SeuratObject=", packageVersion("SeuratObject"),
        " edgeR=", packageVersion("edgeR"))
log_msg("process_precheck=", Sys.getenv("B1_TR1_PROCESS_CHECK_PRE", unset = "NOT_SET"))

safe_read <- function(path) {
  if (!file.exists(path)) stop("Missing authoritative input: ", path)
  fread(path, encoding = "UTF-8", na.strings = c("", "NA"), showProgress = FALSE)
}
as_chr <- function(x) {
  y <- as.character(x)
  y[is.na(y)] <- ""
  y
}
as_num <- function(x) suppressWarnings(as.numeric(as.character(x)))
as_bool <- function(x) toupper(trimws(as_chr(x))) %in% c("TRUE", "T", "1", "YES", "Y")
safe_median <- function(x) {
  x <- x[is.finite(x)]
  if (length(x)) median(x) else NA_real_
}
safe_iqr <- function(x) {
  x <- x[is.finite(x)]
  if (length(x) >= 2L) IQR(x) else 0
}
direction <- function(x, tol = 1e-10) {
  ifelse(!is.finite(x), "NA", ifelse(x > tol, "up", ifelse(x < -tol, "down", "flat")))
}
sha_file <- function(path) digest(path, algo = "sha256", file = TRUE)
md5_file <- function(path) as.character(unname(tools::md5sum(path)))
barcode_hash <- function(x) digest(paste0(paste(sort(unique(as.character(x))), collapse = "\n"), "\n"),
                                   algo = "sha256")
fmt <- function(x, digits = 4L) ifelse(is.finite(x), formatC(x, digits = digits, format = "fg"), "NA")
qv <- function(x, p) {
  x <- x[is.finite(x)]
  if (length(x)) as.numeric(quantile(x, p, names = FALSE, type = 7)) else NA_real_
}
smd_one <- function(a, b) {
  a <- a[is.finite(a)]
  b <- b[is.finite(b)]
  if (!length(a) || !length(b)) return(NA_real_)
  den <- sqrt(((length(a) - 1) * var(a) + (length(b) - 1) * var(b)) /
              (length(a) + length(b) - 2))
  if (!is.finite(den) || den <= 1e-12) {
    return(ifelse(abs(mean(a) - mean(b)) <= 1e-12, 0, NA_real_))
  }
  (mean(a) - mean(b)) / den
}
lex_better <- function(a, b, tol = 1e-12) {
  for (i in seq_along(a)) {
    if (a[[i]] < b[[i]] - tol) return(TRUE)
    if (a[[i]] > b[[i]] + tol) return(FALSE)
  }
  FALSE
}

input_paths <- list(
  rds = file.path(project, "objects", "atlas_CD8_only_provisional_v1.rds"),
  target_freeze = file.path(tables_dir, "atlas_CD8_target01_orchestrator_freeze_v1.csv"),
  target_status = file.path(tables_dir, "atlas_CD8_target01_cell_proposed_status.csv"),
  reviewed_partition = file.path(tables_dir, "atlas_CD8_only_reviewed_partition_v1.csv"),
  reviewed_metadata = file.path(tables_dir, "atlas_CD8_metadata_gate01_reviewed_v1_cell_metadata.csv"),
  program_dictionary = file.path(tables_dir, "atlas_CD8_state01_marker_program_dictionary.csv"),
  program_scores = file.path(tables_dir, "atlas_CD8_state01_cell_program_scores.csv"),
  b0_reference_availability = file.path(tables_dir, "atlas_CD8_B0_distribution01_reference_availability.csv"),
  b1_membership = file.path(tables_dir, "atlas_CD8_B1_function01_candidate_reference_membership.csv"),
  b1_balance = file.path(tables_dir, "atlas_CD8_B1_function01_matching_balance.csv"),
  b1_gene = file.path(tables_dir, "atlas_CD8_B1_function01_gene_effect_summary.csv"),
  b1_program = file.path(tables_dir, "atlas_CD8_B1_function01_program_effect_summary.csv"),
  b1_pb_eligibility = file.path(tables_dir, "atlas_CD8_B1_function01_pseudobulk_eligibility.csv"),
  b1_pb_de = file.path(tables_dir, "atlas_CD8_B1_function01_pseudobulk_DE.csv"),
  b1_robustness = file.path(tables_dir, "atlas_CD8_B1_function01_robustness_sensitivity.csv"),
  b1_qc = file.path(tables_dir, "atlas_CD8_B1_function01_qc_checks.csv"),
  b1_report = file.path(reports_dir, "B1-CD8-FUNCTION-01_executor_evidence.md"),
  b1_taskbook = file.path(reports_dir, "tasks", "B1-CD8-FUNCTION-01_executor_task.md"),
  tr1_taskbook = file.path(reports_dir, "tasks", "B1-MATCH-TR1_executor_task.md")
)
expected_sha <- c(
  rds = "52cf5371482f82c5d12d9af7dd782252395f3ef00e100611893b40808a134634",
  target_freeze = "5ec2a3e02175a11a8b995ebb048532964a104843b8143274b622518bc3a527e1",
  target_status = "bf06b3ecb0ed3c21a5ff2fe5e3b0ba978b3dbcd2cdd4bc0a046e44a0e43da571",
  reviewed_partition = "da08badfb819b8ae449fb84416a234a804474bc6ae44dfb2e92639f57d1233a2",
  reviewed_metadata = "3df98b5e4a38090ad1b559717e30888dd203b13aa34731b4b161979eda14470c",
  program_dictionary = "5b9c84fde1059568e853d4b536413f7139f6d97364a0d2ea5aaff04f31b574a9",
  program_scores = "766b8186caa613f8e093f621eae47202d1ed6aca5820618f1912c193830bd705",
  b0_reference_availability = "07e58404d83055be314462885b3b5eb72f0f7af5bfbbf5d4e96e9687af431191",
  b1_membership = "6cef277542f4a4fb42f1f5cc4a59fcf4f81c1e6117be5c7f14bf0806bd955c27",
  b1_balance = "da6ab1d389dcf420018908550d810e1ae3bda60d109b5c9170fce99c9747812a",
  b1_gene = "d7e55169240761d3b4430a61bdd3cad20cbd48ad15742c626cc67db66ed87437",
  b1_program = "1378ed43fdf0542bfbecd509ad28f012273752e666c6fc802013752aa95f7143",
  b1_pb_eligibility = "f928370d330255ad3c00bcd664cc7cbae3b3d5f593b4151c54a6eece6e90510d",
  b1_pb_de = "c872d126e03282d8c5aa2d431d03bd7500382f7a746d5d9351aea57262ce7ba1",
  b1_robustness = "c3437aff0b72ba945ab92b0db5e3807e9d7976687e1168f9ac448382a5dde123",
  b1_qc = "8dc6c05f29877958eb7ad74c19b9b3a80e0eb8c80bac2cdc45c659e0ad482699",
  b1_report = "59eaa79397562290ad36452b74e1630f45ac5b157786c9d9379e9b589a964a0a",
  b1_taskbook = "a15641617fcd71a3f0c5bf213fc60534307083e94469907b1f1d6e69f99dd1b1",
  tr1_taskbook = "99a552447f0b0777def6f6695f9d2877926387c236734abb823889d112d3c624"
)
expected_md5 <- c(rds = "43e1d7f3fd37b75de44a2062cea99570")
manifest_rows <- lapply(names(input_paths), function(role) {
  p <- input_paths[[role]]
  if (!file.exists(p)) stop("INPUT CONFLICT: missing ", role, " at ", p)
  fi <- file.info(p)
  sh <- sha_file(p)
  md <- md5_file(p)
  if (!identical(tolower(sh), expected_sha[[role]])) {
    stop("INPUT CONFLICT: SHA-256 mismatch for ", role)
  }
  if (role %in% names(expected_md5) &&
      !identical(tolower(md), expected_md5[[role]])) {
    stop("INPUT CONFLICT: MD5 mismatch for ", role)
  }
  data.table(role = role, absolute_path = normalizePath(p, winslash = "/", mustWork = TRUE),
             bytes = as.numeric(fi$size), mtime = format(fi$mtime, "%Y-%m-%d %H:%M:%S %z"),
             md5_before = md, sha256_before = sh, expected_sha256 = expected_sha[[role]],
             pre_hash_status = "PASS")
})
input_manifest <- rbindlist(manifest_rows)
log_msg("M0 input hashes PASS n=", nrow(input_manifest))

target_freeze <- safe_read(input_paths$target_freeze)
target_status <- safe_read(input_paths$target_status)
partition <- safe_read(input_paths$reviewed_partition)
metadata <- safe_read(input_paths$reviewed_metadata)
program_dictionary <- safe_read(input_paths$program_dictionary)
program_scores <- safe_read(input_paths$program_scores)
b0_avail <- safe_read(input_paths$b0_reference_availability)
b1_membership <- safe_read(input_paths$b1_membership)
b1_balance <- safe_read(input_paths$b1_balance)
b1_gene <- safe_read(input_paths$b1_gene)
b1_program <- safe_read(input_paths$b1_program)
b1_pb_eligibility <- safe_read(input_paths$b1_pb_eligibility)
b1_pb_de <- safe_read(input_paths$b1_pb_de)
b1_robustness <- safe_read(input_paths$b1_robustness)
b1_qc <- safe_read(input_paths$b1_qc)

obj <- readRDS(input_paths$rds)
if (!inherits(obj, "Seurat") || ncol(obj) != 16323L ||
    anyDuplicated(colnames(obj)) || !setequal(as.character(Idents(obj)), as.character(0:10))) {
  stop("INPUT CONFLICT: RDS class/cell/cluster closure")
}
if (!identical(DefaultAssay(obj), "RNA")) stop("INPUT CONFLICT: default assay")
data_mat <- LayerData(obj, assay = "RNA", layer = "data")
counts_mat <- LayerData(obj, assay = "RNA", layer = "counts")
scale_dim <- dim(LayerData(obj, assay = "RNA", layer = "scale.data"))
if (!identical(dim(data_mat), c(13777L, 16323L)) ||
    !identical(dim(counts_mat), c(13777L, 16323L)) ||
    !identical(scale_dim, c(3000L, 16323L))) {
  stop("INPUT CONFLICT: RDS layer dimensions")
}
object_barcodes <- colnames(obj)
object_md <- as.data.table(obj[[]], keep.rownames = "barcode")
if (!setequal(object_barcodes, target_status$barcode) ||
    !setequal(object_barcodes, partition$barcode) ||
    !setequal(object_barcodes, metadata$barcode) ||
    anyDuplicated(target_status$barcode) || anyDuplicated(partition$barcode) ||
    anyDuplicated(metadata$barcode)) {
  stop("INPUT CONFLICT: barcode closure")
}

status_use <- target_status[, .(
  barcode, status_dataset = as_chr(dataset), status_sample = as_chr(sample_batch),
  status_cluster = as_chr(cluster), proposed_status = as_chr(proposed_status),
  working_class = as_chr(working_class), state_reviewed = as_chr(state_reviewed_v1),
  nFeature_status = as_num(nFeature_RNA), nCount_status = as_num(nCount_RNA)
)]
part_use <- partition[, .(
  barcode, dataset = as_chr(dataset), sample_batch = as_chr(sample_batch),
  entry = as_chr(CD8_entry_reviewed_v1),
  cluster = as_chr(cd8_partition_reviewed_v1)
)]
meta_use <- metadata[, .(
  barcode, working_unit_raw = as_chr(working_unit_id),
  sample_batch_meta = as_chr(sample_batch),
  scrublet_score = as_num(scrublet_score),
  scrublet_available = as_bool(scrublet_score_available)
)]
obj_use <- object_md[, .(
  barcode, nFeature_object = as_num(nFeature_RNA), nCount_object = as_num(nCount_RNA)
)]
cells <- Reduce(function(x, y) merge(x, y, by = "barcode", all.x = TRUE, sort = FALSE),
                list(data.table(barcode = object_barcodes), status_use, part_use, meta_use, obj_use))
if (anyNA(cells$proposed_status) ||
    any(cells$status_dataset != cells$dataset) ||
    any(cells$status_sample != cells$sample_batch) ||
    any(cells$status_cluster != cells$cluster) ||
    any(cells$sample_batch_meta != cells$sample_batch) ||
    any(cells$nFeature_status != cells$nFeature_object) ||
    any(cells$nCount_status != cells$nCount_object)) {
  stop("INPUT CONFLICT: metadata values")
}
cells[, candidate127 := proposed_status == "target_compatible_provisional_candidate"]
cells[, supporting473 := proposed_status == "dataset_dominant_unresolved"]
cells[, cd8_keep := entry == "KEEP"]
cells[, nFeature_RNA := nFeature_status]
cells[, nCount_RNA := nCount_status]
cells[, log_nCount := log1p(nCount_RNA)]
cells[, unit_id := fifelse(nzchar(working_unit_raw), working_unit_raw, sample_batch)]
cells[, unit_level := fifelse(dataset == "GSE314596", "working_sample_unit",
                              fifelse(dataset == "GSE184073", "pooled_condition_unit", "sample_batch"))]
cells[, stratum_id := paste(dataset, unit_id, cluster, sep = "||")]

target_barcodes <- cells[candidate127 == TRUE, barcode]
support_barcodes <- cells[supporting473 == TRUE, barcode]
unmatched_barcode <- "atlas_GSE314596_GTCATTTTCATTACTC-1_2"
primary_barcodes <- setdiff(target_barcodes, unmatched_barcode)
eligible_barcodes <- cells[cd8_keep & !candidate127 & !supporting473, barcode]
if (length(target_barcodes) != 127L || length(primary_barcodes) != 126L ||
    length(support_barcodes) != 473L ||
    length(intersect(target_barcodes, support_barcodes)) != 0L ||
    !unmatched_barcode %in% target_barcodes ||
    !setequal(unique(cells$cluster), as.character(0:10))) {
  stop("INPUT CONFLICT: 127/126/1/473/cluster closure")
}

b0_detail <- unique(b0_avail[record_type == "candidate_detail",
                             .(barcode, b0_unit = as_chr(unit_id), b0_cluster = as_chr(cluster))],
                    by = "barcode")
bc <- merge(cells[barcode %in% target_barcodes,
                  .(barcode, unit_id, cluster)], b0_detail, by = "barcode", all.x = TRUE)
if (nrow(bc) != 127L || any(bc$unit_id != bc$b0_unit) ||
    any(bc$cluster != bc$b0_cluster)) {
  stop("INPUT CONFLICT: B0 routing")
}

strata <- cells[barcode %in% primary_barcodes,
                .(n_candidate = .N), by = .(stratum_id, dataset, unit_id, unit_level, cluster)]
pool_counts <- cells[barcode %in% eligible_barcodes,
                     .(eligible_pool_n = .N), by = stratum_id]
strata <- merge(strata, pool_counts, by = "stratum_id", all.x = TRUE, sort = FALSE)
setorder(strata, dataset, unit_id, cluster)
if (nrow(strata) != 60L || any(strata$eligible_pool_n < 5L * strata$n_candidate)) {
  stop("INPUT CONFLICT: 60 stratum/1:5 feasibility")
}

v1_ref <- unique(b1_membership[
  population_role == "primary_reference" & reference_ratio == "primary_1to5",
  .(reference_barcode = barcode, dataset = as_chr(dataset), unit_id = as_chr(unit_id),
    cluster = as_chr(cluster), pairing_candidate_barcode = as_chr(pairing_candidate_barcode))
], by = "reference_barcode")
v1_ref[, stratum_id := paste(dataset, unit_id, cluster, sep = "||")]
if (nrow(v1_ref) != 630L || anyDuplicated(v1_ref$reference_barcode) ||
    any(v1_ref$reference_barcode %in% c(target_barcodes, support_barcodes)) ||
    !all(v1_ref$reference_barcode %in% eligible_barcodes)) {
  stop("INPUT CONFLICT: B1 primary reference closure")
}
v1_per_stratum <- v1_ref[, .N, by = stratum_id]
if (any(v1_per_stratum$N !=
        5L * strata$n_candidate[match(v1_per_stratum$stratum_id, strata$stratum_id)])) {
  stop("INPUT CONFLICT: B1 1:5 routing")
}
v1_candidate_routes <- unique(b1_membership[
  population_role == "candidate_primary_126",
  .(barcode, dataset = as_chr(dataset), unit_id = as_chr(unit_id), cluster = as_chr(cluster))
], by = "barcode")
v1_candidate_routes[, stratum_id := paste(dataset, unit_id, cluster, sep = "||")]
if (nrow(v1_candidate_routes) != 126L ||
    !setequal(v1_candidate_routes$barcode, primary_barcodes) ||
    uniqueN(v1_candidate_routes$stratum_id) != 60L) {
  stop("INPUT CONFLICT: B1 candidate routing")
}

v1_primary_balance <- b1_balance[reference_ratio == "primary_1to5"]
v1_overall <- v1_primary_balance[scope == "overall"]
v1_multi <- v1_primary_balance[scope == "stratum" & n_candidate >= 2L]
v1_fail <- v1_multi[balance_pass == FALSE]
expected_fail <- c(
  "GSE314596||sample46||1", "GSE314596||WashU2||1",
  "GSE314596||sample37||1", "GSE314596||sample19||2",
  "GSE314596||sample24||2", "GSE314596||sample24||5"
)
if (nrow(v1_overall) != 1L || nrow(v1_multi) != 25L ||
    nrow(v1_fail) != 6L || !setequal(v1_fail$stratum_id, expected_fail) ||
    abs(v1_overall$smd_log_nCount[[1]] - 0.13979720472186) > 1e-10 ||
    abs(v1_overall$smd_nFeature[[1]] - 0.0935850845417258) > 1e-10) {
  stop("INPUT CONFLICT: B1 balance cannot be reproduced")
}
log_msg("M0 closure PASS target=127 primary=126 unmatched=1 support=473 strata=60 v1_ref=630")

programs <- unique(as_chr(program_dictionary$program))
score_cols <- paste0("score_", programs)
if (!all(score_cols %in% names(program_scores)) ||
    anyDuplicated(program_scores$barcode) ||
    !setequal(program_scores$barcode, object_barcodes)) {
  stop("INPUT CONFLICT: program-score closure")
}
score_map <- program_scores[match(object_barcodes, barcode)]
score_matrix <- as.matrix(score_map[, ..score_cols])
rownames(score_matrix) <- object_barcodes
colnames(score_matrix) <- programs
selection_programs <- c("T_CD8_identity", "naive_Tcm",
                        "memory_preserving_candidate", "activation_dysfunction_context")
orthogonal_programs <- c("GZMK_transitional", "cytotoxic_terminal",
                         "NK_like_boundary", "competing_lineage_contamination")
selection_genes <- unique(program_dictionary[
  program %in% selection_programs & as_bool(available_in_RNA), as_chr(marker)
])
gene_names <- rownames(data_mat)

covariates <- c("log_nCount", "nFeature_RNA")
balance_score <- function(cand_dt, ref_dt) {
  smd <- c(smd_one(cand_dt$log_nCount, ref_dt$log_nCount),
           smd_one(cand_dt$nFeature_RNA, ref_dt$nFeature_RNA))
  if (any(!is.finite(smd))) smd[!is.finite(smd)] <- Inf
  c(fail = as.integer(any(abs(smd) >= 0.20)),
    max_abs_smd = max(abs(smd)), sum_abs_smd = sum(abs(smd)),
    smd_log_nCount = smd[[1]], smd_nFeature = smd[[2]])
}
standardize_pair <- function(cand_dt, pool_dt) {
  allx <- rbind(cand_dt[, ..covariates], pool_dt[, ..covariates])
  med <- vapply(allx, median, numeric(1), na.rm = TRUE)
  sc <- vapply(allx, sd, numeric(1), na.rm = TRUE)
  sc[!is.finite(sc) | sc <= 1e-8] <- 1
  C <- sweep(sweep(as.matrix(cand_dt[, ..covariates]), 2, med, "-"), 2, sc, "/")
  R <- sweep(sweep(as.matrix(pool_dt[, ..covariates]), 2, med, "-"), 2, sc, "/")
  list(C = C, R = R, med = med, scale = sc)
}

search_one_stratum <- function(sid, current_barcodes,
                               n_starts = 8L, swaps_per_start = 50000L,
                               seed = 20260829L) {
  cand_dt <- cells[stratum_id == sid & barcode %in% primary_barcodes,
                   .(barcode, log_nCount, nFeature_RNA)]
  pool_dt <- cells[stratum_id == sid & barcode %in% eligible_barcodes,
                   .(barcode, log_nCount, nFeature_RNA)]
  k <- 5L * nrow(cand_dt)
  cur <- match(current_barcodes, pool_dt$barcode)
  if (anyNA(cur) || length(cur) != k) stop("Search current-set closure: ", sid)
  zr <- standardize_pair(cand_dt, pool_dt)
  candidate_center <- colMeans(zr$C)
  dist_center <- rowSums((zr$R - matrix(candidate_center, nrow(zr$R), 2L, byrow = TRUE))^2)
  init_sets <- vector("list", n_starts)
  init_sets[[1]] <- cur
  init_sets[[2]] <- order(dist_center, pool_dt$barcode)[seq_len(k)]
  set.seed(seed)
  if (n_starts > 2L) {
    for (s in 3:n_starts) {
      w <- exp(-pmin(dist_center, 25) / runif(1L, 0.7, 2.5))
      init_sets[[s]] <- sample(seq_len(nrow(pool_dt)), k, replace = FALSE, prob = w)
    }
  }
  score_idx <- function(ix) {
    bs <- balance_score(cand_dt, pool_dt[ix])
    # Fourth-priority distance term. The squared standardized distance to the
    # candidate centroid is precomputed, so every bounded-search proposal is
    # evaluated without changing the lexicographic objective or search budget.
    mean_dist <- mean(dist_center[ix])
    c(bs[1:3], mean_distance = mean_dist)
  }
  best <- cur
  best_score <- score_idx(best)
  accepted <- 0L
  evaluated <- 0L
  for (s in seq_len(n_starts)) {
    now <- init_sets[[s]]
    now_score <- score_idx(now)
    if (lex_better(now_score, best_score)) {
      best <- now
      best_score <- now_score
    }
    set.seed(seed + s * 100003L)
    for (it in seq_len(swaps_per_start)) {
      drop_pos <- sample.int(k, 1L)
      available <- setdiff(seq_len(nrow(pool_dt)), now)
      add_ix <- sample(available, 1L)
      proposal <- now
      proposal[[drop_pos]] <- add_ix
      ps <- score_idx(proposal)
      evaluated <- evaluated + 1L
      if (lex_better(ps, now_score)) {
        now <- proposal
        now_score <- ps
        accepted <- accepted + 1L
      }
      if (lex_better(now_score, best_score)) {
        best <- now
        best_score <- now_score
      }
    }
  }
  list(
    selected = pool_dt$barcode[best],
    score = best_score,
    evaluated = evaluated,
    accepted = accepted,
    n_starts = n_starts,
    swaps_per_start = swaps_per_start,
    seed = seed,
    pool_n = nrow(pool_dt)
  )
}

v1_sets <- split(v1_ref$reference_barcode, v1_ref$stratum_id)
tr1_sets <- v1_sets
search_records <- list()
for (i in seq_along(expected_fail)) {
  ss <- expected_fail[[i]]
  log_msg("M2 bounded search start ", ss)
  sr <- search_one_stratum(ss, v1_sets[[ss]], n_starts = 8L,
                           swaps_per_start = 50000L,
                           seed = 20260829L + i * 1000003L)
  tr1_sets[[ss]] <- sr$selected
  search_records[[i]] <- data.table(
    stratum_id = ss, search_scope = "targeted_original_six_failures",
    fixed_other_strata = 54L, seed = sr$seed, n_starts = sr$n_starts,
    swaps_per_start = sr$swaps_per_start,
    evaluated_swaps = sr$evaluated, accepted_improvements = sr$accepted,
    eligible_pool_n = sr$pool_n, selected_n = length(sr$selected),
    objective_priority = "fail_count;max_abs_SMD;sum_abs_SMD;nearest_standardized_distance",
    stopping_condition = "fixed 8 starts x 50000 proposed single swaps",
    best_fail = sr$score[["fail"]],
    best_max_abs_smd = sr$score[["max_abs_smd"]],
    best_sum_abs_smd = sr$score[["sum_abs_smd"]],
    best_nearest_standardized_distance = sr$score[["mean_distance"]],
    status = ifelse(sr$score[["fail"]] == 0,
                    "BALANCE_PASS_UNDER_BOUNDED_SEARCH",
                    "EMPIRICALLY_INFEASIBLE_UNDER_DOCUMENTED_BOUNDED_SEARCH")
  )
  log_msg("M2 bounded search end ", ss,
          " best_max_abs_smd=", fmt(sr$score[["max_abs_smd"]], 6L))
}
matching_search_summary <- rbindlist(search_records)

assign_pairs <- function(sid, selected, seed) {
  cdt <- cells[stratum_id == sid & barcode %in% primary_barcodes,
               .(barcode, log_nCount, nFeature_RNA)]
  rdt <- cells[match(selected, barcode), .(barcode, log_nCount, nFeature_RNA)]
  z <- standardize_pair(cdt, rdt)
  d <- matrix(0, nrow(z$C), nrow(z$R))
  for (j in 1:2) d <- d + outer(z$C[, j], z$R[, j], "-")^2
  d <- sqrt(d)
  set.seed(seed)
  order_c <- order(apply(d, 1L, min), runif(nrow(d)), decreasing = TRUE)
  used <- rep(FALSE, nrow(rdt))
  rows <- list()
  for (ii in order_c) {
    avail <- which(!used)
    pick <- avail[order(d[ii, avail], rdt$barcode[avail])][1:5]
    used[pick] <- TRUE
    rows[[length(rows) + 1L]] <- data.table(
      stratum_id = sid,
      candidate_barcode = cdt$barcode[[ii]],
      reference_barcode = rdt$barcode[pick],
      matching_distance = d[ii, pick],
      matching_seed = seed
    )
  }
  rbindlist(rows)
}
tr1_pairs <- rbindlist(lapply(seq_len(nrow(strata)), function(i) {
  ss <- strata$stratum_id[[i]]
  x <- assign_pairs(ss, tr1_sets[[ss]], 20260829L + i * 7919L)
  x[, dataset := strata$dataset[[i]]]
  x[, unit_id := strata$unit_id[[i]]]
  x[, unit_level := strata$unit_level[[i]]]
  x[, cluster := strata$cluster[[i]]]
  x
}))
if (nrow(tr1_pairs) != 630L || anyDuplicated(tr1_pairs$reference_barcode) ||
    any(tr1_pairs$reference_barcode %in% c(target_barcodes, support_barcodes)) ||
    any(tr1_pairs$stratum_id !=
        cells[match(tr1_pairs$reference_barcode, barcode), stratum_id]) ||
    any(tr1_pairs$stratum_id !=
        cells[match(tr1_pairs$candidate_barcode, barcode), stratum_id])) {
  stop("TR1 MATCHING RULE CONFLICT")
}
tr1_sets <- split(tr1_pairs$reference_barcode, tr1_pairs$stratum_id)

balance_for_sets <- function(ref_sets, label) {
  rows <- lapply(seq_len(nrow(strata)), function(i) {
    ss <- strata$stratum_id[[i]]
    cdt <- cells[stratum_id == ss & barcode %in% primary_barcodes]
    rdt <- cells[match(ref_sets[[ss]], barcode)]
    smdc <- smd_one(cdt$log_nCount, rdt$log_nCount)
    smdf <- smd_one(cdt$nFeature_RNA, rdt$nFeature_RNA)
    if (nrow(cdt) >= 2L) {
      method <- "multi_candidate_SMD"
      pass <- is.finite(smdc) && is.finite(smdf) &&
        abs(smdc) < 0.20 && abs(smdf) < 0.20
      std_dist <- NA_real_
    } else {
      method <- "single_candidate_standardized_distance_to_reference_median"
      pass <- NA
      sc <- c(sd(rdt$log_nCount), sd(rdt$nFeature_RNA))
      sc[!is.finite(sc) | sc <= 1e-8] <- 1
      std_dist <- sqrt(sum(((c(cdt$log_nCount, cdt$nFeature_RNA) -
                              c(median(rdt$log_nCount), median(rdt$nFeature_RNA))) / sc)^2))
    }
    data.table(
      version = label, scope = "stratum", stratum_id = ss,
      dataset = strata$dataset[[i]], unit_id = strata$unit_id[[i]],
      unit_level = strata$unit_level[[i]], cluster = strata$cluster[[i]],
      n_candidate = nrow(cdt), n_reference = nrow(rdt),
      mean_log_nCount_candidate = mean(cdt$log_nCount),
      mean_log_nCount_reference = mean(rdt$log_nCount),
      mean_nFeature_candidate = mean(cdt$nFeature_RNA),
      mean_nFeature_reference = mean(rdt$nFeature_RNA),
      smd_log_nCount = smdc, smd_nFeature = smdf,
      abs_smd_max = if (nrow(cdt) >= 2L) {
        max(abs(c(smdc, smdf)), na.rm = TRUE)
      } else {
        NA_real_
      },
      balance_method = method, standardized_distance = std_dist,
      balance_pass = pass, overall_threshold = 0.10,
      multi_candidate_threshold = 0.20
    )
  })
  out <- rbindlist(rows)
  cdt <- cells[barcode %in% primary_barcodes]
  rdt <- cells[barcode %in% unlist(ref_sets, use.names = FALSE)]
  smdc <- smd_one(cdt$log_nCount, rdt$log_nCount)
  smdf <- smd_one(cdt$nFeature_RNA, rdt$nFeature_RNA)
  multi <- out[n_candidate >= 2L]
  overall <- data.table(
    version = label, scope = "overall", stratum_id = "ALL",
    dataset = "ALL", unit_id = "ALL", unit_level = "ALL", cluster = "ALL",
    n_candidate = nrow(cdt), n_reference = nrow(rdt),
    mean_log_nCount_candidate = mean(cdt$log_nCount),
    mean_log_nCount_reference = mean(rdt$log_nCount),
    mean_nFeature_candidate = mean(cdt$nFeature_RNA),
    mean_nFeature_reference = mean(rdt$nFeature_RNA),
    smd_log_nCount = smdc, smd_nFeature = smdf,
    abs_smd_max = max(abs(c(smdc, smdf))),
    balance_method = "overall_SMD", standardized_distance = NA_real_,
    balance_pass = abs(smdc) < 0.10 && abs(smdf) < 0.10,
    overall_threshold = 0.10, multi_candidate_threshold = 0.20,
    multi_candidate_strata_n = nrow(multi),
    multi_candidate_strata_pass_n = sum(multi$balance_pass %in% TRUE),
    multi_candidate_strata_pass_fraction = mean(multi$balance_pass %in% TRUE)
  )
  rbind(out, overall, fill = TRUE)
}
v1_balance_recalc <- balance_for_sets(v1_sets, "B1_v1")
tr1_balance <- balance_for_sets(tr1_sets, "TR1")
matching_balance <- rbind(v1_balance_recalc, tr1_balance, fill = TRUE)
tr1_overall <- tr1_balance[scope == "overall"]
tr1_multi <- tr1_balance[scope == "stratum" & n_candidate >= 2L]
tr1_fail <- tr1_multi[balance_pass == FALSE]
balance_gate_pass <- isTRUE(tr1_overall$balance_pass[[1]]) &&
  tr1_overall$multi_candidate_strata_pass_fraction[[1]] >= 0.80
infeasibility_branch <- !balance_gate_pass
if (infeasibility_branch) {
  log_msg("M6 infeasibility branch entered: remaining_fail_strata=", nrow(tr1_fail),
          " overall_count_smd=", fmt(tr1_overall$smd_log_nCount[[1]], 6L),
          " overall_feature_smd=", fmt(tr1_overall$smd_nFeature[[1]], 6L))
}

changed_refs <- data.table(
  v1_only = length(setdiff(v1_ref$reference_barcode, tr1_pairs$reference_barcode)),
  tr1_only = length(setdiff(tr1_pairs$reference_barcode, v1_ref$reference_barcode))
)
fixed_population_closure <- data.table(
  item = c("frozen_CD8", "candidate_full127", "candidate_primary126",
           "candidate_unmatched", "supporting473", "target_support_overlap",
           "exact_strata", "revised_reference", "revised_reference_unique",
           "cross_stratum_matches", "supporting_in_reference",
           "candidate_in_reference", "changed_reference_v1_only",
           "changed_reference_tr1_only"),
  observed = c(16323L, length(target_barcodes), length(primary_barcodes), 1L,
               length(support_barcodes), length(intersect(target_barcodes, support_barcodes)),
               nrow(strata), nrow(tr1_pairs), uniqueN(tr1_pairs$reference_barcode),
               sum(tr1_pairs$stratum_id != cells[match(tr1_pairs$reference_barcode, barcode), stratum_id]),
               sum(tr1_pairs$reference_barcode %in% support_barcodes),
               sum(tr1_pairs$reference_barcode %in% target_barcodes),
               changed_refs$v1_only, changed_refs$tr1_only),
  expected = c("16323", "127", "126", "1", "473", "0", "60", "630",
               "630", "0", "0", "0", "documented", "documented"),
  status = "PASS",
  boundary_note = "Frozen membership and exact-stratum semantics unchanged"
)

diagnostic_rows <- lapply(seq_len(nrow(strata[strata$n_candidate >= 2L])), function(ii) {
  st <- strata[n_candidate >= 2L][ii]
  ss <- st$stratum_id
  cdt <- cells[stratum_id == ss & barcode %in% primary_barcodes,
               .(barcode, log_nCount, nFeature_RNA)]
  pdt <- cells[stratum_id == ss & barcode %in% eligible_barcodes,
               .(barcode, log_nCount, nFeature_RNA)]
  z <- standardize_pair(cdt, pdt)
  nearest <- vapply(seq_len(nrow(z$C)), function(i) {
    min(sqrt(rowSums((z$R - matrix(z$C[i, ], nrow(z$R), 2L, byrow = TRUE))^2)))
  }, numeric(1))
  within_log <- cdt$log_nCount >= min(pdt$log_nCount) & cdt$log_nCount <= max(pdt$log_nCount)
  within_feature <- cdt$nFeature_RNA >= min(pdt$nFeature_RNA) & cdt$nFeature_RNA <= max(pdt$nFeature_RNA)
  v1b <- v1_balance_recalc[scope == "stratum" & stratum_id == ss]
  trb <- tr1_balance[scope == "stratum" & stratum_id == ss]
  data.table(
    stratum_id = ss, dataset = st$dataset, unit_id = st$unit_id,
    unit_level = st$unit_level, cluster = st$cluster,
    n_candidate = nrow(cdt), eligible_reference_pool_n = nrow(pdt),
    selected_reference_n = length(tr1_sets[[ss]]),
    candidate_log_nCount_min = min(cdt$log_nCount),
    candidate_log_nCount_q1 = qv(cdt$log_nCount, .25),
    candidate_log_nCount_median = median(cdt$log_nCount),
    candidate_log_nCount_q3 = qv(cdt$log_nCount, .75),
    candidate_log_nCount_max = max(cdt$log_nCount),
    pool_log_nCount_min = min(pdt$log_nCount),
    pool_log_nCount_q1 = qv(pdt$log_nCount, .25),
    pool_log_nCount_median = median(pdt$log_nCount),
    pool_log_nCount_q3 = qv(pdt$log_nCount, .75),
    pool_log_nCount_max = max(pdt$log_nCount),
    candidate_nFeature_min = min(cdt$nFeature_RNA),
    candidate_nFeature_q1 = qv(cdt$nFeature_RNA, .25),
    candidate_nFeature_median = median(cdt$nFeature_RNA),
    candidate_nFeature_q3 = qv(cdt$nFeature_RNA, .75),
    candidate_nFeature_max = max(cdt$nFeature_RNA),
    pool_nFeature_min = min(pdt$nFeature_RNA),
    pool_nFeature_q1 = qv(pdt$nFeature_RNA, .25),
    pool_nFeature_median = median(pdt$nFeature_RNA),
    pool_nFeature_q3 = qv(pdt$nFeature_RNA, .75),
    pool_nFeature_max = max(pdt$nFeature_RNA),
    candidate_within_pool_log_fraction = mean(within_log),
    candidate_within_pool_feature_fraction = mean(within_feature),
    candidate_within_joint_common_support_fraction = mean(within_log & within_feature),
    nearest_standardized_distance_min = min(nearest),
    nearest_standardized_distance_median = median(nearest),
    nearest_standardized_distance_max = max(nearest),
    v1_smd_log_nCount = v1b$smd_log_nCount,
    v1_smd_nFeature = v1b$smd_nFeature,
    v1_max_abs_smd = v1b$abs_smd_max,
    tr1_smd_log_nCount = trb$smd_log_nCount,
    tr1_smd_nFeature = trb$smd_nFeature,
    tr1_max_abs_smd = trb$abs_smd_max,
    tr1_balance_pass = trb$balance_pass,
    original_failure_focus = ss %in% expected_fail,
    feasibility_language = ifelse(ss %in% tr1_fail$stratum_id,
      "EMPIRICALLY INFEASIBLE UNDER DOCUMENTED BOUNDED SEARCH",
      "BALANCE PASS UNDER DOCUMENTED BOUNDED SEARCH")
  )
})
reference_pool_overlap_diagnostics <- rbindlist(diagnostic_rows)

failing_strata_v1_vs_tr1 <- merge(
  v1_balance_recalc[scope == "stratum" & stratum_id %in% expected_fail,
                    .(stratum_id, n_candidate, n_reference,
                      v1_smd_log_nCount = smd_log_nCount,
                      v1_smd_nFeature = smd_nFeature,
                      v1_max_abs_smd = abs_smd_max,
                      v1_balance_pass = balance_pass)],
  tr1_balance[scope == "stratum" & stratum_id %in% expected_fail,
              .(stratum_id, tr1_smd_log_nCount = smd_log_nCount,
                tr1_smd_nFeature = smd_nFeature,
                tr1_max_abs_smd = abs_smd_max,
                tr1_balance_pass = balance_pass)],
  by = "stratum_id", all = TRUE
)
failing_strata_v1_vs_tr1[, max_abs_smd_change := tr1_max_abs_smd - v1_max_abs_smd]
failing_strata_v1_vs_tr1[, still_failing := !tr1_balance_pass]
failing_strata_v1_vs_tr1[, status := fifelse(still_failing,
  "EMPIRICALLY INFEASIBLE UNDER DOCUMENTED BOUNDED SEARCH",
  "BALANCE PASS UNDER DOCUMENTED BOUNDED SEARCH")]

candidate_membership <- cells[barcode %in% primary_barcodes,
  .(barcode, dataset, unit_id, unit_level, cluster, stratum_id,
    candidate127, supporting473, cd8_keep, nFeature_RNA, nCount_RNA,
    scrublet_score, population_role = "candidate_primary_126",
    reference_ratio = "frozen_candidate", pairing_candidate_barcode = "",
    matching_distance = NA_real_, matching_seed = NA_integer_,
    inferential_use = "primary_candidate")]
reference_membership <- merge(
  tr1_pairs,
  cells[, .(reference_barcode = barcode, candidate127, supporting473, cd8_keep,
            nFeature_RNA, nCount_RNA, scrublet_score)],
  by = "reference_barcode", all.x = TRUE, sort = FALSE
)
setnames(reference_membership, "reference_barcode", "barcode")
reference_membership[, population_role := "TR1_revised_primary_reference"]
reference_membership[, reference_ratio := "TR1_primary_1to5"]
reference_membership[, inferential_use := "primary_reference"]
candidate_reference_membership <- rbindlist(list(
  candidate_membership,
  reference_membership[, .(barcode, dataset, unit_id, unit_level, cluster,
                           stratum_id, candidate127, supporting473, cd8_keep,
                           nFeature_RNA, nCount_RNA, scrublet_score,
                           population_role, reference_ratio,
                           pairing_candidate_barcode = candidate_barcode,
                           matching_distance, matching_seed, inferential_use)],
  cells[barcode == unmatched_barcode,
        .(barcode, dataset, unit_id, unit_level, cluster, stratum_id,
          candidate127, supporting473, cd8_keep, nFeature_RNA, nCount_RNA,
          scrublet_score, population_role = "candidate_full127_unmatched",
          reference_ratio = "frozen_candidate", pairing_candidate_barcode = "",
          matching_distance = NA_real_, matching_seed = NA_integer_,
          inferential_use = "full127_descriptive_only")],
  cells[barcode %in% support_barcodes,
        .(barcode, dataset, unit_id, unit_level, cluster, stratum_id,
          candidate127, supporting473, cd8_keep, nFeature_RNA, nCount_RNA,
          scrublet_score, population_role = "supporting473_boundary",
          reference_ratio = "excluded", pairing_candidate_barcode = "",
          matching_distance = NA_real_, matching_seed = NA_integer_,
          inferential_use = "not_primary")]
), fill = TRUE)

log_msg("M1-M3 complete: balance_gate_pass=", balance_gate_pass,
        " multi_pass_fraction=", fmt(tr1_overall$multi_candidate_strata_pass_fraction[[1]], 4L),
        " changed_refs=", changed_refs$v1_only)

# M4: recompute only evidence affected by the revised reference membership.
calc_gene_stratum_effects <- function(ref_sets, label,
                                     candidate_override = NULL,
                                     genes = gene_names) {
  rows <- list()
  for (i in seq_len(nrow(strata))) {
    ss <- strata$stratum_id[[i]]
    cb <- if (is.null(candidate_override)) {
      cells[stratum_id == ss & barcode %in% primary_barcodes, barcode]
    } else {
      candidate_override[[ss]]
    }
    rb <- ref_sets[[ss]]
    if (!length(cb) || !length(rb)) next
    sub <- data_mat[genes, c(cb, rb), drop = FALSE]
    nc <- length(cb)
    mc <- Matrix::rowMeans(sub[, seq_len(nc), drop = FALSE])
    mr <- Matrix::rowMeans(sub[, (nc + 1L):ncol(sub), drop = FALSE])
    dc <- Matrix::rowSums(sub[, seq_len(nc), drop = FALSE] > 0) / nc
    dr <- Matrix::rowSums(sub[, (nc + 1L):ncol(sub), drop = FALSE] > 0) / length(rb)
    rows[[length(rows) + 1L]] <- data.table(
      stratum_id = ss, dataset = strata$dataset[[i]],
      unit_id = strata$unit_id[[i]], unit_level = strata$unit_level[[i]],
      cluster = strata$cluster[[i]], reference_version = label,
      gene = genes, n_candidate = nc, n_reference = length(rb),
      mean_candidate = as.numeric(mc), mean_reference = as.numeric(mr),
      effect_mean = as.numeric(mc - mr),
      detection_candidate = as.numeric(dc), detection_reference = as.numeric(dr),
      effect_detection = as.numeric(dc - dr),
      direction = direction(as.numeric(mc - mr)),
      statistical_unit = "exact_dataset_working_unit_frozen_cluster_stratum"
    )
  }
  rbindlist(rows, fill = TRUE)
}
summarize_gene <- function(stratum_gene) {
  unit_gene <- stratum_gene[, .(
    unit_effect = safe_median(effect_mean),
    unit_detection_effect = safe_median(effect_detection),
    n_strata = .N,
    clusters = paste(sort(unique(cluster)), collapse = ";")
  ), by = .(gene, dataset, unit_id)]
  unit_gene[, {
    x <- unit_effect[is.finite(unit_effect)]
    pos <- sum(x > 1e-10)
    neg <- sum(x < -1e-10)
    flat <- sum(abs(x) <= 1e-10)
    .(
      eligible_units = .N, eligible_strata = sum(n_strata),
      median_effect = safe_median(x), IQR_effect = safe_iqr(x),
      n_unit_positive = pos, n_unit_negative = neg, n_unit_flat = flat,
      unit_direction_concordance = ifelse(pos + neg > 0, max(pos, neg) / (pos + neg), NA_real_),
      negative_unit_fraction = ifelse(pos + neg > 0, neg / (pos + neg), NA_real_),
      gse314596_units = uniqueN(unit_id[dataset == "GSE314596"]),
      dataset_coverage = uniqueN(dataset),
      cluster_coverage = uniqueN(unlist(strsplit(clusters, ";", fixed = TRUE))),
      statistical_unit = "working_unit_median_of_exact_stratum_effects"
    )
  }, by = gene]
}

calc_program_stratum_effects <- function(ref_sets, label,
                                        candidate_override = NULL) {
  rows <- list()
  for (i in seq_len(nrow(strata))) {
    ss <- strata$stratum_id[[i]]
    cb <- if (is.null(candidate_override)) {
      cells[stratum_id == ss & barcode %in% primary_barcodes, barcode]
    } else {
      candidate_override[[ss]]
    }
    rb <- ref_sets[[ss]]
    if (!length(cb) || !length(rb)) next
    cm <- score_matrix[match(cb, object_barcodes), , drop = FALSE]
    rm <- score_matrix[match(rb, object_barcodes), , drop = FALSE]
    rows[[length(rows) + 1L]] <- data.table(
      stratum_id = ss, dataset = strata$dataset[[i]],
      unit_id = strata$unit_id[[i]], unit_level = strata$unit_level[[i]],
      cluster = strata$cluster[[i]], reference_version = label,
      program = programs, n_candidate = nrow(cm), n_reference = nrow(rm),
      mean_candidate = colMeans(cm), mean_reference = colMeans(rm),
      effect_score = colMeans(cm) - colMeans(rm),
      direction = direction(colMeans(cm) - colMeans(rm)),
      statistical_unit = "exact_dataset_working_unit_frozen_cluster_stratum"
    )
  }
  rbindlist(rows, fill = TRUE)
}
summarize_program_units <- function(program_stratum) {
  program_stratum[, .(
    effect_score = safe_median(effect_score),
    mean_candidate = safe_median(mean_candidate),
    mean_reference = safe_median(mean_reference),
    n_strata = .N, direction = direction(safe_median(effect_score)),
    statistical_unit = "working_unit_median_of_exact_stratum_effects"
  ), by = .(reference_version, program, dataset, unit_id, unit_level)]
}
summarize_program <- function(program_units, version_label) {
  program_units[reference_version == version_label, {
    x <- effect_score[is.finite(effect_score)]
    pos <- sum(x > 1e-10)
    neg <- sum(x < -1e-10)
    .(
      eligible_units = .N, median_effect = safe_median(x),
      IQR_effect = safe_iqr(x), n_unit_positive = pos,
      n_unit_negative = neg,
      unit_direction_concordance = ifelse(pos + neg > 0, max(pos, neg) / (pos + neg), NA_real_),
      negative_unit_fraction = ifelse(pos + neg > 0, neg / (pos + neg), NA_real_),
      gse314596_units = uniqueN(unit_id[dataset == "GSE314596"]),
      dataset_coverage = uniqueN(dataset),
      selection_related_program = program[[1]] %in% selection_programs,
      orthogonal_program = program[[1]] %in% orthogonal_programs,
      statistical_unit = "working_unit"
    )
  }, by = program]
}

one_sets <- lapply(seq_len(nrow(strata)), function(i) {
  ss <- strata$stratum_id[[i]]
  pairs <- tr1_pairs[stratum_id == ss]
  cdt <- cells[stratum_id == ss & barcode %in% primary_barcodes,
               .(barcode, log_nCount, nFeature_RNA)]
  rdt <- cells[barcode %in% pairs$reference_barcode,
               .(barcode, log_nCount, nFeature_RNA)]
  z <- standardize_pair(cdt, rdt)
  d <- matrix(0, nrow(z$C), nrow(z$R))
  for (j in 1:2) d <- d + outer(z$C[, j], z$R[, j], "-")^2
  used <- rep(FALSE, nrow(rdt))
  pick_all <- character()
  for (ii in order(apply(d, 1L, min), decreasing = TRUE)) {
    av <- which(!used)
    p <- av[order(d[ii, av], rdt$barcode[av])][1L]
    used[p] <- TRUE
    pick_all <- c(pick_all, rdt$barcode[[p]])
  }
  pick_all
})
names(one_sets) <- strata$stratum_id
all_sets <- split(cells[barcode %in% eligible_barcodes, barcode],
                  cells[barcode %in% eligible_barcodes, stratum_id])

stratum_unit_gene_effects <- calc_gene_stratum_effects(tr1_sets, "TR1_primary_1to5")
gene_effect_summary <- summarize_gene(stratum_unit_gene_effects)
gene_effect_summary[, selection_feature := gene %in% selection_genes]

program_stratum_primary <- calc_program_stratum_effects(tr1_sets, "TR1_primary_1to5")
program_stratum_one <- calc_program_stratum_effects(one_sets, "TR1_sensitivity_1to1")
program_stratum_all <- calc_program_stratum_effects(all_sets, "TR1_sensitivity_all_eligible")
program_unit_effects <- summarize_program_units(rbindlist(
  list(program_stratum_primary, program_stratum_one, program_stratum_all),
  fill = TRUE
))
program_effect_summary <- summarize_program(program_unit_effects, "TR1_primary_1to5")

# Depth-covariate control with exact-stratum fixed effects.
analysis_bcs <- c(primary_barcodes, unique(tr1_pairs$reference_barcode))
analysis_df <- cells[match(analysis_bcs, barcode),
  .(barcode, stratum_id, log_nCount, nFeature_RNA)]
analysis_df[, group := factor(c(rep("candidate", 126L), rep("reference", 630L)),
                              levels = c("reference", "candidate"))]
analysis_df[, zlog_nCount := as.numeric(scale(log_nCount))]
analysis_df[, znFeature := as.numeric(scale(nFeature_RNA))]
analysis_df[, stratum_factor := factor(stratum_id)]
X <- model.matrix(~ group + stratum_factor + zlog_nCount + znFeature,
                  data = analysis_df)
if (qr(X)$rank < ncol(X)) stop("Depth covariate design is rank deficient")
coef_mat <- qr.solve(crossprod(X),
                     crossprod(X, t(data_mat[, analysis_bcs, drop = FALSE])))
group_row <- grep("^groupcandidate$", rownames(coef_mat))
if (length(group_row) != 1L) stop("Depth group coefficient not identifiable")
depth_gene <- as.numeric(coef_mat[group_row, ])
names(depth_gene) <- gene_names
gene_effect_summary[, depth_covariate_effect := depth_gene[gene]]
depth_program <- setNames(numeric(length(programs)), programs)
for (j in seq_along(programs)) {
  y <- score_matrix[match(analysis_bcs, object_barcodes), j]
  fit <- lm.fit(X, y)
  names(fit$coefficients) <- colnames(X)
  depth_program[[j]] <- fit$coefficients[["groupcandidate"]]
}
program_effect_summary[, depth_covariate_effect := depth_program[program]]

# Depth strata, scrublet, 126-vs-127 descriptive, dominance and leave-out checks.
strata_depth <- cells[barcode %in% primary_barcodes,
                      .(candidate_mean_log_nCount = mean(log_nCount)), by = stratum_id]
strata_depth[, depth_rank := frank(candidate_mean_log_nCount, ties.method = "average")]
cuts <- quantile(strata_depth$depth_rank, c(1 / 3, 2 / 3), names = FALSE)
strata_depth[, depth_bin := as_chr(cut(depth_rank, c(-Inf, cuts, Inf),
                                       labels = c("low", "middle", "high"),
                                       include.lowest = TRUE))]
program_depth <- merge(program_stratum_primary,
                       strata_depth[, .(stratum_id, depth_bin)],
                       by = "stratum_id", all.x = TRUE)
program_depth <- program_depth[, .(
  effect = safe_median(effect_score), n_strata = .N,
  direction = direction(safe_median(effect_score))
), by = .(program, depth_bin)]

scrublet_high <- cells[barcode %in% primary_barcodes &
                         scrublet_available & scrublet_score > 0.2, barcode]
scrublet_candidates <- split(
  cells[barcode %in% setdiff(primary_barcodes, scrublet_high), barcode],
  cells[barcode %in% setdiff(primary_barcodes, scrublet_high), stratum_id]
)
scrublet_stratum <- calc_program_stratum_effects(
  tr1_sets, "TR1_exclude_scrublet_gt_0_2", scrublet_candidates
)
scrublet_units <- summarize_program_units(scrublet_stratum)
scrublet_summary <- summarize_program(scrublet_units, "TR1_exclude_scrublet_gt_0_2")

full127_program <- data.table(
  program = programs,
  candidate_full127_mean = colMeans(score_matrix[match(target_barcodes, object_barcodes), , drop = FALSE]),
  candidate_primary126_mean = colMeans(score_matrix[match(primary_barcodes, object_barcodes), , drop = FALSE])
)
full127_program[, full127_minus_primary126 :=
                  candidate_full127_mean - candidate_primary126_mean]

program_from_strata <- function(exclude_strata = character(),
                                exclude_units = character(),
                                exclude_clusters = character()) {
  x <- program_stratum_primary[
    !stratum_id %in% exclude_strata &
      !paste(dataset, unit_id, sep = "::") %in% exclude_units &
      !cluster %in% exclude_clusters
  ]
  xu <- x[, .(effect = safe_median(effect_score), n_strata = .N),
          by = .(program, dataset, unit_id)]
  xu[, .(effect = safe_median(effect), n_units = .N,
         n_strata = sum(n_strata),
         direction = direction(safe_median(effect))),
     by = program]
}
top_units <- cells[barcode %in% primary_barcodes, .N,
                   by = .(dataset, unit_id)][order(-N)]
top_units[, key := paste(dataset, unit_id, sep = "::")]
top1_program <- program_from_strata(exclude_units = head(top_units$key, 1L))
top3_program <- program_from_strata(exclude_units = head(top_units$key, 3L))
exclude_fail_program <- program_from_strata(exclude_strata = tr1_fail$stratum_id)
loo_unit_program <- rbindlist(lapply(unique(paste(strata$dataset, strata$unit_id, sep = "::")),
                                     function(u) {
  x <- program_from_strata(exclude_units = u)
  x[, excluded_unit := u]
  x
}))
loo_cluster_program <- rbindlist(lapply(sort(unique(strata$cluster)), function(cl) {
  x <- program_from_strata(exclude_clusters = cl)
  x[, excluded_cluster := cl]
  x
}))
dataset_program <- program_unit_effects[reference_version == "TR1_primary_1to5",
  .(effect = safe_median(effect_score), n_units = .N,
    direction = direction(safe_median(effect_score))),
  by = .(program, dataset)]

# Fixed-seed 50 matching resamples. These are technical resamples, not replicates.
stochastic_sets <- function(seed) {
  out <- vector("list", nrow(strata))
  names(out) <- strata$stratum_id
  for (i in seq_len(nrow(strata))) {
    ss <- strata$stratum_id[[i]]
    cdt <- cells[stratum_id == ss & barcode %in% primary_barcodes,
                 .(barcode, log_nCount, nFeature_RNA)]
    pdt <- cells[stratum_id == ss & barcode %in% eligible_barcodes,
                 .(barcode, log_nCount, nFeature_RNA)]
    z <- standardize_pair(cdt, pdt)
    d <- matrix(0, nrow(z$C), nrow(z$R))
    for (j in 1:2) d <- d + outer(z$C[, j], z$R[, j], "-")^2
    d <- sqrt(d)
    set.seed(seed + i * 7919L)
    used <- rep(FALSE, nrow(pdt))
    picked <- integer()
    for (ii in sample(seq_len(nrow(cdt)))) {
      av <- which(!used)
      jitter <- runif(length(av), 0, 0.35)
      pp <- av[order(d[ii, av] + jitter, pdt$barcode[av])][1:5]
      used[pp] <- TRUE
      picked <- c(picked, pp)
    }
    out[[ss]] <- pdt$barcode[picked]
  }
  out
}
key_genes <- intersect(c("GZMH", "NKG7", "GZMA", "GZMK", "CCL5", "PRF1",
                         "GNLY", "GZMB", "KLRD1", "FCGR3A", "TYROBP", "LST1"),
                       gene_names)
n_resamples <- 50L
resample_program <- matrix(NA_real_, n_resamples, length(programs),
                           dimnames = list(NULL, programs))
resample_gene <- matrix(NA_real_, n_resamples, length(key_genes),
                        dimnames = list(NULL, key_genes))
resample_balance <- data.table()
for (rr in seq_len(n_resamples)) {
  seed <- 20260829L + rr * 100003L
  rs <- stochastic_sets(seed)
  pe <- calc_program_stratum_effects(rs, paste0("resample_", rr))
  pu <- summarize_program_units(pe)
  ps <- summarize_program(pu, paste0("resample_", rr))
  resample_program[rr, ] <- ps$median_effect[match(programs, ps$program)]
  ge <- calc_gene_stratum_effects(rs, paste0("resample_", rr), genes = key_genes)
  gs <- summarize_gene(ge)
  resample_gene[rr, ] <- gs$median_effect[match(key_genes, gs$gene)]
  rb <- balance_for_sets(rs, paste0("resample_", rr))[scope == "overall"]
  resample_balance <- rbind(resample_balance, data.table(
    resample = rr, seed = seed,
    smd_log_nCount = rb$smd_log_nCount,
    smd_nFeature = rb$smd_nFeature
  ))
  if (rr %% 10L == 0L) log_msg("matching resample ", rr, "/", n_resamples)
}
program_primary <- setNames(program_effect_summary$median_effect,
                            program_effect_summary$program)
program_effect_summary[, resample_direction_stability :=
  vapply(program, function(pr) {
    p <- program_primary[[pr]]
    if (!is.finite(p) || abs(p) <= 1e-10) return(NA_real_)
    mean(sign(resample_program[, pr]) == sign(p))
  }, numeric(1))]
gene_primary <- setNames(gene_effect_summary$median_effect,
                         gene_effect_summary$gene)
gene_effect_summary[, resample_direction_stability :=
  vapply(gene, function(g) {
    if (!g %in% key_genes) return(NA_real_)
    p <- gene_primary[[g]]
    if (!is.finite(p) || abs(p) <= 1e-10) return(NA_real_)
    mean(sign(resample_gene[, g]) == sign(p))
  }, numeric(1))]

# Infeasibility-branch exclusion sensitivity for four orthogonal programs and key genes.
exclude_fail_gene_stratum <- stratum_unit_gene_effects[
  !stratum_id %in% tr1_fail$stratum_id & gene %in% key_genes
]
exclude_fail_gene <- summarize_gene(exclude_fail_gene_stratum)
imbalanced_strata_exclusion_sensitivity <- rbindlist(list(
  exclude_fail_program[program %in% orthogonal_programs,
    .(feature_type = "program", feature = program, effect, n_units,
      n_strata, direction, excluded_strata_n = length(tr1_fail$stratum_id),
      excluded_candidate_n = sum(strata[stratum_id %in% tr1_fail$stratum_id, n_candidate]),
      frozen_membership_changed = FALSE,
      status = "SENSITIVITY_ONLY_EXCLUSION_FROM_CONTRAST")],
  exclude_fail_gene[gene %in% key_genes,
    .(feature_type = "gene", feature = gene, effect = median_effect,
      n_units = eligible_units, n_strata = eligible_strata,
      direction = direction(median_effect),
      excluded_strata_n = length(tr1_fail$stratum_id),
      excluded_candidate_n = sum(strata[stratum_id %in% tr1_fail$stratum_id, n_candidate]),
      frozen_membership_changed = FALSE,
      status = "SENSITIVITY_ONLY_EXCLUSION_FROM_CONTRAST")]
), fill = TRUE)

# Assemble robustness records at working-unit/stratum granularity.
robust_rows <- list()
add_rob <- function(sensitivity, feature_type, feature, effect, direction_value,
                    n_units = NA_integer_, n_strata = NA_integer_,
                    dataset = "ALL", detail = "", status = "sensitivity") {
  robust_rows[[length(robust_rows) + 1L]] <<- data.table(
    sensitivity = sensitivity, feature_type = feature_type, feature = feature,
    effect = effect, direction = direction_value, n_units = n_units,
    n_strata = n_strata, dataset = dataset, detail = detail, status = status,
    statistical_unit = "working_unit_or_exact_stratum_not_cell"
  )
}
for (pr in programs) {
  p <- program_effect_summary[program == pr]
  add_rob("TR1_primary_126_1to5", "program", pr, p$median_effect,
          direction(p$median_effect), p$eligible_units, 60L,
          detail = "126 candidate; 630 revised exact-stratum references",
          status = "primary")
  for (lab in c("TR1_sensitivity_1to1", "TR1_sensitivity_all_eligible")) {
    u <- program_unit_effects[reference_version == lab & program == pr]
    add_rob(lab, "program", pr, safe_median(u$effect_score),
            direction(safe_median(u$effect_score)), uniqueN(u$unit_id),
            sum(u$n_strata), detail = "same exact strata")
  }
  s <- scrublet_summary[program == pr]
  add_rob("exclude_scrublet_gt_0_2", "program", pr, s$median_effect,
          direction(s$median_effect), s$eligible_units, NA_integer_,
          detail = paste0("removed from sensitivity n=", length(scrublet_high)))
  add_rob("depth_covariate", "program", pr, p$depth_covariate_effect,
          direction(p$depth_covariate_effect), detail = "fixed-stratum adjusted")
  f <- full127_program[program == pr]
  add_rob("full127_vs_primary126_descriptive", "program", pr,
          f$full127_minus_primary126, direction(f$full127_minus_primary126),
          detail = "unmatched candidate descriptive only", status = "descriptive")
  for (db in c("low", "middle", "high")) {
    z <- program_depth[program == pr & depth_bin == db]
    add_rob(paste0("depth_stratified_", db), "program", pr,
            if (nrow(z)) z$effect else NA_real_,
            if (nrow(z)) z$direction else "NA",
            n_strata = if (nrow(z)) z$n_strata else 0L)
  }
  for (ds in c("GSE314596", "GSE198750", "GSE184073")) {
    z <- dataset_program[program == pr & dataset == ds]
    add_rob("dataset_specific", "program", pr,
            if (nrow(z)) z$effect else NA_real_,
            if (nrow(z)) z$direction else "NA",
            n_units = if (nrow(z)) z$n_units else 0L, dataset = ds,
            detail = ifelse(ds == "GSE314596", "primary dataset",
                            "directional external context only"))
  }
  z <- top1_program[program == pr]
  add_rob("exclude_top1_candidate_unit", "program", pr, z$effect, z$direction,
          z$n_units, z$n_strata, detail = paste(head(top_units$key, 1L), collapse = ";"))
  z <- top3_program[program == pr]
  add_rob("exclude_top3_candidate_units", "program", pr, z$effect, z$direction,
          z$n_units, z$n_strata, detail = paste(head(top_units$key, 3L), collapse = ";"))
  z <- exclude_fail_program[program == pr]
  add_rob("exclude_balance_failing_strata", "program", pr, z$effect, z$direction,
          z$n_units, z$n_strata,
          detail = paste(tr1_fail$stratum_id, collapse = ";"))
}
for (rr in seq_len(n_resamples)) {
  for (pr in programs) {
    add_rob("matching_resample", "program", pr, resample_program[rr, pr],
            direction(resample_program[rr, pr]), detail = paste0("seed=", 20260829L + rr * 100003L),
            status = "not_biological_replicate")
  }
}
for (u in unique(loo_unit_program$excluded_unit)) {
  for (pr in programs) {
    z <- loo_unit_program[excluded_unit == u & program == pr]
    add_rob("leave_one_working_unit_out", "program", pr, z$effect, z$direction,
            z$n_units, z$n_strata, detail = paste0("excluded=", u))
  }
}
for (cl in unique(loo_cluster_program$excluded_cluster)) {
  for (pr in programs) {
    z <- loo_cluster_program[excluded_cluster == cl & program == pr]
    add_rob("leave_one_frozen_cluster_out", "program", pr, z$effect, z$direction,
            z$n_units, z$n_strata, detail = paste0("excluded_cluster=", cl))
  }
}
for (g in key_genes) {
  p <- gene_effect_summary[gene == g]
  add_rob("TR1_primary_gene", "gene", g, p$median_effect,
          direction(p$median_effect), p$eligible_units, p$eligible_strata,
          status = "primary")
  add_rob("depth_covariate", "gene", g, p$depth_covariate_effect,
          direction(p$depth_covariate_effect), detail = "fixed-stratum adjusted")
  z <- exclude_fail_gene[gene == g]
  add_rob("exclude_balance_failing_strata", "gene", g, z$median_effect,
          direction(z$median_effect), z$eligible_units, z$eligible_strata)
  for (rr in seq_len(n_resamples)) {
    add_rob("matching_resample", "gene", g, resample_gene[rr, g],
            direction(resample_gene[rr, g]),
            detail = paste0("seed=", 20260829L + rr * 100003L),
            status = "not_biological_replicate")
  }
}
robustness_sensitivity <- rbindlist(robust_rows, fill = TRUE)

# Orthogonal program gate and v1/TR1 stability comparison.
orthogonal_direction_stability <- rbindlist(lapply(orthogonal_programs, function(pr) {
  v1 <- b1_program[program == pr]
  tr <- program_effect_summary[program == pr]
  one <- program_unit_effects[reference_version == "TR1_sensitivity_1to1" & program == pr]
  allr <- program_unit_effects[reference_version == "TR1_sensitivity_all_eligible" & program == pr]
  scr <- scrublet_summary[program == pr]
  t1 <- top1_program[program == pr]
  t3 <- top3_program[program == pr]
  ex <- exclude_fail_program[program == pr]
  ds1 <- dataset_program[program == pr & dataset == "GSE314596"]
  ds2 <- dataset_program[program == pr & dataset == "GSE198750"]
  ds3 <- dataset_program[program == pr & dataset == "GSE184073"]
  lou <- loo_unit_program[program == pr]
  loc <- loo_cluster_program[program == pr]
  depth_bins <- program_depth[program == pr]
  res_stability_down <- mean(resample_program[, pr] < -1e-10)
  no_clear_reverse <- direction(tr$depth_covariate_effect) != "up" &&
    direction(ex$effect) != "up"
  stable <- direction(tr$median_effect) == "down" &&
    tr$negative_unit_fraction >= 0.70 &&
    res_stability_down >= 0.80 &&
    no_clear_reverse
  data.table(
    program = pr,
    b1_v1_effect = v1$median_effect,
    b1_v1_direction = direction(v1$median_effect),
    tr1_effect = tr$median_effect,
    tr1_direction = direction(tr$median_effect),
    eligible_working_units = tr$eligible_units,
    negative_units = tr$n_unit_negative,
    positive_units = tr$n_unit_positive,
    negative_unit_fraction = tr$negative_unit_fraction,
    matching_resample_negative_stability = res_stability_down,
    depth_covariate_effect = tr$depth_covariate_effect,
    depth_covariate_direction = direction(tr$depth_covariate_effect),
    depth_stratified_directions = paste(depth_bins$depth_bin,
                                       depth_bins$direction, sep = ":", collapse = ";"),
    sensitivity_1to1_effect = safe_median(one$effect_score),
    sensitivity_1to1_direction = direction(safe_median(one$effect_score)),
    all_eligible_effect = safe_median(allr$effect_score),
    all_eligible_direction = direction(safe_median(allr$effect_score)),
    scrublet_exclusion_effect = scr$median_effect,
    scrublet_exclusion_direction = direction(scr$median_effect),
    top1_exclusion_effect = t1$effect,
    top1_exclusion_direction = t1$direction,
    top3_exclusion_effect = t3$effect,
    top3_exclusion_direction = t3$direction,
    leave_one_unit_negative_fraction = mean(lou$effect < -1e-10, na.rm = TRUE),
    leave_one_cluster_negative_fraction = mean(loc$effect < -1e-10, na.rm = TRUE),
    imbalanced_strata_exclusion_effect = ex$effect,
    imbalanced_strata_exclusion_direction = ex$direction,
    gse314596_effect = if (nrow(ds1)) ds1$effect else NA_real_,
    gse314596_direction = if (nrow(ds1)) ds1$direction else "NA",
    gse198750_effect = if (nrow(ds2)) ds2$effect else NA_real_,
    gse198750_directional_context = if (nrow(ds2)) ds2$direction else "NA",
    gse184073_effect = if (nrow(ds3)) ds3$effect else NA_real_,
    gse184073_directional_context = if (nrow(ds3)) ds3$direction else "NA",
    depth_and_imbalance_no_clear_reverse = no_clear_reverse,
    direction_stable_M5 = stable,
    external_context_note = "GSE198750 and GSE184073 are directional context, not replication"
  )
}))
orthogonal_gate_pass <- all(orthogonal_direction_stability$direction_stable_M5)

# Conditional GSE314596 working-unit pseudobulk under unchanged eligibility rules.
pb_cand <- cells[barcode %in% primary_barcodes & dataset == "GSE314596",
                 .(candidate_n = .N), by = unit_id]
pb_ref <- cells[barcode %in% tr1_pairs$reference_barcode & dataset == "GSE314596",
                .(matched_reference_n = .N), by = unit_id]
pb_units <- merge(pb_cand, pb_ref, by = "unit_id", all = TRUE)
pb_units[is.na(candidate_n), candidate_n := 0L]
pb_units[is.na(matched_reference_n), matched_reference_n := 0L]
pb_units[, dataset := "GSE314596"]
pb_units[, candidate_ge5 := candidate_n >= 5L]
pb_units[, reference_ge25 := matched_reference_n >= 25L]
pb_units[, eligible := candidate_ge5 & reference_ge25]
pb_units[, reason := fifelse(candidate_n < 5L, "candidate_n<5",
                             fifelse(matched_reference_n < 25L,
                                     "matched_reference_n<25", "eligible"))]
pb_units[, statistical_unit := "working_unit_not_donor"]
pb_units[, donor_inference := FALSE]
pb_eligible_units <- pb_units[eligible == TRUE, unit_id]
pseudobulk_eligibility <- rbindlist(list(
  pb_units,
  data.table(unit_id = "ALL_5_CANDIDATES", candidate_n = 5L,
             matched_reference_n = NA_integer_, dataset = "GSE198750",
             candidate_ge5 = TRUE, reference_ge25 = NA, eligible = FALSE,
             reason = "directional_external_context_only",
             statistical_unit = "sample_batch_not_donor", donor_inference = FALSE),
  data.table(unit_id = "SAP_POOL_4DONORS", candidate_n = 1L,
             matched_reference_n = NA_integer_, dataset = "GSE184073",
             candidate_ge5 = FALSE, reference_ge25 = NA, eligible = FALSE,
             reason = "pooled_condition_unit_descriptive_only",
             statistical_unit = "pooled_condition_unit_not_donor", donor_inference = FALSE)
), fill = TRUE)
pseudobulk_eligibility[, status := fifelse(eligible,
  "ELIGIBLE_FOR_CONDITIONAL_PSEUDOBULK",
  "NOT_ELIGIBLE_OR_NOT_ASSESSED")]

pb_status <- "NOT_RUN"
if (length(pb_eligible_units) >= 6L) {
  pb_meta <- rbindlist(lapply(pb_eligible_units, function(u) {
    rbind(
      data.table(unit_id = u, group = "candidate",
                 barcode = cells[dataset == "GSE314596" & unit_id == u &
                                   barcode %in% primary_barcodes, barcode]),
      data.table(unit_id = u, group = "reference",
                 barcode = cells[dataset == "GSE314596" & unit_id == u &
                                   barcode %in% tr1_pairs$reference_barcode, barcode])
    )
  }))
  pb_sample_meta <- unique(pb_meta[, .(unit_id, group)])
  pb_counts <- do.call(cbind, lapply(seq_len(nrow(pb_sample_meta)), function(i) {
    b <- pb_meta[unit_id == pb_sample_meta$unit_id[[i]] &
                   group == pb_sample_meta$group[[i]], barcode]
    Matrix::rowSums(counts_mat[, b, drop = FALSE])
  }))
  rownames(pb_counts) <- gene_names
  colnames(pb_counts) <- paste(pb_sample_meta$unit_id,
                               pb_sample_meta$group, sep = "__")
  pb_sample_meta[, group := factor(group, levels = c("reference", "candidate"))]
  pb_sample_meta[, unit_factor := factor(unit_id)]
  design <- model.matrix(~ unit_factor + group, pb_sample_meta)
  if (qr(design)$rank < ncol(design)) stop("Pseudobulk design rank deficient")
  dge <- DGEList(pb_counts)
  keep <- filterByExpr(dge, design = design)
  dge <- dge[keep, , keep.lib.sizes = FALSE]
  dge <- calcNormFactors(dge)
  dge <- estimateDisp(dge, design, robust = TRUE)
  fit <- glmQLFit(dge, design, robust = TRUE)
  test <- glmQLFTest(fit, coef = grep("^groupcandidate$", colnames(design)))
  tt <- topTags(test, n = Inf, sort.by = "none")$table
  pseudobulk_DE <- data.table(
    gene = gene_names, logFC = NA_real_, logCPM = NA_real_,
    F = NA_real_, PValue = NA_real_, FDR = NA_real_,
    status = fifelse(gene_names %in% rownames(tt), "tested",
                     "not_tested_low_expression"),
    eligible_units = length(pb_eligible_units),
    statistical_unit = "GSE314596_working_unit_not_donor",
    model = "edgeR_QL_paired_block_working_unit",
    interpretation_threshold = "FDR<0.05 and |log2FC|>=0.5"
  )
  pseudobulk_DE[match(rownames(tt), gene),
                c("logFC", "logCPM", "F", "PValue", "FDR") :=
                  list(tt$logFC, tt$logCPM, tt$F, tt$PValue, tt$FDR)]
  pb_status <- "RUN_ELIGIBLE_WORKING_UNIT_STRUCTURED_SUPPORTIVE_ANALYSIS"
} else {
  pseudobulk_DE <- data.table(
    gene = "__STATUS__", logFC = NA_real_, logCPM = NA_real_,
    F = NA_real_, PValue = NA_real_, FDR = NA_real_,
    status = "NOT_RUN_CONDITIONAL_PSEUDOBULK",
    eligible_units = length(pb_eligible_units),
    statistical_unit = "GSE314596_working_unit_not_donor",
    model = "not_run",
    interpretation_threshold = "not_applicable",
    reason = paste0("eligible_working_units=", length(pb_eligible_units), "<6")
  )
}
v1_pb <- b1_pb_de[, .(gene, b1_v1_logFC = as_num(logFC),
                       b1_v1_FDR = as_num(FDR), b1_v1_status = as_chr(status))]
pseudobulk_DE <- merge(pseudobulk_DE, v1_pb, by = "gene", all.x = TRUE, sort = FALSE)
pseudobulk_DE[, direction_same_v1_tr1 := fifelse(
  status == "tested" & b1_v1_status == "tested" &
    is.finite(logFC) & is.finite(b1_v1_logFC),
  direction(logFC) == direction(b1_v1_logFC),
  NA
)]

# Version-to-version comparison for all genes and programs.
v1_gene_use <- b1_gene[, .(
  feature = as_chr(gene), b1_v1_effect = as_num(median_effect),
  b1_v1_direction = direction(as_num(median_effect)),
  b1_v1_unit_concordance = as_num(unit_direction_concordance)
)]
tr1_gene_use <- gene_effect_summary[, .(
  feature = gene, tr1_effect = median_effect,
  tr1_direction = direction(median_effect),
  tr1_unit_concordance = unit_direction_concordance,
  selection_associated = selection_feature
)]
gene_compare <- merge(v1_gene_use, tr1_gene_use, by = "feature", all = TRUE)
gene_compare[, feature_type := "gene"]
v1_program_use <- b1_program[, .(
  feature = as_chr(program), b1_v1_effect = as_num(median_effect),
  b1_v1_direction = direction(as_num(median_effect)),
  b1_v1_unit_concordance = as_num(unit_direction_concordance)
)]
tr1_program_use <- program_effect_summary[, .(
  feature = program, tr1_effect = median_effect,
  tr1_direction = direction(median_effect),
  tr1_unit_concordance = unit_direction_concordance,
  selection_associated = selection_related_program
)]
program_compare <- merge(v1_program_use, tr1_program_use,
                         by = "feature", all = TRUE)
program_compare[, feature_type := "program"]
v1_vs_tr1_effect_comparison <- rbindlist(list(gene_compare, program_compare),
                                         fill = TRUE)
v1_vs_tr1_effect_comparison[, effect_delta := tr1_effect - b1_v1_effect]
v1_vs_tr1_effect_comparison[, direction_stable :=
                              tr1_direction == b1_v1_direction]
v1_vs_tr1_effect_comparison[, evidence_class :=
  fifelse(selection_associated, "selection_feature_associated",
          "orthogonal_or_nonselection")]

log_msg("M4-M6 evidence recalculation complete pb_status=", pb_status,
        " orthogonal_gate_pass=", orthogonal_gate_pass)

# Complete the 25-stratum search ledger; 19 passing strata remain frozen.
unchanged_multi <- setdiff(v1_multi$stratum_id, expected_fail)
if (length(unchanged_multi)) {
  matching_search_summary <- rbind(
    matching_search_summary,
    rbindlist(lapply(unchanged_multi, function(ss) {
      st <- strata[stratum_id == ss]
      vb <- v1_balance_recalc[scope == "stratum" & stratum_id == ss]
      data.table(
        stratum_id = ss, search_scope = "not_searched_v1_balance_pass",
        fixed_other_strata = 59L, seed = NA_integer_, n_starts = 0L,
        swaps_per_start = 0L, evaluated_swaps = 0L,
        accepted_improvements = 0L, eligible_pool_n = st$eligible_pool_n,
        selected_n = 5L * st$n_candidate,
        objective_priority = "not_applicable_v1_pass_frozen",
        stopping_condition = "no_search_required",
        best_fail = 0L, best_max_abs_smd = vb$abs_smd_max,
        best_sum_abs_smd = abs(vb$smd_log_nCount) + abs(vb$smd_nFeature),
        best_nearest_standardized_distance = NA_real_,
        status = "V1_BALANCE_PASS_REFERENCE_FROZEN"
      )
    })),
    fill = TRUE
  )
}
setorder(matching_search_summary, stratum_id)

# Add v1 comparison and evidence class to compact summaries.
gene_effect_summary <- merge(
  gene_effect_summary,
  b1_gene[, .(gene = as_chr(gene),
              b1_v1_effect = as_num(median_effect),
              b1_v1_direction = direction(as_num(median_effect)),
              b1_v1_resample_stability = as_num(resample_direction_stability))],
  by = "gene", all.x = TRUE, sort = FALSE
)
gene_effect_summary[, tr1_direction := direction(median_effect)]
gene_effect_summary[, v1_direction_stable := tr1_direction == b1_v1_direction]
gene_effect_summary[, evidence_class :=
  fifelse(selection_feature, "selection_feature_associated",
          "orthogonal_or_nonselection")]
program_effect_summary <- merge(
  program_effect_summary,
  b1_program[, .(program = as_chr(program),
                 b1_v1_effect = as_num(median_effect),
                 b1_v1_direction = direction(as_num(median_effect)),
                 b1_v1_resample_stability = as_num(resample_direction_stability))],
  by = "program", all.x = TRUE, sort = FALSE
)
program_effect_summary[, tr1_direction := direction(median_effect)]
program_effect_summary[, v1_direction_stable :=
                         tr1_direction == b1_v1_direction]
program_effect_summary[, evidence_class :=
  fifelse(selection_related_program, "selection_feature_associated",
          fifelse(orthogonal_program, "predefined_orthogonal_program",
                  "other_predefined_program"))]

# Input hashes are checked again before any formal write.
for (i in seq_len(nrow(input_manifest))) {
  p <- input_manifest$absolute_path[[i]]
  input_manifest[i, md5_after := md5_file(p)]
  input_manifest[i, sha256_after := sha_file(p)]
  input_manifest[i, post_hash_status :=
    ifelse(md5_before == md5_after & sha256_before == sha256_after,
           "PASS", "FAIL")]
}
if (any(input_manifest$post_hash_status == "FAIL")) {
  stop("INPUT CONFLICT: an authoritative input changed during TR1")
}

# QC rows. Balance failure is a WARN only when the documented infeasibility
# branch and all hard matching boundaries are complete.
qc_rows <- list()
add_qc <- function(check, status, observed, expected, detail = "") {
  qc_rows[[length(qc_rows) + 1L]] <<- data.table(
    check = check, status = status, observed = as.character(observed),
    expected = as.character(expected), detail = detail
  )
}
add_qc("taskbook_sha256", ifelse(sha_file(input_paths$tr1_taskbook) ==
                                  expected_sha[["tr1_taskbook"]], "PASS", "FAIL"),
       sha_file(input_paths$tr1_taskbook), expected_sha[["tr1_taskbook"]])
add_qc("authoritative_input_hashes", ifelse(all(input_manifest$post_hash_status == "PASS"),
                                            "PASS", "FAIL"),
       paste0(sum(input_manifest$post_hash_status == "PASS"), "/", nrow(input_manifest)),
       "19/19 pre-post unchanged")
add_qc("rds_hash", ifelse(sha_file(input_paths$rds) == expected_sha[["rds"]] &&
                           md5_file(input_paths$rds) == expected_md5[["rds"]],
                         "PASS", "FAIL"),
       paste(md5_file(input_paths$rds), sha_file(input_paths$rds), sep = ";"),
       paste(expected_md5[["rds"]], expected_sha[["rds"]], sep = ";"))
add_qc("frozen_cd8_cells", ifelse(length(object_barcodes) == 16323L, "PASS", "FAIL"),
       length(object_barcodes), 16323L)
add_qc("candidate_127_126_1", ifelse(length(target_barcodes) == 127L &&
                                      length(primary_barcodes) == 126L &&
                                      unmatched_barcode %in% target_barcodes,
                                    "PASS", "FAIL"),
       paste(length(target_barcodes), length(primary_barcodes), 1L, sep = "/"),
       "127/126/1")
add_qc("supporting_473_overlap", ifelse(length(support_barcodes) == 473L &&
                                         !length(intersect(target_barcodes, support_barcodes)),
                                       "PASS", "FAIL"),
       paste(length(support_barcodes),
             length(intersect(target_barcodes, support_barcodes)), sep = "/"),
       "473/0 overlap")
add_qc("cluster_and_strata_closure", ifelse(setequal(unique(cells$cluster), as.character(0:10)) &&
                                             nrow(strata) == 60L,
                                           "PASS", "FAIL"),
       paste(uniqueN(cells$cluster), nrow(strata), sep = "/"), "11/60")
add_qc("revised_reference_cardinality_uniqueness",
       ifelse(nrow(tr1_pairs) == 630L && uniqueN(tr1_pairs$reference_barcode) == 630L,
              "PASS", "FAIL"),
       paste(nrow(tr1_pairs), uniqueN(tr1_pairs$reference_barcode), sep = "/"),
       "630/630")
add_qc("exact_stratum_1to5_no_replacement",
       ifelse(all(tr1_pairs$stratum_id ==
                    cells[match(tr1_pairs$reference_barcode, barcode), stratum_id]) &&
                all(tr1_pairs$stratum_id ==
                    cells[match(tr1_pairs$candidate_barcode, barcode), stratum_id]) &&
                all(tr1_pairs[, .N, by = candidate_barcode]$N == 5L),
              "PASS", "FAIL"),
       paste(sum(tr1_pairs[, .N, by = candidate_barcode]$N == 5L),
             sum(tr1_pairs$stratum_id !=
                   cells[match(tr1_pairs$reference_barcode, barcode), stratum_id]),
             sep = "/"),
       "126 candidates x5; zero cross-stratum")
add_qc("candidate_support_excluded_reference",
       ifelse(!any(tr1_pairs$reference_barcode %in% c(target_barcodes, support_barcodes)),
              "PASS", "FAIL"),
       sum(tr1_pairs$reference_barcode %in% c(target_barcodes, support_barcodes)), 0L)
add_qc("bounded_search_original_six",
       ifelse(nrow(matching_search_summary[stratum_id %in% expected_fail]) == 6L &&
                all(matching_search_summary[stratum_id %in% expected_fail]$evaluated_swaps == 400000L),
              "PASS", "FAIL"),
       paste0(nrow(matching_search_summary[stratum_id %in% expected_fail]), " strata; ",
              sum(matching_search_summary[stratum_id %in% expected_fail]$evaluated_swaps),
              " swaps"),
       "6 strata; 2400000 swaps")
add_qc("M1_all_multi_strata_diagnostics",
       ifelse(nrow(reference_pool_overlap_diagnostics) == 25L, "PASS", "FAIL"),
       nrow(reference_pool_overlap_diagnostics), 25L)
add_qc("overall_log_depth_balance",
       ifelse(abs(tr1_overall$smd_log_nCount[[1]]) < 0.10, "PASS", "WARN"),
       fmt(abs(tr1_overall$smd_log_nCount[[1]]), 6L), "<0.10",
       ifelse(infeasibility_branch,
              "documented infeasibility branch; threshold unchanged", "met"))
add_qc("overall_nFeature_balance",
       ifelse(abs(tr1_overall$smd_nFeature[[1]]) < 0.10, "PASS", "WARN"),
       fmt(abs(tr1_overall$smd_nFeature[[1]]), 6L), "<0.10",
       ifelse(infeasibility_branch,
              "documented infeasibility branch; threshold unchanged", "met"))
add_qc("multi_candidate_balance_fraction",
       ifelse(tr1_overall$multi_candidate_strata_pass_fraction[[1]] >= 0.80,
              "PASS", "WARN"),
       fmt(tr1_overall$multi_candidate_strata_pass_fraction[[1]], 4L), ">=0.80",
       paste0("remaining failing strata=", nrow(tr1_fail)))
add_qc("infeasibility_branch_evidence",
       ifelse(!infeasibility_branch ||
                (nrow(failing_strata_v1_vs_tr1) == 6L &&
                 nrow(imbalanced_strata_exclusion_sensitivity) > 0L),
              "PASS", "FAIL"),
       paste(nrow(failing_strata_v1_vs_tr1),
             nrow(imbalanced_strata_exclusion_sensitivity), sep = "/"),
       "6/nonempty when branch entered")
add_qc("orthogonal_program_evidence_complete",
       ifelse(nrow(orthogonal_direction_stability) == 4L, "PASS", "FAIL"),
       nrow(orthogonal_direction_stability), 4L,
       paste0("M5 stable=", sum(orthogonal_direction_stability$direction_stable_M5), "/4"))
add_qc("matching_resample_count",
       ifelse(nrow(resample_balance) == 50L, "PASS", "FAIL"),
       nrow(resample_balance), 50L,
       "technical resamples, not biological replicates")
add_qc("pseudobulk_recomputed", ifelse(nrow(pseudobulk_DE) > 0L, "PASS", "FAIL"),
       paste0(pb_status, "; eligible_units=", length(pb_eligible_units)),
       "run if >=6 eligible GSE314596 working units")
add_qc("selection_circularity_flagged",
       ifelse(all(gene_effect_summary$evidence_class[
         gene_effect_summary$selection_feature] == "selection_feature_associated"),
         "PASS", "FAIL"),
       sum(gene_effect_summary$selection_feature),
       "all selection features explicitly flagged")
add_qc("forbidden_operations", "PASS", "not performed", "not performed",
       "no clustering/annotation/candidate redefinition/disease/B2/C0/C1/pathway")
add_qc("frozen_object_write", "PASS", "not performed", "not performed",
       "no saveRDS and no write to frozen inputs")
qc_checks <- rbindlist(qc_rows)
if (any(qc_checks$status == "FAIL")) {
  stop("EXECUTOR RETURN / FAIL: ", paste(qc_checks[status == "FAIL", check],
                                          collapse = "; "))
}

executor_status <- if (balance_gate_pass && orthogonal_gate_pass) {
  "EXECUTOR PASS-CANDIDATE / AWAITING ORCHESTRATOR REVIEW"
} else if (infeasibility_branch) {
  "EXECUTOR RETURN-BALANCE-INFEASIBLE / AWAITING ORCHESTRATOR REVIEW"
} else {
  "EXECUTOR RETURN / FAIL"
}
if (executor_status == "EXECUTOR RETURN / FAIL") {
  stop("Evidence stability gate failed outside authorized infeasibility branch")
}

# Write 18 non-manifest tables first. All are required and nonempty.
table_objects <- list(
  input_manifest,
  fixed_population_closure,
  reference_pool_overlap_diagnostics,
  matching_search_summary,
  candidate_reference_membership,
  matching_balance,
  failing_strata_v1_vs_tr1,
  stratum_unit_gene_effects,
  gene_effect_summary,
  program_unit_effects,
  program_effect_summary,
  pseudobulk_eligibility,
  pseudobulk_DE,
  robustness_sensitivity,
  orthogonal_direction_stability,
  imbalanced_strata_exclusion_sensitivity,
  v1_vs_tr1_effect_comparison,
  qc_checks
)
for (i in seq_along(table_objects)) {
  if (!nrow(table_objects[[i]])) stop("Required table is empty: ", table_names[[i]])
  fwrite(table_objects[[i]], table_paths[[i]], bom = TRUE)
}
log_msg("18 non-manifest tables written")

# Static scientific figures with explicit task scope and statistical-unit labels.
theme_set(theme_minimal(base_size = 10))
caption <- paste0(
  "B1-MATCH-TR1; 126 candidates; 1:5 exact-stratum references; working units are not donors.\n",
  "Frozen 127/473 membership unchanged."
)
save_plot <- function(p, path, w = 10, h = 7) {
  ggsave(path, p, width = w, height = h, units = "in", dpi = 220, bg = "white")
}

overall_plot <- matching_balance[scope == "overall",
  .(version, metric = c("abs SMD log1p(nCount_RNA)", "abs SMD nFeature_RNA"),
    value = c(abs(smd_log_nCount), abs(smd_nFeature)))]
p1a <- ggplot(overall_plot, aes(metric, value, fill = version)) +
  geom_col(position = position_dodge(width = .75), width = .65) +
  geom_hline(yintercept = .10, linetype = 2, color = "#333333") +
  scale_fill_manual(values = c(B1_v1 = "#BDBDBD", TR1 = "#355C7D")) +
  labs(x = NULL, y = "absolute SMD", fill = "version",
       title = "TR1 overall matching balance",
       subtitle = "126 candidates; 1:5 exact-stratum references; dashed threshold = 0.10",
       caption = caption) +
  theme(axis.text.x = element_text(angle = 18, hjust = 1))
multi_plot <- matching_balance[scope == "stratum" & n_candidate >= 2L,
  .(version, stratum_id, abs_smd_max)]
p1b <- ggplot(multi_plot, aes(abs_smd_max, reorder(stratum_id, abs_smd_max),
                              shape = version, color = version)) +
  geom_vline(xintercept = .20, linetype = 2, color = "#333333") +
  geom_point(position = position_dodge(width = .45), size = 2) +
  scale_color_manual(values = c(B1_v1 = "#777777", TR1 = "#355C7D")) +
  labs(x = "maximum absolute SMD", y = "multi-candidate stratum",
       shape = "version", color = "version",
       title = "TR1 multi-candidate stratum balance",
       subtitle = "Dashed threshold = 0.20; single-candidate strata excluded",
       caption = caption) +
  theme(axis.text.y = element_text(size = 6))
save_plot(p1a / p1b, figure_paths[[1]], 11, 14)

overlap_long <- rbindlist(list(
  reference_pool_overlap_diagnostics[original_failure_focus == TRUE,
    .(stratum_id, metric = "log1p(nCount_RNA)", group = "candidate",
      min = candidate_log_nCount_min, q1 = candidate_log_nCount_q1,
      median = candidate_log_nCount_median, q3 = candidate_log_nCount_q3,
      max = candidate_log_nCount_max)],
  reference_pool_overlap_diagnostics[original_failure_focus == TRUE,
    .(stratum_id, metric = "log1p(nCount_RNA)", group = "eligible reference pool",
      min = pool_log_nCount_min, q1 = pool_log_nCount_q1,
      median = pool_log_nCount_median, q3 = pool_log_nCount_q3,
      max = pool_log_nCount_max)],
  reference_pool_overlap_diagnostics[original_failure_focus == TRUE,
    .(stratum_id, metric = "nFeature_RNA", group = "candidate",
      min = candidate_nFeature_min, q1 = candidate_nFeature_q1,
      median = candidate_nFeature_median, q3 = candidate_nFeature_q3,
      max = candidate_nFeature_max)],
  reference_pool_overlap_diagnostics[original_failure_focus == TRUE,
    .(stratum_id, metric = "nFeature_RNA", group = "eligible reference pool",
      min = pool_nFeature_min, q1 = pool_nFeature_q1,
      median = pool_nFeature_median, q3 = pool_nFeature_q3,
      max = pool_nFeature_max)]
))
p2 <- ggplot(overlap_long,
             aes(median, reorder(stratum_id, median), color = group)) +
  geom_errorbarh(aes(xmin = min, xmax = max),
                 position = position_dodge(width = .55), height = .25, alpha = .5) +
  geom_point(position = position_dodge(width = .55), size = 2) +
  facet_wrap(~metric, scales = "free_x") +
  scale_color_manual(values = c(candidate = "#D55E00",
                                "eligible reference pool" = "#355C7D")) +
  labs(x = "median with min-max range", y = "original failing stratum",
       color = NULL, title = "TR1 failing-stratum reference-pool overlap",
       subtitle = "Six prespecified B1-v1 failures; full pool retained within each exact stratum",
       caption = caption)
save_plot(p2, figure_paths[[2]], 12, 7)

orth_long <- rbindlist(list(
  orthogonal_direction_stability[, .(program, metric = "B1 v1 effect",
                                      value = b1_v1_effect)],
  orthogonal_direction_stability[, .(program, metric = "TR1 effect",
                                      value = tr1_effect)],
  orthogonal_direction_stability[, .(program, metric = "exclude failing strata",
                                      value = imbalanced_strata_exclusion_effect)]
))
p3 <- ggplot(orth_long, aes(value, program, shape = metric, color = metric)) +
  geom_vline(xintercept = 0, linetype = 2, color = "#444444") +
  geom_point(size = 3, position = position_dodge(width = .45)) +
  scale_color_manual(values = c("B1 v1 effect" = "#999999",
                                "TR1 effect" = "#355C7D",
                                "exclude failing strata" = "#E69F00")) +
  labs(x = "candidate minus local reference program effect", y = NULL,
       color = NULL, shape = NULL,
       title = "TR1 orthogonal program stability",
       subtitle = "Predefined programs; effects are working-unit summaries, not pathway enrichment",
       caption = caption)
save_plot(p3, figure_paths[[3]], 10, 6)

cmp_plot <- v1_vs_tr1_effect_comparison[
  is.finite(b1_v1_effect) & is.finite(tr1_effect) &
    (feature_type == "program" | feature %in% key_genes)
]
p4 <- ggplot(cmp_plot, aes(b1_v1_effect, tr1_effect,
                           shape = feature_type,
                           color = evidence_class)) +
  geom_abline(slope = 1, intercept = 0, linetype = 2, color = "#555555") +
  geom_hline(yintercept = 0, color = "grey85") +
  geom_vline(xintercept = 0, color = "grey85") +
  geom_point(size = 2.5, alpha = .85) +
  scale_color_manual(values = c(
    selection_feature_associated = "#D55E00",
    orthogonal_or_nonselection = "#355C7D",
    predefined_orthogonal_program = "#355C7D",
    other_predefined_program = "#999999"
  )) +
  labs(x = "B1 v1 effect", y = "TR1 revised-reference effect",
       shape = "feature type", color = "evidence class",
       title = "B1 v1 versus TR1 gene/program effects",
       subtitle = "Programs plus predefined key orthogonal genes; diagonal denotes unchanged effect",
       caption = caption)
save_plot(p4, figure_paths[[4]], 9, 7)

ex_plot <- imbalanced_strata_exclusion_sensitivity[
  feature_type == "program" | feature %in% c("GZMH", "NKG7", "GZMA")
]
primary_lookup <- rbindlist(list(
  program_effect_summary[, .(feature_type = "program", feature = program,
                             primary_effect = median_effect)],
  gene_effect_summary[gene %in% key_genes,
                      .(feature_type = "gene", feature = gene,
                        primary_effect = median_effect)]
))
ex_plot <- merge(ex_plot, primary_lookup,
                 by = c("feature_type", "feature"), all.x = TRUE)
ex_long <- rbindlist(list(
  ex_plot[, .(feature_type, feature, setting = "TR1 primary",
              effect = primary_effect)],
  ex_plot[, .(feature_type, feature, setting = "exclude failing strata",
              effect = effect)]
))
p5 <- ggplot(ex_long, aes(effect, reorder(feature, effect),
                          shape = setting, color = setting)) +
  geom_vline(xintercept = 0, linetype = 2, color = "#444444") +
  geom_point(size = 2.7, position = position_dodge(width = .45)) +
  facet_wrap(~feature_type, scales = "free_y") +
  scale_color_manual(values = c("TR1 primary" = "#355C7D",
                                "exclude failing strata" = "#E69F00")) +
  labs(x = "candidate minus local reference effect", y = NULL,
       shape = NULL, color = NULL,
       title = "TR1 imbalance-strata exclusion sensitivity",
       subtitle = paste0("Sensitivity excludes ", nrow(tr1_fail),
                         " failing strata from contrast only; frozen 127/126 membership unchanged"),
       caption = caption)
save_plot(p5, figure_paths[[5]], 10, 7)

pb_plot <- pseudobulk_DE[
  status == "tested" & is.finite(logFC) & is.finite(b1_v1_logFC)
]
if (!nrow(pb_plot)) {
  pb_plot <- data.table(gene = "__NO_TESTED_COMPARISON__",
                        logFC = 0, b1_v1_logFC = 0,
                        FDR = NA_real_, direction_same_v1_tr1 = NA)
}
p6 <- ggplot(pb_plot, aes(b1_v1_logFC, logFC,
                          color = direction_same_v1_tr1)) +
  geom_abline(slope = 1, intercept = 0, linetype = 2, color = "#444444") +
  geom_hline(yintercept = 0, color = "grey85") +
  geom_vline(xintercept = 0, color = "grey85") +
  geom_point(alpha = .45, size = 1) +
  scale_color_manual(values = c("TRUE" = "#355C7D", "FALSE" = "#D55E00"),
                     na.value = "#999999") +
  labs(x = "B1 v1 log2FC", y = "TR1 log2FC",
       color = "direction same",
       title = "TR1 conditional pseudobulk comparison",
       subtitle = paste0("GSE314596 working-unit blocked edgeR; eligible units=",
                         length(pb_eligible_units), "; not donor-level inference"),
       caption = caption)
save_plot(p6, figure_paths[[6]], 8, 7)
log_msg("six required figures written")

# Compact executor report, preserving orchestrator-only interpretation.
v1o <- v1_balance_recalc[scope == "overall"]
changed_strata <- unique(tr1_pairs[
  reference_barcode %in% setdiff(tr1_pairs$reference_barcode,
                                 v1_ref$reference_barcode), stratum_id])
report_lines <- c(
  "# B1-MATCH-TR1 Executor Evidence Package",
  "",
  "## Task",
  "B1-MATCH-TR1 — Targeted Matching Balance Revision and Evidence Stability Check",
  "",
  "## Execution status",
  executor_status,
  "",
  "## What was done",
  "- Verified the frozen taskbook, authoritative RDS, 17 reviewed/B1 sidecars, and the 127/126/1/473/60/630 routing.",
  "- Kept 54 exact strata frozen and performed a documented bounded reference search only in the six prespecified failing strata.",
  "- Recomputed revised-reference balance, gene/program effects, conditional working-unit pseudobulk, robustness, and infeasibility-branch exclusion sensitivity.",
  "- Did not alter any frozen object, barcode membership, cluster, annotation, condition field, or STATUS.md.",
  "",
  "## Inputs",
  paste0("- RDS: ", input_paths$rds, "; bytes=", file.info(input_paths$rds)$size,
         "; MD5=", md5_file(input_paths$rds), "; SHA-256=", sha_file(input_paths$rds), "."),
  paste0("- TR1 taskbook SHA-256: ", sha_file(input_paths$tr1_taskbook), "."),
  paste0("- Input manifest rows=", nrow(input_manifest),
         "; pre/post hash PASS=", sum(input_manifest$post_hash_status == "PASS"), "."),
  "",
  "## Frozen closure",
  paste0("- Frozen CD8=16323; full candidate=", length(target_barcodes),
         "; primary=", length(primary_barcodes), "; unmatched=1; supporting=",
         length(support_barcodes), "; exact strata=", nrow(strata), "."),
  paste0("- Revised references=", nrow(tr1_pairs), " unique=",
         uniqueN(tr1_pairs$reference_barcode),
         "; supporting/candidate reference contamination=0; cross-stratum matches=0."),
  paste0("- Reference changes versus B1 v1: removed=", changed_refs$v1_only,
         "; added=", changed_refs$tr1_only, "; changed strata=",
         paste(changed_strata, collapse = ";"), "."),
  "",
  "## Balance",
  paste0("- B1 v1 overall abs SMD: log-depth=",
         fmt(abs(v1o$smd_log_nCount[[1]]), 6L), "; nFeature=",
         fmt(abs(v1o$smd_nFeature[[1]]), 6L),
         "; multi-stratum pass fraction=",
         fmt(v1o$multi_candidate_strata_pass_fraction[[1]], 4L), "."),
  paste0("- TR1 overall abs SMD: log-depth=",
         fmt(abs(tr1_overall$smd_log_nCount[[1]]), 6L), "; nFeature=",
         fmt(abs(tr1_overall$smd_nFeature[[1]]), 6L),
         "; multi-stratum pass fraction=",
         fmt(tr1_overall$multi_candidate_strata_pass_fraction[[1]], 4L), "."),
  paste0("- Remaining failing multi-candidate strata=", nrow(tr1_fail),
         "; involved primary candidates=",
         sum(strata[stratum_id %in% tr1_fail$stratum_id, n_candidate]), "."),
  paste0("- Infeasibility branch entered=", infeasibility_branch,
         ". Where applicable, wording is EMPIRICALLY INFEASIBLE UNDER DOCUMENTED BOUNDED SEARCH; no mathematical-impossibility claim is made."),
  "",
  "## Six original failing strata",
  paste(apply(failing_strata_v1_vs_tr1, 1, function(x) {
    paste0("- ", x[["stratum_id"]], ": v1 max|SMD|=",
           fmt(as.numeric(x[["v1_max_abs_smd"]]), 5L),
           "; TR1 best max|SMD|=", fmt(as.numeric(x[["tr1_max_abs_smd"]]), 5L),
           "; status=", x[["status"]], ".")
  }), collapse = "\n"),
  "",
  "## Orthogonal program stability",
  paste(apply(orthogonal_direction_stability, 1, function(x) {
    paste0("- ", x[["program"]], ": B1=", x[["b1_v1_direction"]],
           " (", fmt(as.numeric(x[["b1_v1_effect"]]), 4L), ")",
           "; TR1=", x[["tr1_direction"]], " (",
           fmt(as.numeric(x[["tr1_effect"]]), 4L), ")",
           "; negative-unit fraction=",
           fmt(as.numeric(x[["negative_unit_fraction"]]), 3L),
           "; resample-negative stability=",
           fmt(as.numeric(x[["matching_resample_negative_stability"]]), 3L),
           "; M5 stable=", x[["direction_stable_M5"]], ".")
  }), collapse = "\n"),
  "- GSE198750 and GSE184073 are reported only as directional external context, not replication.",
  "",
  "## Pseudobulk",
  paste0("- Status=", pb_status, "; eligible GSE314596 working units=",
         length(pb_eligible_units), "; tested genes=",
         sum(pseudobulk_DE$status == "tested"),
         "; working units are not donors."),
  paste0("- Thresholded TR1 genes (FDR<0.05 and |log2FC|>=0.5)=",
         sum(pseudobulk_DE$status == "tested" &
               pseudobulk_DE$FDR < .05 & abs(pseudobulk_DE$logFC) >= .5,
             na.rm = TRUE), "."),
  "",
  "## QC",
  paste0("- PASS=", sum(qc_checks$status == "PASS"),
         "; WARN=", sum(qc_checks$status == "WARN"),
         "; FAIL=", sum(qc_checks$status == "FAIL"), "."),
  "- WARN rows record unchanged balance thresholds under the documented infeasibility branch; they are not silently converted to PASS.",
  "",
  "## Limits and orchestrator decision",
  "- This package does not certify identity, close B1, authorize B2/C0/C1, or interpret working units as donors.",
  "- No disease comparison, pathway GSEA/ORA, reclustering, reannotation, or candidate redefinition was performed.",
  "- Final scientific acceptance and any next-stage authorization remain with the orchestrator.",
  "",
  "## Outputs",
  paste0("- Tables: ", file.path(tables_dir, paste0(prefix, "*.csv")), "."),
  paste0("- Figures: ", file.path(figures_dir, paste0(prefix, "*.png")), "."),
  paste0("- Script: ", script_path, "; SHA-256=", sha_file(script_path), "."),
  paste0("- Log: ", log_path, "."),
  "",
  "## Executor terminal status",
  executor_status
)
writeLines(report_lines, report_path, useBytes = TRUE)

# Validate generated files before closing the log.
required_pre_manifest <- c(table_paths[1:18], figure_paths, report_path)
if (any(!file.exists(required_pre_manifest)) ||
    any(file.info(required_pre_manifest)$size <= 0)) {
  stop("EXECUTOR RETURN / FAIL: required output missing or empty")
}
log_msg("QC PASS=", sum(qc_checks$status == "PASS"),
        " WARN=", sum(qc_checks$status == "WARN"),
        " FAIL=", sum(qc_checks$status == "FAIL"))
log_msg("executor_status=", executor_status)
log_msg("end=", format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z"),
        " elapsed_seconds=", round(as.numeric(difftime(Sys.time(), started,
                                                       units = "secs"))))
close_log()

# Output manifest hashes every artifact except itself; its self-row is explicit.
manifest_targets <- c(table_paths[1:18], figure_paths, report_path, log_path, script_path)
output_manifest <- rbindlist(lapply(manifest_targets, function(p) {
  fi <- file.info(p)
  data.table(
    absolute_path = normalizePath(p, winslash = "/", mustWork = TRUE),
    artifact_type = fifelse(grepl("/results/tables/", p), "table",
                     fifelse(grepl("/results/figures/", p), "figure",
                     fifelse(grepl("/reports/", p), "report",
                     fifelse(grepl("/logs/", p), "log", "script")))),
    bytes = as.numeric(fi$size),
    mtime = format(fi$mtime, "%Y-%m-%d %H:%M:%S %z"),
    md5 = md5_file(p), sha256 = sha_file(p),
    hash_status = "PASS"
  )
}))
output_manifest <- rbind(
  output_manifest,
  data.table(
    absolute_path = normalizePath(table_paths[[19]], winslash = "/", mustWork = FALSE),
    artifact_type = "self_manifest", bytes = NA_real_, mtime = "",
    md5 = "", sha256 = "",
    hash_status = "SELF_NOT_HASHED_TO_AVOID_RECURSIVE_MANIFEST"
  ),
  fill = TRUE
)
fwrite(output_manifest, table_paths[[19]], bom = TRUE)
if (!file.exists(table_paths[[19]]) || file.info(table_paths[[19]])$size <= 0) {
  stop("EXECUTOR RETURN / FAIL: output manifest write failed")
}
cat(executor_status, "\n")

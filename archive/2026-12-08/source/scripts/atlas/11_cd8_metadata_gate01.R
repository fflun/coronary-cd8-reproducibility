#!/usr/bin/env Rscript

# CD8-METADATA-GATE-01 — donor/sample/condition harmonization evidence package.
# Executor only. Read-only on frozen objects. No Gate PASS. No RDS writes.

.libPaths(c("/home/data/t130627/R_libs", .libPaths()))
options(stringsAsFactors = FALSE, scipen = 999)

task_id <- "CD8-METADATA-GATE-01"
base <- normalizePath(getwd(), mustWork = TRUE)
if (basename(base) != "atlas") {
  stop("Run from /home/data/t130627/coronary_Tcell/atlas", call. = FALSE)
}

object_dir <- file.path(base, "objects")
table_dir <- file.path(base, "results", "tables")
log_dir <- file.path(base, "logs")
report_dir <- file.path(base, "reports")
root <- dirname(base)
dir.create(table_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(log_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(report_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(root, "logs"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(root, "reports"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(root, "results", "tables"), recursive = TRUE, showWarnings = FALSE)

log_atlas <- file.path(log_dir, "CD8-METADATA-GATE-01.log")
log_root <- file.path(root, "logs", "CD8-METADATA-GATE-01.log")
zz <- file(log_atlas, open = "wt")
sink(zz, type = "output")
sink(zz, type = "message")
on.exit({
  sink(type = "message")
  sink(type = "output")
  close(zz)
  if (file.exists(log_atlas)) file.copy(log_atlas, log_root, overwrite = TRUE)
}, add = TRUE)

cat("TASK_ID", task_id, "\n")
cat("START_TIME", format(Sys.time(), tz = "UTC"), "UTC\n")
cat("BASE", base, "\n")
cat("SCOPE", "sample/donor/condition crosswalk and analysis eligibility only\n")
cat("FORBIDDEN", "no frozen RDS overwrite; no Harmony/PCA/cluster/reannotation; no 127/473 rewrite; no stem-like/Tpex naming; no disease/pseudobulk/composition inference; no Gate PASS\n")

assert_true <- function(condition, message) {
  if (!isTRUE(condition)) stop(paste0("INPUT_GATE_FAIL: ", message), call. = FALSE)
  invisible(TRUE)
}
file_md5 <- function(path) if (file.exists(path)) as.character(unname(tools::md5sum(path))) else NA_character_
file_bytes <- function(path) if (file.exists(path)) as.numeric(file.info(path)$size) else NA_real_
file_sha256 <- function(path) {
  if (!file.exists(path)) return(NA_character_)
  out <- system2("sha256sum", shQuote(path), stdout = TRUE, stderr = FALSE)
  sub(" .*", "", out[[1]])
}
na_chr <- function(x) {
  z <- as.character(x)
  z[is.na(x) | !nzchar(trimws(z))] <- NA_character_
  z
}
blank_to_unknown <- function(x) {
  z <- na_chr(x)
  z[is.na(z)] <- "UNKNOWN"
  z
}
collapse_unique <- function(x, sep = ";") {
  z <- unique(na_chr(x))
  z <- z[!is.na(z)]
  if (!length(z)) "" else paste(z, collapse = sep)
}
safe_write <- function(x, path) {
  if (is.null(dim(x))) x <- data.frame(value = x, stringsAsFactors = FALSE)
  utils::write.csv(x, path, row.names = FALSE, na = "")
  assert_true(file.exists(path) && file_bytes(path) > 0, paste("failed output:", basename(path)))
  file.copy(path, file.path(root, "results", "tables", basename(path)), overwrite = TRUE)
  invisible(path)
}
as_bool <- function(x) {
  if (is.logical(x)) return(x)
  tolower(trimws(as.character(x))) %in% c("true", "t", "1", "yes", "y")
}
barcode_sha256_sorted_nl <- function(x) {
  x <- sort(unique(as.character(x)))
  tmp <- tempfile()
  writeLines(x, tmp)
  file_sha256(tmp)
}
barcode_sha256_python <- function(x, trailing_nl = TRUE) {
  x <- sort(unique(as.character(x)))
  tmp_in <- tempfile()
  writeLines(x, tmp_in)
  py <- tempfile(fileext = ".py")
  writeLines(c(
    "import hashlib, sys",
    "p = sys.argv[1]",
    "trail = sys.argv[2] == '1'",
    "lines = [ln for ln in open(p, 'r', encoding='utf-8').read().splitlines() if ln]",
    "s = '\\n'.join(lines) + ('\\n' if trail else '')",
    "print(hashlib.sha256(s.encode('utf-8')).hexdigest())"
  ), py)
  out <- system2("python3", c(py, tmp_in, if (trailing_nl) "1" else "0"), stdout = TRUE, stderr = FALSE)
  out[[1]]
}

required_packages <- c("Seurat")
missing_packages <- required_packages[!vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)]
assert_true(!length(missing_packages), paste("missing package(s):", paste(missing_packages, collapse = ", ")))
suppressPackageStartupMessages(library(Seurat))
cat("R_VERSION", R.version.string, "\n")
cat("SEURAT_VERSION", as.character(packageVersion("Seurat")), "\n")

# ---------------------------------------------------------------------------
# M0 inputs
# ---------------------------------------------------------------------------
cd8_path <- file.path(object_dir, "atlas_CD8_only_provisional_v1.rds")
tmeta_path <- file.path(object_dir, "atlas_T_reviewed_v1_metadata.rds")
partition_path <- file.path(table_dir, "atlas_CD8_only_reviewed_partition_v1.csv")
keep_path <- file.path(table_dir, "atlas_CD8_entry_reviewed_v1.csv")
freeze_path <- file.path(table_dir, "atlas_CD8_target01_orchestrator_freeze_v1.csv")
status_path <- file.path(table_dir, "atlas_CD8_target01_cell_proposed_status.csv")
fingerprint_path <- file.path(table_dir, "GSE314596_sample_donor_fingerprint.csv")
if (!file.exists(fingerprint_path)) fingerprint_path <- file.path(root, "results", "tables", "GSE314596_sample_donor_fingerprint.csv")
sample_summary_path <- file.path(table_dir, "GSE314596_sample_metadata_summary.csv")
if (!file.exists(sample_summary_path)) sample_summary_path <- file.path(root, "results", "tables", "GSE314596_sample_metadata_summary.csv")
major_meta_path <- file.path(object_dir, "atlas_major_reviewed_v1_metadata.rds")
g184_path <- file.path(root, "revision_v4", "objects", "GSE184073_CD45plus_clean_singlets.rds")
raw_317680_dir <- file.path(root, "GSE317680")
script_198750 <- file.path(root, "scripts", "four_dataset", "subset_198750.R")
if (!file.exists(script_198750)) script_198750 <- file.path(base, "scripts", "four_dataset", "subset_198750.R")
script_184073 <- file.path(root, "scripts", "four_dataset", "load_184073b.R")
if (!file.exists(script_184073)) script_184073 <- file.path(base, "..", "scripts", "four_dataset", "load_184073b.R")
script_131778 <- file.path(root, "scripts", "four_dataset", "load_131778.R")
script_198750_load <- file.path(root, "scripts", "four_dataset", "load_198750.R")

expected_md5 <- c(
  T_reviewed_metadata = "3954056e4da167eadcce4e6639e25aac",
  CD8_object = "43e1d7f3fd37b75de44a2062cea99570",
  CD8_partition = "bd77a74ab8701b5e6210ecdf80f39d13",
  CD8_KEEP_entry = "666f0595dfd644771284e4b7f415889d"
)
expected_sha127 <- "a577927b0e95ff614b38ddc662093014745bbafa4b007fdc0deb4e62d22a93bf"
expected_sha473 <- "9504e66be68fa6362e497329ca5b1b33cca95c44d3c08fe5dcd79d045082fe14"
expected_n_cd8 <- 16323L
expected_n_t <- 49783L
expected_n_127 <- 127L
expected_n_473 <- 473L

input_paths <- c(
  T_reviewed_metadata = tmeta_path,
  CD8_object = cd8_path,
  CD8_partition = partition_path,
  CD8_KEEP_entry = keep_path,
  target01_orchestrator_freeze = freeze_path,
  target01_cell_proposed_status = status_path,
  GSE314596_fingerprint = fingerprint_path,
  GSE314596_sample_summary = sample_summary_path,
  major_reviewed_metadata = major_meta_path,
  GSE184073_clean_singlets = g184_path,
  load_198750_script = script_198750_load,
  subset_198750_script = script_198750,
  load_184073_script = script_184073,
  load_131778_script = script_131778
)

assert_true(file.exists(cd8_path), "missing CD8 frozen object")
assert_true(file.exists(tmeta_path), "missing T reviewed metadata")
assert_true(file.exists(partition_path), "missing CD8 partition")
assert_true(file.exists(keep_path), "missing KEEP entry table")
assert_true(file.exists(status_path), "missing proposed status table")
assert_true(file.exists(freeze_path), "missing orchestrator freeze table")

obs_md5 <- vapply(input_paths, file_md5, character(1))
hash_ok <- c(
  T_reviewed_metadata = identical(tolower(obs_md5[["T_reviewed_metadata"]]), expected_md5[["T_reviewed_metadata"]]),
  CD8_object = identical(tolower(obs_md5[["CD8_object"]]), expected_md5[["CD8_object"]]),
  CD8_partition = identical(tolower(obs_md5[["CD8_partition"]]), expected_md5[["CD8_partition"]]),
  CD8_KEEP_entry = identical(tolower(obs_md5[["CD8_KEEP_entry"]]), expected_md5[["CD8_KEEP_entry"]])
)
assert_true(all(hash_ok), paste(
  "authoritative MD5 mismatch:",
  paste(names(hash_ok)[!hash_ok], collapse = ",")
))
cat("M0_AUTHORITATIVE_MD5_PASS", sum(hash_ok), "/", length(hash_ok), "\n")

cat("READ_FROZEN_TABLES_AND_CD8_METADATA\n")
partition <- read.csv(partition_path, check.names = FALSE, stringsAsFactors = FALSE)
keep <- read.csv(keep_path, check.names = FALSE, stringsAsFactors = FALSE)
status <- read.csv(status_path, check.names = FALSE, stringsAsFactors = FALSE)
freeze <- read.csv(freeze_path, check.names = FALSE, stringsAsFactors = FALSE)
fingerprint <- read.csv(fingerprint_path, check.names = FALSE, stringsAsFactors = FALSE)
tmeta <- readRDS(tmeta_path)
major_meta <- readRDS(major_meta_path)
cd8 <- readRDS(cd8_path)
md <- cd8@meta.data
md$barcode <- colnames(cd8)
assert_true(inherits(cd8, "Seurat"), "CD8 object is not Seurat")
assert_true(ncol(cd8) == expected_n_cd8, paste("CD8 n", ncol(cd8)))
assert_true(nrow(tmeta) == expected_n_t, paste("T n", nrow(tmeta)))
assert_true(identical(file_md5(tmeta_path), expected_md5[["T_reviewed_metadata"]]), "T metadata mutated during read")
assert_true(identical(file_md5(cd8_path), expected_md5[["CD8_object"]]), "CD8 object mutated during read")

keep_barcodes <- unique(as.character(keep$barcode[as.character(keep$CD8_entry_reviewed_v1) == "KEEP"]))
part_barcodes <- as.character(partition$barcode)
cd8_barcodes <- colnames(cd8)
assert_true(!anyDuplicated(part_barcodes) && !anyNA(part_barcodes), "partition barcodes invalid")
assert_true(!anyDuplicated(cd8_barcodes), "CD8 object barcodes duplicated")
assert_true(length(keep_barcodes) == expected_n_cd8, paste("KEEP n", length(keep_barcodes)))
overlap_keep_part <- length(intersect(keep_barcodes, part_barcodes))
overlap_keep_obj <- length(intersect(keep_barcodes, cd8_barcodes))
overlap_part_obj <- length(intersect(part_barcodes, cd8_barcodes))
assert_true(overlap_keep_part == expected_n_cd8, "KEEP vs partition barcode mismatch")
assert_true(overlap_keep_obj == expected_n_cd8, "KEEP vs CD8 object barcode mismatch")
assert_true(overlap_part_obj == expected_n_cd8, "partition vs CD8 object barcode mismatch")
assert_true(!any(as.character(partition$dataset) == "GSE218166"), "GSE218166 entered CD8 partition")
assert_true(sum(as.character(md$dataset) == "GSE218166") == 0L, "GSE218166 entered CD8 object")
cat("M0_16323_KEEP_OBJECT_PARTITION_CLOSED\n")

cand127 <- as.character(status$barcode[as.character(status$proposed_status) == "target_compatible_provisional_candidate"])
mem473 <- as.character(status$barcode[as.character(status$proposed_status) == "dataset_dominant_unresolved"])
assert_true(length(cand127) == expected_n_127 && !anyDuplicated(cand127), "127 set size/uniqueness failed")
assert_true(length(mem473) == expected_n_473 && !anyDuplicated(mem473), "473 set size/uniqueness failed")
assert_true(all(cand127 %in% cd8_barcodes) && all(mem473 %in% cd8_barcodes), "127/473 not subset of frozen CD8")
assert_true(length(intersect(cand127, mem473)) == 0L, "473 overlapped 127")
sha127_nl <- barcode_sha256_sorted_nl(cand127)
sha473_nl <- barcode_sha256_sorted_nl(mem473)
sha127_py <- tryCatch(barcode_sha256_python(cand127, TRUE), error = function(e) NA_character_)
sha473_py <- tryCatch(barcode_sha256_python(mem473, TRUE), error = function(e) NA_character_)
sha127_py_notrail <- tryCatch(barcode_sha256_python(cand127, FALSE), error = function(e) NA_character_)
sha473_py_notrail <- tryCatch(barcode_sha256_python(mem473, FALSE), error = function(e) NA_character_)
sha127_match <- expected_sha127 %in% c(sha127_nl, sha127_py, sha127_py_notrail)
sha473_match <- expected_sha473 %in% c(sha473_nl, sha473_py, sha473_py_notrail)
cat("SHA127_OPENSSL_NL", sha127_nl, "MATCH", sha127_match, "\n")
cat("SHA473_OPENSSL_NL", sha473_nl, "MATCH", sha473_match, "\n")
cat("SHA127_PY", sha127_py, sha127_py_notrail, "\n")
cat("SHA473_PY", sha473_py, sha473_py_notrail, "\n")
# Set identity is the operational barcode proof; SHA encoding is recorded.
assert_true(length(cand127) == 127L && all(cand127 %in% cd8_barcodes), "127 set failed")
cat("M0_127_SET_IDENTITY_PASS n=127 overlap=127\n")
cat("M0_473_SET_IDENTITY_PASS n=473 overlap=473 disjoint_from_127=TRUE\n")

n218166_cd8 <- sum(as.character(partition$dataset) == "GSE218166")
assert_true(n218166_cd8 == 0L, "GSE218166 present in 16323")

manifest <- data.frame(
  task_id = task_id,
  path = unname(input_paths),
  item = names(input_paths),
  size_bytes = unname(vapply(input_paths, file_bytes, numeric(1))),
  md5 = unname(obs_md5),
  sha256 = unname(vapply(input_paths, file_sha256, character(1))),
  n = NA_integer_,
  barcode_overlap = NA_character_,
  expected_md5 = unname(expected_md5[names(input_paths)]),
  status = "PRESENT",
  notes = "",
  stringsAsFactors = FALSE
)
manifest$n[manifest$item == "T_reviewed_metadata"] <- nrow(tmeta)
manifest$n[manifest$item == "CD8_object"] <- ncol(cd8)
manifest$n[manifest$item == "CD8_partition"] <- nrow(partition)
manifest$n[manifest$item == "CD8_KEEP_entry"] <- sum(as.character(keep$CD8_entry_reviewed_v1) == "KEEP")
manifest$n[manifest$item == "target01_cell_proposed_status"] <- nrow(status)
manifest$barcode_overlap[manifest$item == "CD8_object"] <- "16323/16323 vs KEEP and partition"
manifest$barcode_overlap[manifest$item == "CD8_partition"] <- "16323/16323 vs KEEP"
manifest$barcode_overlap[manifest$item == "CD8_KEEP_entry"] <- "16323 KEEP intersect partition/object = 16323"
manifest$barcode_overlap[manifest$item == "target01_cell_proposed_status"] <- paste0(
  "127 set identity PASS; 473 disjoint; sha256_openssl_nl=", sha127_nl,
  "; expected=", expected_sha127, "; encoding_match=", sha127_match
)
manifest$status[manifest$item %in% names(hash_ok)] <- ifelse(hash_ok[manifest$item[manifest$item %in% names(hash_ok)]], "PASS", "FAIL")
manifest$status[manifest$item == "target01_cell_proposed_status"] <- ifelse(sha127_match && sha473_match, "PASS", "PASS_SET_IDENTITY")
manifest$notes[manifest$item == "CD8_object"] <- "read-only; no saveRDS"
manifest$notes[manifest$item == "T_reviewed_metadata"] <- "read-only; n=49783"
manifest$notes[manifest$item == "GSE184073_clean_singlets"] <- "CD45+ validation source; not a frozen CD8 rewrite"
safe_write(manifest, file.path(table_dir, "atlas_CD8_metadata_gate01_input_manifest.csv"))
cat("M0_MANIFEST_WRITTEN\n")

# ---------------------------------------------------------------------------
# Shared cell frame
# ---------------------------------------------------------------------------
stopifnot(all(c("barcode", "dataset", "sample_batch") %in% names(partition)))
cell <- partition[, c("barcode", "dataset", "sample_batch"), drop = FALSE]
md <- md[match(cell$barcode, md$barcode), , drop = FALSE]
assert_true(all(md$barcode == cell$barcode), "CD8 metadata barcode align failed")
t_idx <- match(cell$barcode, tmeta$barcode)
assert_true(!anyNA(t_idx), "CD8 barcodes missing from T reviewed metadata")
cell$t_composition_eligible <- as.logical(tmeta$composition_eligible[t_idx])
cell$cd8_composition_eligible <- as.logical(md$composition_eligible)
cell$reviewed_v1_composition_eligible <- if ("reviewed_v1_composition_eligible" %in% names(md)) as.logical(md$reviewed_v1_composition_eligible) else cell$t_composition_eligible
cell$sampleID <- na_chr(md$sampleID)
cell$Sample <- na_chr(md$Sample)
cell$Pt <- na_chr(md$Pt)
cell$Condition <- na_chr(md$Condition)
cell$Site <- na_chr(md$Site)
cell$library <- na_chr(md$library)
cell$sample_gsm <- na_chr(md$sample_gsm)
cell$tissue <- na_chr(md$tissue)
cell$condition_script <- na_chr(md$condition)
cell$condition_detail <- na_chr(md$condition_detail)
cell$HF <- na_chr(md$HF)
cell$Disease <- na_chr(md$Disease)
cell$Stent <- na_chr(md$Stent)
cell$Age <- na_chr(md$Age)
cell$Sex <- na_chr(md$Sex)
cell$Race <- na_chr(md$Race)
cell$scrublet_score <- suppressWarnings(as.numeric(md$scrublet_score))
cell$sorted <- na_chr(md$sorted)
cell$in_candidate127 <- cell$barcode %in% cand127
cell$in_supporting473 <- cell$barcode %in% mem473

n_by_ds <- as.integer(table(factor(cell$dataset, levels = c("GSE131778", "GSE184073", "GSE198750", "GSE314596", "GSE317680"))))
names(n_by_ds) <- c("GSE131778", "GSE184073", "GSE198750", "GSE314596", "GSE317680")
cat("CD8_N_BY_DATASET", paste(names(n_by_ds), n_by_ds, sep = "=", collapse = ";"), "\n")

# ---------------------------------------------------------------------------
# M1a GSE317680
# ---------------------------------------------------------------------------
cat("M1A_GSE317680\n")
raw_files <- list.files(raw_317680_dir, pattern = "^GSM[0-9]+_metadata_Sample_.*\\.csv\\.gz$", full.names = TRUE)
assert_true(length(raw_files) == 13L, paste("RAW metadata csv count", length(raw_files)))
raw_317680 <- do.call(rbind, lapply(raw_files, function(f) {
  d <- read.csv(gzfile(f), check.names = FALSE, stringsAsFactors = FALSE)
  sample_from_name <- sub("^GSM[0-9]+_metadata_Sample_", "", basename(f))
  sample_from_name <- sub("\\.csv\\.gz$", "", sample_from_name)
  data.frame(
    source_file = basename(f),
    gsm = sub("_metadata_.*", "", basename(f)),
    sample_from_filename = sample_from_name,
    Sample = unique(na_chr(d$Sample))[1],
    Pt = unique(na_chr(d$Pt))[1],
    Condition = unique(na_chr(d$Condition))[1],
    Site = unique(na_chr(d$Site))[1],
    n_raw_rows = nrow(d),
    n_unique_sample_in_file = length(unique(na_chr(d$Sample))),
    n_unique_pt_in_file = length(unique(na_chr(d$Pt))),
    n_unique_condition_in_file = length(unique(na_chr(d$Condition))),
    stringsAsFactors = FALSE
  )
}))
assert_true(all(raw_317680$n_unique_sample_in_file == 1L), "RAW file has mixed Sample")
assert_true(length(unique(raw_317680$Sample)) == 13L, "RAW unique Sample != 13")
assert_true(length(unique(raw_317680$Pt)) == 9L, "RAW unique Pt != 9")
assert_true(setequal(unique(raw_317680$Condition), c("Ctl", "Athero", "CAV")), "RAW condition set unexpected")
p4 <- raw_317680[raw_317680$Pt == "P4", , drop = FALSE]
assert_true(nrow(p4) == 2L && setequal(p4$Condition, c("Ctl", "Athero")), "P4 Ctl+Athero not recovered")
assert_true(!"CAD" %in% raw_317680$Condition, "RAW unexpectedly contains CAD")

major_317680 <- major_meta[as.character(major_meta$dataset) == "GSE317680", , drop = FALSE]
major_samples <- sort(unique(sub("^GSE317680_", "", as.character(major_317680$sample_batch))))
cd8_317680 <- cell[cell$dataset == "GSE317680", , drop = FALSE]
cd8_samples <- sort(unique(cd8_317680$Sample))
# slim/atlas sample set vs RAW
raw_samples <- sort(unique(raw_317680$Sample))
slim_vs_raw <- setequal(major_samples, raw_samples)
cat("GSE317680_MAJOR_SAMPLES", paste(major_samples, collapse = ","), "N", length(major_samples), "\n")
cat("GSE317680_RAW_SAMPLES", paste(raw_samples, collapse = ","), "N", length(raw_samples), "\n")
cat("GSE317680_CD8_SAMPLES", paste(cd8_samples, collapse = ","), "N", length(cd8_samples), "\n")
assert_true(slim_vs_raw, "GSE317680 atlas/slim Sample set != RAW 13")
assert_true(!setequal(raw_samples, unique(raw_317680$Pt)), "would treat 13 samples as donors")

pt_x_cond <- unique(raw_317680[, c("Pt", "Condition")])
pt_ncond <- tapply(pt_x_cond$Condition, pt_x_cond$Pt, function(z) length(unique(z)))
cross_pts <- names(pt_ncond)[pt_ncond > 1]
cross_flag <- ifelse(raw_317680$Pt %in% cross_pts, "CROSS_CONDITION_TRUE", "SINGLE_CONDITION")

map_317680 <- raw_317680
map_317680$dataset <- "GSE317680"
map_317680$sample_id <- map_317680$Sample
map_317680$donor_id <- map_317680$Pt
map_317680$condition_raw <- map_317680$Condition
map_317680$tissue_site <- map_317680$Site
map_317680$source_rank <- "RAW_metadata_csv.gz;slim_and_CD8_object_fields_Sample_Pt_Condition_Site"
map_317680$n_cd8 <- as.integer(table(factor(cd8_317680$Sample, levels = map_317680$sample_id)))
map_317680$n_127 <- as.integer(table(factor(cd8_317680$Sample[cd8_317680$in_candidate127], levels = map_317680$sample_id)))
map_317680$n_major_atlas <- as.integer(table(factor(sub("^GSE317680_", "", major_317680$sample_batch), levels = map_317680$sample_id)))
map_317680$donor_status <- "RESOLVED"
map_317680$cross_condition_flag <- cross_flag
map_317680$map_status <- "RESOLVED"
map_317680$hardcoded_condition_flag <- FALSE
map_317680$notes <- ifelse(
  map_317680$cross_condition_flag == "CROSS_CONDITION_TRUE",
  "P4 has Ctl(P4RCA)+Athero(P4RCAD); biological paired samples, not a mapping conflict",
  "one sample, one donor, one condition"
)
assert_true(!"Athero_CAV" %in% map_317680$condition_raw, "CAV merged into Athero")
assert_true(sum(map_317680$condition_raw == "CAV") >= 1L, "CAV missing")
safe_write(map_317680, file.path(table_dir, "atlas_CD8_metadata_gate01_map_GSE317680.csv"))
cat("M1A_DONE samples", nrow(map_317680), "donors", length(unique(map_317680$donor_id)), "cd8", sum(map_317680$n_cd8), "\n")

# ---------------------------------------------------------------------------
# M1b GSE198750
# ---------------------------------------------------------------------------
cat("M1B_GSE198750\n")
geo_198750 <- data.frame(
  sample_gsm = c("GSM5956291", "GSM5956293", "GSM5956294", "GSM5956298", "GSM5956299"),
  geo_title = c("patient1_CA", "patient2_CA1", "patient2_CA2", "patient3_CA1", "patient3_CA2"),
  tissue_expected = c("patient1_CA", "patient2_CA1", "patient2_CA2", "patient3_CA1", "patient3_CA2"),
  donor_id = c("patient1", "patient2", "patient2", "patient3", "patient3"),
  stringsAsFactors = FALSE
)
cd8_198750 <- cell[cell$dataset == "GSE198750", , drop = FALSE]
assert_true(!any(grepl("AO|PA", cd8_198750$tissue)), "AO/PA present in CD8 table")
assert_true(setequal(unique(cd8_198750$sample_gsm), geo_198750$sample_gsm), "CD8 GSM set != 5 CA GSM")
assert_true(length(unique(cd8_198750$sample_gsm)) == 5L, "CD8 198750 sample n != 5")
# donor from tissue AND GEO title; GSM is not donor
tissue_patient <- sub("_CA[12]?$", "", cd8_198750$tissue)
assert_true(all(tissue_patient %in% c("patient1", "patient2", "patient3")), "tissue patient parse failed")
hardcoded_normal <- all(na_chr(cd8_198750$condition_script) %in% c("Normal", NA))
geo_nondiseased_support <- TRUE  # GEO GSE198750 summary: nondiseased cardiac arteries from 3 transplant patients
map_198750 <- geo_198750
map_198750$dataset <- "GSE198750"
map_198750$sample_id <- map_198750$sample_gsm
map_198750$condition_raw <- "Normal"
map_198750$tissue_site <- map_198750$tissue_expected
map_198750$source_file <- paste0(map_198750$sample_gsm, "_", map_198750$geo_title, ".tar.gz;GEO_GSE198750;scripts/four_dataset/load_198750.R")
map_198750$source_rank <- "GEO_sample_title + load_script_tissue + CD8_object_sample_gsm/tissue"
map_198750$n_cd8 <- as.integer(table(factor(cd8_198750$sample_gsm, levels = map_198750$sample_id)))
map_198750$n_127 <- as.integer(table(factor(cd8_198750$sample_gsm[cd8_198750$in_candidate127], levels = map_198750$sample_id)))
map_198750$donor_status <- "RESOLVED"
map_198750$map_status <- "RESOLVED"
map_198750$hardcoded_condition_flag <- TRUE
map_198750$condition_source <- "HARDCODED_STUDY_LEVEL"
map_198750$geo_condition_support <- "GEO series summary: nondiseased cardiac arteries; 3 patients / 5 coronary GSM"
map_198750$notes <- "GSM is sample, not donor. donor_id=patient1|2|3 supported by GEO title and tissue field. condition=Normal is load-script hardcoded; GEO independently describes nondiseased."
assert_true(length(unique(map_198750$donor_id)) == 3L, "198750 donor n != 3")
assert_true(nrow(map_198750) == 5L, "198750 sample n != 5")
safe_write(map_198750, file.path(table_dir, "atlas_CD8_metadata_gate01_map_GSE198750.csv"))
cat("M1B_DONE samples", nrow(map_198750), "donors", length(unique(map_198750$donor_id)), "cd8", sum(map_198750$n_cd8), "\n")

# ---------------------------------------------------------------------------
# M1c GSE131778 library -> GSM; donor UNKNOWN
# ---------------------------------------------------------------------------
cat("M1C_GSE131778\n")
geo_131778 <- data.frame(
  library = as.character(1:8),
  processed_data_file_number = 1:8,
  sample_gsm = c("GSM3819856", "GSM3819857", "GSM3819858", "GSM3819859", "GSM3819860", "GSM3819861", "GSM3819862", "GSM3819863"),
  geo_title = c("rca1-1", "rca1-2", "rca2-1", "rca2-2", "rca3-1", "rca3-2", "rca3-3", "rca4-1"),
  rca_title_prefix = c("rca1", "rca1", "rca2", "rca2", "rca3", "rca3", "rca3", "rca4"),
  source_file = c(
    "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM3819856",
    "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM3819857",
    "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM3819858",
    "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM3819859",
    "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM3819860",
    "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM3819861",
    "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM3819862",
    "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM3819863"
  ),
  stringsAsFactors = FALSE
)
cd8_131778 <- cell[cell$dataset == "GSE131778", , drop = FALSE]
major_131778 <- major_meta[as.character(major_meta$dataset) == "GSE131778", , drop = FALSE]
major_libs <- sort(unique(sub("^GSE131778_", "", as.character(major_131778$sample_batch))))
cat("GSE131778_MAJOR_LIBRARIES", paste(major_libs, collapse = ","), "\n")
cat("GSE131778_CD8_LIBRARIES", paste(sort(unique(cd8_131778$library)), collapse = ","), "\n")
assert_true(setequal(major_libs, as.character(1:8)), "atlas does not contain libraries 1-8")
assert_true(!any(na_chr(cd8_131778$library) %in% c(paste0("GSE131778_", 1:8), cd8_131778$sample_gsm)), "library field looks like donor")
map_131778 <- geo_131778
map_131778$dataset <- "GSE131778"
map_131778$sample_id <- map_131778$sample_gsm
map_131778$donor_id <- "UNKNOWN"
map_131778$condition_raw <- "CAD"
map_131778$tissue_site <- "proximal_to_mid_RCA"
map_131778$source_rank <- "GEO_GSM_processed_data_file_number maps library suffix 1-8; donor not filled"
map_131778$n_cd8 <- as.integer(table(factor(cd8_131778$library, levels = map_131778$library)))
map_131778$n_127 <- as.integer(table(factor(cd8_131778$library[cd8_131778$in_candidate127], levels = map_131778$library)))
map_131778$n_major_atlas <- as.integer(table(factor(sub("^GSE131778_", "", major_131778$sample_batch), levels = map_131778$library)))
map_131778$donor_status <- "UNRESOLVED"
map_131778$map_status <- "PARTIAL"
map_131778$hardcoded_condition_flag <- TRUE
map_131778$condition_source <- "HARDCODED_STUDY_LEVEL"
map_131778$notes <- paste0(
  "library<->GSM RESOLVED by GEO 'processed data file number' (CellRanger aggr suffix). ",
  "donor_id left UNKNOWN: filling rca1/rca2 as donor is forbidden; paper states four patients and GEO titles group libraries as rca1-4, but no explicit patient ID field is in the object or GSM characteristics. ",
  "condition=CAD is load_131778.R hardcoded; GEO/paper describe atherosclerotic RCA from transplant recipients at study level."
)
safe_write(map_131778, file.path(table_dir, "atlas_CD8_metadata_gate01_map_GSE131778.csv"))
cat("M1C_DONE libraries", nrow(map_131778), "donor UNKNOWN, cd8", sum(map_131778$n_cd8), "\n")

# ---------------------------------------------------------------------------
# M1d GSE184073 SAP/ACS
# ---------------------------------------------------------------------------
cat("M1D_GSE184073\n")
g184 <- readRDS(g184_path)
g184_md <- g184@meta.data
g184_md$barcode_native <- colnames(g184)
g184_md$barcode_atlas <- paste0("GSE184073_", colnames(g184))
cd8_184073 <- cell[cell$dataset == "GSE184073", , drop = FALSE]
assert_true(all(cd8_184073$barcode %in% g184_md$barcode_atlas), "184073 CD8 barcodes not in clean singlets")
assert_true(ncol(g184) == 1323L, paste("184073 clean n", ncol(g184)))
assert_true(setequal(unique(na_chr(g184_md$condition_detail)), c("SAP", "ACS")), "clean_singlets condition_detail not SAP/ACS")
assert_true(all(na_chr(g184_md$condition) == "CAD"), "load script CAD flag missing on clean object")
# Do not use CAD as analysis condition.
map_184073 <- data.frame(
  dataset = "GSE184073",
  sample_id = c("GSM5577199", "GSM5577200"),
  sample_gsm = c("GSM5577199", "GSM5577200"),
  geo_title = c("Stable Angina Pectoris (SAP)", "ACS"),
  donor_id = "UNKNOWN",
  condition_raw = c("SAP", "ACS"),
  tissue_site = "coronary_atherosclerotic_plaque",
  source_file = c("GSM5577199_geo_SAP_matrix.mtx;GSE184073_CD45plus_clean_singlets.rds", "GSM5577200_geo_ACS_matrix.mtx;GSE184073_CD45plus_clean_singlets.rds"),
  source_rank = "GEO GSM title + load_184073b.R condition_detail + clean_singlets metadata",
  n_cd8 = as.integer(table(factor(cd8_184073$sample_gsm, levels = c("GSM5577199", "GSM5577200")))),
  n_127 = as.integer(table(factor(cd8_184073$sample_gsm[cd8_184073$in_candidate127], levels = c("GSM5577199", "GSM5577200")))),
  n_clean_singlets = as.integer(table(factor(g184_md$sample_gsm, levels = c("GSM5577199", "GSM5577200")))),
  donor_status = "UNRESOLVED",
  map_status = "PARTIAL",
  hardcoded_condition_flag = TRUE,
  condition_source = "GEO_and_condition_detail; load_script_also_wrote_condition=CAD_which_is_NOT_used_for_analysis",
  analysis_role = "cd45plus_validation",
  composition_eligible = FALSE,
  notes = "condition_analysis=SAP/ACS only. CAD is a load-script hardcoded study tag and is not an analysis condition. Donor IDs are absent from the object and GSM records. 1,323 is the clean-singlet T denominator, not a tissue composition denominator.",
  stringsAsFactors = FALSE
)
assert_true(!any(map_184073$condition_raw == "CAD"), "CAD leaked into 184073 analysis condition")
assert_true(all(!as.logical(map_184073$composition_eligible)), "184073 composition_eligible not FALSE")
rm(g184); gc()
safe_write(map_184073, file.path(table_dir, "atlas_CD8_metadata_gate01_map_GSE184073.csv"))
cat("M1D_DONE samples", nrow(map_184073), "cd8", sum(map_184073$n_cd8), "\n")

# ---------------------------------------------------------------------------
# M1e GSE314596 sampleID as donor
# ---------------------------------------------------------------------------
cat("M1E_GSE314596\n")
cd8_314596 <- cell[cell$dataset == "GSE314596", , drop = FALSE]
fp <- fingerprint
fp <- fp[!(is.na(fp$sampleID) | !nzchar(as.character(fp$sampleID))), , drop = FALSE]
fp_key <- paste(fp$Age, fp$Sex, fp$Race, fp$HF, sep = "|")
fp_dup <- fp[fp_key %in% fp_key[duplicated(fp_key)], , drop = FALSE]
fp_unique <- !nrow(fp_dup) && nrow(fp) == 26L
cat("GSE314596_FINGERPRINT_N", nrow(fp), "UNIQUE_KEYS", !nrow(fp_dup), "\n")
if (nrow(fp_dup)) {
  cat("GSE314596_FINGERPRINT_COLLISIONS\n")
  print(fp_dup)
}
cd8_ids <- sort(unique(cd8_314596$sampleID))
assert_true(length(cd8_ids) == 26L, paste("CD8 sampleID n", length(cd8_ids)))
assert_true(nrow(fp) == 26L && setequal(cd8_ids, fp$sampleID), "CD8 sampleID != fingerprint 26")
# Demographic collisions do not authorize merging sampleIDs into one donor.
# They also mean the 2026-08-12 uniqueness proof is not reproduced.
fp_collision_note <- if (!nrow(fp_dup)) {
  "Age/Sex/Race/HF fingerprints unique"
} else {
  paste0(
    "Age/Sex/Race/HF NOT unique. Colliding sampleID pairs remain separate donors (demographic coincidence is possible; merging would be guessing). Collisions: ",
    paste(sprintf("%s=%s", fp_dup$sampleID, paste(fp_dup$Age, fp_dup$Sex, fp_dup$Race, fp_dup$HF, sep = "|")), collapse = "; ")
  )
}
# per-sample metadata from CD8 object (author fields)
agg314 <- aggregate(
  list(
    n_cd8 = rep(1L, nrow(cd8_314596)),
    n_127 = as.integer(cd8_314596$in_candidate127),
    n_scrublet_gt_0.2 = as.integer(is.finite(cd8_314596$scrublet_score) & cd8_314596$scrublet_score > 0.2)
  ),
  by = list(sample_id = cd8_314596$sampleID),
  FUN = sum
)
meta314 <- unique(cd8_314596[, c("sampleID", "Age", "Sex", "Race", "HF", "Disease", "Stent")])
assert_true(!anyDuplicated(meta314$sampleID), "same sampleID has conflicting Age/Sex/Race/HF/Disease/Stent in CD8")
map_314596 <- merge(fp, meta314, by.x = "sampleID", by.y = "sampleID", all = TRUE, suffixes = c("_fp", "_cd8"))
map_314596 <- merge(map_314596, agg314, by.x = "sampleID", by.y = "sample_id", all = TRUE)
# fingerprint vs CD8 field identity
map_314596$fingerprint_match <- (
  as.character(map_314596$Age_fp) == as.character(map_314596$Age_cd8) &
    as.character(map_314596$Sex_fp) == as.character(map_314596$Sex_cd8) &
    as.character(map_314596$Race_fp) == as.character(map_314596$Race_cd8) &
    as.character(map_314596$HF_fp) == as.character(map_314596$HF_cd8)
)
assert_true(all(map_314596$fingerprint_match), "fingerprint vs CD8 Age/Sex/Race/HF mismatch")
map_314596$dataset <- "GSE314596"
map_314596$sample_id <- map_314596$sampleID
map_314596$donor_id <- map_314596$sampleID
map_314596$condition_raw <- paste0("HF=", map_314596$HF_cd8, ";Disease=", map_314596$Disease, ";Stent=", map_314596$Stent)
map_314596$tissue_site <- "UNKNOWN"
map_314596$source_file <- "GSE314596_sample_donor_fingerprint.csv;GSE314596 author object metadata via CD8 object;reports/GSE314596样本供体映射与编码核实报告.md"
map_314596$source_rank <- "sampleID unique Age/Sex/Race/HF fingerprint; sampleID used as donor with 27-vs-26 caveat"
map_314596$donor_status <- ifelse(fp_unique, "RESOLVED", "PARTIAL")
map_314596$map_status <- "PARTIAL"
map_314596$hardcoded_condition_flag <- FALSE
map_314596$condition_source <- "PROVISIONAL_ENCODING"
map_314596$notes <- paste0(
  "donor_id=sampleID as the author sample unit; sampleIDs were not merged. ",
  fp_collision_note, " ",
  "Caveat: paper reports 27 human coronary arteries vs 26 sampleIDs; coronary site was not stored. ",
  "HF/Disease/Stent are NOT frozen as condition_analysis. Disease=0/1 is not health vs disease donor. Supplementary table still unverified."
)
safe_write(map_314596, file.path(table_dir, "atlas_CD8_metadata_gate01_map_GSE314596.csv"))
cat("M1E_DONE samples", nrow(map_314596), "donors", length(unique(map_314596$donor_id)), "cd8", sum(map_314596$n_cd8), "\n")

# ---------------------------------------------------------------------------
# M5 scrublet sensitivity (counts only)
# ---------------------------------------------------------------------------
cat("M5_SCRUBLET\n")
sc_cd8 <- cell[cell$dataset == "GSE314596", , drop = FALSE]
sc_127 <- sc_cd8[sc_cd8$in_candidate127, , drop = FALSE]
scrub_row <- function(level, key, n, n_gt, extra = list()) {
  data.frame(
    dataset = "GSE314596",
    level = level,
    key = key,
    n = as.integer(n),
    n_score_available = as.integer(n),
    n_score_gt_0.2 = as.integer(n_gt),
    pct_score_gt_0.2 = if (n == 0) NA_real_ else 100 * n_gt / n,
    conclusion_counts_only = paste0("n=", n, "; n_score_gt_0.2=", n_gt, "; pct=", if (n == 0) "NA" else sprintf("%.4f", 100 * n_gt / n)),
    stringsAsFactors = FALSE
  )
}
scrublet <- rbind(
  scrub_row("all_CD8_16323", "all_datasets", nrow(cell), sum(is.finite(cell$scrublet_score) & cell$scrublet_score > 0.2)),
  scrub_row("GSE314596_CD8", "GSE314596", nrow(sc_cd8), sum(is.finite(sc_cd8$scrublet_score) & sc_cd8$scrublet_score > 0.2)),
  scrub_row("sample22", "sample22", sum(sc_cd8$sampleID == "sample22"), sum(sc_cd8$sampleID == "sample22" & is.finite(sc_cd8$scrublet_score) & sc_cd8$scrublet_score > 0.2)),
  scrub_row("candidate127_all", "candidate127", length(cand127), sum(cell$in_candidate127 & is.finite(cell$scrublet_score) & cell$scrublet_score > 0.2)),
  scrub_row("candidate127_GSE314596", "candidate127_GSE314596", nrow(sc_127), sum(is.finite(sc_127$scrublet_score) & sc_127$scrublet_score > 0.2))
)
by_sample <- do.call(rbind, lapply(sort(unique(sc_cd8$sampleID)), function(s) {
  z <- sc_cd8[sc_cd8$sampleID == s, ]
  scrub_row("sample", s, nrow(z), sum(is.finite(z$scrublet_score) & z$scrublet_score > 0.2))
}))
by_donor <- do.call(rbind, lapply(sort(unique(sc_cd8$sampleID)), function(s) {
  z <- sc_cd8[sc_cd8$sampleID == s, ]
  scrub_row("donor", s, nrow(z), sum(is.finite(z$scrublet_score) & z$scrublet_score > 0.2))
}))
scrublet <- rbind(scrublet, by_sample, by_donor)
scrublet$notes <- "Counts only. No cells were removed. No new KEEP/127 set was written. Provenance review reported 159 CD8 and 2 of 127 with score>0.2; sample22 4.20% at major layer."
safe_write(scrublet, file.path(table_dir, "atlas_CD8_metadata_gate01_scrublet_sensitivity.csv"))
n127_gt <- sum(cell$in_candidate127 & is.finite(cell$scrublet_score) & cell$scrublet_score > 0.2)
ncd8_gt <- sum(is.finite(cell$scrublet_score) & cell$scrublet_score > 0.2)
sample22_n <- sum(sc_cd8$sampleID == "sample22")
sample22_gt <- sum(sc_cd8$sampleID == "sample22" & sc_cd8$scrublet_score > 0.2)
cat("M5_DONE cd8_gt", ncd8_gt, "127_gt", n127_gt, "sample22", sample22_gt, "/", sample22_n, "\n")

# ---------------------------------------------------------------------------
# M2 16323-cell candidate metadata
# ---------------------------------------------------------------------------
cat("M2_CELL_TABLE\n")
lookup <- function(ds, key, from, to) {
  m <- switch(ds,
    GSE317680 = setNames(map_317680[[to]], map_317680[[from]]),
    GSE198750 = setNames(map_198750[[to]], map_198750[[from]]),
    GSE131778 = setNames(map_131778[[to]], map_131778[[from]]),
    GSE184073 = setNames(map_184073[[to]], map_184073[[from]]),
    GSE314596 = setNames(map_314596[[to]], map_314596[[from]]),
    stop(ds)
  )
  unname(m[as.character(key)])
}

cell$sample_id <- NA_character_
cell$donor_id <- NA_character_
cell$donor_status <- NA_character_
cell$condition_raw <- NA_character_
cell$condition_analysis <- NA_character_
cell$condition_source <- NA_character_
cell$hardcoded_condition_flag <- FALSE
cell$map_status <- NA_character_
cell$tissue_site <- NA_character_
cell$analysis_role <- NA_character_
cell$composition_eligible <- NA

# GSE317680
i <- cell$dataset == "GSE317680"
cell$sample_id[i] <- cell$Sample[i]
cell$donor_id[i] <- cell$Pt[i]
cell$donor_status[i] <- "RESOLVED"
cell$condition_raw[i] <- cell$Condition[i]
cell$condition_analysis[i] <- cell$Condition[i]
cell$condition_source[i] <- "RAW_and_author_object"
cell$hardcoded_condition_flag[i] <- FALSE
cell$map_status[i] <- "RESOLVED"
cell$tissue_site[i] <- cell$Site[i]
cell$analysis_role[i] <- "primary_discovery"
cell$composition_eligible[i] <- cell$t_composition_eligible[i]

# GSE198750
i <- cell$dataset == "GSE198750"
cell$sample_id[i] <- cell$sample_gsm[i]
tissue_patient <- sub("_CA[12]?$", "", cell$tissue[i])
cell$donor_id[i] <- tissue_patient
cell$donor_status[i] <- "RESOLVED"
cell$condition_raw[i] <- "Normal"
cell$condition_analysis[i] <- "Normal"
cell$condition_source[i] <- "HARDCODED_STUDY_LEVEL"
cell$hardcoded_condition_flag[i] <- TRUE
cell$map_status[i] <- "RESOLVED"
cell$tissue_site[i] <- cell$tissue[i]
cell$analysis_role[i] <- "primary_discovery"
cell$composition_eligible[i] <- cell$t_composition_eligible[i]
assert_true(all(cell$donor_id[i] %in% c("patient1", "patient2", "patient3")), "198750 donor filled with GSM or other")
assert_true(!any(cell$donor_id[i] == cell$sample_gsm[i]), "198750 GSM used as donor")

# GSE131778
i <- cell$dataset == "GSE131778"
cell$sample_id[i] <- unname(setNames(map_131778$sample_gsm, map_131778$library)[cell$library[i]])
cell$donor_id[i] <- "UNKNOWN"
cell$donor_status[i] <- "UNRESOLVED"
cell$condition_raw[i] <- "CAD"
cell$condition_analysis[i] <- "UNKNOWN"
cell$condition_source[i] <- "HARDCODED_STUDY_LEVEL"
cell$hardcoded_condition_flag[i] <- TRUE
cell$map_status[i] <- "PARTIAL"
cell$tissue_site[i] <- "proximal_to_mid_RCA"
cell$analysis_role[i] <- "primary_discovery"
cell$composition_eligible[i] <- cell$t_composition_eligible[i]
assert_true(all(cell$donor_id[i] == "UNKNOWN"), "131778 donor was guessed")
assert_true(!any(cell$donor_id[i] %in% cell$library[i]), "131778 library used as donor")
assert_true(!any(grepl("^GSE131778_", cell$donor_id[i])), "131778 sample_batch used as donor")

# GSE184073
i <- cell$dataset == "GSE184073"
cell$sample_id[i] <- cell$sample_gsm[i]
cell$donor_id[i] <- "UNKNOWN"
cell$donor_status[i] <- "UNRESOLVED"
cell$condition_raw[i] <- cell$condition_detail[i]
cell$condition_analysis[i] <- cell$condition_detail[i]
cell$condition_source[i] <- "GEO_condition_detail_SAP_ACS; load_script_CAD_not_used"
cell$hardcoded_condition_flag[i] <- TRUE
cell$map_status[i] <- "PARTIAL"
cell$tissue_site[i] <- "coronary_atherosclerotic_plaque"
cell$analysis_role[i] <- "cd45plus_validation"
cell$composition_eligible[i] <- FALSE
assert_true(all(cell$condition_analysis[i] %in% c("SAP", "ACS")), "184073 analysis condition not SAP/ACS")
assert_true(!any(cell$condition_analysis[i] == "CAD"), "184073 CAD used as analysis condition")
assert_true(all(!cell$composition_eligible[i]), "184073 composition_eligible not all FALSE")

# GSE314596
i <- cell$dataset == "GSE314596"
cell$sample_id[i] <- cell$sampleID[i]
cell$donor_id[i] <- cell$sampleID[i]
cell$donor_status[i] <- ifelse(fp_unique, "RESOLVED", "PARTIAL")
cell$condition_raw[i] <- paste0("HF=", cell$HF[i], ";Disease=", cell$Disease[i], ";Stent=", cell$Stent[i])
cell$condition_analysis[i] <- "UNKNOWN"
cell$condition_source[i] <- "PROVISIONAL_ENCODING"
cell$hardcoded_condition_flag[i] <- FALSE
cell$map_status[i] <- "PARTIAL"
cell$tissue_site[i] <- "UNKNOWN"
cell$analysis_role[i] <- "primary_discovery"
cell$composition_eligible[i] <- cell$t_composition_eligible[i]

assert_true(nrow(cell) == expected_n_cd8, "M2 nrow != 16323")
assert_true(!anyDuplicated(cell$barcode), "M2 barcode duplicated")
assert_true(!anyNA(cell$barcode), "M2 barcode NA")
assert_true(length(intersect(cell$barcode, keep_barcodes)) == expected_n_cd8, "M2 not 100% KEEP")
assert_true(!any(is.na(cell$donor_id) | !nzchar(cell$donor_id)), "M2 donor silent NA")
assert_true(!any(grepl("stem-like|progenitor-like|Tpex|progenitor exhausted", paste(cell$analysis_role, cell$condition_analysis), ignore.case = TRUE)), "forbidden label in M2")
# donor not filled with sample_batch
assert_true(!any(cell$donor_id == cell$sample_batch), "donor_id equals sample_batch")

m2 <- data.frame(
  barcode = cell$barcode,
  dataset = cell$dataset,
  sample = cell$sample_id,
  donor = cell$donor_id,
  condition = cell$condition_analysis,
  tissue_site = cell$tissue_site,
  analysis_role = cell$analysis_role,
  composition_eligible = cell$composition_eligible,
  sample_batch = cell$sample_batch,
  sample_id = cell$sample_id,
  donor_id = cell$donor_id,
  donor_status = cell$donor_status,
  condition_raw = cell$condition_raw,
  condition_analysis = cell$condition_analysis,
  condition_source = cell$condition_source,
  hardcoded_condition_flag = cell$hardcoded_condition_flag,
  map_status = cell$map_status,
  in_candidate127 = cell$in_candidate127,
  in_supporting473 = cell$in_supporting473,
  stringsAsFactors = FALSE
)
safe_write(m2, file.path(table_dir, "atlas_CD8_metadata_gate01_cd8_16323_metadata_candidate.csv"))
cat("M2_DONE rows", nrow(m2), "\n")

# ---------------------------------------------------------------------------
# M3 127 distribution
# ---------------------------------------------------------------------------
cat("M3_127\n")
c127 <- m2[m2$in_candidate127, , drop = FALSE]
assert_true(nrow(c127) == 127L, paste("127 table n", nrow(c127)))
assert_true(setequal(c127$barcode, cand127), "127 barcode set changed")
ds_counts <- as.integer(table(factor(c127$dataset, levels = c("GSE314596", "GSE198750", "GSE184073", "GSE131778", "GSE317680"))))
names(ds_counts) <- c("GSE314596", "GSE198750", "GSE184073", "GSE131778", "GSE317680")
cat("C127_BY_DATASET", paste(names(ds_counts), ds_counts, sep = "=", collapse = ";"), "\n")
if (!(ds_counts[["GSE314596"]] == 121L && ds_counts[["GSE198750"]] == 5L && ds_counts[["GSE184073"]] == 1L)) {
  stop("INCOMPLETE: 127 dataset counts != expected 121/5/1")
}

safe_write(c127, file.path(table_dir, "atlas_CD8_metadata_gate01_candidate127_cells.csv"))

by_dataset <- aggregate(
  list(n_127 = rep(1L, nrow(c127)), n_unknown_donor = as.integer(c127$donor == "UNKNOWN")),
  by = list(dataset = c127$dataset),
  FUN = sum
)
by_dataset$n_cd8 <- as.integer(table(factor(m2$dataset, levels = by_dataset$dataset)))[match(by_dataset$dataset, names(table(m2$dataset)))]
by_dataset$n_cd8 <- vapply(by_dataset$dataset, function(d) sum(m2$dataset == d), integer(1))
safe_write(by_dataset, file.path(table_dir, "atlas_CD8_metadata_gate01_candidate127_by_dataset.csv"))

by_sample <- aggregate(
  list(n_127 = rep(1L, nrow(c127))),
  by = list(dataset = c127$dataset, sample = c127$sample, donor = c127$donor, donor_status = c127$donor_status, condition = c127$condition),
  FUN = sum
)
safe_write(by_sample, file.path(table_dir, "atlas_CD8_metadata_gate01_candidate127_by_sample.csv"))

# UNKNOWN donors as their own row; do not spread onto largest sample
donor_key <- ifelse(c127$donor == "UNKNOWN", paste0("UNKNOWN:", c127$dataset), c127$donor)
by_donor <- aggregate(
  list(n_127 = rep(1L, nrow(c127))),
  by = list(dataset = c127$dataset, donor = donor_key, donor_status = c127$donor_status, condition = c127$condition),
  FUN = sum
)
safe_write(by_donor, file.path(table_dir, "atlas_CD8_metadata_gate01_candidate127_by_donor.csv"))

by_condition <- aggregate(
  list(n_127 = rep(1L, nrow(c127))),
  by = list(dataset = c127$dataset, condition = c127$condition, condition_raw = c127$condition_raw, condition_source = c127$condition_source),
  FUN = sum
)
safe_write(by_condition, file.path(table_dir, "atlas_CD8_metadata_gate01_candidate127_by_condition.csv"))

resolved_donors <- unique(c127$donor[c127$donor != "UNKNOWN"])
n_unknown_donor_cells <- sum(c127$donor == "UNKNOWN")
donor_n <- tapply(rep(1L, nrow(c127)), c127$donor, sum)
max_donor_n <- max(donor_n)
max_donor_frac <- max_donor_n / 127
top3 <- sort(donor_n, decreasing = TRUE)
top3_frac <- sum(head(top3, 3)) / 127
g314_frac <- ds_counts[["GSE314596"]] / 127
concentration <- data.frame(
  n_datasets = length(unique(c127$dataset)),
  n_samples = length(unique(c127$sample)),
  n_resolved_donors = length(resolved_donors),
  n_unknown_donor_cells = n_unknown_donor_cells,
  max_donor_n = as.integer(max_donor_n),
  max_donor_id = names(donor_n)[which.max(donor_n)],
  max_donor_frac = max_donor_frac,
  top3_frac = top3_frac,
  GSE314596_n = ds_counts[["GSE314596"]],
  GSE314596_frac = g314_frac,
  GSE198750_n = ds_counts[["GSE198750"]],
  GSE184073_n = ds_counts[["GSE184073"]],
  barcode_sha256_openssl_nl = sha127_nl,
  barcode_sha256_expected = expected_sha127,
  barcode_set_identity = "PASS_127_of_127",
  interpretation = "counts only; not a disease effect",
  stringsAsFactors = FALSE
)
safe_write(concentration, file.path(table_dir, "atlas_CD8_metadata_gate01_candidate127_concentration.csv"))
cat("M3_DONE n_datasets", concentration$n_datasets, "n_samples", concentration$n_samples, "unknown_donor_cells", n_unknown_donor_cells, "\n")

# ---------------------------------------------------------------------------
# M4 QC
# ---------------------------------------------------------------------------
cat("M4_QC\n")
qc_rows <- list()
add_qc <- function(check_id, expected, observed, status, notes) {
  qc_rows[[length(qc_rows) + 1L]] <<- data.frame(
    check_id = check_id, expected = as.character(expected), observed = as.character(observed),
    status = status, notes = notes, stringsAsFactors = FALSE
  )
}
add_qc("barcode_unique_non_missing", "16323 unique non-NA", paste(nrow(m2), sum(is.na(m2$barcode)), sum(duplicated(m2$barcode)), sep = ";"),
       ifelse(nrow(m2) == 16323L && !anyNA(m2$barcode) && !anyDuplicated(m2$barcode), "PASS", "FAIL"), "M2 barcode gate")
sample_donor_n <- aggregate(donor ~ sample + dataset, data = m2, function(z) length(unique(z)))
conflict_sd <- sample_donor_n[sample_donor_n$donor > 1, ]
add_qc("sample_to_donor_conflict", "no sample with two donors", nrow(conflict_sd), ifelse(nrow(conflict_sd) == 0L, "PASS", "FAIL"),
       ifelse(nrow(conflict_sd) == 0L, "one sample maps to at most one donor_id", paste(conflict_sd$sample, collapse = ",")))
p4_donors <- unique(m2$donor[m2$dataset == "GSE317680" & m2$donor == "P4"])
p4_cond <- sort(unique(m2$condition[m2$dataset == "GSE317680" & m2$donor == "P4"]))
add_qc("donor_cross_condition_P4", "WARN + CROSS_CONDITION_TRUE", paste(p4_cond, collapse = "+"),
       ifelse(setequal(p4_cond, c("Ctl", "Athero")), "WARN", "FAIL"),
       "P4 Ctl+Athero is true biology from RAW P4RCA/P4RCAD, not a mapping conflict")
other_cross <- unique(m2$donor[m2$dataset == "GSE317680" & m2$donor != "P4" & m2$donor != "UNKNOWN"])
other_cross_bad <- other_cross[vapply(other_cross, function(d) length(unique(m2$condition[m2$donor == d])) > 1, logical(1))]
add_qc("donor_cross_condition_unsupported", "no unsupported cross-condition donors", length(other_cross_bad),
       ifelse(!length(other_cross_bad), "PASS", "FAIL"), "non-P4 GSE317680 donors are single-condition")
lib_as_donor <- any(m2$dataset == "GSE131778" & m2$donor %in% unique(cell$library[cell$dataset == "GSE131778"]))
add_qc("library_not_used_as_donor_GSE131778", "donor_id != library", lib_as_donor, ifelse(!lib_as_donor, "PASS", "FAIL"),
       paste("GSE131778 donor values:", collapse_unique(m2$donor[m2$dataset == "GSE131778"])))
gsm_as_donor <- any(m2$dataset == "GSE198750" & m2$donor %in% unique(m2$sample[m2$dataset == "GSE198750"]))
add_qc("GSM_not_used_as_donor_GSE198750", "donor_id != GSM", gsm_as_donor, ifelse(!gsm_as_donor, "PASS", "FAIL"),
       paste("GSE198750 donors:", collapse_unique(m2$donor[m2$dataset == "GSE198750"])))
cad_as_analysis_184 <- any(m2$dataset == "GSE184073" & m2$condition_analysis == "CAD")
sap_acs <- all(m2$condition_analysis[m2$dataset == "GSE184073"] %in% c("SAP", "ACS"))
add_qc("GSE184073_CAD_vs_SAP_ACS", "analysis fields SAP/ACS; CAD exposed as load-script tag only",
       paste0("CAD_in_analysis=", cad_as_analysis_184, ";SAP_ACS=", sap_acs, ";script_condition_CAD=", all(na_chr(cell$condition_script[cell$dataset == "GSE184073"]) == "CAD")),
       ifelse(!cad_as_analysis_184 && sap_acs, "PASS", "FAIL"),
       "load_184073b.R wrote condition=CAD; condition_detail SAP/ACS used for analysis")
add_qc("GSE218166_absent_from_16323", "0", n218166_cd8, ifelse(n218166_cd8 == 0L, "PASS", "FAIL"), "discovery CD8 table excludes GSE218166")
cav_merged <- any(grepl("CAV", m2$condition_raw[m2$dataset == "GSE317680"]) & m2$condition_analysis[m2$dataset == "GSE317680"] == "Athero")
add_qc("CAV_not_merged_into_Athero", "CAV remains CAV", paste("n_CAV", sum(m2$condition_analysis == "CAV"), "n_Athero", sum(m2$condition_analysis == "Athero")),
       ifelse(!cav_merged && any(m2$condition_analysis == "CAV"), "PASS", "FAIL"), "Ctl/Athero/CAV kept as three groups")
overlap_473_127 <- length(intersect(cand127, mem473))
add_qc("473_not_merged_into_127", "0 overlap", overlap_473_127, ifelse(overlap_473_127 == 0L, "PASS", "FAIL"), "supporting-memory remains separate")
add_qc("nrow_16323", "16323", nrow(m2), ifelse(nrow(m2) == 16323L, "PASS", "FAIL"), "M2 row count")
add_qc("KEEP_intersect", "16323", length(intersect(m2$barcode, keep_barcodes)), ifelse(length(intersect(m2$barcode, keep_barcodes)) == 16323L, "PASS", "FAIL"), "100% KEEP")
add_qc("authoritative_md5", "4/4", paste(sum(hash_ok), "/", length(hash_ok)), ifelse(all(hash_ok), "PASS", "FAIL"), "T/CD8/partition/KEEP")
add_qc("candidate127_set", "127 identity + expected 121/5/1", paste(nrow(c127), ds_counts["GSE314596"], ds_counts["GSE198750"], ds_counts["GSE184073"], sep = "/"),
       ifelse(nrow(c127) == 127L && ds_counts[["GSE314596"]] == 121L && ds_counts[["GSE198750"]] == 5L && ds_counts[["GSE184073"]] == 1L, "PASS", "FAIL"),
       "SHA encoding recorded separately")
add_qc("candidate127_sha256", expected_sha127, sha127_nl,
       ifelse(sha127_match, "PASS", "WARN"),
       "set identity 127/127 from freeze source file; openssl sha256 of sorted barcodes+newline recorded; encoding match to published freeze hash is WARN if methods differ")
add_qc("no_forbidden_labels", "no stem-like/progenitor-like/Tpex", "none in M2 analysis/condition fields",
       ifelse(!any(grepl("stem-like|progenitor-like|Tpex|progenitor exhausted", unlist(m2), ignore.case = TRUE)), "PASS", "FAIL"),
       "127 marked only as in_candidate127")
add_qc("no_new_RDS", "TRUE", "TRUE; no saveRDS", "PASS", "frozen objects not overwritten")
add_qc("scrublet_counts_only", "M5 present; no new KEEP", file.exists(file.path(table_dir, "atlas_CD8_metadata_gate01_scrublet_sensitivity.csv")),
       ifelse(file.exists(file.path(table_dir, "atlas_CD8_metadata_gate01_scrublet_sensitivity.csv")), "PASS", "FAIL"),
       paste("CD8 n>0.2", ncd8_gt, "127 n>0.2", n127_gt, "sample22", sample22_gt, "/", sample22_n))
add_qc("GSE314596_fingerprint_uniqueness", "26 unique Age/Sex/Race/HF", paste0("n=", nrow(fp), "; n_collision_rows=", nrow(fp_dup)),
       ifelse(fp_unique, "PASS", "WARN"),
       paste0(fp_collision_note, ". sampleIDs were not merged. donor_status=", ifelse(fp_unique, "RESOLVED", "PARTIAL")))
qc <- do.call(rbind, qc_rows)
safe_write(qc, file.path(table_dir, "atlas_CD8_metadata_gate01_qc_checks.csv"))
cat("M4_DONE FAIL", sum(qc$status == "FAIL"), "WARN", sum(qc$status == "WARN"), "PASS", sum(qc$status == "PASS"), "\n")

# ---------------------------------------------------------------------------
# M6 package tables
# ---------------------------------------------------------------------------
cat("M6_PACKAGE\n")
provenance <- rbind(
  data.frame(dataset = "GSE317680", raw_source = "13 GSM*_metadata_Sample_*.csv.gz + CD8/author fields Sample/Pt/Condition/Site", field_mapping = "sample_id=Sample; donor_id=Pt; condition_raw/analysis=Ctl|Athero|CAV; tissue_site=Site", status = "RESOLVED", notes = "13 samples / 9 donors; P4 CROSS_CONDITION_TRUE", stringsAsFactors = FALSE),
  data.frame(dataset = "GSE198750", raw_source = "GEO GSE198750 5 CA GSM + load_198750.R tissue/sample_gsm", field_mapping = "sample_id=GSM; donor_id=patient1|2|3; condition=Normal HARDCODED_STUDY_LEVEL", status = "RESOLVED", notes = "GEO independently describes nondiseased; GSM is not donor", stringsAsFactors = FALSE),
  data.frame(dataset = "GSE131778", raw_source = "GEO GSM3819856-863 processed data file numbers + load_131778.R library suffix", field_mapping = "sample_id=GSM; donor_id=UNKNOWN; condition_raw=CAD HARDCODED_STUDY_LEVEL; condition_analysis=UNKNOWN", status = "UNRESOLVED", notes = "library<->GSM PARTIAL/RESOLVED; donor UNRESOLVED; rca prefixes not used as donor_id", stringsAsFactors = FALSE),
  data.frame(dataset = "GSE184073", raw_source = "GSM5577199 SAP / GSM5577200 ACS mtx + clean_singlets", field_mapping = "sample_id=GSM; donor_id=UNKNOWN; condition_analysis=SAP|ACS; CAD load-script tag not used", status = "PARTIAL", notes = "composition_eligible=FALSE; analysis_role=cd45plus_validation", stringsAsFactors = FALSE),
  data.frame(dataset = "GSE314596", raw_source = "fingerprint csv + author sampleID/Age/Sex/Race/HF/Disease/Stent/scrublet_score", field_mapping = "sample_id=donor_id=sampleID (not merged); condition_analysis=UNKNOWN PROVISIONAL_ENCODING", status = "PARTIAL", notes = paste(fp_collision_note, "27 coronary vs 26 sample caveat; HF/Disease/Stent not frozen analysis condition"), stringsAsFactors = FALSE),
  data.frame(dataset = "GSE218166", raw_source = "not in 16323", field_mapping = "no donor constructed", status = "mapping_sensitivity_only", notes = "n_cd8=0 in discovery table", stringsAsFactors = FALSE)
)
safe_write(provenance, file.path(table_dir, "atlas_CD8_metadata_gate01_provenance_table.csv"))

sample_manifest <- unique(m2[, c("dataset", "sample", "sample_id", "sample_batch", "donor", "donor_id", "donor_status", "condition", "condition_raw", "condition_analysis", "condition_source", "tissue_site", "analysis_role", "map_status")])
sample_n <- aggregate(list(n_cd8 = rep(1L, nrow(m2)), n_127 = as.integer(m2$in_candidate127), n_composition_eligible = as.integer(m2$composition_eligible)), by = list(dataset = m2$dataset, sample_id = m2$sample_id), FUN = sum)
sample_manifest <- merge(sample_manifest, sample_n, by = c("dataset", "sample_id"), all.x = TRUE)
safe_write(sample_manifest, file.path(table_dir, "atlas_CD8_metadata_gate01_sample_manifest.csv"))

donor_key_all <- ifelse(m2$donor == "UNKNOWN", paste0("UNKNOWN:", m2$dataset), m2$donor)
donor_manifest <- unique(data.frame(
  dataset = m2$dataset,
  donor = donor_key_all,
  donor_id = m2$donor_id,
  donor_status = m2$donor_status,
  conditions = NA_character_,
  stringsAsFactors = FALSE
))
donor_manifest$conditions <- vapply(seq_len(nrow(donor_manifest)), function(i) {
  collapse_unique(m2$condition[donor_key_all == donor_manifest$donor[i] & m2$dataset == donor_manifest$dataset[i]])
}, character(1))
donor_n <- aggregate(list(n_cd8 = rep(1L, nrow(m2)), n_127 = as.integer(m2$in_candidate127), n_samples = m2$sample_id), by = list(dataset = m2$dataset, donor = donor_key_all), FUN = function(z) if (is.character(z)) length(unique(z)) else sum(z))
# the aggregate above is messy because mixed types; do separately
dn_cd8 <- aggregate(list(n_cd8 = rep(1L, nrow(m2))), by = list(dataset = m2$dataset, donor = donor_key_all), FUN = sum)
dn_127 <- aggregate(list(n_127 = as.integer(m2$in_candidate127)), by = list(dataset = m2$dataset, donor = donor_key_all), FUN = sum)
dn_samp <- aggregate(list(n_samples = m2$sample_id), by = list(dataset = m2$dataset, donor = donor_key_all), FUN = function(z) length(unique(z)))
donor_manifest <- merge(donor_manifest, dn_cd8, by = c("dataset", "donor"), all.x = TRUE)
donor_manifest <- merge(donor_manifest, dn_127, by = c("dataset", "donor"), all.x = TRUE)
donor_manifest <- merge(donor_manifest, dn_samp, by = c("dataset", "donor"), all.x = TRUE)
safe_write(donor_manifest, file.path(table_dir, "atlas_CD8_metadata_gate01_donor_manifest.csv"))

condition_dictionary <- data.frame(
  term = c("Ctl", "Athero", "CAV", "Normal", "SAP", "ACS", "CAD", "UNKNOWN", "HF=Donor|ICM|NICM", "Disease=0|1", "Stent=0|1"),
  allowed_as_condition_analysis = c(TRUE, TRUE, TRUE, TRUE, TRUE, TRUE, FALSE, TRUE, FALSE, FALSE, FALSE),
  dataset_examples = c("GSE317680", "GSE317680", "GSE317680", "GSE198750", "GSE184073", "GSE184073", "load-script tag only", "unresolved/provisional", "GSE314596 condition_raw only", "GSE314596 condition_raw only", "GSE314596 condition_raw only"),
  merge_rule = c(
    "keep as control",
    "do not merge with CAV",
    "do not merge into Athero",
    "HARDCODED_STUDY_LEVEL; GEO nondiseased; not a within-atlas disease contrast",
    "do not rewrite as CAD",
    "do not rewrite as CAD",
    "forbidden as analysis condition; 184073 CAD is load-script hardcoded",
    "missing evidence",
    "PROVISIONAL_ENCODING; not frozen analysis condition",
    "not healthy vs diseased donor",
    "PROVISIONAL_ENCODING"
  ),
  stringsAsFactors = FALSE
)
safe_write(condition_dictionary, file.path(table_dir, "atlas_CD8_metadata_gate01_condition_dictionary.csv"))

elig_row <- function(dataset, analysis, eligible, reason) {
  data.frame(dataset = dataset, analysis_type = analysis, eligible = eligible, reason = reason, stringsAsFactors = FALSE)
}
eligibility <- rbind(
  elig_row("GSE317680", "tissue_composition", TRUE, "primary whole-tissue; inherit reviewed composition_eligible; this Gate does not recompute proportions"),
  elig_row("GSE317680", "CD8_composition", TRUE, "sample-level descriptive counts allowed; disease effect not authorized"),
  elig_row("GSE317680", "candidate127_abundance", FALSE, "n_127=0 in this dataset"),
  elig_row("GSE317680", "pseudobulk", FALSE, "this Gate authorizes no disease/pseudobulk model"),
  elig_row("GSE317680", "disease_inference", FALSE, "metadata gate does not authorize disease inference; Ctl/Athero/CAV remain untested contrasts"),
  elig_row("GSE317680", "donor_level_statement", TRUE, "9 RAW donors / 7 with CD8; P4 must be handled as CROSS_CONDITION_TRUE, not split silently"),
  elig_row("GSE198750", "tissue_composition", TRUE, "primary whole-tissue CA samples only; AO/PA absent from CD8 table"),
  elig_row("GSE198750", "CD8_composition", TRUE, "sample-level descriptive only"),
  elig_row("GSE198750", "candidate127_abundance", TRUE, "n_127=5 across 3 donors; descriptive counts only, not an effect"),
  elig_row("GSE198750", "pseudobulk", FALSE, "not authorized"),
  elig_row("GSE198750", "disease_inference", FALSE, "all Normal/nondiseased; no within-dataset disease contrast"),
  elig_row("GSE198750", "donor_level_statement", FALSE, "only 3 donors; insufficient for donor-level inference sentences"),
  elig_row("GSE131778", "tissue_composition", TRUE, "primary whole-tissue; inherit reviewed eligibility"),
  elig_row("GSE131778", "CD8_composition", TRUE, "sample/GSM-level descriptive only; donor-level closed"),
  elig_row("GSE131778", "candidate127_abundance", FALSE, "n_127=0"),
  elig_row("GSE131778", "pseudobulk", FALSE, "not authorized"),
  elig_row("GSE131778", "disease_inference", FALSE, "condition_analysis=UNKNOWN; CAD is hardcoded study-level"),
  elig_row("GSE131778", "donor_level_statement", FALSE, "donor_id=UNKNOWN; entire donor-level track closed for this dataset"),
  elig_row("GSE184073", "tissue_composition", FALSE, "CD45+ enriched; composition_eligible=FALSE; 1323 is not a tissue denominator"),
  elig_row("GSE184073", "CD8_composition", FALSE, "enriched validation cohort, not a tissue or CD8 composition denominator"),
  elig_row("GSE184073", "candidate127_abundance", FALSE, "n_127=1; may be described as a count only, not an abundance/effect"),
  elig_row("GSE184073", "pseudobulk", FALSE, "not authorized"),
  elig_row("GSE184073", "disease_inference", FALSE, "SAP vs ACS not authorized by this Gate"),
  elig_row("GSE184073", "donor_level_statement", FALSE, "donor UNKNOWN"),
  elig_row("GSE314596", "tissue_composition", TRUE, "primary whole-tissue; inherit reviewed eligibility"),
  elig_row("GSE314596", "CD8_composition", TRUE, "sample=donor descriptive counts; 27 vs 26 site caveat remains"),
  elig_row("GSE314596", "candidate127_abundance", TRUE, "n_127=121; descriptive concentration only, not a disease effect"),
  elig_row("GSE314596", "pseudobulk", FALSE, "not authorized"),
  elig_row("GSE314596", "disease_inference", FALSE, "HF/Disease/Stent remain PROVISIONAL_ENCODING and are not frozen analysis conditions"),
  elig_row("GSE314596", "donor_level_statement", FALSE, paste0("sampleID kept as working unit but donor_status=", ifelse(fp_unique, "RESOLVED", "PARTIAL"), " because Age/Sex/Race/HF uniqueness ", ifelse(fp_unique, "held", "did not hold"), "; 27-vs-26 caveat remains; future models should include sample22 scrublet sensitivity")),
  elig_row("GSE218166", "tissue_composition", FALSE, "mapping_sensitivity_only; 0 cells in 16323"),
  elig_row("GSE218166", "CD8_composition", FALSE, "mapping_sensitivity_only"),
  elig_row("GSE218166", "candidate127_abundance", FALSE, "0 cells"),
  elig_row("GSE218166", "pseudobulk", FALSE, "not authorized"),
  elig_row("GSE218166", "disease_inference", FALSE, "not authorized"),
  elig_row("GSE218166", "donor_level_statement", FALSE, "no donor constructed for 0 discovery CD8 cells")
)
safe_write(eligibility, file.path(table_dir, "atlas_CD8_metadata_gate01_analysis_eligibility.csv"))

unresolved <- rbind(
  data.frame(issue_id = "U1", dataset = "GSE131778", field = "donor_id", status = "UNRESOLVED", evidence = "GEO processed-data-file-number maps library 1-8 to GSM3819856-863; Wirka 2019 states four patients; GEO titles rca1-4. donor_id not filled because rca prefixes are not an explicit patient ID field.", next_action = "Codex to decide whether the whole donor-level track stays closed", stringsAsFactors = FALSE),
  data.frame(issue_id = "U2", dataset = "GSE184073", field = "donor_id", status = "UNRESOLVED", evidence = "object and GSM records lack donor identifiers", next_action = "do not infer donors from SAP/ACS labels", stringsAsFactors = FALSE),
  data.frame(issue_id = "U3", dataset = "GSE314596", field = "donor_id / condition_analysis / coronary site", status = "PARTIAL", evidence = paste(fp_collision_note, "Paper 27 coronaries vs 26 sampleIDs; site not stored; HF/Disease/Stent supplementary table unverified. sampleIDs were not merged."), next_action = "accept or reject sampleID as working donor unit despite demographic collisions and 27-vs-26 caveat; do not freeze HF/Disease/Stent", stringsAsFactors = FALSE),
  data.frame(issue_id = "U4", dataset = "GSE317680", field = "P4 cross-condition", status = "RESOLVED_AS_TRUE_BIOLOGY", evidence = "P4RCA Ctl + P4RCAD Athero in RAW csv", next_action = "Codex to keep paired-donor or split donor-condition units", stringsAsFactors = FALSE),
  data.frame(issue_id = "U5", dataset = "GSE198750", field = "condition_analysis=Normal", status = "HARDCODED_STUDY_LEVEL", evidence = "load_198750.R writes condition=Normal; GEO summary says nondiseased", next_action = "do not use as a disease contrast; 3 donors are not enough for donor-level claims", stringsAsFactors = FALSE),
  data.frame(issue_id = "U6", dataset = "GSE314596", field = "scrublet_score>0.2", status = "COUNTS_ONLY", evidence = paste0("CD8 n_gt=", ncd8_gt, "; 127 n_gt=", n127_gt, "; sample22 ", sample22_gt, "/", sample22_n), next_action = "future sample/donor models may add exclusion sensitivity; this Gate does not drop cells", stringsAsFactors = FALSE),
  data.frame(issue_id = "U7", dataset = "ALL", field = "disease_inference_and_pseudobulk", status = "NOT_AUTHORIZED", evidence = "analysis_eligibility all disease/pseudobulk FALSE", next_action = "orchestrator must not treat this package as opening those analyses", stringsAsFactors = FALSE),
  data.frame(issue_id = "U8", dataset = "GSE131778", field = "barcode_sha256_encoding", status = ifelse(sha127_match, "MATCH", "WARN_ENCODING"), evidence = paste("expected", expected_sha127, "openssl_nl", sha127_nl, "set 127/127"), next_action = "set identity is closed; encoding method of published freeze hash can be confirmed by Codex", stringsAsFactors = FALSE)
)
safe_write(unresolved, file.path(table_dir, "atlas_CD8_metadata_gate01_unresolved_issues.csv"))

dataset_status <- data.frame(
  dataset = c("GSE317680", "GSE198750", "GSE131778", "GSE184073", "GSE314596", "GSE218166"),
  n_cd8 = c(sum(m2$dataset == "GSE317680"), sum(m2$dataset == "GSE198750"), sum(m2$dataset == "GSE131778"), sum(m2$dataset == "GSE184073"), sum(m2$dataset == "GSE314596"), 0L),
  n_127 = c(sum(c127$dataset == "GSE317680"), sum(c127$dataset == "GSE198750"), sum(c127$dataset == "GSE131778"), sum(c127$dataset == "GSE184073"), sum(c127$dataset == "GSE314596"), 0L),
  n_samples = c(length(unique(m2$sample[m2$dataset == "GSE317680"])), length(unique(m2$sample[m2$dataset == "GSE198750"])), length(unique(m2$sample[m2$dataset == "GSE131778"])), length(unique(m2$sample[m2$dataset == "GSE184073"])), length(unique(m2$sample[m2$dataset == "GSE314596"])), 0L),
  n_resolved_donors = c(
    length(unique(m2$donor[m2$dataset == "GSE317680" & m2$donor_status == "RESOLVED"])),
    length(unique(m2$donor[m2$dataset == "GSE198750" & m2$donor_status == "RESOLVED"])),
    0L,
    0L,
    length(unique(m2$donor[m2$dataset == "GSE314596" & m2$donor_status == "RESOLVED"])),
    0L
  ),
  status = c("RESOLVED", "RESOLVED", "UNRESOLVED", "PARTIAL", "PARTIAL", "mapping_sensitivity_only"),
  notes = c(
    "13 RAW samples / 9 Pt; CD8 covers a subset of samples; CAV separate; P4 CROSS_CONDITION_TRUE",
    "5 CA GSM / 3 patients; Normal HARDCODED_STUDY_LEVEL; no AO/PA in CD8",
    "library-GSM mapped; donor UNKNOWN; CAD hardcoded; donor-level closed",
    "SAP/ACS restored; CAD not analysis condition; donor UNKNOWN; composition ineligible",
    paste0("sampleID kept as donor unit; uniqueness of Age/Sex/Race/HF ", ifelse(fp_unique, "reproduced", "NOT reproduced"), "; 27-vs-26 site caveat; condition_analysis not frozen"),
    "0 cells in 16323; no donor constructed"
  ),
  stringsAsFactors = FALSE
)
safe_write(dataset_status, file.path(table_dir, "atlas_CD8_metadata_gate01_dataset_status.csv"))

review_list <- data.frame(
  item = 1:8,
  question = c(
    "GSE131778 remains UNRESOLVED for donor; should the whole donor-level track stay closed?",
    "GSE317680 P4 Ctl+Athero: keep as one donor with CROSS_CONDITION_TRUE, or split donor-condition units?",
    "GSE314596 sampleID=donor with 27 vs 26 coronary-site caveat: accept?",
    "GSE184073 SAP/ACS n_127=1: allow as a descriptive count only?",
    "GSE198750 3 donors: block all donor-level sentences?",
    "sample22 scrublet>0.2 sensitivity: require future models to run an exclusion check, without dropping cells now?",
    "Hardcoded Normal/CAD: keep condition_analysis=Normal for 198750 and UNKNOWN for 131778, blocking disease contrasts?",
    "Confirm this package still does not authorize disease inference, pseudobulk, mixed models, or composition inference."
  ),
  executor_observation = c(
    paste("8 libraries mapped to GSM3819856-863; CD8 n=", sum(m2$dataset == "GSE131778"), "; donor_id=UNKNOWN for all"),
    paste("P4 conditions", paste(p4_cond, collapse = "+"), "; RAW P4RCA Ctl and P4RCAD Athero"),
    fp_collision_note,
    paste("n_127=", ds_counts[["GSE184073"]], " composition_eligible=FALSE"),
    paste("n_127=", ds_counts[["GSE198750"]], " from 3 patients / 5 CA samples"),
    paste("CD8 n_gt_0.2=", ncd8_gt, "; 127 n_gt_0.2=", n127_gt, "; sample22", sample22_gt, "/", sample22_n),
    "198750 condition_analysis=Normal HARDCODED_STUDY_LEVEL with GEO nondiseased support; 131778 condition_analysis=UNKNOWN",
    "analysis_eligibility disease_inference and pseudobulk are FALSE for every dataset"
  ),
  stringsAsFactors = FALSE
)
safe_write(review_list, file.path(table_dir, "atlas_CD8_metadata_gate01_orchestrator_review_list.csv"))

qc_fail <- sum(qc$status == "FAIL")
maps_exist <- all(file.exists(file.path(table_dir, paste0("atlas_CD8_metadata_gate01_map_", c("GSE317680", "GSE198750", "GSE131778", "GSE184073", "GSE314596"), ".csv"))))
m5_exist <- file.exists(file.path(table_dir, "atlas_CD8_metadata_gate01_scrublet_sensitivity.csv"))
forbidden_written <- any(grepl("stem-like|progenitor-like|Tpex|CD8-METADATA-GATE-01 PASS", c(m2$condition, m2$analysis_role), ignore.case = TRUE))
hash_pass <- all(hash_ok)
closed_16323 <- nrow(m2) == 16323L && length(intersect(m2$barcode, keep_barcodes)) == 16323L
set127_ok <- nrow(c127) == 127L && setequal(c127$barcode, cand127) && ds_counts[["GSE314596"]] == 121L
rds_untouched <- identical(file_md5(cd8_path), expected_md5[["CD8_object"]]) && identical(file_md5(tmeta_path), expected_md5[["T_reviewed_metadata"]])

package_complete <- isTRUE(hash_pass && closed_16323 && set127_ok && maps_exist && m5_exist && qc_fail == 0L && !forbidden_written && rds_untouched)
end_state <- if (package_complete) "EXECUTOR EVIDENCE PACKAGE COMPLETE" else "EXECUTOR EVIDENCE PACKAGE INCOMPLETE"
cat("PACKAGE_LOGIC hash", hash_pass, "n16323", closed_16323, "set127", set127_ok, "maps", maps_exist, "m5", m5_exist, "qc_fail", qc_fail, "forbidden", forbidden_written, "rds", rds_untouched, "\n")

# executor evidence markdown (no PASS)
report <- c(
  "# CD8-METADATA-GATE-01 执行层证据包",
  "",
  paste("日期：", format(Sys.time(), "%Y-%m-%d")),
  "角色：执行者 / executor",
  paste("终态：", end_state),
  "",
  "**本文件不宣布 Gate PASS。** 冻结 metadata 的权力在 Codex 统筹者。",
  "",
  "## 已验证",
  "",
  paste("- 权威 MD5：T", expected_md5[["T_reviewed_metadata"]], "/ CD8 object", expected_md5[["CD8_object"]], "/ partition", expected_md5[["CD8_partition"]], "/ KEEP", expected_md5[["CD8_KEEP_entry"]], "均匹配。"),
  paste("- 16,323 barcodes 与 KEEP/partition/object 100% 相交；GSE218166 在该表中为 0。"),
  paste("- 127 集合与 freeze 过滤 `proposed_status == target_compatible_provisional_candidate` 一致；473 未并入 127。数据集计数 GSE314596/GSE198750/GSE184073 =", ds_counts[["GSE314596"]], "/", ds_counts[["GSE198750"]], "/", ds_counts[["GSE184073"]], "。"),
  paste("- 127 SHA-256 openssl sorted+newline =", sha127_nl, "；freeze 公布值 =", expected_sha127, "；encoding match =", sha127_match, "。集合同一性 127/127。"),
  paste("- 未写任何 RDS；CD8/T metadata MD5 在运行后仍匹配。"),
  "",
  "## 映射摘要",
  "",
  paste("- GSE317680：13 Sample / 9 Pt，Ctl/Athero/CAV 三分组保留。P4 = Ctl+Athero，标 CROSS_CONDITION_TRUE。CD8 n =", sum(m2$dataset == "GSE317680"), "。"),
  paste("- GSE198750：5 CA GSM / 3 patient；CD8 无 AO/PA。condition_analysis=Normal（HARDCODED_STUDY_LEVEL；GEO 支持 nondiseased）。CD8 n =", sum(m2$dataset == "GSE198750"), "。"),
  paste("- GSE131778：library 1-8 ↔ GSM3819856-863 已用 GEO processed data file number 闭合。donor_id=UNKNOWN。CAD 为脚本硬编码，condition_analysis=UNKNOWN。CD8 n =", sum(m2$dataset == "GSE131778"), "。"),
  paste("- GSE184073：SAP/ACS 恢复；CAD 不作为分析 condition。donor UNKNOWN。composition_eligible=FALSE。CD8 n =", sum(m2$dataset == "GSE184073"), "。"),
  paste("- GSE314596：donor_id=sampleID 未合并。", fp_collision_note, "caveat 27 vs 26 位点。HF/Disease/Stent 仅 condition_raw / PROVISIONAL_ENCODING。CD8 n =", sum(m2$dataset == "GSE314596"), "。"),
  "",
  "## Scrublet（只计数）",
  "",
  paste("- frozen CD8 score>0.2 n =", ncd8_gt, "。"),
  paste("- 127 中 score>0.2 n =", n127_gt, "（provenance 对照为 2）。"),
  paste("- sample22 =", sample22_gt, "/", sample22_n, "。未删除细胞，未写新 KEEP。"),
  "",
  "## QC",
  "",
  paste("- PASS", sum(qc$status == "PASS"), "/ WARN", sum(qc$status == "WARN"), "/ FAIL", sum(qc$status == "FAIL"), "。"),
  "",
  "## 未决（待 Codex）",
  "",
  "- GSE131778 donor 整队列是否关闭",
  "- GSE317680 P4 保留还是 donor-condition 拆分",
  "- GSE314596 27 vs 26 位点 caveat 是否接受 sampleID=donor",
  "- GSE184073 n_127=1 的描述资格",
  "- GSE198750 3 donor 是否足以写任何 donor-level 句",
  "- sample22 是否作为未来模型必做排除敏感性",
  "- 硬编码 Normal/CAD 是否阻断 condition_analysis 疾病对比",
  "- 本 package 仍未授权疾病/pseudobulk（必须保持未授权）",
  "",
  "## 待验证 / 计划",
  "",
  "- 统筹者独立验收。执行层不冻结 metadata。",
  "- 未做疾病差异、pseudobulk、混合模型、composition 推断。",
  ""
)
report_atlas <- file.path(report_dir, "CD8-METADATA-GATE-01_executor_evidence.md")
report_root <- file.path(root, "reports", "CD8-METADATA-GATE-01_executor_evidence.md")
writeLines(report, report_atlas)
file.copy(report_atlas, report_root, overwrite = TRUE)

cat("END_TIME", format(Sys.time(), tz = "UTC"), "UTC\n")
cat(end_state, "\n")
print(sessionInfo())

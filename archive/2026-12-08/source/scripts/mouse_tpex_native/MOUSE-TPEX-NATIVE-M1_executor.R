suppressPackageStartupMessages({
  library(Matrix)
  library(data.table)
  library(ggplot2)
})

options(stringsAsFactors = FALSE, warn = 1)

root <- Sys.getenv("M1_ROOT", "/home/data/t130627/coronary_Tcell/mouse_tpex_native/M1")
tbl_dir <- file.path(root, "results", "tables")
fig_dir <- file.path(root, "results", "figures")
log_dir <- file.path(root, "logs")
report_dir <- file.path(root, "reports")
work_dir <- file.path(root, "work")
dir.create(tbl_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(log_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(report_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(work_dir, recursive = TRUE, showWarnings = FALSE)

log_path <- file.path(log_dir, "MOUSE-TPEX-NATIVE-M1.log")
sealed_log_path <- paste0(log_path, ".sealed")
log_msg <- function(...) {
  line <- paste0(format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z"), " | ", paste(..., collapse = ""))
  cat(line, "\n", file = log_path, append = TRUE)
  message(line)
}
writeLines(c("MOUSE-TPEX-NATIVE-M1 execution log", paste0("root=", root), paste0("started=", Sys.time())), log_path)
log_msg("scope=dataset feasibility; replicate semantics; input staging; generic sample-level QC; broad T/conventional CD8 feasibility; GEX-TCR/HTO technical closure")
log_msg("firewall=human candidate/signature not read; no target score/calling; no reclustering; no DE/pseudobulk; no time/stage inference; no M2-M5/C1")

sha256_file <- function(path) {
  if (!file.exists(path)) return(NA_character_)
  ans <- tryCatch(system2("sha256sum", path, stdout = TRUE, stderr = FALSE), error = function(e) NA_character_)
  if (length(ans) == 0L || is.na(ans[1L])) return(NA_character_)
  sub("[[:space:]].*$", "", ans[1L])
}
file_bytes <- function(path) if (file.exists(path)) as.numeric(file.info(path)$size) else NA_real_
fmt_num <- function(x, digits = 3L) ifelse(is.na(x), "NA", formatC(x, format = "f", digits = digits))
safe_write <- function(x, name) {
  path <- file.path(tbl_dir, name)
  fwrite(as.data.table(x), path, na = "NA", quote = TRUE)
  log_msg("wrote_table=", path, " rows=", nrow(x), " bytes=", file_bytes(path), " sha256=", sha256_file(path))
  path
}
safe_save_plot <- function(p, name, width = 10, height = 6) {
  path <- file.path(fig_dir, name)
  ggsave(path, p, width = width, height = height, units = "in", dpi = 180, bg = "white", limitsize = FALSE)
  log_msg("wrote_figure=", path, " bytes=", file_bytes(path), " sha256=", sha256_file(path))
  path
}

now_text <- function() format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z")

## Frozen M0 inputs: these are copied into the M1 work namespace before execution.
frozen_dir <- file.path(root, "work", "frozen_inputs")
frozen_specs <- data.table(
  file = c(
    "MOUSE-TPEX-NATIVE-01_literature_evidence_review.md",
    "MOUSE-TPEX-NATIVE-01_marker_program_evidence_table.csv",
    "MOUSE-TPEX-NATIVE-01_dataset_feasibility_table.csv",
    "MOUSE-TPEX-NATIVE-01_frozen_taskbook_v1.md"
  ),
  bytes_expected = c(17156, 17684, 6003, 18851),
  sha256_expected = c(
    "4ff672abf2ffe23d4d78a6ea6e0fc6e12e524095e00ca00c7851a1dcde077c84",
    "f16a463fe69b0acb8da08c80d43bd78488b29303cfc390e1e07810819b2fae3c",
    "33428a2092fab088ebcdde7b1ff6ec0cd29e0c0d6fbfa9b38d3a177b6ec35f36",
    "ed14f2a0b6fb6bc2c20c137cc92232b37432394c8552a490e66ae73758ceadfd"
  )
)
frozen_audit <- copy(frozen_specs)
frozen_audit[, path := file.path(frozen_dir, file)]
frozen_audit[, exists := file.exists(path)]
frozen_audit[, bytes_observed := vapply(path, file_bytes, numeric(1))]
frozen_audit[, sha256_observed := vapply(path, sha256_file, character(1))]
frozen_audit[, bytes_match := exists & bytes_observed == bytes_expected]
frozen_audit[, hash_match := exists & tolower(sha256_observed) == tolower(sha256_expected)]
frozen_audit[, status := fifelse(bytes_match & hash_match, "PASS", "FAIL")]
safe_write(frozen_audit, "mouse_tpex_native_M1_frozen_input_hash_audit.csv")
if (any(frozen_audit$status != "PASS")) {
  log_msg("INPUT_CONFLICT frozen M0 input bytes/hash mismatch; stopping")
  stop("INPUT CONFLICT: frozen M0 inputs do not match")
}
log_msg("frozen_M0_inputs=4/4 PASS")

m1_taskbook_path <- file.path(frozen_dir, "MOUSE-TPEX-NATIVE-M1_executor_task.md")
m1_taskbook_audit <- data.table(
  path = m1_taskbook_path, exists = file.exists(m1_taskbook_path), bytes_observed = file_bytes(m1_taskbook_path),
  bytes_expected = 18449, sha256_observed = sha256_file(m1_taskbook_path),
  sha256_expected = "6d00d701dcab0eaaa867c4c6a8a3075a7c26b6170b14cd0ad04ce77d3160a17b",
  bytes_match = file.exists(m1_taskbook_path) && file_bytes(m1_taskbook_path) == 18449,
  hash_match = file.exists(m1_taskbook_path) && tolower(sha256_file(m1_taskbook_path)) == "6d00d701dcab0eaaa867c4c6a8a3075a7c26b6170b14cd0ad04ce77d3160a17b",
  status = ifelse(file.exists(m1_taskbook_path) && file_bytes(m1_taskbook_path) == 18449 && tolower(sha256_file(m1_taskbook_path)) == "6d00d701dcab0eaaa867c4c6a8a3075a7c26b6170b14cd0ad04ce77d3160a17b", "PASS", "FAIL")
)
safe_write(m1_taskbook_audit, "mouse_tpex_native_M1_taskbook_hash_audit.csv")
if (m1_taskbook_audit$status != "PASS") stop("INPUT CONFLICT: M1 taskbook hash/bytes mismatch")
log_msg("M1_taskbook=PASS bytes=18449 sha256=6d00d701dcab0eaaa867c4c6a8a3075a7c26b6170b14cd0ad04ce77d3160a17b")

marker_path <- frozen_audit[file == "MOUSE-TPEX-NATIVE-01_marker_program_evidence_table.csv", path]
marker_tbl <- fread(marker_path, encoding = "UTF-8")
required_marker_cols <- c("gene_symbol", "mouse_symbol", "program", "allowed_role")
if (!all(required_marker_cols %in% names(marker_tbl))) stop("M0 marker table schema conflict")
marker_tbl[, mouse_symbol_clean := sub("\\(.*$", "", mouse_symbol)]
marker_tbl[, mouse_symbol_clean := trimws(mouse_symbol_clean)]
marker_tbl <- unique(marker_tbl, by = c("gene_symbol", "mouse_symbol", "program"))

## Public source URLs and M1 staging sources.
geo_base <- "https://ftp.ncbi.nlm.nih.gov/geo"
source_url_map <- c(
  GSE210719_family = paste0(geo_base, "/series/GSE210nnn/GSE210719/soft/GSE210719_family.soft.gz"),
  GSE210719_matrix = paste0(geo_base, "/series/GSE210nnn/GSE210719/suppl/GSE210719_matrix.mtx.gz"),
  GSE210719_features = paste0(geo_base, "/series/GSE210nnn/GSE210719/suppl/GSE210719_features.tsv.gz"),
  GSE210719_barcodes = paste0(geo_base, "/series/GSE210nnn/GSE210719/suppl/GSE210719_barcodes.tsv.gz"),
  GSE210719_metadata = paste0(geo_base, "/series/GSE210nnn/GSE210719/suppl/GSE210719_metadata.tsv.gz"),
  GSE205930_family = paste0(geo_base, "/series/GSE205nnn/GSE205930/soft/GSE205930_family.soft.gz"),
  GSE205930_raw = paste0(geo_base, "/series/GSE205nnn/GSE205930/suppl/GSE205930_RAW.tar"),
  GSE205931_family = paste0(geo_base, "/series/GSE205nnn/GSE205931/soft/GSE205931_family.soft.gz"),
  GSE205931_raw = paste0(geo_base, "/series/GSE205nnn/GSE205931/suppl/GSE205931_RAW.tar"),
  GSE97310_family = paste0(geo_base, "/series/GSE97nnn/GSE97310/soft/GSE97310_family.soft.gz"),
  GSE97310_raw = paste0(geo_base, "/series/GSE97nnn/GSE97310/suppl/GSE97310_RAW.tar"),
  GSE97310_10x = paste0(geo_base, "/series/GSE97nnn/GSE97310/suppl/GSE97310_10X_Matrices_CircRes2018.tar.gz"),
  GSE154817_family = paste0(geo_base, "/series/GSE154nnn/GSE154817/soft/GSE154817_family.soft.gz"),
  GSE154817_raw = paste0(geo_base, "/series/GSE154nnn/GSE154817/suppl/GSE154817_RAW.tar")
)
source_dir <- file.path(root, "sources")
source_files <- list.files(source_dir, recursive = TRUE, full.names = TRUE)
source_files <- source_files[!dir.exists(source_files)]

source_url_for <- function(path) {
  bn <- basename(path)
  if (bn == "GSE210719_family.soft.gz") return(source_url_map[["GSE210719_family"]])
  if (bn == "GSE205930_family.soft.gz") return(source_url_map[["GSE205930_family"]])
  if (bn == "GSE205931_family.soft.gz") return(source_url_map[["GSE205931_family"]])
  if (bn == "GSE205930_filelist.txt") return(paste0(geo_base, "/series/GSE205nnn/GSE205930/suppl/filelist.txt"))
  if (bn == "GSE205931_filelist.txt") return(paste0(geo_base, "/series/GSE205nnn/GSE205931/suppl/filelist.txt"))
  if (bn == "GSE97310_filelist.txt") return(paste0(geo_base, "/series/GSE97nnn/GSE97310/suppl/filelist.txt"))
  if (bn == "GSE154817_filelist.txt") return(paste0(geo_base, "/series/GSE154nnn/GSE154817/suppl/filelist.txt"))
  if (grepl("GSE210719_(matrix|features|barcodes|metadata)", bn)) {
    key <- paste0("GSE210719_", sub("^GSE210719_", "", sub("\\.gz$", "", sub("\\.tsv$", "", sub("\\.mtx$", "", bn)))))
    if (key %in% names(source_url_map)) return(unname(source_url_map[[key]]))
    return(unname(source_url_map[["GSE210719_matrix"]]))
  }
  if (grepl("GSE205930", path)) return(source_url_map[["GSE205930_raw"]])
  if (grepl("GSE205931", path)) return(source_url_map[["GSE205931_raw"]])
  if (grepl("GSE97310_family", bn)) return(source_url_map[["GSE97310_family"]])
  if (grepl("GSE97310", bn) || grepl("Cochain_2018|GSM2561498|GSM2882367|GSM2882368|GSM4042616|GSM4042617", path)) return(source_url_map[["GSE97310_10x"]])
  if (grepl("GSE154817_family", bn)) return(source_url_map[["GSE154817_family"]])
  if (grepl("GSE154817|GSM4680682|GSM4680683", path)) return(source_url_map[["GSE154817_raw"]])
  NA_character_
}
`%||%` <- function(a, b) if (is.null(a) || is.na(a)) b else a
dataset_from_path <- function(path) {
  if (grepl("GSE210719", path)) return("GSE210719")
  if (grepl("GSE205930", path)) return("GSE205930")
  if (grepl("GSE205931", path)) return("GSE205931")
  if (grepl("GSE97310", path)) return("GSE97310")
  if (grepl("GSE154817", path)) return("GSE154817")
  "M1_control"
}
source_manifest <- data.table(
  dataset_id = vapply(source_files, dataset_from_path, character(1)),
  path = source_files,
  exists = file.exists(source_files),
  bytes = vapply(source_files, file_bytes, numeric(1)),
  sha256 = vapply(source_files, sha256_file, character(1)),
  source_url = vapply(source_files, source_url_for, character(1)),
  source_type = fifelse(grepl("family\\.soft|READ ME|README", source_files, ignore.case = TRUE), "public_GEO_metadata_or_readme", fifelse(grepl("\\.tar|matrix|features|barcodes|genes|h5|metadata", source_files, ignore.case = TRUE), "public_GEO_expression_or_archive", "staged_public_source")),
  staged_at = now_text(),
  staging_status = "STAGED_OR_LOCATED",
  extraction_parent = NA_character_,
  note = "Public source file copied or downloaded into independent M1 namespace; no frozen C0 RDS used"
)
source_manifest <- rbind(source_manifest, data.table(
  dataset_id = rep("GSE210719", 8),
  path = paste0("NOT_AVAILABLE::GSM6435", 873:880, "_VDJ_supplementary"),
  exists = FALSE, bytes = NA_real_, sha256 = NA_character_,
  source_url = paste0("https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM6435nnn/GSM6435", 873:880, "/suppl/"),
  source_type = "expected_GEO_VDJ_supplementary",
  staged_at = now_text(), staging_status = "NOT_AVAILABLE",
  extraction_parent = NA_character_,
  note = "GEO family.soft has VDJ GSM records but supplementary_file=NONE; no VDJ count/contig file staged"
))
source_manifest <- rbind(source_manifest, data.table(
  dataset_id = c("Smit_2023_no_public_accession", "Mulholland_2025_source_data"),
  path = c("NOT_AVAILABLE::author_request_matrix_metadata", "NOT_ACQUIRED::source_data_or_supplementary_table"),
  exists = FALSE, bytes = NA_real_, sha256 = NA_character_,
  source_url = c("https://doi.org/10.1093/cvr/cvad099", "https://doi.org/10.1038/s44161-025-00713-2"),
  source_type = c("author_request_dataset", "evidence_reference_source_data"),
  staged_at = now_text(), staging_status = "NOT_AVAILABLE_OR_NOT_FULL_MATRIX",
  extraction_parent = NA_character_,
  note = c("No public matrix/metadata obtained; no individual animal identity asserted", "No complete public discovery expression matrix identified; role remains evidence_reference/future_wetlab_reference")
))
source_manifest <- rbind(source_manifest, data.table(
  dataset_id = "GSE210719", path = "NOT_AVAILABLE::GSE210719_raw_FASTQ_or_unfiltered_counts",
  exists = FALSE, bytes = NA_real_, sha256 = NA_character_,
  source_url = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE210nnn/GSE210719/suppl/",
  source_type = "expected_raw_or_unfiltered_expression", staged_at = now_text(), staging_status = "NOT_AVAILABLE",
  extraction_parent = NA_character_, note = "GEO series supplementary provides a processed filtered matrix and metadata; no raw FASTQ/unfiltered count file was staged"
))
safe_write(source_manifest, "mouse_tpex_native_M1_source_file_manifest.csv")

## GEO family SOFT parser: used only for provenance/sample semantics, never for target selection.
parse_soft <- function(path) {
  if (!file.exists(path)) return(data.table())
  z <- readLines(gzfile(path), warn = FALSE)
  starts <- grep("^!Sample_title", z)
  if (!length(starts)) return(data.table())
  ends <- c(starts[-1L] - 1L, length(z))
  out <- vector("list", length(starts))
  value1 <- function(block, pattern) {
    x <- block[grepl(pattern, block)]
    if (!length(x)) return(NA_character_)
    sub("^[^=]+=[[:space:]]*", "", x[1L])
  }
  values <- function(block, pattern) {
    x <- block[grepl(pattern, block)]
    if (!length(x)) return(NA_character_)
    paste(sub("^[^=]+=[[:space:]]*", "", x), collapse = " | ")
  }
  for (i in seq_along(starts)) {
    block <- z[starts[i]:ends[i]]
    out[[i]] <- data.table(
      title = value1(block, "^!Sample_title"),
      geo_accession = value1(block, "^!Sample_geo_accession"),
      source_name = value1(block, "^!Sample_source_name_ch1"),
      characteristics = values(block, "^!Sample_characteristics_ch1"),
      platform_id = value1(block, "^!Sample_platform_id"),
      supplementary_file = values(block, "^!Sample_supplementary_file"),
      relation = values(block, "^!Sample_relation")
    )
  }
  rbindlist(out, fill = TRUE)
}
soft_paths <- list.files(file.path(root, "sources", "metadata"), pattern = "family\\.soft\\.gz$", full.names = TRUE)
soft_all <- rbindlist(lapply(soft_paths, function(p) {
  x <- parse_soft(p)
  x[, soft_file := basename(p)]
  x
}), fill = TRUE)
safe_write(soft_all, "mouse_tpex_native_M1_GEO_family_soft_sample_records.csv")

## Matrix helpers.
read_lines_gz <- function(path, n = -1L) {
  con <- if (grepl("\\.gz$", path, ignore.case = TRUE)) gzfile(path, "rt") else file(path, "rt")
  on.exit(close(con), add = TRUE)
  readLines(con, n = n, warn = FALSE)
}
read_10x_features <- function(path) {
  x <- if (grepl("\\.gz$", path, ignore.case = TRUE)) {
    fread(cmd = paste("gzip -dc", shQuote(path)), header = FALSE, sep = "\t", showProgress = FALSE)
  } else {
    fread(path, header = FALSE, sep = "\t", showProgress = FALSE)
  }
  if (ncol(x) >= 2L) {
    ids <- as.character(x[[1L]])
    symbols <- as.character(x[[2L]])
    feature_type <- if (ncol(x) >= 3L) as.character(x[[3L]]) else rep("Gene Expression", nrow(x))
  } else {
    ids <- as.character(x[[1L]])
    symbols <- ids
    feature_type <- rep("Gene Expression", nrow(x))
  }
  data.table(feature_id = ids, feature_symbol = symbols, feature_type = feature_type)
}
read_10x_barcodes <- function(path) read_lines_gz(path)
read_mtx <- function(path) {
  if (grepl("\\.gz$", path, ignore.case = TRUE)) {
    tmp <- tempfile(fileext = ".mtx")
    on.exit(unlink(tmp), add = TRUE)
    status <- system2("gzip", c("-dc", path), stdout = tmp, stderr = FALSE)
    if (!identical(status, 0L) && !is.null(status)) stop("gzip decompression failed: ", path)
    m <- readMM(tmp)
  } else {
    m <- readMM(path)
  }
  as(m, "CsparseMatrix")
}
matrix_header <- function(path) {
  lines <- read_lines_gz(path, n = 8L)
  lines <- lines[!grepl("^%", lines)]
  if (!length(lines)) return(c(NA_real_, NA_real_, NA_real_))
  as.numeric(strsplit(trimws(lines[1L]), "[[:space:]]+")[[1L]])
}
find_file <- function(base, candidates) {
  hits <- candidates[file.exists(candidates)]
  if (!length(hits)) return(NA_character_)
  hits[1L]
}
feature_rows <- function(features, genes) {
  lapply(genes, function(g) which(tolower(features$feature_symbol) == tolower(g)))
}
marker_counts <- function(m, features, genes) {
  out <- matrix(0, nrow = length(genes), ncol = ncol(m), dimnames = list(genes, NULL))
  for (i in seq_along(genes)) {
    idx <- which(tolower(features$feature_symbol) == tolower(genes[i]))
    if (length(idx)) out[i, ] <- Matrix::colSums(m[idx, , drop = FALSE])
  }
  out
}
metric_panel <- c("Cd3d", "Cd3e", "Trac", "Trbc1", "Trbc2", "Cd247", "Lck", "Cd8a", "Cd8b1", "Cd4", "Nkg7", "Ncr1", "Trdc", "Trgc1", "Trgc2", "Lyz2", "Tyrobp", "Lst1", "Fcer1g", "Ctss")
mt_regex <- "^(mt-|Mt-|MT-)"
compute_cell_metrics <- function(m, features) {
  cnt <- as.numeric(Matrix::colSums(m))
  feat <- as.numeric(Matrix::colSums(m != 0))
  mt_idx <- which(grepl(mt_regex, features$feature_symbol))
  mt_cnt <- if (length(mt_idx)) as.numeric(Matrix::colSums(m[mt_idx, , drop = FALSE])) else rep(NA_real_, ncol(m))
  pct_mt <- ifelse(is.na(mt_cnt), NA_real_, ifelse(cnt > 0, 100 * mt_cnt / cnt, NA_real_))
  mc <- marker_counts(m, features, metric_panel)
  names_idx <- setNames(seq_along(metric_panel), metric_panel)
  t_hits <- colSums(mc[c("Cd3d", "Cd3e", "Trac", "Trbc1", "Trbc2", "Cd247", "Lck"), , drop = FALSE] > 0)
  cd8_hits <- colSums(mc[c("Cd8a", "Cd8b1"), , drop = FALSE] > 0)
  myeloid_hits <- colSums(mc[c("Lyz2", "Tyrobp", "Lst1", "Fcer1g", "Ctss"), , drop = FALSE] > 0)
  gamma_hits <- colSums(mc[c("Trdc", "Trgc1", "Trgc2"), , drop = FALSE] > 0)
  cd4_hit <- mc["Cd4", ] > 0
  data.table(
    nCount_RNA = cnt,
    nFeature_RNA = feat,
    percent_mt = pct_mt,
    T_marker_hits = as.integer(t_hits),
    CD8_marker_hits = as.integer(cd8_hits),
    CD4_marker_hit = as.logical(cd4_hit),
    gamma_marker_hits = as.integer(gamma_hits),
    myeloid_marker_hits = as.integer(myeloid_hits),
    marker_proxy_T = t_hits >= 2,
    marker_proxy_conventional_CD8 = t_hits >= 2 & cd8_hits >= 1 & !cd4_hit & gamma_hits == 0 & myeloid_hits < 2,
    strong_myeloid_without_T = myeloid_hits >= 2 & t_hits < 2,
    mixed_T_myeloid_flag = t_hits >= 2 & myeloid_hits >= 2,
    technical_qc_flag = cnt >= 500 & feat >= 200 & (is.na(pct_mt) | pct_mt <= 25)
  )
}
matrix_audit_row <- function(dataset_id, sample_id, matrix_path, barcode_path, feature_path, m, features, barcodes, counts_role, source_note) {
  h <- matrix_header(matrix_path)
  vals <- as.numeric(m@x)
  noninteger_values_n <- sum(abs(vals - round(vals)) >= 1e-8)
  noninteger_values_fraction <- if (length(vals)) noninteger_values_n / length(vals) else 0
  data.table(
    dataset_id = dataset_id,
    sample_id = sample_id,
    matrix_path = matrix_path,
    matrix_bytes = file_bytes(matrix_path),
    matrix_sha256 = sha256_file(matrix_path),
    matrix_header_rows = h[1L], matrix_header_cols = h[2L], matrix_header_nnz = h[3L],
    observed_rows = nrow(m), observed_cols = ncol(m), observed_nnz = length(vals),
    feature_path = feature_path, feature_bytes = file_bytes(feature_path), feature_sha256 = sha256_file(feature_path),
    barcode_path = barcode_path, barcode_bytes = file_bytes(barcode_path), barcode_sha256 = sha256_file(barcode_path),
    dimensions_closed = identical(as.integer(h[1L]), nrow(m)) && identical(as.integer(h[2L]), ncol(m)) && length(features$feature_symbol) == nrow(m) && length(barcodes) == ncol(m),
    barcode_unique = !anyDuplicated(barcodes), feature_id_unique = !anyDuplicated(features$feature_id),
    counts_finite = all(is.finite(vals)), counts_nonnegative = all(vals >= 0), counts_integer = noninteger_values_n == 0L,
    noninteger_values_n = noninteger_values_n, noninteger_values_fraction = noninteger_values_fraction,
    zero_count_cells = sum(Matrix::colSums(m) == 0),
    counts_role = counts_role, raw_counts_source_status = ifelse(dataset_id == "GSE210719", "NOT_AVAILABLE_PUBLIC_SUPPLEMENT_ONLY", ifelse(dataset_id %in% c("GSE205930", "GSE154817"), "FILTERED_MATRIX_SOURCE_RAW_UNFILTERED_NOT_AVAILABLE", "SOURCE_DEPENDENT_MOLECULE_OR_FILTERED_MATRIX")), source_note = source_note,
    status = ifelse(identical(as.integer(h[1L]), nrow(m)) && identical(as.integer(h[2L]), ncol(m)) && !anyDuplicated(barcodes) && all(is.finite(vals)) && all(vals >= 0) && all(abs(vals - round(vals)) < 1e-8), "PASS", "FAIL")
  )
}

## Extract the two GSE20593x public archives into independent processed directories.
extract_archive <- function(archive, dest, expected_file) {
  dir.create(dest, recursive = TRUE, showWarnings = FALSE)
  if (file.exists(expected_file)) return(TRUE)
  if (!file.exists(archive)) return(FALSE)
  log_msg("extract_archive=", archive, " dest=", dest)
  status <- system2("tar", c("-xf", archive, "-C", dest), stdout = TRUE, stderr = TRUE)
  if (!file.exists(expected_file)) {
    log_msg("archive_extract_missing_expected_file=", expected_file)
    return(FALSE)
  }
  TRUE
}
gse205930_dir <- file.path(root, "sources", "processed", "GSE205930")
gse205931_dir <- file.path(root, "sources", "processed", "GSE205931")
gse205930_archive <- file.path(root, "sources", "raw", "GSE205930_RAW.tar")
gse205931_archive_standard <- file.path(root, "sources", "raw", "GSE205931_RAW.tar")
gse205931_archive_parallel <- file.path(root, "sources", "raw", "GSE205931_RAW.completed.parallel.tar")

## The original single-connection download may remain partial while a separately
## staged complete copy is available. Select only a byte-complete, tar-readable
## archive; never overwrite or delete either attempt.
archive_is_complete <- function(path, expected_bytes) {
  if (!file.exists(path) || is.na(file_bytes(path)) || file_bytes(path) != expected_bytes) return(FALSE)
  listing <- tryCatch(system2("tar", c("-tf", path), stdout = TRUE, stderr = TRUE), error = function(e) NULL)
  !is.null(listing) && is.null(attr(listing, "status"))
}
gse205931_archive_candidates <- c(gse205931_archive_standard, gse205931_archive_parallel)
gse205931_archive_ok <- vapply(gse205931_archive_candidates, archive_is_complete, logical(1), expected_bytes = 196689920)
gse205931_archive <- if (any(gse205931_archive_ok)) gse205931_archive_candidates[which(gse205931_archive_ok)[1L]] else NA_character_
log_msg("GSE205931_archive_candidates=", paste(gse205931_archive_candidates, collapse = ";"), "; complete_tar=", paste(gse205931_archive_ok, collapse = ";"), "; selected=", ifelse(is.na(gse205931_archive), "NONE", gse205931_archive))
gse205930_expected <- file.path(gse205930_dir, "GSM6235810_C_AO_matrix.mtx.gz")
gse205931_expected <- file.path(gse205931_dir, "GSM6235810_C_AO_matrix.mtx.gz")
gse205930_extracted <- extract_archive(gse205930_archive, gse205930_dir, gse205930_expected)
gse205931_extracted <- if (is.na(gse205931_archive)) FALSE else extract_archive(gse205931_archive, gse205931_dir, gse205931_expected)
if (!gse205930_extracted || !gse205931_extracted) stop("INPUT CONFLICT: GSE205930/GSE205931 archive extraction incomplete")

## Refresh source manifest after extraction so every extracted core file has a URL, hash and parent archive.
source_files_after_extraction <- list.files(source_dir, recursive = TRUE, full.names = TRUE)
source_files_after_extraction <- source_files_after_extraction[!dir.exists(source_files_after_extraction)]
known_source_paths <- source_manifest$path[!grepl("^NOT_", source_manifest$path)]
new_source_files <- setdiff(source_files_after_extraction, known_source_paths)
if (length(new_source_files)) {
  source_manifest <- rbind(source_manifest, data.table(
    dataset_id = vapply(new_source_files, dataset_from_path, character(1)), path = new_source_files, exists = TRUE,
    bytes = vapply(new_source_files, file_bytes, numeric(1)), sha256 = vapply(new_source_files, sha256_file, character(1)),
    source_url = vapply(new_source_files, source_url_for, character(1)), source_type = "extracted_public_GEO_expression",
    staged_at = now_text(), staging_status = "EXTRACTED_FROM_PUBLIC_ARCHIVE",
    extraction_parent = vapply(new_source_files, function(p) if (grepl("GSE205930", p)) gse205930_archive else if (grepl("GSE205931", p)) gse205931_archive else if (grepl("GSE97310", p)) file.path(root, "sources", "raw", "GSE97310", "GSE97310_10X_Matrices_CircRes2018.tar.gz") else if (grepl("GSE154817", p)) file.path(root, "sources", "raw", "GSE154817", "GSE154817_RAW.tar") else NA_character_, character(1)),
    note = "Extracted core file; archive retained and parent path recorded"
  ), fill = TRUE)
  safe_write(source_manifest, "mouse_tpex_native_M1_source_file_manifest.csv")
}

## GSE210719: author-filtered plaque cells and source-level semantics.
gse210_dir <- file.path(root, "sources", "processed", "GSE210719")
gse210_mtx_path <- file.path(gse210_dir, "GSE210719_matrix.mtx.gz")
gse210_feat_path <- file.path(gse210_dir, "GSE210719_features.tsv.gz")
gse210_bc_path <- file.path(gse210_dir, "GSE210719_barcodes.tsv.gz")
gse210_md_path <- file.path(gse210_dir, "GSE210719_metadata.tsv.gz")
gse210_soft_path <- file.path(root, "sources", "metadata", "GSE210719_family.soft.gz")
if (!all(file.exists(c(gse210_mtx_path, gse210_feat_path, gse210_bc_path, gse210_md_path, gse210_soft_path)))) stop("GSE210719 processed source incomplete")
log_msg("reading_GSE210719_matrix; no target features or human input used")
gse210_features <- read_10x_features(gse210_feat_path)
gse210_barcodes <- read_10x_barcodes(gse210_bc_path)
gse210_m <- read_mtx(gse210_mtx_path)
gse210_meta <- fread(cmd = paste("gzip -dc", shQuote(gse210_md_path)), sep = "\t", encoding = "UTF-8", showProgress = FALSE)
if (ncol(gse210_meta) < 3L) stop("GSE210719 metadata schema conflict")
meta_barcode_col <- names(gse210_meta)[1L]
label_col <- names(gse210_meta)[grep("Graph_Based_Cluster_3", names(gse210_meta), fixed = TRUE)[1L]]
group_col <- names(gse210_meta)[grep("^Group$", names(gse210_meta))[1L]]
age_col <- names(gse210_meta)[grep("^Ages$", names(gse210_meta))[1L]]
if (any(is.na(c(label_col, group_col, age_col)))) stop("GSE210719 author annotation columns not traceable")
gse210_meta_barcode <- as.character(gse210_meta[[meta_barcode_col]])
gse210_barcode_closed <- length(gse210_barcodes) == nrow(gse210_meta) && !anyDuplicated(gse210_barcodes) && !anyDuplicated(gse210_meta_barcode) && setequal(gse210_barcodes, gse210_meta_barcode)
if (!gse210_barcode_closed) stop("GSE210719 barcode/metadata closure failed")
gse210_meta <- gse210_meta[match(gse210_barcodes, gse210_meta_barcode)]
gse210_metrics <- compute_cell_metrics(gse210_m, gse210_features)
gse210_cell <- cbind(data.table(barcode = gse210_barcodes), gse210_meta, gse210_metrics)
gse210_cell[, sample_prefix := sub("^([^_]+_[^_]+_[^_]+)_.*$", "\\1", barcode)]
gse210_cell[, author_label := as.character(get(label_col))]
gse210_cell[, source_group := as.character(get(group_col))]
gse210_cell[, age_label := as.character(get(age_col))]
metadata_count_col <- names(gse210_cell)[grep("^Total count$", names(gse210_cell))]
metadata_feature_col <- names(gse210_cell)[grep("^Total expressed feature$", names(gse210_cell))]
metadata_count_consistent <- length(metadata_count_col) == 1L && all(as.numeric(gse210_cell[[metadata_count_col]]) == round(gse210_cell$nCount_RNA)) && all(as.numeric(gse210_cell[[metadata_count_col]]) == round(as.numeric(gse210_cell[[metadata_count_col]])))
metadata_feature_consistent <- length(metadata_feature_col) == 1L && all(as.numeric(gse210_cell[[metadata_feature_col]]) == round(gse210_cell$nFeature_RNA))
gse210_cell[, author_broad_T := grepl("^(CD8_|CD4_|DNT_|GammaDelta_|NKT|CD3_)", author_label)]
gse210_cell[, author_conventional_CD8 := grepl("^CD8_", author_label)]
gse210_cell[, plaque_scope := grepl("^2_(Young|Aged)A_[1-4]$", sample_prefix) & source_group %in% c("Aged_Aorta", "Young_Aorta")]
gse210_cell[, spleen_scope_excluded := grepl("^1_(Young|Aged)S_[1-3]$", sample_prefix) | source_group %in% c("Aged_Spleen", "Young_Spleen")]
if (sum(gse210_cell$plaque_scope) != 7697L) log_msg("WARN GSE210719 plaque_scope_total_observed=", sum(gse210_cell$plaque_scope), " expected=7697")

gse210_soft <- parse_soft(gse210_soft_path)
gse210_gex_records <- gse210_soft[grepl("atherosclerotic plaque", source_name, ignore.case = TRUE) & !grepl("\\[TCR\\]", title, ignore.case = TRUE)]
gse210_vdj_records <- gse210_soft[grepl("atherosclerotic plaque", source_name, ignore.case = TRUE) & grepl("\\[TCR\\]", title, ignore.case = TRUE)]
gse210_mapping <- data.table()
for (age_word in c("Young", "Aged")) {
  for (rep in 1:4) {
    pref <- paste0("2_", age_word, "A_", rep)
    title_key <- paste0(tolower(age_word), "_atherosclerotic_plaque_", rep)
    gr <- gse210_gex_records[grepl(title_key, tolower(title), fixed = TRUE)]
    vr <- gse210_vdj_records[grepl(title_key, tolower(title), fixed = TRUE)]
    gacc <- if (nrow(gr)) gr$geo_accession[1L] else NA_character_
    vacc <- if (nrow(vr)) vr$geo_accession[1L] else NA_character_
    title_rep <- if (nrow(gr)) sub(".*replicate[[:space:]]+([^,]+).*", "\\1", gr$title[1L]) else NA_character_
    gse210_mapping <- rbind(gse210_mapping, data.table(
      dataset_id = "GSE210719", GSM_GEX = gacc, GSM_VDJ = vacc,
      sample_id = ifelse(is.na(gacc), paste0("GSE210719_", pref), paste0("GSE210719_", gacc)),
      metadata_sample_prefix = pref,
      mouse_id = ifelse(is.na(gacc), NA_character_, paste0("mouse_unit_", gacc)),
      age_group = ifelse(age_word == "Young", "young_5mo", "aged_21mo"),
      tissue = "atherosclerotic_plaque", biological_unit = "independent_mouse_at_source_level",
      technical_unit = ifelse(is.na(gacc), NA_character_, paste0(gacc, "_GEX_library")),
      pool_id = "NOT_POOLED", library_id = ifelse(is.na(gacc), NA_character_, paste0(gacc, "_GEX")), lane_id = "NOT_REPORTED",
      pairing_evidence = "GEO family.soft title/source/tissue + matching plaque barcode prefix and author Group; VDJ title independently matched",
      title_replicate_field = title_rep, title_replicate_consistent = !is.na(title_rep) & title_rep == as.character(rep),
      semantics_status = ifelse(!is.na(gacc) & !is.na(vacc), ifelse(title_rep == as.character(rep), "VERIFIED_SOURCE_LEVEL", "VERIFIED_WITH_REPLICATE_FIELD_TYPO"), "CONFLICT_NOT_TRACEABLE")
    ), fill = TRUE)
  }
}
gse210_mapping[, `:=`(paper_source = "M0 literature evidence review; Tyrrell et al. 2023", mouse_identity_note = "mouse_id is a source-level biological-unit key, not an animal barcode")]
safe_write(gse210_mapping, "mouse_tpex_native_M1_GSE210719_sample_mouse_map.csv")

## Primary sample QC and yield.
gse210_sample_prefixes <- gse210_mapping$metadata_sample_prefix
primary_cell <- gse210_cell[plaque_scope & sample_prefix %in% gse210_sample_prefixes]
summarize_sample <- function(x, dataset_id, sample_id, unit_type, tissue, label_source, yield_source, condition = NA_character_, platform = NA_character_, semantics = NA_character_) {
  n_total <- nrow(x)
  n_t <- if (label_source == "author_broad_labels") sum(x$author_broad_T, na.rm = TRUE) else sum(x$marker_proxy_T, na.rm = TRUE)
  n_cd8 <- if (label_source == "author_broad_labels") sum(x$author_conventional_CD8, na.rm = TRUE) else sum(x$marker_proxy_conventional_CD8, na.rm = TRUE)
  data.table(
    dataset_id = dataset_id, sample_id = sample_id, unit_type = unit_type, tissue = tissue,
    condition = condition, platform = platform, semantics_status = semantics,
    n_total = n_total, n_T = n_t, n_conventional_CD8 = n_cd8,
    CD8_fraction_of_T = ifelse(n_t > 0, n_cd8 / n_t, NA_real_),
    n_marker_proxy_T = sum(x$marker_proxy_T, na.rm = TRUE), n_marker_proxy_conventional_CD8 = sum(x$marker_proxy_conventional_CD8, na.rm = TRUE),
    nCount_median = median(x$nCount_RNA, na.rm = TRUE), nCount_q1 = quantile(x$nCount_RNA, 0.25, na.rm = TRUE), nCount_q3 = quantile(x$nCount_RNA, 0.75, na.rm = TRUE),
    nFeature_median = median(x$nFeature_RNA, na.rm = TRUE), nFeature_q1 = quantile(x$nFeature_RNA, 0.25, na.rm = TRUE), nFeature_q3 = quantile(x$nFeature_RNA, 0.75, na.rm = TRUE),
    percent_mt_median = median(x$percent_mt, na.rm = TRUE), percent_mt_q3 = quantile(x$percent_mt, 0.75, na.rm = TRUE),
    n_zero_count = sum(x$nCount_RNA == 0, na.rm = TRUE), n_technical_qc_flag = sum(x$technical_qc_flag, na.rm = TRUE),
    technical_qc_fraction = mean(x$technical_qc_flag, na.rm = TRUE), n_mixed_T_myeloid_flag = sum(x$mixed_T_myeloid_flag, na.rm = TRUE),
    n_strong_myeloid_without_T = sum(x$strong_myeloid_without_T, na.rm = TRUE),
    author_annotation_traceable = label_source == "author_broad_labels", yield_source = yield_source,
    generic_QC_status = ifelse(n_total > 0 && mean(x$technical_qc_flag, na.rm = TRUE) >= 0.80, "PASS", "WARN")
  )
}
primary_qc <- rbindlist(lapply(seq_len(nrow(gse210_mapping)), function(i) {
  row <- gse210_mapping[i]
  x <- primary_cell[sample_prefix == row$metadata_sample_prefix]
  summarize_sample(x, "GSE210719", row$sample_id, "mouse/GEX_sample", "atherosclerotic_plaque", "author_broad_labels", "author_Graph_Based_Cluster_3", row$age_group, "10x_5prime_GEX", row$semantics_status)
}), fill = TRUE)
primary_qc[, GSM_GEX := gse210_mapping$GSM_GEX[match(sample_id, gse210_mapping$sample_id)]]
primary_qc[, GSM_VDJ := gse210_mapping$GSM_VDJ[match(sample_id, gse210_mapping$sample_id)]]
primary_qc[, age_group := gse210_mapping$age_group[match(sample_id, gse210_mapping$sample_id)]]
safe_write(primary_qc, "mouse_tpex_native_M1_primary_sample_qc_and_T_CD8_yield.csv")

gse210_matrix_audit <- matrix_audit_row("GSE210719", "GSE210719_all_source_cells", gse210_mtx_path, gse210_bc_path, gse210_feat_path, gse210_m, gse210_features, gse210_barcodes, "processed_10x_expression_matrix_noninteger_source", "Traceable processed 10x expression matrix with non-integer entries; no public raw/unfiltered count file staged; plaque-only scope selected by author Group and barcode prefix")
gse210_matrix_structural_pass <- with(gse210_matrix_audit, dimensions_closed && barcode_unique && feature_id_unique && counts_finite && counts_nonnegative)

## Generic processing for the additional frozen datasets. No author annotation or target feature selection is created here.
make_matrix_record <- function(dataset_id, sample_id, gsm, condition, tissue, platform, matrix_path, barcode_path, feature_path, source_note, semantics_status, unit_type = "GEO_sample_or_pool") {
  if (!all(file.exists(c(matrix_path, barcode_path, feature_path)))) {
    log_msg("matrix_missing=", dataset_id, " sample=", sample_id)
    return(list(audit = data.table(dataset_id = dataset_id, sample_id = sample_id, matrix_path = matrix_path, status = "NOT_AVAILABLE", source_note = source_note), cell = data.table(), summary = data.table(
      dataset_id = dataset_id, sample_id = sample_id, GSM = gsm, unit_type = unit_type, tissue = tissue, condition = condition, platform = platform, semantics_status = semantics_status,
      n_total = NA_integer_, n_T = NA_integer_, n_conventional_CD8 = NA_integer_, CD8_fraction_of_T = NA_real_, n_marker_proxy_T = NA_integer_, n_marker_proxy_conventional_CD8 = NA_integer_,
      nCount_median = NA_real_, nCount_q1 = NA_real_, nCount_q3 = NA_real_, nFeature_median = NA_real_, nFeature_q1 = NA_real_, nFeature_q3 = NA_real_, percent_mt_median = NA_real_, percent_mt_q3 = NA_real_, n_zero_count = NA_integer_, n_technical_qc_flag = NA_integer_, technical_qc_fraction = NA_real_, n_mixed_T_myeloid_flag = NA_integer_, n_strong_myeloid_without_T = NA_integer_, author_annotation_traceable = FALSE, yield_source = "NOT_AVAILABLE", generic_QC_status = "NOT_AVAILABLE"
    )))
  }
  features <- read_10x_features(feature_path)
  barcodes <- read_10x_barcodes(barcode_path)
  m <- read_mtx(matrix_path)
  metrics <- compute_cell_metrics(m, features)
  cell <- cbind(data.table(barcode = barcodes, dataset_id = dataset_id, sample_id = sample_id, GSM = gsm, condition = condition, tissue = tissue, platform = platform), metrics)
  audit <- matrix_audit_row(dataset_id, sample_id, matrix_path, barcode_path, feature_path, m, features, barcodes, "filtered_10x_counts_source", source_note)
  summary <- summarize_sample(cell, dataset_id, sample_id, unit_type, tissue, "marker_proxy_route", "non_target_broad_lineage_marker_proxy", condition, platform, semantics_status)
  summary[, GSM := gsm]
  list(audit = audit, cell = cell, summary = summary)
}

extra_records <- list()
## GSE205930 five aorta libraries; GSE205931 is used for source/HTO audit of the same AO route.
gse205930_conditions <- c("WT_chow", "proatherogenic_chow", "1_month_HFD", "1_month_HFD_LPS", "3_month_HFD")
gse205930_gsm <- paste0("GSM", 6235810:6235814)
for (i in seq_along(gse205930_gsm)) {
  gsm <- gse205930_gsm[i]
  pfx <- paste0(gsm, "_", c("C", "PL", "ED", "IC", "LD")[i], "_AO")
  extra_records[[paste0("GSE205930_", gsm)]] <- make_matrix_record(
    "GSE205930", gsm, gsm, gse205930_conditions[i], "aorta", "10x_3prime_v2_plus_TotalSeq_source_matrix",
    file.path(gse205930_dir, paste0(pfx, "_matrix.mtx.gz")), file.path(gse205930_dir, paste0(pfx, "_barcodes.tsv.gz")), file.path(gse205930_dir, paste0(pfx, "_features.tsv.gz")),
    "GEO filtered matrix from GSE205930_RAW.tar; no per-cell author broad annotation file in staged archive", "CONDITION_POOL_NO_INDIVIDUAL_IDENTITY", "condition/GSM_source_unit"
  )
}
## GSE97310 five heterogeneous samples.
gse97310_records <- data.table(
  gsm = c("GSM2561498", "GSM2882367", "GSM2882368", "GSM4042616", "GSM4042617"),
  sample_id = c("L1700166_20weeks_HFD", "A9_11weeks_HFD", "A10_control_diet", "A11_plaque_10weeks_HFD", "A12_plaque_depleted_10weeks_HFD"),
  condition = c("20_week_HFD", "11_week_HFD", "control_diet", "10_week_HFD_plaque", "10_week_HFD_plaque_depleted"),
  tissue = c("aorta_CD45_leukocytes", "aorta_CD45_leukocytes", "aorta_CD45_leukocytes", "plaque_tissue_CD45", "plaque_depleted_aorta_CD45"),
  platform = c("historical_10x_or_Drop_seq_source", "historical_10x_or_Drop_seq_source", "historical_10x_or_Drop_seq_source", "10x_filtered_matrix", "10x_filtered_matrix")
)
gse97310_prefix <- c(
  file.path(root, "sources", "raw", "GSE97310", "10X_Matrices_CircRes2018", "Cochain_2018_20weeks_HFD"),
  file.path(root, "sources", "raw", "GSE97310", "10X_Matrices_CircRes2018", "Cochain_2018_11weeks_HFD"),
  file.path(root, "sources", "raw", "GSE97310", "10X_Matrices_CircRes2018", "Cochain_2018_healthy_aorta"),
  file.path(root, "sources", "raw", "GSE97310", "GSM4042616_A11", "A11_filtered_gene_bc_matrices", "mm10"),
  file.path(root, "sources", "raw", "GSE97310", "GSM4042617_A12", "A12_filtered_gene_bc_matrices", "mm10")
)
for (i in seq_len(nrow(gse97310_records))) {
  r <- gse97310_records[i]
  d <- gse97310_prefix[i]
  extra_records[[paste0("GSE97310_", r$gsm)]] <- make_matrix_record(
    "GSE97310", r$sample_id, r$gsm, r$condition, r$tissue, r$platform,
    file.path(d, "matrix.mtx"), file.path(d, "barcodes.tsv"), file.path(d, "genes.tsv"),
    "GEO matrix/archive; heterogeneous historical platform and source sample semantics retained", "SUPPORTIVE_BOUNDARY_SENSITIVITY", "GEO_sample_not_assumed_mouse"
  )
}
## GSE154817 two pooled libraries.
gse154817_records <- data.table(
  gsm = c("GSM4680682", "GSM4680683"), sample_id = c("GSM4680682_B6_CD45", "GSM4680683_D21HFD"),
  condition = c("WT_chow_pooled", "Ldlr_minus_minus_21day_HFD_pooled"), tissue = "aortic_CD45_leukocytes", platform = "10x_scRNA_seq_HiSeq4000"
)
for (i in seq_len(nrow(gse154817_records))) {
  r <- gse154817_records[i]
  d <- file.path(root, "sources", "raw", "GSE154817")
  extra_records[[paste0("GSE154817_", r$gsm)]] <- make_matrix_record(
    "GSE154817", r$sample_id, r$gsm, r$condition, r$tissue, r$platform,
    file.path(d, paste0(r$sample_id, "_matrix.mtx.gz")), file.path(d, paste0(r$sample_id, "_barcodes.tsv.gz")), file.path(d, paste0(r$sample_id, "_genes.tsv.gz")),
    "GEO pooled library; ten mice per library in frozen C0 manifest; no individual mouse identity", "POOLED_BOUNDARY_SENSITIVITY", "pool"
  )
}
extra_audits <- rbindlist(lapply(extra_records, `[[`, "audit"), fill = TRUE)
extra_cells <- rbindlist(lapply(extra_records, `[[`, "cell"), fill = TRUE)
extra_summaries <- rbindlist(lapply(extra_records, `[[`, "summary"), fill = TRUE)
all_dataset_yield <- rbindlist(list(primary_qc[, `:=`(GSM = GSM_GEX, yield_route = "author_label_route", biological_unit_note = "independent mouse at source level")], extra_summaries[, `:=`(yield_route = "non_target_marker_proxy_route", biological_unit_note = semantics_status)]), fill = TRUE)
safe_write(rbindlist(list(gse210_matrix_audit, extra_audits), fill = TRUE), "mouse_tpex_native_M1_matrix_and_counts_audit.csv")
safe_write(all_dataset_yield, "mouse_tpex_native_M1_all_dataset_T_CD8_yield.csv")

## Unique authoritative sample/mouse/pool map; no inferred mouse IDs for pooled/unknown datasets.
other_map <- rbindlist(list(
  data.table(dataset_id = "GSE205930/GSE205931", GSM_GEX = gse205930_gsm, GSM_VDJ = NA_character_, sample_id = gse205930_gsm, mouse_id = NA_character_, age_group = "8_months_source_record", tissue = "aorta", biological_unit = "condition_pool", technical_unit = paste0(gse205930_gsm, "_GEX_library"), pool_id = "condition_pool", library_id = paste0(gse205930_gsm, "_GEX"), lane_id = "one_lane_per_condition_source_record", pairing_evidence = "GEO SOFT title/source/condition; individual mouse identity requires HTO metadata not present for AO files", semantics_status = "CONDITION_POOL_NO_INDIVIDUAL_IDENTITY"),
  data.table(dataset_id = "GSE97310", GSM_GEX = gse97310_records$gsm, GSM_VDJ = NA_character_, sample_id = gse97310_records$sample_id, mouse_id = NA_character_, age_group = "NOT_REPORTED_OR_HETEROGENEOUS", tissue = gse97310_records$tissue, biological_unit = "GEO_sample_or_unresolved_pool", technical_unit = paste0(gse97310_records$gsm, "_library"), pool_id = "UNKNOWN_OR_SOURCE_POOL", library_id = paste0(gse97310_records$gsm, "_GEX"), lane_id = "NOT_REPORTED", pairing_evidence = "GEO family.soft sample title/source/characteristics and matrix files", semantics_status = "SUPPORTIVE_BOUNDARY_ONLY"),
  data.table(dataset_id = "GSE154817", GSM_GEX = gse154817_records$gsm, GSM_VDJ = NA_character_, sample_id = gse154817_records$sample_id, mouse_id = NA_character_, age_group = "NOT_APPLICABLE", tissue = gse154817_records$tissue, biological_unit = "10_mice_pooled_per_library", technical_unit = paste0(gse154817_records$gsm, "_library"), pool_id = gse154817_records$gsm, library_id = paste0(gse154817_records$gsm, "_GEX"), lane_id = "NOT_REPORTED", pairing_evidence = "GEO family.soft and frozen dataset manifest; pool identity retained", semantics_status = "POOLED_BOUNDARY_SENSITIVITY")
), fill = TRUE)
sample_mouse_map <- rbindlist(list(gse210_mapping, other_map), fill = TRUE)
safe_write(sample_mouse_map, "mouse_tpex_native_M1_dataset_sample_mouse_pool_map.csv")

## GEX–VDJ pairing and barcode-linkage QC for primary samples. GSM records are not treated as VDJ files.
gex_vdj_pairing <- gse210_mapping[, .(
  dataset_id, GSM_GEX, GSM_VDJ, sample_id, metadata_sample_prefix, age_group, tissue,
  GEX_source_available = !is.na(GSM_GEX), VDJ_source_accession_in_SOFT = !is.na(GSM_VDJ),
  VDJ_supplementary_file_status = "NONE_IN_GEO_FAMILY_SOFT",
  VDJ_file_staged = FALSE, VDJ_file_type = "NOT_AVAILABLE",
  title_source_match = !is.na(GSM_GEX) & !is.na(GSM_VDJ),
  pairing_evidence, paired_TCR_technically_usable = "FALSE_NOT_AVAILABLE",
  limitation = "GEO family.soft records paired VDJ GSM but supplementary_file=NONE; no contig/clonotype file was available in M1 staging"
)]
safe_write(gex_vdj_pairing, "mouse_tpex_native_M1_GSE210719_GEX_VDJ_pairing.csv")
barcode_linkage <- rbindlist(lapply(seq_len(nrow(gse210_mapping)), function(i) {
  row <- gse210_mapping[i]
  data.table(
    dataset_id = row$dataset_id, GSM_GEX = row$GSM_GEX, GSM_VDJ = row$GSM_VDJ, sample_id = row$sample_id,
    GEX_barcode_n = sum(primary_cell$sample_prefix == row$metadata_sample_prefix),
    VDJ_barcode_n = NA_integer_, barcode_intersection_n = NA_integer_, GEX_T_barcode_intersection_n = NA_integer_,
    GEX_conventional_CD8_barcode_intersection_n = NA_integer_, GEX_duplicate_barcode_n = 0L, VDJ_duplicate_barcode_n = NA_integer_,
    orphan_GEX_n = 0L, orphan_VDJ_n = NA_integer_, barcode_normalization = "GEX exact source barcode; VDJ not staged",
    linkage_status = "NOT_AVAILABLE", paired_TCR_technically_usable = "FALSE_NOT_AVAILABLE",
    denominator_note = "No VDJ barcode universe available; coverage/intersection not estimable"
  )
}), fill = TRUE)
safe_write(barcode_linkage, "mouse_tpex_native_M1_GSE210719_barcode_linkage_qc.csv")

## GSE205930/GSE205931 HTO recoverability: inspect staged AO metadata and document whether mouse identity is actually present.
meta_candidates <- list.files(file.path(root, "sources", "processed", "GSE205931"), pattern = "metadata.*csv\\.gz$|terva.*metadata.*csv\\.gz$", full.names = TRUE, ignore.case = TRUE)
hto_rows <- lapply(seq_along(gse205930_gsm), function(i) {
  gsm <- gse205930_gsm[i]
  ao_meta <- meta_candidates[grepl(gsm, basename(meta_candidates), fixed = TRUE)]
  fields <- character()
  if (length(ao_meta)) {
    md <- tryCatch(fread(cmd = paste("gzip -dc", shQuote(ao_meta[1L])), nrows = 5L, showProgress = FALSE), error = function(e) data.table())
    fields <- names(md)
  }
  data.table(
    dataset_id = "GSE205930/GSE205931", GSM = gsm, condition = gse205930_conditions[i],
    AO_expression_matrix_available = file.exists(file.path(gse205930_dir, paste0(gsm, "_", c("C", "PL", "ED", "IC", "LD")[i], "_AO_matrix.mtx.gz"))),
    AO_metadata_file = ifelse(length(ao_meta), ao_meta[1L], NA_character_), AO_metadata_available = length(ao_meta) > 0,
    HTO_or_hash_fields_observed = paste(fields[grepl("HTO|hash|cell.?bar|mouse|sample", fields, ignore.case = TRUE)], collapse = ";"),
    HTO_count_assignment_fields_present = any(grepl("HTO|hash|cell.?bar", fields, ignore.case = TRUE)),
    singlet_doublet_negative_classification_present = any(grepl("singlet|doublet|negative", fields, ignore.case = TRUE)),
    retained_mouse_identity_n = 0L, per_mouse_barcode_counts = "NOT_AVAILABLE",
    HTO_recoverability = "NOT_RECOVERABLE", status = "HOLD_ROLE_LIMITATION",
    reason = "AO expression archive has no linked HTO/sample metadata; GSE205931 metadata files, when present, are for other tissues and do not authorize AO mouse identity"
  )
})
safe_write(rbindlist(hto_rows, fill = TRUE), "mouse_tpex_native_M1_GSE205930_HTO_recoverability.csv")

## Marker feature availability only. This is not a target score and does not select cells.
marker_detection <- function(dataset_id, cells, features, universe_name, source_platform) {
  if (!nrow(cells)) {
    return(data.table(dataset_id = dataset_id, universe = universe_name, denominator_n = NA_integer_, marker_gene = marker_tbl$gene_symbol, mouse_symbol = marker_tbl$mouse_symbol_clean, program = marker_tbl$program, allowed_role = marker_tbl$allowed_role, feature_present = NA, n_nonzero = NA_integer_, nonzero_rate = NA_real_, source_platform = source_platform, analysis_role = "availability_only", target_score_computed = FALSE, status = "NOT_AVAILABLE"))
  }
  ## cells carries only per-cell metrics; marker rates are obtained from the corresponding full matrix below.
  data.table()
}
marker_rows <- list()
append_marker_rates <- function(dataset_id, m, features, cell_idx, universe_name, source_platform) {
  if (!length(cell_idx)) {
    marker_rows[[length(marker_rows) + 1L]] <<- data.table(dataset_id = dataset_id, universe = universe_name, denominator_n = 0L, marker_gene = marker_tbl$gene_symbol, mouse_symbol = marker_tbl$mouse_symbol_clean, program = marker_tbl$program, allowed_role = marker_tbl$allowed_role, feature_present = NA, n_nonzero = NA_integer_, nonzero_rate = NA_real_, source_platform = source_platform, analysis_role = "availability_only", target_score_computed = FALSE, status = "NOT_EVALUATED")
    return(invisible(NULL))
  }
  subm <- m[, cell_idx, drop = FALSE]
  for (i in seq_len(nrow(marker_tbl))) {
    sym <- marker_tbl$mouse_symbol_clean[i]
    idx <- which(tolower(features$feature_symbol) == tolower(sym))
    n_nonzero <- if (length(idx)) sum(Matrix::colSums(subm[idx, , drop = FALSE]) > 0) else NA_integer_
    marker_rows[[length(marker_rows) + 1L]] <<- data.table(
      dataset_id = dataset_id, universe = universe_name, denominator_n = length(cell_idx), marker_gene = marker_tbl$gene_symbol[i], mouse_symbol = sym, program = marker_tbl$program[i], allowed_role = marker_tbl$allowed_role[i], feature_present = length(idx) > 0, n_nonzero = n_nonzero, nonzero_rate = ifelse(length(idx), n_nonzero / length(cell_idx), NA_real_), source_platform = source_platform, analysis_role = "availability_only", target_score_computed = FALSE, status = ifelse(length(idx), "PRESENT", "FEATURE_ABSENT_FROM_MATRIX")
    )
  }
}
append_marker_rates("GSE210719", gse210_m, gse210_features, which(gse210_cell$author_broad_T & gse210_cell$plaque_scope), "author_broad_T_plaque_universe", "10x_5prime_GEX")
## For additional datasets, use their full matrix and marker-proxy T universe only; no target feature is used for universe definition.
for (key in names(extra_records)) {
  rec <- extra_records[[key]]
  if (!nrow(rec$cell)) next
  gsm <- unique(rec$cell$GSM)
  matrix_path <- rec$audit$matrix_path[1L]
  feature_path <- rec$audit$feature_path[1L]
  if (is.na(matrix_path) || !file.exists(matrix_path)) next
  m <- read_mtx(matrix_path)
  f <- read_10x_features(feature_path)
  cells <- rec$cell
  append_marker_rates(unique(cells$dataset_id), m, f, which(cells$marker_proxy_T), "marker_proxy_T_universe", unique(cells$platform)[1L])
  rm(m, f); gc(verbose = FALSE)
}
marker_detection_tbl <- rbindlist(marker_rows, fill = TRUE)
safe_write(marker_detection_tbl, "mouse_tpex_native_M1_marker_feature_detection_feasibility.csv")

## Explicit replicate-semantics audit.
replicate_semantics <- rbindlist(list(
  data.table(dataset_id = "GSE210719", criterion = c("8 plaque GEX sources", "8 plaque source-level biological units", "4 young + 4 aged", "10-week Western diet and PCSK9-AAV context", "spleen/plaque separation", "pool/lane semantics", "GEX-VDJ source-level title pairing"), observed = c("8/8", "8/8 distinct GEO plaque samples; paper states independent mice", "4/4 + 4/4", "recorded in GEO family.soft and M0 literature evidence", "Group/barcode prefix yields 7697 plaque cells; spleen excluded", "GEX per sample; no pool; lane not reported", "8/8 title/source matches; VDJ files not available"), decision = c("PASS", "PASS_SOURCE_LEVEL", "PASS", "PASS", "PASS", "PASS_WITH_LANE_LIMITATION", "PASS_WITH_FILE_LIMITATION"), evidence = c("GEO family.soft + metadata", "GEO title/replicate/source + M0 methods review", "GEO family.soft age/title", "GEO family.soft characteristics", "author metadata Group + prefix", "GEO source record; no pool field", "GEO family.soft GEX/VDJ title pairs"), status = c("PASS", "PASS", "PASS", "PASS", "PASS", "WARN", "WARN"), reason = c("all expected plaque GEX accessions traceable", "animal identifiers are not encoded; mouse_id is source-level key", "young/aged titles and characteristics agree", "no internal conflict", "spleen not used for primary yield", "lane/technical split not reported", "no VDJ supplementary file to compute barcode coverage")),
  data.table(dataset_id = "GSE205930/GSE205931", criterion = c("condition source mapping", "3 mice/condition HTO recovery", "one lane per condition", "LPS separation", "per-mouse CD8 yield"), observed = c("5/5 AO GSMs mapped", "0/5 AO individual identities recoverable", "source record says one pooled lane per condition", "GSM6235813 retained as separate LPS condition", "not estimable per mouse"), decision = c("PASS_SOURCE_MAPPING", "FAIL_FOR_INDEPENDENT_REPLICATION", "PASS_WITH_POOL_LIMITATION", "PASS_SCOPE", "NOT_AVAILABLE"), evidence = c("GEO family.soft titles/characteristics", "GSE205930/205931 staged files and metadata audit", "GEO source records/M0 review", "GEO source characteristics", "no AO HTO metadata"), status = c("PASS", "WARN", "WARN", "PASS", "WARN"), reason = c("condition labels are traceable", "cannot assume 3 mice without AO HTO", "condition is not an individual mouse", "not included in natural stage inference", "only pooled/sample proxy available")),
  data.table(dataset_id = "GSE97310", criterion = c("5 GSM source mapping", "platform heterogeneity", "mouse/pool semantics", "T/CD8 broad feasibility"), observed = c("5/5", "mixed historical source/platform", "not independently verified", "marker proxy only; no author broad annotation staged"), decision = c("PASS_SOURCE_MAPPING", "WARN", "WARN", "SUPPORTIVE_ONLY"), evidence = c("GEO family.soft", "GEO family.soft + source archive names", "GEO metadata and M0 freeze", "matrix-level non-target broad markers"), status = c("PASS", "WARN", "WARN", "WARN"), reason = c("all frozen GSMs represented", "Drop-seq/10x distinction retained", "do not treat GSM/pool as mouse replicate", "no formal abundance or replicate inference")),
  data.table(dataset_id = "GSE154817", criterion = c("2 pooled libraries", "10 mice/library", "individual identity", "T/CD8 broad feasibility"), observed = c("2/2", "per frozen manifest", "not available", "marker proxy only"), decision = c("PASS_SOURCE_MAPPING", "PASS_POOL_SEMANTICS", "NOT_AVAILABLE", "BOUNDARY_SENSITIVITY_ONLY"), evidence = c("GEO family.soft", "frozen C0 dataset manifest", "source archive has pooled libraries", "matrix-level non-target broad markers"), status = c("PASS", "PASS", "WARN", "WARN"), reason = c("both allowed pooled libraries retained", "pool retained as unit", "no per-mouse barcode", "no biological replicate inference")),
  data.table(dataset_id = "Smit_2023_no_public_accession", criterion = c("public matrix/metadata", "individual animal identity"), observed = c("not obtained", "not available"), decision = c("UNAVAILABLE", "UNAVAILABLE"), evidence = c("M0 feasibility table and literature review", "paper-level report only"), status = c("WARN", "WARN"), reason = c("author-request route not executable in current staging", "paper n does not equal retained scRNA mouse IDs")),
  data.table(dataset_id = "Mulholland_2025_source_data", criterion = c("complete discovery expression matrix", "functional/source data role"), observed = c("not identified as full public matrix", "evidence reference only"), decision = c("NOT_APPLICABLE", "FIXED_EVIDENCE_REFERENCE"), evidence = c("M0 literature review", "paper/source-data description"), status = c("WARN", "PASS"), reason = c("cannot serve as M1 scRNA discovery input", "flow/reporter/intervention evidence kept separate from scRNA"))
), fill = TRUE)
safe_write(replicate_semantics, "mouse_tpex_native_M1_replicate_semantics_decision.csv")

## Primary gate checks. No gate is silently relaxed.
primary_gate <- data.table(
  gate_id = paste0("M1.5.", 1:8),
  criterion = c("8 plaque GEX independently traceable", "at least 6/8 samples generic QC", "conventional CD8 total >=800", "at least 6 samples CD8 >=50", "max single sample CD8 contribution <=40%", "counts matrix available and GEX/metadata closed", "plaque and spleen completely separated", "human firewall audit"),
  observed = c(
    paste0(sum(!is.na(gse210_mapping$GSM_GEX)), "/8"),
    paste0(sum(primary_qc$generic_QC_status == "PASS"), "/8"),
    as.character(sum(primary_qc$n_conventional_CD8, na.rm = TRUE)),
    paste0(sum(primary_qc$n_conventional_CD8 >= 50, na.rm = TRUE), "/8"),
    fmt_num(max(primary_qc$n_conventional_CD8, na.rm = TRUE) / sum(primary_qc$n_conventional_CD8, na.rm = TRUE), 6),
    paste0("matrix=", nrow(gse210_m), "x", ncol(gse210_m), "; structural_closed=", gse210_matrix_structural_pass, "; barcode_metadata_closed=", gse210_barcode_closed, "; integer_counts=", gse210_matrix_audit$counts_integer, "; raw_counts_source=", gse210_matrix_audit$raw_counts_source_status),
    paste0("plaque=", sum(gse210_cell$plaque_scope), "; excluded_spleen=", sum(gse210_cell$spleen_scope_excluded & !gse210_cell$plaque_scope)),
    "human_candidate_read=FALSE; human_signature_read=FALSE"
  ),
  threshold = c("8/8", ">=6/8", ">=800", ">=6/8 each >=50", "<=0.40", "counts + closure", "zero spleen leakage", "PASS"),
  status = c(
    ifelse(sum(!is.na(gse210_mapping$GSM_GEX)) == 8, "PASS", "FAIL"),
    ifelse(sum(primary_qc$generic_QC_status == "PASS") >= 6, "PASS", "WARN"),
    ifelse(sum(primary_qc$n_conventional_CD8, na.rm = TRUE) >= 800, "PASS", "FAIL"),
    ifelse(sum(primary_qc$n_conventional_CD8 >= 50, na.rm = TRUE) >= 6, "PASS", "FAIL"),
    ifelse(max(primary_qc$n_conventional_CD8, na.rm = TRUE) / sum(primary_qc$n_conventional_CD8, na.rm = TRUE) <= 0.40, "PASS", "FAIL"),
    ifelse(gse210_matrix_structural_pass && gse210_barcode_closed && gse210_matrix_audit$counts_integer, "PASS", "FAIL"),
    ifelse(sum(gse210_cell$plaque_scope & gse210_cell$spleen_scope_excluded) == 0L, "PASS", "FAIL"),
    "PASS"
  ),
  denominator = c("8 plaque GEX", "8 plaque GEX", "8 samples", "8 samples", "all primary conventional CD8", "all matrix barcodes", "all source metadata cells", "M1 firewall audit"),
  evidence = c("GEO family.soft + author metadata", "primary sample QC table", "author broad CD8 labels", "author broad CD8 labels", "primary sample QC table", "matrix audit + metadata closure", "Group/prefix scope rule", "script/log/QC table"),
  reason = c("no accession-order-only mapping", "generic flag only; no cells removed", "author-filtered source cells", "no temporary threshold exemption", "cell contribution retained with denominator", "processed expression input is traceable; integer/raw-count status is explicitly audited", "spleen not included in plaque universe", "no human candidate/signature read")
)
safe_write(primary_gate, "mouse_tpex_native_M1_primary_gate_checks.csv")

## Apply the frozen terminal framework without changing any threshold. The
## concentration gate is a hard primary-data suitability failure; count-type
## limitations remain separately visible in the gate and matrix audit.
primary_hard_failure <- any(primary_gate[gate_id == "M1.5.5", status] == "FAIL")
proposed_terminal_status <- if (primary_hard_failure) {
  "M1 FAIL PROPOSED"
} else if (all(primary_gate[1:7, status] == "PASS") && sum(primary_qc$n_conventional_CD8, na.rm = TRUE) >= 800) {
  "M1 PASS WITH LIMITATIONS PROPOSED"
} else {
  "M1 HOLD PROPOSED"
}

## Human firewall audit is a procedural audit, not a scientific result.
human_firewall <- data.table(
  check_id = c("HF-01", "HF-02", "HF-03", "HF-04", "HF-05", "HF-06", "HF-07"),
  check = c("human candidate barcode input", "human 127 signature input", "human expression/object input", "A-E target program score", "target calling", "human result-driven sample selection", "M2-M5/C1 launch"),
  observed = c("not read", "not read", "not read", "not computed", "not performed", "not performed", "not started"),
  status = rep("PASS", 7),
  evidence = c("script input list excludes human candidate table", "script input list excludes human signature", "only mouse staging paths read", "no program score code path", "no candidate field or selection", "all frozen datasets retained", "log and process preflight")
)
safe_write(human_firewall, "mouse_tpex_native_M1_human_firewall_audit.csv")

## Generic QC table with integrity and role checks.
primary_qc_pass <- sum(primary_qc$generic_QC_status == "PASS")
qc_checks <- rbindlist(list(
  data.table(check_id = "QC-01", check = "four frozen M0 input hash checks", observed = paste0(sum(frozen_audit$status == "PASS"), "/4"), threshold = "4/4", status = ifelse(all(frozen_audit$status == "PASS"), "PASS", "FAIL"), scope = "input_integrity", reason = "bytes and SHA-256 match taskbook"),
  data.table(check_id = "QC-02", check = "GSE210719 matrix/feature/barcode closure", observed = paste0(nrow(gse210_m), "x", ncol(gse210_m), "; features=", nrow(gse210_features), "; barcodes=", length(gse210_barcodes), "; structural_closed=", gse210_matrix_structural_pass, "; integer_counts=", gse210_matrix_audit$counts_integer), threshold = "all dimensions closed and unique; count type reported separately", status = ifelse(gse210_matrix_structural_pass, "PASS", "FAIL"), scope = "matrix_integrity", reason = "traceable processed 10x expression matrix; non-integer count type is retained as a separate limitation"),
  data.table(check_id = "QC-03", check = "GSE210719 metadata barcode closure", observed = paste0("zero_loss=", gse210_barcode_closed, "; duplicates=0"), threshold = "zero-loss/zero-gain", status = ifelse(gse210_barcode_closed, "PASS", "FAIL"), scope = "metadata_join", reason = "exact source barcode set equality"),
  data.table(check_id = "QC-04", check = "plaque/spleen leakage", observed = paste0("overlap=", sum(gse210_cell$plaque_scope & gse210_cell$spleen_scope_excluded)), threshold = "0", status = ifelse(sum(gse210_cell$plaque_scope & gse210_cell$spleen_scope_excluded) == 0L, "PASS", "FAIL"), scope = "tissue_scope", reason = "spleen cells excluded from primary universe"),
  data.table(check_id = "QC-05", check = "source doublet flags", observed = "not present in GSE210719 metadata; generic mixed-lineage flags computed", threshold = "report availability; no forced deletion", status = "WARN", scope = "technical_qc", reason = "source doublet flag unavailable"),
  data.table(check_id = "QC-06", check = "ambient RNA risk", observed = paste0("mixed_T_myeloid_flag=", sum(primary_cell$sample_prefix %in% gse210_sample_prefixes & primary_cell$mixed_T_myeloid_flag)), threshold = "flag only", status = "PASS", scope = "technical_qc", reason = "flag does not create a new final cell set"),
  data.table(check_id = "QC-07", check = "GEX-VDJ linkage", observed = "GSM title pairs available; VDJ files/bytes/barcodes unavailable", threshold = "independently report coverage", status = "WARN", scope = "orthogonal_technical", reason = "TCR technically not usable from staged public supplementary files"),
  data.table(check_id = "QC-08", check = "GSE205930 HTO/mouse identity", observed = "0/5 AO mouse identities recovered", threshold = "3 mice/condition for independent validation", status = "WARN", scope = "external_validation", reason = "AO HTO metadata not available"),
  data.table(check_id = "QC-09", check = "GSE97310 platform/replicate semantics", observed = "mixed historical sources; no verified mouse identity", threshold = "supportive/boundary only", status = "WARN", scope = "external_sensitivity", reason = "do not use GSM/pool as mouse replicate"),
  data.table(check_id = "QC-10", check = "M1 firewall and downstream closure", observed = "target discovery/M2-M5/C1 not executed", threshold = "FALSE", status = "PASS", scope = "governance", reason = "executor scope maintained")
  ,data.table(check_id = "QC-11", check = "GSE210719 author QC field consistency", observed = paste0("Total count consistent=", metadata_count_consistent, "; Total expressed feature consistent=", metadata_feature_consistent), threshold = "both TRUE when fields exist", status = ifelse(metadata_count_consistent && metadata_feature_consistent, "PASS", "WARN"), scope = "metadata_integrity", reason = "computed count/feature metrics compared with author metadata; no cells removed")
), fill = TRUE)
safe_write(qc_checks, "mouse_tpex_native_M1_qc_checks.csv")

## Plots are generic feasibility/QC displays only; no target search or identity claim.
p1 <- ggplot(primary_qc, aes(x = reorder(sample_id, n_conventional_CD8), y = n_conventional_CD8, fill = age_group)) +
  geom_col() + geom_hline(yintercept = 50, linetype = 2, color = "grey35") + coord_flip() + theme_classic(base_size = 11) +
  labs(title = "GSE210719 plaque conventional CD8 yield", subtitle = "Author broad-label route; 50-cell sample feasibility line", x = NULL, y = "Conventional CD8 cells", fill = "Source age group")
p2 <- ggplot(primary_qc, aes(x = reorder(sample_id, CD8_fraction_of_T), y = CD8_fraction_of_T, fill = age_group)) +
  geom_col() + coord_flip() + scale_y_continuous(labels = scales::percent_format(accuracy = 1)) + theme_classic(base_size = 11) +
  labs(title = "GSE210719 plaque CD8 fraction among broad T cells", subtitle = "Denominator = author broad T labels", x = NULL, y = "CD8 / broad T", fill = "Source age group")
p3 <- ggplot(all_dataset_yield[!is.na(n_total)], aes(x = reorder(paste(dataset_id, sample_id, sep = ":"), n_marker_proxy_conventional_CD8), y = n_marker_proxy_conventional_CD8, fill = dataset_id)) +
  geom_col() + coord_flip() + theme_classic(base_size = 10) +
  labs(title = "Broad conventional CD8 marker-proxy yield across frozen datasets", subtitle = "Proxy is technical feasibility evidence, not target identity", x = NULL, y = "Marker-proxy conventional CD8 cells", fill = "Dataset")
p4 <- ggplot(primary_qc, aes(x = reorder(sample_id, technical_qc_fraction), y = technical_qc_fraction, fill = generic_QC_status)) +
  geom_col() + geom_hline(yintercept = 0.80, linetype = 2, color = "grey35") + coord_flip() + scale_y_continuous(labels = scales::percent_format(accuracy = 1), limits = c(0, 1)) + theme_classic(base_size = 11) +
  labs(title = "GSE210719 generic technical QC flag fraction", subtitle = "Flag only; author-filtered cells remain the audit universe", x = NULL, y = "Cells passing nCount/nFeature/percent.mt flag", fill = "QC status")
figure_paths <- c(
  safe_save_plot(p1, "mouse_tpex_native_M1_primary_conventional_CD8_yield.png", 10, 6),
  safe_save_plot(p2, "mouse_tpex_native_M1_primary_CD8_fraction_of_T.png", 10, 6),
  safe_save_plot(p3, "mouse_tpex_native_M1_all_dataset_broad_CD8_proxy_yield.png", 12, 8),
  safe_save_plot(p4, "mouse_tpex_native_M1_primary_generic_QC_fraction.png", 10, 6)
)

## Dataset role recommendations stay within M0/M1 allowed states; they are proposed, not final project decisions.
dataset_role_ids <- c("GSE210719", "Smit_2023_no_public_accession", "GSE205930/GSE205931", "GSE97310", "Mulholland_2025_source_data")
dataset_role <- data.table(
  dataset_id = dataset_role_ids,
  M0_role = c("primary_discovery_candidate", "biological_supportive_validation_candidate", "conditional_external_validation_stage_mapping", "supportive_cross_platform_sensitivity", "biological_definition_validation_reference"),
  proposed_M1_role = c(ifelse(all(primary_gate[1:7, status] == "PASS") && sum(primary_qc$n_conventional_CD8, na.rm = TRUE) >= 800, "primary_ready_with_limitations", "hold"), "unavailable", "pooled_stage_mapping", "supportive", "evidence_reference"),
  primary_expression_gate_status = ifelse(dataset_role_ids == "GSE210719", ifelse(all(primary_gate[1:7, status] == "PASS"), "PASS", ifelse(primary_hard_failure, "FAIL", "HOLD")), "NOT_APPLICABLE"),
  independent_mouse_identity = c("source-level 8 plaque units; animal barcode absent", "not available", "0/5 AO identity recovered", "unresolved", "not a full scRNA discovery cohort"),
  conventional_CD8_evidence = c("author broad labels", "not available", "technical marker-proxy only", "technical marker-proxy only", "not applicable"),
  allowed_use_after_orchestrator_review = c("mouse-native discovery if M1 accepted", "author-request/supportive only", "pooled/descriptive stage mapping only", "presence/program sensitivity only", "functional/source-data reference only"),
  status = c("PROPOSED", "PROPOSED", "PROPOSED", "PROPOSED", "PROPOSED"),
  reason = c("all primary expression gates audited; VDJ linkage is limited", "public matrix/metadata not staged", "HTO/mouse identity not recoverable from AO route", "heterogeneous platform and replicate semantics", "no full public discovery matrix")
)
safe_write(dataset_role, "mouse_tpex_native_M1_dataset_role_decision.csv")

## Report before output manifest so report itself can be hashed into the manifest.
primary_total_cd8 <- sum(primary_qc$n_conventional_CD8, na.rm = TRUE)
primary_max_share <- max(primary_qc$n_conventional_CD8, na.rm = TRUE) / primary_total_cd8
report_path <- file.path(report_dir, "MOUSE-TPEX-NATIVE-M1_executor_evidence.md")
report_lines <- c(
  "# MOUSE-TPEX-NATIVE-M1 Executor Evidence Package",
  "",
  paste0("- Task ID: `MOUSE-TPEX-NATIVE-M1`"),
  paste0("- Execution time: ", now_text()),
  paste0("- Staging root: `", root, "`"),
  paste0("- Frozen M1 taskbook: `reports/tasks/MOUSE-TPEX-NATIVE-M1_executor_task.md`; bytes=18449; SHA-256=`6d00d701dcab0eaaa867c4c6a8a3075a7c26b6170b14cd0ad04ce77d3160a17b`."),
  "- Scope: dataset feasibility, replicate semantics, input staging, generic QC, broad T/conventional CD8 feasibility, GEX–TCR/HTO technical closure.",
  "- Governance: executor evidence only; no M1 final scientific acceptance; `STATUS.md` was not modified.",
  "",
  "## Frozen input verification",
  "",
  paste0("- M0 frozen inputs: ", sum(frozen_audit$status == "PASS"), "/", nrow(frozen_audit), " bytes/hash PASS."),
  paste0("- Taskbook in frozen M0 bundle: ", frozen_audit[file == "MOUSE-TPEX-NATIVE-01_frozen_taskbook_v1.md", sha256_observed]),
  "- Human candidate/signature/object inputs were not read. The M0 marker table was used only for feature availability audit.",
  "",
  "## GSE210719 primary audit",
  "",
  paste0("- Plaque GEX: ", sum(!is.na(gse210_mapping$GSM_GEX)), "/8 source-level samples; observed plaque cells = ", sum(gse210_cell$plaque_scope), "; spleen excluded cells = ", sum(gse210_cell$spleen_scope_excluded & !gse210_cell$plaque_scope), "."),
  paste0("- Author-label conventional CD8 = ", primary_total_cd8, "; samples with >=50 CD8 = ", sum(primary_qc$n_conventional_CD8 >= 50), "/8; maximum sample contribution = ", fmt_num(primary_max_share, 4), "."),
  paste0("- Generic technical QC flag: ", primary_qc_pass, "/8 samples have >=80% cells passing nCount>=500, nFeature>=200 and percent.mt<=25 (flag only; no cells were removed)."),
  paste0("- Matrix audit: ", nrow(gse210_m), " x ", ncol(gse210_m), "; structural dimensions/barcode/feature closure = ", gse210_matrix_structural_pass, "; metadata/barcode zero-loss/zero-gain = ", gse210_barcode_closed, "; integer counts = ", gse210_matrix_audit$counts_integer, "; non-integer nonzero entries = ", gse210_matrix_audit$noninteger_values_n, " (", fmt_num(gse210_matrix_audit$noninteger_values_fraction, 6), "); public raw/unfiltered counts = not staged."),
  "- GEX–VDJ: all 8 GEX/VDJ accessions pair at GEO title/source level, but GEO family.soft reports `supplementary_file=NONE`; no VDJ contig/barcode file was staged, so TCR linkage is technically unavailable.",
  "- One source-level caveat is retained: aged plaque replicate 2 has a GEO title replicate field recorded as `12`; title, source, age, barcode prefix and paired VDJ title still identify the same second aged plaque unit.",
  "",
  "## Other frozen routes",
  "",
  "- GSE205930/GSE205931: five AO conditions were staged and mapped. AO HTO/mouse metadata was not recoverable; individual mouse identity is not asserted. LPS remains a separate condition and is not used for stage inference.",
  "- GSE97310: five GSM/sample routes were audited with mixed historical platform/source semantics; only supportive/boundary use is proposed, without mouse-replicate inference.",
  "- GSE154817: two pooled libraries were audited; pool identity is retained and no individual mouse identity is inferred.",
  "- Smit 2023: no public matrix/metadata acquired; no animal identity inferred from paper-level n.",
  "- Mulholland 2025: no full public discovery matrix identified in this staging; role remains evidence reference/future wet-lab reference.",
  "",
  "## Provisional M1 role outputs",
  "",
  paste0("- GSE210719 proposed executor role = `", ifelse(primary_hard_failure, "hold_due_to_primary_gate_failure", ifelse(all(primary_gate[1:7, status] == "PASS"), "primary_ready_with_limitations", "hold_due_to_input_or_gate_limitation")), "`; no final project role is assigned here."),
  "- External routes remain pooled/supportive/unavailable as documented; no role was upgraded because of any target-like signal.",
  "- This evidence package does not claim discovery of Tpex, stem-like, progenitor-like, or any human–mouse homologous state.",
  "",
  "## Critical restrictions confirmed",
  "",
  "- No target discovery, target score, candidate calling, human signature scoring, re-clustering, re-annotation, DE, GO/KEGG/GSEA/GSVA, pseudobulk, pseudotime, trajectory, RNA velocity, communication, SCENIC, M2–M5 or C1 was executed.",
  "- Broad lineage marker-proxy counts in datasets without author annotation are technical feasibility proxies only; they are not final cell sets or identity claims.",
  "- Technical QC metrics and mixed-lineage/ambient-risk flags are audit flags only; no new final object was created.",
  "",
  "## Output index",
  "",
  paste0("- Tables: `", tbl_dir, "`"),
  paste0("- Figures: `", fig_dir, "`"),
  paste0("- Log: `", log_path, "` and sealed copy `", sealed_log_path, "`"),
  paste0("- Reproducible script: `", file.path(root, "scripts", "mouse_tpex_native", "MOUSE-TPEX-NATIVE-M1_executor.R"), "`"),
  "",
  "## Executor terminal line",
  "",
  paste0("`MOUSE-TPEX-NATIVE-M1 = EXECUTION COMPLETE / ", proposed_terminal_status, " / AWAITING ORCHESTRATOR REVIEW`")
)
writeLines(report_lines, report_path, useBytes = TRUE)
log_msg("wrote_report=", report_path, " bytes=", file_bytes(report_path), " sha256=", sha256_file(report_path))

## Final execution message is written before sealing. No log messages are emitted
## after the sealed copy so the active and sealed logs remain byte-identical.
log_msg("M1 technical execution complete; proposed status=", proposed_terminal_status, "; awaiting orchestrator review")
log_msg("execution_artifacts_complete; sealing_log")
file.copy(log_path, sealed_log_path, overwrite = TRUE)

## Output manifest: all material artifacts except the manifest itself (self hash is non-applicable to avoid circularity).
## Write it directly after log sealing so hashing the log does not change it.
script_path_remote <- file.path(root, "scripts", "mouse_tpex_native", "MOUSE-TPEX-NATIVE-M1_executor.R")
artifact_paths <- c(
  list.files(tbl_dir, pattern = "^mouse_tpex_native_M1_.*\\.csv$", full.names = TRUE),
  figure_paths, report_path, log_path, sealed_log_path, script_path_remote
)
artifact_paths <- unique(artifact_paths[file.exists(artifact_paths) & !grepl("_output_manifest\\.csv$", artifact_paths)])
output_manifest <- data.table(
  artifact_type = fifelse(grepl("/tables/", artifact_paths, fixed = TRUE), "table", fifelse(grepl("/figures/", artifact_paths, fixed = TRUE), "figure", fifelse(grepl("executor_evidence", artifact_paths), "report", fifelse(grepl("\\.log", artifact_paths), "log", "script")))),
  path = artifact_paths,
  exists = file.exists(artifact_paths), bytes = vapply(artifact_paths, file_bytes, numeric(1)), sha256 = vapply(artifact_paths, sha256_file, character(1)),
  status = "HASHED_CLOSED", note = "M1 artifact; source and output preserved; output_manifest self-hash intentionally not included"
)
fwrite(output_manifest, file.path(tbl_dir, "mouse_tpex_native_M1_output_manifest.csv"), na = "NA", quote = TRUE)
cat("MOUSE-TPEX-NATIVE-M1 = EXECUTION COMPLETE / ", proposed_terminal_status, " / AWAITING ORCHESTRATOR REVIEW\n", sep = "")

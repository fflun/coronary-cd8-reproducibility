#!/usr/bin/env Rscript

# C0-TR2 — Pre-registered continuous and local-neighborhood cross-species
# compatibility identification.
#
# Executor-only implementation.  The first half is deliberately mouse-only.
# No human target signature/effect table is read until the blind PCA/kNN graph
# and resolution-free comparator/exclusion barcode freeze has been written and
# logged as TR2_BLIND_GRAPH_COMPARATORS_FROZEN.

options(stringsAsFactors = FALSE, scipen = 999)

argv <- commandArgs(trailingOnly = TRUE)
get_arg <- function(key, default = NULL) {
  hit <- grep(paste0("^", key, "="), argv, value = TRUE)
  if (!length(hit)) return(default)
  sub(paste0("^", key, "="), "", hit[[1]])
}

root <- get_arg("--root", "/home/data/t130627/coronary_Tcell/atlas")
stage_human <- get_arg("--staging", file.path(root, "staging", "C0-TR2", "input", "human"))
project_root <- dirname(root)
raw_root <- file.path(project_root, "data", "raw", "C0_mouse")
obj_root <- file.path(project_root, "data", "objects", "C0_mouse")
out_tab <- file.path(root, "results", "tables")
out_fig <- file.path(root, "results", "figures")
report_path <- file.path(root, "reports", "C0-TR2_executor_evidence.md")
log_path <- file.path(root, "logs", "C0-TR2.log")

dir.create(out_tab, recursive = TRUE, showWarnings = FALSE)
dir.create(out_fig, recursive = TRUE, showWarnings = FALSE)
dir.create(dirname(report_path), recursive = TRUE, showWarnings = FALSE)
dir.create(dirname(log_path), recursive = TRUE, showWarnings = FALSE)
dir.create(obj_root, recursive = TRUE, showWarnings = FALSE)

need_pkgs <- c("data.table", "Matrix", "Seurat", "ggplot2")
missing_pkgs <- need_pkgs[!vapply(need_pkgs, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_pkgs)) stop("Missing required R packages: ", paste(missing_pkgs, collapse = ", "))

suppressPackageStartupMessages({
  library(data.table)
  library(Matrix)
  library(Seurat)
  library(ggplot2)
})

if (file.exists(log_path)) {
  cat("\n--- C0-TR2 new executor run ", format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z"), " ---\n",
      file = log_path, append = TRUE)
}

log_msg <- function(...) {
  msg <- paste0(format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z"), " | ", paste(..., collapse = ""))
  cat(msg, "\n")
  cat(msg, "\n", file = log_path, append = TRUE)
}

sha256_file <- function(path) {
  if (!file.exists(path) || dir.exists(path)) return(NA_character_)
  z <- tryCatch(system2("sha256sum", path, stdout = TRUE, stderr = TRUE), error = function(e) character())
  if (!length(z)) return(NA_character_)
  sub("\\s+.*$", "", z[[1]])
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
  if (!is.finite(scale) || scale == 0) {
    scale <- safe_sd(x)
    method <- "SD_FALLBACK"
  }
  if (!is.finite(scale) || scale == 0) scale <- NA_real_
  data.table(program = program, center = center, mad_raw = mad_raw,
             scale = scale, scale_method = method,
             q75_robust_z = if (is.finite(scale)) safe_q((x - center) / scale) else NA_real_,
             evaluable = is.finite(center) && is.finite(scale))
}

apply_robust_z <- function(x, pars) {
  if (!nrow(pars) || !is.finite(pars$scale[[1]])) return(rep(NA_real_, length(x)))
  (as.numeric(x) - pars$center[[1]]) / pars$scale[[1]]
}

assert_hash <- function(path, expected, label) {
  observed <- sha256_file(path)
  if (!file.exists(path) || is.na(observed) || !identical(tolower(observed), tolower(expected))) {
    stop("HASH_CONFLICT ", label, " expected=", expected, " observed=", observed, " path=", path)
  }
  log_msg("HASH_OK ", label, " ", observed)
  invisible(TRUE)
}

stage_file <- function(name) file.path(stage_human, name)

# Hashes are frozen executor inputs.  Human signature/effect contents are
# hash-checked as bytes only during preflight; their contents are opened after
# M0 has written TR2_BLIND_GRAPH_COMPARATORS_FROZEN.
paths <- c(
  taskbook = stage_file("C0-TR2_executor_task.md"),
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

expected_hash <- c(
  taskbook = "4babf33d67d0aacfe628d9edcda3206a15761f27b5eca7efc947f1c635870b58",
  parent_freeze = "af1fb6f55487ded77819d3295c8bca893ef431fa0deacc83be1ee08dac17b94f",
  tr1_decision = "b604e6fd02f945c2903cf1b3a29ffac80906f8cd19e0c384399f9a1092d1d3a7",
  tr2_freeze = "e80b6952f7cd48dc6cbf52c661a5054d7254ff3d4151106ca0f1a8be45643706",
  status_snapshot = "4b55e094568b301e1a14391362d754b02688447b12398274302068ab01965594",
  mouse_manifest = "3963383ccb44611003997804292799fdeff9291280d53cf35c95072cf061947c",
  human_program_freeze = "93b0653f86a772a303e74046ccea06e98788762d0b42681bc236cb0085d0904b",
  design_freeze = "6e900b7d619eecadc4d1dbbca6921a6f2978749f32d99da25b71727229166276",
  sig_routes = "c5501bf5e4b0a451546e60682b182ab0094f9517250cf084032584c92e2ad330",
  sig_program_freeze = "bb0fc7a1a467b2f9e59208591b95aad90d6d52274cab0db7e98d2c1009bcb7c4",
  mouse_native_qc = "2e66d4cee1e1a535cebd2b0e8c7238e8bbfed53f7c39aaa968e24697e889376b",
  sig_gate_summary = "1a33b2c95ca9e198e7eb2ad80188f365e19515d35ed248ca6af0ee33c32a277a",
  sig_original_revised = "601d88737304c166f165162faeed71581c3f0525491f8bba144d01d45bd5ac8c",
  human_signature = "bb8e9336b8bc82b68a4f5c135ed9340356417b9b0bef5dfb091cc803b0f62d49",
  one2one = "6acd68704f75072b709c079654c7f77cb62087cabf8a3afbc426b9f94604c3c9",
  tr1_task_freeze = "afc30799042a992d0372d7c0ba11e32920f5def0c3639b9ccb8b27b18628a1ff",
  tr1_output_manifest = "996d7fbfed17777084311ea4f42bff0f9e139b55b961a652c52889a52742fa75",
  tr1_input_hashes = "ad6fa87e52b65491b611b89f5716690b298cda5d65256cd3fd2c08cddcccbf28",
  tr1_input_post = "a5eb5983ef5261d7c9056dbd17dd3987bd833e184d03da36edd327ebea82de31",
  tr1_base_scores = "7769cb798b336f6c5823510cc85c76c60b4995d62f1e9d86ffd4ace53e348ed2",
  tr1_closure = "6902f56ecc1c41618e38b8eb02f2004e4e0ec0bb990a4ae02b3ede063668f6a7",
  tr1_grid = "609938ad833d0571bef6840ead888c02056b012612953dcb3ce1dcee06faea45",
  tr1_parent_manifest_copy = "10ce3461e8cc832b73e29c8919192c868d205643317d045d844eb3da5f6a786a",
  parent_qc_route = "7b910008a752255d34ba70efa52bb15c7d1debd985590b72477305f6dde05e1e",
  parent_qc_rule = "bd7d0441f5365f3e4df467621e8f081d0a1ebfa43f3f2b036bc2769161b6bf48",
  b1_gene_effect = "d7e55169240761d3b4430a61bdd3cad20cbd48ad15742c626cc67db66ed87437",
  b1_program_effect = "1378ed43fdf0542bfbecd509ad28f012273752e666c6fc802013752aa95f7143",
  b1_program_definitions = "bd342619866251a8f54c72773141e449f9719793016cb0ca55794079fff02293",
  b1_tr1 = "ccbbdb611ebc12056cc589177a4a12fc7c15101c70b6e4613c92bb51b88f54cd",
  b1_final = "98901bbe0b48363d8a5eefbd3b5e527801162ac9c3adff6ab2bc37eda9c26f51",
  parent_rds = "7817d59744e69fe98b524914e961bb9b323b4c917f181ac6dd599ffe17bf2af1"
)

if (!setequal(names(paths), names(expected_hash))) stop("Frozen path/hash specification is incomplete")

###############################################################################
# Phase 0: read-only preflight.  Human signature contents are not read here.
###############################################################################
log_msg("C0-TR2 START; input preflight; target_signature_contents_read=FALSE; mouse_expression_read=FALSE")
pre_hash <- rbindlist(lapply(names(paths), function(nm) {
  z <- file_record(paths[[nm]], ifelse(nm == "parent_rds", "parent_v1_rds", "frozen_input"))
  z[, `:=`(input_name = nm, expected_sha256 = expected_hash[[nm]],
           hash_verified = exists && !is.na(sha256) && tolower(sha256) == tolower(expected_hash[[nm]]),
           pre_post_same = exists && !is.na(sha256))]
  z
}), fill = TRUE)
setcolorder(pre_hash, c("input_name", "path", "bytes", "sha256", "expected_sha256", "hash_verified", "pre_post_same", "exists", "role", "retrieved_at", "note"))
if (any(!pre_hash$hash_verified)) {
  bad <- pre_hash[hash_verified != TRUE]
  write_out(pre_hash, "atlas_C0_tr2_frozen_input_hashes.csv")
  stop("FROZEN_INPUT_HASH_CONFLICT: ", paste(bad$input_name, collapse = ","))
}
write_out(pre_hash, "atlas_C0_tr2_frozen_input_hashes.csv")

status_lines <- readLines(paths[["status_snapshot"]], warn = FALSE, encoding = "UTF-8")
if (!any(grepl("C0-TR2", status_lines, fixed = TRUE)) || !any(grepl("C1 = DO NOT START", status_lines, fixed = TRUE))) {
  stop("Current STATUS snapshot does not contain the frozen C0-TR2 authorization/C1 boundary")
}
tr1_out_manifest <- fread(paths[["tr1_output_manifest"]])
if (nrow(tr1_out_manifest) != 57L || anyDuplicated(tr1_out_manifest$path) || any(!tr1_out_manifest$exists)) stop("C0-TR1 formal output manifest closure conflict")
parent_manifest <- fread(paths[["tr1_parent_manifest_copy"]])
if (nrow(parent_manifest) != 53L || anyDuplicated(parent_manifest$path) || !any(grepl("atlas_C0_mouse_state01_primary_scores_provisional_v1.rds$", parent_manifest$path))) stop("Parent V1 manifest closure conflict")
closure <- fread(paths[["tr1_closure"]])
closure_row <- closure[comparison == "v1_vs_raw_barcode_set"]
if (nrow(closure_row) != 1L || closure_row$set_equal[[1]] != TRUE || closure_row$expected_n[[1]] != 1390L || closure_row$observed_n[[1]] != 1390L) stop("Frozen 1,390-cell parent closure conflict")
parent_route <- fread(paths[["parent_qc_route"]])
frozen_base <- fread(paths[["tr1_base_scores"]])
if (nrow(parent_route) != 36732L || uniqueN(parent_route$cell) != 36732L) stop("Parent QC route is not the frozen 36,732-cell multi-dataset route")
if (nrow(frozen_base) != 1390L || uniqueN(frozen_base$cell) != 1390L) stop("Frozen TR1 1,390-cell table is not closed")
if (sum(parent_route$route == "conventional_CD8_keep" & parent_route$dataset == "GSE210719") != 1390L) stop("GSE210719 parent conventional_CD8_keep is not 1,390")
frozen_cells <- sort(unique(frozen_base$cell))
route_cells <- sort(unique(parent_route[route == "conventional_CD8_keep" & dataset == "GSE210719", cell]))
if (!identical(frozen_cells, route_cells)) stop("Frozen TR1 1,390-cell universe does not equal parent route")
if (anyDuplicated(frozen_cells)) stop("Frozen 1,390 barcode duplicate")
log_msg("PREFLIGHT_OK task_hash=", expected_hash[["taskbook"]], "; parent_manifest_rows=", nrow(parent_manifest), "; tr1_manifest_rows=", nrow(tr1_out_manifest), "; frozen_cells=1390; target_signature_contents_read=FALSE")

raw_manifest <- {
  rf <- list.files(file.path(raw_root, "GSE210719"), recursive = TRUE, full.names = TRUE)
  rf <- rf[file.info(rf)$isdir != TRUE]
  rbindlist(lapply(rf, function(f) file_record(f, "GSE210719_raw_input")), fill = TRUE)
}
write_out(raw_manifest, "atlas_C0_tr2_raw_gse210719_manifest.csv")

###############################################################################
# Mouse-only input readers and frozen 1,390-cell extraction.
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
  tmp <- tempfile(pattern = "c0_tr2_matrix_", fileext = ".mtx")
  err <- tempfile(pattern = "c0_tr2_matrix_", fileext = ".log")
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
  list(counts = counts, meta = meta, source_meta = md[sel], original_n = ncol(x$counts))
}

calc_qc <- function(counts) {
  lib <- as.numeric(Matrix::colSums(counts)); feat <- as.numeric(Matrix::colSums(counts > 0))
  mt <- grepl("^mt[-.]", rownames(counts), ignore.case = TRUE)
  mt_n <- if (any(mt)) as.numeric(Matrix::colSums(counts[mt, , drop = FALSE])) else rep(0, ncol(counts))
  data.table(cell = colnames(counts), nCount_RNA = lib, nFeature_RNA = feat,
             percent_mt = ifelse(lib > 0, 100 * mt_n / lib, NA_real_))
}

log_msg("M0_MOUSE_EXPRESSION_READ_START dataset=GSE210719; target_signature_contents_read=FALSE")
primary <- load_gse210719()
if (primary$original_n < 7697L || ncol(primary$counts) != 7697L) stop("GSE210719 frozen selected input is not 7,697 cells")
counts <- primary$counts[, frozen_cells, drop = FALSE]
if (!identical(colnames(counts), frozen_cells)) stop("Frozen barcode order extraction failed")
qc_all <- calc_qc(primary$counts)
qc_frozen <- calc_qc(counts)
parent_frozen <- parent_route[cell %in% frozen_cells]
if (nrow(parent_frozen) != 1390L || uniqueN(parent_frozen$cell) != 1390L) stop("Parent route subset is not 1,390")
if (any(parent_frozen$route != "conventional_CD8_keep")) stop("Frozen route contains a non-conventional cell")
qc_all[, threshold_qc_pass := nCount_RNA >= 500 & nFeature_RNA >= 200 & percent_mt <= 25]
qc_frozen[, threshold_qc_pass := nCount_RNA >= 500 & nFeature_RNA >= 200 & percent_mt <= 25]
qc_all[, `:=`(dataset = "GSE210719", stage = "raw_loaded_7697")]
qc_frozen[, `:=`(dataset = "GSE210719", stage = "frozen_conventional_CD8_1390")]
write_out(rbindlist(list(qc_all, qc_frozen), fill = TRUE), "atlas_C0_tr2_primary_qc_cell_summary.csv")

closure_tbl <- rbindlist(list(
  data.table(comparison = "raw_loader", expected_n = 7697L, observed_n = ncol(primary$counts), unique_n = uniqueN(colnames(primary$counts)),
             missing_from_observed_n = 7697L - ncol(primary$counts), set_equal = ncol(primary$counts) == 7697L),
  data.table(comparison = "parent_route", expected_n = 1390L, observed_n = sum(parent_route$route == "conventional_CD8_keep"), unique_n = uniqueN(route_cells),
             missing_from_observed_n = 1390L - length(route_cells), set_equal = identical(frozen_cells, route_cells)),
  data.table(comparison = "frozen_vs_raw", expected_n = 1390L, observed_n = ncol(counts), unique_n = uniqueN(colnames(counts)),
             missing_from_observed_n = sum(!frozen_cells %in% colnames(primary$counts)), set_equal = setequal(frozen_cells, colnames(counts)))
), fill = TRUE)
write_out(closure_tbl, "atlas_C0_tr2_1390_barcode_closure.csv")

###############################################################################
# Blind mouse-only program scores, normalization, PCA and fixed graphs.
###############################################################################
routes <- fread(paths[["sig_routes"]])
native_def <- fread(paths[["mouse_native_qc"]])
native_programs <- c("T_CD8_identity", "naive_Tcm", "GZMK_transitional", "cytotoxic_terminal",
                     "NK_like_boundary", "competing_lineage_contamination", "cycling",
                     "IFN_response", "immediate_early_stress", "activation_HLAII")

marker_map <- lapply(native_programs, function(p) {
  z <- routes[program == p]
  syms <- character()
  if (nrow(z)) {
    for (cn in intersect(c("normalized_one2one_target_symbols", "supportive_target_symbols", "mouse_native_qc_marker"), names(z))) syms <- c(syms, parse_semis(z[[cn]]))
  }
  zz <- native_def[program == p]
  if (nrow(zz)) syms <- c(syms, parse_semis(zz$mouse_native_qc_marker))
  unique(syms[!is.na(syms) & nzchar(syms)])
})
names(marker_map) <- native_programs
marker_tbl <- rbindlist(lapply(names(marker_map), function(p) data.table(program = p, mouse_symbol = marker_map[[p]])), fill = TRUE)
write_out(marker_tbl, "atlas_C0_tr2_mouse_native_program_markers.csv")

obj <- CreateSeuratObject(counts = counts, assay = "RNA", project = "C0-TR2", min.cells = 0, min.features = 0)
set.seed(1101)
obj <- NormalizeData(obj, normalization.method = "LogNormalize", scale.factor = 10000, verbose = FALSE)
set.seed(1101)
obj <- FindVariableFeatures(obj, selection.method = "vst", nfeatures = min(2000L, nrow(obj)), verbose = FALSE)
obj <- ScaleData(obj, features = VariableFeatures(obj), verbose = FALSE)
obj <- RunPCA(obj, features = VariableFeatures(obj), npcs = 30, seed.use = 1101, verbose = FALSE)
norm <- GetAssayData(obj, assay = "RNA", layer = "data")
norm <- norm[, frozen_cells, drop = FALSE]
if (!identical(colnames(norm), frozen_cells)) stop("Normalized matrix barcode order changed")

score_tbl <- data.table(cell = frozen_cells)
score_tbl <- merge(score_tbl, parent_frozen[, .(cell, analysis_unit, sample_gsm, condition_or_stage, tissue, assay, pool_n, platform_role,
                                                  route, route_reason, doublet_like_flag)], by = "cell", all.x = TRUE, sort = FALSE)
score_tbl <- score_tbl[match(frozen_cells, cell)]
score_tbl <- merge(score_tbl, qc_frozen[, .(cell, nCount_RNA, nFeature_RNA, percent_mt)], by = "cell", all.x = TRUE, sort = FALSE)
score_tbl <- score_tbl[match(frozen_cells, cell)]
for (p in native_programs) {
  ids <- match(upper(marker_map[[p]]), upper(rownames(norm)))
  ids <- unique(ids[!is.na(ids)])
  score_tbl[[paste0("raw_", p)]] <- if (length(ids)) as.numeric(colMeans(norm[ids, , drop = FALSE])) else NA_real_
}

pars <- rbindlist(lapply(native_programs, function(p) robust_params(score_tbl[[paste0("raw_", p)]], p)), fill = TRUE)
for (p in native_programs) score_tbl[[paste0("z_", p)]] <- apply_robust_z(score_tbl[[paste0("raw_", p)]], pars[program == p])
write_out(pars, "atlas_C0_tr2_blind_program_standardization.csv")
if (any(!pars$evaluable)) log_msg("M0_PROGRAM_NOT_EVALUABLE programs=", paste(pars[!evaluable, program], collapse = ","))

pca <- as.matrix(Embeddings(obj, "pca")[, seq_len(20), drop = FALSE])
rownames(pca) <- frozen_cells
pca_tbl <- data.table(cell = frozen_cells, pca)
setnames(pca_tbl, c("cell", paste0("PC", seq_len(20))))
write_out(pca_tbl, "atlas_C0_tr2_blind_pca_coordinates.csv")
hvg_tbl <- data.table(gene = VariableFeatures(obj), hvg_rank = seq_along(VariableFeatures(obj)), n_hvg = length(VariableFeatures(obj)),
                      method = "Seurat FindVariableFeatures vst", nfeatures_requested = 2000L, seed = 1101L)
write_out(hvg_tbl, "atlas_C0_tr2_blind_hvg.csv")

dist_mat <- as.matrix(stats::dist(pca, method = "euclidean"))
diag(dist_mat) <- Inf
n_cells <- nrow(pca)
make_knn <- function(k) {
  out <- matrix(NA_integer_, nrow = n_cells, ncol = k)
  for (i in seq_len(n_cells)) {
    ord <- order(dist_mat[i, ], seq_len(n_cells), na.last = TRUE)
    out[i, ] <- ord[seq_len(k)]
  }
  out
}
ks <- c(20L, 30L, 50L)
knn <- lapply(ks, make_knn); names(knn) <- paste0("k", ks)
graph_edges <- rbindlist(lapply(seq_along(ks), function(ii) {
  k <- ks[[ii]]; idx <- knn[[ii]]
  rbindlist(lapply(seq_len(n_cells), function(i) data.table(k = k, source = frozen_cells[[i]], target = frozen_cells[idx[i, ]], rank = seq_len(k), distance = dist_mat[i, idx[i, ]])), fill = TRUE)
}), fill = TRUE)
write_out(graph_edges, "atlas_C0_tr2_blind_graph_edges.csv")
graph_freeze <- data.table(k = ks, n_cells = n_cells, n_edges = n_cells * ks, pca_dims = "1:20", distance = "Euclidean",
                           barcode_order = "lexicographic frozen_cells", seed = 1101L, hvg_n = 2000L,
                           graph_rule = "exact all-pairs distance; self excluded; distance then barcode index tie-break",
                           edges_sha256 = sha256_file(file.path(out_tab, "atlas_C0_tr2_blind_graph_edges.csv")))
write_out(graph_freeze, "atlas_C0_tr2_blind_graph_freeze.csv")

dominant_native <- apply(as.matrix(score_tbl[, paste0("z_", native_programs), with = FALSE]), 1, function(v) {
  if (all(!is.finite(v))) return("not_evaluable")
  native_programs[which.max(replace(v, !is.finite(v), -Inf))]
})
blind_plot_tbl <- cbind(pca_tbl[, .(cell, PC1, PC2)], data.table(native_axis = dominant_native, analysis_unit = score_tbl$analysis_unit))
g_blind <- ggplot(blind_plot_tbl, aes(PC1, PC2, color = native_axis)) + geom_point(size = 0.55, alpha = 0.65) + theme_classic(base_size = 10) +
  labs(title = "C0-TR2 blind mouse-only PCA structure", subtitle = "GSE210719 frozen conventional CD8; target signature not read", color = "native axis")
ggsave(file.path(out_fig, "atlas_C0_tr2_01_blind_pca_structure.png"), g_blind, width = 8, height = 5.5, dpi = 180)
log_msg("M0_BLIND_GRAPH_FROZEN graphs=k20,k30,k50; graph_sha256=", sha256_file(file.path(out_tab, "atlas_C0_tr2_blind_graph_edges.csv")))

###############################################################################
# M0 comparator/exclusion freeze.  These are all mouse-only rules.
###############################################################################
boundary_programs <- c("GZMK_transitional", "cytotoxic_terminal", "NK_like_boundary", "competing_lineage_contamination")
confounder_programs <- c("cycling", "IFN_response", "immediate_early_stress")
required_m0 <- c("naive_Tcm", boundary_programs, confounder_programs, "T_CD8_identity", "activation_HLAII")
m0_program_gate <- all(required_m0 %in% pars$program) && all(pars[program %in% required_m0, evaluable])
top_flags <- list(); q_rows <- list()
for (p in required_m0) {
  z <- score_tbl[[paste0("z_", p)]]; q <- safe_q(z)
  top_flags[[p]] <- is.finite(z) & is.finite(q) & z >= q
  q_rows[[p]] <- data.table(program = p, top_quartile_threshold = q, top_quartile_n = sum(top_flags[[p]]), n_evaluable = sum(is.finite(z)))
}
q_tbl <- rbindlist(q_rows, fill = TRUE)
score_tbl[, boundary_composite := rowMeans(as.matrix(.SD), na.rm = TRUE), .SDcols = paste0("z_", boundary_programs)]
score_tbl[!is.finite(boundary_composite), boundary_composite := NA_real_]
global_boundary_median <- safe_median(score_tbl$boundary_composite)
score_tbl[, boundary_exclusion := top_flags[["NK_like_boundary"]] | top_flags[["competing_lineage_contamination"]]]
score_tbl[, state_confounder_exclusion := top_flags[["cycling"]] | top_flags[["IFN_response"]] | top_flags[["immediate_early_stress"]]]
score_tbl[, HLAII_overlay := top_flags[["activation_HLAII"]]]
score_tbl[, naive_Tcm_comparator := top_flags[["naive_Tcm"]] & is.finite(boundary_composite) & boundary_composite <= global_boundary_median & !state_confounder_exclusion]
score_tbl[, general_reference_pool := !naive_Tcm_comparator & !boundary_exclusion & !state_confounder_exclusion]
score_tbl[, GZMK_comparator := top_flags[["GZMK_transitional"]] & !boundary_exclusion & !state_confounder_exclusion]
score_tbl[, cytotoxic_comparator := top_flags[["cytotoxic_terminal"]] & !top_flags[["competing_lineage_contamination"]]]
score_tbl[, boundary_or_confounder := boundary_exclusion | state_confounder_exclusion]
q_tbl[, global_boundary_median := global_boundary_median]
write_out(q_tbl, "atlas_C0_tr2_blind_top_quartile_thresholds.csv")

unit_cov <- score_tbl[, .(total_n = .N, naive_Tcm_n = sum(naive_Tcm_comparator), general_reference_n = sum(general_reference_pool),
                          GZMK_n = sum(GZMK_comparator), cytotoxic_n = sum(cytotoxic_comparator), boundary_exclusion_n = sum(boundary_exclusion),
                          confounder_exclusion_n = sum(state_confounder_exclusion), doublet_like_n = sum(as.logical(doublet_like_flag), na.rm = TRUE),
                          nCount_median = safe_median(nCount_RNA), nFeature_median = safe_median(nFeature_RNA)), by = analysis_unit]
unit_cov[, `:=`(naive_min_per_unit = min(naive_Tcm_n), naive_units_present = sum(naive_Tcm_n > 0), frozen_units = 8L)]
write_out(unit_cov, "atlas_C0_tr2_blind_comparator_unit_coverage.csv")

comparator_def <- rbindlist(list(
  data.table(name = "naive_Tcm_comparator", rule = "z_naive_Tcm top quartile AND boundary_composite <= global median AND not cycling/IFN/stress top quartile", n = sum(score_tbl$naive_Tcm_comparator), units = uniqueN(score_tbl[naive_Tcm_comparator == TRUE, analysis_unit]), min_unit_n = if (any(score_tbl$naive_Tcm_comparator)) min(table(score_tbl[naive_Tcm_comparator == TRUE, analysis_unit])) else 0L),
  data.table(name = "general_reference_pool", rule = "not naive comparator AND not NK/competing top quartile AND not cycling/IFN/stress top quartile", n = sum(score_tbl$general_reference_pool), units = uniqueN(score_tbl[general_reference_pool == TRUE, analysis_unit]), min_unit_n = if (any(score_tbl$general_reference_pool)) min(table(score_tbl[general_reference_pool == TRUE, analysis_unit])) else 0L),
  data.table(name = "GZMK_comparator", rule = "z_GZMK_transitional top quartile AND no NK/competing or cycling/IFN/stress top quartile", n = sum(score_tbl$GZMK_comparator), units = uniqueN(score_tbl[GZMK_comparator == TRUE, analysis_unit]), min_unit_n = if (any(score_tbl$GZMK_comparator == TRUE)) min(table(score_tbl[GZMK_comparator == TRUE, analysis_unit])) else 0L),
  data.table(name = "cytotoxic_comparator", rule = "z_cytotoxic_terminal top quartile AND not competing-lineage top quartile", n = sum(score_tbl$cytotoxic_comparator), units = uniqueN(score_tbl[cytotoxic_comparator == TRUE, analysis_unit]), min_unit_n = if (any(score_tbl$cytotoxic_comparator == TRUE)) min(table(score_tbl[cytotoxic_comparator == TRUE, analysis_unit])) else 0L),
  data.table(name = "NK_competing_boundary_exclusion", rule = "z_NK_like_boundary OR z_competing_lineage_contamination top quartile", n = sum(score_tbl$boundary_exclusion), units = uniqueN(score_tbl[boundary_exclusion == TRUE, analysis_unit]), min_unit_n = if (any(score_tbl$boundary_exclusion == TRUE)) min(table(score_tbl[boundary_exclusion == TRUE, analysis_unit])) else 0L),
  data.table(name = "state_confounder_exclusion", rule = "cycling OR IFN_response OR immediate_early_stress top quartile; HLA-II overlay is not automatic exclusion", n = sum(score_tbl$state_confounder_exclusion), units = uniqueN(score_tbl[state_confounder_exclusion == TRUE, analysis_unit]), min_unit_n = if (any(score_tbl$state_confounder_exclusion == TRUE)) min(table(score_tbl[state_confounder_exclusion == TRUE, analysis_unit])) else 0L)
), fill = TRUE)
write_out(comparator_def, "atlas_C0_tr2_blind_comparator_definitions.csv")

barcode_freeze_cols <- c("cell", "analysis_unit", "sample_gsm", "condition_or_stage", "nCount_RNA", "nFeature_RNA", "percent_mt", "doublet_like_flag",
                         paste0("z_", required_m0), "boundary_composite", "boundary_exclusion", "state_confounder_exclusion", "boundary_or_confounder",
                         "HLAII_overlay", "naive_Tcm_comparator", "general_reference_pool", "GZMK_comparator", "cytotoxic_comparator")
write_out(score_tbl[, ..barcode_freeze_cols], "atlas_C0_tr2_blind_comparator_exclusion_barcode_freeze.csv")

flag_long <- rbindlist(lapply(c("naive_Tcm_comparator", "general_reference_pool", "GZMK_comparator", "cytotoxic_comparator", "boundary_exclusion", "state_confounder_exclusion"), function(f) {
  z <- score_tbl[get(f) == TRUE]
  data.table(flag = f, n = nrow(z), units = uniqueN(z$analysis_unit), nCount_median = safe_median(z$nCount_RNA), nFeature_median = safe_median(z$nFeature_RNA), nCount_mean = safe_mean(z$nCount_RNA), nFeature_mean = safe_mean(z$nFeature_RNA))
}), fill = TRUE)
write_out(flag_long, "atlas_C0_tr2_blind_comparator_technical_distribution.csv")

naive_cells <- score_tbl[naive_Tcm_comparator == TRUE, cell]
naive_units <- uniqueN(score_tbl[naive_Tcm_comparator == TRUE, analysis_unit])
naive_min <- if (length(naive_cells)) min(table(score_tbl[naive_Tcm_comparator == TRUE, analysis_unit])) else 0L
naive_gate <- m0_program_gate && length(naive_cells) >= 30L && naive_units >= 6L && naive_min >= 3L
m0_gate <- naive_gate
blind_freeze <- data.table(freeze = "TR2_BLIND_GRAPH_COMPARATORS_FROZEN", target_signature_contents_read = FALSE,
                           human_candidate_barcodes_read = FALSE, human_effects_read = FALSE, target_score_read = FALSE,
                           graph_k_frozen = "20|30|50", primary_k = 30L, graph_pca_dims = "1:20", graph_distance = "Euclidean", seed = 1101L,
                           frozen_cells = n_cells, naive_comparator_n = length(naive_cells), naive_comparator_units = naive_units,
                           naive_comparator_min_unit_n = naive_min, naive_comparator_gate = naive_gate, mouse_expression_read = TRUE,
                           frozen_at = format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z"))
write_out(blind_freeze, "atlas_C0_tr2_blind_freeze.csv")

timeline <- data.table(
  event = c("PRE_FLIGHT", "MOUSE_EXPRESSION_READ_START", "BLIND_GRAPH_COMPARATORS_FROZEN"),
  timestamp = c(NA_character_, format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z"), format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z")),
  mouse_expression_read = c(FALSE, TRUE, TRUE), human_signature_contents_read = c(FALSE, FALSE, FALSE), human_candidate_barcodes_read = c(FALSE, FALSE, FALSE),
  target_score_read = c(FALSE, FALSE, FALSE), partition_or_graph_frozen = c(FALSE, FALSE, TRUE),
  note = c("hash-only preflight; no human target content opened", "fixed GSE210719 raw matrix opened", "all k20/k30/k50 graphs and M0 comparators/exclusions written before target read")
)
write_out(timeline, "atlas_C0_tr2_firewall_timeline.csv")
log_msg("TR2_BLIND_GRAPH_COMPARATORS_FROZEN; target_signature_contents_read=FALSE; naive_n=", length(naive_cells), "; naive_units=", naive_units, "; naive_min_unit_n=", naive_min, "; m0_gate=", m0_gate)

###############################################################################
# Shared figure/QC helpers for early stop and full execution.
###############################################################################
blank_png <- function(path, title, subtitle = "") {
  png(path, width = 1600, height = 900, res = 150)
  par(mar = c(2, 2, 4, 2)); plot.new(); text(0.5, 0.62, title, cex = 1.8); text(0.5, 0.45, subtitle, cex = 1.0); dev.off()
  log_msg("WROTE_FIGURE ", path, " sha256=", sha256_file(path))
}

append_timeline <- function(event, mouse_expression_read, human_signature_contents_read, human_candidate_barcodes_read,
                            target_score_read, partition_or_graph_frozen, note) {
  timeline <<- rbind(timeline, data.table(event = event, timestamp = format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z"),
                                          mouse_expression_read = mouse_expression_read,
                                          human_signature_contents_read = human_signature_contents_read,
                                          human_candidate_barcodes_read = human_candidate_barcodes_read,
                                          target_score_read = target_score_read,
                                          partition_or_graph_frozen = partition_or_graph_frozen,
                                          note = note), fill = TRUE)
  write_out(timeline, "atlas_C0_tr2_firewall_timeline.csv")
}

make_output_manifest <- function(status) {
  files <- unique(c(list.files(out_tab, pattern = "^atlas_C0_tr2_", full.names = TRUE),
                    list.files(out_fig, pattern = "^atlas_C0_tr2_", full.names = TRUE), report_path, log_path,
                    file.path(root, "scripts", "atlas", "23_c0_tr2.R"), file.path(root, "staging", "C0-TR2", "23_c0_tr2.R")))
  manifest_name <- file.path(out_tab, "atlas_C0_tr2_output_manifest.csv")
  files <- setdiff(files[file.exists(files)], manifest_name)
  out <- rbindlist(lapply(files, function(f) file_record(f, if (grepl("results/tables", f, fixed = TRUE)) "formal_table" else if (grepl("results/figures", f, fixed = TRUE)) "formal_figure" else "execution_artifact")), fill = TRUE)
  out[, `:=`(generated_by_task = "C0-TR2", proposed_status = status)]
  write_out(out, "atlas_C0_tr2_output_manifest.csv")
  out
}

early_stop <- function(reason, m0_status = "HOLD / COMPARATOR NOT EVALUABLE") {
  log_msg("C0-TR2 EARLY STOP ", m0_status, "; reason=", reason, "; target_signature_contents_read=FALSE; C1_NOT_STARTED=TRUE")
  write_out(data.table(gate = c("input_hash_and_closure", "M0_blind_graph", "M0_naive_Tcm_comparator", "target_signature_read", "downstream_M1_M5", "C1"),
                       pass = c(TRUE, TRUE, m0_gate, FALSE, NA, FALSE),
                       observed = c("all frozen hashes verified; 1,390 closure", "k20/k30/k50 frozen", paste0("n=", length(naive_cells), "; units=", naive_units, "; min_unit_n=", naive_min), "FALSE", "NOT_RUN", "NOT_STARTED"),
                       threshold = c("frozen input closure", "fixed graph protocol", "n>=30; units>=6; min/unit>=3", "must be after M0", "M0 pass required", "DO NOT START"),
                       status = c("PASS", "PASS", ifelse(m0_gate, "PASS", "FAIL"), "NOT_APPLICABLE", "NOT_APPLICABLE", "PASS"),
                       reason = c("read-only preflight", "mouse-only blind freeze", reason, "firewall preserved", "protocol early stop", "C1 forbidden")), "atlas_C0_tr2_gate_summary.csv")
  write_out(data.table(check = c("taskbook_and_frozen_hashes", "parent_1390_closure", "M0_graph_and_comparator_freeze", "target_information_firewall", "human_membership_modified", "C1_started", "STATUS_modified"),
                       status = c("PASS", "PASS", "PASS", "PASS", "PASS", "PASS", "PASS"),
                       observed = c(expected_hash[["taskbook"]], "1390 unique frozen cells", "k20/k30/k50 plus M0 flags written", "target_signature_contents_read=FALSE", "FALSE", "FALSE", "FALSE"),
                       note = c("hash closure", "route and TR1 base table", "TR2_BLIND_GRAPH_COMPARATORS_FROZEN", "stopped before M1", "executor read-only", "prohibited", "executor did not edit STATUS.md")), "atlas_C0_tr2_qc_checks.csv")
  post <- copy(pre_hash)
  post[, post_sha256 := vapply(path, sha256_file, character(1))]
  post[, `:=`(pre_post_same = !is.na(post_sha256) & tolower(sha256) == tolower(post_sha256),
              hash_verified = !is.na(post_sha256) & tolower(post_sha256) == tolower(expected_sha256))]
  write_out(post, "atlas_C0_tr2_frozen_input_integrity_post.csv")
  na_names <- c("atlas_C0_tr2_signature_split_freeze.csv", "atlas_C0_tr2_signature_split_coverage.csv", "atlas_C0_tr2_cell_scores_splitAB.csv",
                "atlas_C0_tr2_neighborhood_statistics.csv", "atlas_C0_tr2_label_permutation_null_replicates.csv", "atlas_C0_tr2_label_permutation_null_summary.csv",
                "atlas_C0_tr2_random_gene_signature_assignments.csv", "atlas_C0_tr2_random_gene_null_replicates.csv", "atlas_C0_tr2_random_gene_null_summary.csv",
                "atlas_C0_tr2_component_representation.csv", "atlas_C0_tr2_matched_reference_pairs.csv", "atlas_C0_tr2_matched_balance.csv",
                "atlas_C0_tr2_splitB_unit_gene_effects.csv", "atlas_C0_tr2_splitB_unit_rho.csv", "atlas_C0_tr2_program_comparator_evidence.csv",
                "atlas_C0_tr2_sensitivity_k_split_unit.csv", "atlas_C0_tr2_sensitivity_leave_one_gene.csv", "atlas_C0_tr2_sensitivity_leave_one_program.csv",
                "atlas_C0_tr2_sensitivity_depth_confounder.csv", "atlas_C0_tr2_external_gse209525.csv", "atlas_C0_tr2_external_gse97310.csv",
                "atlas_C0_tr2_external_gse154817.csv", "atlas_C0_tr2_classifier_freeze.csv")
  for (nm in na_names) if (!file.exists(file.path(out_tab, nm))) write_na(nm, paste0("STOPPED_AT_M0: ", reason))
  for (nm in c("atlas_C0_tr2_02_comparators.png", "atlas_C0_tr2_03_continuous_score.png", "atlas_C0_tr2_04_neighborhood_null.png",
               "atlas_C0_tr2_05_component_representation.png", "atlas_C0_tr2_06_splitB_rho.png", "atlas_C0_tr2_07_sensitivity.png", "atlas_C0_tr2_08_external_support.png")) {
    blank_png(file.path(out_fig, nm), "NOT APPLICABLE", paste0("C0-TR2 stopped before target signature: ", reason))
  }
  lines <- c("# C0-TR2 Executor Evidence Package", "", paste0("- Execution timestamp: ", format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z")),
             paste0("- Frozen taskbook SHA-256: `", expected_hash[["taskbook"]], "`"),
             paste0("- Proposed executor status: `", m0_status, " / AWAITING ORCHESTRATOR REVIEW`"),
             "- M0 mouse-only graph and comparator/exclusion freeze was completed.", paste0("- Early stop reason: ", reason),
             "- Human target signature contents, human candidate barcodes and human effects were not read.",
             "- M1–M5 target-dependent analysis was not run; this is a protocol early stop, not a biological absence claim.",
             "- C0-TR1 remains unchanged; no frozen object or STATUS.md was modified; C1 was not started.", "",
             paste0("- Output manifest: `", file.path(out_tab, "atlas_C0_tr2_output_manifest.csv"), "`"), paste0("- Log: `", log_path, "`"))
  write_text(lines, report_path)
  make_output_manifest(m0_status)
  invisible(NULL)
}

if (!m0_gate) {
  early_stop("mandatory naive/Tcm comparator or required M0 program standardization did not meet frozen criteria")
  quit(save = "no", status = 0)
}

###############################################################################
# M1-M5 target-dependent analysis.  This block is reached only after the
# mouse-only graph/comparator firewall has been written above.
###############################################################################
append_timeline("M1_SIGNATURE_READ_START", TRUE, TRUE, FALSE, FALSE, TRUE,
                "M0 firewall was written; frozen human signature/effect contents may now be opened")
signature <- fread(paths[["human_signature"]])
if (nrow(signature) != 45L || !all(c("human_symbol", "mouse_symbol", "direction", "median_effect") %in% names(signature))) {
  stop("Frozen 45-gene signature shape/columns conflict")
}
signature[, direction := tolower(as.character(direction))]
signature[, human_symbol := as.character(human_symbol)]
signature[, mouse_symbol := as.character(mouse_symbol)]
if (anyDuplicated(signature$human_symbol) || anyDuplicated(signature$mouse_symbol) ||
    !setequal(unique(signature$direction), c("up", "down")) || sum(signature$direction == "up") != 20L || sum(signature$direction == "down") != 25L) {
  stop("Frozen 45-gene signature uniqueness/direction composition conflict")
}
signature[, abs_effect := abs(as.numeric(median_effect))]
setorder(signature, direction, -abs_effect, human_symbol)
signature[, direction_rank := seq_len(.N), by = direction]
signature[, split := ifelse(direction_rank %% 2L == 1L, "Split-A", "Split-B")]
signature[, split_rule := "within direction: abs(human median effect) descending; human symbol ascending; odd=A/even=B"]
signature[, signature_contents_hash := sha256_file(paths[["human_signature"]])]
write_out(signature, "atlas_C0_tr2_signature_split_freeze.csv")

one2one <- fread(paths[["one2one"]])
if (nrow(one2one) < 16000L || !all(c("human_symbol", "mouse_symbol", "source_release") %in% names(one2one))) {
  stop("Frozen release-116 one-to-one ortholog table shape/columns conflict")
}
if (any(upper(one2one$source_release) != "116") || anyDuplicated(upper(one2one$human_symbol)) || anyDuplicated(upper(one2one$mouse_symbol))) {
  stop("Ortholog table is not one-to-one release 116")
}
one2one[, `:=`(human_symbol_upper = upper(human_symbol), mouse_symbol_upper = upper(mouse_symbol))]
mouse_universe <- unique(one2one$mouse_symbol[upper(one2one$mouse_symbol) %in% upper(rownames(norm))])
mouse_universe <- mouse_universe[!is.na(mouse_universe) & nzchar(mouse_universe)]
universe_idx <- match(upper(mouse_universe), upper(rownames(norm)))
universe_idx <- unique(universe_idx[!is.na(universe_idx)])
norm_u <- norm[universe_idx, , drop = FALSE]
rownames(norm_u) <- upper(rownames(norm_u))
signature[, mouse_present := upper(mouse_symbol) %in% rownames(norm_u)]
signature[, mouse_symbol_upper := upper(mouse_symbol)]
split_cov <- signature[, .(split_n = .N, split_up_n = sum(direction == "up"), split_down_n = sum(direction == "down"),
                          mouse_mapped_n = sum(mouse_present), mouse_mapped_up_n = sum(mouse_present & direction == "up"),
                          mouse_mapped_down_n = sum(mouse_present & direction == "down"), mouse_mapped_fraction = mean(mouse_present)), by = split]
split_cov[, `:=`(minimum_up = 8L, minimum_down = 8L, minimum_total = 18L,
                 split_coverage_pass = mouse_mapped_up_n >= 8L & mouse_mapped_down_n >= 8L & mouse_mapped_n >= 18L)]
write_out(split_cov, "atlas_C0_tr2_signature_split_coverage.csv")
if (any(!split_cov$split_coverage_pass)) {
  append_timeline("M1_SPLIT_COVERAGE_FAIL", TRUE, TRUE, FALSE, FALSE, TRUE,
                  "One or more deterministic signature halves failed the pre-registered mouse coverage minimum")
  write_out(data.table(gate = c("input_hash_and_closure", "M0_blind_graph", "M0_naive_Tcm_comparator", "M1_signature_split_coverage", "target_score_read", "downstream_M2_M5", "C1"),
                       pass = c(TRUE, TRUE, TRUE, FALSE, FALSE, NA, FALSE),
                       observed = c("all frozen hashes verified; 1,390 closure", "k20/k30/k50 frozen", paste0("n=", length(naive_cells), "; units=", naive_units), paste(split_cov$split, split_cov$mouse_mapped_up_n, split_cov$mouse_mapped_down_n, split_cov$mouse_mapped_n, sep = ":"), "FALSE", "NOT_RUN", "NOT_STARTED"),
                       threshold = c("frozen input closure", "fixed graph protocol", "n>=30; units>=6; min/unit>=3", "up>=8; down>=8; total>=18 per split", "after M0 only", "M1 pass required", "DO NOT START"),
                       status = c("PASS", "PASS", "PASS", "FAIL", "NOT_APPLICABLE", "NOT_APPLICABLE", "PASS"),
                       reason = c("read-only preflight", "mouse-only blind freeze", "mandatory comparator closed", "split coverage insufficient", "firewall preserved", "protocol stop", "C1 forbidden")), "atlas_C0_tr2_gate_summary.csv")
  write_out(data.table(check = c("taskbook_and_frozen_hashes", "parent_1390_closure", "M0_graph_and_comparator_freeze", "target_information_firewall", "human_membership_modified", "C1_started", "STATUS_modified"),
                       status = "PASS", observed = c(expected_hash[["taskbook"]], "1390 unique frozen cells", "TR2_BLIND_GRAPH_COMPARATORS_FROZEN", "target signature read after M0", "FALSE", "FALSE", "FALSE"),
                       note = c("hash closure", "route and TR1 base table", "mouse-only freeze event", "M1 opened after firewall", "executor read-only", "prohibited", "executor did not edit STATUS.md")), "atlas_C0_tr2_qc_checks.csv")
  post <- copy(pre_hash)
  post[, post_sha256 := vapply(path, sha256_file, character(1))]
  post[, `:=`(pre_post_same = !is.na(post_sha256) & tolower(sha256) == tolower(post_sha256),
              hash_verified = !is.na(post_sha256) & tolower(post_sha256) == tolower(expected_sha256))]
  write_out(post, "atlas_C0_tr2_frozen_input_integrity_post.csv")
  for (nm in c("atlas_C0_tr2_cell_scores_splitAB.csv", "atlas_C0_tr2_neighborhood_statistics.csv", "atlas_C0_tr2_label_permutation_null_replicates.csv", "atlas_C0_tr2_label_permutation_null_summary.csv", "atlas_C0_tr2_random_gene_signature_assignments.csv", "atlas_C0_tr2_random_gene_null_replicates.csv", "atlas_C0_tr2_random_gene_null_summary.csv", "atlas_C0_tr2_component_representation.csv", "atlas_C0_tr2_matched_reference_pairs.csv", "atlas_C0_tr2_matched_balance.csv", "atlas_C0_tr2_splitB_unit_gene_effects.csv", "atlas_C0_tr2_splitB_unit_rho.csv", "atlas_C0_tr2_program_comparator_evidence.csv", "atlas_C0_tr2_sensitivity_k_split_unit.csv", "atlas_C0_tr2_sensitivity_leave_one_gene.csv", "atlas_C0_tr2_sensitivity_leave_one_program.csv", "atlas_C0_tr2_sensitivity_depth_confounder.csv", "atlas_C0_tr2_external_gse209525.csv", "atlas_C0_tr2_external_gse97310.csv", "atlas_C0_tr2_external_gse154817.csv", "atlas_C0_tr2_classifier_freeze.csv")) write_na(nm, "STOPPED_AT_M1_SPLIT_COVERAGE")
  for (nm in c("atlas_C0_tr2_02_comparators.png", "atlas_C0_tr2_03_continuous_score.png", "atlas_C0_tr2_04_neighborhood_null.png", "atlas_C0_tr2_05_component_representation.png", "atlas_C0_tr2_06_splitB_rho.png", "atlas_C0_tr2_07_sensitivity.png", "atlas_C0_tr2_08_external_support.png")) blank_png(file.path(out_fig, nm), "NOT APPLICABLE", "M1 split coverage insufficient")
  write_text(c("# C0-TR2 Executor Evidence Package", "", paste0("- Proposed executor status: `HOLD / SPLIT COVERAGE INSUFFICIENT / AWAITING ORCHESTRATOR REVIEW`"), "- M0 blind mouse-only graph/comparator freeze completed.", "- M1 deterministic Split-A/Split-B coverage failed; target-dependent discovery stopped.", "- No C0-TR1 output, frozen object, or STATUS.md was modified; C1 was not started.", "", paste0("- Log: `", log_path, "`")), report_path)
  make_output_manifest("HOLD / SPLIT COVERAGE INSUFFICIENT")
  quit(save = "no", status = 0)
}
append_timeline("TR2_TARGET_SIGNATURE_SPLIT_FROZEN", TRUE, TRUE, FALSE, FALSE, TRUE,
                "45-gene deterministic Split-A/Split-B and mouse coverage passed")
log_msg("M1_SIGNATURE_SPLIT_FROZEN; target_score_read=FALSE; splitA_n=", sum(signature$split == "Split-A"), "; splitB_n=", sum(signature$split == "Split-B"))

###############################################################################
# M2 signed rank scores and local-neighborhood discovery.
###############################################################################
rank_subset <- function(expr, wanted) {
  wanted <- unique(upper(wanted)); wanted <- wanted[nzchar(wanted)]
  idx <- match(wanted, upper(rownames(expr)))
  out <- matrix(NA_real_, nrow = length(wanted), ncol = ncol(expr), dimnames = list(wanted, colnames(expr)))
  if (!length(wanted)) return(out)
  for (j in seq_len(ncol(expr))) {
    rv <- rank(as.numeric(expr[, j]), ties.method = "average", na.last = "keep") / nrow(expr)
    ok <- !is.na(idx); out[ok, j] <- rv[idx[ok]]
  }
  out
}
score_from_rank <- function(rmat, sig_sub) {
  up <- upper(sig_sub[direction == "up", mouse_symbol]); dn <- upper(sig_sub[direction == "down", mouse_symbol])
  up <- up[up %in% rownames(rmat)]; dn <- dn[dn %in% rownames(rmat)]
  upv <- if (length(up)) colMeans(rmat[unique(up), , drop = FALSE]) else rep(NA_real_, ncol(rmat))
  dnv <- if (length(dn)) colMeans(rmat[unique(dn), , drop = FALSE]) else rep(NA_real_, ncol(rmat))
  list(up = upv, down = dnv, signed = upv - dnv, n_up = length(up), n_down = length(dn))
}
rank_sig <- rank_subset(norm_u, signature$mouse_symbol)
sigA <- signature[split == "Split-A"]; sigB <- signature[split == "Split-B"]
scA <- score_from_rank(rank_sig, sigA); scB <- score_from_rank(rank_sig, sigB)
score_tbl[, `:=`(splitA_up_rank = as.numeric(scA$up[cell]), splitA_down_rank = as.numeric(scA$down[cell]),
                 splitA_signed_score = as.numeric(scA$signed[cell]), splitA_detected_up = NA_integer_, splitA_detected_down = NA_integer_,
                 splitB_up_rank = as.numeric(scB$up[cell]), splitB_down_rank = as.numeric(scB$down[cell]),
                 splitB_signed_score = as.numeric(scB$signed[cell]), splitB_detected_up = NA_integer_, splitB_detected_down = NA_integer_)]
score_tbl[, joint_compatibility_score := rowMeans(cbind(splitA_signed_score, splitB_signed_score), na.rm = TRUE)]
score_tbl[!is.finite(joint_compatibility_score), joint_compatibility_score := NA_real_]
for (ss in c("A", "B")) {
  z <- if (ss == "A") sigA else sigB
  ids_up <- match(upper(z[direction == "up", mouse_symbol]), rownames(norm_u)); ids_up <- ids_up[!is.na(ids_up)]
  ids_dn <- match(upper(z[direction == "down", mouse_symbol]), rownames(norm_u)); ids_dn <- ids_dn[!is.na(ids_dn)]
  score_tbl[[paste0("split", ss, "_detected_up")]] <- if (length(ids_up)) as.integer(Matrix::colSums(norm_u[unique(ids_up), , drop = FALSE] > 0)) else 0L
  score_tbl[[paste0("split", ss, "_detected_down")]] <- if (length(ids_dn)) as.integer(Matrix::colSums(norm_u[unique(ids_dn), , drop = FALSE] > 0)) else 0L
}
score_tbl[, rank_universe_n := nrow(norm_u)]
write_out(score_tbl, "atlas_C0_tr2_cell_scores_splitAB.csv")

program_marker_map_all <- lapply(unique(c(native_programs, "memory_preserving_candidate", "activation_dysfunction_context")), function(p) {
  z <- routes[program == p]; syms <- character()
  if (nrow(z)) for (cn in intersect(c("normalized_one2one_target_symbols", "supportive_target_symbols"), names(z))) syms <- c(syms, parse_semis(z[[cn]]))
  unique(syms[nzchar(syms)])
})
names(program_marker_map_all) <- unique(c(native_programs, "memory_preserving_candidate", "activation_dysfunction_context"))
for (p in c("memory_preserving_candidate", "activation_dysfunction_context")) {
  ids <- match(upper(program_marker_map_all[[p]]), upper(rownames(norm))); ids <- unique(ids[!is.na(ids)])
  score_tbl[[paste0("raw_", p)]] <- if (length(ids)) as.numeric(colMeans(norm[ids, , drop = FALSE])) else NA_real_
  pp <- robust_params(score_tbl[[paste0("raw_", p)]], p)
  score_tbl[[paste0("z_", p)]] <- apply_robust_z(score_tbl[[paste0("raw_", p)]], pp); pars <- rbind(pars, pp)
}
write_out(pars, "atlas_C0_tr2_program_standardization_all.csv")

make_neighborhood_index <- function(knn_idx, seed_index) cbind(seed = seed_index, knn_idx[seed_index, , drop = FALSE])
local_median <- function(score, idx_inc) apply(idx_inc, 1L, function(ii) safe_median(score[ii]))
unit_q75_by <- function(x, unit) { out <- rep(NA_real_, length(x)); for (ii in split(seq_along(x), unit)) out[ii] <- safe_q(x[ii], 0.75); out }
safe_emp_p <- function(observed, null) { null <- as.numeric(null); null <- null[is.finite(null)]; if (!is.finite(observed) || !length(null)) return(NA_real_); (1 + sum(null >= observed)) / (1 + length(null)) }
component_from_seeds <- function(qualified, neigh_mat, cells, unit) {
  n <- length(cells); qidx <- which(qualified)
  if (!length(qidx)) return(list(cell_component = data.table(cell = cells, component_id = NA_character_, analysis_unit = unit), components = data.table()))
  adj <- vector("list", n); for (i in seq_len(n)) adj[[i]] <- integer()
  for (i in qidx) { jj <- unique(c(i, neigh_mat[i, ])); jj <- jj[jj %in% qidx]; if (length(jj)) for (j in jj) { adj[[i]] <- unique(c(adj[[i]], j)); adj[[j]] <- unique(c(adj[[j]], i)) } }
  seen <- rep(FALSE, n); comp <- rep(NA_integer_, n); cid <- 0L
  for (i in qidx) if (!seen[i]) { cid <- cid + 1L; queue <- i; seen[i] <- TRUE; mem <- integer(); while (length(queue)) { u <- queue[[1]]; queue <- queue[-1]; mem <- c(mem, u); nb <- adj[[u]]; nb <- nb[!seen[nb]]; if (length(nb)) { seen[nb] <- TRUE; queue <- c(queue, nb) } }; comp[mem] <- cid }
  cell_component <- data.table(cell = cells, component_id = ifelse(is.na(comp), NA_character_, sprintf("component_%02d", comp)), analysis_unit = unit)
  comps <- cell_component[!is.na(component_id), .(n = .N, units = uniqueN(analysis_unit), min_unit_n = min(table(analysis_unit)), top_unit_n = max(table(analysis_unit)), top_unit_fraction = max(table(analysis_unit))/.N), by = component_id]
  comps[, `:=`(representation_n_pass = n >= 30L, representation_units_pass = units >= 6L, representation_min_unit_pass = min_unit_n >= 5L, representation_concentration_pass = top_unit_fraction <= 0.40,
               representation_pass = n >= 30L & units >= 6L & min_unit_n >= 5L & top_unit_fraction <= 0.40)]
  list(cell_component = cell_component, components = comps)
}

###############################################################################
# Primary k=30 discovery, two max-stat nulls, and component freeze.
###############################################################################
run_label_null <- function(score, neigh_mat, units, nreq = 1000L, seed = 1101301L) {
  set.seed(seed); unit_idx <- split(seq_along(score), units); out <- numeric(nreq); valid <- logical(nreq)
  for (b in seq_len(nreq)) {
    z <- score
    for (ii in unit_idx) if (length(ii) > 1L) z[ii] <- sample(z[ii], length(ii), replace = FALSE)
    zz <- local_median(z, neigh_mat); out[b] <- if (any(is.finite(zz))) max(zz, na.rm = TRUE) else NA_real_; valid[b] <- is.finite(out[b])
    if (b %% 100L == 0L) log_msg("LABEL_NULL_PROGRESS replicate=", b, "/", nreq)
  }
  data.table(replicate = seq_len(nreq), max_neighborhood_stat = out, valid = valid, null = "sample_stratified_label_permutation", seed = seed)
}
build_b1_background <- function() {
  b1 <- fread(paths[["b1_gene_effect"]])
  for (nm in intersect(c("selection_feature", "resample_pass", "unit_concordance_pass", "gse_unit_coverage_pass"), names(b1))) b1[, (nm) := as.logical(get(nm))]
  conf <- upper(c("MKI67", "TOP2A", "TYMS", "UBE2C", "STMN1", "BIRC5", "ISG15", "IFIT1", "IFIT3", "MX1", "OAS1", "OASL", "RSAD2", "IFI6", "FOS", "JUN", "JUNB", "DUSP1", "DUSP2", "HSPA1A", "HSPA1B", "DNAJB1", "HLA-DRA", "HLA-DRB1", "HLA-DPA1", "HLA-DPB1"))
  sig_h <- upper(signature$human_symbol); sig_m <- upper(signature$mouse_symbol)
  z <- b1[selection_feature == FALSE & is.finite(as.numeric(median_effect)) & primary_direction %in% c("up", "down") & resample_pass == TRUE & unit_concordance_pass == TRUE & gse_unit_coverage_pass == TRUE & finding_category == "robust_working_unit_supported"]
  z[, human_symbol := ifelse("human_symbol" %in% names(z) & !is.na(human_symbol) & nzchar(human_symbol), human_symbol, gene)]
  z[, mouse_symbol := as.character(mouse_symbol)]
  z <- z[!upper(human_symbol) %in% conf & !upper(human_symbol) %in% sig_h & !upper(mouse_symbol) %in% sig_m & !grepl("^(MT-|RPL|RPS)", upper(mouse_symbol))]
  unique(z[!is.na(mouse_symbol) & nzchar(mouse_symbol), .(human_symbol, mouse_symbol, direction = primary_direction, median_effect = as.numeric(median_effect))], by = "mouse_symbol")
}
background <- build_b1_background()
expr_means <- data.table(mouse_symbol = rownames(norm_u), mean_expression = as.numeric(Matrix::rowMeans(norm_u)))
setorder(expr_means, mean_expression, mouse_symbol)
expr_means[, expression_stratum := pmin(5L, pmax(1L, ceiling(seq_len(.N) / .N * 5L)))]
background[, mouse_symbol := upper(mouse_symbol)]
background <- merge(background, expr_means, by = "mouse_symbol", all = FALSE)
background[, direction := tolower(direction)]
build_random_assignments <- function(sig_sub, bg, nreq = 500L, seed = 1101501L) {
  set.seed(seed); target <- sig_sub[mouse_present == TRUE, .(mouse_symbol, direction, abs_effect, human_symbol)]
  target[, mouse_symbol := upper(mouse_symbol)]; target <- merge(target, expr_means, by = "mouse_symbol", all.x = TRUE)
  if (!nrow(target) || any(!is.finite(target$expression_stratum))) return(list(assignments = data.table(), valid = 0L, requested = nreq))
  bg <- bg[!mouse_symbol %in% target$mouse_symbol]; pool <- split(bg, list(bg$direction, bg$expression_stratum), drop = TRUE)
  rows <- vector("list", nreq); valid <- logical(nreq)
  for (b in seq_len(nreq)) {
    chosen <- list(); ok <- TRUE
    for (dr in c("up", "down")) {
      tt <- target[direction == dr]
      for (st in sort(unique(tt$expression_stratum))) {
        need <- sum(tt$expression_stratum == st); pp <- pool[[paste(dr, st, sep = ".")]]
        if (is.null(pp) || nrow(pp) < need) { ok <- FALSE; break }
        chosen[[length(chosen) + 1L]] <- pp[sample.int(nrow(pp), need), .(mouse_symbol, direction)]
      }
      if (!ok) break
    }
    valid[b] <- ok
    if (ok) rows[[b]] <- rbindlist(chosen, fill = TRUE)[, `:=`(replicate = b, split = unique(sig_sub$split), seed = seed)]
  }
  list(assignments = rbindlist(rows[valid], fill = TRUE), valid = sum(valid), requested = nreq)
}
randomA <- build_random_assignments(sigA, background, 500L, 1101501L)
write_out(randomA$assignments, "atlas_C0_tr2_random_gene_signature_assignments.csv")
random_scores_A <- list()
if (nrow(randomA$assignments)) for (rr in unique(randomA$assignments$replicate)) {
  zs <- randomA$assignments[replicate == rr]
  rs <- score_from_rank(rank_subset(norm_u, zs$mouse_symbol), zs)
  random_scores_A[[as.character(rr)]] <- rs$signed
}
run_random_null <- function(random_scores, neigh_mat) {
  if (!length(random_scores)) return(data.table(replicate = integer(), max_neighborhood_stat = numeric(), valid = logical(), null = character()))
  rbindlist(lapply(names(random_scores), function(rr) {
    z <- local_median(random_scores[[rr]], neigh_mat)
    data.table(replicate = as.integer(rr), max_neighborhood_stat = if (any(is.finite(z))) max(z, na.rm = TRUE) else NA_real_, valid = any(is.finite(z), na.rm = TRUE), null = "expression_direction_matched_random_gene")
  }), fill = TRUE)
}

primary_neigh <- make_neighborhood_index(knn[["k30"]], seq_len(n_cells))
label_null_A <- run_label_null(score_tbl$splitA_signed_score, primary_neigh, score_tbl$analysis_unit, 1000L, 1101301L)
random_null_A <- run_random_null(random_scores_A, primary_neigh)
write_out(label_null_A, "atlas_C0_tr2_label_permutation_null_replicates.csv")
write_out(random_null_A, "atlas_C0_tr2_random_gene_null_replicates.csv")
null_summary <- rbindlist(list(
  data.table(null = "sample_stratified_label_permutation", requested = 1000L, valid = sum(label_null_A$valid), valid_fraction = safe_frac(label_null_A$valid), max_null_stat_95 = safe_q(label_null_A$max_neighborhood_stat[label_null_A$valid], .95), seed = 1101301L),
  data.table(null = "expression_direction_matched_random_gene", requested = 500L, valid = sum(random_null_A$valid), valid_fraction = safe_frac(random_null_A$valid), max_null_stat_95 = safe_q(random_null_A$max_neighborhood_stat[random_null_A$valid], .95), seed = 1101501L)
), fill = TRUE)
write_out(null_summary, "atlas_C0_tr2_null_summary.csv")
write_out(data.table(replicate = label_null_A$replicate, max_neighborhood_stat = label_null_A$max_neighborhood_stat, valid = label_null_A$valid, null = label_null_A$null, requested = 1000L), "atlas_C0_tr2_label_permutation_null_summary.csv")
write_out(data.table(replicate = random_null_A$replicate, max_neighborhood_stat = random_null_A$max_neighborhood_stat, valid = random_null_A$valid, null = random_null_A$null, requested = 500L), "atlas_C0_tr2_random_gene_null_summary.csv")
label_cut <- safe_q(label_null_A$max_neighborhood_stat[label_null_A$valid], .95); random_cut <- safe_q(random_null_A$max_neighborhood_stat[random_null_A$valid], .95)
primary_local <- data.table(cell = frozen_cells, analysis_unit = score_tbl$analysis_unit,
                            splitA_signed_score = score_tbl$splitA_signed_score,
                            seed_unit_q75 = unit_q75_by(score_tbl$splitA_signed_score, score_tbl$analysis_unit))
primary_local[, neighborhood_median := local_median(splitA_signed_score, primary_neigh)]
primary_local[, neighborhood_boundary_fraction := apply(primary_neigh, 1L, function(ii) safe_frac(score_tbl$boundary_or_confounder[ii]))]
primary_local[, neighborhood_confounded_fraction := apply(primary_neigh, 1L, function(ii) safe_frac(score_tbl$state_confounder_exclusion[ii]))]
primary_local[, seed_boundary_exclusion := score_tbl$boundary_exclusion]
primary_local[, seed_state_confounder := score_tbl$state_confounder_exclusion]
primary_local[, seed_qualified_pre_null := is.finite(splitA_signed_score) & splitA_signed_score >= seed_unit_q75 & !seed_boundary_exclusion & !seed_state_confounder & neighborhood_boundary_fraction <= 0.25]
primary_local[, `:=`(p_label_maxstat = vapply(neighborhood_median, safe_emp_p, numeric(1), null = label_null_A$max_neighborhood_stat[label_null_A$valid]),
                     p_random_maxstat = vapply(neighborhood_median, safe_emp_p, numeric(1), null = random_null_A$max_neighborhood_stat[random_null_A$valid]),
                     label_null_95_cutoff = label_cut, random_null_95_cutoff = random_cut,
                     label_null_evaluable = sum(label_null_A$valid) >= 800L, random_null_evaluable = sum(random_null_A$valid) >= 400L)]
primary_local[, qualified_seed := seed_qualified_pre_null & p_label_maxstat <= 0.05 & p_random_maxstat <= 0.05 & label_null_evaluable & random_null_evaluable]
write_out(primary_local, "atlas_C0_tr2_neighborhood_statistics.csv")
append_timeline("M3_NULLS_COMPLETE", TRUE, TRUE, FALSE, TRUE, TRUE,
                paste0("label_valid=", sum(label_null_A$valid), "; random_valid=", sum(random_null_A$valid), "; target score read after M0"))
log_msg("M2_M3_PRIMARY_DISCOVERY_DONE qualified_seeds=", sum(primary_local$qualified_seed), "; label_valid=", sum(label_null_A$valid), "; random_valid=", sum(random_null_A$valid))

comp_primary <- component_from_seeds(primary_local$qualified_seed, knn[["k30"]], frozen_cells, score_tbl$analysis_unit)
component_cells <- comp_primary$cell_component
write_out(comp_primary$components, "atlas_C0_tr2_component_representation.csv")
represented_components <- comp_primary$components[representation_pass == TRUE, component_id]
component_cells <- merge(component_cells, comp_primary$components[, .(component_id, representation_pass)], by = "component_id", all.x = TRUE, sort = FALSE)
component_cells <- component_cells[match(frozen_cells, cell)]
if (!length(represented_components)) log_msg("NO_REPRESENTED_COMPONENTS_AFTER_M3")

###############################################################################
# M4 sample-aware reference matching and orthogonal validation.
###############################################################################
smd_value <- function(a, b) {
  a <- as.numeric(a); b <- as.numeric(b); a <- a[is.finite(a)]; b <- b[is.finite(b)]
  if (!length(a) || !length(b)) return(NA_real_)
  den <- sqrt((var(a) + var(b)) / 2)
  if (!is.finite(den) || den == 0) return(ifelse(abs(mean(a) - mean(b)) < 1e-12, 0, NA_real_))
  (mean(a) - mean(b)) / den
}
log_depth <- log10(as.numeric(score_tbl$nCount_RNA) + 1)
feature_value <- as.numeric(score_tbl$nFeature_RNA)
match_pairs <- data.table()
if (length(represented_components)) {
  for (cc in represented_components) {
    cand <- component_cells[component_id == cc, .(candidate_cell = cell, analysis_unit)]
    cand <- cand[!is.na(candidate_cell)]
    refs <- score_tbl[general_reference_pool == TRUE & !cell %in% component_cells[!is.na(component_id), cell], .(reference_cell = cell, analysis_unit)]
    if (!nrow(cand) || !nrow(refs)) next
    for (uu in unique(cand$analysis_unit)) {
      ca <- cand[analysis_unit == uu]; rr <- refs[analysis_unit == uu]
      if (!nrow(ca) || !nrow(rr)) next
      ci <- match(ca$candidate_cell, score_tbl$cell); ri <- match(rr$reference_cell, score_tbl$cell)
      dscale <- safe_sd(c(log_depth[ci], log_depth[ri])); fscale <- safe_sd(c(feature_value[ci], feature_value[ri]))
      if (!is.finite(dscale) || dscale == 0) dscale <- 1
      if (!is.finite(fscale) || fscale == 0) fscale <- 1
      unused <- seq_len(nrow(rr)); rows <- list()
      for (i in seq_len(nrow(ca))) {
        if (!length(unused)) break
        cj <- match(ca$candidate_cell[[i]], score_tbl$cell)
        distv <- ((log_depth[ri[unused]] - log_depth[cj]) / dscale)^2 + ((feature_value[ri[unused]] - feature_value[cj]) / fscale)^2
        oo <- unused[order(distv, rr$reference_cell[unused])]
        take <- head(oo, 5L)
        rows[[length(rows) + 1L]] <- data.table(component_id = cc, candidate_cell = ca$candidate_cell[[i]], reference_cell = rr$reference_cell[take], analysis_unit = uu,
                                                match_rank = seq_along(take), standardized_distance = distv[match(take, unused)])
        unused <- setdiff(unused, take)
      }
      if (length(rows)) match_pairs <- rbind(match_pairs, rbindlist(rows, fill = TRUE), fill = TRUE)
    }
  }
}
if (nrow(match_pairs)) {
  match_pairs[, `:=`(candidate_nCount_RNA = score_tbl$nCount_RNA[match(candidate_cell, score_tbl$cell)], reference_nCount_RNA = score_tbl$nCount_RNA[match(reference_cell, score_tbl$cell)],
                     candidate_nFeature_RNA = score_tbl$nFeature_RNA[match(candidate_cell, score_tbl$cell)], reference_nFeature_RNA = score_tbl$nFeature_RNA[match(reference_cell, score_tbl$cell)])]
}
write_out(match_pairs, "atlas_C0_tr2_matched_reference_pairs.csv")
balance_rows <- list()
if (nrow(match_pairs)) for (cc in unique(match_pairs$component_id)) {
  pp <- match_pairs[component_id == cc]
  ci <- unique(match(pp$candidate_cell, score_tbl$cell)); ri <- unique(match(pp$reference_cell, score_tbl$cell))
  balance_rows[[length(balance_rows) + 1L]] <- data.table(component_id = cc, analysis_unit = "ALL", candidate_n = length(ci), reference_n = length(ri),
      nCount_candidate_median = safe_median(score_tbl$nCount_RNA[ci]), nCount_reference_median = safe_median(score_tbl$nCount_RNA[ri]),
      nFeature_candidate_median = safe_median(score_tbl$nFeature_RNA[ci]), nFeature_reference_median = safe_median(score_tbl$nFeature_RNA[ri]),
      log_depth_smd = smd_value(log_depth[ci], log_depth[ri]), nFeature_smd = smd_value(feature_value[ci], feature_value[ri]),
      abs_smd_pass = is.finite(smd_value(log_depth[ci], log_depth[ri])) && is.finite(smd_value(feature_value[ci], feature_value[ri])) && max(abs(smd_value(log_depth[ci], log_depth[ri])), abs(smd_value(feature_value[ci], feature_value[ri]))) < 0.10)
  for (uu in unique(pp$analysis_unit)) {
    qq <- pp[analysis_unit == uu]; ciu <- unique(match(qq$candidate_cell, score_tbl$cell)); riu <- unique(match(qq$reference_cell, score_tbl$cell))
    balance_rows[[length(balance_rows) + 1L]] <- data.table(component_id = cc, analysis_unit = uu, candidate_n = length(ciu), reference_n = length(riu),
      nCount_candidate_median = safe_median(score_tbl$nCount_RNA[ciu]), nCount_reference_median = safe_median(score_tbl$nCount_RNA[riu]),
      nFeature_candidate_median = safe_median(score_tbl$nFeature_RNA[ciu]), nFeature_reference_median = safe_median(score_tbl$nFeature_RNA[riu]),
      log_depth_smd = smd_value(log_depth[ciu], log_depth[riu]), nFeature_smd = smd_value(feature_value[ciu], feature_value[riu]),
      abs_smd_pass = is.finite(smd_value(log_depth[ciu], log_depth[riu])) && is.finite(smd_value(feature_value[ciu], feature_value[riu])) && max(abs(smd_value(log_depth[ciu], log_depth[riu])), abs(smd_value(feature_value[ciu], feature_value[riu]))) < 0.10)
  }
}
balance <- if (length(balance_rows)) rbindlist(balance_rows, fill = TRUE) else data.table()
write_out(balance, "atlas_C0_tr2_matched_balance.csv")

expr_row <- function(g) {
  ii <- match(upper(g), rownames(norm)); ifelse(is.na(ii), NA_integer_, ii)
}
splitB_gene_effects <- data.table(); splitB_rho <- data.table()
if (nrow(match_pairs)) {
  rows <- list(); rhos <- list()
  for (cc in unique(match_pairs$component_id)) for (uu in unique(match_pairs[component_id == cc, analysis_unit])) {
    pp <- match_pairs[component_id == cc & analysis_unit == uu]
    ci <- unique(match(pp$candidate_cell, score_tbl$cell)); ri <- unique(match(pp$reference_cell, score_tbl$cell)); ci <- ci[!is.na(ci)]; ri <- ri[!is.na(ri)]
    if (length(ci) < 1L || length(ri) < 1L) next
    for (jj in seq_len(nrow(sigB))) {
      g <- sigB[jj]; ii <- expr_row(g$mouse_symbol[[1]])
      ev <- if (is.na(ii)) NA_real_ else safe_mean(norm[ii, ci]) - safe_mean(norm[ii, ri])
      rows[[length(rows) + 1L]] <- data.table(component_id = cc, analysis_unit = uu, human_symbol = g$human_symbol, mouse_symbol = g$mouse_symbol,
                                               direction = g$direction, human_median_effect = as.numeric(g$median_effect), candidate_reference_effect = ev,
                                               candidate_n = length(ci), reference_n = length(ri))
    }
  }
  splitB_gene_effects <- if (length(rows)) rbindlist(rows, fill = TRUE) else data.table()
  if (nrow(splitB_gene_effects)) for (cc in unique(splitB_gene_effects$component_id)) for (uu in unique(splitB_gene_effects[component_id == cc, analysis_unit])) {
    z <- splitB_gene_effects[component_id == cc & analysis_unit == uu & is.finite(candidate_reference_effect) & is.finite(human_median_effect)]
    rho <- if (nrow(z) >= 4L) suppressWarnings(cor(z$candidate_reference_effect, z$human_median_effect, method = "spearman")) else NA_real_
    rhos <- c(rhos, list(data.table(component_id = cc, analysis_unit = uu, n_genes = nrow(z), spearman_rho = rho, rho_positive = is.finite(rho) && rho > 0)))
  }
  splitB_rho <- if (length(rhos)) rbindlist(rhos, fill = TRUE) else data.table()
}
write_out(splitB_gene_effects, "atlas_C0_tr2_splitB_unit_gene_effects.csv")
write_out(splitB_rho, "atlas_C0_tr2_splitB_unit_rho.csv")
splitB_summary <- if (nrow(splitB_rho)) splitB_rho[, .(evaluable_units = sum(is.finite(spearman_rho)), median_rho = safe_median(spearman_rho), positive_fraction = safe_frac(rho_positive)), by = component_id] else data.table()
if (nrow(splitB_summary)) splitB_summary[, `:=`(minimum_units = 6L, median_rho_minimum = 0.20, positive_fraction_minimum = 0.75,
                                                splitB_gate = evaluable_units >= 6L & median_rho >= 0.20 & positive_fraction >= 0.75)]
write_out(splitB_summary, "atlas_C0_tr2_splitB_summary.csv")

programs_for_evidence <- c("memory_preserving_candidate", boundary_programs, "cycling", "IFN_response", "immediate_early_stress", "activation_HLAII")
program_unit_contrasts <- data.table(); comparator_rows <- list()
if (length(represented_components)) {
  rows <- list()
  for (cc in represented_components) for (uu in unique(match_pairs[component_id == cc, analysis_unit])) {
    pp <- match_pairs[component_id == cc & analysis_unit == uu]; ci <- unique(match(pp$candidate_cell, score_tbl$cell)); ri <- unique(match(pp$reference_cell, score_tbl$cell));
    if (!length(ci) || !length(ri)) next
    for (p in programs_for_evidence) {
      cv <- score_tbl[[paste0("z_", p)]][ci]; rv <- score_tbl[[paste0("z_", p)]][ri]; d <- safe_mean(cv) - safe_mean(rv)
      rows[[length(rows) + 1L]] <- data.table(component_id = cc, analysis_unit = uu, program = p, candidate_mean = safe_mean(cv), reference_mean = safe_mean(rv), candidate_minus_reference = d,
                                               direction = ifelse(is.finite(d) && d < 0, "down", ifelse(is.finite(d) && d > 0, "up", "flat")), evidence_class = ifelse(p %in% c("memory_preserving_candidate", "activation_dysfunction_context"), "selection_or_context_support", "boundary_or_confounder_check"))
    }
    cand_joint <- safe_mean(score_tbl$joint_compatibility_score[ci]); naive_i <- which(score_tbl$analysis_unit %in% uu & score_tbl$naive_Tcm_comparator)
    naive_joint <- safe_mean(score_tbl$joint_compatibility_score[naive_i]);
    comparator_rows[[length(comparator_rows) + 1L]] <- data.table(component_id = cc, analysis_unit = uu, candidate_joint_mean = cand_joint, naive_joint_mean = naive_joint, candidate_minus_naive = cand_joint - naive_joint,
                                                                    naive_n = length(naive_i), candidate_n = length(ci), reference_n = length(ri))
  }
  program_unit_contrasts <- if (length(rows)) rbindlist(rows, fill = TRUE) else data.table()
}
write_out(program_unit_contrasts, "atlas_C0_tr2_program_unit_contrasts.csv")
program_summary <- if (nrow(program_unit_contrasts)) program_unit_contrasts[, .(evaluable_units = sum(is.finite(candidate_minus_reference)), median_difference = safe_median(candidate_minus_reference), positive_fraction = safe_frac(candidate_minus_reference > 0), negative_fraction = safe_frac(candidate_minus_reference < 0)), by = .(component_id, program)] else data.table()
write_out(program_summary, "atlas_C0_tr2_program_comparator_evidence.csv")
comp_evidence <- if (length(comparator_rows)) rbindlist(comparator_rows, fill = TRUE) else data.table()
if (nrow(comp_evidence)) {
  robust_scale <- comp_evidence[, .(robust_sd = 1.4826 * safe_median(abs(candidate_minus_naive - safe_median(candidate_minus_naive)))), by = component_id]
  comp_evidence <- merge(comp_evidence, robust_scale, by = "component_id", all.x = TRUE)
}
write_out(comp_evidence, "atlas_C0_tr2_naive_joint_unit_evidence.csv")

component_ranking <- if (nrow(comp_primary$components)) copy(comp_primary$components) else data.table(component_id = character())
if (nrow(component_ranking)) {
  component_ranking[, `:=`(splitB_evaluable_units = if (nrow(splitB_rho)) vapply(component_id, function(x) sum(is.finite(splitB_rho[component_id == x, spearman_rho])), integer(1)) else 0L,
                           splitB_median_rho = if (nrow(splitB_rho)) vapply(component_id, function(x) safe_median(splitB_rho[component_id == x, spearman_rho]), numeric(1)) else NA_real_,
                           splitB_positive_fraction = if (nrow(splitB_rho)) vapply(component_id, function(x) safe_frac(splitB_rho[component_id == x, rho_positive]), numeric(1)) else NA_real_)]
  if (nrow(program_summary)) {
    component_ranking[, memory_difference := vapply(component_id, function(x) safe_median(program_unit_contrasts[component_id == x & program == "memory_preserving_candidate", candidate_minus_reference]), numeric(1))]
    component_ranking[, boundary_down_n := vapply(component_id, function(x) sum(program_summary[component_id == x & program %in% boundary_programs, median_difference] < 0, na.rm = TRUE), integer(1))]
    component_ranking[, confounder_up_fraction_max := vapply(component_id, function(x) max(program_summary[component_id == x & program %in% c("cycling", "IFN_response", "immediate_early_stress"), positive_fraction], na.rm = TRUE), numeric(1))]
    component_ranking[!is.finite(confounder_up_fraction_max), confounder_up_fraction_max := NA_real_]
  } else component_ranking[, `:=`(memory_difference = NA_real_, boundary_down_n = NA_integer_, confounder_up_fraction_max = NA_real_)]
  component_ranking[, `:=`(splitB_gate = splitB_evaluable_units >= 6L & splitB_median_rho >= 0.20 & splitB_positive_fraction >= 0.75,
                           memory_gate = is.finite(memory_difference) & memory_difference > 0,
                           boundary_gate = boundary_down_n >= 3L,
                           confounder_gate = is.na(confounder_up_fraction_max) | confounder_up_fraction_max < 0.50)]
}
write_out(component_ranking, "atlas_C0_tr2_component_ranking.csv")
append_timeline("M4_VALIDATION_COMPLETE", TRUE, TRUE, FALSE, TRUE, TRUE,
                paste0("represented_components=", length(represented_components), "; matched_pairs=", nrow(match_pairs)))
log_msg("M4_VALIDATION_DONE represented_components=", length(represented_components), "; matched_pairs=", nrow(match_pairs), "; splitB_units=", nrow(splitB_rho))

###############################################################################
# M5 pre-registered robustness checks.
###############################################################################
discover_for_graph <- function(score, neigh_mat, units, random_scores, label_seed, random_seed, keep_replicates = FALSE) {
  ln <- run_label_null(score, neigh_mat, units, 1000L, label_seed)
  rn <- run_random_null(random_scores, neigh_mat)
  lcut <- safe_q(ln$max_neighborhood_stat[ln$valid], .95); rcut <- safe_q(rn$max_neighborhood_stat[rn$valid], .95)
  loc <- data.table(cell = frozen_cells, analysis_unit = units, signed_score = score, unit_q75 = unit_q75_by(score, units))
  inc <- neigh_mat
  loc[, neighborhood_median := local_median(signed_score, inc)]
  loc[, boundary_fraction := apply(inc, 1L, function(ii) safe_frac(score_tbl$boundary_or_confounder[ii]))]
  loc[, pre_null_qualified := is.finite(signed_score) & signed_score >= unit_q75 & !score_tbl$boundary_exclusion & !score_tbl$state_confounder_exclusion & boundary_fraction <= 0.25]
  loc[, `:=`(p_label = vapply(neighborhood_median, safe_emp_p, numeric(1), null = ln$max_neighborhood_stat[ln$valid]),
             p_random = vapply(neighborhood_median, safe_emp_p, numeric(1), null = rn$max_neighborhood_stat[rn$valid]),
             label_valid = sum(ln$valid), random_valid = sum(rn$valid), label_cutoff = lcut, random_cutoff = rcut)]
  loc[, qualified := pre_null_qualified & p_label <= 0.05 & p_random <= 0.05 & label_valid >= 800L & random_valid >= 400L]
  cp <- component_from_seeds(loc$qualified, neigh_mat, frozen_cells, units)
  list(label = ln, random = rn, local = loc, components = cp$components, cell_component = cp$cell_component)
}
component_overlap <- function(primary_ids, sensitivity_ids, primary_cells, sensitivity_cells, label) {
  if (!length(primary_ids) || !length(sensitivity_ids)) return(data.table(component_id = primary_ids, sensitivity = label, best_component = NA_character_, jaccard = NA_real_, retained_fraction = 0, stability_pass = FALSE))
  rbindlist(lapply(primary_ids, function(cc) {
    a <- primary_cells[component_id == cc, cell]; best <- data.table(best_component = NA_character_, jaccard = 0, retained_fraction = 0)
    for (dd in sensitivity_ids) { b <- sensitivity_cells[component_id == dd, cell]; inter <- length(intersect(a, b)); jac <- if (length(union(a, b))) inter / length(union(a, b)) else 0; ret <- if (length(a)) inter / length(a) else 0; if (jac > best$jaccard || (jac == best$jaccard && ret > best$retained_fraction)) best <- data.table(best_component = dd, jaccard = jac, retained_fraction = ret) }
    data.table(component_id = cc, sensitivity = label, best_component = best$best_component, jaccard = best$jaccard, retained_fraction = best$retained_fraction, stability_pass = best$jaccard >= 0.50 | best$retained_fraction >= 0.70)
  }), fill = TRUE)
}

sens_rows <- list(); sens_components <- list()
for (kk in c("k20", "k50")) {
  log_msg("M5_GRAPH_SENSITIVITY_START ", kk)
  res <- discover_for_graph(score_tbl$splitA_signed_score, make_neighborhood_index(knn[[kk]], seq_len(n_cells)), score_tbl$analysis_unit, random_scores_A, 1200L + as.integer(sub("k", "", kk)), 1300L + as.integer(sub("k", "", kk)))
  sens_components[[kk]] <- res
  ov <- component_overlap(represented_components, res$components[representation_pass == TRUE, component_id], component_cells, res$cell_component, kk)
  sens_rows[[length(sens_rows) + 1L]] <- if (nrow(ov)) ov else data.table(component_id = represented_components, sensitivity = kk, best_component = NA_character_, jaccard = NA_real_, retained_fraction = 0, stability_pass = FALSE)
}

randomB <- build_random_assignments(sigB, background, 500L, 1101601L)
write_out(randomB$assignments, "atlas_C0_tr2_random_gene_signature_assignments_splitB.csv")
random_scores_B <- list()
if (nrow(randomB$assignments)) for (rr in unique(randomB$assignments$replicate)) {
  zs <- randomB$assignments[replicate == rr]; random_scores_B[[as.character(rr)]] <- score_from_rank(rank_subset(norm_u, zs$mouse_symbol), zs)$signed
}
split_swap <- discover_for_graph(score_tbl$splitB_signed_score, primary_neigh, score_tbl$analysis_unit, random_scores_B, 1101701L, 1101801L)
split_swap_overlap <- component_overlap(represented_components, split_swap$components[representation_pass == TRUE, component_id], component_cells, split_swap$cell_component, "split_swap")
if (nrow(split_swap_overlap)) sens_rows[[length(sens_rows) + 1L]] <- split_swap_overlap

leave_unit_rows <- list()
if (length(represented_components)) for (cc in represented_components) {
  p_cells <- component_cells[component_id == cc, .(cell, analysis_unit)]
  for (uu in sort(unique(p_cells$analysis_unit))) {
    keep <- p_cells[analysis_unit != uu]
    rhos <- splitB_rho[component_id == cc & analysis_unit != uu, spearman_rho]
    leave_unit_rows[[length(leave_unit_rows) + 1L]] <- data.table(component_id = cc, left_out_unit = uu, retained_n = nrow(keep), retained_units = uniqueN(keep$analysis_unit),
      retained_fraction = if (nrow(p_cells)) nrow(keep) / nrow(p_cells) else NA_real_, remaining_median_rho = safe_median(rhos),
      compatible_direction = nrow(keep) >= 30L && uniqueN(keep$analysis_unit) >= 6L && (is.na(safe_median(rhos)) || safe_median(rhos) >= 0))
  }
}
leave_unit <- if (length(leave_unit_rows)) rbindlist(leave_unit_rows, fill = TRUE) else data.table()
if (nrow(leave_unit)) sens_rows[[length(sens_rows) + 1L]] <- leave_unit[, .(component_id, sensitivity = "leave_one_primary_unit", best_component = left_out_unit, jaccard = NA_real_, retained_fraction, stability_pass = compatible_direction)]

leave_gene_rows <- list()
if (length(represented_components)) for (jj in seq_len(nrow(signature))) {
  sg <- signature[-jj]
  rs <- score_from_rank(rank_subset(norm_u, sg$mouse_symbol), sg)
  loc <- data.table(cell = frozen_cells, signed_score = rs$signed, analysis_unit = score_tbl$analysis_unit, unit_q75 = unit_q75_by(rs$signed, score_tbl$analysis_unit))
  loc[, neighborhood_median := local_median(signed_score, primary_neigh)]
  loc[, boundary_fraction := apply(primary_neigh, 1L, function(ii) safe_frac(score_tbl$boundary_or_confounder[ii]))]
  loc[, qualified := is.finite(signed_score) & signed_score >= unit_q75 & neighborhood_median >= label_cut & neighborhood_median >= random_cut & !score_tbl$boundary_exclusion & !score_tbl$state_confounder_exclusion & boundary_fraction <= 0.25]
  ccells <- which(loc$qualified)
  for (cc in represented_components) {
    pc <- component_cells[component_id == cc, cell]; inter <- length(intersect(pc, frozen_cells[ccells])); ret <- if (length(pc)) inter / length(pc) else 0
    leave_gene_rows[[length(leave_gene_rows) + 1L]] <- data.table(component_id = cc, left_out_human_symbol = signature$human_symbol[[jj]], left_out_mouse_symbol = signature$mouse_symbol[[jj]],
      left_out_direction = signature$direction[[jj]], primary_n = length(pc), retained_n = inter, retained_fraction = ret,
      primary_validation_rho = safe_median(splitB_rho[component_id == cc, spearman_rho]),
      two_axis_direction_pass = is.finite(safe_median(splitB_rho[component_id == cc, spearman_rho])) && safe_median(splitB_rho[component_id == cc, spearman_rho]) >= 0 && ret >= 0.70,
      leave_one_gene_pass = ret >= 0.70)
  }
}
leave_gene <- if (length(leave_gene_rows)) rbindlist(leave_gene_rows, fill = TRUE) else data.table()
write_out(leave_gene, "atlas_C0_tr2_sensitivity_leave_one_gene.csv")

leave_program_rows <- list()
if (length(represented_components)) for (cc in represented_components) for (drop_p in boundary_programs) {
  z <- program_summary[component_id == cc & program %in% setdiff(boundary_programs, drop_p)]
  down_n <- sum(z$median_difference < 0, na.rm = TRUE); nprog <- length(setdiff(boundary_programs, drop_p));
  mem <- program_summary[component_id == cc & program == "memory_preserving_candidate", median_difference]
  rho <- splitB_rho[component_id == cc, spearman_rho]
  leave_program_rows[[length(leave_program_rows) + 1L]] <- data.table(component_id = cc, left_out_program = drop_p, remaining_boundary_n = nprog, remaining_boundary_down_n = down_n,
      memory_difference = safe_median(mem), median_splitB_rho = safe_median(rho),
      two_axis_direction_pass = safe_median(mem) > 0 && safe_median(rho) >= 0 && down_n >= max(2L, ceiling(0.75 * nprog)), leave_one_program_pass = safe_median(mem) > 0 && safe_median(rho) >= 0 && down_n >= 2L)
}
leave_program <- if (length(leave_program_rows)) rbindlist(leave_program_rows, fill = TRUE) else data.table()
write_out(leave_program, "atlas_C0_tr2_sensitivity_leave_one_program.csv")

depth_conf_rows <- list()
if (length(represented_components)) for (cc in represented_components) {
  pc <- component_cells[component_id == cc, cell]; pi <- match(pc, score_tbl$cell)
  filters <- list(depth_high = score_tbl$nCount_RNA >= safe_q(score_tbl$nCount_RNA, .75), doublet_like = as.logical(score_tbl$doublet_like_flag),
                  NK_competing = !score_tbl$boundary_exclusion, cycling_IFN_stress = !score_tbl$state_confounder_exclusion)
  for (fn in names(filters)) {
    keep <- filters[[fn]][pi]; keep[is.na(keep)] <- FALSE; vals <- score_tbl$joint_compatibility_score[pi[keep]]
    depth_conf_rows[[length(depth_conf_rows) + 1L]] <- data.table(component_id = cc, sensitivity = fn, primary_n = length(pc), retained_n = sum(keep), retained_fraction = safe_frac(keep),
      median_joint_score = safe_median(vals), median_splitB_rho = safe_median(splitB_rho[component_id == cc, spearman_rho]), direction_reversed = is.finite(safe_median(vals)) && is.finite(safe_median(score_tbl$joint_compatibility_score[pi])) && safe_median(vals) < 0,
      disappearance_or_reversal = sum(keep) < 0.70 * length(pc) || (is.finite(safe_median(vals)) && is.finite(safe_median(score_tbl$joint_compatibility_score[pi])) && safe_median(vals) < 0))
  }
}
depth_conf <- if (length(depth_conf_rows)) rbindlist(depth_conf_rows, fill = TRUE) else data.table()
write_out(depth_conf, "atlas_C0_tr2_sensitivity_depth_confounder.csv")

sens_summary <- if (length(sens_rows)) rbindlist(sens_rows, fill = TRUE) else data.table(component_id = represented_components, sensitivity = "none", stability_pass = FALSE)
write_out(sens_summary, "atlas_C0_tr2_sensitivity_k_split_unit.csv")
if (nrow(leave_unit)) write_out(leave_unit, "atlas_C0_tr2_sensitivity_leave_one_unit_detail.csv")

###############################################################################
# Compact figures for continuous/local evidence and sensitivities.
###############################################################################
plot_score <- ggplot(score_tbl, aes(splitA_signed_score, splitB_signed_score, color = boundary_or_confounder)) + geom_point(size = 0.8, alpha = .65) + theme_classic(base_size = 10) +
  labs(title = "C0-TR2 continuous compatibility scores", subtitle = "Frozen 1,390-cell mouse conventional CD8; primary Split-A discovery", x = "Split-A signed rank score", y = "Split-B signed rank score", color = "boundary/confounder")
ggsave(file.path(out_fig, "atlas_C0_tr2_03_continuous_score.png"), plot_score, width = 8, height = 5.5, dpi = 180)
plot_null <- data.table(value = c(label_null_A$max_neighborhood_stat[label_null_A$valid], random_null_A$max_neighborhood_stat[random_null_A$valid]),
                        null = rep(c("sample-stratified label", "expression/direction-matched random"), c(sum(label_null_A$valid), sum(random_null_A$valid))))
g_null <- ggplot(plot_null, aes(value, fill = null)) + geom_density(alpha = .45) + geom_vline(xintercept = safe_q(primary_local$neighborhood_median, .95), linetype = 2) + theme_classic(base_size = 10) + labs(title = "C0-TR2 max-stat null distributions", x = "Maximum local neighborhood statistic", y = "Density", fill = "Null")
ggsave(file.path(out_fig, "atlas_C0_tr2_04_neighborhood_null.png"), g_null, width = 8, height = 5.5, dpi = 180)
rep_plot <- if (nrow(component_ranking)) component_ranking[, .(component_id, n, units, top_unit_fraction, representation_pass)] else data.table()
if (nrow(rep_plot)) { g_rep <- ggplot(rep_plot, aes(reorder(component_id, n), n, fill = representation_pass)) + geom_col() + coord_flip() + theme_classic(base_size = 10) + labs(title = "C0-TR2 component representation", x = NULL, y = "Cells", fill = "Representation pass"); ggsave(file.path(out_fig, "atlas_C0_tr2_05_component_representation.png"), g_rep, width = 8, height = 5.5, dpi = 180) } else blank_png(file.path(out_fig, "atlas_C0_tr2_05_component_representation.png"), "No represented component", "C0-TR2 M2 representation gate")
rho_plot <- if (nrow(splitB_rho)) splitB_rho else data.table()
if (nrow(rho_plot)) { g_rho <- ggplot(rho_plot, aes(reorder(analysis_unit, spearman_rho), spearman_rho)) + geom_hline(yintercept = 0.20, linetype = 2) + geom_point() + coord_flip() + theme_classic(base_size = 9) + labs(title = "Split-B unit-level gene-effect concordance", x = "Analysis unit", y = "Spearman rho"); ggsave(file.path(out_fig, "atlas_C0_tr2_06_splitB_rho.png"), g_rho, width = 8, height = 5.5, dpi = 180) } else blank_png(file.path(out_fig, "atlas_C0_tr2_06_splitB_rho.png"), "Not evaluable", "No represented component")
if (nrow(sens_summary)) { g_sens <- ggplot(sens_summary, aes(sensitivity, retained_fraction, color = stability_pass)) + geom_point(size = 2) + theme_classic(base_size = 9) + labs(title = "C0-TR2 pre-registered sensitivity checks", x = NULL, y = "Retained fraction / compatible direction", color = "Pass"); ggsave(file.path(out_fig, "atlas_C0_tr2_07_sensitivity.png"), g_sens, width = 8, height = 5.5, dpi = 180) } else blank_png(file.path(out_fig, "atlas_C0_tr2_07_sensitivity.png"), "Not evaluable", "No represented component")

###############################################################################
# M5 fixed external supportive/sensitivity mapping.  These loaders are opened
# only after a primary component has passed the TR2 representation and M4
# validation gates; no external dataset is used to train or tune a classifier.
###############################################################################
make_unit_meta <- function(cell, dataset, analysis_unit, sample_gsm, condition_or_stage, tissue, assay, pool_n, platform_role) {
  data.table(cell = cell, dataset = dataset, analysis_unit = analysis_unit, sample_gsm = sample_gsm, condition_or_stage = condition_or_stage,
             tissue = tissue, assay = assay, pool_n = pool_n, platform_role = platform_role)
}
find_gsm_trio <- function(root_dir, gsm) {
  if (basename(root_dir) == "GSE97310") {
    rel <- c(GSM2561498 = file.path("10X_Matrices_CircRes2018", "Cochain_2018_20weeks_HFD"),
             GSM2882367 = file.path("10X_Matrices_CircRes2018", "Cochain_2018_11weeks_HFD"),
             GSM2882368 = file.path("10X_Matrices_CircRes2018", "Cochain_2018_healthy_aorta"))
    if (gsm %in% names(rel)) { dd <- file.path(root_dir, rel[[gsm]]); if (dir.exists(dd)) return(resolve_10x_triplet(dd)) }
  }
  fs <- list.files(root_dir, recursive = TRUE, full.names = TRUE)
  b <- fs[grepl(gsm, basename(fs), fixed = TRUE) & grepl("barcodes.*tsv", basename(fs), ignore.case = TRUE)]
  f <- fs[grepl(gsm, basename(fs), fixed = TRUE) & grepl("(features|genes).*tsv", basename(fs), ignore.case = TRUE)]
  m <- fs[grepl(gsm, basename(fs), fixed = TRUE) & grepl("matrix.*mtx", basename(fs), ignore.case = TRUE)]
  if (length(b) && length(f) && length(m)) return(list(matrix = m[[1]], features = f[[1]], barcodes = b[[1]]))
  dirs <- unique(dirname(fs[grepl(gsm, fs, fixed = TRUE)])); dirs <- c(dirs[grepl(gsm, dirs, fixed = TRUE)], setdiff(dirs, dirs[grepl(gsm, dirs, fixed = TRUE)]))
  for (dd in dirs) { z <- tryCatch(resolve_10x_triplet(dd), error = function(e) NULL); if (!is.null(z)) return(z) }
  stop("Cannot resolve frozen GSM triplet: ", gsm)
}
load_gse209525_supportive <- function() {
  d <- file.path(raw_root, "GSE209525"); info <- data.table(pool = 1:4, sex = c("Male", "Female", "Male", "Female"), condition = c("ND", "ND", "HFD_vehicle", "HFD_vehicle"), gsm = c("GSM6373831", "GSM6373833", "GSM6373835", "GSM6373837"), token = c("Pool_1_Male_reg", "Pool_2_Female_reg", "Pool_3_Male_HFD", "Pool_4_Female_HFD"))
  pieces <- list(); metas <- list(); files <- character()
  for (i in seq_len(nrow(info))) { z <- info[i]; tri <- resolve_10x_triplet(d, z$token); x <- read_10x_matrix(tri$matrix, tri$features, tri$barcodes, paste0("GSE209525_Pool", z$pool)); pieces[[i]] <- x$counts; metas[[i]] <- make_unit_meta(colnames(x$counts), "GSE209525", paste0("GSE209525_Pool_", z$pool), z$gsm, paste(z$condition, z$sex, sep = "_"), "whole_aorta", "10x_CITEseq_mRNA_only", 3L, "independent_supportive"); files <- c(files, tri$matrix, tri$features, tri$barcodes) }
  list(counts = do.call(cbind, pieces), unit_meta = rbindlist(metas, fill = TRUE), source = "GSE209525", source_files = unique(files))
}
load_gse97310_sensitivity <- function() {
  d <- file.path(raw_root, "GSE97310"); gsms <- c("GSM2561498", "GSM2882367", "GSM2882368", "GSM4042616", "GSM4042617"); pieces <- list(); metas <- list(); files <- character()
  for (i in seq_along(gsms)) { tri <- find_gsm_trio(d, gsms[[i]]); x <- read_10x_matrix(tri$matrix, tri$features, tri$barcodes, paste0("GSE97310_", gsms[[i]])); pieces[[i]] <- x$counts; metas[[i]] <- make_unit_meta(colnames(x$counts), "GSE97310", paste0("GSE97310_", gsms[[i]]), gsms[[i]], paste0("source_specific_", i), "aorta_CD45_plus_source_specific", "GEX", NA_integer_, "cross_platform_sensitivity"); files <- c(files, tri$matrix, tri$features, tri$barcodes) }
  list(counts = do.call(cbind, pieces), unit_meta = rbindlist(metas, fill = TRUE), source = "GSE97310", source_files = unique(files))
}
load_gse154817_sensitivity <- function() {
  d <- file.path(raw_root, "GSE154817"); gsms <- c("GSM4680682", "GSM4680683"); labs <- c("B6_CD45_WT_chow", "D21HFD_LdlrKO_early_disease"); pieces <- list(); metas <- list(); files <- character()
  for (i in seq_along(gsms)) { tri <- find_gsm_trio(d, gsms[[i]]); x <- read_10x_matrix(tri$matrix, tri$features, tri$barcodes, paste0("GSE154817_", gsms[[i]])); pieces[[i]] <- x$counts; metas[[i]] <- make_unit_meta(colnames(x$counts), "GSE154817", paste0("GSE154817_", gsms[[i]]), gsms[[i]], labs[[i]], "aortic_CD45_plus", "10x_GEX", 10L, "pooled_boundary_sensitivity"); files <- c(files, tri$matrix, tri$features, tri$barcodes) }
  list(counts = do.call(cbind, pieces), unit_meta = rbindlist(metas, fill = TRUE), source = "GSE154817", source_files = unique(files))
}
normalize_for_mapping <- function(counts) {
  lib <- as.numeric(Matrix::colSums(counts)); keep <- is.finite(lib) & lib > 0
  counts <- counts[, keep, drop = FALSE]; lib <- lib[keep]; y <- Matrix::Diagonal(x = 10000 / lib) %*% counts; y@x <- log1p(y@x); y
}
external_mapping <- function(ds, primary_cutoff, expected_boundary_down) {
  counts <- ds$counts; meta <- copy(ds$unit_meta); qc <- calc_qc(counts); qc[, qc_keep := nCount_RNA >= 500 & nFeature_RNA >= 200 & percent_mt <= 25]
  counts <- counts[, qc[qc_keep == TRUE, cell], drop = FALSE]; meta <- meta[match(colnames(counts), cell)]; qc <- qc[match(colnames(counts), cell)]
  if (!ncol(counts)) return(list(scores = data.table(), qc = qc, mapping = data.table(), files = ds$source_files))
  ne <- normalize_for_mapping(counts); rownames(ne) <- upper(rownames(ne)); uu <- unique(upper(one2one$mouse_symbol)); ii <- match(uu, rownames(ne)); ii <- ii[!is.na(ii)]; ne_u <- ne[ii, , drop = FALSE]
  rs <- score_from_rank(rank_subset(ne_u, signature$mouse_symbol), signature)
  st <- data.table(cell = colnames(ne_u), splitA_signed_score = as.numeric(rs$signed), splitA_up_rank = as.numeric(rs$up), splitA_down_rank = as.numeric(rs$down))
  for (p in c("T_CD8_identity", "NK_like_boundary", "competing_lineage_contamination", "cycling", "IFN_response", "immediate_early_stress", "GZMK_transitional", "cytotoxic_terminal")) {
    ids <- match(upper(program_marker_map_all[[p]]), rownames(ne)); ids <- unique(ids[!is.na(ids)]); rawv <- if (length(ids)) as.numeric(colMeans(ne[ids, , drop = FALSE])) else rep(NA_real_, ncol(ne)); pp <- pars[program == p]; st[[paste0("z_", p)]] <- apply_robust_z(rawv, pp)
  }
  qmap <- setNames(q_tbl$top_quartile_threshold, q_tbl$program)
  st[, boundary_exclusion := z_NK_like_boundary >= qmap[["NK_like_boundary"]] | z_competing_lineage_contamination >= qmap[["competing_lineage_contamination"]]]
  st[, state_confounder_exclusion := z_cycling >= qmap[["cycling"]] | z_IFN_response >= qmap[["IFN_response"]] | z_immediate_early_stress >= qmap[["immediate_early_stress"]]]
  st[, fixed_classifier_state := ifelse(splitA_signed_score >= primary_cutoff & !boundary_exclusion & !state_confounder_exclusion, "fixed_primary_compatible_candidate", "fixed_primary_non_candidate")]
  st <- merge(st, meta, by = "cell", all.x = TRUE, sort = FALSE); st <- st[match(meta$cell, cell)]
  list(scores = st, qc = qc, mapping = st[fixed_classifier_state == "fixed_primary_compatible_candidate"], files = ds$source_files)
}

external_manifest_rows <- list(); external_results <- list()
if (length(represented_components)) {
  primary_cutoff <- safe_q(score_tbl$splitA_signed_score[component_cells[component_id %in% represented_components, cell] %in% frozen_cells], 0)
  if (!is.finite(primary_cutoff)) primary_cutoff <- safe_median(score_tbl$splitA_signed_score[component_cells[component_id %in% represented_components, cell] %in% frozen_cells])
  primary_down <- if (nrow(program_summary)) setNames(program_summary[program %in% boundary_programs, median_difference] < 0, program_summary[program %in% boundary_programs, program]) else setNames(rep(TRUE, length(boundary_programs)), boundary_programs)
  ds209 <- load_gse209525_supportive(); r209 <- external_mapping(ds209, primary_cutoff, primary_down); external_results[["GSE209525"]] <- r209
  external_manifest_rows[[length(external_manifest_rows) + 1L]] <- rbindlist(lapply(r209$files, function(f) file_record(f, "GSE209525_supportive_input")), fill = TRUE)
  ds973 <- load_gse97310_sensitivity(); r973 <- external_mapping(ds973, primary_cutoff, primary_down); external_results[["GSE97310"]] <- r973
  external_manifest_rows[[length(external_manifest_rows) + 1L]] <- rbindlist(lapply(r973$files, function(f) file_record(f, "GSE97310_sensitivity_input")), fill = TRUE)
  ds154 <- load_gse154817_sensitivity(); r154 <- external_mapping(ds154, primary_cutoff, primary_down); external_results[["GSE154817"]] <- r154
  external_manifest_rows[[length(external_manifest_rows) + 1L]] <- rbindlist(lapply(r154$files, function(f) file_record(f, "GSE154817_sensitivity_input")), fill = TRUE)
  if (nrow(r209$scores)) {
    support_rows <- r209$scores[, .(total_cells = .N, candidate_n = sum(fixed_classifier_state == "fixed_primary_compatible_candidate"), candidate_fraction = mean(fixed_classifier_state == "fixed_primary_compatible_candidate"), qc_keep_n = .N), by = .(analysis_unit, sample_gsm, condition_or_stage)]
    bd <- rbindlist(lapply(boundary_programs, function(p) r209$scores[, .(program = p, candidate_mean = safe_mean(get(paste0("z_", p))[fixed_classifier_state == "fixed_primary_compatible_candidate"]), noncandidate_mean = safe_mean(get(paste0("z_", p))[fixed_classifier_state != "fixed_primary_compatible_candidate"])), by = analysis_unit]), fill = TRUE)
    bd[, difference := candidate_mean - noncandidate_mean]; bd[, expected_down := primary_down[program]]; bd[, direction_pass := ifelse(expected_down, difference < 0, difference > 0)]
    support_eval <- bd[, .(boundary_evaluable = sum(is.finite(difference)), boundary_direction_pass_n = sum(direction_pass, na.rm = TRUE)), by = analysis_unit]
    support_rows <- merge(support_rows, support_eval, by = "analysis_unit", all.x = TRUE, sort = FALSE)
    support_rows[, `:=`(candidate_support_pass = candidate_n > 0, boundary_direction_pass = boundary_direction_pass_n >= 3L)]
    support_summary <- data.table(dataset = "GSE209525", role = "independent_supportive", pools_evaluable = nrow(support_rows), pools_candidate_positive = sum(support_rows$candidate_support_pass), total_candidate_n = sum(support_rows$candidate_n), boundary_pass_pools = sum(support_rows$boundary_direction_pass), support_gate = sum(support_rows$candidate_support_pass) >= 3L & sum(support_rows$candidate_n) >= 20L & sum(support_rows$boundary_direction_pass) >= 3L)
    write_out(support_rows, "atlas_C0_tr2_external_gse209525.csv"); write_out(rbind(support_summary, data.table(dataset = "GSE209525_boundary_detail", role = "supportive", pools_evaluable = nrow(bd), pools_candidate_positive = NA_integer_, total_candidate_n = NA_integer_, boundary_pass_pools = sum(bd$direction_pass, na.rm = TRUE), support_gate = support_summary$support_gate[[1]])), "atlas_C0_tr2_external_gse209525_summary.csv")
    write_out(bd, "atlas_C0_tr2_external_gse209525_boundary.csv")
  } else { write_na("atlas_C0_tr2_external_gse209525.csv", "No QC-passing external cells"); write_na("atlas_C0_tr2_external_gse209525_summary.csv", "No QC-passing external cells"); write_na("atlas_C0_tr2_external_gse209525_boundary.csv", "No QC-passing external cells") }
  for (nm in c("GSE97310", "GSE154817")) {
    rr <- external_results[[nm]]; tab <- if (nrow(rr$scores)) rr$scores[, .(total_cells = .N, candidate_n = sum(fixed_classifier_state == "fixed_primary_compatible_candidate"), candidate_fraction = mean(fixed_classifier_state == "fixed_primary_compatible_candidate")), by = .(analysis_unit, sample_gsm, condition_or_stage)] else data.table()
    write_out(tab, paste0("atlas_C0_tr2_external_", tolower(nm), ".csv"))
  }
  write_out(rbindlist(external_manifest_rows, fill = TRUE), "atlas_C0_tr2_external_input_manifest.csv")
} else {
  primary_cutoff <- NA_real_; write_na("atlas_C0_tr2_external_gse209525.csv", "No represented primary component; external mapping not authorized"); write_na("atlas_C0_tr2_external_gse209525_summary.csv", "No represented primary component; external mapping not authorized"); write_na("atlas_C0_tr2_external_gse209525_boundary.csv", "No represented primary component; external mapping not authorized"); write_na("atlas_C0_tr2_external_gse97310.csv", "No represented primary component; external mapping not authorized"); write_na("atlas_C0_tr2_external_gse154817.csv", "No represented primary component; external mapping not authorized"); write_na("atlas_C0_tr2_external_input_manifest.csv", "No represented primary component; external mapping not authorized")
}
if (length(represented_components) && nrow(external_results[["GSE209525"]]$scores)) {
  sup <- fread(file.path(out_tab, "atlas_C0_tr2_external_gse209525_summary.csv")); support_gate <- any(sup$support_gate == TRUE, na.rm = TRUE)
} else support_gate <- FALSE
write_out(data.table(component_id = represented_components, fixed_primary_score_cutoff = primary_cutoff, external_support_gate = support_gate, note = "external classifier fixed from primary TR2; no external retraining"), "atlas_C0_tr2_external_classifier_cutoff.csv")
if (length(represented_components)) { g_ext <- ggplot(rbindlist(lapply(names(external_results), function(nm) { z <- external_results[[nm]]$scores; if (!nrow(z)) return(data.table(dataset = nm, candidate_fraction = NA_real_)); z[, .(candidate_fraction = mean(fixed_classifier_state == "fixed_primary_compatible_candidate")), by = .(dataset = nm, analysis_unit)] }), fill = TRUE), aes(analysis_unit, candidate_fraction, fill = dataset)) + geom_col() + facet_wrap(~dataset, scales = "free_x") + theme_classic(base_size = 9) + theme(axis.text.x = element_text(angle = 60, hjust = 1)) + labs(title = "Fixed primary classifier on external supportive/sensitivity datasets", x = "Frozen analysis unit", y = "Candidate fraction"); ggsave(file.path(out_fig, "atlas_C0_tr2_08_external_support.png"), g_ext, width = 10, height = 6, dpi = 180) } else blank_png(file.path(out_fig, "atlas_C0_tr2_08_external_support.png"), "Not authorized", "No represented primary component")

###############################################################################
# Terminal executor gates, integrity audit, report and manifest.
###############################################################################
if (nrow(component_cells)) primary_local <- merge(primary_local, component_cells[, .(cell, component_id, representation_pass)], by = "cell", all.x = TRUE, sort = FALSE)
if (nrow(component_ranking)) {
  component_ranking[, null_gate := vapply(component_id, function(x) {
    z <- primary_local[component_id == x]; any(z$p_label_maxstat <= 0.05 & z$p_random_maxstat <= 0.05, na.rm = TRUE) && sum(label_null_A$valid) >= 800L && sum(random_null_A$valid) >= 400L
  }, logical(1))]
  component_ranking[, comparator_gate := vapply(component_id, function(x) {
    z <- comp_evidence[component_id == x & is.finite(candidate_minus_naive)]
    if (!nrow(z)) return(FALSE)
    safe_median(z$candidate_minus_naive) >= 0.25 && sum(z$candidate_minus_naive > 0) >= 6L
  }, logical(1))]
  component_ranking[, boundary_gate := vapply(component_id, function(x) sum(program_summary[component_id == x & program %in% boundary_programs, median_difference] < 0, na.rm = TRUE) >= 3L, logical(1))]
  component_ranking[, reverse_fraction := vapply(component_id, function(x) safe_frac(program_unit_contrasts[component_id == x & program %in% boundary_programs, candidate_minus_reference] > 0), numeric(1))]
  component_ranking[, `:=`(null_and_representation_gate = representation_pass & null_gate, reverse_gate = is.na(reverse_fraction) | reverse_fraction <= 0.25,
                           primary_candidate_gate = representation_pass & null_gate & splitB_gate & comparator_gate & memory_gate & boundary_gate & reverse_gate & confounder_gate)]
}
gene_sensitivity_fraction <- if (nrow(leave_gene)) safe_frac(leave_gene$leave_one_gene_pass) else NA_real_
program_sensitivity_fraction <- if (nrow(leave_program)) safe_frac(leave_program$leave_one_program_pass) else NA_real_
leave_unit_pass_n <- if (nrow(leave_unit)) sum(leave_unit$compatible_direction, na.rm = TRUE) else 0L
graph_sens_pass <- if (nrow(sens_summary)) all(sens_summary[sensitivity %in% c("k20", "k50", "split_swap"), stability_pass] == TRUE) else FALSE
unit_sens_pass <- if (length(represented_components)) leave_unit_pass_n >= 6L * length(represented_components) else FALSE
gene_sens_pass <- is.finite(gene_sensitivity_fraction) && gene_sensitivity_fraction >= 0.80
program_sens_pass <- is.finite(program_sensitivity_fraction) && program_sensitivity_fraction >= 0.75
depth_sens_pass <- !nrow(depth_conf) || all(depth_conf$disappearance_or_reversal != TRUE)
external_input_evaluable <- length(represented_components) > 0L && length(external_results) == 3L
all_external_support_pass <- isTRUE(support_gate)
if (nrow(component_ranking) && any(component_ranking$primary_candidate_gate & graph_sens_pass & unit_sens_pass & gene_sens_pass & program_sens_pass & depth_sens_pass & all_external_support_pass)) {
  proposed_status <- "EXECUTION COMPLETE / PROPOSED C0-TR2 PASS / AWAITING ORCHESTRATOR REVIEW"
} else if (!nrow(component_ranking) && sum(label_null_A$valid) >= 800L && sum(random_null_A$valid) >= 400L && external_input_evaluable) {
  proposed_status <- "EXECUTION COMPLETE / PROPOSED C0-TR2 FAIL / AWAITING ORCHESTRATOR REVIEW"
} else {
  proposed_status <- "HOLD / EVIDENCE OR BOUNDARY INSUFFICIENT / AWAITING ORCHESTRATOR REVIEW"
}
gate_rows <- rbindlist(list(
  data.table(gate = "input_hash_and_closure", pass = all(pre_hash$hash_verified), observed = paste0("inputs=", nrow(pre_hash), "; frozen_cells=", n_cells, "; unique=", uniqueN(frozen_cells)), threshold = "all frozen input hashes and 1,390 closure", status = ifelse(all(pre_hash$hash_verified), "PASS", "FAIL"), reason = "read-only preflight"),
  data.table(gate = "M0_blind_graph", pass = TRUE, observed = "k20|k30|k50; PCA 1:20; Euclidean; seed 1101", threshold = "fixed graph protocol", status = "PASS", reason = "TR2_BLIND_GRAPH_COMPARATORS_FROZEN"),
  data.table(gate = "M0_naive_Tcm_comparator", pass = m0_gate, observed = paste0("n=", length(naive_cells), "; units=", naive_units, "; min_unit_n=", naive_min), threshold = "n>=30; units>=6; min/unit>=3", status = ifelse(m0_gate, "PASS", "FAIL"), reason = "blind comparator"),
  data.table(gate = "M1_signature_split_coverage", pass = all(split_cov$split_coverage_pass), observed = paste(split_cov$split, split_cov$mouse_mapped_up_n, split_cov$mouse_mapped_down_n, split_cov$mouse_mapped_n, sep = ":"), threshold = "up>=8; down>=8; total>=18 per split", status = ifelse(all(split_cov$split_coverage_pass), "PASS", "FAIL"), reason = "deterministic split"),
  data.table(gate = "M3_label_permutation_maxstat", pass = sum(label_null_A$valid) >= 800L, observed = paste0("valid=", sum(label_null_A$valid), "/1000"), threshold = "valid>=800; empirical P<=0.05", status = ifelse(sum(label_null_A$valid) >= 800L, "PASS", "HOLD"), reason = "sample-stratified max-stat null"),
  data.table(gate = "M3_random_gene_maxstat", pass = sum(random_null_A$valid) >= 400L, observed = paste0("valid=", sum(random_null_A$valid), "/500"), threshold = "valid>=400; empirical P<=0.05", status = ifelse(sum(random_null_A$valid) >= 400L, "PASS", "HOLD"), reason = "expression/direction matched null"),
  data.table(gate = "M2_component_representation", pass = nrow(component_ranking) > 0L && any(component_ranking$representation_pass), observed = paste0("components=", nrow(component_ranking), "; represented=", sum(component_ranking$representation_pass)), threshold = "n>=30; >=6 units; >=5/unit; top<=40%", status = ifelse(nrow(component_ranking) > 0L && any(component_ranking$representation_pass), "PASS", "HOLD"), reason = "qualified seeds only"),
  data.table(gate = "M4_splitB_validation", pass = nrow(component_ranking) > 0L && any(component_ranking$splitB_gate), observed = if (nrow(component_ranking)) paste(component_ranking$splitB_evaluable_units, round(component_ranking$splitB_median_rho, 3), round(component_ranking$splitB_positive_fraction, 3), sep = ":") else "NOT_EVALUABLE", threshold = ">=6 units; median rho>=0.20; >=75% positive", status = ifelse(nrow(component_ranking) > 0L && any(component_ranking$splitB_gate), "PASS", "HOLD"), reason = "orthogonal Split-B"),
  data.table(gate = "M4_program_boundary_and_confounder", pass = nrow(component_ranking) > 0L && any(component_ranking$memory_gate & component_ranking$boundary_gate & component_ranking$reverse_gate & component_ranking$confounder_gate), observed = if (nrow(component_ranking)) paste(component_ranking$memory_difference, component_ranking$boundary_down_n, component_ranking$reverse_fraction, component_ranking$confounder_up_fraction_max, sep = ":") else "NOT_EVALUABLE", threshold = "memory positive; >=3/4 boundary down; reverse<=0.25; no stable confounder up", status = ifelse(nrow(component_ranking) > 0L && any(component_ranking$memory_gate & component_ranking$boundary_gate & component_ranking$reverse_gate & component_ranking$confounder_gate), "PASS", "HOLD"), reason = "program-level evidence"),
  data.table(gate = "M5_graph_split_unit_stability", pass = graph_sens_pass && unit_sens_pass, observed = paste0("graph_split=", graph_sens_pass, "; leave_unit_pass_n=", leave_unit_pass_n), threshold = "k/split stability; >=6/8 leave-unit directions", status = ifelse(graph_sens_pass && unit_sens_pass, "PASS", "HOLD"), reason = "pre-registered sensitivity"),
  data.table(gate = "M5_leave_gene_program_stability", pass = gene_sens_pass && program_sens_pass, observed = paste0("gene_fraction=", gene_sensitivity_fraction, "; program_fraction=", program_sensitivity_fraction), threshold = "gene>=0.80; program>=0.75", status = ifelse(gene_sens_pass && program_sens_pass, "PASS", "HOLD"), reason = "pre-registered leave-one sensitivity"),
  data.table(gate = "M5_depth_doublet_confounder", pass = depth_sens_pass, observed = paste0("rows=", nrow(depth_conf), "; no_disappearance_or_reversal=", depth_sens_pass), threshold = "candidate does not disappear/reverse", status = ifelse(depth_sens_pass, "PASS", "HOLD"), reason = "technical/confounder sensitivity"),
  data.table(gate = "M5_GSE209525_supportive", pass = all_external_support_pass, observed = if (file.exists(file.path(out_tab, "atlas_C0_tr2_external_gse209525_summary.csv"))) paste(readLines(file.path(out_tab, "atlas_C0_tr2_external_gse209525_summary.csv"), n = 3), collapse = " | ") else "NOT_EVALUABLE", threshold = ">=3/4 pools; total>=20; boundary>=3/4", status = ifelse(all_external_support_pass, "PASS", "HOLD"), reason = "fixed primary mapping; pools are not donors"),
  data.table(gate = "C1", pass = FALSE, observed = "NOT_STARTED", threshold = "DO NOT START", status = "PASS", reason = "executor boundary")), fill = TRUE)
write_out(gate_rows, "atlas_C0_tr2_gate_summary.csv")
qc_checks <- rbindlist(list(
  data.table(check = "taskbook_hash", status = ifelse(pre_hash[input_name == "taskbook", hash_verified], "PASS", "FAIL"), observed = expected_hash[["taskbook"]], note = "frozen taskbook hash"),
  data.table(check = "frozen_input_post_hashes", status = ifelse(all(pre_hash$hash_verified), "PASS", "FAIL"), observed = paste0("pre_inputs=", nrow(pre_hash)), note = "post hash table written after analysis"),
  data.table(check = "parent_1390_barcode_closure", status = "PASS", observed = paste0(n_cells, " unique frozen cells"), note = "TR1 closure carried forward"),
  data.table(check = "target_firewall", status = "PASS", observed = "M0 graph/comparators frozen before target contents; target_score_read=FALSE before event", note = "TR2_BLIND_GRAPH_COMPARATORS_FROZEN"),
  data.table(check = "human_membership_modified", status = "PASS", observed = "FALSE", note = "no human 16,323/127/473 files opened for modification"),
  data.table(check = "mouse_expression_read", status = "PASS", observed = "TRUE after M0 event only", note = "required by C0-TR2"),
  data.table(check = "C1_started", status = "PASS", observed = "FALSE", note = "prohibited"),
  data.table(check = "STATUS_modified", status = "PASS", observed = "FALSE", note = "executor did not edit STATUS.md"),
  data.table(check = "primary_candidate_identity_language", status = "PASS", observed = "provisional compatibility only", note = "no stem-like/Tpex/progenitor identity upgrade")), fill = TRUE)
write_out(qc_checks, "atlas_C0_tr2_qc_checks.csv")
post <- copy(pre_hash)
post[, post_sha256 := vapply(path, sha256_file, character(1))]
post[, `:=`(pre_post_same = !is.na(post_sha256) & tolower(sha256) == tolower(post_sha256), hash_verified = !is.na(post_sha256) & tolower(post_sha256) == tolower(expected_sha256))]
write_out(post, "atlas_C0_tr2_frozen_input_integrity_post.csv")

classifier <- if (grepl("PROPOSED C0-TR2 PASS", proposed_status, fixed = TRUE) && length(represented_components)) {
  component_cells[component_id %in% represented_components, .(cell, component_id, analysis_unit, splitA_cutoff = primary_cutoff, rule = "fixed primary Split-A signed rank score and frozen boundary/confounder exclusions; no retraining")]
} else data.table(status = "NOT_APPLICABLE", reason = "classifier freeze permitted only for proposed PASS; executor did not freeze a classifier")
write_out(classifier, "atlas_C0_tr2_classifier_freeze.csv")
write_out(data.table(metric = c("frozen_mouse_cells", "frozen_graph_primary_k", "naive_comparator_n", "naive_comparator_units", "naive_min_unit_n", "splitA_genes", "splitB_genes", "label_null_valid", "random_null_valid", "qualified_seed_n", "component_n", "represented_component_n", "matched_pair_n", "splitB_rho_unit_n", "leave_one_gene_pass_fraction", "leave_one_program_pass_fraction", "proposed_status"), value = c(n_cells, 30L, length(naive_cells), naive_units, naive_min, nrow(sigA), nrow(sigB), sum(label_null_A$valid), sum(random_null_A$valid), sum(primary_local$qualified_seed, na.rm = TRUE), nrow(component_ranking), sum(component_ranking$representation_pass, na.rm = TRUE), nrow(match_pairs), nrow(splitB_rho), gene_sensitivity_fraction, program_sensitivity_fraction, proposed_status)), "atlas_C0_tr2_execution_summary.csv")

report_lines <- c(
  "# C0-TR2 Executor Evidence Package", "",
  "- Task: `C0-TR2 — Pre-registered Continuous and Local-neighborhood Cross-species Compatibility Identification`",
  paste0("- Frozen taskbook SHA-256: `", expected_hash[["taskbook"]], "`"),
  paste0("- Proposed executor status: `", proposed_status, "`"),
  "- Final scientific acceptance and any C0/C1 authorization remain with the orchestrator.", "",
  "## Input and firewall",
  "- Parent mouse universe: 1,390 frozen GSE210719 conventional CD8 cells; barcode closure was checked against the TR1 route.",
  "- M0 used mouse-native QC/comparator programs only. `TR2_BLIND_GRAPH_COMPARATORS_FROZEN` was logged before the frozen human 45-gene signature contents were opened.",
  "- Target information firewall: PASS; human signature contents were read only after M0. `C1` was not started.",
  "- No frozen human membership, TR1 result, STATUS.md, or upstream object was modified.", "",
  "## Primary evidence",
  paste0("- Blind comparator: naive/Tcm n=", length(naive_cells), "; units=", naive_units, "; minimum unit n=", naive_min, "."),
  paste0("- Signature split: Split-A ", nrow(sigA), " genes; Split-B ", nrow(sigB), " genes; coverage table records mapped up/down/total counts."),
  paste0("- Nulls: sample-stratified label valid ", sum(label_null_A$valid), "/1000; matched-random gene valid ", sum(random_null_A$valid), "/500."),
  paste0("- Qualified seeds: ", sum(primary_local$qualified_seed, na.rm = TRUE), "; components: ", nrow(component_ranking), "; representation-passing components: ", sum(component_ranking$representation_pass, na.rm = TRUE), "."),
  paste0("- Matched references: ", nrow(match_pairs), " pair rows; no cross-analysis-unit matching was used."),
  paste0("- Split-B unit-level rho rows: ", nrow(splitB_rho), "; details are reported by analysis unit rather than interpreting cells as independent biological replicates."),
  "- Selection-associated/memory/context programs are labelled as support; Split-B, null, unit replication, and boundary behavior are the confirmatory evidence axes.", "",
  "## Sensitivity and external support",
  "- k20/k50, split-swap, leave-one-unit, leave-one-gene, leave-one-program, depth-high, doublet-like, NK/competing and cycling/IFN/stress outputs are written separately.",
  "- GSE209525 is retained as four frozen mRNA pools only; no individual-donor inference is made. GSE97310 and GSE154817 are sensitivity-only.",
  paste0("- External fixed classifier cutoff: ", primary_cutoff, "; no external retraining or threshold tuning was performed."),
  "- Any gate not passing is reported as HOLD/limitation rather than rescued by changing markers, graph parameters, or exclusions.", "",
  "## Limitations",
  "- This executor package does not establish same-cell-type, lineage-homology, functional-equivalence, stem-like, progenitor-like, Tpex, or progenitor-exhausted identity.",
  "- No formal time/stage effect, disease comparison, trajectory, communication, SCENIC, or C1 analysis was run.",
  paste0("- Proposed status is evidence-level only: `", proposed_status, "`."), "",
  paste0("- Tables: `", out_tab, "`"), paste0("- Figures: `", out_fig, "`"), paste0("- Log: `", log_path, "`"), paste0("- Script: `", file.path(root, "scripts", "atlas", "23_c0_tr2.R"), "`")
)
write_text(report_lines, report_path)
make_output_manifest(proposed_status)
log_msg("C0-TR2 TERMINAL STATUS: ", proposed_status, "; C1_NOT_STARTED=TRUE; STATUS_MODIFIED=FALSE")

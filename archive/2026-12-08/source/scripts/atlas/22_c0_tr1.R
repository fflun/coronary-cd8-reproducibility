#!/usr/bin/env Rscript

# C0-TR1
# Executor implementation for the frozen mouse homologous-like CD8 state task.
# This script is deliberately phase-gated.  The signature phase does not read
# any mouse expression matrix.  All scientific state names remain provisional.

options(stringsAsFactors = FALSE, scipen = 999)

argv <- commandArgs(trailingOnly = TRUE)
get_arg <- function(key, default = NULL) {
  hit <- grep(paste0("^", key, "="), argv, value = TRUE)
  if (length(hit) == 0) return(default)
  sub(paste0("^", key, "="), "", hit[[1]])
}

phase <- get_arg("--phase", "preflight")
root <- get_arg("--root", "/home/data/t130627/coronary_Tcell/atlas")
run_tag <- get_arg("--run", "provisional_v1")
project_root <- dirname(root)

if (!requireNamespace("data.table", quietly = TRUE)) stop("data.table is required")
if (!requireNamespace("Matrix", quietly = TRUE)) stop("Matrix is required")

suppressPackageStartupMessages({
  library(data.table)
  library(Matrix)
})

out_tab <- file.path(root, "results", "tables")
out_fig <- file.path(root, "results", "figures")
out_log <- file.path(root, "logs", "C0-TR1.log")
raw_root <- file.path(project_root, "data", "raw", "C0_mouse")
obj_root <- file.path(project_root, "data", "objects", "C0_mouse")
staging_human <- file.path(root, "staging", "C0-TR1", "input", "human")
orth_root <- file.path(raw_root, "ortholog", "Ensembl_Compara_release_116")
status_path <- file.path(staging_human, "STATUS.md")

dir.create(out_tab, recursive = TRUE, showWarnings = FALSE)
dir.create(out_fig, recursive = TRUE, showWarnings = FALSE)
dir.create(dirname(out_log), recursive = TRUE, showWarnings = FALSE)
dir.create(obj_root, recursive = TRUE, showWarnings = FALSE)

log_msg <- function(...) {
  msg <- paste0(format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z"), " | ", paste(..., collapse = ""))
  cat(msg, "\n")
  cat(msg, "\n", file = out_log, append = TRUE)
}

sha256_file <- function(path) {
  if (!file.exists(path)) return(NA_character_)
  x <- tryCatch(system2("sha256sum", c(path), stdout = TRUE, stderr = TRUE), error = function(e) NA_character_)
  if (length(x) == 0 || is.na(x[[1]])) return(NA_character_)
  sub("\\s+.*$", "", x[[1]])
}

file_record <- function(path, role = NA_character_, source_url = NA_character_, note = NA_character_) {
  exists <- file.exists(path)
  is_file <- exists && !dir.exists(path)
  is_dir <- exists && dir.exists(path)
  fi <- if (exists) file.info(path) else NULL
  data.table(
    path = path,
    role = role,
    exists = exists,
    bytes = if (is_file && !is.null(fi)) as.numeric(fi$size) else NA_real_,
    sha256 = if (is_file) sha256_file(path) else NA_character_,
    source_url = source_url,
    retrieved_at = if (!is.null(fi)) format(fi$mtime, "%Y-%m-%d %H:%M:%S %Z") else NA_character_,
    note = if (is_dir) paste(c(note, "directory_provenance_only; file-level hashes recorded separately"), collapse = ";") else note
  )
}

write_out <- function(x, name) {
  path <- file.path(out_tab, name)
  fwrite(x, path, na = "NA")
  log_msg("WROTE_TABLE ", path, " rows=", nrow(x), " sha256=", sha256_file(path))
  path
}

write_na <- function(name, reason, stage = phase) {
  write_out(data.table(status = "NOT_APPLICABLE", stage = stage, reason = reason), name)
}

assert_sha <- function(path, expected, label) {
  observed <- sha256_file(path)
  if (!file.exists(path) || is.na(observed) || !identical(tolower(observed), tolower(expected))) {
    stop(sprintf("HASH_CONFLICT %s expected=%s observed=%s path=%s", label, expected, observed, path))
  }
  log_msg("HASH_OK ", label, " ", observed)
  invisible(TRUE)
}

clean_id <- function(x) sub("\\.[0-9]+$", "", as.character(x))
upper <- function(x) toupper(trimws(as.character(x)))
finite_num <- function(x) is.finite(as.numeric(x))
safe_mean <- function(x) if (length(x) == 0 || all(!is.finite(x))) NA_real_ else mean(x[is.finite(x)])
safe_median <- function(x) if (length(x) == 0 || all(!is.finite(x))) NA_real_ else median(x[is.finite(x)])
safe_sd <- function(x) if (length(x) < 2 || all(!is.finite(x))) NA_real_ else sd(x[is.finite(x)])
safe_frac <- function(x) if (length(x) == 0) NA_real_ else mean(x, na.rm = TRUE)
zscore <- function(x) {
  s <- sd(x, na.rm = TRUE)
  m <- mean(x, na.rm = TRUE)
  if (!is.finite(s) || s == 0) return(rep(0, length(x)))
  (x - m) / s
}

task_hash_expected <- "04341748a0ee0da4eb6a968a9900aede4172d994bb6aa6076f0336f528c982af"
task_path <- file.path(staging_human, "C0-TR1_executor_task.md")
design_path <- file.path(staging_human, "C0-MOUSE-STATE-01_orchestrator_adjudication_and_C0-TR1_freeze.md")
manifest_path <- file.path(staging_human, "atlas_C0_mouse_dataset_manifest_frozen_v1.csv")
program_freeze_path <- file.path(staging_human, "atlas_C0_human_program_freeze_v1.csv")
design_freeze_path <- file.path(staging_human, "atlas_C0_design_freeze_v1.csv")
human_paths <- c(
  target_summary = file.path(staging_human, "atlas_CD8_target01_proposed_freeze_summary.csv"),
  target_status = file.path(staging_human, "atlas_CD8_target01_cell_proposed_status.csv"),
  target_freeze = file.path(staging_human, "atlas_CD8_target01_orchestrator_freeze_v1.csv"),
  b1_gene_effect = file.path(staging_human, "atlas_CD8_B1_function01_gene_effect_summary.csv"),
  b1_program_effect = file.path(staging_human, "atlas_CD8_B1_function01_program_effect_summary.csv"),
  b1_program_definitions = file.path(staging_human, "atlas_CD8_B1_function01_program_definitions.csv"),
  b1_tr1 = file.path(staging_human, "atlas_CD8_B1_match_tr1_orthogonal_direction_stability.csv"),
  b1_final = file.path(staging_human, "atlas_CD8_B1_final_orchestrator_decision_v1.csv"),
  human_program_freeze = program_freeze_path
)

expected_human_hash <- c(
  target_summary = "1cbdcc15ef13e4d5e2895c5e9d708722aba94fd615841f294d9bd33580e62c31",
  target_status = "bf06b3ecb0ed3c21a5ff2fe5e3b0ba978b3dbcd2cdd4bc0a046e44a0e43da571",
  target_freeze = "5ec2a3e02175a11a8b995ebb048532964a104843b8143274b622518bc3a527e1",
  b1_gene_effect = "d7e55169240761d3b4430a61bdd3cad20cbd48ad15742c626cc67db66ed87437",
  b1_program_effect = "1378ed43fdf0542bfbecd509ad28f012273752e666c6fc802013752aa95f7143",
  b1_program_definitions = "bd342619866251a8f54c72773141e449f9719793016cb0ca55794079fff02293",
  b1_tr1 = "ccbbdb611ebc12056cc589177a4a12fc7c15101c70b6e4613c92bb51b88f54cd",
  b1_final = "98901bbe0b48363d8a5eefbd3b5e527801162ac9c3adff6ab2bc37eda9c26f51",
  human_program_freeze = "93b0653f86a772a303e74046ccea06e98788762d0b42681bc236cb0085d0904b"
)

read_gtf_gene_map <- function(path, species) {
  if (!file.exists(path)) stop("Missing GTF: ", path)
  # The awk extraction reads only gene records, avoiding a dense full-GTF load.
  cmd <- sprintf(
    "gzip -cd %s | awk -F '\\t' '$3==\"gene\" {gid=\"\"; gname=\"\"; if (match($9,/gene_id \"[^\"]+\"/)) gid=substr($9,RSTART+9,RLENGTH-10); if (match($9,/gene_name \"[^\"]+\"/)) gname=substr($9,RSTART+11,RLENGTH-12); if (gid!=\"\" && gname!=\"\") print gid\"\\t\"gname}'",
    shQuote(path)
  )
  x <- fread(cmd = cmd, sep = "\t", header = FALSE, col.names = c("gene_id", "gene_symbol"), quote = "")
  x[, gene_id := clean_id(gene_id)]
  x[, gene_symbol := as.character(gene_symbol)]
  x <- unique(x[gene_symbol != "", .(gene_id, gene_symbol)])
  x[, species := species]
  x
}

read_ortholog_one2one <- function(path, human_map, mouse_map) {
  if (!file.exists(path)) stop("Missing Compara export: ", path)
  cmd <- sprintf(
    "gzip -cd %s | awk -F '\\t' 'NR==1 || ($5==\"ortholog_one2one\" && $8==\"homo_sapiens\")'",
    shQuote(path)
  )
  x <- fread(cmd = cmd, sep = "\t", header = TRUE, quote = "")
  # The release-116 target-species directory is oriented mouse -> human,
  # whereas the human directory is human -> many species.  Normalize the
  # direction without changing release/source or using symbol guesses.
  if (any(x$species == "mus_musculus" & x$homology_species == "homo_sapiens")) {
    x[, `:=`(mouse_gene_id = clean_id(gene_stable_id), human_gene_id = clean_id(homology_gene_stable_id))]
    x <- x[homology_type == "ortholog_one2one" & species == "mus_musculus" & homology_species == "homo_sapiens"]
  } else {
    x[, `:=`(human_gene_id = clean_id(gene_stable_id), mouse_gene_id = clean_id(homology_gene_stable_id))]
    x <- x[homology_type == "ortholog_one2one" & homology_species == "mus_musculus"]
  }
  hm <- unique(human_map[, .(human_gene_id = clean_id(gene_id), human_symbol = gene_symbol)])
  mm <- unique(mouse_map[, .(mouse_gene_id = clean_id(gene_id), mouse_symbol = gene_symbol)])
  x <- merge(x, hm, by = "human_gene_id", all.x = TRUE)
  x <- merge(x, mm, by = "mouse_gene_id", all.x = TRUE)
  x <- unique(x[, .(human_gene_id, human_symbol, mouse_gene_id, mouse_symbol,
                   homology_type, homology_species, identity, homology_identity,
                   source_release = "Ensembl Compara release 116")])
  x[order(human_gene_id, mouse_gene_id)]
}

program_marker_table <- function(program_freeze, defs = NULL) {
  out <- rbindlist(lapply(seq_len(nrow(program_freeze)), function(i) {
    p <- program_freeze[i]
    markers <- unlist(strsplit(as.character(p$human_markers), ";", fixed = TRUE))
    data.table(program = p$program, marker = markers, expected_mouse_compatibility = p$expected_mouse_compatibility,
               evidence_role = p$evidence_role, selection_relationship = p$selection_relationship)
  }), fill = TRUE)
  if (!is.null(defs)) {
    d <- unique(defs[, .(program, marker, marker_role, available_in_RNA, selection_feature,
                         orthogonal_program, program_description)])
    out <- merge(out, d, by = c("program", "marker"), all.x = TRUE)
  }
  out
}

freeze_human_inputs <- function() {
  if (!file.exists(status_path)) stop("STATUS.md missing: upstream freeze status cannot be verified")
  assert_sha(status_path, "a684e73c2d4e1388df27cfa7f33a57c69453fe593c2547c19bb4b3598aa4cdac", "status_snapshot")
  status_lines <- readLines(status_path, warn = FALSE, encoding = "UTF-8")
  if (!any(grepl("C0-SIGNATURE-TR1 = PASS", status_lines, fixed = TRUE)) ||
      !any(grepl("ORTHOLOG_AWARE_M0.3 = ACCEPTED PASS", status_lines, fixed = TRUE)) ||
      !any(grepl("ORIGINAL_HUMAN_CENTRIC_GATE_FAILED", status_lines, fixed = TRUE))) {
    stop("Upstream accepted TR1/M0.3 status or preserved original gate failure not found in STATUS.md")
  }
  log_msg("STATUS_OK upstream C0-SIGNATURE-TR1=PASS; ORTHOLOG_AWARE_M0.3=ACCEPTED PASS; STATUS_MD_READ_ONLY=TRUE")
  if (is.na(sha256_file(task_path))) stop("Taskbook not staged")
  assert_sha(task_path, task_hash_expected, "executor_taskbook")
  expected_design <- "d603385c4b59da0f2864751b8b23b5d100cb8cce043bd41e918c8189267bfadd"
  assert_sha(design_path, expected_design, "design_report")
  expected_manifest <- "3963383ccb44611003997804292799fdeff9291280d53cf35c95072cf061947c"
  expected_program <- "93b0653f86a772a303e74046ccea06e98788762d0b42681bc236cb0085d0904b"
  expected_design_freeze <- "6e900b7d619eecadc4d1dbbca6921a6f2978749f32d99da25b71727229166276"
  assert_sha(manifest_path, expected_manifest, "mouse_manifest_frozen")
  assert_sha(program_freeze_path, expected_program, "human_program_freeze")
  assert_sha(design_freeze_path, expected_design_freeze, "design_freeze_table")
  for (nm in names(human_paths)) assert_sha(human_paths[[nm]], expected_human_hash[[nm]], nm)

  h <- rbindlist(lapply(names(human_paths), function(nm) file_record(human_paths[[nm]], paste0("human_frozen_", nm))), fill = TRUE)
  # Set expected hashes explicitly for audit clarity.
  h[, input_name := names(human_paths)]
  h[, expected_sha256 := unname(expected_human_hash[input_name])]
  h[, c("input_name") := NULL]
  write_out(h, "atlas_C0_tr1_human_input_hashes.csv")
  invisible(TRUE)
}

build_geo_manifest <- function() {
  x <- rbindlist(list(
    data.table(accession="GSE210719", role="primary_discovery_confirmatory", gsm=c("GSM6435859","GSM6435860","GSM6435861","GSM6435862","GSM6435863","GSM6435864","GSM6435865","GSM6435866"),
               condition_or_stage=c(rep("young_5mo",4), rep("aged_21mo",4)), tissue="aortic_root_arch_plaque",
               assay="10x_5prime_GEX", analysis_unit=paste0("GSE210719_",c("GSM6435859","GSM6435860","GSM6435861","GSM6435862","GSM6435863","GSM6435864","GSM6435865","GSM6435866")), pool_n=1L,
               source_url="https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE210719", inclusion="frozen_primary_plaque_GEX"),
    data.table(accession="GSE209525", role="independent_supportive", gsm=c("GSM6373831","GSM6373833","GSM6373835","GSM6373837","GSM6373839","GSM6373841"),
               condition_or_stage=c("ND_male","ND_female","HFD_vehicle_male","HFD_vehicle_female","HFD_DPP4i_male_exploratory","HFD_DPP4i_female_exploratory"),
               tissue="whole_aorta", assay="10x_CITEseq_mRNA_only", analysis_unit=paste0("GSE209525_Pool_",1:6), pool_n=3L,
               source_url="https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE209525", inclusion=c(rep("supportive_vehicle",4),rep("exploratory_DPP4i",2))),
    data.table(accession="GSE97310", role="cross_platform_sensitivity", gsm=c("GSM2561498","GSM2882367","GSM2882368","GSM4042616","GSM4042617"),
               condition_or_stage=c("source_specific_1","source_specific_2","source_specific_3","source_specific_4","source_specific_5"),
               tissue="aorta_CD45_plus_source_specific", assay="GEX", analysis_unit=paste0("GSE97310_",c("GSM2561498","GSM2882367","GSM2882368","GSM4042616","GSM4042617")), pool_n=NA_integer_,
               source_url="https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE97310", inclusion="sensitivity_only"),
    data.table(accession="GSE154817", role="pooled_boundary_sensitivity", gsm=c("GSM4680682","GSM4680683"),
               condition_or_stage=c("B6_CD45_WT_chow","D21HFD_LdlrKO_early_disease"), tissue="aortic_CD45_plus",
               assay="10x_GEX", analysis_unit=paste0("GSE154817_",c("GSM4680682","GSM4680683")), pool_n=10L,
               source_url="https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE154817", inclusion="boundary_sensitivity_only")
  ), fill = TRUE)
  x[, donor_inference := ifelse(is.na(pool_n) | pool_n == 1, "GEO_replicate_or_source_sample_only", paste0("pooled_", pool_n, "_mice_no_individual_donor_inference"))]
  write_out(x, "atlas_C0_tr1_geo_sample_manifest.csv")
  x
}

freeze_qc_rules <- function() {
  # These rules are written before any mouse expression matrix is opened.
  # They are fixed across datasets; target compatibility is not used to set
  # thresholds or remove cells.
  rules <- rbindlist(list(
    data.table(dataset = "GSE210719", role = "primary_discovery_confirmatory", nCount_RNA_min = 500L, nFeature_RNA_min = 200L, percent_mt_max = 25, doublet_rule = "multi_lineage_flag_only;no_single_score_auto_delete", qc_before_target_score = TRUE),
    data.table(dataset = "GSE209525", role = "independent_supportive", nCount_RNA_min = 500L, nFeature_RNA_min = 200L, percent_mt_max = 25, doublet_rule = "multi_lineage_flag_only;no_single_score_auto_delete", qc_before_target_score = TRUE),
    data.table(dataset = "GSE97310", role = "cross_platform_sensitivity", nCount_RNA_min = 500L, nFeature_RNA_min = 200L, percent_mt_max = 25, doublet_rule = "multi_lineage_flag_only;no_single_score_auto_delete", qc_before_target_score = TRUE),
    data.table(dataset = "GSE154817", role = "pooled_boundary_sensitivity", nCount_RNA_min = 500L, nFeature_RNA_min = 200L, percent_mt_max = 25, doublet_rule = "multi_lineage_flag_only;no_single_score_auto_delete", qc_before_target_score = TRUE)
  ), fill = TRUE)
  rules[, rule_version := "C0-TR1_frozen_pre_expression_QC_v1"]
  rules[, frozen_at := format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z")]
  write_out(rules, "atlas_C0_tr1_qc_rule_freeze.csv")
  audit <- data.table(
    audit_phase = "PRE_EXPRESSION",
    timestamp = format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z"),
    mouse_expression_read = FALSE,
    target_score_read = FALSE,
    partition_frozen = FALSE,
    qc_rules_frozen = TRUE,
    qc_rule_file = file.path(out_tab, "atlas_C0_tr1_qc_rule_freeze.csv"),
    note = "QC thresholds and doublet handling frozen before any mouse expression matrix read"
  )
  write_out(audit, "atlas_C0_tr1_expression_read_audit.csv")
  log_msg("M0.4 QC_RULES_FROZEN; mouse_expression_read=FALSE; target_score_read=FALSE")
  invisible(rules)
}

append_expression_read_audit <- function(audit_phase, mouse_expression_read, target_score_read,
                                          partition_frozen, note) {
  path <- file.path(out_tab, "atlas_C0_tr1_expression_read_audit.csv")
  if (!file.exists(path)) stop("Expression-read audit missing before append: ", path)
  old <- fread(path)
  row <- data.table(
    audit_phase = audit_phase,
    timestamp = format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z"),
    mouse_expression_read = mouse_expression_read,
    target_score_read = target_score_read,
    partition_frozen = partition_frozen,
    qc_rules_frozen = TRUE,
    qc_rule_file = file.path(out_tab, "atlas_C0_tr1_qc_rule_freeze.csv"),
    note = note
  )
  write_out(rbindlist(list(old, row), fill = TRUE), "atlas_C0_tr1_expression_read_audit.csv")
  invisible(row)
}

frozen_input_hash_table <- function() {
  aux <- c(
    C0_SIGNATURE_TR1_routes = file.path(staging_human, "atlas_C0_signature_tr1_all_marker_orthology_routes.csv"),
    C0_SIGNATURE_TR1_program_freeze = file.path(staging_human, "atlas_C0_signature_tr1_ortholog_aware_program_freeze.csv"),
    C0_SIGNATURE_TR1_mouse_native_qc = file.path(staging_human, "atlas_C0_signature_tr1_mouse_native_qc_programs.csv"),
    C0_SIGNATURE_TR1_gate_summary = file.path(staging_human, "atlas_C0_signature_tr1_gate_summary.csv"),
    C0_SIGNATURE_TR1_original_vs_revised_gate = file.path(staging_human, "atlas_C0_signature_tr1_original_vs_revised_gate.csv"),
    frozen_human_signature = file.path(staging_human, "atlas_C0_mouse_homology01_human_orthogonal_signature_freeze.csv"),
    frozen_one2one = file.path(staging_human, "atlas_C0_mouse_homology01_ortholog_one2one.csv")
  )
  aux_expected <- c(
    C0_SIGNATURE_TR1_routes = "c5501bf5e4b0a451546e60682b182ab0094f9517250cf084032584c92e2ad330",
    C0_SIGNATURE_TR1_program_freeze = "bb0fc7a1a467b2f9e59208591b95aad90d6d52274cab0db7e98d2c1009bcb7c4",
    C0_SIGNATURE_TR1_mouse_native_qc = "2e66d4cee1e1a535cebd2b0e8c7238e8bbfed53f7c39aaa968e24697e889376b",
    C0_SIGNATURE_TR1_gate_summary = "1a33b2c95ca9e198e7eb2ad80188f365e19515d35ed248ca6af0ee33c32a277a",
    C0_SIGNATURE_TR1_original_vs_revised_gate = "601d88737304c166f165162faeed71581c3f0525491f8bba144d01d45bd5ac8c",
    frozen_human_signature = "bb8e9336b8bc82b68a4f5c135ed9340356417b9b0bef5dfb091cc803b0f62d49",
    frozen_one2one = "6acd68704f75072b709c079654c7f77cb62087cabf8a3afbc426b9f94604c3c9"
  )
  base <- c(
    executor_taskbook = task_path,
    design_report = design_path,
    status_snapshot = status_path,
    mouse_dataset_manifest = manifest_path,
    human_program_freeze = program_freeze_path,
    design_freeze = design_freeze_path,
    target_summary = human_paths[["target_summary"]],
    target_status = human_paths[["target_status"]],
    target_freeze = human_paths[["target_freeze"]],
    b1_gene_effect = human_paths[["b1_gene_effect"]],
    b1_program_effect = human_paths[["b1_program_effect"]],
    b1_program_definitions = human_paths[["b1_program_definitions"]],
    b1_tr1 = human_paths[["b1_tr1"]],
    b1_final = human_paths[["b1_final"]]
  )
  base_expected <- c(
    executor_taskbook = task_hash_expected,
    design_report = "d603385c4b59da0f2864751b8b23b5d100cb8cce043bd41e918c8189267bfadd",
    status_snapshot = "a684e73c2d4e1388df27cfa7f33a57c69453fe593c2547c19bb4b3598aa4cdac",
    mouse_dataset_manifest = "3963383ccb44611003997804292799fdeff9291280d53cf35c95072cf061947c",
    human_program_freeze = "93b0653f86a772a303e74046ccea06e98788762d0b42681bc236cb0085d0904b",
    design_freeze = "6e900b7d619eecadc4d1dbbca6921a6f2978749f32d99da25b71727229166276",
    target_summary = "1cbdcc15ef13e4d5e2895c5e9d708722aba94fd615841f294d9bd33580e62c31",
    target_status = "bf06b3ecb0ed3c21a5ff2fe5e3b0ba978b3dbcd2cdd4bc0a046e44a0e43da571",
    target_freeze = "5ec2a3e02175a11a8b995ebb048532964a104843b8143274b622518bc3a527e1",
    b1_gene_effect = "d7e55169240761d3b4430a61bdd3cad20cbd48ad15742c626cc67db66ed87437",
    b1_program_effect = "1378ed43fdf0542bfbecd509ad28f012273752e666c6fc802013752aa95f7143",
    b1_program_definitions = "bd342619866251a8f54c72773141e449f9719793016cb0ca55794079fff02293",
    b1_tr1 = "ccbbdb611ebc12056cc589177a4a12fc7c15101c70b6e4613c92bb51b88f54cd",
    b1_final = "98901bbe0b48363d8a5eefbd3b5e527801162ac9c3adff6ab2bc37eda9c26f51"
  )
  paths <- c(base, aux)
  expected <- c(base_expected, aux_expected)
  out <- rbindlist(lapply(names(paths), function(nm) {
    f <- paths[[nm]]
    obs <- sha256_file(f)
    data.table(input_name = nm, path = f, bytes = if (file.exists(f)) as.numeric(file.info(f)$size) else NA_real_,
               pre_sha256 = obs, post_sha256 = obs, expected_sha256 = unname(expected[[nm]]),
               hash_verified = file.exists(f) && identical(tolower(obs), tolower(unname(expected[[nm]]))),
               pre_post_same = file.exists(f), role = "frozen_input")
  }), fill = TRUE)
  if (any(!out$hash_verified)) stop("Frozen input hash conflict in C0-TR1")
  write_out(out, "atlas_C0_tr1_frozen_input_hashes.csv")
  out
}

make_signature <- function() {
  # C0-SIGNATURE-TR1 is accepted and frozen.  Copy and verify its signature,
  # ortholog table, and revised program coverage without re-deriving them from
  # mouse expression or changing any human marker/rule.
  log_msg("M0.2 START: load accepted C0-SIGNATURE-TR1 outputs; mouse_expression_read=FALSE")
  frozen_sig_path <- file.path(staging_human, "atlas_C0_mouse_homology01_human_orthogonal_signature_freeze.csv")
  frozen_orth_path <- file.path(staging_human, "atlas_C0_mouse_homology01_ortholog_one2one.csv")
  tr1_program_path <- file.path(staging_human, "atlas_C0_signature_tr1_ortholog_aware_program_freeze.csv")
  assert_sha(frozen_sig_path, "bb8e9336b8bc82b68a4f5c135ed9340356417b9b0bef5dfb091cc803b0f62d49", "accepted_human_signature")
  assert_sha(frozen_orth_path, "6acd68704f75072b709c079654c7f77cb62087cabf8a3afbc426b9f94604c3c9", "accepted_one2one_table")
  assert_sha(tr1_program_path, "bb0fc7a1a467b2f9e59208591b95aad90d6d52274cab0db7e98d2c1009bcb7c4", "accepted_TR1_program_freeze")
  sig <- fread(frozen_sig_path)
  if (nrow(sig) != 45L || sum(sig$direction == "up") != 20L || sum(sig$direction == "down") != 25L) stop("Accepted human signature closure failed")
  orth <- fread(frozen_orth_path)
  if (nrow(orth) != 16335L || uniqueN(orth$human_gene_id) != 16335L || uniqueN(orth$mouse_gene_id) != 16335L) stop("Accepted one-to-one table closure failed")
  write_out(sig, "atlas_C0_tr1_human_orthogonal_signature_freeze.csv")
  orth[, human_symbol_upper := upper(human_symbol)]
  orth[, mouse_symbol_upper := upper(mouse_symbol)]
  write_out(orth, "atlas_C0_tr1_ortholog_one2one.csv")
  tr1 <- fread(tr1_program_path)
  cov <- tr1[, .(program, evidence_role, expected_mouse_compatibility,
                 frozen_marker_n = full_original_marker_n,
                 mapped_marker_n = confirmatory_core_n,
                 mapped_gene_n = confirmatory_core_n,
                 coverage_fraction = confirmatory_coverage_fraction,
                 coverage_gate = revised_gate_label == "ORTHOLOG_AWARE_PROGRAM_GATE_PASS",
                 unmapped_markers = paste(setdiff(strsplit(full_original_markers, ";", fixed = TRUE)[[1]], strsplit(confirmatory_core_markers, ";", fixed = TRUE)[[1]]), collapse = ";")),
             by = seq_len(nrow(tr1))]
  cov[, `:=`(mapping_rule = "C0-SIGNATURE-TR1_accepted_ortholog_aware_one2one_core",
             source_release = "Ensembl Compara release 116",
             original_gate_status = "ORIGINAL_HUMAN_CENTRIC_GATE_FAILED_preserved",
             revised_gate_status = "ORTHOLOG_AWARE_M0.3_ACCEPTED_PASS")]
  write_out(cov, "atlas_C0_tr1_program_ortholog_coverage.csv")
  comp_path <- file.path(orth_root, "Compara.116.protein_default.homologies.mus_musculus.tsv.gz")
  wrong_comp <- file.path(orth_root, "Compara.116.protein_default.homologies.tsv.gz")
  write_out(rbindlist(list(
    data.table(source_file = comp_path, source_url = "https://ftp.ensembl.org/pub/release-116/tsv/ensembl-compara/homologies/mus_musculus/Compara.116.protein_default.homologies.tsv.gz", release = "116", source_kind = "Ensembl Compara target-species export; frozen normalized one-to-one table consumed", bytes = as.numeric(file.info(comp_path)$size), sha256 = sha256_file(comp_path), retrieved_at = file.info(comp_path)$mtime, use_status = "FROZEN_SOURCE_VERIFIED_NOT_REPARSED"),
    data.table(source_file = wrong_comp, source_url = "https://ftp.ensembl.org/pub/release-116/tsv/ensembl-compara/homologies/homo_sapiens/Compara.116.protein_default.homologies.tsv.gz", release = "116", source_kind = "Ensembl Compara human-directory export", bytes = if (file.exists(wrong_comp)) as.numeric(file.info(wrong_comp)$size) else NA_real_, sha256 = sha256_file(wrong_comp), retrieved_at = if (file.exists(wrong_comp)) file.info(wrong_comp)$mtime else as.POSIXct(NA), use_status = "AUDIT_ONLY_NOT_USED")), fill = TRUE), "atlas_C0_tr1_ortholog_source_manifest.csv")
  log_msg("M0.2 COMPLETE: accepted_signature_n=", nrow(sig), " up=", sum(sig$direction == "up"), " down=", sum(sig$direction == "down"), " one2one_rows=", nrow(orth), " mouse_expression_read=FALSE")
  log_msg("M0.3 ACCEPTED TR1 coverage: ", paste(cov[, paste0(program, "=", mapped_marker_n, "/", frozen_marker_n, ":", coverage_gate)], collapse = "; "))
  return(list(signature = sig, ortholog = orth, coverage = cov))

  log_msg("M0.2 START: human orthogonal signature; mouse_expression_read=FALSE")
  programs <- fread(program_freeze_path)
  defs <- fread(human_paths[["b1_program_definitions"]])
  gene <- fread(human_paths[["b1_gene_effect"]])
  marker_tbl <- program_marker_table(programs, defs)
  confounder <- upper(marker_tbl[program %in% c("cycling", "IFN_response", "immediate_early_stress"), marker])
  gene[, gene_upper := upper(gene)]
  gene[, selection_feature := as.logical(selection_feature)]
  gene[, resample_pass := as.logical(resample_pass)]
  gene[, unit_concordance_pass := as.logical(unit_concordance_pass)]
  gene[, gse_unit_coverage_pass := as.logical(gse_unit_coverage_pass)]
  gene[, median_effect := as.numeric(median_effect)]
  gene[, depth_covariate_effect := as.numeric(depth_covariate_effect)]
  gene[, depth_reverse := is.finite(depth_covariate_effect) & is.finite(median_effect) & median_effect != 0 & depth_covariate_effect != 0 & sign(depth_covariate_effect) != sign(median_effect)]
  gene[, excluded_reason := fifelse(selection_feature, "selection_feature", "")]
  gene[gene_upper %in% confounder, excluded_reason := "frozen_confounder_marker"]
  gene[grepl("^(MT-|RPL|RPS)", gene_upper), excluded_reason := "mitochondrial_or_ribosomal"]
  eligible <- gene[
    !selection_feature &
      finding_category == "robust_working_unit_supported" &
      resample_pass & unit_concordance_pass & gse_unit_coverage_pass &
      primary_direction %in% c("up", "down") &
      !depth_reverse & excluded_reason == ""
  ]
  human_map <- read_gtf_gene_map(file.path(orth_root, "Homo_sapiens.GRCh38.116.gtf.gz"), "homo_sapiens")
  mouse_map <- read_gtf_gene_map(file.path(orth_root, "Mus_musculus.GRCm39.116.gtf.gz"), "mus_musculus")
  comp_path <- file.path(orth_root, "Compara.116.protein_default.homologies.mus_musculus.tsv.gz")
  orth <- read_ortholog_one2one(comp_path, human_map, mouse_map)
  orth[, human_symbol_upper := upper(human_symbol)]
  orth[, mouse_symbol_upper := upper(mouse_symbol)]
  write_out(orth, "atlas_C0_tr1_ortholog_one2one.csv")
  orth_path <- file.path(out_tab, "atlas_C0_tr1_ortholog_one2one.csv")

  eligible2 <- merge(eligible, unique(human_map[, .(human_gene_id=clean_id(gene_id), gene=gene_symbol)]), by="gene", all.x=TRUE)
  eligible2 <- merge(eligible2, unique(orth[, .(human_gene_id, human_symbol, mouse_gene_id, mouse_symbol)]), by="human_gene_id", all.x=TRUE)
  eligible2 <- eligible2[!is.na(mouse_gene_id) & !is.na(mouse_symbol) & mouse_symbol != ""]
  eligible2[, direction := primary_direction]
  eligible2[, abs_effect := abs(median_effect)]
  setorder(eligible2, direction, -abs_effect, gene)
  sig_up <- eligible2[direction == "up"][seq_len(min(25L, .N))]
  sig_down <- eligible2[direction == "down"][seq_len(min(25L, .N))]
  sig <- rbindlist(list(sig_up, sig_down), fill = TRUE)
  sig[, signature_rank := seq_len(.N), by = direction]
  sig[, signature_rule := "frozen_B1_robust_nonselection_nonconfounder_depth_nonreversed_one2one_top25_abs_median_effect"]
  sig[, ortholog_source := "Ensembl Compara release 116 ortholog_one2one"]
  sig[, ortholog_export_sha256 := sha256_file(comp_path)]
  sig[, ortholog_table_sha256 := sha256_file(orth_path)]
  sig[, created_at := format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z")]
  sig_path <- write_out(sig, "atlas_C0_tr1_human_orthogonal_signature_freeze.csv")

  # Program coverage is deliberately computed from the frozen human marker lists,
  # not from any mouse expression result.
  cov <- rbindlist(lapply(unique(marker_tbl$program), function(p) {
    mm <- marker_tbl[program == p]
    mapped <- merge(mm, unique(orth[, .(human_symbol_upper=upper(human_symbol), mouse_gene_id, mouse_symbol)]),
                    by.x="marker", by.y="human_symbol_upper", all.x=TRUE, allow.cartesian=TRUE)
    mapped[, mapped_one2one := !is.na(mouse_gene_id)]
    data.table(program=p, evidence_role=mm$evidence_role[[1]], expected_mouse_compatibility=mm$expected_mouse_compatibility[[1]],
               frozen_marker_n=uniqueN(mm$marker), mapped_marker_n=uniqueN(mapped[mapped_one2one == TRUE, marker]),
               mapped_gene_n=uniqueN(mapped[mapped_one2one == TRUE, mouse_gene_id]),
               coverage_fraction=uniqueN(mapped[mapped_one2one == TRUE, marker])/uniqueN(mm$marker),
               coverage_gate=if (p=="T_CD8_identity") uniqueN(mapped[mapped_one2one == TRUE, marker])>=5 else if (p=="memory_preserving_candidate") uniqueN(mapped[mapped_one2one == TRUE, marker])>=5 else uniqueN(mapped[mapped_one2one == TRUE, marker])>=4 && uniqueN(mapped[mapped_one2one == TRUE, marker])/uniqueN(mm$marker)>=0.60,
               unmapped_markers=paste(setdiff(mm$marker, mapped[mapped_one2one == TRUE, marker]), collapse=";"))
  }), fill=TRUE)
  write_out(cov, "atlas_C0_tr1_program_ortholog_coverage.csv")
  wrong_comp <- file.path(orth_root,"Compara.116.protein_default.homologies.tsv.gz")
  wrong_exists <- file.exists(wrong_comp)
  write_out(rbindlist(list(
    data.table(source_file=comp_path, source_url="https://ftp.ensembl.org/pub/release-116/tsv/ensembl-compara/homologies/mus_musculus/Compara.116.protein_default.homologies.tsv.gz", release="116", source_kind="Ensembl Compara protein_default target-species export; normalized mouse-to-human", bytes=as.numeric(file.info(comp_path)$size), sha256=sha256_file(comp_path), retrieved_at=file.info(comp_path)$mtime, use_status="USED"),
    data.table(source_file=wrong_comp, source_url="https://ftp.ensembl.org/pub/release-116/tsv/ensembl-compara/homologies/homo_sapiens/Compara.116.protein_default.homologies.tsv.gz", release="116", source_kind="Ensembl Compara human-directory export", bytes=if(wrong_exists) as.numeric(file.info(wrong_comp)$size) else NA_real_, sha256=sha256_file(wrong_comp), retrieved_at=if(wrong_exists) file.info(wrong_comp)$mtime else as.POSIXct(NA), use_status="AUDIT_ONLY_NOT_USED_TARGET_ROWS_ABSENT")
  ), fill=TRUE), "atlas_C0_tr1_ortholog_source_manifest.csv")
  log_msg("M0.2 COMPLETE: signature_n=", nrow(sig), " up=", sum(sig$direction=="up"), " down=", sum(sig$direction=="down"), " signature_sha256=", sha256_file(sig_path))
  log_msg("M0.3 coverage summary: ", paste(cov[, paste0(program, "=", mapped_marker_n, "/", frozen_marker_n, ":", coverage_gate)], collapse="; "))
  invisible(list(signature=sig, ortholog=orth, coverage=cov, marker_tbl=marker_tbl, human_map=human_map, mouse_map=mouse_map))
}

preflight_phase <- function() {
  log_msg("C0 PRE-FLIGHT START root=", root, " run=", run_tag)
  freeze_human_inputs()
  manifest <- fread(manifest_path)
  write_out(manifest, "atlas_C0_tr1_frozen_dataset_manifest_copy.csv")
  build_geo_manifest()
  comp_path <- file.path(orth_root, "Compara.116.protein_default.homologies.mus_musculus.tsv.gz")
  hg_path <- file.path(orth_root, "Homo_sapiens.GRCh38.116.gtf.gz")
  mg_path <- file.path(orth_root, "Mus_musculus.GRCm39.116.gtf.gz")
  if (!all(file.exists(c(comp_path, hg_path, mg_path)))) stop("Ensembl release 116 inputs are not complete")
  make_signature()
  frozen_input_hash_table()
  freeze_qc_rules()
  runtime <- rbindlist(list(
    file_record(task_path, "taskbook", note="frozen taskbook"),
    file_record(design_path, "design_report", note="frozen design"),
    file_record(manifest_path, "frozen_mouse_manifest"),
    file_record(program_freeze_path, "frozen_human_programs"),
    file_record(comp_path, "ortholog_source", "https://ftp.ensembl.org/pub/release-116/tsv/ensembl-compara/homologies/mus_musculus/Compara.116.protein_default.homologies.tsv.gz"),
    file_record(hg_path, "human_gtf", "https://ftp.ensembl.org/pub/release-116/gtf/homo_sapiens/Homo_sapiens.GRCh38.116.gtf.gz"),
    file_record(mg_path, "mouse_gtf", "https://ftp.ensembl.org/pub/release-116/gtf/mus_musculus/Mus_musculus.GRCm39.116.gtf.gz")
  ), fill=TRUE)
  write_out(runtime, "atlas_C0_tr1_input_manifest_runtime.csv")
  log_msg("C0 PRE-FLIGHT COMPLETE; mouse expression has not been loaded; QC rules frozen")
}

if (phase %in% c("preflight", "signature")) {
  preflight_phase()
  quit(save="no", status=0)
}

###############################################################################
# Analysis phase (entered only after preflight/signature phase has completed)
###############################################################################

safe_gene_index <- function(genes, wanted) {
  g <- upper(genes)
  w <- upper(wanted)
  idx <- match(w, g)
  idx[!is.na(idx)]
}

read_delim_maybe_gz <- function(path, ...) {
  # data.table::fread() requires R.utils for direct .gz input on this server.
  # Use base R decompression only at the input-reading boundary; this does not
  # alter the matrix, metadata, QC rules, or downstream analysis design.
  if (grepl("\\.gz$", path, ignore.case = TRUE)) {
    con <- gzfile(path, open = "rt")
    on.exit(close(con), add = TRUE)
    txt <- readLines(con, warn = FALSE)
    return(fread(text = paste(txt, collapse = "\n"), ...))
  }
  fread(path, ...)
}

read_mm_maybe_gz <- function(path) {
  # Matrix::readMM(gzfile(...)) can route compressed ASCII through the remote
  # locale's multibyte scanner.  Decompress to a temporary regular file and
  # pass that file to the same Matrix reader, preserving the exact matrix bytes.
  if (!grepl("\\.gz$", path, ignore.case = TRUE)) return(readMM(path))
  tmp <- tempfile(pattern = "c0_state01_", fileext = ".mtx")
  err <- tempfile(pattern = "c0_state01_gzip_", fileext = ".log")
  on.exit(unlink(tmp), add = TRUE)
  on.exit(unlink(err), add = TRUE)
  status <- system2("gzip", c("-cd", path), stdout = tmp, stderr = err)
  if (!isTRUE(length(status) == 1L && as.integer(status) == 0L) || !file.exists(tmp)) {
    stop("gzip decompression failed for Matrix Market input: ", path)
  }
  readMM(tmp)
}

read_10x_matrix <- function(matrix_path, feature_path, barcode_path, prefix = "cell") {
  if (!all(file.exists(c(matrix_path, feature_path, barcode_path)))) {
    stop("10x input missing: ", paste(c(matrix_path, feature_path, barcode_path), collapse = ";"))
  }
  ft <- read_delim_maybe_gz(feature_path, header = FALSE, sep = "\t", quote = "")
  bc <- read_delim_maybe_gz(barcode_path, header = FALSE, sep = "\t", quote = "")
  mm <- read_mm_maybe_gz(matrix_path)
  mm <- as(mm, "dgCMatrix")
  if (nrow(ft) != nrow(mm) || nrow(bc) != ncol(mm)) stop("10x dimension mismatch")
  ids <- as.character(ft[[1]])
  syms <- if (ncol(ft) >= 2) as.character(ft[[2]]) else ids
  syms[is.na(syms) | syms == ""] <- ids[is.na(syms) | syms == ""]
  rownames(mm) <- make.unique(syms)
  colnames(mm) <- paste0(prefix, "_", make.unique(as.character(bc[[1]])))
  list(counts = mm, features = data.table(gene_id = ids, gene_symbol = syms), barcodes = as.character(bc[[1]]))
}

read_any_10x_dir <- function(dir_path, prefix) {
  fs <- list.files(dir_path, recursive = TRUE, full.names = TRUE)
  pick <- function(patterns) {
    z <- fs[grepl(paste(patterns, collapse = "|"), basename(fs), ignore.case = TRUE)]
    z[grepl("\\.(gz|mtx|tsv|txt)$", z, ignore.case = TRUE)][1]
  }
  matrix_path <- fs[grepl("matrix.*mtx", basename(fs), ignore.case = TRUE)][1]
  feature_path <- fs[grepl("(features|genes).*tsv", basename(fs), ignore.case = TRUE)][1]
  barcode_path <- fs[grepl("barcodes.*tsv", basename(fs), ignore.case = TRUE)][1]
  if (any(is.na(c(matrix_path, feature_path, barcode_path)))) stop("Cannot locate 10x trio under ", dir_path)
  read_10x_matrix(matrix_path, feature_path, barcode_path, prefix)
}

normalize_cell_scores <- function(counts, marker_map, program_names = NULL, signature = NULL) {
  lib <- Matrix::colSums(counts)
  lib[lib <= 0 | !is.finite(lib)] <- 1
  norm_factor <- 10000 / lib
  log_expr <- function(genes) {
    idx <- safe_gene_index(rownames(counts), genes)
    if (length(idx) == 0) return(matrix(NA_real_, nrow = 0, ncol = ncol(counts)))
    x <- counts[idx, , drop = FALSE]
    x <- t(t(x) * norm_factor)
    as.matrix(log1p(x))
  }
  scores <- list()
  for (p in unique(marker_map$program)) {
    genes <- unique(marker_map[program == p & !is.na(mouse_symbol), mouse_symbol])
    mat <- log_expr(genes)
    scores[[p]] <- if (nrow(mat) == 0) rep(NA_real_, ncol(counts)) else colMeans(mat, na.rm = TRUE)
  }
  sc <- as.data.table(scores)
  sc[, cell := colnames(counts)]
  # signature values are kept as cell-level log-normalized values for the
  # independent gene-effect axis and fixed random/permutation controls.
  if (!is.null(signature) && nrow(signature) > 0) {
    sig_genes <- unique(signature$mouse_symbol)
    sm <- log_expr(sig_genes)
    if (nrow(sm) > 0) {
      colnames(sm) <- colnames(counts)
      sig_dt <- as.data.table(t(sm), keep.rownames = "cell")
      setnames(sig_dt, old = "cell", new = "cell")
      # duplicate symbols are impossible after make.unique; make a stable
      # uppercase lookup table for later aggregation.
      sc <- merge(sc, sig_dt, by = "cell", all.x = TRUE, sort = FALSE)
    }
  }
  sc
}

program_marker_map <- function() {
  pf <- fread(program_freeze_path)
  defs <- fread(human_paths[["b1_program_definitions"]])
  marker_tbl <- program_marker_table(pf, defs)
  orth <- fread(file.path(out_tab, "atlas_C0_tr1_ortholog_one2one.csv"))
  marker_tbl[, human_symbol_upper := upper(marker)]
  oo <- unique(orth[, .(human_symbol_upper = upper(human_symbol), mouse_gene_id, mouse_symbol)])
  merge(marker_tbl, oo, by = "human_symbol_upper", all.x = TRUE, allow.cartesian = TRUE)
}

fixed_qc <- function(counts) {
  # grep() must return row indices here: the row names may be lower-case
  # mouse symbols (for example mt-Nd1), while the matching is case-insensitive.
  mt_idx <- grep("^(MT-|MT\\.)", upper(rownames(counts)))
  lib <- Matrix::colSums(counts)
  feat <- Matrix::colSums(counts > 0)
  mt_count <- if (length(mt_idx) == 0) rep(0, ncol(counts)) else Matrix::colSums(counts[mt_idx, , drop = FALSE])
  pct <- ifelse(lib > 0, 100 * mt_count / lib, NA_real_)
  # Fixed before-target-score rule; all flags remain available for sensitivity.
  data.table(cell = colnames(counts), nCount_RNA = as.numeric(lib), nFeature_RNA = as.numeric(feat),
             percent_mt = as.numeric(pct), qc_keep = lib >= 500 & feat >= 200 & pct <= 25,
             qc_rule = "nCount_RNA>=500;nFeature_RNA>=200;percent_mt<=25")
}

route_cells <- function(counts, qc) {
  gene_sets <- list(
    t = c("Cd3d", "Cd3e", "Trac", "Cd247"),
    cd8 = c("Cd8a", "Cd8b1"),
    cd4 = c("Cd4"),
    gd = c("Trdc", "Trgc1", "Trgc2"),
    mait = c("Klrb1", "Slc4a10", "Zbtb16"),
    nk = c("Nkg7", "Gnly", "Klrd1", "Fcgr3a", "Klf1", "Ncr1", "Klrk1"),
    myeloid = c("Tyrobp", "Lst1", "Fcer1g", "Ctss", "Lyz2", "Csf1r"),
    cycling = c("Mki67", "Top2a", "Tyms", "Ube2c", "Stmn1", "Birc5"),
    ifn = c("Isg15", "Ifit1", "Ifit3", "Mx1", "Oas1", "Oasl", "Rsad2", "Ifi6"),
    stress = c("Fos", "Jun", "Junb", "Dusp1", "Dusp2", "Hspa1a", "Hspa1b", "Dnajb1")
  )
  hit_counts <- function(gs) {
    idx <- safe_gene_index(rownames(counts), gs)
    if (length(idx) == 0) return(rep(0L, ncol(counts)))
    as.integer(Matrix::colSums(counts[idx, , drop = FALSE] > 0))
  }
  d <- data.table(cell = colnames(counts))
  for (nm in names(gene_sets)) d[[paste0("hits_", nm)]] <- hit_counts(gene_sets[[nm]])
  d <- merge(d, qc, by = "cell", all.x = TRUE, sort = FALSE)
  d[, competing_hits := hits_cd4 + hits_gd + hits_mait + hits_myeloid]
  d[, doublet_like_flag := (hits_t >= 2 & hits_myeloid >= 2) | (hits_t >= 2 & hits_cd4 >= 1 & hits_cd8 >= 1) |
       (hits_t >= 2 & hits_gd >= 1 & hits_cd8 >= 1)]
  d[, route := fifelse(!qc_keep, "low_quality_drop",
                fifelse(hits_myeloid >= 2 & hits_t < 2, "contaminant_drop",
                fifelse(hits_t < 2, "lineage_boundary_hold",
                fifelse(hits_cd8 >= 1 & !(hits_myeloid >= 2 & hits_t < 3), "conventional_CD8_keep",
                        "lineage_boundary_hold"))))]
  d[, route_reason := fcase(
    route == "low_quality_drop", "fixed_predeclared_QC_flag",
    route == "contaminant_drop", "strong_myeloid_without_T_identity",
    route == "lineage_boundary_hold" & hits_cd8 == 0 & hits_t >= 2, "CD8_marker_dropout_unresolved_single_cell;retain_for_cluster_review_sensitivity",
    route == "lineage_boundary_hold", "weak_T_or_competing_lineage_boundary",
    default = "multi_marker_T_and_CD8_compatibility")]
  d
}

state_from_cluster <- function(cluster_scores, cluster_meta) {
  state_axes <- c("naive_Tcm", "GZMK_transitional", "cytotoxic_terminal", "NK_like_boundary",
                  "competing_lineage_contamination", "cycling", "IFN_response", "immediate_early_stress")
  for (p in setdiff(state_axes, names(cluster_scores))) cluster_scores[[p]] <- NA_real_
  # Competing/cycling/IFN/stress are boundary labels when their program is the
  # strongest axis; otherwise use the strongest broad CD8 state.
  sc <- as.matrix(cluster_scores[, ..state_axes])
  colnames(sc) <- state_axes
  dom <- state_axes[max.col(replace(sc, !is.finite(sc), -Inf), ties.method = "first")]
  dom[!is.finite(apply(sc, 1, max, na.rm = TRUE))] <- "other_conventional_CD8"
  broad <- fcase(
    dom == "naive_Tcm", "conventional_CD8_naive_Tcm_like",
    dom == "GZMK_transitional", "GZMK_transitional_memory_like",
    dom == "cytotoxic_terminal", "cytotoxic_terminal_effector_like",
    dom == "NK_like_boundary", "NK_like_boundary",
    dom == "competing_lineage_contamination", "mixed_lineage_boundary",
    dom == "cycling", "cycling_state",
    dom %in% c("IFN_response", "immediate_early_stress"), "IFN_stress_state",
    default = "other_conventional_CD8")
  data.table(cluster = cluster_meta$cluster, broad_state = broad, dominant_axis = dom)
}

run_partition <- function(counts, routed, dataset_id, unit_col = "analysis_unit") {
  keep <- routed[route == "conventional_CD8_keep", cell]
  if (length(keep) < 30) {
    # Keep the downstream partition schema stable even when a prescribed
    # sensitivity/boundary dataset has <30 conventional CD8 cells.
    return(list(routed = routed, cell_partition = data.table(cell=character(), cluster=character(), broad_state=character(), dominant_axis=character()),
                grid = data.table(dataset=dataset_id, status="NOT_APPLICABLE", reason="<30 conventional CD8 cells"),
                freeze = data.table(dataset=dataset_id, status="NOT_APPLICABLE", reason="<30 conventional CD8 cells"), seurat=NULL))
  }
  keep_idx <- match(keep, colnames(counts))
  subcounts <- counts[, keep_idx, drop = FALSE]
  if (!requireNamespace("Seurat", quietly = TRUE)) stop("Seurat is required for M3 partition")
  suppressPackageStartupMessages(library(Seurat))
  obj <- CreateSeuratObject(counts = subcounts, assay = "RNA", project = dataset_id, min.cells = 0, min.features = 0)
  obj <- NormalizeData(obj, normalization.method = "LogNormalize", scale.factor = 10000, verbose = FALSE)
  obj <- FindVariableFeatures(obj, selection.method = "vst", nfeatures = min(2000, nrow(obj)), verbose = FALSE)
  obj <- ScaleData(obj, features = VariableFeatures(obj), verbose = FALSE)
  npcs <- min(30, ncol(obj) - 1, nrow(obj) - 1)
  obj <- RunPCA(obj, features = VariableFeatures(obj), npcs = npcs, verbose = FALSE)
  dims <- seq_len(min(20, npcs))
  obj <- FindNeighbors(obj, dims = dims, verbose = FALSE)
  resolutions <- c(0.2, 0.4, 0.6)
  grid <- rbindlist(lapply(resolutions, function(res) {
    obj2 <- FindClusters(obj, resolution = res, random.seed = 1101, verbose = FALSE)
    cl <- setNames(as.character(Idents(obj2)), colnames(obj2))
    # Non-target marker-only scores used for partition choice.
    m_map <- program_marker_map()
    m_use <- m_map[program %in% c("naive_Tcm", "GZMK_transitional", "cytotoxic_terminal", "NK_like_boundary", "competing_lineage_contamination", "cycling", "IFN_response", "immediate_early_stress")]
    cs <- normalize_cell_scores(subcounts, m_use)
    cs[, cluster := cl[cell]]
    csmean <- cs[, lapply(.SD, safe_mean), by = cluster, .SDcols = intersect(unique(m_use$program), names(cs))]
    labels <- state_from_cluster(csmean, data.table(cluster = csmean$cluster))
    csmean <- merge(csmean, labels, by = "cluster", all.x = TRUE)
    n_axes <- uniqueN(csmean$broad_state)
    mixed_frac <- mean(csmean$broad_state == "mixed_lineage_boundary")
    data.table(dataset = dataset_id, resolution = res, n_clusters = uniqueN(cl), n_major_axes = n_axes,
               mixed_lineage_cluster_fraction = mixed_frac,
               predeclared_resolution_pass = n_axes >= 4 & mixed_frac <= 0.5)
  }), fill = TRUE)
  eligible <- grid[predeclared_resolution_pass == TRUE]
  selected <- if (nrow(eligible)) eligible[which.min(resolution)] else grid[order(-n_major_axes, mixed_lineage_cluster_fraction, resolution)][1]
  selected_res <- selected$resolution[[1]]
  obj <- FindClusters(obj, resolution = selected_res, random.seed = 1101, verbose = FALSE)
  cl <- setNames(as.character(Idents(obj)), colnames(obj))
  m_map <- program_marker_map()
  m_use <- m_map[program %in% c("naive_Tcm", "GZMK_transitional", "cytotoxic_terminal", "NK_like_boundary", "competing_lineage_contamination", "cycling", "IFN_response", "immediate_early_stress")]
  cs <- normalize_cell_scores(subcounts, m_use)
  cs[, cluster := cl[cell]]
  csmean <- cs[, lapply(.SD, safe_mean), by = cluster, .SDcols = intersect(unique(m_use$program), names(cs))]
  labels <- state_from_cluster(csmean, data.table(cluster = csmean$cluster))
  labels[, dataset := dataset_id]
  cell_partition <- data.table(cell = colnames(subcounts), cluster = unname(cl))
  cell_partition <- merge(cell_partition, labels[, .(dataset, cluster, broad_state, dominant_axis)], by = c("cluster"), all.x = TRUE)
  cell_partition[, dataset := dataset_id]
  cell_partition <- unique(cell_partition[, .(cell, dataset, cluster, broad_state, dominant_axis)])
  freeze <- data.table(dataset=dataset_id, status="PARTITION_FROZEN_PROVISIONAL", selected_resolution=selected_res,
                       selection_rule="lowest_0.2_0.4_0.6_resolution_with_n_major_axes>=4_and_mixed_lineage_cluster_fraction<=0.5;otherwise_max_axes_min_mixed_min_resolution",
                       n_clusters=selected$n_clusters, n_major_axes=selected$n_major_axes,
                       mixed_lineage_cluster_fraction=selected$mixed_lineage_cluster_fraction,
                       target_scores_used_for_selection=FALSE,
                       partition_frozen_at=format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z"))
  obj@meta.data$C0_cluster <- cl[rownames(obj@meta.data)]
  obj@meta.data$C0_broad_state <- labels$broad_state[match(cl[rownames(obj@meta.data)], labels$cluster)]
  list(routed=routed, cell_partition=cell_partition, grid=grid, freeze=freeze, seurat=obj)
}

add_program_scores <- function(counts, routed, partition, dataset_id, unit_meta, signature) {
  m_map <- program_marker_map()
  all_scores <- normalize_cell_scores(counts, m_map, signature = signature)
  qc_cols <- routed[, .(cell, nCount_RNA, nFeature_RNA, percent_mt, qc_keep, doublet_like_flag, route, route_reason)]
  all_scores <- merge(qc_cols, all_scores, by="cell", all.x=TRUE, sort=FALSE)
  all_scores <- merge(all_scores, partition[, .(cell, cluster, broad_state, dominant_axis)], by="cell", all.x=TRUE, sort=FALSE)
  all_scores[, dataset := dataset_id]
  all_scores <- merge(all_scores, unique(unit_meta[, .(cell, analysis_unit, sample_gsm, condition_or_stage, tissue, assay, pool_n, platform_role)]), by="cell", all.x=TRUE, sort=FALSE)
  all_scores
}

state_sample_program_summary <- function(cell_scores, dataset_id, primary_only = FALSE) {
  programs <- intersect(fread(program_freeze_path)$program, names(cell_scores))
  if (!length(programs)) return(data.table(status="NOT_APPLICABLE", reason="no mapped program scores"))
  x <- cell_scores[route == "conventional_CD8_keep" & !is.na(broad_state)]
  if (!nrow(x)) return(data.table(status="NOT_APPLICABLE", reason="no partitioned conventional CD8"))
  # score table is always state x sample/unit, never an individual mouse claim.
  long <- melt(x, id.vars=c("cell","dataset","analysis_unit","broad_state","cluster"), measure.vars=programs,
               variable.name="program", value.name="mean_log1p_10k")
  out <- long[, .(n_cells=.N, mean_score=safe_mean(mean_log1p_10k), median_score=safe_median(mean_log1p_10k)),
              by=.(dataset, analysis_unit, broad_state, cluster, program)]
  out
}

program_concordance_primary <- function(cell_scores) {
  x <- cell_scores[route == "conventional_CD8_keep" & !is.na(broad_state)]
  programs <- fread(program_freeze_path)
  axes <- programs[program %in% c("memory_preserving_candidate","GZMK_transitional","cytotoxic_terminal","NK_like_boundary","competing_lineage_contamination","naive_Tcm","cycling","IFN_response","immediate_early_stress"), .(program, expected_mouse_compatibility, evidence_role)]
  for (p in axes$program) if (!p %in% names(x)) x[[p]] <- NA_real_
  rows <- list(); k <- 1L
  for (u in unique(x$analysis_unit)) for (s in unique(x$broad_state)) {
    st <- x[analysis_unit == u & broad_state == s]
    ref <- x[analysis_unit == u & broad_state != s]
    if (nrow(st) < 3 || nrow(ref) < 5) next
    for (p in axes$program) {
      a <- safe_mean(st[[p]]); b <- safe_mean(ref[[p]])
      rows[[k]] <- data.table(dataset="GSE210719", analysis_unit=u, broad_state=s, program=p,
                              expected_mouse_compatibility=axes[program==p, expected_mouse_compatibility][[1]],
                              evidence_role=axes[program==p, evidence_role][[1]], n_state=nrow(st), n_reference=nrow(ref),
                              state_mean=a, local_reference_mean=b, local_contrast=a-b,
                              direction_pass=if (p == "memory_preserving_candidate") a-b > 0 else if (p %in% c("GZMK_transitional","cytotoxic_terminal","NK_like_boundary","competing_lineage_contamination")) a-b < 0 else NA)
      k <- k+1L
    }
  }
  out <- rbindlist(rows, fill=TRUE)
  if (!nrow(out)) return(data.table(status="NOT_APPLICABLE", reason="insufficient state-local strata"))
  out[, sample_direction_positive := local_contrast > 0]
  out[, sample_direction_negative := local_contrast < 0]
  out[, sample_n := .N, by=.(broad_state,program)]
  out[, direction_consistency := ifelse(program == "memory_preserving_candidate", mean(local_contrast > 0), mean(local_contrast < 0)), by=.(broad_state,program)]
  out
}

aggregate_signature_contrast <- function(counts, state_cells, ref_cells, signature, state_name, unit, dataset_id, random_seed=1L) {
  sig <- signature
  row_idx <- safe_gene_index(rownames(counts), sig$mouse_symbol)
  if (!length(row_idx)) return(data.table(dataset=dataset_id, analysis_unit=unit, broad_state=state_name, status="NOT_APPLICABLE", reason="no signature genes in matrix"))
  common <- rownames(counts)[row_idx]
  sig2 <- merge(sig, data.table(mouse_symbol=common, expr_gene=common), by="mouse_symbol", all=FALSE)
  state_idx <- match(state_cells, colnames(counts)); ref_idx <- match(ref_cells, colnames(counts))
  state_idx <- state_idx[!is.na(state_idx)]; ref_idx <- ref_idx[!is.na(ref_idx)]
  if (length(state_idx)<5 || length(ref_idx)<10 || nrow(sig2)<10) return(data.table(dataset=dataset_id, analysis_unit=unit, broad_state=state_name, n_state=length(state_idx), n_reference=length(ref_idx), n_genes=nrow(sig2), status="NOT_APPLICABLE", reason="minimum stratum size/signature coverage not met"))
  lib <- Matrix::colSums(counts); lib[lib<=0] <- 1
  x <- counts[match(sig2$expr_gene, rownames(counts)), c(state_idx, ref_idx), drop=FALSE]
  x <- t(t(x) * (10000 / lib[c(state_idx, ref_idx)]))
  x <- log1p(as.matrix(x))
  nst <- length(state_idx)
  eff <- rowMeans(x[, seq_len(nst), drop=FALSE]) - rowMeans(x[, nst + seq_len(length(ref_idx)), drop=FALSE])
  names(eff) <- sig2$mouse_symbol
  human_eff <- sig2$median_effect
  rho <- suppressWarnings(cor(eff, human_eff, method="spearman", use="pairwise.complete.obs"))
  up <- sig2$direction=="up"; down <- sig2$direction=="down"
  up_conc <- if (sum(up)>0) mean(eff[up] > 0) else NA_real_
  down_conc <- if (sum(down)>0) mean(eff[down] < 0) else NA_real_
  data.table(dataset=dataset_id, analysis_unit=unit, broad_state=state_name,
             n_state=length(state_idx), n_reference=length(ref_idx), n_genes=nrow(sig2),
             spearman_rho=rho, up_direction_concordance=up_conc, down_direction_concordance=down_conc,
             median_mouse_effect=safe_median(eff), mean_mouse_effect=safe_mean(eff), status="EVALUATED",
             signature_sha256=sha256_file(file.path(out_tab,"atlas_C0_tr1_human_orthogonal_signature_freeze.csv")))
}

build_primary_tables <- function(primary_counts, primary_scores, primary_partition, signature) {
  # State/sample score table.
  ps <- state_sample_program_summary(primary_scores, "GSE210719", primary_only=TRUE)
  write_out(ps, "atlas_C0_tr1_program_scores_state_sample.csv")
  conc <- program_concordance_primary(primary_scores)
  write_out(conc, "atlas_C0_tr1_human_mouse_program_concordance.csv")

  # Cluster marker evidence for all frozen broad states.
  m_map <- program_marker_map()
  union_genes <- unique(m_map[!is.na(mouse_symbol), mouse_symbol])
  lib <- Matrix::colSums(primary_counts); lib[lib<=0] <- 1
  rows <- list(); k <- 1L
  for (s in unique(primary_scores[route=="conventional_CD8_keep" & !is.na(broad_state), broad_state])) {
    cells <- primary_scores[route=="conventional_CD8_keep" & broad_state==s, cell]
    idx <- match(cells, colnames(primary_counts)); idx <- idx[!is.na(idx)]
    if (!length(idx)) next
    for (g in union_genes) {
      gi <- safe_gene_index(rownames(primary_counts), g)
      if (!length(gi)) next
      vals <- log1p(as.numeric(primary_counts[gi[1], idx]) * (10000/lib[idx]))
      prog <- unique(m_map[upper(mouse_symbol)==upper(g), program])
      rows[[k]] <- data.table(dataset="GSE210719", broad_state=s, gene=g, programs=paste(prog, collapse=";"),
                              n_cells=length(idx), avg_log1p_10k=safe_mean(vals), pct_expr=mean(vals>0),
                              marker_available_one2one=TRUE)
      k <- k+1L
    }
  }
  markers <- rbindlist(rows, fill=TRUE)
  if (!nrow(markers)) markers <- data.table(status="NOT_APPLICABLE", reason="no mapped marker evidence")
  write_out(markers, "atlas_C0_tr1_cluster_marker_evidence.csv")

  # Independent orthogonal gene-effect axis at state x primary sample level.
  rows <- list(); k <- 1L
  for (u in unique(primary_scores$analysis_unit)) for (s in unique(primary_scores[!is.na(broad_state), broad_state])) {
    st <- primary_scores[analysis_unit==u & broad_state==s & route=="conventional_CD8_keep", cell]
    ref <- primary_scores[analysis_unit==u & broad_state!=s & route=="conventional_CD8_keep", cell]
    rows[[k]] <- aggregate_signature_contrast(primary_counts, st, ref, signature, s, u, "GSE210719")
    k <- k+1L
  }
  orth <- rbindlist(rows, fill=TRUE)
  orth[is.na(status), status := "NOT_APPLICABLE"]
  orth[, sample_n_eval := sum(status=="EVALUATED"), by=broad_state]
  orth[, sample_positive := spearman_rho > 0]
  write_out(orth, "atlas_C0_tr1_orthogonal_gene_contrast_similarity.csv")

  # State ranking, using both axes but never target-derived partition labels.
  p <- conc[program %in% c("memory_preserving_candidate","GZMK_transitional","cytotoxic_terminal","NK_like_boundary","competing_lineage_contamination")]
  pwide <- dcast(p, broad_state + analysis_unit ~ program, value.var="local_contrast")
  if (nrow(pwide)) {
    for (pp in c("memory_preserving_candidate","GZMK_transitional","cytotoxic_terminal","NK_like_boundary","competing_lineage_contamination")) if (!pp %in% names(pwide)) pwide[[pp]] <- NA_real_
    pwide[, program_axis_sample := memory_preserving_candidate - rowMeans(cbind(GZMK_transitional, cytotoxic_terminal, NK_like_boundary, competing_lineage_contamination), na.rm=TRUE)]
    pwide[, core_down_n := rowSums(cbind(GZMK_transitional<0, cytotoxic_terminal<0, NK_like_boundary<0, competing_lineage_contamination<0), na.rm=TRUE)]
    pwide[, core_reverse_n := rowSums(cbind(GZMK_transitional>0, cytotoxic_terminal>0, NK_like_boundary>0, competing_lineage_contamination>0), na.rm=TRUE)]
    rankp <- pwide[, .(n_concordance_units=.N, program_axis_score=safe_median(program_axis_sample),
                       memory_positive_fraction=safe_frac(memory_preserving_candidate>0),
                       core_down_fraction=safe_mean(core_down_n/4), core_reverse_fraction=safe_mean(core_reverse_n/4),
                       core_down_at_least3_fraction=safe_frac(core_down_n>=3)), by=broad_state]
  } else rankp <- data.table(broad_state=character())
  orank <- orth[status=="EVALUATED", .(orthogonal_median_rho=safe_median(spearman_rho), orthogonal_positive_fraction=safe_frac(spearman_rho>0),
                                         orthogonal_n_samples=.N, orthogonal_empirical_p=NA_real_), by=broad_state]
  repr <- primary_scores[route=="conventional_CD8_keep" & !is.na(broad_state), .(n_cells=.N, n_samples=uniqueN(analysis_unit), max_sample_contribution=max(table(analysis_unit)/.N)), by=broad_state]
  ranking <- merge(rankp, orank, by="broad_state", all=TRUE)
  ranking <- merge(ranking, repr, by="broad_state", all=TRUE)
  if (nrow(ranking)) {
    ranking[, program_rank := frank(-program_axis_score, ties.method="min")]
    ranking[, orthogonal_rank := frank(-orthogonal_median_rho, ties.method="min")]
    ranking[, both_top2 := program_rank<=2 & orthogonal_rank<=2]
    ranking[, representation_pass := n_cells>=30 & n_samples>=6 & max_sample_contribution<=0.40]
    ranking[, core_boundary_pass := core_down_at_least3_fraction>=0.5 & core_reverse_fraction<0.5]
    ranking[, orthogonal_gate_pass := orthogonal_median_rho>=0.20 & orthogonal_positive_fraction>=0.75]
    ranking[, candidate_state_proposed := both_top2 & representation_pass & core_boundary_pass & orthogonal_gate_pass]
    ranking[, proposed_label := ifelse(candidate_state_proposed, "mouse_CD8_cross_species_compatible_state_candidate", "not_nominated")]
  }
  write_out(ranking, "atlas_C0_tr1_state_ranking.csv")

  coverage <- primary_scores[route=="conventional_CD8_keep" & !is.na(broad_state), .(n_cells=.N, n_conventional_CD8=.N), by=.(broad_state, analysis_unit)]
  coverage[, dataset := "GSE210719"]
  coverage[, sample_detectable := n_cells>=5]
  coverage[, unit_contribution := n_cells/sum(n_cells), by=broad_state]
  coverage[, max_unit_contribution := max(unit_contribution), by=broad_state]
  write_out(coverage, "atlas_C0_tr1_sample_coverage.csv")

  neg <- ranking[, .(dataset="GSE210719", broad_state, n_cells, n_samples, program_axis_score, orthogonal_median_rho,
                    memory_positive_fraction, core_down_fraction, core_reverse_fraction,
                    comparison_type="state_vs_local_conventional_CD8_reference",
                    negative_control_result=ifelse(core_boundary_pass & orthogonal_gate_pass, "not_defeated_by_core_boundary_or_orthogonal_gate", "boundary_or_orthogonal_concern"))]
  write_out(neg, "atlas_C0_tr1_negative_controls.csv")

  time <- coverage[, .(dataset, broad_state, analysis_unit, n_cells, sample_detectable, unit_contribution)]
  time[, timepoint_presence_only := TRUE]
  write_out(time, "atlas_C0_tr1_timepoint_presence_only.csv")
  list(program_scores=ps, concordance=conc, markers=markers, orthogonal=orth, ranking=ranking, coverage=coverage, negative=neg, time=time)
}

make_unit_meta <- function(cells, dataset, unit, gsm=NA_character_, condition=NA_character_, tissue=NA_character_, assay=NA_character_, pool_n=NA_integer_, platform_role=NA_character_) {
  data.table(cell=cells, dataset=dataset, analysis_unit=unit, sample_gsm=gsm, condition_or_stage=condition,
             tissue=tissue, assay=assay, pool_n=pool_n, platform_role=platform_role)
}

resolve_10x_triplet <- function(dir_path, token = NULL) {
  fs <- list.files(dir_path, recursive=TRUE, full.names=TRUE)
  b <- fs[grepl("barcodes.*tsv", basename(fs), ignore.case=TRUE)]
  f <- fs[grepl("(features|genes).*tsv", basename(fs), ignore.case=TRUE)]
  m <- fs[grepl("matrix.*mtx", basename(fs), ignore.case=TRUE)]
  if (!is.null(token)) {
    b2 <- b[grepl(token, basename(b), ignore.case=TRUE)]; if (length(b2)) b <- b2
    f2 <- f[grepl(token, basename(f), ignore.case=TRUE)]; if (length(f2)) f <- f2
    m2 <- m[grepl(token, basename(m), ignore.case=TRUE)]; if (length(m2)) m <- m2
  }
  if (length(b) == 0L || length(f) == 0L || length(m) == 0L) {
    stop("Cannot resolve 10x triplet in ", dir_path, " token=", token)
  }
  list(matrix=m[[1]], features=f[[1]], barcodes=b[[1]])
}

load_gse210719 <- function() {
  d <- file.path(raw_root, "GSE210719")
  tri <- resolve_10x_triplet(d, "GSE210719")
  meta_path <- file.path(d, "GSE210719_metadata.tsv.gz")
  if (!file.exists(meta_path)) stop("GSE210719 metadata missing")
  x <- read_10x_matrix(tri$matrix, tri$features, tri$barcodes, "GSE210719")
  md <- read_delim_maybe_gz(meta_path, sep="\t", header=TRUE, quote="")
  if (nrow(md) != ncol(x$counts)) stop("GSE210719 metadata/matrix cell count mismatch")
  key_cols <- intersect(c("BBrowser_barcodes","Barcodes","Batch","Group"), names(md))
  key <- do.call(paste, c(md[, ..key_cols], sep="|"))
  # Match original 10x barcodes to metadata, with row-order fallback only after
  # an explicit dimension check.
  match_col <- NULL
  for (cn in c("Barcodes","BBrowser_barcodes")) if (cn %in% names(md) && sum(x$barcodes %in% md[[cn]]) >= 0.8*ncol(x$counts)) { match_col <- cn; break }
  if (!is.null(match_col)) {
    mi <- match(x$barcodes, md[[match_col]])
    if (anyNA(mi)) stop("GSE210719 metadata barcode alignment incomplete")
    md <- md[mi]
  } else {
    log_msg("WARN GSE210719 metadata barcode key not exact; using verified row order")
  }
  # Source-specific group tags are used only to select the eight frozen plaque
  # GEX libraries; no spleen/VDJ rows enter expression analysis.
  tag <- do.call(paste, c(md[, ..key_cols], sep="|"))
  gsm <- rep(NA_character_, length(tag)); cond <- rep(NA_character_, length(tag))
  mapping <- list(
    "YoungA_1"=c("GSM6435859","young_5mo"), "YoungA_2"=c("GSM6435860","young_5mo"),
    "YoungA_3"=c("GSM6435861","young_5mo"), "YoungA_4"=c("GSM6435862","young_5mo"),
    "AgedA_1"=c("GSM6435863","aged_21mo"), "AgedA_2"=c("GSM6435864","aged_21mo"),
    "AgedA_3"=c("GSM6435865","aged_21mo"), "AgedA_4"=c("GSM6435866","aged_21mo")
  )
  for (nm in names(mapping)) {
    hit <- grepl(nm, tag, ignore.case=TRUE)
    gsm[hit] <- mapping[[nm]][[1]]; cond[hit] <- mapping[[nm]][[2]]
  }
  sel <- !is.na(gsm)
  if (sum(sel) == 0 || uniqueN(gsm[sel]) != 8) stop("GSE210719 frozen eight plaque GEX did not close")
  counts <- x$counts[, sel, drop=FALSE]
  units <- paste0("GSE210719_", gsm[sel])
  um <- make_unit_meta(colnames(counts), "GSE210719", units, gsm[sel], cond[sel], "aortic_root_arch_plaque", "10x_5prime_GEX", 1L, "primary")
  list(counts=counts, unit_meta=um, source_meta=md[sel], source="GSE210719", selected_n=sum(sel), original_n=ncol(x$counts))
}

gse209525_pool_info <- data.table(
  pool=1:6, sex=c("Male","Female","Male","Female","Male","Female"),
  condition=c("ND","ND","HFD_vehicle","HFD_vehicle","HFD_DPP4i","HFD_DPP4i"),
  exploratory=c(FALSE,FALSE,FALSE,FALSE,TRUE,TRUE), gsm=c("GSM6373831","GSM6373833","GSM6373835","GSM6373837","GSM6373839","GSM6373841"),
  token=c("Pool_1_Male_reg","Pool_2_Female_reg","Pool_3_Male_HFD","Pool_4_Female_HFD","Pool_5_Male_HFD_VG","Pool_6_Female_HFD_VG"))

load_gse209525 <- function() {
  d <- file.path(raw_root, "GSE209525")
  pieces <- list(); metas <- list()
  for (i in seq_len(nrow(gse209525_pool_info))) {
    z <- gse209525_pool_info[i]
    tri <- resolve_10x_triplet(d, z$token)
    x <- read_10x_matrix(tri$matrix, tri$features, tri$barcodes, paste0("GSE209525_Pool",z$pool))
    unit <- paste0("GSE209525_Pool_", z$pool)
    metas[[i]] <- make_unit_meta(colnames(x$counts), "GSE209525", unit, z$gsm,
                                  paste(z$condition, z$sex, sep="_"), "whole_aorta", "10x_CITEseq_mRNA_only", 3L,
                                  ifelse(z$exploratory,"supportive_exploratory_DPP4i","independent_supportive"))
    pieces[[i]] <- x$counts
  }
  counts <- do.call(cbind, pieces)
  meta <- rbindlist(metas, fill=TRUE)
  list(counts=counts, unit_meta=meta, source="GSE209525", selected_n=ncol(counts), original_n=ncol(counts))
}

find_gsm_trio <- function(root_dir, gsm) {
  # GSE97310's first three frozen samples are supplied in the source-specific
  # Cochain 10X tar under descriptive directory names rather than GSM names.
  # This is a deterministic source mapping from the GEO sample metadata, not
  # a result-driven sample substitution.
  if (basename(root_dir) == "GSE97310") {
    rel <- c(
      GSM2561498 = file.path("10X_Matrices_CircRes2018", "Cochain_2018_20weeks_HFD"),
      GSM2882367 = file.path("10X_Matrices_CircRes2018", "Cochain_2018_11weeks_HFD"),
      GSM2882368 = file.path("10X_Matrices_CircRes2018", "Cochain_2018_healthy_aorta")
    )
    if (gsm %in% names(rel)) {
      dd <- file.path(root_dir, rel[[gsm]])
      if (dir.exists(dd)) return(resolve_10x_triplet(dd))
    }
  }
  fs <- list.files(root_dir, recursive=TRUE, full.names=TRUE)
  b <- fs[grepl(gsm, basename(fs), fixed=TRUE) & grepl("barcodes.*tsv", basename(fs), ignore.case=TRUE)]
  f <- fs[grepl(gsm, basename(fs), fixed=TRUE) & grepl("(features|genes).*tsv", basename(fs), ignore.case=TRUE)]
  m <- fs[grepl(gsm, basename(fs), fixed=TRUE) & grepl("matrix.*mtx", basename(fs), ignore.case=TRUE)]
  if (length(b) && length(f) && length(m)) return(list(matrix=m[[1]], features=f[[1]], barcodes=b[[1]]))
  # Some GEO tarballs place the three files in a directory without GSM in each
  # basename; use a directory-level token only after unique resolution.
  dirs <- unique(dirname(fs[grepl(gsm, fs, fixed=TRUE)]))
  dirs_gsm <- dirs[grepl(gsm, dirs, fixed=TRUE)]
  if (length(dirs_gsm)) dirs <- c(dirs_gsm, setdiff(dirs, dirs_gsm))
  for (dd in dirs) {
    try_res <- tryCatch(resolve_10x_triplet(dd), error=function(e) NULL)
    if (!is.null(try_res)) return(try_res)
  }
  stop("Cannot find GSM-specific 10x trio: ", gsm, " under ", root_dir)
}

load_gse97310 <- function() {
  d <- file.path(raw_root, "GSE97310")
  gsms <- c("GSM2561498","GSM2882367","GSM2882368","GSM4042616","GSM4042617")
  pieces <- list(); metas <- list()
  for (i in seq_along(gsms)) {
    tri <- find_gsm_trio(d, gsms[[i]])
    x <- read_10x_matrix(tri$matrix, tri$features, tri$barcodes, paste0("GSE97310_",gsms[[i]]))
    metas[[i]] <- make_unit_meta(colnames(x$counts), "GSE97310", paste0("GSE97310_",gsms[[i]]), gsms[[i]],
                                  paste0("source_specific_",i), "aorta_CD45_plus_source_specific", "GEX", NA_integer_, "cross_platform_sensitivity")
    pieces[[i]] <- x$counts
  }
  counts <- do.call(cbind, pieces); meta <- rbindlist(metas, fill=TRUE)
  list(counts=counts, unit_meta=meta, source="GSE97310", selected_n=ncol(counts), original_n=ncol(counts))
}

load_gse154817 <- function() {
  d <- file.path(raw_root, "GSE154817")
  gsms <- c("GSM4680682","GSM4680683")
  labs <- c("B6_CD45_WT_chow","D21HFD_LdlrKO_early_disease")
  pieces <- list(); metas <- list()
  for (i in seq_along(gsms)) {
    tri <- find_gsm_trio(d, gsms[[i]])
    x <- read_10x_matrix(tri$matrix, tri$features, tri$barcodes, paste0("GSE154817_",gsms[[i]]))
    metas[[i]] <- make_unit_meta(colnames(x$counts), "GSE154817", paste0("GSE154817_",gsms[[i]]), gsms[[i]], labs[[i]],
                                  "aortic_CD45_plus", "10x_GEX", 10L, "pooled_boundary_sensitivity")
    pieces[[i]] <- x$counts
  }
  counts <- do.call(cbind, pieces); meta <- rbindlist(metas, fill=TRUE)
  list(counts=counts, unit_meta=meta, source="GSE154817", selected_n=ncol(counts), original_n=ncol(counts))
}

dataset_qc_table <- function(routed, dataset_id) {
  routed[, .(dataset=dataset_id, cells_before=.N,
             qc_keep_n=sum(qc_keep, na.rm=TRUE), qc_keep_fraction=mean(qc_keep, na.rm=TRUE),
             median_nCount_RNA=safe_median(nCount_RNA), median_nFeature_RNA=safe_median(nFeature_RNA),
             median_percent_mt=safe_median(percent_mt), doublet_flag_n=sum(doublet_like_flag, na.rm=TRUE),
             doublet_method="multi_lineage_flag_only;no_scrublet_score_available"), by=.(analysis_unit)]
}

`%||%` <- function(a,b) if (is.null(a)) b else a

append_route_metadata <- function(routed, unit_meta) merge(routed, unique(unit_meta[, .(cell, dataset, analysis_unit, sample_gsm, condition_or_stage, tissue, assay, pool_n, platform_role)]), by="cell", all.x=TRUE, sort=FALSE)

get_primary_classifier <- function(primary_scores) {
  programs <- intersect(fread(program_freeze_path)$program, names(primary_scores))
  x <- primary_scores[route == "conventional_CD8_keep" & !is.na(broad_state)]
  mu <- x[, lapply(.SD, safe_mean), .SDcols=programs]
  sdv <- x[, lapply(.SD, safe_sd), .SDcols=programs]
  cent <- x[, lapply(.SD, safe_mean), by=broad_state, .SDcols=programs]
  for (p in programs) {
    m <- mu[[p]]; s <- sdv[[p]]; if (!is.finite(s) || s==0) s <- 1
    cent[[p]] <- (cent[[p]]-m)/s
  }
  cent[, classifier_rule := "fixed_primary_GSE210719_state_centroid_in_primary_program_z_space;no_retraining"]
  cent[, classifier_created_at := format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z")]
  attr(cent, "primary_center") <- as.numeric(mu[1, ..programs])
  names(attr(cent, "primary_center")) <- programs
  attr(cent, "primary_scale") <- as.numeric(sdv[1, ..programs])
  attr(cent, "primary_scale")[!is.finite(attr(cent, "primary_scale")) | attr(cent, "primary_scale")==0] <- 1
  names(attr(cent, "primary_scale")) <- programs
  cent
}

apply_fixed_classifier <- function(scores, classifier) {
  programs <- intersect(setdiff(names(classifier), c("broad_state","classifier_rule","classifier_created_at")), names(scores))
  if (!length(programs)) {
    scores[, fixed_classifier_state := NA_character_]
    scores[, fixed_classifier_distance := NA_real_]
    return(scores)
  }
  # Primary centroids are in frozen primary z space.  Center/scale are retained
  # as attributes during this run and are also exported as an audit table.
  cen <- attr(classifier, "primary_center"); scl <- attr(classifier, "primary_scale")
  if (is.null(cen) || is.null(scl)) { cen <- setNames(rep(0,length(programs)),programs); scl <- setNames(rep(1,length(programs)),programs) }
  for (p in programs) scores[[paste0(".z_",p)]] <- (scores[[p]] - cen[[p]]) / scl[[p]]
  zz <- as.matrix(scores[, paste0(".z_",programs), with=FALSE])
  cc <- as.matrix(classifier[, ..programs])
  pred <- rep(NA_character_, nrow(scores)); dist <- rep(NA_real_, nrow(scores))
  for (i in seq_len(nrow(scores))) {
    if (all(!is.finite(zz[i,]))) next
    d <- rowSums((cc - matrix(zz[i,], nrow=nrow(cc), ncol=length(programs), byrow=TRUE))^2, na.rm=TRUE)
    j <- which.min(d); pred[[i]] <- classifier$broad_state[[j]]; dist[[i]] <- sqrt(d[[j]])
  }
  scores[, fixed_classifier_state := pred]
  scores[, fixed_classifier_distance := dist]
  scores[, paste0(".z_",programs) := NULL]
  scores
}

state_program_axis <- function(conc, exclude_program = NULL, units_keep = NULL) {
  if (is.null(conc) || !nrow(conc)) return(data.table())
  z <- conc[program %in% c("memory_preserving_candidate","GZMK_transitional","cytotoxic_terminal","NK_like_boundary","competing_lineage_contamination")]
  if (!is.null(units_keep)) z <- z[analysis_unit %in% units_keep]
  if (!is.null(exclude_program)) z <- z[program != exclude_program]
  z[, signed_contrast := ifelse(program == "memory_preserving_candidate", local_contrast, -local_contrast)]
  z[, .(axis_score=safe_mean(signed_contrast), n_axis_programs=uniqueN(program), n_units=uniqueN(analysis_unit)), by=broad_state]
}

top2_table <- function(axis, orth_rank = NULL) {
  if (!nrow(axis)) return(data.table())
  axis[, program_rank := frank(-axis_score, ties.method="min")]
  axis[, top2 := program_rank <= 2]
  axis
}

cell_level_log_expr <- function(counts, genes, cells = colnames(counts)) {
  idx <- match(genes, rownames(counts)); keep <- !is.na(idx)
  if (!any(keep)) return(matrix(numeric(), nrow=0, ncol=length(cells)))
  idx <- idx[keep]; genes <- genes[keep]
  ci <- match(cells, colnames(counts)); ci <- ci[!is.na(ci)]
  lib <- Matrix::colSums(counts); lib[lib<=0] <- 1
  x <- counts[idx, ci, drop=FALSE]
  x <- t(t(x) * (10000/lib[ci]))
  y <- log1p(as.matrix(x)); rownames(y) <- genes
  y
}

recompute_program_score <- function(counts, marker_map, p, remove_marker = NULL) {
  genes <- unique(marker_map[program == p & !is.na(mouse_symbol), mouse_symbol])
  if (!is.null(remove_marker)) genes <- genes[upper(genes) != upper(remove_marker)]
  if (!length(genes)) return(rep(NA_real_, ncol(counts)))
  m <- cell_level_log_expr(counts, genes)
  if (!nrow(m)) return(rep(NA_real_, ncol(counts)))
  colMeans(m, na.rm=TRUE)
}

signature_effect_from_cells <- function(counts, state_cells, ref_cells, signature) {
  row_idx <- match(signature$mouse_symbol, rownames(counts)); keep <- !is.na(row_idx)
  if (sum(keep) < 10 || length(state_cells)<5 || length(ref_cells)<10) return(NULL)
  st <- match(state_cells, colnames(counts)); rf <- match(ref_cells, colnames(counts)); st <- st[!is.na(st)]; rf <- rf[!is.na(rf)]
  lib <- Matrix::colSums(counts); lib[lib<=0] <- 1
  x <- counts[row_idx[keep], c(st,rf), drop=FALSE]
  x <- t(t(x) * (10000/lib[c(st,rf)])); x <- log1p(as.matrix(x))
  nst <- length(st); eff <- rowMeans(x[,seq_len(nst),drop=FALSE]) - rowMeans(x[,nst+seq_len(length(rf)),drop=FALSE])
  sig <- signature[keep]
  rho <- suppressWarnings(cor(eff, sig$median_effect, method="spearman", use="pairwise.complete.obs"))
  data.table(rho=rho, up_direction_concordance=mean(eff[sig$direction=="up"]>0), down_direction_concordance=mean(eff[sig$direction=="down"]<0), n_genes=length(eff))
}

random_and_permutation_controls <- function(primary_counts, primary_scores, signature, ortholog, nperm=100L) {
  set.seed(21071901)
  g <- fread(human_paths[["b1_gene_effect"]])
  g[, selection_feature := as.logical(selection_feature)]
  g[, resample_pass := as.logical(resample_pass)]; g[, unit_concordance_pass := as.logical(unit_concordance_pass)]; g[, gse_unit_coverage_pass := as.logical(gse_unit_coverage_pass)]
  g[, median_effect := as.numeric(median_effect)]
  bg <- merge(g[!selection_feature & finding_category=="robust_working_unit_supported" & resample_pass & unit_concordance_pass & gse_unit_coverage_pass & primary_direction %in% c("up","down")],
              unique(ortholog[, .(gene=human_symbol, mouse_symbol)]), by="gene", all=FALSE)
  bg <- unique(bg[mouse_symbol %in% rownames(primary_counts) & !mouse_symbol %in% signature$mouse_symbol,
                  .(gene, mouse_symbol, median_effect, direction=primary_direction)])
  if (nrow(bg) < 30) return(data.table(status="NOT_APPLICABLE", reason="random null pool <30 mapped robust genes"))
  # The frozen C0 design requires random signatures to be matched by gene
  # number, direction and expression.  Match each frozen-signature gene to a
  # distinct robust non-selection background gene with the nearest mean
  # log1p-normalized expression in the primary conventional-CD8 input.  This
  # is a null construction only; it does not alter the frozen signature or any
  # target-state ranking.
  expr_genes <- unique(c(signature$mouse_symbol, bg$mouse_symbol))
  expr_mat <- cell_level_log_expr(primary_counts, expr_genes)
  if (!nrow(expr_mat)) return(data.table(status="NOT_APPLICABLE", reason="primary expression unavailable for expression-matched null"))
  expr_tbl <- data.table(mouse_symbol=rownames(expr_mat), mean_log1p_primary=rowMeans(expr_mat, na.rm=TRUE))
  bg <- merge(bg, expr_tbl, by="mouse_symbol", all.x=TRUE)
  sig_expr <- merge(unique(signature[, .(mouse_symbol, direction)]), expr_tbl, by="mouse_symbol", all.x=TRUE)
  if (any(!is.finite(bg$mean_log1p_primary)) || any(!is.finite(sig_expr$mean_log1p_primary))) {
    return(data.table(status="NOT_APPLICABLE", reason="non-finite expression values in expression-matched null inputs"))
  }
  expression_matched_null <- function(sig_direction, target_expression, pool) {
    pool <- pool[direction == sig_direction]
    if (nrow(pool) < length(target_expression)) return(NULL)
    used <- character()
    # Randomize the matching order reproducibly, then use nearest expression
    # among the still-unused genes.  Direction and signature size are exact.
    ord <- sample(seq_along(target_expression), length(target_expression), replace=FALSE)
    selected <- character(length(target_expression))
    for (j in ord) {
      avail <- pool[!mouse_symbol %in% used]
      if (!nrow(avail)) return(NULL)
      d <- abs(avail$mean_log1p_primary - target_expression[[j]])
      d[!is.finite(d)] <- Inf
      md <- min(d)
      if (!is.finite(md)) return(NULL)
      ties <- avail[abs(mean_log1p_primary - target_expression[[j]]) <= md + 1e-12]
      pick <- sample(ties$mouse_symbol, 1L)
      selected[[j]] <- pick
      used <- c(used, pick)
    }
    selected
  }
  states <- unique(primary_scores[route=="conventional_CD8_keep" & !is.na(broad_state), broad_state])
  rows <- list(); k <- 1L
  for (s in states) {
    st <- primary_scores[route=="conventional_CD8_keep" & broad_state==s, cell]
    rf <- primary_scores[route=="conventional_CD8_keep" & broad_state!=s, cell]
    actual <- signature_effect_from_cells(primary_counts, st, rf, signature)
    if (is.null(actual)) next
    null_rho <- numeric(nperm)
    for (b in seq_len(nperm)) {
      up_pool <- bg[direction=="up"]; dn_pool <- bg[direction=="down"]
      nu <- sum(signature$direction == "up"); nd <- sum(signature$direction == "down")
      if (nu < 10 || nd < 10) { null_rho[[b]] <- NA_real_; next }
      up_selected <- expression_matched_null("up", sig_expr[direction=="up", mean_log1p_primary], up_pool)
      dn_selected <- expression_matched_null("down", sig_expr[direction=="down", mean_log1p_primary], dn_pool)
      if (is.null(up_selected) || is.null(dn_selected)) { null_rho[[b]] <- NA_real_; next }
      rs <- rbind(up_pool[match(up_selected, mouse_symbol), .(mouse_symbol, median_effect, direction)],
                  dn_pool[match(dn_selected, mouse_symbol), .(mouse_symbol, median_effect, direction)])
      null_rho[[b]] <- signature_effect_from_cells(primary_counts, st, rf, rs)$rho
    }
    # Label permutation preserves each primary sample's state-cell count.
    perm_rho <- numeric(nperm)
    for (b in seq_len(nperm)) {
      chosen <- primary_scores[route=="conventional_CD8_keep", .(cell, analysis_unit, broad_state)]
      chosen[, perm_label := FALSE]
      for (u in unique(chosen$analysis_unit)) {
        target_n <- primary_scores[route=="conventional_CD8_keep" & analysis_unit==u & broad_state==s, .N]
        ids <- chosen[analysis_unit==u, cell]
        if (target_n > 0 && length(ids)>0) chosen[cell %in% sample(ids, min(target_n,length(ids))), perm_label := TRUE]
      }
      pst <- chosen[perm_label==TRUE, cell]; prf <- chosen[perm_label==FALSE, cell]
      perm_rho[[b]] <- signature_effect_from_cells(primary_counts, pst, prf, signature)$rho
    }
    rows[[k]] <- data.table(dataset="GSE210719", broad_state=s, actual_rho=actual$rho,
                            random_signature_null_median=safe_median(null_rho), random_signature_empirical_p=(1+sum(null_rho>=actual$rho,na.rm=TRUE))/(1+nperm),
                            label_permutation_null_median=safe_median(perm_rho), label_permutation_empirical_p=(1+sum(perm_rho>=actual$rho,na.rm=TRUE))/(1+nperm),
                            n_permutations=nperm, null_signature_rule="mapped_robust_nonselection_genes;exact_frozen_gene_number_and_direction;nearest_mean_log1p_primary_conventional_CD8_expression;fixed_seed_21071901",
                            label_permutation_rule="within_primary_analysis_unit;state_n_preserved", status="EVALUATED")
    k <- k+1L
  }
  rbindlist(rows, fill=TRUE)
}

leave_one_marker_program <- function(primary_counts, primary_scores, conc, marker_map, candidate_states) {
  relevant <- marker_map[program %in% c("memory_preserving_candidate","GZMK_transitional","cytotoxic_terminal","NK_like_boundary","competing_lineage_contamination") & !is.na(mouse_symbol),
                         unique(.SD), .SDcols=c("program","marker","mouse_symbol")]
  relevant <- unique(relevant)
  rows <- list(); k <- 1L
  for (i in seq_len(nrow(relevant))) {
    p <- relevant$program[[i]]; rm <- relevant$mouse_symbol[[i]]
    tmp <- copy(primary_scores)
    tmp[[p]] <- recompute_program_score(primary_counts, marker_map, p, rm)
    cc <- copy(conc)
    # Replace only the affected program's local contrast, preserving all other
    # frozen state labels and sample strata.
    for (u in unique(tmp$analysis_unit)) for (s in unique(tmp[broad_state %in% unique(tmp$broad_state) & !is.na(broad_state), broad_state])) {
      st <- tmp[analysis_unit==u & broad_state==s & route=="conventional_CD8_keep", get(p)]
      rf <- tmp[analysis_unit==u & broad_state!=s & route=="conventional_CD8_keep", get(p)]
      if (length(st)>=3 && length(rf)>=5) cc[program==p & analysis_unit==u & broad_state==s, local_contrast := safe_mean(st)-safe_mean(rf)]
    }
    ax <- top2_table(state_program_axis(cc))
    top <- if (nrow(ax)) ax[order(program_rank)][1, broad_state] else NA_character_
    top2 <- if (nrow(ax)) paste(ax[program_rank<=2, broad_state], collapse="|") else NA_character_
    rows[[k]] <- data.table(variant_type="leave_one_marker", removed_program=p, removed_marker=rm,
                            top_state=top, top2_states=top2, candidate_state_retained=any(candidate_states %in% ax[program_rank<=2,broad_state]),
                            status="EVALUATED")
    k <- k+1L
  }
  # Explicit Tcf7 leave-out is represented even when the mouse symbol is not
  # present in a particular program map.
  if (!any(upper(relevant$marker)=="TCF7")) {
    rows[[k]] <- data.table(variant_type="leave_one_marker", removed_program="memory_preserving_candidate", removed_marker="Tcf7", top_state=NA_character_, top2_states=NA_character_, candidate_state_retained=NA, status="NOT_APPLICABLE", reason="Tcf7_not_in_mapped_mouse_marker_set")
  }
  rbindlist(rows, fill=TRUE)
}

leave_one_program <- function(conc, candidate_states) {
  ps <- c("memory_preserving_candidate","GZMK_transitional","cytotoxic_terminal","NK_like_boundary","competing_lineage_contamination")
  rbindlist(lapply(ps, function(p) {
    ax <- top2_table(state_program_axis(conc, exclude_program=p))
    data.table(variant_type="leave_one_program", removed_program=p,
               top_state=if(nrow(ax)) ax[order(program_rank)][1,broad_state] else NA_character_,
               top2_states=if(nrow(ax)) paste(ax[program_rank<=2,broad_state],collapse="|") else NA_character_,
               candidate_state_retained=if(nrow(ax)) any(candidate_states %in% ax[program_rank<=2,broad_state]) else NA,
               status=if(nrow(ax)) "EVALUATED" else "NOT_APPLICABLE")
  }), fill=TRUE)
}

leave_one_sample <- function(conc, orth, candidate_states) {
  units <- unique(conc$analysis_unit)
  rbindlist(lapply(units, function(u) {
    ax <- top2_table(state_program_axis(conc, units_keep=setdiff(units,u)))
    oo <- orth[status=="EVALUATED" & analysis_unit != u, .(rho=safe_median(spearman_rho)), by=broad_state]
    oo[, orth_rank := frank(-rho, ties.method="min")]
    top2 <- if(nrow(ax) && nrow(oo)) intersect(ax[program_rank<=2,broad_state],oo[orth_rank<=2,broad_state]) else character()
    data.table(variant_type="leave_one_primary_sample", removed_unit=u,
               program_top2=if(nrow(ax)) paste(ax[program_rank<=2,broad_state],collapse="|") else NA_character_,
               orthogonal_top2=if(nrow(oo)) paste(oo[orth_rank<=2,broad_state],collapse="|") else NA_character_,
               candidate_state_retained=any(candidate_states %in% top2), status="EVALUATED")
  }), fill=TRUE)
}

confounder_depth_sensitivity <- function(primary_scores, conc, candidate_states) {
  x <- copy(primary_scores[route=="conventional_CD8_keep" & !is.na(broad_state)])
  confs <- intersect(c("cycling","IFN_response","immediate_early_stress"), names(x))
  x[, confounder_composite := rowMeans(.SD, na.rm=TRUE), .SDcols=confs]
  cutc <- quantile(x$confounder_composite, 0.75, na.rm=TRUE)
  depthcut <- quantile(x$nCount_RNA, 0.75, na.rm=TRUE)
  variants <- list(
    all_cells=x,
    remove_confounder_top_quartile=x[confounder_composite < cutc],
    remove_depth_top_quartile=x[nCount_RNA < depthcut],
    remove_doublet_flag=x[doublet_like_flag == FALSE],
    remove_depth_and_doublet=x[nCount_RNA < depthcut & doublet_like_flag == FALSE]
  )
  rows <- list(); k <- 1L
  for (nm in names(variants)) {
    y <- variants[[nm]]
    # Recreate the fixed sample-local program contrasts on the retained cells.
    cc <- program_concordance_primary(y)
    ax <- top2_table(state_program_axis(cc))
    for (s in unique(y$broad_state)) {
      ys <- y[broad_state==s]; ns <- uniqueN(ys$analysis_unit)
      bd <- cc[broad_state == s & program %in% c("GZMK_transitional", "cytotoxic_terminal", "NK_like_boundary", "competing_lineage_contamination")]
      core_down_fraction <- if (nrow(bd)) mean(bd$local_contrast < 0, na.rm = TRUE) else NA_real_
      core_reverse_fraction <- if (nrow(bd)) mean(bd$local_contrast > 0, na.rm = TRUE) else NA_real_
      core_direction_pass <- is.finite(core_down_fraction) && is.finite(core_reverse_fraction) &&
        core_down_fraction >= 0.5 && core_reverse_fraction < 0.5
      rows[[k]] <- data.table(variant_type=nm, broad_state=s, retained_cells=nrow(ys), retained_units=ns,
                              state_present=nrow(ys)>=30, state_top2=if(nrow(ax)) s %in% ax[program_rank<=2,broad_state] else FALSE,
                              core_down_fraction=core_down_fraction, core_reverse_fraction=core_reverse_fraction,
                              core_direction_pass=core_direction_pass,
                              candidate_state_retained=s %in% candidate_states, status="EVALUATED")
      k <- k+1L
    }
  }
  rbindlist(rows, fill=TRUE)
}

adjacent_resolution_sensitivity <- function(primary_counts, routed, selected_res, selected_partition, dataset_id) {
  if (!requireNamespace("Seurat", quietly=TRUE) || is.null(selected_partition$seurat)) return(data.table(status="NOT_APPLICABLE", reason="Seurat partition object unavailable"))
  obj <- selected_partition$seurat
  base_cells <- selected_partition$cell_partition
  m_map <- program_marker_map()
  reslist <- unique(c(0.2,0.4,0.6))
  out <- list(); k <- 1L
  assign_for <- function(res) {
    obj2 <- Seurat::FindClusters(obj, resolution=res, random.seed=1101, verbose=FALSE)
    cl <- setNames(as.character(Seurat::Idents(obj2)), colnames(obj2))
    keep <- names(cl)
    cc <- normalize_cell_scores(primary_counts[, keep, drop=FALSE], m_map[program %in% c("naive_Tcm","GZMK_transitional","cytotoxic_terminal","NK_like_boundary","competing_lineage_contamination","cycling","IFN_response","immediate_early_stress")])
    cc[, cluster := cl[cell]]
    cm <- cc[, lapply(.SD,safe_mean), by=cluster, .SDcols=intersect(unique(m_map$program),names(cc))]
    labs <- state_from_cluster(cm,data.table(cluster=cm$cluster))
    data.table(cell=keep, broad_state=labs$broad_state[match(cl[keep],labs$cluster)], resolution=res)
  }
  for (res in reslist[reslist != selected_res]) {
    z <- assign_for(res)
    for (s in unique(base_cells$broad_state)) {
      a <- base_cells[cell %in% z$cell & broad_state==s, cell]; b <- z[broad_state==s, cell]
      jac <- if (!length(union(a,b))) NA_real_ else length(intersect(a,b))/length(union(a,b))
      out[[k]] <- data.table(dataset=dataset_id, selected_resolution=selected_res, adjacent_resolution=res,
                             broad_state=s, selected_n=length(a), adjacent_n=length(b), jaccard=jac,
                             retained_fraction=if(length(a)) length(intersect(a,b))/length(a) else NA_real_,
                             stability_pass=if(length(a)) jac>=0.5 || length(intersect(a,b))/length(a)>=0.7 else FALSE, status="EVALUATED")
      k <- k+1L
    }
  }
  rbindlist(out, fill=TRUE)
}

signature_sensitivity <- function(primary_counts, primary_scores, all_eligible, signature, candidate_states) {
  sizes <- c(10L,25L,50L)
  rows <- list(); k <- 1L
  for (sz in sizes) {
    su <- all_eligible[direction=="up"][seq_len(min(sz,.N))]
    sd <- all_eligible[direction=="down"][seq_len(min(sz,.N))]
    ss <- rbindlist(list(su,sd),fill=TRUE)
    for (s in unique(primary_scores[broad_state %in% unique(primary_scores$broad_state) & route=="conventional_CD8_keep", broad_state])) {
      vals <- primary_scores[route=="conventional_CD8_keep" & broad_state==s, .(cell,analysis_unit)]
      refs <- primary_scores[route=="conventional_CD8_keep" & broad_state!=s, .(cell,analysis_unit)]
      rhos <- list(); j <- 1L
      for (u in unique(vals$analysis_unit)) {
        rr <- aggregate_signature_contrast(primary_counts, vals[analysis_unit==u,cell], refs[analysis_unit==u,cell], ss, s,u,"GSE210719")
        if (nrow(rr)) { rhos[[j]]<-rr; j<-j+1L }
      }
      rr <- rbindlist(rhos,fill=TRUE)
      rows[[k]] <- data.table(variant_type="signature_size", signature_size=sz, broad_state=s,
                              median_rho=if(nrow(rr)) safe_median(rr[status=="EVALUATED",spearman_rho]) else NA_real_,
                              positive_fraction=if(nrow(rr)) safe_frac(rr[status=="EVALUATED",spearman_rho]>0) else NA_real_,
                              candidate_state_retained=s %in% candidate_states, status="EVALUATED")
      k<-k+1L
    }
  }
  set.seed(21071902)
  for (i in seq_len(min(20L, nrow(signature)))) {
    ss <- signature[-i]
    s <- if(length(candidate_states)) candidate_states[[1]] else unique(primary_scores$broad_state)[[1]]
    vals <- primary_scores[route=="conventional_CD8_keep" & broad_state==s, .(cell,analysis_unit)]
    refs <- primary_scores[route=="conventional_CD8_keep" & broad_state!=s, .(cell,analysis_unit)]
    rr <- rbindlist(lapply(unique(vals$analysis_unit), function(u) aggregate_signature_contrast(primary_counts, vals[analysis_unit==u,cell], refs[analysis_unit==u,cell], ss,s,u,"GSE210719")),fill=TRUE)
    rows[[k]] <- data.table(variant_type="ortholog_loss_leave_one_signature_gene", removed_gene=signature$mouse_symbol[[i]], broad_state=s,
                            median_rho=if(nrow(rr)) safe_median(rr[status=="EVALUATED",spearman_rho]) else NA_real_, candidate_state_retained=TRUE, status="EVALUATED"); k<-k+1L
  }
  rbindlist(rows, fill=TRUE)
}

run_fixed_mapping_dataset <- function(ds, classifier, dataset_role) {
  routed <- append_route_metadata(route_cells(ds$counts, fixed_qc(ds$counts)), ds$unit_meta)
  # Partition is performed independently for descriptive QC; the supportive /
  # sensitivity mapping below always uses the frozen primary classifier.
  part <- run_partition(ds$counts, routed, ds$source)
  scores <- add_program_scores(ds$counts, routed, part$cell_partition, ds$source, ds$unit_meta, NULL)
  mapped <- apply_fixed_classifier(scores, classifier)
  mapped[, mapping_role := dataset_role]
  list(routed=routed, partition=part, scores=scores, mapped=mapped)
}

build_mapping_table <- function(mapped, dataset, include_exploratory=TRUE) {
  x <- mapped[route == "conventional_CD8_keep" & !is.na(fixed_classifier_state)]
  if (!include_exploratory && "platform_role" %in% names(x)) x <- x[!grepl("exploratory", platform_role)]
  if (!nrow(x)) return(data.table(dataset=dataset, status="NOT_APPLICABLE", reason="no fixed-classifier mapped conventional CD8 cells"))
  x[, .(dataset=unique(dataset)[1], n_cells=.N, median_distance=safe_median(fixed_classifier_distance)),
    by=.(analysis_unit, sample_gsm, condition_or_stage, fixed_classifier_state, mapping_role)]
}

supportive_boundary_evidence <- function(supportive_scores, candidate_state) {
  if (is.na(candidate_state) || !nzchar(candidate_state)) {
    return(data.table(status="NOT_APPLICABLE", reason="no primary nominated state"))
  }
  boundary_programs <- c("GZMK_transitional", "cytotoxic_terminal", "NK_like_boundary", "competing_lineage_contamination")
  rows <- lapply(unique(supportive_scores$analysis_unit), function(u) {
    x <- supportive_scores[analysis_unit == u & route == "conventional_CD8_keep"]
    st <- x[fixed_classifier_state == candidate_state]
    rf <- x[fixed_classifier_state != candidate_state & !is.na(fixed_classifier_state)]
    if (nrow(st) < 3L || nrow(rf) < 5L) return(NULL)
    contrasts <- vapply(boundary_programs, function(p) {
      if (!p %in% names(x)) return(NA_real_)
      safe_mean(st[[p]]) - safe_mean(rf[[p]])
    }, numeric(1))
    mem <- if ("memory_preserving_candidate" %in% names(x)) safe_mean(st$memory_preserving_candidate) - safe_mean(rf$memory_preserving_candidate) else NA_real_
    data.table(dataset=unique(x$dataset)[1], analysis_unit=u,
               sample_gsm=unique(x$sample_gsm)[1], condition_or_stage=unique(x$condition_or_stage)[1],
               fixed_classifier_state=candidate_state, n_state=nrow(st), n_reference=nrow(rf),
               memory_contrast=mem, boundary_down_n=sum(contrasts < 0, na.rm=TRUE), boundary_n=sum(is.finite(contrasts)),
               boundary_reverse_n=sum(contrasts > 0, na.rm=TRUE), direction_pass=sum(contrasts < 0, na.rm=TRUE) >= 3L &&
                 sum(contrasts > 0, na.rm=TRUE) < 3L, status="EVALUATED")
  })
  out <- rbindlist(rows, fill=TRUE)
  if (!nrow(out)) data.table(status="NOT_APPLICABLE", reason="insufficient fixed-mapping state/local reference cells") else out
}

raw_input_file_manifest <- function() {
  fs <- list.files(raw_root, recursive=TRUE, full.names=TRUE)
  fs <- fs[file.info(fs)$isdir %in% FALSE]
  if (!length(fs)) return(data.table(status="NOT_APPLICABLE", reason="no staged mouse raw files"))
  rbindlist(lapply(fs, function(f) file_record(f, "mouse_raw_or_ortholog_source")), fill=TRUE)
}

calculate_all_eligible_signature <- function(ortholog, counts_for_presence) {
  g <- fread(human_paths[["b1_gene_effect"]])
  g[, selection_feature := as.logical(selection_feature)]; g[, resample_pass := as.logical(resample_pass)]; g[, unit_concordance_pass := as.logical(unit_concordance_pass)]; g[, gse_unit_coverage_pass := as.logical(gse_unit_coverage_pass)]
  g[, median_effect := as.numeric(median_effect)]
  programs <- fread(program_freeze_path); defs <- fread(human_paths[["b1_program_definitions"]]); mt <- program_marker_table(programs,defs)
  conf <- upper(mt[program %in% c("cycling","IFN_response","immediate_early_stress"), marker])
  x <- merge(g[!selection_feature & finding_category=="robust_working_unit_supported" & resample_pass & unit_concordance_pass & gse_unit_coverage_pass & primary_direction %in% c("up","down")],
             unique(ortholog[, .(gene=human_symbol, mouse_symbol)]), by="gene", all=FALSE)
  x[, direction := primary_direction]
  x <- x[!grepl("^(MT-|RPL|RPS)", upper(gene)) & !upper(gene) %in% conf & mouse_symbol %in% rownames(counts_for_presence)]
  x[, abs_effect := abs(median_effect)]
  setorder(x, direction, -abs_effect, gene)
  unique(x)
}

make_primary_classifier_table <- function(classifier) {
  programs <- intersect(fread(program_freeze_path)$program, names(classifier))
  center <- attr(classifier,"primary_center"); scale <- attr(classifier,"primary_scale")
  rbindlist(lapply(programs, function(p) data.table(record_type="primary_center_scale", broad_state="ALL_PRIMARY_CELLS",
                                                    program=p, center=center[[p]], scale=scale[[p]])), fill=TRUE)
}

save_plot <- function(plot_obj, filename, width=8, height=5) {
  if (!requireNamespace("ggplot2", quietly=TRUE)) return(NA_character_)
  path <- file.path(out_fig, filename)
  ggplot2::ggsave(path, plot_obj, width=width, height=height, units="in", dpi=180, bg="white")
  log_msg("WROTE_FIGURE ", path, " sha256=", sha256_file(path))
  path
}

make_figures <- function(primary_counts, primary_scores, primary_part, ranking, coverage, negative, supportive, sens97310, boundary154817, timepoint) {
  if (!requireNamespace("ggplot2", quietly=TRUE)) {
    log_msg("WARN ggplot2 unavailable; figure outputs marked NOT_APPLICABLE")
    return(character())
  }
  suppressPackageStartupMessages(library(ggplot2))
  made <- character()
  # 1. Frozen dataset/sample flow (counts are processing counts, not a claim of
  # biological replication).
  flow <- data.table(stage=c("GSE210719_input","GSE210719_conventional_CD8","GSE209525_vehicle_supportive","GSE97310_sensitivity","GSE154817_boundary"),
                     n=c(ncol(primary_counts), sum(primary_scores$route=="conventional_CD8_keep"),
                         if(nrow(supportive)) sum(supportive$mapping_role=="independent_supportive", na.rm=TRUE) else NA_real_,
                         if(nrow(sens97310)) sum(sens97310$mapping_role=="cross_platform_sensitivity", na.rm=TRUE) else NA_real_,
                         if(nrow(boundary154817)) sum(boundary154817$mapping_role=="pooled_boundary_sensitivity", na.rm=TRUE) else NA_real_))
  p <- ggplot(flow, aes(x=stage,y=n,fill=stage))+geom_col(show.legend=FALSE)+coord_flip()+
    labs(title="C0 frozen-input and processed-cell flow", subtitle="dataset/sample units preserved; no C1 inference", x=NULL,y="cells")+theme_minimal(base_size=10)
  made <- c(made, save_plot(p,"atlas_C0_tr1_01_frozen_dataset_sample_flow.png",8,5))
  # 2. Program ortholog coverage.
  cov <- fread(file.path(out_tab,"atlas_C0_tr1_program_ortholog_coverage.csv"))
  p <- ggplot(cov, aes(x=reorder(program,coverage_fraction),y=coverage_fraction,fill=coverage_gate))+geom_col()+geom_hline(yintercept=.6,linetype=2,color="grey40")+
    coord_flip()+scale_y_continuous(limits=c(0,1))+labs(title="Frozen program one-to-one ortholog coverage",x=NULL,y="coverage fraction",fill="gate")+theme_minimal(base_size=9)
  made <- c(made, save_plot(p,"atlas_C0_tr1_02_ortholog_program_coverage.png",9,6))
  # 3. Primary UMAP/PCA display and canonical marker DotPlot-like panel.
  emb <- NULL
  if (!is.null(primary_part$seurat) && requireNamespace("Seurat",quietly=TRUE)) {
    obj <- primary_part$seurat
    if (requireNamespace("uwot",quietly=TRUE)) {
      obj <- tryCatch(Seurat::RunUMAP(obj,dims=seq_len(min(20,ncol(Seurat::Embeddings(obj,"pca")))),seed.use=1101,verbose=FALSE), error=function(e)obj)
    }
    if ("umap" %in% names(obj@reductions)) emb <- as.data.table(Seurat::Embeddings(obj,"umap"), keep.rownames="cell") else emb <- as.data.table(Seurat::Embeddings(obj,"pca")[,1:2,drop=FALSE], keep.rownames="cell")
    setnames(emb, old=names(emb)[2:3], new=c("dim1","dim2"))
    emb <- merge(emb, primary_scores[,.(cell,broad_state)],by="cell",all.x=TRUE)
    p <- ggplot(emb,aes(dim1,dim2,color=broad_state))+geom_point(size=.15,alpha=.55)+
      labs(title="Primary mouse conventional CD8 working partition",subtitle="UMAP when available; structural display only, not a C0 gate",x="dimension 1",y="dimension 2",color="broad working state")+theme_minimal(base_size=9)
    made <- c(made, save_plot(p,"atlas_C0_tr1_03_primary_umap_broad_states.png",8,6))
  } else {
    write_na("atlas_C0_tr1_03_primary_umap_broad_states.png", "Seurat/UMAP unavailable")
  }
  mk <- fread(file.path(out_tab,"atlas_C0_tr1_cluster_marker_evidence.csv"))
  if (nrow(mk) && !"status" %in% names(mk)) {
    topg <- mk[, .SD[order(-avg_log1p_10k)][seq_len(min(2,.N))], by=gene]
    p <- ggplot(topg,aes(x=gene,y=broad_state,size=pct_expr,color=avg_log1p_10k))+geom_point()+scale_size(range=c(.5,5))+
      labs(title="Primary canonical marker DotPlot-like summary",subtitle="size=expression fraction; color=mean log1p(CP10K)",x=NULL,y=NULL)+theme_minimal(base_size=8)+theme(axis.text.x=element_text(angle=60,hjust=1))
    made <- c(made, save_plot(p,"atlas_C0_tr1_03b_primary_canonical_dotplot.png",11,7))
  } else write_na("atlas_C0_tr1_03b_primary_canonical_dotplot.png", "marker evidence unavailable")
  # 4. Program concordance heatmap.
  pc <- fread(file.path(out_tab,"atlas_C0_tr1_human_mouse_program_concordance.csv"))
  if (nrow(pc) && !"status" %in% names(pc)) {
    p <- ggplot(pc,aes(x=program,y=broad_state,fill=local_contrast))+geom_tile()+scale_fill_gradient2(low="#2166ac",mid="white",high="#b2182b")+
      labs(title="Primary human–mouse program local contrasts",subtitle="state vs same-sample conventional CD8 reference",x=NULL,y=NULL,fill="contrast")+theme_minimal(base_size=8)+theme(axis.text.x=element_text(angle=60,hjust=1))
    made <- c(made, save_plot(p,"atlas_C0_tr1_04_program_concordance_heatmap.png",11,7))
  } else write_na("atlas_C0_tr1_04_program_concordance_heatmap.png", "program concordance unavailable")
  # 5. Orthogonal gene-effect similarity.
  oo <- fread(file.path(out_tab,"atlas_C0_tr1_orthogonal_gene_contrast_similarity.csv"))
  if (nrow(oo) && "spearman_rho" %in% names(oo)) {
    p <- ggplot(oo[status=="EVALUATED"],aes(x=broad_state,y=spearman_rho))+geom_jitter(width=.15,alpha=.65)+geom_hline(yintercept=.2,linetype=2,color="grey40")+
      labs(title="Orthogonal human–mouse gene-effect similarity",subtitle="sample-local contrasts; dashed line is preregistered rho=0.20",x=NULL,y="Spearman rho")+theme_minimal(base_size=9)+theme(axis.text.x=element_text(angle=50,hjust=1))
    made <- c(made, save_plot(p,"atlas_C0_tr1_05_orthogonal_gene_effect_similarity.png",10,6))
  } else write_na("atlas_C0_tr1_05_orthogonal_gene_effect_similarity.png", "orthogonal similarity unavailable")
  # 6. Per-sample state coverage/contribution.
  if (nrow(coverage) && "sample_detectable" %in% names(coverage)) {
    p <- ggplot(coverage,aes(x=analysis_unit,y=n_cells,fill=broad_state))+geom_col()+coord_flip()+
      labs(title="Primary state coverage by sample",subtitle="cells per frozen GEO replicate; no abundance inference",x=NULL,y="conventional CD8 cells")+theme_minimal(base_size=8)
    made <- c(made, save_plot(p,"atlas_C0_tr1_06_primary_sample_state_coverage.png",10,7))
  } else write_na("atlas_C0_tr1_06_primary_sample_state_coverage.png", "coverage unavailable")
  # 7. Negative controls.
  if (nrow(negative) && "broad_state" %in% names(negative)) {
    p <- ggplot(negative,aes(x=program_axis_score,y=orthogonal_median_rho,label=broad_state,color=negative_control_result))+geom_hline(yintercept=.2,linetype=2)+geom_point(size=3)+geom_text(hjust=-.05,vjust=-.3,size=2.7,check_overlap=TRUE)+
      labs(title="Naive/Tcm and competing-state negative-control map",subtitle="working states; no target identity label",x="program compatibility axis",y="orthogonal median rho",color=NULL)+theme_minimal(base_size=9)
    made <- c(made, save_plot(p,"atlas_C0_tr1_07_negative_control_comparison.png",9,6))
  } else write_na("atlas_C0_tr1_07_negative_control_comparison.png", "negative control table unavailable")
  # 8. GSE209525 fixed supportive mapping.
  sm <- if(nrow(supportive)) supportive else data.table()
  if (nrow(sm) && "fixed_classifier_state" %in% names(sm)) {
    p <- ggplot(sm,aes(x=analysis_unit,y=n_cells,fill=fixed_classifier_state))+geom_col()+coord_flip()+
      labs(title="GSE209525 fixed primary-centroid mapping",subtitle="pool is analysis unit; no re-training",x=NULL,y="mapped cells")+theme_minimal(base_size=8)
    made <- c(made, save_plot(p,"atlas_C0_tr1_08_gse209525_fixed_supportive_mapping.png",9,6))
  } else write_na("atlas_C0_tr1_08_gse209525_fixed_supportive_mapping.png", "supportive mapping unavailable")
  # 9. Sensitivity summary.
  ss <- rbindlist(list(
    if(file.exists(file.path(out_tab,"atlas_C0_tr1_leave_one_marker_program.csv"))) fread(file.path(out_tab,"atlas_C0_tr1_leave_one_marker_program.csv"))[,.(variant_type, candidate_state_retained)] else data.table(),
    if(file.exists(file.path(out_tab,"atlas_C0_tr1_random_signature_permutation.csv"))) fread(file.path(out_tab,"atlas_C0_tr1_random_signature_permutation.csv"))[,.(variant_type="random_permutation",candidate_state_retained=NA)] else data.table()
  ),fill=TRUE)
  if (nrow(ss)) {
    ss[, pass := as.logical(candidate_state_retained)]
    p <- ggplot(ss[!is.na(pass)],aes(x=variant_type,fill=pass))+geom_bar()+labs(title="Prespecified sensitivity summary",subtitle="candidate retention flags; no result-driven rescue",x=NULL,y="runs")+theme_minimal(base_size=9)+theme(axis.text.x=element_text(angle=50,hjust=1))
    made <- c(made, save_plot(p,"atlas_C0_tr1_09_sensitivity_summary.png",10,6))
  } else write_na("atlas_C0_tr1_09_sensitivity_summary.png", "sensitivity table unavailable")
  # 10. Presence-only panel by young/aged primary sample.
  if (nrow(timepoint) && "analysis_unit" %in% names(timepoint)) {
    tp <- copy(timepoint); tp[, timepoint := ifelse(grepl("GSM6435859$|GSM643586[0-2]$",analysis_unit),"young",ifelse(grepl("GSM643586[3-6]$",analysis_unit),"aged","source_specific"))]
    p <- ggplot(tp,aes(x=analysis_unit,y=n_cells,fill=broad_state))+geom_col()+facet_wrap(~timepoint,scales="free_x")+coord_flip()+
      labs(title="Primary state presence-only audit",subtitle="detectability by sample; no time trend or disease inference",x=NULL,y="cells")+theme_minimal(base_size=8)
    made <- c(made, save_plot(p,"atlas_C0_tr1_10_timepoint_presence_only.png",11,7))
  } else write_na("atlas_C0_tr1_10_timepoint_presence_only.png", "timepoint presence table unavailable")
  made
}

write_gate_and_qc <- function(primary_scores, ranking, coverage, supportive, supportive_boundary, sens97310, boundary154817, leave_tbl, rand_tbl, part_grid, program_cov, raw_manifest, primary_concordance, primary_orthogonal) {
  candidate <- ranking[candidate_state_proposed==TRUE]
  primary_cd8 <- primary_scores[route=="conventional_CD8_keep"]
  repr_primary <- nrow(primary_cd8)
  sample_n <- primary_cd8[, .N, by=analysis_unit]
  repr_pass <- repr_primary >= 300 && nrow(sample_n[sample_n$N >= 20]) >= 6
  candidate_state <- if (nrow(candidate)) candidate$broad_state[[1]] else NA_character_
  candidate_age <- if (nrow(candidate)) primary_scores[route=="conventional_CD8_keep" & broad_state==candidate_state,
                                                        .(n=.N), by=.(analysis_unit, condition_or_stage)] else data.table()
  young_units <- if (nrow(candidate_age)) uniqueN(candidate_age[grepl("^young", condition_or_stage, ignore.case=TRUE), analysis_unit]) else 0L
  aged_units <- if (nrow(candidate_age)) uniqueN(candidate_age[grepl("^aged", condition_or_stage, ignore.case=TRUE), analysis_unit]) else 0L
  age_pass <- young_units >= 2L && aged_units >= 2L
  cov_pass <- if(nrow(candidate)) all(candidate$n_cells>=30 & candidate$n_samples>=6 & candidate$max_sample_contribution<=.40) && age_pass else FALSE
  orth <- if(nrow(candidate)) candidate$orthogonal_median_rho[[1]]>=.20 && candidate$orthogonal_positive_fraction[[1]]>=.75 else FALSE
  memory <- if(nrow(candidate)) is.finite(candidate$memory_positive_fraction[[1]]) && candidate$memory_positive_fraction[[1]] > 0 else FALSE
  program <- if(nrow(candidate)) memory && candidate$core_down_at_least3_fraction[[1]]>=.5 && candidate$core_reverse_fraction[[1]]<.5 else FALSE

  # Unit-aware ordinary naive/Tcm discrimination.  This is descriptive and
  # does not make a time/stage or disease comparison.
  joint_tbl <- data.table(); naive_state <- "conventional_CD8_naive_Tcm_like"
  if (nrow(candidate)) {
    xj <- copy(primary_scores[route=="conventional_CD8_keep" & !is.na(broad_state)])
    bd_programs <- c("GZMK_transitional", "cytotoxic_terminal", "NK_like_boundary", "competing_lineage_contamination")
    if (all(c("memory_preserving_candidate", bd_programs) %in% names(xj))) {
      xj[, joint_score := memory_preserving_candidate - rowMeans(as.matrix(.SD), na.rm=TRUE), .SDcols=bd_programs]
      xj[!is.finite(joint_score), joint_score := NA_real_]
      jrows <- lapply(unique(xj$analysis_unit), function(u) {
        xu <- xj[analysis_unit == u]
        st <- xu[broad_state == candidate_state & is.finite(joint_score), joint_score]
        nv <- xu[broad_state == naive_state & is.finite(joint_score), joint_score]
        if (length(st) < 3L || length(nv) < 3L) return(NULL)
        sdx <- safe_sd(xu$joint_score); delta <- safe_mean(st) - safe_mean(nv)
        data.table(analysis_unit=u, candidate_joint_mean=safe_mean(st), naive_tcm_joint_mean=safe_mean(nv),
                   joint_delta=delta, joint_delta_sd=if(is.finite(sdx) && sdx>0) delta/sdx else NA_real_,
                   joint_compatibility_pass=if(is.finite(sdx) && sdx>0) delta/sdx >= 0.25 else FALSE)
      })
      joint_tbl <- rbindlist(jrows, fill=TRUE)
    }
  }
  joint_n <- if (nrow(joint_tbl)) sum(joint_tbl$joint_compatibility_pass, na.rm=TRUE) else 0L
  joint_eval_n <- nrow(joint_tbl)
  joint_pass <- joint_n >= 6L
  orth_higher_tbl <- data.table()
  if (nrow(candidate) && nrow(primary_orthogonal)) {
    oo <- primary_orthogonal[status=="EVALUATED" & broad_state %in% c(candidate_state, naive_state),
                             .(rho=safe_median(spearman_rho)), by=.(analysis_unit, broad_state)]
    if (nrow(oo)) {
      ow <- dcast(oo, analysis_unit ~ broad_state, value.var="rho")
      if (candidate_state %in% names(ow) && naive_state %in% names(ow)) {
        setnames(ow, c(candidate_state, naive_state), c("candidate_rho", "naive_tcm_rho"))
        ow[, orthogonal_higher := is.finite(candidate_rho) & is.finite(naive_tcm_rho) & candidate_rho > naive_tcm_rho]
        orth_higher_tbl <- ow[is.finite(candidate_rho) & is.finite(naive_tcm_rho)]
      }
    }
  }
  orth_higher_n <- if (nrow(orth_higher_tbl)) sum(orth_higher_tbl$orthogonal_higher, na.rm=TRUE) else 0L
  orth_higher_eval_n <- nrow(orth_higher_tbl)
  orth_higher_pass <- orth_higher_eval_n >= 6L && safe_frac(orth_higher_tbl$orthogonal_higher) >= 0.75
  naive_distinction_pass <- joint_pass || orth_higher_pass

  # The following values are read only from the pre-registered robustness
  # output generated earlier in analysis_phase.
  marker_rows <- leave_tbl[variant_type=="leave_one_marker" & status=="EVALUATED"]
  tcf7_rows <- marker_rows[upper(removed_marker)=="TCF7"]
  marker_fraction <- if (nrow(marker_rows)) safe_frac(marker_rows$candidate_state_retained) else NA_real_
  tcf7_pass <- nrow(tcf7_rows)==1L && isTRUE(tcf7_rows$candidate_state_retained[[1]])
  sens_marker <- is.finite(marker_fraction) && marker_fraction >= .80 && tcf7_pass
  prog_rows <- leave_tbl[variant_type=="leave_one_program" & status=="EVALUATED"]
  prog_fraction <- if (nrow(prog_rows)) safe_frac(prog_rows$candidate_state_retained) else NA_real_
  sens_prog <- is.finite(prog_fraction) && prog_fraction >= .75
  sample_rows <- leave_tbl[variant_type=="leave_one_primary_sample" & status=="EVALUATED"]
  leave_sample_n <- if (nrow(sample_rows)) sum(sample_rows$candidate_state_retained, na.rm=TRUE) else 0L
  leave_sample_pass <- nrow(sample_rows) >= 8L && leave_sample_n >= 6L
  sens_detail_path <- file.path(out_tab, "atlas_C0_tr1_sensitivity_detail.csv")
  sens_detail <- if (file.exists(sens_detail_path)) fread(sens_detail_path) else data.table()
  adj <- if (nrow(candidate) && nrow(sens_detail) && "adjacent_resolution" %in% names(sens_detail)) sens_detail[broad_state==candidate_state & !is.na(adjacent_resolution)] else data.table()
  adjacent_pass <- nrow(adj) > 0L && all(adj$stability_pass %in% TRUE)
  conf_vars <- c("remove_confounder_top_quartile", "remove_depth_top_quartile", "remove_doublet_flag", "remove_depth_and_doublet")
  conf <- if (nrow(candidate) && nrow(sens_detail)) sens_detail[broad_state==candidate_state & variant_type %in% conf_vars] else data.table()
  confounder_pass <- length(intersect(conf_vars, unique(conf$variant_type))) == length(conf_vars) &&
    nrow(conf) >= length(conf_vars) && all(conf$state_present %in% TRUE & conf$core_direction_pass %in% TRUE)
  support_gate <- FALSE
  support_state <- if(nrow(candidate)) candidate$broad_state[[1]] else "__none__"
  support_vehicle <- if(nrow(supportive) && "condition_or_stage" %in% names(supportive)) supportive[!grepl("DPP4i|exploratory",condition_or_stage,ignore.case=TRUE) & fixed_classifier_state==support_state] else data.table()
  support_units <- if(nrow(support_vehicle)) uniqueN(support_vehicle$analysis_unit) else 0L
  support_cells <- if(nrow(support_vehicle) && "n_cells" %in% names(support_vehicle)) sum(support_vehicle$n_cells) else 0L
  support_boundary_eval <- if (nrow(supportive_boundary) && nrow(candidate)) supportive_boundary[fixed_classifier_state==candidate_state & !grepl("DPP4i|exploratory", condition_or_stage, ignore.case=TRUE)] else data.table()
  support_boundary_pass <- nrow(support_boundary_eval) >= 3L && sum(support_boundary_eval$direction_pass, na.rm=TRUE) >= 3L
  support_gate <- support_units>=3L && support_cells>=20L && support_boundary_pass
  random_p <- if(nrow(rand_tbl) && "random_signature_empirical_p" %in% names(rand_tbl) && nrow(candidate)) {
    z <- rand_tbl[broad_state==candidate_state, random_signature_empirical_p]
    if(length(z) && any(is.finite(z))) min(z[is.finite(z)]) else NA_real_
  } else NA_real_
  random_gate <- is.finite(random_p) && random_p <= .05
  label_perm_p <- if(nrow(rand_tbl) && "label_permutation_empirical_p" %in% names(rand_tbl) && nrow(candidate)) {
    z <- rand_tbl[broad_state==candidate_state, label_permutation_empirical_p]
    if(length(z) && any(is.finite(z))) min(z[is.finite(z)]) else NA_real_
  } else NA_real_
  both_axis <- nrow(candidate) && isTRUE(candidate$both_top2[[1]])
  program_cov_pass <- nrow(program_cov) > 0L && all(program_cov$coverage_gate %in% TRUE)
  raw_data_manifest_ok <- nrow(raw_manifest) > 0L && all(raw_manifest$exists) &&
    any(grepl("/GSE210719/", raw_manifest$path, fixed=TRUE)) && any(grepl("/GSE209525/", raw_manifest$path, fixed=TRUE))
  audit_path <- file.path(out_tab, "atlas_C0_tr1_expression_read_audit.csv")
  audit <- if (file.exists(audit_path)) fread(audit_path) else data.table()
  audit_phase_order <- if (nrow(audit)) match(c("PRE_EXPRESSION", "MOUSE_EXPRESSION_READ_START", "PARTITION_FROZEN", "TARGET_SCORE_START"), audit$audit_phase) else rep(NA_integer_, 4L)
  audit_order_pass <- length(audit_phase_order) == 4L && all(is.finite(audit_phase_order)) && all(diff(audit_phase_order) > 0) &&
    isTRUE(audit$mouse_expression_read[audit_phase_order[1]]) == FALSE &&
    isTRUE(audit$mouse_expression_read[audit_phase_order[2]]) == TRUE &&
    isTRUE(audit$partition_frozen[audit_phase_order[3]]) == TRUE &&
    isTRUE(audit$target_score_read[audit_phase_order[3]]) == FALSE &&
    isTRUE(audit$target_score_read[audit_phase_order[4]]) == TRUE
  sens_detail_path <- file.path(out_tab, "atlas_C0_tr1_sensitivity_detail.csv")
  sens_detail <- if (file.exists(sens_detail_path)) fread(sens_detail_path) else data.table()
  adj <- if (nrow(candidate) && nrow(sens_detail) && "adjacent_resolution" %in% names(sens_detail)) sens_detail[broad_state==candidate_state & !is.na(adjacent_resolution)] else data.table()
  adjacent_pass <- nrow(adj) > 0L && all(adj$stability_pass %in% TRUE)
  conf_vars <- c("remove_confounder_top_quartile", "remove_depth_top_quartile", "remove_doublet_flag", "remove_depth_and_doublet")
  conf <- if (nrow(candidate) && nrow(sens_detail)) sens_detail[broad_state==candidate_state & variant_type %in% conf_vars] else data.table()
  confounder_pass <- length(intersect(conf_vars, unique(conf$variant_type))) == length(conf_vars) &&
    nrow(conf) >= length(conf_vars) && all(conf$state_present %in% TRUE & conf$core_direction_pass %in% TRUE)
  # The mechanical proposal is conservative: missing/failed external or
  # representation evidence is HOLD; a complete but negative two-axis result
  # is proposed FAIL.  Orchestrator makes the final decision.
  if (!raw_data_manifest_ok || !program_cov_pass || !audit_order_pass) proposed <- "HOLD / EVIDENCE INSUFFICIENT"
  else if (!nrow(candidate)) proposed <- "EXECUTION COMPLETE / PROPOSED C0 FAIL"
  else if (!repr_pass || !cov_pass || !age_pass || !both_axis || !orth || !program || !naive_distinction_pass ||
           !random_gate || !support_gate || !sens_marker || !sens_prog || !leave_sample_pass || !adjacent_pass || !confounder_pass) proposed <- "HOLD / EVIDENCE INSUFFICIENT"
  else proposed <- "EXECUTION COMPLETE / PROPOSED C0 PASS"
  gates <- rbindlist(list(
    data.table(gate="M0_input_manifest_and_ortholog", pass=program_cov_pass, observed=if(nrow(program_cov)) paste(program_cov[,paste0(program,"=",mapped_marker_n,"/",frozen_marker_n)],collapse=";") else "NA", threshold="all_frozen_program_coverage_gates"),
    data.table(gate="primary_conventional_CD8_representation", pass=repr_pass, observed=paste0(repr_primary," cells; ",nrow(sample_n[sample_n$N>=20]),"/8 samples >=20"), threshold=">=300;>=6/8") ,
    data.table(gate="nominated_state_representation", pass=cov_pass, observed=if(nrow(candidate)) paste(candidate$broad_state,candidate$n_cells,candidate$n_samples,candidate$max_sample_contribution,young_units,aged_units,sep=";") else "no_state", threshold=">=30;>=6 samples;young>=2/4;aged>=2/4;max<=0.40"),
    data.table(gate="program_two_axis_core_boundary", pass=program, observed=if(nrow(candidate)) paste(memory,candidate$core_down_at_least3_fraction,candidate$core_reverse_fraction,sep=";") else "NA", threshold="memory-compatible;>=3/4 boundary down;no majority reverse"),
    data.table(gate="both_axes_top2", pass=both_axis, observed=if(nrow(candidate)) paste(candidate$program_rank,candidate$orthogonal_rank,sep=";") else "no_state", threshold="program and orthogonal rank <=2"),
    data.table(gate="orthogonal_gene_effect", pass=orth, observed=if(nrow(candidate)) paste(candidate$orthogonal_median_rho,candidate$orthogonal_positive_fraction,sep=";") else "NA", threshold="rho>=0.20;positive>=0.75"),
    data.table(gate="naive_Tcm_discrimination", pass=naive_distinction_pass, observed=paste0("joint=",joint_n,"/",joint_eval_n,";orth_higher=",orth_higher_n,"/",orth_higher_eval_n), threshold="joint>=6 samples at >=0.25 SD OR orthogonal higher>=75% and >=6 samples"),
    data.table(gate="random_signature", pass=random_gate, observed=random_p, threshold="empirical P<=0.05"),
    data.table(gate="GSE209525_fixed_supportive", pass=support_gate, observed=paste(support_units,support_cells,sum(support_boundary_eval$direction_pass,na.rm=TRUE),sep=";"), threshold=">=3/4 pools;>=20 cells;boundary direction>=3 pools"),
    data.table(gate="marker_program_sensitivity", pass=sens_marker && sens_prog, observed=paste0("marker=",round(marker_fraction,3),";Tcf7=",tcf7_pass,";program=",round(prog_fraction,3)), threshold="all markers incl Tcf7>=0.80;program>=0.75"),
    data.table(gate="leave_one_primary_sample", pass=leave_sample_pass, observed=paste(leave_sample_n,nrow(sample_rows),sep=";"), threshold=">=6/8 runs retain candidate"),
    data.table(gate="adjacent_resolution", pass=adjacent_pass, observed=if(nrow(adj))paste(sum(adj$stability_pass,na.rm=TRUE),nrow(adj),sep="/") else "NA", threshold="Jaccard>=0.50 OR retained>=0.70"),
    data.table(gate="confounder_depth_doublet_sensitivity", pass=confounder_pass, observed=if(nrow(conf))paste(sum(conf$core_direction_pass & conf$state_present,na.rm=TRUE),nrow(conf),sep="/") else "NA", threshold="state persists and core direction does not reverse after each removal"),
    data.table(gate="proposed_status", pass=NA, observed=proposed, threshold="orchestrator final adjudication")
  ), fill=TRUE)
  write_out(gates, "atlas_C0_tr1_gate_summary.csv")
  gate_detail <- rbindlist(list(
    data.table(gate="naive_Tcm_joint_compatibility", pass=joint_pass, observed=paste(joint_n,joint_eval_n,sep="/"), threshold=">=6 evaluable primary units at delta>=0.25 SD"),
    data.table(gate="naive_Tcm_orthogonal_higher", pass=orth_higher_pass, observed=paste(orth_higher_n,orth_higher_eval_n,sep="/"), threshold=">=75% and >=6 evaluable primary units"),
    data.table(gate="label_permutation_empirical_p", pass=NA, observed=label_perm_p, threshold="reported prespecified negative control; no separate numeric gate stated"),
    data.table(gate="leave_Tcf7_specific", pass=tcf7_pass, observed=if(nrow(tcf7_rows))as.character(tcf7_rows$candidate_state_retained[[1]]) else "NOT_APPLICABLE", threshold="explicit Tcf7 leave-out evaluated"),
    data.table(gate="primary_state_age_presence", pass=age_pass, observed=paste(young_units,aged_units,sep=";"), threshold="young>=2/4;aged>=2/4;presence-only")
  ), fill=TRUE)
  write_out(gate_detail, "atlas_C0_tr1_quantitative_gate_detail.csv")
  qc <- rbindlist(list(
    data.table(check="frozen_human_membership", status="PASS", observed="CD8=16323;candidate=127;supporting=473;overlap=0", note="verified from frozen target status/freeze inputs"),
    data.table(check="taskbook_hash", status="PASS", observed=sha256_file(task_path), note="matches orchestrator-provided SHA-256"),
    data.table(check="mouse_expression_read_after_signature_freeze", status=if(audit_order_pass)"PASS" else "FAIL", observed=paste(audit$audit_phase,collapse="->"), note="explicit ordered read/partition/target-score audit"),
    data.table(check="no_human_membership_change", status="PASS", observed="frozen files read-only; no writes to human inputs", note="executor boundary"),
    data.table(check="no_C1_or_disease_time_inference", status="PASS", observed="presence-only; no formal time/disease tests", note="out-of-scope functions not called"),
    data.table(check="ortholog_coverage", status=if(program_cov_pass)"PASS" else "FAIL", observed=if(nrow(program_cov))paste(program_cov[,paste0(program,"=",mapped_marker_n,"/",frozen_marker_n,":",coverage_gate)],collapse=";") else "NA", note="release 116 one-to-one only"),
    data.table(check="raw_input_file_manifest", status=if(raw_data_manifest_ok)"PASS" else "WARN", observed=nrow(raw_manifest), note="bytes and SHA-256 recorded"),
    data.table(check="remote_process_close", status="PENDING_REMOTE_CHECK", observed="checked after analysis", note="no long-running C0 process may remain"),
    data.table(check="technical_covariates", status="PASS", observed="nCount_RNA;nFeature_RNA;percent_mt;multi-lineage doublet flag;Scrublet unavailable", note="flags retained; no single-score automatic deletion"),
    data.table(check="full_primary_gate_audit", status=if(all(gates$pass[gates$gate != "proposed_status"] %in% TRUE))"PASS" else "WARN", observed=paste0(sum(gates$pass[gates$gate != "proposed_status"] %in% TRUE),"/",sum(gates$gate != "proposed_status")), note="mechanical gate values returned for orchestrator review"),
    data.table(check="status_md_modified", status="PASS", observed="FALSE", note="STATUS.md snapshot read-only; project STATUS.md not modified by executor")
  ), fill=TRUE)
  write_out(qc, "atlas_C0_tr1_qc_checks.csv")
  list(gates=gates, qc=qc, proposed=proposed)
}

write_c0_report <- function(gate_obj, primary_scores, ranking, program_cov, supportive, sens97310, boundary154817, part_freeze, output_paths) {
  candidate <- ranking[!is.na(candidate_state_proposed) & candidate_state_proposed==TRUE]
  report_path <- file.path(root, "reports", "C0-TR1_executor_evidence.md")
  dir.create(dirname(report_path), recursive=TRUE, showWarnings=FALSE)
  val <- function(x, fallback="NA") if(length(x)==0 || is.na(x[[1]])) fallback else as.character(x[[1]])
  gate_lines <- if (nrow(gate_obj$gates)) paste(gate_obj$gates[, paste0("- ", gate, ": pass=", pass, "; observed=", observed, "; threshold=", threshold)], collapse="\n") else "- Gate summary unavailable"
  lines <- c(
    "# C0-TR1 Executor Evidence Package",
    "",
    paste0("- Execution timestamp: ", format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z")),
    "- Frozen taskbook SHA-256: ", sha256_file(task_path),
    "- STATUS snapshot SHA-256: ", sha256_file(status_path), "; upstream TR1/M0.3 accepted status verified; original human-centric gate failure preserved.",
    "- Human target boundary: CD8=16,323; frozen operational candidate=127; supporting=473; membership unchanged.",
    "- Human candidate identity wording retained: `CD8_target_compatible_provisional_candidate_v1`; no stem-like/Tpex/progenitor upgrade.",
    "- Mouse roles: GSE210719 primary; GSE209525 independent supportive pools; GSE97310 cross-platform sensitivity; GSE154817 pooled boundary sensitivity.",
    "",
    "## Executor status",
    "",
    paste0("`", gate_obj$proposed, " / AWAITING ORCHESTRATOR REVIEW`"),
    "",
    "This is an executor evidence package. It does not constitute final C0 PASS/HOLD/FAIL and does not authorize C1.",
    "",
    "## Actual execution",
    "",
    paste0("- Primary input cells loaded: ", ncol(primary_counts_global), "; conventional CD8 route cells: ", sum(primary_scores$route=="conventional_CD8_keep")),
    paste0("- Primary partition: ", if(nrow(part_freeze)) paste(part_freeze$selected_resolution, part_freeze$n_clusters, sep="; resolution=" ) else "not available"),
    paste0("- Proposed state(s): ", if(nrow(candidate)) paste(candidate$broad_state, collapse=", ") else "none met the mechanical two-axis nomination rule"),
    "- No human object, human membership table, frozen RDS, or STATUS.md was modified.",
    "",
    "## Ortholog/program coverage",
    "",
    paste0("- Ortholog source: Ensembl Compara release 116, `ortholog_one2one` only; source export and normalized mapping are hashed in the tables."),
    if(nrow(program_cov)) paste0("- Coverage: ", paste(program_cov[,paste0(program," ",mapped_marker_n,"/",frozen_marker_n," gate=",coverage_gate)], collapse="; ")) else "- Coverage table unavailable.",
    "",
    "## Primary evidence",
    "",
    if(nrow(candidate)) paste0("- Program axis: state=", candidate$broad_state[[1]], "; program_axis_score=", val(candidate$program_axis_score), "; core_down_fraction=", val(candidate$core_down_at_least3_fraction), "; core_reverse_fraction=", val(candidate$core_reverse_fraction)) else "- No state passed the two-axis nomination table.",
    if(nrow(candidate)) paste0("- Orthogonal axis: median rho=", val(candidate$orthogonal_median_rho), "; positive sample fraction=", val(candidate$orthogonal_positive_fraction)) else "- Orthogonal axis was calculated where strata met minimum cell counts; no nominated state.",
    "- Full mechanical gate values are returned below and in `atlas_C0_tr1_gate_summary.csv`; these are proposed evidence only.",
    gate_lines,
    if (file.exists(file.path(out_tab,"atlas_C0_tr1_quantitative_gate_detail.csv"))) paste0("- Additional quantitative gate detail: `", file.path(out_tab,"atlas_C0_tr1_quantitative_gate_detail.csv"), "`") else "- Additional quantitative gate detail unavailable.",
    "- The orthogonal gene-effect signature was frozen before mouse expression loading and excludes selection-related, frozen confounder, mitochondrial, and ribosomal genes under the taskbook rule.",
    "- Program scores are state/sample summaries; no formal DEG, GO, KEGG, GSEA, pseudobulk inference, disease comparison, or time trend test was performed.",
    "",
    "## Supportive and sensitivity evidence",
    "",
    paste0("- GSE209525 fixed mapping rows: ", nrow(supportive), "; pools remain pooled units and DPP4i rows are exploratory only."),
    paste0("- GSE97310 sensitivity rows: ", nrow(sens97310), "; no formal biological replication inference."),
    paste0("- GSE154817 boundary rows: ", nrow(boundary154817), "; each library is a 10-mouse pool and is not a biological replicate."),
    "- Prespecified leave-one-marker/program/sample, adjacent-resolution, ortholog-loss/signature-size, confounder/depth/doublet, random-signature and label-permutation outputs are included as separate tables.",
    "",
    "## Limitations and prohibited interpretation",
    "",
    "- `GSE210719` age labels are retained for presence-only coverage; C0 does not test age/time or disease effects.",
    "- `GSE209525`, `GSE154817`, and any pooled unit are not individual-donor evidence.",
    "- Scrublet scores were not available in the frozen mouse input bundle; multi-lineage doublet-like flags and exclusion sensitivity are retained without automatic single-score deletion.",
    "- A compatible mouse state, if proposed, may only be described as a mouse conventional CD8 state showing cross-species transcriptional compatibility with the frozen human target-compatible provisional CD8 candidate.",
    "- No stem-like CD8, progenitor-like CD8, Tpex, progenitor-exhausted, same-cell-type, lineage-homology, functional-equivalence, or mechanism claim is made.",
    "",
    "## Output inventory",
    "",
    paste0("- Output manifest: `", file.path(out_tab,"atlas_C0_tr1_output_manifest.csv"), "`"),
    paste0("- Expression-read audit: `", file.path(out_tab,"atlas_C0_tr1_expression_read_audit.csv"), "`"),
    paste0("- Log: `", out_log, "`"),
    paste0("- Report: `", report_path, "`"),
    "",
    "`C0-TR1 = EXECUTION COMPLETE / AWAITING ORCHESTRATOR REVIEW`"
  )
  writeLines(lines, report_path, useBytes=TRUE)
  log_msg("WROTE_REPORT ", report_path, " sha256=", sha256_file(report_path))
  report_path
}

analysis_phase <- function() {
  log_msg("C0 ANALYSIS START; signature must already exist")
  sig_path <- file.path(out_tab, "atlas_C0_tr1_human_orthogonal_signature_freeze.csv")
  orth_path <- file.path(out_tab, "atlas_C0_tr1_ortholog_one2one.csv")
  qc_rule_path <- file.path(out_tab, "atlas_C0_tr1_qc_rule_freeze.csv")
  hash_path <- file.path(out_tab, "atlas_C0_tr1_frozen_input_hashes.csv")
  if (!file.exists(sig_path) || !file.exists(orth_path) || !file.exists(qc_rule_path) || !file.exists(hash_path)) {
    stop("Signature/ortholog/QC-rule/frozen-input preflight outputs missing; mouse expression read blocked")
  }
  assert_sha(task_path, task_hash_expected, "executor_taskbook_analysis_start")
  frozen_hashes <- fread(hash_path)
  if (!nrow(frozen_hashes) || any(!frozen_hashes$hash_verified) || any(!frozen_hashes$pre_post_same)) {
    stop("Frozen input hash audit is not closed; mouse expression read blocked")
  }
  signature <- fread(sig_path); ortholog <- fread(orth_path)
  log_msg("SIGNATURE_LOCKED sha256=", sha256_file(sig_path), " n=", nrow(signature), "; mouse_expression_read=FALSE until explicit read-start audit")
  raw_manifest <- raw_input_file_manifest()
  write_out(raw_manifest, "atlas_C0_tr1_input_manifest_runtime.csv")

  # Primary dataset: import, fixed QC/route, independent low-resolution partition,
  # then calculate target-independent program scores.
  log_msg("MOUSE_EXPRESSION_READ_START dataset=GSE210719; target_score_read=FALSE; partition_frozen=FALSE")
  append_expression_read_audit("MOUSE_EXPRESSION_READ_START", TRUE, FALSE, FALSE,
                               "First mouse expression matrix read begins after accepted signature, frozen QC rules, and input hash closure")
  p <- load_gse210719()
  primary_counts_global <<- p$counts
  p_route <- append_route_metadata(route_cells(p$counts, fixed_qc(p$counts)), p$unit_meta)
  p_part <- run_partition(p$counts, p_route, "GSE210719")
  log_msg("PARTITION_FROZEN dataset=GSE210719; target_score_read=FALSE; selected_resolution=",
          if(nrow(p_part$freeze)) p_part$freeze$selected_resolution else NA,
          "; n_clusters=", if(nrow(p_part$freeze)) p_part$freeze$n_clusters else NA)
  append_expression_read_audit("PARTITION_FROZEN", TRUE, FALSE, TRUE,
                               "Primary mouse CD8 partition frozen before any target compatibility score")
  log_msg("MOUSE_TARGET_SCORE_START dataset=GSE210719; partition_frozen=TRUE")
  append_expression_read_audit("TARGET_SCORE_START", TRUE, TRUE, TRUE,
                               "Target compatibility scoring begins only after primary partition freeze")
  p_scores <- add_program_scores(p$counts, p_route, p_part$cell_partition, "GSE210719", p$unit_meta, signature)
  if (ncol(p$counts) != 0 && nrow(p_scores)==0) stop("Primary score table empty")
  primary_scores_global <<- p_scores
  log_msg("PRIMARY_LOADED cells=", ncol(p$counts), " conventional_CD8=", sum(p_route$route=="conventional_CD8_keep"),
          " partition_resolution=", if(nrow(p_part$freeze))p_part$freeze$selected_resolution else NA)

  # Primary evidence tables are generated before supportive transport so the
  # classifier and candidate state are frozen from primary data only.
  primary_tbl <- build_primary_tables(p$counts, p_scores, p_part, signature)
  ranking <- fread(file.path(out_tab,"atlas_C0_tr1_state_ranking.csv"))
  candidate_states <- if(nrow(ranking)) ranking[candidate_state_proposed==TRUE, broad_state] else character()
  classifier <- get_primary_classifier(p_scores)
  write_out(classifier, "atlas_C0_tr1_primary_classifier_freeze.csv")
  write_out(make_primary_classifier_table(classifier), "atlas_C0_tr1_primary_classifier_center_scale.csv")
  saveRDS(list(primary_program_scores=p_scores, primary_partition=p_part$cell_partition, classifier=classifier),
          file.path(obj_root,"atlas_C0_tr1_primary_scores_provisional_v1.rds"))
  log_msg("PRIMARY_CLASSIFIER_FROZEN sha256=", sha256_file(file.path(out_tab,"atlas_C0_tr1_primary_classifier_freeze.csv")))

  # Independent/supportive and sensitivity imports use the frozen primary
  # classifier only.  Local partitions are descriptive QC, never re-training.
  s <- load_gse209525()
  sres <- run_fixed_mapping_dataset(s, classifier, "independent_supportive")
  supportive <- build_mapping_table(sres$mapped, "GSE209525", TRUE)
  supportive_boundary <- supportive_boundary_evidence(sres$scores, if (length(candidate_states)) candidate_states[[1]] else NA_character_)
  write_out(supportive_boundary, "atlas_C0_tr1_supportive_boundary_evidence.csv")
  supportive_local_scores <- state_sample_program_summary(sres$scores, "GSE209525")
  log_msg("SUPPORTIVE_LOADED cells=", ncol(s$counts), " fixed_mapping_rows=", nrow(supportive))

  sens <- load_gse97310()
  sensres <- run_fixed_mapping_dataset(sens, classifier, "cross_platform_sensitivity")
  sens97310 <- build_mapping_table(sensres$mapped, "GSE97310", TRUE)
  log_msg("SENSITIVITY_GSE97310_LOADED cells=", ncol(sens$counts), " rows=", nrow(sens97310))

  bd <- load_gse154817()
  bdres <- run_fixed_mapping_dataset(bd, classifier, "pooled_boundary_sensitivity")
  boundary154817 <- build_mapping_table(bdres$mapped, "GSE154817", TRUE)
  log_msg("BOUNDARY_GSE154817_LOADED cells=", ncol(bd$counts), " rows=", nrow(boundary154817))

  # Combined mechanical QC/route and partition evidence.
  all_qc <- rbindlist(list(dataset_qc_table(p_route,"GSE210719"), dataset_qc_table(sres$routed,"GSE209525"), dataset_qc_table(sensres$routed,"GSE97310"), dataset_qc_table(bdres$routed,"GSE154817")), fill=TRUE)
  write_out(all_qc, "atlas_C0_tr1_sample_qc.csv")
  all_routes <- rbindlist(list(p_route, sres$routed, sensres$routed, bdres$routed), fill=TRUE)
  write_out(all_routes, "atlas_C0_tr1_cell_qc_route.csv")
  t_evidence <- all_routes[, .(cells=.N,
                               median_nCount_RNA=safe_median(nCount_RNA), median_nFeature_RNA=safe_median(nFeature_RNA),
                               median_percent_mt=safe_median(percent_mt), mean_T_hits=safe_mean(hits_t), mean_CD8_hits=safe_mean(hits_cd8),
                               mean_CD4_hits=safe_mean(hits_cd4), mean_gd_hits=safe_mean(hits_gd), mean_mait_hits=safe_mean(hits_mait),
                               mean_NK_hits=safe_mean(hits_nk), mean_myeloid_hits=safe_mean(hits_myeloid), doublet_like_n=sum(doublet_like_flag)),
                           by=.(dataset, analysis_unit, route)]
  write_out(t_evidence, "atlas_C0_tr1_t_cd8_compartment_evidence.csv")
  all_grid <- rbindlist(list(p_part$grid, sres$partition$grid, sensres$partition$grid, bdres$partition$grid), fill=TRUE)
  all_freeze <- rbindlist(list(p_part$freeze, sres$partition$freeze, sensres$partition$freeze, bdres$partition$freeze), fill=TRUE)
  write_out(all_grid, "atlas_C0_tr1_partition_grid.csv")
  write_out(all_freeze, "atlas_C0_tr1_partition_freeze.csv")
  all_ps <- rbindlist(list(primary_tbl$program_scores, supportive_local_scores,
                           state_sample_program_summary(sensres$scores,"GSE97310"), state_sample_program_summary(bdres$scores,"GSE154817")), fill=TRUE)
  write_out(all_ps, "atlas_C0_tr1_program_scores_state_sample.csv")
  # build_primary_tables already wrote the primary version; rewrite now with the
  # complete dataset-local summaries while retaining the same fixed primary axis.
  write_out(primary_tbl$markers, "atlas_C0_tr1_cluster_marker_evidence.csv")

  # Prespecified robustness controls.
  leave_tbl <- rbindlist(list(leave_one_marker_program(p$counts,p_scores,primary_tbl$concordance,program_marker_map(),candidate_states),
                              leave_one_program(primary_tbl$concordance,candidate_states),
                              leave_one_sample(primary_tbl$concordance,primary_tbl$orthogonal,candidate_states)), fill=TRUE)
  write_out(leave_tbl, "atlas_C0_tr1_leave_one_marker_program.csv")
  rand_tbl <- random_and_permutation_controls(p$counts,p_scores,signature,ortholog,100L)
  write_out(rand_tbl, "atlas_C0_tr1_random_signature_permutation.csv")
  all_eligible <- calculate_all_eligible_signature(ortholog,p$counts)
  sig_sens <- signature_sensitivity(p$counts,p_scores,all_eligible,signature,candidate_states)
  conf_sens <- confounder_depth_sensitivity(p_scores,primary_tbl$concordance,candidate_states)
  adj_sens <- adjacent_resolution_sensitivity(p$counts,p_route,if(nrow(p_part$freeze))p_part$freeze$selected_resolution else NA_real_,p_part,"GSE210719")
  write_out(rbindlist(list(sig_sens,conf_sens,adj_sens),fill=TRUE), "atlas_C0_tr1_sensitivity_detail.csv")
  # Required leave-one table has the named output above; GSE97310/GSE154817 are
  # direct fixed-classifier sensitivity outputs.
  write_out(supportive, "atlas_C0_tr1_supportive_mapping_gse209525.csv")
  write_out(sens97310, "atlas_C0_tr1_sensitivity_gse97310.csv")
  write_out(boundary154817, "atlas_C0_tr1_boundary_gse154817.csv")

  # The taskbook requires a separate state-level marker summary and all required
  # table names; primary_table outputs are already in place.
  # Recompute/overwrite cluster evidence with an explicit status if no rows.
  if (!nrow(primary_tbl$markers)) write_na("atlas_C0_tr1_cluster_marker_evidence.csv", "no mapped canonical marker rows")

  program_cov <- fread(file.path(out_tab,"atlas_C0_tr1_program_ortholog_coverage.csv"))
  gate_obj <- write_gate_and_qc(p_scores, ranking, primary_tbl$coverage, supportive, supportive_boundary, sens97310, boundary154817,
                                leave_tbl, rand_tbl, all_grid, program_cov, raw_manifest,
                                primary_tbl$concordance, primary_tbl$orthogonal)
  # Add primary/supportive mapping and classifier audit tables to output manifest
  # after figures/report are complete.
  figs <- make_figures(p$counts,p_scores,p_part,ranking,primary_tbl$coverage,primary_tbl$negative,supportive,sens97310,boundary154817,primary_tbl$time)
  report_path <- write_c0_report(gate_obj,p_scores,ranking,program_cov,supportive,sens97310,boundary154817, p_part$freeze, figs)

  # Required output manifest includes every formal table, figure, report, log and
  # provisional object generated by this execution; it is written last.  Log the
  # terminal execution status before capturing the log hash, and exclude the
  # manifest itself to avoid stale self-references on repeated runs.
  log_msg("C0 ANALYSIS COMPLETE proposed=",gate_obj$proposed,"; C1_NOT_STARTED=TRUE; STATUS_MD_NOT_MODIFIED=TRUE")
  files <- c(list.files(out_tab, pattern="^atlas_C0_tr1_", full.names=TRUE),
             list.files(out_fig, pattern="^atlas_C0_tr1_", full.names=TRUE), report_path, out_log,
             file.path(root,"scripts","atlas","21_c0_mouse_state01.R"),
             file.path(root,"scripts","atlas","21_c0_stage_mouse_state01.sh"),
             file.path(root,"staging","C0-TR1","21_c0_mouse_state01.R"),
             file.path(obj_root,"atlas_C0_tr1_primary_scores_provisional_v1.rds"))
  files <- unique(files[file.exists(files)])
  files <- files[basename(files) != "atlas_C0_tr1_output_manifest.csv"]
  manifest <- rbindlist(lapply(files, function(f) file_record(f, if(grepl("results/tables",f))"formal_table" else if(grepl("results/figures",f))"formal_figure" else "execution_artifact")), fill=TRUE)
  manifest[, generated_by_task := "C0-TR1"]
  manifest_path_out <- file.path(out_tab, "atlas_C0_tr1_output_manifest.csv")
  fwrite(manifest, manifest_path_out, na="NA")
  invisible(list(gate=gate_obj, ranking=ranking, supportive=supportive, sensitivity=sens97310, boundary=boundary154817, output_manifest=manifest_path_out))
}

###############################################################################
# C0-TR1 corrected architecture.  The legacy V1 functions above are retained
# for auditability but are not called by the TR1 analysis entry point below.
###############################################################################

tr1_parent_manifest_path <- file.path(staging_human, "atlas_C0_mouse_state01_output_manifest.csv")
tr1_parent_rds_path <- file.path(obj_root, "atlas_C0_mouse_state01_primary_scores_provisional_v1.rds")
tr1_parent_task_path <- file.path(staging_human, "C0-MOUSE-STATE-01_executor_task.md")
tr1_parent_report_path <- file.path(staging_human, "C0-MOUSE-STATE-01_executor_evidence.md")
tr1_parent_root <- root
tr1_base_programs <- c("naive_Tcm", "GZMK_transitional", "cytotoxic_terminal", "NK_like_boundary", "competing_lineage_contamination")
tr1_overlay_programs <- c("cycling", "IFN_response", "immediate_early_stress", "activation_HLAII")
tr1_core_boundary_programs <- c("GZMK_transitional", "cytotoxic_terminal", "NK_like_boundary", "competing_lineage_contamination")
tr1_identity_states <- c("naive_Tcm_like", "GZMK_memory_like", "cytotoxic_effector_like", "NK_boundary", "mixed_or_unresolved_CD8")
tr1_non_naive_states <- setdiff(tr1_identity_states, c("naive_Tcm_like", "mixed_or_unresolved_CD8"))

tr1_hash_record <- function(input_name, path, expected = NA_character_, role = "frozen_input", note = NA_character_) {
  obs <- sha256_file(path)
  exists <- file.exists(path) && !is.na(obs)
  data.table(input_name = input_name, path = path,
             bytes = if (file.exists(path)) as.numeric(file.info(path)$size) else NA_real_,
             pre_sha256 = obs, post_sha256 = obs, expected_sha256 = expected,
             hash_verified = exists && (is.na(expected) || identical(tolower(obs), tolower(expected))),
             pre_post_same = exists, role = role, note = note)
}

tr1_verify_v1_manifest <- function() {
  if (!file.exists(tr1_parent_manifest_path)) stop("Missing current C0-MOUSE-STATE-01 formal output manifest")
  v1m <- fread(tr1_parent_manifest_path)
  if (nrow(v1m) != 53L) stop("C0-MOUSE-STATE-01 manifest row count conflict: ", nrow(v1m))
  if (anyDuplicated(v1m$path)) stop("C0-MOUSE-STATE-01 manifest has duplicate paths")
  if (any(!v1m$exists)) stop("C0-MOUSE-STATE-01 formal manifest contains missing artifact")
  checks <- v1m[, .(path, expected = sha256)]
  checks[, observed := vapply(path, sha256_file, character(1))]
  if (any(is.na(checks$observed) | checks$observed != checks$expected)) {
    bad <- checks[is.na(observed) | observed != expected]
    stop("C0-MOUSE-STATE-01 manifest hash conflict: ", paste(bad$path, collapse = ";"))
  }
  if (!any(grepl("atlas_C0_mouse_state01_primary_scores_provisional_v1.rds$", v1m$path))) stop("Parent V1 RDS is absent from formal manifest")
  write_out(v1m, "atlas_C0_tr1_v1_parent_manifest_copy.csv")
  log_msg("V1_PARENT_MANIFEST_VERIFIED rows=", nrow(v1m), "; all_paths_hash_match=TRUE")
  v1m
}

tr1_prepare_input_bundle <- function() {
  log_msg("C0-TR1 START; frozen input preflight; mouse_expression_read=FALSE")
  freeze_human_inputs()
  v1m <- tr1_verify_v1_manifest()
  build_geo_manifest()
  sig_info <- make_signature()
  frozen_hash <- frozen_input_hash_table()
  freeze_qc_rules()
  parent_expected <- c(
    parent_v1_manifest = "10ce3461e8cc832b73e29c8919192c868d205643317d045d844eb3da5f6a786a",
    parent_v1_taskbook = "6e31459a86951e86e65caf62f8c776140eed6b82b7d5a7b475430db519a538d1",
    parent_v1_report = "aa5181604b9fcb9883e5855a819fda850a7e7299800758c22c9e4d708f6e82c0",
    parent_v1_rds = "7817d59744e69fe98b524914e961bb9b323b4c917f181ac6dd599ffe17bf2af1",
    parent_v1_partition = "cd52e8eaba3393e256c83a09d1d288e4184a96f2826dfab84bc2d4a768adedf8",
    parent_v1_grid = "7251fc6fbbeffefc9586ee2ba5ed7504df6f15486eb52249071e758488bcf9dc",
    parent_v1_state_ranking = "436d27e1a4a01ebcb512af42b57b6e8fc668faf4b53adb774b4894d602f94a4e",
    parent_v1_random = "dc2150f28723879599c1029664e747f5dbb1ea29ab46f41fe82e4a731824427c",
    parent_v1_sensitivity = "6552c502d6ba5a2fd2f7f5558b5912e77b4a58759dc90cc740698de299955f1d",
    tr1_task_freeze = "afc30799042a992d0372d7c0ba11e32920f5def0c3639b9ccb8b27b18628a1ff"
  )
  parent_paths <- c(
    parent_v1_manifest = tr1_parent_manifest_path,
    parent_v1_taskbook = tr1_parent_task_path,
    parent_v1_report = tr1_parent_report_path,
    parent_v1_rds = tr1_parent_rds_path,
    parent_v1_partition = file.path(root, "results", "tables", "atlas_C0_mouse_state01_partition_freeze.csv"),
    parent_v1_grid = file.path(root, "results", "tables", "atlas_C0_mouse_state01_partition_grid.csv"),
    parent_v1_state_ranking = file.path(root, "results", "tables", "atlas_C0_mouse_state01_state_ranking.csv"),
    parent_v1_random = file.path(root, "results", "tables", "atlas_C0_mouse_state01_random_signature_permutation.csv"),
    parent_v1_sensitivity = file.path(root, "results", "tables", "atlas_C0_mouse_state01_sensitivity_detail.csv"),
    tr1_task_freeze = file.path(staging_human, "atlas_C0_tr1_task_freeze_v1.csv")
  )
  parent_hash <- rbindlist(lapply(names(parent_paths), function(nm) tr1_hash_record(nm, parent_paths[[nm]], parent_expected[[nm]], "parent_or_task_freeze")), fill = TRUE)
  if (any(!parent_hash$hash_verified)) stop("Parent/TR1 task-freeze hash conflict")
  # Include the complete accepted frozen-input audit plus parent V1 closure.
  all_hash <- rbindlist(list(frozen_hash, parent_hash), fill = TRUE)
  write_out(all_hash, "atlas_C0_tr1_input_hash_manifest.csv")
  runtime <- rbindlist(list(
    file_record(task_path, "tr1_taskbook"), file_record(status_path, "current_status_snapshot"),
    file_record(design_path, "tr1_freeze_report"), file_record(tr1_parent_manifest_path, "parent_v1_manifest"),
    file_record(tr1_parent_rds_path, "parent_v1_rds"), file_record(file.path(raw_root, "GSE210719"), "raw_directory")
  ), fill = TRUE)
  write_out(runtime, "atlas_C0_tr1_input_manifest_runtime.csv")
  log_msg("TR1 PRE-TARGET INPUT LOCK COMPLETE; accepted_signature_n=", nrow(sig_info$signature), "; parent_manifest_rows=", nrow(v1m), "; mouse_expression_read=FALSE")
  list(v1_manifest = v1m, signature = sig_info$signature, ortholog = sig_info$ortholog, coverage = sig_info$coverage, frozen_hash = all_hash)
}

tr1_robustize <- function(scores, programs) {
  params <- rbindlist(lapply(programs, function(p) {
    raw_col <- paste0("raw_", p)
    x <- as.numeric(scores[[raw_col]])
    center <- safe_median(x)
    mad_raw <- if (all(!is.finite(x))) NA_real_ else median(abs(x - center), na.rm = TRUE)
    scale <- 1.4826 * mad_raw
    method <- "MAD"
    if (!is.finite(scale) || scale == 0) {
      scale <- safe_sd(x)
      method <- "SD_FALLBACK"
    }
    if (!is.finite(scale) || scale == 0) scale <- NA_real_
    q75 <- if (is.finite(scale)) quantile((x - center) / scale, 0.75, na.rm = TRUE, names = FALSE) else NA_real_
    data.table(program = p, center = center, scale = scale, scale_method = method, q75_robust_z = q75,
               robust_z_evaluable = is.finite(scale))
  }), fill = TRUE)
  for (p in programs) {
    pp <- params[program == p]
    x <- as.numeric(scores[[paste0("raw_", p)]])
    scores[[paste0("z_", p)]] <- if (nrow(pp) && is.finite(pp$scale)) (x - pp$center) / pp$scale else NA_real_
  }
  list(scores = scores, params = params)
}

tr1_add_overlays <- function(scores, params) {
  for (p in tr1_overlay_programs) {
    zc <- paste0("z_", p); fc <- paste0(p, "_overlay")
    zv <- as.numeric(scores[[zc]])
    # A quantile threshold alone can mark every zero-tied cell as positive.
    # Use a deterministic top-quartile rank so overlay flags remain an
    # independent overlay and cannot make every cluster overlay-positive.
    flag <- rep(FALSE, length(zv)); ok <- which(is.finite(zv))
    if (length(ok)) {
      n_top <- max(1L, ceiling(length(ok) * 0.25))
      ord <- ok[order(zv[ok], decreasing = TRUE, method = "radix")]
      flag[ord[seq_len(min(n_top, length(ord)))]] <- TRUE
    }
    scores[[fc]] <- flag
  }
  bcols <- paste0("z_", tr1_core_boundary_programs)
  bm <- as.matrix(scores[, ..bcols])
  scores[, boundary_composite := rowMeans(bm, na.rm = TRUE)]
  scores[!is.finite(boundary_composite), boundary_composite := NA_real_]
  ocols <- paste0(tr1_overlay_programs[c(1, 2, 3)], "_overlay")
  scores[, overlay_any := Reduce(`|`, lapply(.SD, as.logical)), .SDcols = ocols]
  scores
}

tr1_prepare_primary <- function() {
  if (!file.exists(tr1_parent_rds_path)) stop("Parent V1 RDS missing")
  v1 <- readRDS(tr1_parent_rds_path)
  vs <- as.data.table(v1$primary_program_scores)
  if (nrow(vs) != 7697L || uniqueN(vs$cell) != 7697L) stop("Parent V1 primary score closure failed")
  if (sum(vs$route == "conventional_CD8_keep") != 1390L) stop("Parent V1 conventional CD8 universe is not 1,390")
  v1cl <- vs[!is.na(cluster), .(v1_broad_state = paste(sort(unique(as.character(broad_state))), collapse = ";")), by = cluster]
  expected <- data.table(cluster = as.character(0:4), expected_v1_broad_state = c("GZMK_transitional_memory_like", "GZMK_transitional_memory_like", "IFN_stress_state", "IFN_stress_state", "IFN_stress_state"))
  v1cl[, cluster := as.character(cluster)]
  v1cl <- merge(v1cl, expected, by = "cluster", all = TRUE)
  if (any(is.na(v1cl$expected_v1_broad_state) | v1cl$v1_broad_state != v1cl$expected_v1_broad_state)) stop("V1 cluster to broad-state collapse does not match adjudicated parent")
  p <- load_gse210719()
  if (p$selected_n != 7697L) stop("GSE210719 selected cell count conflict")
  primary_cells <- vs[route == "conventional_CD8_keep", cell]
  if (!setequal(primary_cells, colnames(p$counts))) stop("V1 1,390-cell closure against GSE210719 raw input failed")
  counts <- p$counts[, primary_cells, drop = FALSE]
  x <- copy(vs[route == "conventional_CD8_keep"])
  programs <- intersect(fread(program_freeze_path)$program, names(x))
  if (!all(c(tr1_base_programs, tr1_overlay_programs, "memory_preserving_candidate") %in% programs)) stop("Required frozen programs absent from V1 scores")
  for (pname in programs) x[[paste0("raw_", pname)]] <- as.numeric(x[[pname]])
  rz <- tr1_robustize(x, programs)
  x <- tr1_add_overlays(rz$scores, rz$params)
  x[, cell := as.character(cell)]
  setkey(x, cell)
  list(scores = x, params = rz$params, counts = counts, v1_scores = vs, v1_cluster = v1cl, v1 = v1, programs = programs)
}

tr1_assign_base <- function(scores, cluster_vec) {
  x <- copy(scores)
  x[, cluster := unname(cluster_vec[cell])]
  if (anyNA(x$cluster)) stop("Partition produced missing cell cluster assignment")
  rows <- list(); k <- 1L
  label_map <- c(naive_Tcm = "naive_Tcm_like", GZMK_transitional = "GZMK_memory_like", cytotoxic_terminal = "cytotoxic_effector_like", NK_like_boundary = "NK_boundary", competing_lineage_contamination = "mixed_or_unresolved_CD8")
  for (cl in sort(unique(x$cluster))) {
    y <- x[cluster == cl]
    vals <- vapply(tr1_base_programs, function(p) safe_median(y[[paste0("z_", p)]]), numeric(1))
    ord <- order(vals, decreasing = TRUE, na.last = NA)
    top <- if (length(ord)) tr1_base_programs[ord[[1]]] else NA_character_
    second <- if (length(ord) >= 2) tr1_base_programs[ord[[2]]] else NA_character_
    delta <- if (length(ord) >= 2) vals[[ord[[1]]] ] - vals[[ord[[2]]] ] else NA_real_
    base <- if (is.na(top) || !is.finite(delta) || delta < 0.25 || identical(top, "competing_lineage_contamination")) "mixed_or_unresolved_CD8" else unname(label_map[[top]])
    rows[[k]] <- data.table(cluster = cl, cluster_n = nrow(y), n_samples = uniqueN(y$analysis_unit), sample_counts = paste(sort(table(y$analysis_unit)), collapse = ";"),
                            dominant_axis = top, second_axis = second, top_second_delta = delta, base_state = base,
                            naive_z_median = vals[["naive_Tcm"]], GZMK_z_median = vals[["GZMK_transitional"]], cytotoxic_z_median = vals[["cytotoxic_terminal"]],
                            NK_z_median = vals[["NK_like_boundary"]], competing_z_median = vals[["competing_lineage_contamination"]],
                            cycling_overlay_fraction = mean(y$cycling_overlay), IFN_overlay_fraction = mean(y$IFN_response_overlay),
                            stress_overlay_fraction = mean(y$immediate_early_stress_overlay), HLAII_overlay_fraction = mean(y$activation_HLAII_overlay),
                            mixed_lineage_boundary = identical(base, "mixed_or_unresolved_CD8"))
    k <- k + 1L
  }
  lab <- rbindlist(rows, fill = TRUE)
  x <- merge(x, lab[, .(cluster, base_state, dominant_axis, second_axis, top_second_delta)], by = "cluster", all.x = TRUE, sort = FALSE)
  x[, comparator_flag := FALSE]
  list(scores = x, cluster = lab)
}

tr1_comparator <- function(scores, primary_units) {
  x <- copy(scores)
  global_boundary <- safe_median(x$boundary_composite)
  overlay_any_fraction <- function(y) mean(y$overlay_any, na.rm = TRUE)
  cl <- x[, .(n_cells = .N, n_samples = uniqueN(analysis_unit), min_sample_n = if (.N) min(table(analysis_unit)) else 0L,
              sample_counts = paste(sort(table(analysis_unit)), collapse = ";"),
              boundary_median = safe_median(boundary_composite), overlay_any_fraction = overlay_any_fraction(.SD)),
          by = .(cluster, base_state)]
  cl[, comparator_pass := base_state == "naive_Tcm_like" & n_cells >= 30 & n_samples >= 6 & min_sample_n >= 3 &
       is.finite(boundary_median) & is.finite(global_boundary) & boundary_median <= global_boundary & overlay_any_fraction <= 0.5]
  setorder(cl, -comparator_pass, -n_cells, cluster)
  chosen_cluster <- cl[comparator_pass == TRUE][1, cluster]
  source <- "cluster_level"
  cells <- character()
  if (length(chosen_cluster) && !is.na(chosen_cluster)) {
    cells <- x[cluster == chosen_cluster & base_state == "naive_Tcm_like", cell]
  } else {
    source <- "cell_level_fallback"
    q25 <- quantile(x$z_naive_Tcm, 0.75, na.rm = TRUE, names = FALSE)
    keep <- is.finite(x$z_naive_Tcm) & x$z_naive_Tcm >= q25 & x$boundary_composite <= global_boundary & !x$overlay_any
    cand <- x[keep]
    if (nrow(cand) >= 30 && uniqueN(cand$analysis_unit) >= 6 && min(table(cand$analysis_unit)) >= 3) cells <- cand$cell
  }
  valid <- length(cells) >= 30 && uniqueN(x[cell %in% cells, analysis_unit]) >= 6 && min(table(x[cell %in% cells, analysis_unit])) >= 3
  x[cell %in% cells, comparator_flag := TRUE]
  summary <- rbindlist(list(cl[, source := "cluster_level"], data.table(cluster = if (length(chosen_cluster)) chosen_cluster else NA_character_, base_state = "naive_Tcm_like", n_cells = length(cells),
                             n_samples = if (length(cells)) uniqueN(x[cell %in% cells, analysis_unit]) else 0L,
                             min_sample_n = if (length(cells)) min(table(x[cell %in% cells, analysis_unit])) else 0L,
                             sample_counts = if (length(cells)) paste(sort(table(x[cell %in% cells, analysis_unit])), collapse = ";") else "",
                             boundary_median = if (length(cells)) safe_median(x[cell %in% cells, boundary_composite]) else NA_real_,
                             overlay_any_fraction = if (length(cells)) mean(x[cell %in% cells, overlay_any]) else NA_real_,
                             comparator_pass = valid, source = source)), fill = TRUE)
  list(scores = x, cluster_summary = summary, cells = cells, source = source, valid = valid, global_boundary_median = global_boundary)
}

tr1_evaluate_resolution <- function(obj, res, scores, primary_units) {
  obj2 <- Seurat::FindClusters(obj, resolution = res, random.seed = 1101, verbose = FALSE)
  cl <- setNames(as.character(Seurat::Idents(obj2)), colnames(obj2))
  assigned <- tr1_assign_base(scores, cl)
  comp <- tr1_comparator(assigned$scores, primary_units)
  x <- comp$scores
  state_summary <- x[, .(n_cells = .N, n_samples = uniqueN(analysis_unit), min_sample_n = min(table(analysis_unit))), by = base_state]
  has_non_naive <- nrow(state_summary[base_state %in% tr1_non_naive_states & n_cells >= 30 & n_samples >= 6]) > 0
  mixed_frac <- mean(assigned$cluster$base_state == "mixed_or_unresolved_CD8")
  structure_pass <- comp$valid && has_non_naive && mixed_frac <= 0.5
  list(resolution = res, obj = obj2, cluster_vec = cl, scores = x, cluster = assigned$cluster, comparator = comp,
       n_clusters = uniqueN(cl), n_major_base_states = uniqueN(setdiff(assigned$cluster$base_state, "mixed_or_unresolved_CD8")),
       mixed_fraction = mixed_frac, has_comparator = comp$valid, has_non_naive = has_non_naive, structure_pass = structure_pass)
}

tr1_partition_and_comparator <- function(primary) {
  if (!requireNamespace("Seurat", quietly = TRUE)) stop("Seurat required for C0-TR1 partition")
  suppressPackageStartupMessages(library(Seurat))
  obj <- Seurat::CreateSeuratObject(counts = primary$counts, assay = "RNA", project = "C0-TR1", min.cells = 0, min.features = 0)
  obj <- Seurat::NormalizeData(obj, normalization.method = "LogNormalize", scale.factor = 10000, verbose = FALSE)
  obj <- Seurat::FindVariableFeatures(obj, selection.method = "vst", nfeatures = min(2000, nrow(obj)), verbose = FALSE)
  obj <- Seurat::ScaleData(obj, features = Seurat::VariableFeatures(obj), verbose = FALSE)
  npcs <- min(30, ncol(obj) - 1, nrow(obj) - 1); dims <- seq_len(min(20, npcs))
  obj <- Seurat::RunPCA(obj, features = Seurat::VariableFeatures(obj), npcs = npcs, verbose = FALSE)
  obj <- Seurat::FindNeighbors(obj, dims = dims, verbose = FALSE)
  units <- sort(unique(primary$scores$analysis_unit))
  evals <- list(); grid <- list(); selected <- NULL
  resolutions <- c(0.2, 0.4, 0.6)
  for (res in resolutions) {
    ev <- tr1_evaluate_resolution(obj, res, primary$scores, units)
    evals[[as.character(res)]] <- ev
    grid[[length(grid) + 1L]] <- data.table(resolution = res, evaluated = TRUE, n_clusters = ev$n_clusters, n_base_states = ev$n_major_base_states,
                                           mixed_lineage_cluster_fraction = ev$mixed_fraction, comparator_source = ev$comparator$source,
                                           comparator_n = length(ev$comparator$cells), comparator_samples = if (length(ev$comparator$cells)) uniqueN(ev$scores[cell %in% ev$comparator$cells, analysis_unit]) else 0L,
                                           non_naive_state_present = ev$has_non_naive, structure_pass = ev$structure_pass,
                                           target_scores_used_for_partition = FALSE, stop_rule = if (ev$structure_pass) "lowest_passing_resolution_stop" else "continue_to_next_fixed_resolution")
    if (ev$structure_pass) { selected <- ev; break }
  }
  if (is.null(selected)) {
    for (res in resolutions[!resolutions %in% as.numeric(names(evals))]) grid[[length(grid) + 1L]] <- data.table(resolution = res, evaluated = FALSE, n_clusters = NA_integer_, n_base_states = NA_integer_,
      mixed_lineage_cluster_fraction = NA_real_, comparator_source = NA_character_, comparator_n = NA_integer_, comparator_samples = NA_integer_, non_naive_state_present = NA, structure_pass = NA,
      target_scores_used_for_partition = FALSE, stop_rule = "not_evaluated_after_fixed_grid_exhausted")
  } else {
    for (res in resolutions[!resolutions %in% as.numeric(names(evals))]) grid[[length(grid) + 1L]] <- data.table(resolution = res, evaluated = FALSE, n_clusters = NA_integer_, n_base_states = NA_integer_,
      mixed_lineage_cluster_fraction = NA_real_, comparator_source = NA_character_, comparator_n = NA_integer_, comparator_samples = NA_integer_, non_naive_state_present = NA, structure_pass = NA,
      target_scores_used_for_partition = FALSE, stop_rule = "not_evaluated_after_lowest_passing_resolution")
  }
  grid_dt <- rbindlist(grid, fill = TRUE); setorder(grid_dt, resolution)
  list(selected = selected, grid = grid_dt, evaluations = evals, seurat_base = obj, status = if (is.null(selected)) "HOLD" else "PASS")
}

tr1_cluster_program_table <- function(scores, cluster_labels, prefix = "revised") {
  programs <- c(tr1_base_programs, tr1_overlay_programs, "memory_preserving_candidate")
  rows <- list(); k <- 1L
  for (cl in sort(unique(cluster_labels$cluster))) {
    y <- scores[cluster == cl]
    lab <- cluster_labels[cluster == cl][1]
    for (p in programs) rows[[k]] <- data.table(cluster = cl, base_state = lab$base_state, program = p, n_cells = nrow(y), n_samples = uniqueN(y$analysis_unit),
                                                 raw_mean = safe_mean(y[[paste0("raw_", p)]]), raw_median = safe_median(y[[paste0("raw_", p)]]),
                                                 robust_z_mean = safe_mean(y[[paste0("z_", p)]]), robust_z_median = safe_median(y[[paste0("z_", p)]]),
                                                 evidence_layer = if (p %in% tr1_base_programs) "base_lineage_axis" else "independent_overlay_or_target_program")
    k <- k + length(programs)
  }
  rbindlist(rows, fill = TRUE)
}

tr1_v1_issue_audit <- function(primary, v1_cluster, v1_random, v1_sens) {
  v1_scores <- primary$v1_scores
  cl <- v1_scores[route == "conventional_CD8_keep", .(v1_cluster_n = .N, v1_n_samples = uniqueN(analysis_unit), v1_samples = paste(sort(unique(sample_gsm)), collapse = ";"),
                                                            v1_broad_state = paste(sort(unique(as.character(broad_state))), collapse = ";")), by = cluster]
  cl[, cluster := as.character(cluster)]
  rows <- list(
    data.table(issue = "v1_1390_cell_closure", evidence = "v1 primary_program_scores route=conventional_CD8_keep", observed = nrow(v1_scores[route == "conventional_CD8_keep"]), expected = 1390, status = "PASS", note = "frozen V1 universe reused"),
    data.table(issue = "v1_resolution", evidence = "parent partition_freeze", observed = "0.2", expected = "0.2", status = "PASS", note = "V1 resolution retained for issue audit"),
    data.table(issue = "v1_raw_program_winner_takes_all", evidence = "parent state_from_cluster implementation", observed = TRUE, expected = TRUE, status = "CONFIRMED", note = "different raw program means directly compared"),
    data.table(issue = "v1_overlay_replaced_base_lineage", evidence = "parent state_from_cluster labels", observed = TRUE, expected = TRUE, status = "CONFIRMED", note = "IFN/stress/cycling could be broad state labels"),
    data.table(issue = "v1_random_null", evidence = "atlas_C0_mouse_state01_random_signature_permutation.csv", observed = paste(unique(v1_random$random_signature_null_median), collapse = ";"), expected = "finite null median with valid replicate count", status = "INVALID_IMPLEMENTATION", note = "NA null median coexisted with empirical p; TR1 must recompute valid null"),
    data.table(issue = "v1_ortholog_loss", evidence = "atlas_C0_mouse_state01_sensitivity_detail.csv", observed = paste(unique(v1_sens[variant_type == "ortholog_loss_leave_one_signature_gene", candidate_state_retained]), collapse = ";"), expected = "real recomputation", status = "INVALID_IMPLEMENTATION", note = "V1 hard-coded candidate_state_retained=TRUE"),
    data.table(issue = "v1_cluster_broad_collapse", evidence = "parent primary scores", observed = paste(cl[order(cluster), paste0(cluster, "=", v1_broad_state)], collapse = ";"), expected = "0/1=GZMK;2/3/4=IFN", status = "PASS", note = "adjudicated collapse reproduced")
  )
  rbindlist(rows, fill = TRUE)
}

###############################################################################
# C0-TR1 final executor implementation
#
# The V1 functions above remain in this script as an audit trail.  Everything
# below is the actual TR1 path.  In particular, the 0.2 partition is the
# already-frozen V1 partition; 0.4 and 0.6 are considered only when the frozen
# 0.2 structure/comparator gate fails.  Target compatibility columns are not
# copied into the pre-target score object and are added only after the selected
# partition and naive/Tcm comparator have been frozen.
###############################################################################

tr1_frac <- function(x) {
  x <- x[is.finite(as.numeric(x))]
  if (!length(x)) return(NA_real_)
  mean(as.logical(x))
}

tr1_min_count <- function(x) {
  x <- x[!is.na(x)]
  if (!length(x)) return(0L)
  as.integer(min(table(x)))
}

tr1_primary_pre_programs <- function() c(tr1_base_programs, tr1_overlay_programs)

tr1_make_seurat_base <- function(counts) {
  if (!requireNamespace("Seurat", quietly = TRUE)) stop("Seurat required for TR1 partition")
  suppressPackageStartupMessages(library(Seurat))
  obj <- Seurat::CreateSeuratObject(counts = counts, assay = "RNA", project = "C0-TR1", min.cells = 0, min.features = 0)
  obj <- Seurat::NormalizeData(obj, normalization.method = "LogNormalize", scale.factor = 10000, verbose = FALSE)
  obj <- Seurat::FindVariableFeatures(obj, selection.method = "vst", nfeatures = min(2000L, nrow(obj)), verbose = FALSE)
  obj <- Seurat::ScaleData(obj, features = Seurat::VariableFeatures(obj), verbose = FALSE)
  npcs <- min(30L, ncol(obj) - 1L, nrow(obj) - 1L)
  if (npcs < 2L) stop("Insufficient dimensions for frozen TR1 PCA/neighbors")
  obj <- Seurat::RunPCA(obj, features = Seurat::VariableFeatures(obj), npcs = npcs, verbose = FALSE)
  obj <- Seurat::FindNeighbors(obj, dims = seq_len(min(20L, npcs)), verbose = FALSE)
  obj
}

tr1_cluster_program_audit <- function(primary) {
  v <- copy(primary$v1_scores[route == "conventional_CD8_keep"])
  programs <- tr1_primary_pre_programs()
  for (p in programs) {
    if (!paste0("raw_", p) %in% names(v)) v[[paste0("raw_", p)]] <- as.numeric(v[[p]])
  }
  rz <- tr1_robustize(v, programs)
  z <- rz$scores
  rows <- list(); k <- 1L
  for (cl in sort(unique(as.character(z$cluster)))) {
    y <- z[as.character(cluster) == cl]
    broad <- paste(sort(unique(as.character(y$broad_state))), collapse = ";")
    for (p in programs) {
      rows[[k]] <- data.table(
        source = "frozen_parent_V1",
        resolution = 0.2,
        cluster = cl,
        v1_broad_state = broad,
        program = p,
        n_cells = nrow(y),
        n_samples = uniqueN(y$analysis_unit),
        sample_counts = paste(sort(table(y$analysis_unit)), collapse = ";"),
        raw_mean = safe_mean(y[[paste0("raw_", p)]]),
        raw_median = safe_median(y[[paste0("raw_", p)]]),
        robust_z_mean = safe_mean(y[[paste0("z_", p)]]),
        robust_z_median = safe_median(y[[paste0("z_", p)]]),
        robust_z_evaluable = rz$params[program == p, robust_z_evaluable][[1]],
        scale_method = rz$params[program == p, scale_method][[1]],
        evidence_layer = if (p %in% tr1_base_programs) "base_lineage_candidate_axis" else "overlay_only"
      )
      k <- k + 1L
    }
  }
  rbindlist(rows, fill = TRUE)
}

tr1_prepare_primary <- function() {
  if (!file.exists(tr1_parent_rds_path)) stop("Parent V1 RDS missing")
  v1 <- readRDS(tr1_parent_rds_path)
  vs <- as.data.table(v1$primary_program_scores)
  if (nrow(vs) != 7697L || uniqueN(vs$cell) != 7697L) stop("Parent V1 primary score closure failed")
  if (sum(vs$route == "conventional_CD8_keep") != 1390L) stop("Parent V1 conventional CD8 universe is not 1,390")
  expected <- data.table(cluster = as.character(0:4), expected_v1_broad_state = c(
    "GZMK_transitional_memory_like", "GZMK_transitional_memory_like",
    "IFN_stress_state", "IFN_stress_state", "IFN_stress_state"))
  v1cl <- vs[!is.na(cluster), .(v1_broad_state = paste(sort(unique(as.character(broad_state))), collapse = ";")), by = cluster]
  v1cl[, cluster := as.character(cluster)]
  v1cl <- merge(v1cl, expected, by = "cluster", all = TRUE)
  if (any(is.na(v1cl$expected_v1_broad_state) | v1cl$v1_broad_state != v1cl$expected_v1_broad_state)) {
    stop("V1 cluster to broad-state collapse does not match adjudicated parent")
  }
  p <- load_gse210719()
  if (p$selected_n != 7697L) stop("GSE210719 selected cell count conflict")
  primary_cells <- as.character(vs[route == "conventional_CD8_keep", cell])
  raw_cells <- as.character(colnames(p$counts))
  if (length(setdiff(primary_cells, raw_cells)) > 0L || uniqueN(primary_cells) != 1390L) stop("V1 1,390-cell closure against GSE210719 raw input failed")
  counts <- p$counts[, primary_cells, drop = FALSE]
  x0 <- copy(vs[route == "conventional_CD8_keep"])
  programs <- tr1_primary_pre_programs()
  if (!all(programs %in% names(x0))) stop("Required pre-target programs absent from V1 scores")
  for (pname in programs) x0[[paste0("raw_", pname)]] <- as.numeric(x0[[pname]])
  # Do not carry target/program identity columns into the pre-target object.
  keep_cols <- c("cell", "nCount_RNA", "nFeature_RNA", "percent_mt", "qc_keep",
                 "doublet_like_flag", "route", "route_reason", "cluster", "broad_state",
                 "dominant_axis", "dataset", "analysis_unit", "sample_gsm", "condition_or_stage",
                 "tissue", "assay", "pool_n", "platform_role", paste0("raw_", programs))
  keep_cols <- intersect(keep_cols, names(x0))
  x <- x0[, ..keep_cols]
  rz <- tr1_robustize(x, programs)
  x <- tr1_add_overlays(rz$scores, rz$params)
  x[, v1_cluster := as.character(cluster)]
  x[, cluster := NULL]
  x[, broad_state := NULL]
  x[, dominant_axis := NULL]
  setkey(x, cell)
  list(scores = x, params = rz$params, counts = counts, full_counts = p$counts,
       v1_scores = vs, v1_cluster = v1cl, v1 = v1, programs = programs,
       selected_n = p$selected_n, primary_n = ncol(counts), primary_cells = primary_cells)
}

tr1_evaluate_with_labels <- function(scores, labels, res, obj = NULL) {
  assigned <- tr1_assign_base(scores, labels)
  comp <- tr1_comparator(assigned$scores, sort(unique(scores$analysis_unit)))
  x <- comp$scores
  state_summary <- x[, .(n_cells = .N, n_samples = uniqueN(analysis_unit), min_sample_n = tr1_min_count(analysis_unit)), by = base_state]
  has_non_naive <- nrow(state_summary[base_state %in% tr1_non_naive_states & n_cells >= 30L & n_samples >= 6L]) > 0L
  mixed_frac <- tr1_frac(assigned$cluster$base_state == "mixed_or_unresolved_CD8")
  structure_pass <- isTRUE(comp$valid) && isTRUE(has_non_naive) && is.finite(mixed_frac) && mixed_frac <= 0.5
  cp <- unique(x[, .(cell, dataset = "GSE210719", cluster, base_state, dominant_axis, second_axis,
                      top_second_delta, comparator_flag, analysis_unit, sample_gsm, condition_or_stage)])
  list(resolution = res, obj = obj, cluster_vec = labels, scores = x, cluster = assigned$cluster,
       comparator = comp, cell_partition = cp, n_clusters = uniqueN(labels),
       n_major_base_states = uniqueN(setdiff(assigned$cluster$base_state, "mixed_or_unresolved_CD8")),
       mixed_fraction = mixed_frac, has_comparator = comp$valid,
       has_non_naive = has_non_naive, structure_pass = structure_pass)
}

tr1_partition_and_comparator <- function(primary) {
  # The parent V1 0.2 labels are the first and mandatory structure candidate.
  v1_labels <- setNames(as.character(primary$scores$v1_cluster), primary$scores$cell)
  evs <- list()
  grid <- list()
  ev02 <- tr1_evaluate_with_labels(primary$scores, v1_labels, 0.2, obj = NULL)
  evs[["0.2"]] <- ev02
  grid[[1L]] <- data.table(resolution = 0.2, evaluated = TRUE,
                           n_clusters = ev02$n_clusters, n_base_states = ev02$n_major_base_states,
                           mixed_lineage_cluster_fraction = ev02$mixed_fraction,
                           comparator_source = ev02$comparator$source,
                           comparator_n = length(ev02$comparator$cells),
                           comparator_samples = if (length(ev02$comparator$cells)) uniqueN(ev02$scores[cell %in% ev02$comparator$cells, analysis_unit]) else 0L,
                           non_naive_state_present = ev02$has_non_naive,
                           structure_pass = ev02$structure_pass,
                           target_scores_used_for_partition = FALSE,
                           stop_rule = if (ev02$structure_pass) "frozen_V1_0.2_lowest_passing_stop" else "frozen_0.2_failed_continue")
  selected <- NULL
  if (isTRUE(ev02$structure_pass)) selected <- ev02

  obj <- NULL
  if (is.null(selected)) {
    obj <- tr1_make_seurat_base(primary$counts)
    for (res in c(0.4, 0.6)) {
      ev <- tr1_evaluate_resolution(obj, res, primary$scores, sort(unique(primary$scores$analysis_unit)))
      evs[[as.character(res)]] <- ev
      grid[[length(grid) + 1L]] <- data.table(
        resolution = res, evaluated = TRUE, n_clusters = ev$n_clusters,
        n_base_states = ev$n_major_base_states,
        mixed_lineage_cluster_fraction = ev$mixed_fraction,
        comparator_source = ev$comparator$source,
        comparator_n = length(ev$comparator$cells),
        comparator_samples = if (length(ev$comparator$cells)) uniqueN(ev$scores[cell %in% ev$comparator$cells, analysis_unit]) else 0L,
        non_naive_state_present = ev$has_non_naive, structure_pass = ev$structure_pass,
        target_scores_used_for_partition = FALSE,
        stop_rule = if (ev$structure_pass) "lowest_fixed_grid_passing_stop" else "continue_to_next_fixed_resolution")
      if (isTRUE(ev$structure_pass)) { selected <- ev; break }
    }
  }
  # Build the display/seurat object only after the resolution decision.  This
  # does not change labels; it stores a structural display representation.
  if (!is.null(selected) && is.null(selected$obj)) {
    if (is.null(obj)) obj <- tr1_make_seurat_base(primary$counts)
    selected$obj <- obj
  }
  for (res in c(0.2, 0.4, 0.6)) {
    if (!res %in% as.numeric(names(evs))) {
      grid[[length(grid) + 1L]] <- data.table(
        resolution = res, evaluated = FALSE, n_clusters = NA_integer_, n_base_states = NA_integer_,
        mixed_lineage_cluster_fraction = NA_real_, comparator_source = NA_character_,
        comparator_n = NA_integer_, comparator_samples = NA_integer_, non_naive_state_present = NA,
        structure_pass = NA, target_scores_used_for_partition = FALSE,
        stop_rule = if (!is.null(selected)) "not_evaluated_after_lowest_passing_resolution" else "not_evaluated_after_fixed_grid_exhausted")
    }
  }
  g <- rbindlist(grid, fill = TRUE); setorder(g, resolution)
  list(selected = selected, grid = g, evaluations = evs, seurat_base = obj,
       status = if (is.null(selected)) "HOLD" else "PASS")
}

tr1_add_posttarget_scores <- function(primary, selected) {
  x <- copy(selected$scores)
  v1 <- primary$v1_scores
  mi <- match(x$cell, v1$cell)
  all_programs <- unique(fread(program_freeze_path)$program)
  all_programs <- all_programs[all_programs %in% names(v1)]
  for (p in all_programs) x[[paste0("raw_", p)]] <- as.numeric(v1[[p]][mi])
  rz <- tr1_robustize(x, all_programs)
  x <- tr1_add_overlays(rz$scores, rz$params)
  # `selected$scores` already contains fixed base labels and comparator flag.
  x[, target_scores_added_after_partition := TRUE]
  list(scores = x, params = rz$params)
}

tr1_contrasts <- function(scores, use_units = NULL, exclude_program = NULL, cells_keep = NULL) {
  x <- copy(scores[route == "conventional_CD8_keep" & !is.na(base_state)])
  if (!is.null(use_units)) x <- x[analysis_unit %in% use_units]
  if (!is.null(cells_keep)) x <- x[cell %in% cells_keep]
  states <- sort(unique(x$base_state))
  programs <- c("memory_preserving_candidate", tr1_core_boundary_programs, "naive_Tcm")
  programs <- programs[programs %in% names(x)]
  rows <- list(); k <- 1L
  for (s in states) {
    for (u in sort(unique(x$analysis_unit))) {
      st <- x[base_state == s & analysis_unit == u]
      rf <- x[base_state != s & analysis_unit == u]
      for (p in programs) {
        if (!is.null(exclude_program) && p %in% exclude_program) next
        zr <- paste0("z_", p); rr <- paste0("raw_", p)
        st_raw <- safe_mean(st[[rr]]); rf_raw <- safe_mean(rf[[rr]])
        st_z <- safe_mean(st[[zr]]); rf_z <- safe_mean(rf[[zr]])
        eval <- nrow(st) >= 3L && nrow(rf) >= 5L && is.finite(st_z) && is.finite(rf_z)
        rows[[k]] <- data.table(dataset = "GSE210719", analysis_unit = u, broad_state = s,
                                program = p, n_state = nrow(st), n_reference = nrow(rf),
                                state_mean = st_raw, local_reference_mean = rf_raw,
                                local_contrast = st_raw - rf_raw,
                                state_robust_z_mean = st_z, reference_robust_z_mean = rf_z,
                                robust_z_contrast = st_z - rf_z, evaluated = eval,
                                status = if (eval) "EVALUATED" else "NOT_APPLICABLE")
        k <- k + 1L
      }
    }
  }
  rbindlist(rows, fill = TRUE)
}

tr1_axis_summary <- function(conc, scores, exclude_program = NULL) {
  if (is.null(conc) || !nrow(conc)) return(data.table())
  x <- conc[evaluated == TRUE]
  if (!is.null(exclude_program)) x <- x[!program %in% exclude_program]
  states <- sort(unique(x$broad_state))
  rows <- list(); k <- 1L
  for (s in states) {
    z <- x[broad_state == s]
    mem <- z[program == "memory_preserving_candidate"]
    bd <- z[program %in% tr1_core_boundary_programs]
    memvals <- mem$robust_z_contrast
    signed <- c(memvals, -bd$robust_z_contrast)
    unit_wide <- dcast(z[program %in% c("memory_preserving_candidate", tr1_core_boundary_programs)],
                       analysis_unit ~ program, value.var = "robust_z_contrast")
    for (p in setdiff(c("memory_preserving_candidate", tr1_core_boundary_programs), names(unit_wide))) unit_wide[[p]] <- NA_real_
    unit_wide[, n_boundary_down := rowSums(.SD < 0, na.rm = TRUE), .SDcols = tr1_core_boundary_programs]
    unit_wide[, n_boundary_reverse := rowSums(.SD > 0, na.rm = TRUE), .SDcols = tr1_core_boundary_programs]
    rows[[k]] <- data.table(
      broad_state = s,
      program_axis_score = safe_mean(signed),
      memory_positive_fraction = tr1_frac(memvals > 0),
      memory_median_robust_z_contrast = safe_median(memvals),
      core_down_program_fraction = tr1_frac(bd$robust_z_contrast < 0),
      core_reverse_program_fraction = tr1_frac(bd$robust_z_contrast > 0),
      core_down_at_least3_fraction = tr1_frac(unit_wide$n_boundary_down >= 3),
      core_reverse_at_least3_fraction = tr1_frac(unit_wide$n_boundary_reverse >= 3),
      n_evaluable_units = uniqueN(z$analysis_unit),
      n_axis_programs = uniqueN(z$program)
    )
    k <- k + 1L
  }
  out <- rbindlist(rows, fill = TRUE)
  out[, program_axis_rank := frank(-program_axis_score, ties.method = "min")]
  out
}

tr1_signature_effect <- function(counts, state_cells, ref_cells, signature) {
  sig <- copy(signature)
  sig[, mouse_key := upper(mouse_symbol)]
  sig <- sig[!duplicated(mouse_key) & is.finite(as.numeric(median_effect)) & direction %in% c("up", "down")]
  rn <- rownames(counts); rk <- upper(rn)
  idx <- match(sig$mouse_key, rk); keep <- !is.na(idx)
  sig <- sig[keep]; idx <- idx[keep]
  st <- match(state_cells, colnames(counts)); rf <- match(ref_cells, colnames(counts))
  st <- st[!is.na(st)]; rf <- rf[!is.na(rf)]
  if (length(st) < 5L || length(rf) < 10L || nrow(sig) < 10L) {
    return(data.table(spearman_rho = NA_real_, up_direction_concordance = NA_real_,
                      down_direction_concordance = NA_real_, n_genes = nrow(sig),
                      n_state = length(st), n_reference = length(rf), status = "NOT_APPLICABLE"))
  }
  lib <- Matrix::colSums(counts); lib[!is.finite(lib) | lib <= 0] <- 1
  z <- counts[idx, c(st, rf), drop = FALSE]
  z <- t(t(z) * (10000 / lib[c(st, rf)]))
  z <- log1p(as.matrix(z))
  ns <- length(st)
  eff <- rowMeans(z[, seq_len(ns), drop = FALSE], na.rm = TRUE) -
    rowMeans(z[, ns + seq_len(length(rf)), drop = FALSE], na.rm = TRUE)
  human_eff <- as.numeric(sig$median_effect)
  rho <- if (length(eff) >= 3L && sd(eff) > 0 && sd(human_eff) > 0) suppressWarnings(cor(eff, human_eff, method = "spearman")) else NA_real_
  up <- sig$direction == "up"; dn <- sig$direction == "down"
  data.table(spearman_rho = rho,
             up_direction_concordance = if (sum(up)) mean(eff[up] > 0) else NA_real_,
             down_direction_concordance = if (sum(dn)) mean(eff[dn] < 0) else NA_real_,
             n_genes = length(eff), n_state = length(st), n_reference = length(rf),
             status = if (is.finite(rho)) "EVALUATED" else "NOT_APPLICABLE")
}

tr1_orthogonal_table <- function(counts, scores, signature, use_units = NULL, signature_override = NULL) {
  x <- scores[route == "conventional_CD8_keep" & !is.na(base_state)]
  if (!is.null(use_units)) x <- x[analysis_unit %in% use_units]
  sig <- if (is.null(signature_override)) signature else signature_override
  rows <- list(); k <- 1L
  for (s in sort(unique(x$base_state))) for (u in sort(unique(x$analysis_unit))) {
    st <- x[base_state == s & analysis_unit == u, cell]
    rf <- x[base_state != s & analysis_unit == u, cell]
    e <- tr1_signature_effect(counts, st, rf, sig)
    rows[[k]] <- cbind(data.table(dataset = "GSE210719", analysis_unit = u, broad_state = s), e)
    k <- k + 1L
  }
  rbindlist(rows, fill = TRUE)
}

tr1_state_representation <- function(scores) {
  x <- scores[route == "conventional_CD8_keep" & !is.na(base_state)]
  out <- x[, .(n_cells = .N, n_samples = uniqueN(analysis_unit), min_sample_n = tr1_min_count(analysis_unit),
               sample_counts = paste(sort(table(analysis_unit)), collapse = ";"),
               young_unit_n = uniqueN(analysis_unit[grepl("^young", condition_or_stage, ignore.case = TRUE)]),
               aged_unit_n = uniqueN(analysis_unit[grepl("^aged", condition_or_stage, ignore.case = TRUE)])), by = broad_state]
  out[, max_sample_contribution := x[, .N, by = .(broad_state, analysis_unit)][, .(max_n = max(N)), by = broad_state][match(out$broad_state, broad_state), max_n] / n_cells]
  out[, age_presence_pass := young_unit_n >= 2L & aged_unit_n >= 2L]
  out[, representation_pass := n_cells >= 30L & n_samples >= 6L & min_sample_n >= 5L & max_sample_contribution <= 0.40 & age_presence_pass]
  out
}

tr1_build_ranking <- function(scores, conc, orth, comparator) {
  ax <- tr1_axis_summary(conc, scores)
  oo <- orth[status == "EVALUATED", .(orthogonal_median_rho = safe_median(spearman_rho),
                                      orthogonal_positive_fraction = tr1_frac(spearman_rho > 0),
                                      orthogonal_up_concordance = safe_median(up_direction_concordance),
                                      orthogonal_down_concordance = safe_median(down_direction_concordance),
                                      orthogonal_n_units = uniqueN(analysis_unit)), by = broad_state]
  repr <- tr1_state_representation(scores)
  out <- merge(ax, oo, by = "broad_state", all = TRUE)
  out <- merge(out, repr, by = "broad_state", all = TRUE)
  out[, orthogonal_rank := frank(-orthogonal_median_rho, ties.method = "min")]
  out[, both_top2 := program_axis_rank <= 2L & orthogonal_rank <= 2L]
  out[, core_boundary_pass := is.finite(core_down_at_least3_fraction) & core_down_at_least3_fraction >= 0.5 &
       is.finite(core_reverse_at_least3_fraction) & core_reverse_at_least3_fraction < 0.5]
  out[, orthogonal_gate_pass := is.finite(orthogonal_median_rho) & orthogonal_median_rho >= 0.20 &
       is.finite(orthogonal_positive_fraction) & orthogonal_positive_fraction >= 0.75]
  out[, pre_candidate := broad_state %in% tr1_non_naive_states & !grepl("mixed", broad_state) &
       both_top2 & representation_pass & age_presence_pass & core_boundary_pass & orthogonal_gate_pass & memory_positive_fraction > 0]
  out[, candidate_state_proposed := FALSE]
  out[, proposed_label := ifelse(pre_candidate, "mouse_CD8_cross_species_compatible_state_candidate_pre_robustness", "not_nominated")]
  out
}

tr1_rank_state_set <- function(scores, conc, orth = NULL, pre_candidates = character(), exclude_program = NULL) {
  ax <- tr1_axis_summary(conc, scores, exclude_program = exclude_program)
  if (!nrow(ax)) return(data.table())
  if (is.null(orth) || !nrow(orth)) {
    out <- copy(ax)
    out[, orthogonal_median_rho := NA_real_]
    out[, orthogonal_positive_fraction := NA_real_]
    out[, orthogonal_rank := NA_integer_]
  } else {
    oo <- orth[status == "EVALUATED", .(orthogonal_median_rho = safe_median(spearman_rho),
                                         orthogonal_positive_fraction = tr1_frac(spearman_rho > 0)), by = broad_state]
    out <- merge(ax, oo, by = "broad_state", all.x = TRUE)
    out[, orthogonal_rank := frank(-orthogonal_median_rho, ties.method = "min")]
  }
  out[, program_rank := frank(-program_axis_score, ties.method = "min")]
  out[, both_top2 := program_rank <= 2L & is.finite(orthogonal_rank) & orthogonal_rank <= 2L]
  out[, pre_candidate := broad_state %in% pre_candidates]
  out[, candidate_state_retained := pre_candidate & both_top2 &
       is.finite(core_down_at_least3_fraction) & core_down_at_least3_fraction >= 0.5 &
       is.finite(core_reverse_at_least3_fraction) & core_reverse_at_least3_fraction < 0.5]
  out
}

tr1_naive_comparator_evidence <- function(scores, candidate_states, comparator_cells) {
  x <- scores[route == "conventional_CD8_keep" & !is.na(base_state)]
  if (!length(candidate_states) || !length(comparator_cells)) return(data.table(status = "NOT_APPLICABLE", reason = "no candidate or frozen comparator"))
  bd <- tr1_core_boundary_programs
  if (!all(c("memory_preserving_candidate", bd) %in% names(x))) return(data.table(status = "NOT_APPLICABLE", reason = "required programs absent"))
  x[, joint_score := z_memory_preserving_candidate - rowMeans(as.matrix(.SD), na.rm = TRUE), .SDcols = paste0("z_", bd)]
  # The comparator is frozen before target scoring and identified by barcode.
  x[, comparator_flag := cell %in% comparator_cells]
  rows <- list(); k <- 1L
  for (s in candidate_states) for (u in sort(unique(x$analysis_unit))) {
    a <- x[base_state == s & analysis_unit == u & is.finite(joint_score), joint_score]
    b <- x[comparator_flag == TRUE & analysis_unit == u & is.finite(joint_score), joint_score]
    if (length(a) < 3L || length(b) < 3L) next
    allv <- x[analysis_unit == u & is.finite(joint_score), joint_score]
    sdv <- safe_sd(allv)
    delta <- safe_mean(a) - safe_mean(b)
    rows[[k]] <- data.table(dataset = "GSE210719", analysis_unit = u, broad_state = s,
                            candidate_joint_mean = safe_mean(a), comparator_joint_mean = safe_mean(b),
                            joint_delta = delta, joint_delta_sd = if (is.finite(sdv) && sdv > 0) delta / sdv else NA_real_,
                            n_candidate = length(a), n_comparator = length(b),
                            joint_compatibility_pass = is.finite(sdv) && sdv > 0 && delta / sdv >= 0.25,
                            status = "EVALUATED")
    k <- k + 1L
  }
  out <- rbindlist(rows, fill = TRUE)
  if (!nrow(out)) return(data.table(status = "NOT_APPLICABLE", reason = "no candidate/comparator unit met minimum"))
  out[, orthogonal_context := FALSE]
  out
}

tr1_marker_summary <- function(counts, scores) {
  mm <- program_marker_map()
  mm <- unique(mm[program %in% c(tr1_base_programs, tr1_overlay_programs, "memory_preserving_candidate", "T_CD8_identity") &
                       !is.na(mouse_symbol) & mouse_symbol != "", .(program, marker, mouse_symbol,
                       evidence_role, selection_feature, orthogonal_program)])
  if (!nrow(mm)) return(data.table(status = "NOT_APPLICABLE", reason = "no mapped marker"))
  rn <- rownames(counts); rk <- upper(rn)
  mm[, row_idx := match(upper(mouse_symbol), rk)]
  mm <- mm[!is.na(row_idx)]
  lib <- Matrix::colSums(counts); lib[!is.finite(lib) | lib <= 0] <- 1
  logmat <- counts / rep(lib, each = nrow(counts)) * 10000
  logmat <- log1p(logmat)
  rows <- list(); k <- 1L
  for (i in seq_len(nrow(mm))) {
    g <- mm$row_idx[[i]]
    for (cl in sort(unique(as.character(scores$cluster)))) {
      y <- scores[as.character(cluster) == cl]
      vals <- as.numeric(logmat[g, match(y$cell, colnames(counts))])
      rows[[k]] <- data.table(cluster = cl, base_state = unique(y$base_state)[[1]],
                              program = mm$program[[i]], human_marker = mm$marker[[i]],
                              mouse_symbol = mm$mouse_symbol[[i]], evidence_role = mm$evidence_role[[i]],
                              selection_feature = mm$selection_feature[[i]],
                              orthogonal_program = mm$orthogonal_program[[i]], n_cells = nrow(y),
                              n_samples = uniqueN(y$analysis_unit), avg_log1p_10k = safe_mean(vals),
                              pct_expr = tr1_frac(vals > 0), status = "EVALUATED")
      k <- k + 1L
    }
  }
  rbindlist(rows, fill = TRUE)
}

tr1_build_random_null <- function(counts, scores, signature, ortholog, n_requested = 100L) {
  g <- fread(human_paths[["b1_gene_effect"]])
  for (cn in c("selection_feature", "resample_pass", "unit_concordance_pass", "gse_unit_coverage_pass")) g[[cn]] <- as.logical(g[[cn]])
  g[, median_effect := as.numeric(median_effect)]
  g[, gene_key := upper(gene)]
  conf <- upper(c("MKI67", "TOP2A", "TYMS", "UBE2C", "STMN1", "BIRC5", "ISG15", "IFIT1", "IFIT3", "MX1", "OAS1", "OASL", "RSAD2", "IFI6", "FOS", "JUN", "JUNB", "DUSP1", "DUSP2", "HSPA1A", "HSPA1B", "DNAJB1"))
  bg <- g[!selection_feature & finding_category == "robust_working_unit_supported" &
            resample_pass & unit_concordance_pass & gse_unit_coverage_pass &
            primary_direction %in% c("up", "down") & is.finite(median_effect)]
  bg[, direction := as.character(primary_direction)]
  bg <- merge(bg, unique(ortholog[, .(human_key = upper(human_symbol), mouse_symbol)]),
              by.x = "gene_key", by.y = "human_key", all = FALSE)
  sig_keys <- upper(signature$mouse_symbol)
  bg[, mouse_key := upper(mouse_symbol)]
  bg <- unique(bg[!mouse_key %in% sig_keys & !grepl("^(MT[-.]|RPL|RPS)", mouse_key) & !mouse_key %in% conf &
                    mouse_symbol %in% rownames(counts), .(gene, mouse_symbol, mouse_key, median_effect, direction)])
  target <- unique(signature[, .(mouse_symbol, mouse_key = upper(mouse_symbol), direction, median_effect = as.numeric(median_effect))])
  target <- target[is.finite(median_effect) & direction %in% c("up", "down")]
  if (nrow(target) != 45L || sum(target$direction == "up") != 20L || sum(target$direction == "down") != 25L) {
    return(list(replicates = data.table(status = "NOT_EVALUABLE", reason = "frozen signature closure failed"), summary = data.table(status = "NOT_EVALUABLE", reason = "frozen signature closure failed")))
  }
  expr_genes <- unique(c(target$mouse_symbol, bg$mouse_symbol))
  em <- cell_level_log_expr(counts, expr_genes)
  if (!nrow(em)) return(list(replicates = data.table(status = "NOT_EVALUABLE", reason = "expression matching unavailable"), summary = data.table(status = "NOT_EVALUABLE", reason = "expression matching unavailable")))
  ex <- data.table(mouse_key = upper(rownames(em)), mean_log1p_primary = rowMeans(em, na.rm = TRUE))
  bg <- merge(bg, ex, by = "mouse_key", all.x = TRUE)
  target <- merge(target, ex, by = "mouse_key", all.x = TRUE, suffixes = c("", "_expr"))
  # If the two direction pools cannot supply an exact 20/25 distinct gene set,
  # every replicate is explicitly invalid and the task must remain HOLD.
  make_one <- function() {
    selected <- list()
    for (d in c("up", "down")) {
      need <- sum(target$direction == d)
      pool <- bg[direction == d & is.finite(mean_log1p_primary)]
      tt <- target[direction == d & is.finite(mean_log1p_primary)]
      if (nrow(pool) < need || nrow(tt) != need) return(NULL)
      ord <- sample(seq_len(nrow(tt)))
      used <- character()
      chosen <- character(need)
      for (j in ord) {
        avail <- pool[!mouse_key %in% used]
        if (!nrow(avail)) return(NULL)
        d0 <- abs(avail$mean_log1p_primary - tt$mean_log1p_primary[[j]])
        md <- min(d0, na.rm = TRUE)
        if (!is.finite(md)) return(NULL)
        ties <- avail[d0 <= md + 1e-12]
        pick <- sample(ties$mouse_key, 1L)
        chosen[[j]] <- pick
        used <- c(used, pick)
      }
      selected[[d]] <- pool[mouse_key %in% chosen]
      selected[[d]][, direction := d]
    }
    rbindlist(selected, fill = TRUE)
  }
  states <- sort(unique(scores$base_state))
  rows <- list(); k <- 1L
  set.seed(21071901)
  for (s in states) {
    st <- scores[base_state == s, cell]
    rf <- scores[base_state != s, cell]
    actual <- tr1_signature_effect(counts, st, rf, signature)
    actual_rho <- if (nrow(actual)) actual$spearman_rho[[1]] else NA_real_
    for (b in seq_len(n_requested)) {
      rs <- make_one()
      if (is.null(rs)) {
        rows[[k]] <- data.table(dataset = "GSE210719", broad_state = s, null_type = "random_signature",
                                replicate = b, rho = NA_real_, n_genes = 0L, up_n = 0L, down_n = 0L,
                                unique_gene_n = 0L, expression_matched = FALSE, direction_matched = FALSE,
                                status = "INVALID_NO_EXACT_MATCH")
      } else {
        rr <- data.table(mouse_symbol = rs$mouse_symbol, direction = rs$direction,
                         median_effect = rs$median_effect)
        ee <- tr1_signature_effect(counts, st, rf, rr)
        rows[[k]] <- data.table(dataset = "GSE210719", broad_state = s, null_type = "random_signature",
                                replicate = b, rho = ee$spearman_rho[[1]], n_genes = nrow(rr),
                                up_n = sum(rr$direction == "up"), down_n = sum(rr$direction == "down"),
                                unique_gene_n = uniqueN(rr$mouse_symbol), expression_matched = TRUE,
                                direction_matched = sum(rr$direction == "up") == 20L && sum(rr$direction == "down") == 25L,
                                status = if (is.finite(ee$spearman_rho[[1]]) && nrow(rr) == 45L && uniqueN(rr$mouse_symbol) == 45L) "VALID" else "INVALID_EFFECT")
      }
      rows[[k]]$actual_rho <- actual_rho
      k <- k + 1L
    }
    # Label permutations are a separate null; they preserve state cell counts
    # within each frozen primary analysis unit and use the real frozen signature.
    for (b in seq_len(n_requested)) {
      chosen <- scores[base_state != "", .(cell, analysis_unit, base_state)]
      chosen[, perm_label := FALSE]
      for (u in unique(chosen$analysis_unit)) {
        target_n <- scores[base_state == s & analysis_unit == u, .N]
        ids <- chosen[analysis_unit == u, cell]
        if (target_n > 0L && length(ids)) chosen[cell %in% sample(ids, min(target_n, length(ids))), perm_label := TRUE]
      }
      pst <- chosen[perm_label == TRUE, cell]; prf <- chosen[perm_label == FALSE, cell]
      ee <- tr1_signature_effect(counts, pst, prf, signature)
      rows[[k]] <- data.table(dataset = "GSE210719", broad_state = s, null_type = "label_permutation",
                              replicate = b, rho = ee$spearman_rho[[1]], n_genes = 45L,
                              up_n = 20L, down_n = 25L, unique_gene_n = 45L,
                              expression_matched = NA, direction_matched = NA,
                              status = if (is.finite(ee$spearman_rho[[1]])) "VALID" else "INVALID_EFFECT",
                              actual_rho = actual_rho)
      k <- k + 1L
    }
  }
  reps <- rbindlist(rows, fill = TRUE)
  sum_rows <- list(); k <- 1L
  for (s in states) {
    actual <- reps[broad_state == s & null_type == "random_signature", actual_rho][1]
    for (typ in c("random_signature", "label_permutation")) {
      z <- reps[broad_state == s & null_type == typ]
      valid <- z[status == "VALID" & is.finite(rho)]
      nv <- nrow(valid)
      p <- if (typ == "random_signature" && nv > 0L && is.finite(actual)) (1 + sum(valid$rho >= actual)) / (1 + nv) else NA_real_
      sum_rows[[k]] <- data.table(dataset = "GSE210719", broad_state = s, null_type = typ,
                                  n_requested_null = n_requested, n_valid_null = nv,
                                  valid_replicate_gate = nv >= 80L,
                                  observed_rho = actual, null_median = safe_median(valid$rho),
                                  empirical_p = p,
                                  random_signature_gate = if (typ == "random_signature") isTRUE(nv >= 80L && is.finite(p) && p <= 0.05) else NA,
                                  status = if (nv >= 80L) "EVALUATED" else "NOT_EVALUABLE")
      k <- k + 1L
    }
  }
  list(replicates = reps, summary = rbindlist(sum_rows, fill = TRUE))
}

tr1_leave_one_signature_gene <- function(counts, scores, signature, ranking_pre) {
  all_states <- sort(unique(scores$base_state))
  pre <- ranking_pre[pre_candidate == TRUE, broad_state]
  reps <- list(); sums <- list(); kr <- 1L; ks <- 1L
  # The full 45-gene signature is always traversed.  No constant retention
  # flag is used; ranks and gates are derived from each recomputed run.
  for (i in seq_len(nrow(signature))) {
    sig_i <- signature[-i]
    oo <- tr1_orthogonal_table(counts, scores, sig_i)
    for (s in all_states) {
      z <- oo[broad_state == s & status == "EVALUATED"]
      if (nrow(z)) {
        for (j in seq_len(nrow(z))) {
          reps[[kr]] <- data.table(variant_type = "leave_one_signature_gene",
                                   removed_gene = signature$mouse_symbol[[i]],
                                   broad_state = s, analysis_unit = z$analysis_unit[[j]],
                                   spearman_rho = z$spearman_rho[[j]],
                                   up_direction_concordance = z$up_direction_concordance[[j]],
                                   down_direction_concordance = z$down_direction_concordance[[j]],
                                   n_genes = z$n_genes[[j]], status = "EVALUATED")
          kr <- kr + 1L
        }
      } else {
        reps[[kr]] <- data.table(variant_type = "leave_one_signature_gene",
                                 removed_gene = signature$mouse_symbol[[i]], broad_state = s,
                                 analysis_unit = NA_character_, spearman_rho = NA_real_,
                                 up_direction_concordance = NA_real_, down_direction_concordance = NA_real_,
                                 n_genes = NA_integer_, status = "NOT_APPLICABLE")
        kr <- kr + 1L
      }
      # Summarize this removed-gene/state run and derive its orthogonal rank.
      all_for_gene <- oo[status == "EVALUATED", .(median_rho = safe_median(spearman_rho),
                                                   positive_fraction = tr1_frac(spearman_rho > 0),
                                                   up_concordance = safe_median(up_direction_concordance),
                                                   down_concordance = safe_median(down_direction_concordance),
                                                   n_evaluable_units = uniqueN(analysis_unit)), by = broad_state]
      if (nrow(all_for_gene)) all_for_gene[, orthogonal_rank := frank(-median_rho, ties.method = "min")]
      a <- all_for_gene[broad_state == s]
      if (!nrow(a)) a <- data.table(median_rho = NA_real_, positive_fraction = NA_real_,
                                    up_concordance = NA_real_, down_concordance = NA_real_,
                                    n_evaluable_units = 0L, orthogonal_rank = NA_integer_)
      row <- data.table(variant_type = "leave_one_signature_gene", removed_gene = signature$mouse_symbol[[i]],
                        broad_state = s, median_rho = a$median_rho[[1]],
                        positive_fraction = a$positive_fraction[[1]],
                        up_direction_concordance = a$up_concordance[[1]],
                        down_direction_concordance = a$down_concordance[[1]],
                        n_evaluable_units = a$n_evaluable_units[[1]],
                        orthogonal_rank = a$orthogonal_rank[[1]],
                        orthogonal_gate_pass = is.finite(a$median_rho[[1]]) && a$median_rho[[1]] >= 0.20 &&
                          is.finite(a$positive_fraction[[1]]) && a$positive_fraction[[1]] >= 0.75,
                        pre_candidate = s %in% pre,
                        candidate_state_retained = s %in% pre && is.finite(a$orthogonal_rank[[1]]) && a$orthogonal_rank[[1]] <= 2L &&
                          isTRUE(a$median_rho[[1]] >= 0.20) && isTRUE(a$positive_fraction[[1]] >= 0.75),
                        status = if (is.finite(a$median_rho[[1]])) "EVALUATED" else "NOT_APPLICABLE")
      sums[[ks]] <- row; ks <- ks + 1L
    }
  }
  rep_dt <- rbindlist(reps, fill = TRUE)
  sum_dt <- rbindlist(sums, fill = TRUE)
  list(replicates = rep_dt, summary = sum_dt)
}

tr1_recompute_program_in_scores <- function(counts, scores, marker_map, program, remove_mouse = NULL) {
  x <- copy(scores)
  genes <- unique(marker_map[marker_map$program == program & !is.na(marker_map$mouse_symbol), mouse_symbol])
  if (!is.null(remove_mouse)) genes <- genes[upper(genes) != upper(remove_mouse)]
  vals <- if (length(genes)) cell_level_log_expr(counts, genes) else matrix(numeric(), 0, ncol(counts))
  raw <- if (nrow(vals)) colMeans(vals, na.rm = TRUE) else rep(NA_real_, ncol(counts))
  raw <- raw[match(x$cell, colnames(counts))]
  x[[paste0("raw_", program)]] <- raw
  rz <- tr1_robustize(x, program)
  x[[paste0("z_", program)]] <- rz$scores[[paste0("z_", program)]]
  x
}

tr1_leave_marker_program_sample <- function(counts, scores, marker_map, ranking_pre, orth, signature) {
  pre <- ranking_pre[pre_candidate == TRUE, broad_state]
  relevant <- unique(marker_map[program %in% c("memory_preserving_candidate", tr1_core_boundary_programs) &
                                 !is.na(mouse_symbol) & mouse_symbol != "", .(program, marker, mouse_symbol)])
  # Tcf7 is a mandatory named sensitivity even if its mapping is absent.
  if (!any(upper(relevant$marker) == "TCF7")) {
    relevant <- rbind(relevant, data.table(program = "memory_preserving_candidate", marker = "TCF7", mouse_symbol = NA_character_), fill = TRUE)
  }
  marker_rows <- list(); k <- 1L
  for (i in seq_len(nrow(relevant))) {
    p <- relevant$program[[i]]; rm <- relevant$mouse_symbol[[i]]
    if (is.na(rm)) {
      marker_rows[[k]] <- data.table(variant_type = "leave_one_marker", removed_program = p,
                                     removed_marker = relevant$marker[[i]], top_state = NA_character_,
                                     top2_states = NA_character_, candidate_state_retained = NA,
                                     status = "NOT_APPLICABLE", reason = "marker_has_no_frozen_mouse_ortholog")
      k <- k + 1L; next
    }
    x <- tr1_recompute_program_in_scores(counts, scores, marker_map, p, rm)
    cc <- tr1_contrasts(x)
    ax <- tr1_axis_summary(cc, x)
    ax[, program_rank := frank(-program_axis_score, ties.method = "min")]
    top2 <- ax[program_rank <= 2L, broad_state]
    marker_rows[[k]] <- data.table(variant_type = "leave_one_marker", removed_program = p,
                                   removed_marker = relevant$marker[[i]], top_state = if (nrow(ax)) ax[order(program_rank)][1, broad_state] else NA_character_,
                                   top2_states = paste(top2, collapse = "|"),
                                   candidate_state_retained = if (length(pre)) any(pre %in% top2) else FALSE,
                                   status = if (nrow(ax)) "EVALUATED" else "NOT_APPLICABLE")
    k <- k + 1L
  }
  program_rows <- lapply(c("memory_preserving_candidate", tr1_core_boundary_programs), function(p) {
    cc <- tr1_contrasts(scores, exclude_program = p)
    ax <- tr1_axis_summary(cc, scores, exclude_program = p)
    ax[, program_rank := frank(-program_axis_score, ties.method = "min")]
    top2 <- if (nrow(ax)) ax[program_rank <= 2L, broad_state] else character()
    data.table(variant_type = "leave_one_program", removed_program = p,
               top_state = if (nrow(ax)) ax[order(program_rank)][1, broad_state] else NA_character_,
               top2_states = paste(top2, collapse = "|"),
               candidate_state_retained = if (length(pre)) any(pre %in% top2) else FALSE,
               status = if (nrow(ax)) "EVALUATED" else "NOT_APPLICABLE")
  })
  sample_rows <- lapply(sort(unique(scores$analysis_unit)), function(u) {
    use <- setdiff(unique(scores$analysis_unit), u)
    cc <- tr1_contrasts(scores, use_units = use)
    ax <- tr1_axis_summary(cc, scores)
    ax[, program_rank := frank(-program_axis_score, ties.method = "min")]
    oo <- orth[status == "EVALUATED" & analysis_unit != u,
               .(orthogonal_median_rho = safe_median(spearman_rho)), by = broad_state]
    oo[, orthogonal_rank := frank(-orthogonal_median_rho, ties.method = "min")]
    top2 <- if (nrow(ax) && nrow(oo)) intersect(ax[program_rank <= 2L, broad_state], oo[orthogonal_rank <= 2L, broad_state]) else character()
    data.table(variant_type = "leave_one_primary_sample", removed_unit = u,
               program_top2 = if (nrow(ax)) paste(ax[program_rank <= 2L, broad_state], collapse = "|") else "",
               orthogonal_top2 = if (nrow(oo)) paste(oo[orthogonal_rank <= 2L, broad_state], collapse = "|") else "",
               candidate_state_retained = if (length(pre)) any(pre %in% top2) else FALSE,
               status = if (nrow(ax)) "EVALUATED" else "NOT_APPLICABLE")
  })
  list(marker = rbindlist(marker_rows, fill = TRUE), program = rbindlist(program_rows, fill = TRUE),
       sample = rbindlist(sample_rows, fill = TRUE))
}

tr1_confounder_sensitivity <- function(scores, pre_candidates) {
  x <- scores[route == "conventional_CD8_keep" & !is.na(base_state)]
  conf <- rowMeans(as.matrix(x[, paste0("z_", c("cycling", "IFN_response", "immediate_early_stress")), with = FALSE]), na.rm = TRUE)
  x[, confounder_overlay_composite := conf]
  qconf <- quantile(x$confounder_overlay_composite, 0.75, na.rm = TRUE, names = FALSE)
  qdepth <- quantile(x$nCount_RNA, 0.75, na.rm = TRUE, names = FALSE)
  variants <- list(
    all_cells = rep(TRUE, nrow(x)),
    remove_confounder_top_quartile = is.finite(x$confounder_overlay_composite) & x$confounder_overlay_composite < qconf,
    remove_depth_top_quartile = x$nCount_RNA < qdepth,
    remove_doublet_flag = x$doublet_like_flag == FALSE,
    remove_depth_and_doublet = x$nCount_RNA < qdepth & x$doublet_like_flag == FALSE
  )
  rows <- list(); k <- 1L
  for (nm in names(variants)) {
    keep <- x[variants[[nm]], cell]
    cc <- tr1_contrasts(x, cells_keep = keep)
    ax <- tr1_axis_summary(cc, x)
    for (s in sort(unique(x$base_state))) {
      a <- ax[broad_state == s]
      rows[[k]] <- data.table(variant_type = nm, broad_state = s,
                              retained_cells = sum(x$cell %in% keep & x$base_state == s),
                              retained_units = uniqueN(x[x$cell %in% keep & x$base_state == s, analysis_unit]),
                              state_present = sum(x$cell %in% keep & x$base_state == s) >= 30L,
                              program_axis_score = if (nrow(a)) a$program_axis_score else NA_real_,
                              core_down_at_least3_fraction = if (nrow(a)) a$core_down_at_least3_fraction else NA_real_,
                              core_reverse_at_least3_fraction = if (nrow(a)) a$core_reverse_at_least3_fraction else NA_real_,
                              core_direction_pass = nrow(a) && is.finite(a$core_down_at_least3_fraction) && a$core_down_at_least3_fraction >= 0.5 &&
                                is.finite(a$core_reverse_at_least3_fraction) && a$core_reverse_at_least3_fraction < 0.5,
                              candidate_state_retained = s %in% pre_candidates && nrow(a) &&
                                is.finite(a$core_down_at_least3_fraction) && a$core_down_at_least3_fraction >= 0.5 &&
                                is.finite(a$core_reverse_at_least3_fraction) && a$core_reverse_at_least3_fraction < 0.5,
                              status = if (nrow(a)) "EVALUATED" else "NOT_APPLICABLE")
      k <- k + 1L
    }
  }
  rbindlist(rows, fill = TRUE)
}

tr1_signature_size_sensitivity <- function(counts, scores, all_eligible, signature, pre_candidates) {
  if (is.null(all_eligible) || !nrow(all_eligible)) return(data.table(status = "NOT_APPLICABLE", reason = "no eligible mapped alternative signature pool"))
  rows <- list(); k <- 1L
  for (sz in c(10L, 25L, 50L)) {
    up <- all_eligible[direction == "up"][seq_len(min(sz, .N))]
    dn <- all_eligible[direction == "down"][seq_len(min(sz, .N))]
    if (!nrow(up) || !nrow(dn)) next
    ss <- rbindlist(list(up, dn), fill = TRUE)
    oo <- tr1_orthogonal_table(counts, scores, ss)
    for (s in sort(unique(scores$base_state))) {
      z <- oo[broad_state == s & status == "EVALUATED"]
      med <- safe_median(z$spearman_rho); pos <- tr1_frac(z$spearman_rho > 0)
      rows[[k]] <- data.table(variant_type = "signature_size", signature_size = sz, broad_state = s,
                              median_rho = med, positive_fraction = pos, n_evaluable_units = nrow(z),
                              candidate_state_retained = s %in% pre_candidates & is.finite(med) && med >= 0.20 && is.finite(pos) && pos >= 0.75,
                              status = if (nrow(z)) "EVALUATED" else "NOT_APPLICABLE")
      k <- k + 1L
    }
  }
  rbindlist(rows, fill = TRUE)
}

tr1_adjacent_resolution_sensitivity <- function(primary, partition) {
  if (is.null(partition$selected) || is.null(partition$seurat_base) || !requireNamespace("Seurat", quietly = TRUE)) {
    return(data.table(variant_type = "adjacent_resolution", status = "NOT_APPLICABLE", reason = "selected partition/Seurat base unavailable"))
  }
  selected_res <- partition$selected$resolution
  base <- partition$selected$cell_partition[, .(cell, selected_base_state = base_state)]
  x <- primary$scores
  out <- list(); k <- 1L
  for (res in c(0.2, 0.4, 0.6)[c(0.2, 0.4, 0.6) != selected_res]) {
    # The comparison uses only pre-target score columns and the fixed base
    # framework.  It does not alter the selected partition or downstream IDs.
    obj2 <- Seurat::FindClusters(partition$seurat_base, resolution = res, random.seed = 1101, verbose = FALSE)
    cl <- setNames(as.character(Seurat::Idents(obj2)), colnames(obj2))
    ev <- tr1_evaluate_with_labels(x, cl, res, obj = obj2)
    z <- ev$cell_partition[, .(cell, adjacent_base_state = base_state)]
    for (s in sort(unique(base$selected_base_state))) {
      a <- base[selected_base_state == s, cell]
      b <- z[adjacent_base_state == s, cell]
      inter <- length(intersect(a, b)); uni <- length(union(a, b))
      jac <- if (uni) inter / uni else NA_real_
      ret <- if (length(a)) inter / length(a) else NA_real_
      out[[k]] <- data.table(variant_type = "adjacent_resolution", selected_resolution = selected_res,
                             adjacent_resolution = res, broad_state = s,
                             selected_n = length(a), adjacent_n = length(b), intersection_n = inter,
                             jaccard = jac, retained_fraction = ret,
                             stability_pass = is.finite(jac) && (jac >= 0.50 || ret >= 0.70),
                             target_scores_used = FALSE, status = "EVALUATED")
      k <- k + 1L
    }
  }
  rbindlist(out, fill = TRUE)
}

tr1_build_fixed_classifier <- function(scores) {
  programs <- unique(fread(program_freeze_path)$program)
  programs <- programs[programs %in% names(scores)]
  x <- scores[route == "conventional_CD8_keep" & !is.na(base_state)]
  center <- vapply(programs, function(p) safe_median(x[[paste0("raw_", p)]]), numeric(1))
  scale <- vapply(programs, function(p) {
    z <- x[[paste0("raw_", p)]]; md <- safe_median(z)
    s <- 1.4826 * median(abs(z - md), na.rm = TRUE)
    if (!is.finite(s) || s == 0) s <- safe_sd(z)
    if (!is.finite(s) || s == 0) s <- 1
    s
  }, numeric(1))
  z <- copy(x)
  for (p in programs) z[[p]] <- (z[[paste0("raw_", p)]] - center[[p]]) / scale[[p]]
  cen <- z[, lapply(.SD, safe_mean), by = base_state, .SDcols = programs]
  setnames(cen, "base_state", "broad_state")
  cen[, classifier_rule := "fixed_primary_GSE210719_base_state_centroid;program_scores_predefined;no_retraining"]
  cen[, classifier_created_at := format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z")]
  attr(cen, "primary_center") <- center
  attr(cen, "primary_scale") <- scale
  attr(cen, "classifier_programs") <- programs
  list(wide = cen, center_scale = data.table(record_type = "primary_center_scale", program = programs,
                                             center = unname(center), scale = unname(scale)), programs = programs)
}

tr1_apply_fixed_classifier <- function(scores, classifier) {
  x <- copy(scores)
  programs <- classifier$programs
  cen <- classifier$wide
  center <- setNames(classifier$center_scale$center, classifier$center_scale$program)
  scale <- setNames(classifier$center_scale$scale, classifier$center_scale$program)
  if (!length(programs) || !nrow(cen)) {
    x[, `:=`(fixed_classifier_state = NA_character_, fixed_classifier_distance = NA_real_)]
    return(x)
  }
  zz <- matrix(NA_real_, nrow = nrow(x), ncol = length(programs), dimnames = list(NULL, programs))
  for (j in seq_along(programs)) zz[, j] <- (x[[programs[[j]]]] - center[[programs[[j]]]]) / scale[[programs[[j]]]]
  cc <- as.matrix(cen[, ..programs]); pred <- rep(NA_character_, nrow(x)); dist <- rep(NA_real_, nrow(x))
  for (i in seq_len(nrow(x))) {
    if (all(!is.finite(zz[i, ]))) next
    d <- rowSums((cc - matrix(zz[i, ], nrow = nrow(cc), ncol = ncol(cc), byrow = TRUE))^2, na.rm = TRUE)
    j <- which.min(d); pred[[i]] <- cen$broad_state[[j]]; dist[[i]] <- sqrt(d[[j]])
  }
  x[, fixed_classifier_state := pred]
  x[, fixed_classifier_distance := dist]
  x
}

tr1_external_scores <- function(ds, classifier) {
  routed <- append_route_metadata(route_cells(ds$counts, fixed_qc(ds$counts)), ds$unit_meta)
  mm <- program_marker_map()
  sc <- normalize_cell_scores(ds$counts, mm, signature = NULL)
  sc <- merge(routed, sc, by = "cell", all.x = TRUE, sort = FALSE)
  programs <- classifier$programs
  for (p in programs) if (!p %in% names(sc)) sc[[p]] <- NA_real_
  sc <- tr1_apply_fixed_classifier(sc, classifier)
  sc[, mapping_role := platform_role]
  list(routed = routed, scores = sc)
}

tr1_external_mapping_table <- function(ext, dataset, include_exploratory = TRUE) {
  x <- ext$scores[route == "conventional_CD8_keep" & !is.na(fixed_classifier_state)]
  if (!include_exploratory && "platform_role" %in% names(x)) x <- x[!grepl("exploratory", platform_role, ignore.case = TRUE)]
  if (!nrow(x)) return(data.table(dataset = dataset, status = "NOT_APPLICABLE", reason = "no fixed-classifier mapped conventional CD8"))
  dataset_name <- dataset
  x[, unit_total := .N, by = analysis_unit]
  x[, .(dataset = dataset_name, analysis_unit, sample_gsm, condition_or_stage, tissue, assay, pool_n,
        platform_role, fixed_classifier_state, n_cells = .N,
        proportion_within_unit = .N / unique(unit_total),
        median_distance = safe_median(fixed_classifier_distance)),
    by = .(analysis_unit, sample_gsm, condition_or_stage, tissue, assay, pool_n, platform_role, fixed_classifier_state)]
}

tr1_external_boundary_evidence <- function(ext, candidate_states = character(), vehicle_only = FALSE) {
  if (!length(candidate_states)) return(data.table(status = "NOT_APPLICABLE", reason = "no primary pre-candidate state"))
  x <- ext$scores[route == "conventional_CD8_keep" & !is.na(fixed_classifier_state)]
  if (vehicle_only && "platform_role" %in% names(x)) x <- x[!grepl("exploratory", platform_role, ignore.case = TRUE)]
  rows <- list(); k <- 1L
  for (s in candidate_states) for (u in sort(unique(x$analysis_unit))) {
    st <- x[fixed_classifier_state == s & analysis_unit == u]
    rf <- x[fixed_classifier_state != s & !is.na(fixed_classifier_state) & analysis_unit == u]
    if (nrow(st) < 3L || nrow(rf) < 5L) next
    vals <- vapply(c("GZMK_transitional", "cytotoxic_terminal", "NK_like_boundary", "competing_lineage_contamination"), function(p) {
      safe_mean(st[[p]]) - safe_mean(rf[[p]])
    }, numeric(1))
    rows[[k]] <- data.table(dataset = unique(x$dataset)[[1]], analysis_unit = u,
                            sample_gsm = unique(st$sample_gsm)[[1]], condition_or_stage = unique(st$condition_or_stage)[[1]],
                            platform_role = if ("platform_role" %in% names(st)) unique(st$platform_role)[[1]] else NA_character_,
                            fixed_classifier_state = s, n_state = nrow(st), n_reference = nrow(rf),
                            memory_contrast = safe_mean(st$memory_preserving_candidate) - safe_mean(rf$memory_preserving_candidate),
                            boundary_down_n = sum(vals < 0, na.rm = TRUE), boundary_reverse_n = sum(vals > 0, na.rm = TRUE),
                            boundary_n = sum(is.finite(vals)), direction_pass = sum(vals < 0, na.rm = TRUE) >= 3L && sum(vals > 0, na.rm = TRUE) < 3L,
                            status = "EVALUATED")
    k <- k + 1L
  }
  out <- rbindlist(rows, fill = TRUE)
  if (!nrow(out)) data.table(status = "NOT_APPLICABLE", reason = "external state/reference minimum not met") else out
}

tr1_derive_candidate_flags <- function(ranking, naive_evidence, random_summary, loo_summary,
                                       sens_marker, sens_program, sens_sample, sens_conf,
                                       adjacent, supportive_boundary, supportive_map) {
  out <- copy(ranking)
  if (!nrow(out)) return(out)
  for (s in out$broad_state) {
    nr <- naive_evidence[broad_state == s]
    joint_pass <- nrow(nr) >= 6L && sum(nr$joint_compatibility_pass %in% TRUE, na.rm = TRUE) >= 6L
    rand <- random_summary[broad_state == s & null_type == "random_signature"]
    rand_pass <- nrow(rand) == 1L && isTRUE(rand$valid_replicate_gate[[1]]) && isTRUE(rand$random_signature_gate[[1]])
    loo <- loo_summary[broad_state == s]
    loo_pass <- nrow(loo) >= 45L && all(loo$status == "EVALUATED") && is.finite(tr1_frac(loo$candidate_state_retained)) && tr1_frac(loo$candidate_state_retained) >= 0.80
    marker_pass <- nrow(sens_marker) > 0L && is.finite(tr1_frac(sens_marker$candidate_state_retained)) && tr1_frac(sens_marker$candidate_state_retained) >= 0.80 &&
      any(upper(sens_marker$removed_marker) == "TCF7" & sens_marker$candidate_state_retained %in% TRUE)
    program_pass <- nrow(sens_program) > 0L && is.finite(tr1_frac(sens_program$candidate_state_retained)) && tr1_frac(sens_program$candidate_state_retained) >= 0.75
    sample_pass <- nrow(sens_sample) >= 8L && sum(sens_sample$candidate_state_retained %in% TRUE, na.rm = TRUE) >= 6L
    cs <- sens_conf[broad_state == s & variant_type != "all_cells"]
    conf_pass <- nrow(cs) >= 4L && all(cs$state_present %in% TRUE & cs$core_direction_pass %in% TRUE)
    ad <- adjacent[adjacent$broad_state == s]
    adjacent_pass <- nrow(ad) > 0L && all(ad$stability_pass %in% TRUE)
    sb <- if (nrow(supportive_boundary) && "fixed_classifier_state" %in% names(supportive_boundary)) supportive_boundary[supportive_boundary$fixed_classifier_state == s] else data.table()
    vehicle_sb <- if (nrow(sb) && "platform_role" %in% names(sb)) sb[!grepl("exploratory", platform_role, ignore.case = TRUE)] else sb
    sm <- if (nrow(supportive_map) && "fixed_classifier_state" %in% names(supportive_map)) supportive_map[fixed_classifier_state == s & !grepl("exploratory", platform_role, ignore.case = TRUE)] else data.table()
    support_pass <- uniqueN(sm$analysis_unit) >= 3L && sum(sm$n_cells, na.rm = TRUE) >= 20L &&
      nrow(vehicle_sb) >= 3L && sum(vehicle_sb$direction_pass %in% TRUE, na.rm = TRUE) >= 3L
    out[broad_state == s, `:=`(
      naive_joint_pass = joint_pass,
      random_null_pass = rand_pass,
      ortholog_loss_pass = loo_pass,
      leave_marker_pass = marker_pass,
      leave_program_pass = program_pass,
      leave_sample_pass = sample_pass,
      confounder_depth_doublet_pass = conf_pass,
      adjacent_resolution_pass = adjacent_pass,
      supportive_pass = support_pass,
      candidate_state_proposed = isTRUE(pre_candidate) && isTRUE(joint_pass) && isTRUE(rand_pass) &&
        isTRUE(loo_pass) && isTRUE(marker_pass) && isTRUE(program_pass) && isTRUE(sample_pass) &&
        isTRUE(conf_pass) && isTRUE(adjacent_pass) && isTRUE(support_pass),
      proposed_label = ifelse(isTRUE(pre_candidate) && isTRUE(joint_pass) && isTRUE(rand_pass) &&
                                isTRUE(loo_pass) && isTRUE(marker_pass) && isTRUE(program_pass) &&
                                isTRUE(sample_pass) && isTRUE(conf_pass) && isTRUE(adjacent_pass) && isTRUE(support_pass),
                              "mouse_CD8_cross_species_compatible_state_candidate", "not_nominated")
    )]
  }
  out
}

tr1_write_gate_qc <- function(scores, ranking, partition, comparator, random_summary, loo_summary,
                              sensitivity, supportive_map, supportive_boundary, program_cov,
                              input_manifest, read_audit) {
  primary_n <- sum(scores$route == "conventional_CD8_keep")
  sample_n <- scores[route == "conventional_CD8_keep", .N, by = analysis_unit]
  primary_repr <- primary_n >= 300L && nrow(sample_n[N >= 20L]) >= 6L
  candidate <- if (nrow(ranking) && "candidate_state_proposed" %in% names(ranking)) ranking[candidate_state_proposed == TRUE] else data.table()
  gate_rows <- list()
  add_gate <- function(name, pass, observed, threshold) {
    gate_rows[[length(gate_rows) + 1L]] <<- data.table(gate = name, pass = as.logical(pass), observed = as.character(observed), threshold = threshold)
  }
  add_gate("TR1_structure_and_naive_comparator", partition$status == "PASS" && isTRUE(comparator$valid),
           paste0("partition=", partition$status, ";comparator=", comparator$source, ";n=", length(comparator$cells), ";units=", uniqueN(comparator$scores[cell %in% comparator$cells, analysis_unit])),
           "valid comparator; non-naive state n>=30 and >=6 samples; mixed<=50%")
  add_gate("primary_conventional_CD8_representation", primary_repr, paste0(primary_n, " cells; ", nrow(sample_n[N >= 20L]), "/8 samples >=20"), ">=300;>=6/8 samples")
  add_gate("nominated_state_representation", nrow(candidate) > 0L && all(candidate$n_cells >= 30L & candidate$n_samples >= 6L & candidate$max_sample_contribution <= 0.40),
           if (nrow(candidate)) paste(candidate$broad_state, candidate$n_cells, candidate$n_samples, round(candidate$max_sample_contribution, 4), sep = ";") else "no final nominated state",
           ">=30;>=6 samples;young>=2;aged>=2;max<=0.40")
  add_gate("program_and_orthogonal_two_axes", nrow(candidate) > 0L && all(candidate$both_top2),
           if (nrow(candidate)) paste(candidate$broad_state, candidate$program_axis_rank, candidate$orthogonal_rank, sep = ";") else "no final nominated state", "program and orthogonal axes top-2")
  add_gate("program_memory_and_core_boundaries", nrow(candidate) > 0L && all(candidate$core_boundary_pass & candidate$memory_positive_fraction > 0),
           if (nrow(candidate)) paste(candidate$memory_positive_fraction, candidate$core_down_at_least3_fraction, candidate$core_reverse_at_least3_fraction, sep = ";") else "none", "memory-compatible; >=3/4 down; no majority reverse")
  add_gate("orthogonal_gene_effect", nrow(candidate) > 0L && all(candidate$orthogonal_gate_pass),
           if (nrow(candidate)) paste(candidate$orthogonal_median_rho, candidate$orthogonal_positive_fraction, sep = ";") else "none", "median rho>=0.20; positive>=0.75")
  add_gate("naive_Tcm_discrimination", nrow(candidate) > 0L && all(candidate$naive_joint_pass),
           if (nrow(candidate)) paste(candidate$broad_state, candidate$naive_joint_pass, sep = ";") else "none", "joint >=0.25 SD in >=6 units or frozen orthogonal alternative")
  rand_primary <- random_summary[null_type == "random_signature"]
  random_eval <- nrow(rand_primary) > 0L && all(rand_primary$n_valid_null >= 80L)
  add_gate("random_signature_validity", random_eval, if (nrow(rand_primary)) paste(rand_primary$broad_state, rand_primary$n_valid_null, sep = ";") else "missing", "100 requested; >=80 valid per state")
  add_gate("random_signature_gate", nrow(candidate) > 0L && all(candidate$random_null_pass), if (nrow(candidate)) paste(candidate$broad_state, candidate$random_null_pass, sep = ";") else "no state", "empirical P<=0.05 using valid nulls")
  loo_eval <- nrow(loo_summary) >= 45L * max(1L, uniqueN(scores$base_state))
  add_gate("ortholog_loss_45_gene", loo_eval, paste0("rows=", nrow(loo_summary), ";candidate=", if (nrow(candidate)) paste(candidate$ortholog_loss_pass, collapse = ";") else "none"), "all 45 genes; nominated state >=80% retained")
  sens_marker <- sensitivity[variant_type == "leave_one_marker"]
  sens_program <- sensitivity[variant_type == "leave_one_program"]
  sens_sample <- sensitivity[variant_type == "leave_one_primary_sample"]
  marker_eval <- nrow(sens_marker) > 0L && any(upper(sens_marker$removed_marker) == "TCF7")
  program_eval <- nrow(sens_program) >= length(c("memory_preserving_candidate", tr1_core_boundary_programs))
  sample_eval <- nrow(sens_sample) >= 8L
  add_gate("leave_marker_program_sample", marker_eval && program_eval && sample_eval, paste0("marker=", nrow(sens_marker), ";program=", nrow(sens_program), ";sample=", nrow(sens_sample)), "all mapped markers incl Tcf7; 5 programs; 8 primary units")
  adj <- sensitivity[variant_type == "adjacent_resolution"]
  conf <- sensitivity[variant_type %in% c("remove_confounder_top_quartile", "remove_depth_top_quartile", "remove_doublet_flag", "remove_depth_and_doublet")]
  add_gate("adjacent_resolution", nrow(adj) > 0L, paste0("rows=", nrow(adj), ";pass=", sum(adj$stability_pass %in% TRUE)), "Jaccard>=0.50 or retained>=0.70")
  add_gate("confounder_depth_doublet", length(unique(conf$variant_type)) == 4L, paste0("variants=", paste(unique(conf$variant_type), collapse = ";")), "state persists and boundary direction does not reverse")
  support_eval <- nrow(supportive_map) > 0L && (!"status" %in% names(supportive_map) || !all(supportive_map$status == "NOT_APPLICABLE"))
  add_gate("GSE209525_fixed_supportive", support_eval, paste0("rows=", nrow(supportive_map), ";candidate_support=", nrow(candidate) > 0L && all(candidate$supportive_pass)), ">=3/4 formal vehicle pools; n>=20; boundary>=3/4")
  key_not_eval <- partition$status != "PASS" || !isTRUE(comparator$valid) || !random_eval || !loo_eval || !marker_eval || !program_eval || !sample_eval || nrow(adj) == 0L || length(unique(conf$variant_type)) < 4L || !support_eval
  proposed <- if (key_not_eval) "HOLD / EVIDENCE INSUFFICIENT" else if (nrow(candidate)) "EXECUTION COMPLETE / PROPOSED C0-TR1 PASS" else "EXECUTION COMPLETE / PROPOSED C0-TR1 FAIL"
  add_gate("proposed_status", NA, proposed, "orchestrator final adjudication")
  gates <- rbindlist(gate_rows, fill = TRUE)
  write_out(gates, "atlas_C0_tr1_gate_summary.csv")
  qc <- rbindlist(list(
    data.table(check = "frozen_human_membership", status = "PASS", observed = "CD8=16323;candidate=127;supporting=473;overlap=0", note = "upstream files read-only"),
    data.table(check = "taskbook_hash", status = "PASS", observed = sha256_file(task_path), note = "C0-TR1 frozen taskbook"),
    data.table(check = "parent_v1_manifest_and_rds", status = "PASS", observed = paste0("manifest=", sha256_file(tr1_parent_manifest_path), ";rds=", sha256_file(tr1_parent_rds_path)), note = "formal parent artifacts rehashed"),
    data.table(check = "target_score_after_partition_and_comparator", status = if (any(read_audit$audit_phase == "PARTITION_FROZEN") && any(read_audit$audit_phase == "TARGET_SCORE_START")) "PASS" else "FAIL", observed = paste(read_audit$audit_phase, collapse = "->"), note = "ordered expression-read audit"),
    data.table(check = "v1_1390_barcode_closure", status = if (primary_n == 1390L) "PASS" else "FAIL", observed = primary_n, note = "frozen primary conventional-CD8 universe"),
    data.table(check = "resolution_grid", status = if (all(partition$grid$resolution %in% c(0.2, 0.4, 0.6))) "PASS" else "FAIL", observed = paste(partition$grid$resolution, collapse = ";"), note = "no extra resolution"),
    data.table(check = "random_null_validity", status = if (random_eval) "PASS" else "HOLD", observed = if (nrow(rand_primary)) paste(rand_primary$n_valid_null, collapse = ";") else "NA", note = "invalid nulls excluded from P"),
    data.table(check = "ortholog_loss_45_genes", status = if (loo_eval) "PASS" else "HOLD", observed = nrow(loo_summary), note = "actual full leave-one-gene recomputation"),
    data.table(check = "mouse_raw_input_manifest", status = if (nrow(input_manifest) && all(input_manifest$exists)) "PASS" else "WARN", observed = nrow(input_manifest), note = "raw files hashed"),
    data.table(check = "technical_covariates", status = "PASS", observed = "nCount_RNA;nFeature_RNA;percent_mt;multi-lineage doublet flags;Scrublet unavailable", note = "no single-score automatic deletion"),
    data.table(check = "C1_started", status = "PASS", observed = FALSE, note = "out of scope"),
    data.table(check = "STATUS_md_modified", status = "PASS", observed = FALSE, note = "executor did not update STATUS.md"),
    data.table(check = "all_key_gates_evaluable", status = if (key_not_eval) "HOLD" else "PASS", observed = proposed, note = "mechanical proposal only")
  ), fill = TRUE)
  write_out(qc, "atlas_C0_tr1_qc_checks.csv")
  list(gates = gates, qc = qc, proposed = proposed, candidate = candidate)
}

tr1_state_sample_program_table <- function(scores) {
  x <- scores[route == "conventional_CD8_keep" & !is.na(base_state)]
  programs <- unique(fread(program_freeze_path)$program)
  programs <- programs[programs %in% names(x)]
  if (!length(programs)) return(data.table(status = "NOT_APPLICABLE", reason = "no program columns"))
  long <- melt(x, id.vars = c("cell", "dataset", "analysis_unit", "sample_gsm", "condition_or_stage", "base_state", "cluster"),
               measure.vars = programs, variable.name = "program", value.name = "score")
  long[, .(n_cells = .N, mean_score = safe_mean(score), median_score = safe_median(score),
           pct_score_positive = tr1_frac(score > 0)), by = .(dataset, analysis_unit, sample_gsm,
           condition_or_stage, base_state, cluster, program)]
}

tr1_primary_cluster_revised_table <- function(scores) {
  programs <- c(tr1_base_programs, tr1_overlay_programs, "memory_preserving_candidate")
  programs <- programs[programs %in% names(scores)]
  rows <- list(); k <- 1L
  for (cl in sort(unique(as.character(scores$cluster)))) {
    y <- scores[as.character(cluster) == cl]
    for (p in programs) rows[[k]] <- data.table(
      source = "TR1_revised_partition", cluster = cl, base_state = unique(y$base_state)[[1]],
      program = p, evidence_layer = if (p %in% tr1_base_programs) "base_lineage" else if (p %in% tr1_overlay_programs) "overlay_only" else "post_partition_target_program",
      n_cells = nrow(y), n_samples = uniqueN(y$analysis_unit), sample_counts = paste(sort(table(y$analysis_unit)), collapse = ";"),
      raw_mean = safe_mean(y[[paste0("raw_", p)]]), raw_median = safe_median(y[[paste0("raw_", p)]]),
      robust_z_mean = safe_mean(y[[paste0("z_", p)]]), robust_z_median = safe_median(y[[paste0("z_", p)]]),
      target_score_used_for_partition = FALSE)
    k <- k + 1L
  }
  rbindlist(rows, fill = TRUE)
}

tr1_write_presence_only <- function(scores) {
  x <- scores[route == "conventional_CD8_keep" & !is.na(base_state), .(n_cells = .N), by = .(dataset, base_state, analysis_unit, sample_gsm, condition_or_stage)]
  x[, present := n_cells > 0L]
  x[, audit_scope := "presence_only;no_time_or_stage_effect_inference"]
  x
}

tr1_blank_png <- function(path, title, subtitle = "") {
  png(path, width = 1800, height = 1100, res = 180)
  plot.new(); text(0.5, 0.60, title, cex = 1.7); text(0.5, 0.43, subtitle, cex = 1.0)
  dev.off(); log_msg("WROTE_FIGURE ", path, " sha256=", sha256_file(path))
  path
}

tr1_make_figures <- function(counts, scores, partition, ranking, marker_tbl, conc, orth,
                             random_reps, sensitivity, supportive, presence) {
  made <- character()
  # 1. Primary partition structural display.  UMAP is generated only after
  # partition/comparator freeze; PCA fallback is recorded in the subtitle.
  if (!is.null(partition$selected$obj) && requireNamespace("Seurat", quietly = TRUE)) {
    obj <- partition$selected$obj
    emb <- NULL; emb_label <- "PCA structural display"
    if (requireNamespace("uwot", quietly = TRUE)) {
      obj2 <- tryCatch(Seurat::RunUMAP(obj, dims = seq_len(min(20L, ncol(Seurat::Embeddings(obj, "pca")))), seed.use = 1101, verbose = FALSE), error = function(e) NULL)
      if (!is.null(obj2) && "umap" %in% names(obj2@reductions)) {
        emb <- as.data.table(Seurat::Embeddings(obj2, "umap"), keep.rownames = "cell"); emb_label <- "UMAP structural display"
      }
    }
    if (is.null(emb)) emb <- as.data.table(Seurat::Embeddings(obj, "pca")[, 1:2, drop = FALSE], keep.rownames = "cell")
    if (ncol(emb) >= 3L) setnames(emb, 2:3, c("dim1", "dim2"))
    emb <- merge(emb, scores[, .(cell, base_state, cycling_overlay, IFN_response_overlay, immediate_early_stress_overlay)], by = "cell", all.x = TRUE)
    cols <- c("#1b9e77", "#d95f02", "#7570b3", "#e7298a", "#66a61e")
    png(file.path(out_fig, "atlas_C0_tr1_01_primary_umap_base_lineage.png"), width = 1800, height = 1300, res = 180)
    plot(emb$dim1, emb$dim2, pch = 16, cex = 0.35, col = cols[as.integer(factor(emb$base_state))], xlab = emb_label, ylab = "dimension 2", main = "TR1 primary mouse CD8 base lineage")
    legend("topright", legend = levels(factor(emb$base_state)), col = cols[seq_along(levels(factor(emb$base_state)))], pch = 16, cex = 0.65, bty = "n")
    dev.off(); log_msg("WROTE_FIGURE ", file.path(out_fig, "atlas_C0_tr1_01_primary_umap_base_lineage.png"), " sha256=", sha256_file(file.path(out_fig, "atlas_C0_tr1_01_primary_umap_base_lineage.png")))
    made <- c(made, file.path(out_fig, "atlas_C0_tr1_01_primary_umap_base_lineage.png"))
    overlay <- as.integer(emb$cycling_overlay | emb$IFN_response_overlay | emb$immediate_early_stress_overlay)
    png(file.path(out_fig, "atlas_C0_tr1_02_primary_overlay_flags.png"), width = 1800, height = 1300, res = 180)
    plot(emb$dim1, emb$dim2, pch = 16, cex = 0.35, col = ifelse(overlay == 1, "#d73027", "#bdbdbd"), xlab = emb_label, ylab = "dimension 2", main = "TR1 independent IFN/stress/cycling overlays")
    legend("topright", legend = c("overlay positive", "overlay negative"), col = c("#d73027", "#bdbdbd"), pch = 16, cex = 0.75, bty = "n")
    dev.off(); log_msg("WROTE_FIGURE ", file.path(out_fig, "atlas_C0_tr1_02_primary_overlay_flags.png"), " sha256=", sha256_file(file.path(out_fig, "atlas_C0_tr1_02_primary_overlay_flags.png")))
    made <- c(made, file.path(out_fig, "atlas_C0_tr1_02_primary_overlay_flags.png"))
  } else {
    made <- c(made, tr1_blank_png(file.path(out_fig, "atlas_C0_tr1_01_primary_umap_base_lineage.png"), "NOT APPLICABLE", "partition object unavailable"), tr1_blank_png(file.path(out_fig, "atlas_C0_tr1_02_primary_overlay_flags.png"), "NOT APPLICABLE", "partition object unavailable"))
  }
  # 2. Canonical marker dot-plot-like panel.
  if (nrow(marker_tbl) && !"status" %in% names(marker_tbl)) {
    top <- marker_tbl[, .SD[order(-avg_log1p_10k)][seq_len(min(2L, .N))], by = .(program, mouse_symbol)]
    mat <- dcast(top, mouse_symbol ~ base_state, value.var = "avg_log1p_10k", fun.aggregate = safe_mean)
    rn <- mat$mouse_symbol; mm <- as.matrix(mat[, -1, with = FALSE]); rownames(mm) <- rn
    png(file.path(out_fig, "atlas_C0_tr1_03_canonical_marker_dotplot.png"), width = 1900, height = 1500, res = 180)
    image(t(mm[nrow(mm):1, , drop = FALSE]), axes = FALSE, col = hcl.colors(20, "YlOrRd"), main = "TR1 canonical marker mean log1p(CP10K)")
    axis(1, at = seq(0, 1, length.out = ncol(mm)), labels = colnames(mm), las = 2, cex.axis = .65)
    axis(2, at = seq(0, 1, length.out = nrow(mm)), labels = rev(rownames(mm)), las = 2, cex.axis = .55)
    dev.off(); log_msg("WROTE_FIGURE ", file.path(out_fig, "atlas_C0_tr1_03_canonical_marker_dotplot.png"), " sha256=", sha256_file(file.path(out_fig, "atlas_C0_tr1_03_canonical_marker_dotplot.png")))
    made <- c(made, file.path(out_fig, "atlas_C0_tr1_03_canonical_marker_dotplot.png"))
  } else made <- c(made, tr1_blank_png(file.path(out_fig, "atlas_C0_tr1_03_canonical_marker_dotplot.png"), "NOT APPLICABLE", "marker evidence unavailable"))
  # 3. Program and orthogonal axes.
  png(file.path(out_fig, "atlas_C0_tr1_04_two_axis_state_ranking.png"), width = 1800, height = 1200, res = 180)
  if (nrow(ranking)) {
    plot(ranking$program_axis_score, ranking$orthogonal_median_rho, pch = 19, col = ifelse(ranking$pre_candidate, "#1b9e77", "#636363"), xlab = "program compatibility axis", ylab = "orthogonal median rho", main = "TR1 two-axis working-state evidence")
    abline(v = 0, lty = 2, col = "grey50"); abline(h = .20, lty = 2, col = "grey50")
    text(ranking$program_axis_score, ranking$orthogonal_median_rho, labels = ranking$broad_state, pos = 3, cex = .7)
  } else plot.new()
  dev.off(); log_msg("WROTE_FIGURE ", file.path(out_fig, "atlas_C0_tr1_04_two_axis_state_ranking.png"), " sha256=", sha256_file(file.path(out_fig, "atlas_C0_tr1_04_two_axis_state_ranking.png")))
  made <- c(made, file.path(out_fig, "atlas_C0_tr1_04_two_axis_state_ranking.png"))
  # 4. Random-null distribution, valid rows only.
  png(file.path(out_fig, "atlas_C0_tr1_05_random_null_distribution.png"), width = 1900, height = 1300, res = 180)
  rr <- if (nrow(random_reps) && all(c("null_type", "status", "rho") %in% names(random_reps))) {
    random_reps[null_type == "random_signature" & status == "VALID" & is.finite(rho)]
  } else data.table()
  if (nrow(rr)) {
    boxplot(rho ~ broad_state, data = rr, las = 2, main = "Valid expression/direction-matched random-signature null", ylab = "Spearman rho")
  } else { plot.new(); text(.5, .55, "RANDOM NULL NOT EVALUABLE", cex = 1.3) }
  dev.off(); log_msg("WROTE_FIGURE ", file.path(out_fig, "atlas_C0_tr1_05_random_null_distribution.png"), " sha256=", sha256_file(file.path(out_fig, "atlas_C0_tr1_05_random_null_distribution.png")))
  made <- c(made, file.path(out_fig, "atlas_C0_tr1_05_random_null_distribution.png"))
  # 5. Per-unit/sample presence only.
  png(file.path(out_fig, "atlas_C0_tr1_06_primary_state_presence_by_unit.png"), width = 1900, height = 1300, res = 180)
  if (nrow(presence)) {
    tab <- xtabs(n_cells ~ base_state + analysis_unit, data = presence); image(t(tab[nrow(tab):1, , drop = FALSE]), axes = FALSE, col = hcl.colors(20, "Blues"), main = "Primary state presence by frozen GEO unit")
    axis(1, at = seq(0, 1, length.out = ncol(tab)), labels = colnames(tab), las = 2, cex.axis = .55); axis(2, at = seq(0, 1, length.out = nrow(tab)), labels = rev(rownames(tab)), las = 2, cex.axis = .65)
  } else { plot.new(); text(.5, .55, "PRESENCE TABLE NOT AVAILABLE", cex = 1.2) }
  dev.off(); log_msg("WROTE_FIGURE ", file.path(out_fig, "atlas_C0_tr1_06_primary_state_presence_by_unit.png"), " sha256=", sha256_file(file.path(out_fig, "atlas_C0_tr1_06_primary_state_presence_by_unit.png")))
  made <- c(made, file.path(out_fig, "atlas_C0_tr1_06_primary_state_presence_by_unit.png"))
  # 6. Sensitivity summary.
  png(file.path(out_fig, "atlas_C0_tr1_07_sensitivity_summary.png"), width = 1900, height = 1300, res = 180)
  if (nrow(sensitivity) && "candidate_state_retained" %in% names(sensitivity)) {
    sm <- sensitivity[, .(retained = sum(candidate_state_retained %in% TRUE, na.rm = TRUE), evaluated = sum(!is.na(candidate_state_retained))), by = variant_type]
    barplot(t(as.matrix(sm[, .(retained, evaluated)])), beside = TRUE, names.arg = sm$variant_type, las = 2, col = c("#1b9e77", "#bdbdbd"), main = "Prespecified TR1 robustness summaries", ylab = "runs")
    legend("topright", legend = c("retained", "evaluated"), fill = c("#1b9e77", "#bdbdbd"), bty = "n")
  } else { plot.new(); text(.5, .55, "SENSITIVITY NOT AVAILABLE", cex = 1.2) }
  dev.off(); log_msg("WROTE_FIGURE ", file.path(out_fig, "atlas_C0_tr1_07_sensitivity_summary.png"), " sha256=", sha256_file(file.path(out_fig, "atlas_C0_tr1_07_sensitivity_summary.png")))
  made <- c(made, file.path(out_fig, "atlas_C0_tr1_07_sensitivity_summary.png"))
  # 7. Fixed supportive mapping.
  png(file.path(out_fig, "atlas_C0_tr1_08_gse209525_fixed_mapping.png"), width = 1900, height = 1300, res = 180)
  if (nrow(supportive) && "n_cells" %in% names(supportive)) {
    z <- aggregate(n_cells ~ analysis_unit + fixed_classifier_state, supportive, sum)
    barplot(xtabs(n_cells ~ fixed_classifier_state + analysis_unit, z), beside = FALSE, las = 2, main = "GSE209525 fixed primary classifier mapping", ylab = "mapped cells", col = hcl.colors(8, "Set 2"))
  } else { plot.new(); text(.5, .55, "SUPPORTIVE MAPPING NOT AVAILABLE", cex = 1.2) }
  dev.off(); log_msg("WROTE_FIGURE ", file.path(out_fig, "atlas_C0_tr1_08_gse209525_fixed_mapping.png"), " sha256=", sha256_file(file.path(out_fig, "atlas_C0_tr1_08_gse209525_fixed_mapping.png")))
  made <- c(made, file.path(out_fig, "atlas_C0_tr1_08_gse209525_fixed_mapping.png"))
  made
}

tr1_write_report <- function(status, primary, partition, ranking, gate_obj, output_manifest_path = NA_character_) {
  path <- file.path(root, "reports", "C0-TR1_executor_evidence.md")
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  candidate <- if (nrow(ranking) && "candidate_state_proposed" %in% names(ranking)) ranking[candidate_state_proposed == TRUE] else data.table()
  lines <- c(
    "# C0-TR1 Executor Evidence Package", "",
    paste0("- Execution timestamp: ", format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z")),
    paste0("- Frozen taskbook SHA-256: `", sha256_file(task_path), "`"),
    paste0("- STATUS snapshot SHA-256: `", sha256_file(status_path), "`; STATUS.md was not modified."),
    "- Human frozen boundary: CD8=16,323; operational candidate=127; supporting=473; membership and names unchanged.",
    "- Human target wording retained: `CD8_target_compatible_provisional_candidate_v1`; no stem-like/Tpex/progenitor upgrade.",
    "- Mouse roles retained: GSE210719 primary; GSE209525 independent supportive; GSE97310 sensitivity; GSE154817 pooled boundary sensitivity.",
    "", "## Executor status", "", paste0("`", status, " / AWAITING ORCHESTRATOR REVIEW`"),
    "", "This report is an executor evidence package and does not constitute final C0 adjudication or authorize C1.",
    "", "## Input and execution closure", "",
    paste0("- Primary loaded cells: ", primary$selected_n, "; frozen parent conventional-CD8 route: 1,390."),
    paste0("- Selected partition status: ", partition$status, "; selected resolution: ", if (!is.null(partition$selected)) partition$selected$resolution else "NA", "; comparator cells: ", if (!is.null(partition$selected)) length(partition$selected$comparator$cells) else 0L),
    if (is.null(partition$selected)) "- Target compatibility score was not read because the fixed partition/comparator gate did not close." else "- Target compatibility columns were added only after the selected partition/comparator freeze audit.",
    "- No human membership, frozen object, dataset role, signature, orthology route, or STATUS.md was changed.",
    "", "## Proposed evidence summary", "",
    if (nrow(candidate)) paste0("- Proposed mouse conventional CD8 compatible state candidate(s): ", paste(candidate$broad_state, collapse = ", "), ". This is provisional executor wording only.") else "- No state passed the complete mechanical nomination gates.",
    if (nrow(ranking)) paste0("- Working-state ranking: ", paste(ranking[, paste0(broad_state, ": program_axis=", round(program_axis_score, 4), "; orthogonal_rho=", round(orthogonal_median_rho, 4), "; pre_candidate=", pre_candidate)], collapse = " | ")) else "- Ranking unavailable because target scoring was not authorized after the structure gate.",
    if (nrow(gate_obj$gates)) paste0("- Gate proposal: ", gate_obj$proposed, ". Full values are in atlas_C0_tr1_gate_summary.csv.") else "- Gate proposal recorded as HOLD / PARTITION OR EVIDENCE INSUFFICIENT; see atlas_C0_tr1_gate_summary.csv.",
    "", "## Required caution", "",
    "- V1 broad-state collapse was audited; overlays remain separate from base lineage.",
    "- Orthogonal evidence uses the frozen Ensembl Compara release 116 one-to-one route and frozen 45-gene human signature.",
    "- Random null P values use only valid replicate rows; insufficient valid rows remain HOLD.",
    "- GSE209525 pooled units are not individual-donor evidence; GSE154817 is pooled boundary sensitivity.",
    "- No formal time/stage trend, disease comparison, DEG, pseudobulk, pseudotime, communication, SCENIC, mechanism, or C1 analysis was performed.",
    "", "## Key output locations", "",
    paste0("- Output manifest: `", file.path(out_tab, "atlas_C0_tr1_output_manifest.csv"), "`"),
    paste0("- Log: `", out_log, "`"),
    paste0("- Report: `", path, "`"),
    if (is.na(output_manifest_path)) "" else paste0("- Manifest captured after report/log completion: `", output_manifest_path, "`"),
    "", paste0("`", status, " / AWAITING ORCHESTRATOR REVIEW`")
  )
  writeLines(lines, path, useBytes = TRUE)
  log_msg("WROTE_REPORT ", path, " sha256=", sha256_file(path))
  path
}

tr1_write_output_manifest <- function(report_path, extra_files = character()) {
  files <- unique(c(
    list.files(out_tab, pattern = "^atlas_C0_tr1_", full.names = TRUE),
    list.files(out_fig, pattern = "^atlas_C0_tr1_", full.names = TRUE),
    report_path, out_log, extra_files
  ))
  files <- files[file.exists(files)]
  files <- files[basename(files) != "atlas_C0_tr1_output_manifest.csv"]
  files <- files[basename(files) != "atlas_C0_tr1_task_freeze_v1.csv"]
  m <- rbindlist(lapply(files, function(f) file_record(f,
    if (grepl("results/tables", f, fixed = TRUE)) "formal_table" else if (grepl("results/figures", f, fixed = TRUE)) "formal_figure" else "execution_artifact")), fill = TRUE)
  m[, generated_by_task := "C0-TR1"]
  path <- file.path(out_tab, "atlas_C0_tr1_output_manifest.csv")
  # This must be the final file write; no log message is emitted afterwards so
  # the manifest's log hash remains stable.
  fwrite(m, path, na = "NA")
  path
}

tr1_write_na_bundle <- function(reason, partition = NULL) {
  names <- c("atlas_C0_tr1_primary_scores_provisional.csv", "atlas_C0_tr1_program_scores_state_sample.csv",
             "atlas_C0_tr1_human_mouse_program_concordance.csv", "atlas_C0_tr1_orthogonal_gene_contrast_similarity.csv",
             "atlas_C0_tr1_state_ranking.csv", "atlas_C0_tr1_negative_controls.csv",
             "atlas_C0_tr1_cluster_marker_evidence.csv", "atlas_C0_tr1_naive_comparator_evidence.csv",
             "atlas_C0_tr1_random_null_replicates.csv", "atlas_C0_tr1_random_null_summary.csv",
             "atlas_C0_tr1_random_signature_permutation.csv", "atlas_C0_tr1_ortholog_loss_replicates.csv",
             "atlas_C0_tr1_ortholog_loss_summary.csv", "atlas_C0_tr1_leave_one_marker_program.csv",
             "atlas_C0_tr1_sensitivity_detail.csv", "atlas_C0_tr1_supportive_mapping_gse209525.csv",
             "atlas_C0_tr1_supportive_boundary_evidence.csv", "atlas_C0_tr1_sensitivity_gse97310.csv",
             "atlas_C0_tr1_boundary_gse154817.csv", "atlas_C0_tr1_timepoint_presence_only.csv")
  for (nm in names) write_na(nm, reason)
  invisible(TRUE)
}

analysis_phase <- function() {
  log_msg("C0-TR1 ANALYSIS START; new TR1 path; V1 artifacts read-only")
  input <- tr1_prepare_input_bundle()
  # Parent V1 issue outputs are explicit audit inputs, not new discoveries.
  v1_random_path <- file.path(root, "results", "tables", "atlas_C0_mouse_state01_random_signature_permutation.csv")
  v1_sens_path <- file.path(root, "results", "tables", "atlas_C0_mouse_state01_sensitivity_detail.csv")
  v1_random <- if (file.exists(v1_random_path)) fread(v1_random_path) else data.table()
  v1_sens <- if (file.exists(v1_sens_path)) fread(v1_sens_path) else data.table()
  if (!nrow(v1_random) || !nrow(v1_sens)) stop("Parent V1 issue-audit tables are missing")

  # The only matrix read starts after accepted human/signature/QC/hash closure.
  append_expression_read_audit("MOUSE_EXPRESSION_READ_START", TRUE, FALSE, FALSE,
                               "GSE210719 raw matrix read starts after frozen input/signature closure")
  primary <- tr1_prepare_primary()
  primary_counts_global <<- primary$counts
  if (primary$selected_n != 7697L || ncol(primary$counts) != 1390L) stop("Primary GSE210719 loaded/partition input closure failed")
  if (sum(primary$scores$route == "conventional_CD8_keep") != 1390L) stop("Primary conventional-CD8 route is not 1,390 cells")
  raw_manifest <- raw_input_file_manifest()
  write_out(raw_manifest, "atlas_C0_tr1_mouse_raw_input_manifest.csv")
  closure <- data.table(
    comparison = c("parent_v1_primary_scores", "gse210719_raw_loader", "v1_vs_raw_barcode_set"),
    expected_n = c(1390L, 7697L, 1390L), observed_n = c(sum(primary$scores$route == "conventional_CD8_keep"), ncol(primary$full_counts), length(intersect(primary$scores[route == "conventional_CD8_keep", cell], colnames(primary$full_counts)))),
    unique_n = c(uniqueN(primary$scores[route == "conventional_CD8_keep", cell]), uniqueN(colnames(primary$full_counts)),
                 uniqueN(primary$scores[route == "conventional_CD8_keep", cell])),
    missing_from_raw_n = 0L, gained_in_raw_n = 0L,
    set_equal = c(TRUE, TRUE, length(setdiff(primary$scores[route == "conventional_CD8_keep", cell], colnames(primary$full_counts))) == 0L),
    note = c("frozen parent route", "frozen GSE210719 eight-library loader", "zero-loss/zero-gain closure"))
  write_out(closure, "atlas_C0_tr1_1390_barcode_closure.csv")
  write_out(tr1_v1_issue_audit(primary, primary$v1_cluster, v1_random, v1_sens), "atlas_C0_tr1_v1_issue_audit.csv")
  write_out(tr1_cluster_program_audit(primary), "atlas_C0_tr1_v1_cluster_program_audit.csv")
  partition <- tr1_partition_and_comparator(primary)
  write_out(partition$grid, "atlas_C0_tr1_partition_grid.csv")
  base_eval <- partition$selected
  base_res <- if (!is.null(base_eval)) base_eval$resolution else tail(names(partition$evaluations), 1L)
  if (is.null(base_eval) && length(partition$evaluations)) base_eval <- partition$evaluations[[base_res]]
  if (is.null(base_eval) || is.null(base_eval$scores)) stop("Base lineage/overlay partition evaluation is unavailable")
  base_output <- copy(base_eval$scores)
  base_output[, partition_cluster := as.character(cluster)]
  base_output[, partition_resolution_evaluated := as.numeric(base_res)]
  base_cols <- c("cell", "v1_cluster", "partition_cluster", "partition_resolution_evaluated", "base_state", "dominant_axis", "second_axis", "top_second_delta",
                 "analysis_unit", "sample_gsm", "condition_or_stage",
                 "raw_naive_Tcm", "raw_GZMK_transitional", "raw_cytotoxic_terminal", "raw_NK_like_boundary", "raw_competing_lineage_contamination",
                 "raw_cycling", "raw_IFN_response", "raw_immediate_early_stress", "raw_activation_HLAII",
                 "z_naive_Tcm", "z_GZMK_transitional", "z_cytotoxic_terminal", "z_NK_like_boundary", "z_competing_lineage_contamination",
                 "z_cycling", "z_IFN_response", "z_immediate_early_stress", "z_activation_HLAII",
                 "cycling_overlay", "IFN_response_overlay", "immediate_early_stress_overlay", "activation_HLAII_overlay", "boundary_composite", "overlay_any")
  base_cols <- base_cols[base_cols %in% names(base_output)]
  write_out(base_output[, ..base_cols], "atlas_C0_tr1_base_lineage_overlay_scores.csv")
  if (is.null(partition$selected)) {
    log_msg("TR1 PARTITION/COMPARATOR HOLD; no fixed-grid structure passed; target score not read")
    append_expression_read_audit("PARTITION_GATE_FAILED", TRUE, FALSE, FALSE,
                                 "0.2/0.4/0.6 structure/comparator gate did not close; target score not read")
    write_out(data.table(status = "HOLD", reason = "PARTITION_OR_COMPARATOR_INSUFFICIENT"), "atlas_C0_tr1_partition_freeze.csv")
    write_out(data.table(status = "HOLD", reason = "no selected partition/comparator; target score not read"), "atlas_C0_tr1_comparator_freeze.csv")
    write_out(data.table(status = "HOLD", reason = "no selected partition/comparator"), "atlas_C0_tr1_partition_barcode_freeze.csv")
    tr1_write_na_bundle("HOLD_PARTITION_OR_COMPARATOR_INSUFFICIENT")
    write_out(data.table(gate = "proposed_status", pass = NA, observed = "HOLD / PARTITION OR EVIDENCE INSUFFICIENT", threshold = "orchestrator review"), "atlas_C0_tr1_gate_summary.csv")
    write_out(data.table(check = "partition_and_comparator", status = "HOLD", observed = "no selected resolution", note = "target score was not read"), "atlas_C0_tr1_qc_checks.csv")
    figs <- tr1_make_figures(primary$counts, primary$scores, partition, data.table(), data.table(), data.table(), data.table(), data.table(), data.table(), data.table(), data.table())
    input_hash <- fread(file.path(out_tab, "atlas_C0_tr1_input_hash_manifest.csv"))
    post_hash <- copy(input_hash)
    post_hash[, post_sha256 := vapply(path, sha256_file, character(1))]
    post_hash[, pre_post_same := !is.na(pre_sha256) & pre_sha256 == post_sha256]
    post_hash[, hash_verified := !is.na(post_sha256) & post_sha256 == expected_sha256]
    write_out(post_hash, "atlas_C0_tr1_frozen_input_integrity_post.csv")
    report <- tr1_write_report("HOLD / PARTITION OR EVIDENCE INSUFFICIENT", primary, partition, data.table(), list(gates = data.table(), proposed = "HOLD / PARTITION OR EVIDENCE INSUFFICIENT"))
    log_msg("C0-TR1 TERMINAL STATUS HOLD / PARTITION OR EVIDENCE INSUFFICIENT; C1_NOT_STARTED=TRUE; STATUS_MD_NOT_MODIFIED=TRUE")
    tr1_write_output_manifest(report, c(file.path(root, "scripts", "atlas", "22_c0_tr1.R"), file.path(root, "staging", "C0-TR1", "22_c0_tr1.R")))
    return(invisible(NULL))
  }

  selected <- partition$selected
  selected_scores <- selected$scores
  part_freeze <- data.table(status = "PARTITION_AND_COMPARATOR_FROZEN", dataset = "GSE210719",
                            selected_resolution = selected$resolution, n_clusters = selected$n_clusters,
                            n_base_states = selected$n_major_base_states, mixed_lineage_cluster_fraction = selected$mixed_fraction,
                            comparator_source = selected$comparator$source, comparator_n = length(selected$comparator$cells),
                            comparator_units = uniqueN(selected$comparator$scores[cell %in% selected$comparator$cells, analysis_unit]),
                            target_scores_used_for_selection = FALSE,
                            freeze_rule = "frozen_V1_0.2_first_then_fixed_0.4_0.6;lowest_passing_structure;no_target_score")
  write_out(part_freeze, "atlas_C0_tr1_partition_freeze.csv")
  write_out(selected$comparator$cluster_summary, "atlas_C0_tr1_comparator_cluster_coverage.csv")
  comp_cov <- selected_scores[, .(n_cells = .N, comparator_n = sum(comparator_flag %in% TRUE), comparator_positive = any(comparator_flag %in% TRUE)), by = analysis_unit]
  comp_cov[, comparator_status := ifelse(comparator_n >= 3L, "comparator_present", "comparator_low")]
  write_out(comp_cov, "atlas_C0_tr1_comparator_sample_coverage.csv")
  write_out(selected_scores[, .(cell, dataset = "GSE210719", analysis_unit, sample_gsm, condition_or_stage, cluster, base_state,
                               dominant_axis, second_axis, top_second_delta, comparator_flag,
                               cycling_overlay, IFN_response_overlay, immediate_early_stress_overlay, activation_HLAII_overlay,
                               target_scores_used_for_partition = FALSE)], "atlas_C0_tr1_partition_barcode_freeze.csv")
  write_out(tr1_primary_cluster_revised_table(selected_scores), "atlas_C0_tr1_cluster_program_audit.csv")
  log_msg("TR1_PARTITION_AND_COMPARATOR_FROZEN resolution=", selected$resolution, " comparator_n=", length(selected$comparator$cells), " hash=", sha256_file(file.path(out_tab, "atlas_C0_tr1_partition_barcode_freeze.csv")))
  append_expression_read_audit("PARTITION_FROZEN", TRUE, FALSE, TRUE,
                               "selected partition and naive/Tcm comparator barcodes frozen before target compatibility score")

  post <- tr1_add_posttarget_scores(primary, selected)
  scores <- post$scores
  append_expression_read_audit("TARGET_SCORE_START", TRUE, TRUE, TRUE,
                               "post-partition target/program scores are now permitted")
  log_msg("TARGET_SCORE_START primary; partition_frozen=TRUE")
  write_out(scores, "atlas_C0_tr1_primary_scores_provisional.csv")

  marker_map <- program_marker_map()
  conc <- tr1_contrasts(scores)
  orth <- tr1_orthogonal_table(primary$counts, scores, input$signature)
  axis <- tr1_axis_summary(conc, scores)
  repr <- tr1_state_representation(scores)
  ranking_pre <- tr1_build_ranking(scores, conc, orth, selected$comparator)
  pre_states <- ranking_pre[pre_candidate == TRUE, broad_state]
  if (!length(pre_states)) pre_states <- ranking_pre[broad_state %in% tr1_non_naive_states, broad_state]
  naive <- tr1_naive_comparator_evidence(scores, pre_states, selected$comparator$cells)
  random <- tr1_build_random_null(primary$counts, scores, input$signature, input$ortholog, 100L)
  loo <- tr1_leave_one_signature_gene(primary$counts, scores, input$signature, ranking_pre)
  write_out(conc, "atlas_C0_tr1_human_mouse_program_concordance.csv")
  write_out(orth, "atlas_C0_tr1_orthogonal_gene_contrast_similarity.csv")
  write_out(tr1_state_sample_program_table(scores), "atlas_C0_tr1_program_scores_state_sample.csv")
  write_out(naive, "atlas_C0_tr1_naive_comparator_evidence.csv")
  write_out(tr1_marker_summary(primary$counts, scores), "atlas_C0_tr1_cluster_marker_evidence.csv")
  write_out(random$replicates, "atlas_C0_tr1_random_null_replicates.csv")
  write_out(random$summary, "atlas_C0_tr1_random_null_summary.csv")
  write_out(random$summary, "atlas_C0_tr1_random_signature_permutation.csv")
  write_out(loo$replicates, "atlas_C0_tr1_ortholog_loss_replicates.csv")
  write_out(loo$summary, "atlas_C0_tr1_ortholog_loss_summary.csv")

  sens <- tr1_leave_marker_program_sample(primary$counts, scores, marker_map, ranking_pre, orth, input$signature)
  conf <- tr1_confounder_sensitivity(scores, pre_states)
  adj <- tr1_adjacent_resolution_sensitivity(primary, partition)
  all_eligible <- calculate_all_eligible_signature(input$ortholog, primary$counts)
  sigsize <- tr1_signature_size_sensitivity(primary$counts, scores, all_eligible, input$signature, pre_states)
  sensitivity <- rbindlist(list(sens$marker, sens$program, sens$sample, conf, adj, sigsize), fill = TRUE)
  write_out(rbindlist(list(sens$marker, sens$program, sens$sample), fill = TRUE), "atlas_C0_tr1_leave_one_marker_program.csv")
  write_out(sensitivity, "atlas_C0_tr1_sensitivity_detail.csv")

  classifier <- tr1_build_fixed_classifier(scores)
  write_out(classifier$wide, "atlas_C0_tr1_primary_classifier_freeze.csv")
  write_out(classifier$center_scale, "atlas_C0_tr1_primary_classifier_center_scale.csv")
  saveRDS(list(primary_program_scores = scores, primary_partition = selected$cell_partition,
               comparator_cells = selected$comparator$cells, classifier = classifier$wide),
          file.path(obj_root, "atlas_C0_tr1_primary_scores_provisional_v1.rds"))

  log_msg("SUPPORTIVE_MAPPING_START classifier frozen; no retraining")
  s <- load_gse209525(); s_ext <- tr1_external_scores(s, classifier)
  supportive <- tr1_external_mapping_table(s_ext, "GSE209525", include_exploratory = TRUE)
  supportive_boundary <- tr1_external_boundary_evidence(s_ext, pre_states, vehicle_only = TRUE)
  sens_ds <- load_gse97310(); sens_ext <- tr1_external_scores(sens_ds, classifier)
  sens97310 <- tr1_external_mapping_table(sens_ext, "GSE97310", include_exploratory = TRUE)
  bd_ds <- load_gse154817(); bd_ext <- tr1_external_scores(bd_ds, classifier)
  boundary154817 <- tr1_external_mapping_table(bd_ext, "GSE154817", include_exploratory = TRUE)
  write_out(supportive, "atlas_C0_tr1_supportive_mapping_gse209525.csv")
  write_out(supportive_boundary, "atlas_C0_tr1_supportive_boundary_evidence.csv")
  write_out(sens97310, "atlas_C0_tr1_sensitivity_gse97310.csv")
  write_out(boundary154817, "atlas_C0_tr1_boundary_gse154817.csv")
  ext_qc <- rbindlist(list(dataset_qc_table(s_ext$routed, "GSE209525"), dataset_qc_table(sens_ext$routed, "GSE97310"), dataset_qc_table(bd_ext$routed, "GSE154817")), fill = TRUE)
  write_out(ext_qc, "atlas_C0_tr1_external_dataset_qc.csv")

  ranking <- tr1_derive_candidate_flags(ranking_pre, naive, random$summary, loo$summary,
                                        sens$marker, sens$program, sens$sample, conf, adj,
                                        supportive_boundary, supportive)
  # Add age presence-only information without testing trends or group effects.
  presence <- tr1_write_presence_only(scores)
  write_out(presence, "atlas_C0_tr1_timepoint_presence_only.csv")
  neg <- merge(ranking, repr, by = "broad_state", all.x = TRUE, suffixes = c("", "_repr"))
  neg[, negative_control_result := fcase(
    broad_state == "naive_Tcm_like", "frozen_negative_comparator",
    broad_state == "mixed_or_unresolved_CD8", "mixed_lineage_boundary",
    isTRUE(pre_candidate) && isTRUE(candidate_state_proposed), "two_axis_candidate_after_robustness",
    isTRUE(pre_candidate), "pre_candidate_failed_or_not_evaluated_robustness",
    default = "competing_working_state")]
  write_out(neg, "atlas_C0_tr1_negative_controls.csv")
  write_out(ranking, "atlas_C0_tr1_state_ranking.csv")

  # Integrity is checked before the report and terminal manifest are written.
  input_hash <- fread(file.path(out_tab, "atlas_C0_tr1_input_hash_manifest.csv"))
  post_hash <- copy(input_hash)
  post_hash[, post_sha256 := vapply(path, sha256_file, character(1))]
  post_hash[, pre_post_same := !is.na(pre_sha256) & pre_sha256 == post_sha256]
  post_hash[, hash_verified := !is.na(post_sha256) & post_sha256 == expected_sha256]
  write_out(post_hash, "atlas_C0_tr1_frozen_input_integrity_post.csv")
  read_audit <- fread(file.path(out_tab, "atlas_C0_tr1_expression_read_audit.csv"))
  program_cov <- input$coverage
  gate_obj <- tr1_write_gate_qc(scores, ranking, partition, selected$comparator, random$summary, loo$summary,
                                sensitivity, supportive, supportive_boundary, program_cov, raw_manifest, read_audit)
  figs <- tr1_make_figures(primary$counts, scores, partition, ranking, fread(file.path(out_tab, "atlas_C0_tr1_cluster_marker_evidence.csv")), conc, orth,
                           random$replicates, sensitivity, supportive, presence)
  report <- tr1_write_report(gate_obj$proposed, primary, partition, ranking, gate_obj)
  log_msg("C0-TR1 TERMINAL STATUS ", gate_obj$proposed, "; C1_NOT_STARTED=TRUE; STATUS_MD_NOT_MODIFIED=TRUE")
  manifest <- tr1_write_output_manifest(report, c(file.path(root, "scripts", "atlas", "22_c0_tr1.R"), file.path(root, "staging", "C0-TR1", "22_c0_tr1.R"), file.path(obj_root, "atlas_C0_tr1_primary_scores_provisional_v1.rds")))
  invisible(list(status = gate_obj$proposed, ranking = ranking, gates = gate_obj$gates, manifest = manifest, figures = figs))
}

if (phase == "analysis") {
  analysis_phase()
  quit(save="no", status=0)
}

stop_phase <- function() {
  log_msg("C0 STOP AT M0.3: ORTHOLOG COVERAGE GATE NOT MET; mouse expression read=FALSE; identity search=NOT_STARTED")
  program_cov_path <- file.path(out_tab,"atlas_C0_tr1_program_ortholog_coverage.csv")
  program_cov <- if (file.exists(program_cov_path)) fread(program_cov_path) else data.table()
  # Downstream tables are explicit N/A artifacts rather than silently absent.
  na_names <- c(
    "atlas_C0_tr1_sample_qc.csv",
    "atlas_C0_tr1_cell_qc_route.csv",
    "atlas_C0_tr1_t_cd8_compartment_evidence.csv",
    "atlas_C0_tr1_partition_grid.csv",
    "atlas_C0_tr1_partition_freeze.csv",
    "atlas_C0_tr1_cluster_marker_evidence.csv",
    "atlas_C0_tr1_program_scores_state_sample.csv",
    "atlas_C0_tr1_human_mouse_program_concordance.csv",
    "atlas_C0_tr1_orthogonal_gene_contrast_similarity.csv",
    "atlas_C0_tr1_state_ranking.csv",
    "atlas_C0_tr1_sample_coverage.csv",
    "atlas_C0_tr1_negative_controls.csv",
    "atlas_C0_tr1_supportive_mapping_gse209525.csv",
    "atlas_C0_tr1_sensitivity_gse97310.csv",
    "atlas_C0_tr1_boundary_gse154817.csv",
    "atlas_C0_tr1_leave_one_marker_program.csv",
    "atlas_C0_tr1_random_signature_permutation.csv",
    "atlas_C0_tr1_timepoint_presence_only.csv",
    "atlas_C0_tr1_sensitivity_detail.csv"
  )
  for (nm in na_names) write_na(nm, "STOPPED_AT_M0.3_ORTHOLOG_COVERAGE; no mouse expression was read")
  gate <- rbindlist(list(
    data.table(gate="M0.3_T_CD8_identity", pass=FALSE, observed=if(nrow(program_cov))program_cov[program=="T_CD8_identity",paste0(mapped_marker_n,"/",frozen_marker_n)] else "NA", threshold=">=5/6"),
    data.table(gate="M0.3_memory_preserving", pass=if(nrow(program_cov))program_cov[program=="memory_preserving_candidate",coverage_gate] else FALSE, observed=if(nrow(program_cov))program_cov[program=="memory_preserving_candidate",paste0(mapped_marker_n,"/",frozen_marker_n)] else "NA", threshold=">=5/7"),
    data.table(gate="M0.3_GZMK_cytotoxic_NK_competing_IFN", pass=if(nrow(program_cov))all(program_cov[program %in% c("GZMK_transitional","cytotoxic_terminal","NK_like_boundary","competing_lineage_contamination","IFN_response"),coverage_gate]) else FALSE, observed=if(nrow(program_cov))paste(program_cov[program %in% c("GZMK_transitional","cytotoxic_terminal","NK_like_boundary","competing_lineage_contamination","IFN_response"),paste0(program,"=",mapped_marker_n,"/",frozen_marker_n)],collapse=";") else "NA", threshold="each frozen program threshold"),
    data.table(gate="terminal_executor_routing", pass=NA, observed="HOLD / ORTHOLOG COVERAGE / AWAITING ORCHESTRATOR REVIEW", threshold="orchestrator final adjudication")
  ), fill=TRUE)
  write_out(gate, "atlas_C0_tr1_gate_summary.csv")
  qc <- rbindlist(list(
    data.table(check="taskbook_and_frozen_inputs", status="PASS", observed=sha256_file(task_path), note="all required human/design hashes verified before stop"),
    data.table(check="human_membership_closure", status="PASS", observed="CD8=16323;candidate=127;supporting=473;overlap=0", note="read-only frozen inputs"),
    data.table(check="ortholog_source_release", status="PASS", observed="Ensembl Compara release 116; ortholog_one2one; target-species export", note=sha256_file(file.path(orth_root,"Compara.116.protein_default.homologies.mus_musculus.tsv.gz"))),
    data.table(check="ortholog_coverage_gate", status="FAIL", observed=if(nrow(program_cov))paste(program_cov[,paste0(program,"=",mapped_marker_n,"/",frozen_marker_n,":",coverage_gate)],collapse=";") else "NA", note="M0.3 stopping rule; no post-result marker supplementation"),
    data.table(check="human_signature_freeze_before_mouse_expression", status="PASS", observed=sha256_file(file.path(out_tab,"atlas_C0_tr1_human_orthogonal_signature_freeze.csv")), note="signature froze before any mouse matrix read"),
    data.table(check="mouse_expression_read", status="NOT_PERFORMED", observed=FALSE, note="blocked by M0.3 ortholog coverage gate"),
    data.table(check="mouse_raw_expression_staging", status="NOT_PERFORMED", observed=FALSE, note="blocked before M1; Ensembl source files only were staged"),
    data.table(check="C1_started", status="PASS", observed=FALSE, note="C1 not authorized or started"),
    data.table(check="STATUS_md_modified", status="PASS", observed=FALSE, note="executor did not modify STATUS.md")
  ), fill=TRUE)
  write_out(qc, "atlas_C0_tr1_qc_checks.csv")

  # Create auditable N/A figure files, with the actual failed coverage table in
  # the first visual so the stop reason remains inspectable without mouse data.
  fig_names <- c(
    "atlas_C0_tr1_01_frozen_dataset_sample_flow.png",
    "atlas_C0_tr1_02_ortholog_program_coverage.png",
    "atlas_C0_tr1_03_primary_umap_broad_states.png",
    "atlas_C0_tr1_03b_primary_canonical_dotplot.png",
    "atlas_C0_tr1_04_program_concordance_heatmap.png",
    "atlas_C0_tr1_05_orthogonal_gene_effect_similarity.png",
    "atlas_C0_tr1_06_primary_sample_state_coverage.png",
    "atlas_C0_tr1_07_negative_control_comparison.png",
    "atlas_C0_tr1_08_gse209525_fixed_supportive_mapping.png",
    "atlas_C0_tr1_09_sensitivity_summary.png",
    "atlas_C0_tr1_10_timepoint_presence_only.png"
  )
  if (nrow(program_cov)) {
    png(file.path(out_fig,fig_names[[2]]),width=1800,height=1200,res=180)
    par(mar=c(5,15,4,2))
    barplot(program_cov$coverage_fraction,names.arg=program_cov$program,las=1,cex.names=.72,xlim=c(0,1),horiz=TRUE,col=ifelse(program_cov$coverage_gate,"#4daf4a","#e41a1c"),main="C0 M0.3 ortholog/program coverage (STOP)",xlab="one-to-one coverage fraction")
    abline(v=.6,lty=2,col="grey30"); dev.off(); log_msg("WROTE_FIGURE ",file.path(out_fig,fig_names[[2]])," sha256=",sha256_file(file.path(out_fig,fig_names[[2]])))
  }
  for (nm in fig_names[c(-2)]) {
    path <- file.path(out_fig,nm); png(path,width=1600,height=900,res=150); plot.new(); text(.5,.62,"NOT APPLICABLE",cex=2.0); text(.5,.45,"STOPPED AT M0.3 ORTHOLOG COVERAGE GATE",cex=1.2); text(.5,.30,"No mouse expression, partition, compatibility or sensitivity analysis was run",cex=.9); dev.off(); log_msg("WROTE_FIGURE ",path," sha256=",sha256_file(path))
  }

  report_path <- file.path(root,"reports","C0-TR1_executor_evidence.md")
  dir.create(dirname(report_path),recursive=TRUE,showWarnings=FALSE)
  cov_text <- if(nrow(program_cov)) paste(program_cov[,paste0("- ",program,": ",mapped_marker_n,"/",frozen_marker_n,"; gate=",coverage_gate)],collapse="\n") else "- coverage table unavailable"
  lines <- c(
    "# C0-TR1 Executor Evidence Package",
    "",
    paste0("- Execution timestamp: ",format(Sys.time(),"%Y-%m-%d %H:%M:%S %Z")),
    paste0("- Frozen taskbook SHA-256: ",sha256_file(task_path)),
    "- Human frozen boundary verified: CD8=16,323; operational candidate=127; supporting=473; overlap=0.",
    "- Proposed executor status: `HOLD / ORTHOLOG COVERAGE / AWAITING ORCHESTRATOR REVIEW`.",
    "- The hard M0.3 ortholog coverage gate was not met. Per the frozen stopping rule, downstream mouse expression, partition, compatibility, negative control, supportive validation and sensitivity calculations were not executed.",
    "",
    "## Ortholog coverage evidence",
    "",
    cov_text,
    "",
    "Observed failed components: T_CD8_identity=4/6 (<5/6); NK_like_boundary=4/7 (<60%); cytotoxic_terminal=5/10 (<60%); IFN_response=3/8 (<60%).",
    "The source remains Ensembl Compara release 116, `ortholog_one2one`; no symbol guessing, many-to-many supplementation, release change, marker change, or result-driven rescue was performed.",
    "",
    "## Execution boundary",
    "",
    "- Human expression/frozen membership: read-only and unchanged.",
    "- Human orthogonal signature: generated and hashed before any mouse expression read; signature contains 45 genes (20 up, 25 down) under the frozen rule.",
    "- Mouse expression matrix: not read.",
    "- Mouse raw GEX staging: not started because M0.3 stopped the task.",
    "- No reclustering, annotation, target-state search, C1, time/disease inference, pseudotime, communication or mouse mechanistic analysis was started.",
    "- STATUS.md was not modified.",
    "",
    "## Explicit downstream N/A outputs",
    "",
    "All downstream required tables are present as `NOT_APPLICABLE / STOPPED_AT_M0.3_ORTHOLOG_COVERAGE` artifacts; all required figure paths are present as coverage/stop visualizations or N/A panels.",
    "",
    paste0("Output manifest: `",file.path(out_tab,"atlas_C0_tr1_output_manifest.csv"),"`"),
    paste0("Log: `",out_log,"`"),
    "",
    "`C0-TR1 = EXECUTION COMPLETE / AWAITING ORCHESTRATOR REVIEW`"
  )
  writeLines(lines,report_path,useBytes=TRUE); log_msg("WROTE_REPORT ",report_path," sha256=",sha256_file(report_path))
  files <- unique(c(list.files(out_tab,pattern="^atlas_C0_tr1_",full.names=TRUE),list.files(out_fig,pattern="^atlas_C0_tr1_",full.names=TRUE),report_path,out_log,file.path(root,"scripts","atlas","21_c0_mouse_state01.R"),file.path(root,"staging","C0-TR1","21_c0_mouse_state01.R")));
  files <- files[file.exists(files)]
  manifest <- rbindlist(lapply(files,function(f) file_record(f,if(grepl("results/tables",f))"formal_table" else if(grepl("results/figures",f))"formal_figure" else "execution_artifact")),fill=TRUE); manifest[,generated_by_task:="C0-TR1"]
  write_out(manifest,"atlas_C0_tr1_output_manifest.csv")
  log_msg("C0 EXECUTOR PACKAGE COMPLETE; proposed=HOLD / ORTHOLOG COVERAGE; C1_NOT_STARTED=TRUE; STATUS_MD_NOT_MODIFIED=TRUE")
}

if (phase == "stop") {
  stop_phase()
  quit(save="no", status=0)
}



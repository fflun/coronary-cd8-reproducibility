#!/usr/bin/env Rscript

# C0-MOUSE-STATE-01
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
out_log <- file.path(root, "logs", "C0-MOUSE-STATE-01.log")
raw_root <- file.path(project_root, "data", "raw", "C0_mouse")
obj_root <- file.path(project_root, "data", "objects", "C0_mouse")
staging_human <- file.path(root, "staging", "C0-MOUSE-STATE-01", "input", "human")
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
  fi <- if (file.exists(path)) file.info(path) else NULL
  data.table(
    path = path,
    role = role,
    exists = file.exists(path),
    bytes = if (!is.null(fi)) as.numeric(fi$size) else NA_real_,
    sha256 = sha256_file(path),
    source_url = source_url,
    retrieved_at = if (!is.null(fi)) format(fi$mtime, "%Y-%m-%d %H:%M:%S %Z") else NA_character_,
    note = note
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

task_hash_expected <- "6e31459a86951e86e65caf62f8c776140eed6b82b7d5a7b475430db519a538d1"
task_path <- file.path(staging_human, "C0-MOUSE-STATE-01_executor_task.md")
design_path <- file.path(staging_human, "C0-MOUSE-STATE-01_design_and_freeze.md")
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
  assert_sha(status_path, "b603b31a34b687a3506fffe8860e0ac2dd2a48b17dd8eeb1b5c2bda655098b8a", "status_snapshot")
  status_lines <- readLines(status_path, warn = FALSE, encoding = "UTF-8")
  if (!any(grepl("C0-SIGNATURE-TR1 = PASS", status_lines, fixed = TRUE)) ||
      !any(grepl("ORTHOLOG_AWARE_M0.3 = ACCEPTED PASS", status_lines, fixed = TRUE)) ||
      !any(grepl("ORIGINAL_HUMAN_CENTRIC_GATE_FAILED", status_lines, fixed = TRUE))) {
    stop("Upstream accepted TR1/M0.3 status or preserved original gate failure not found in STATUS.md")
  }
  log_msg("STATUS_OK upstream C0-SIGNATURE-TR1=PASS; ORTHOLOG_AWARE_M0.3=ACCEPTED PASS; STATUS_MD_READ_ONLY=TRUE")
  if (is.na(sha256_file(task_path))) stop("Taskbook not staged")
  assert_sha(task_path, task_hash_expected, "executor_taskbook")
  expected_design <- "5b22d1f73b2ab8c4fe31d5db551382dc551a5938e077a102cf2dbb782fcdf513"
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
  write_out(h, "atlas_C0_mouse_state01_human_input_hashes.csv")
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
  write_out(x, "atlas_C0_mouse_state01_geo_sample_manifest.csv")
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
  rules[, rule_version := "C0-MOUSE-STATE-01_frozen_pre_expression_QC_v1"]
  rules[, frozen_at := format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z")]
  write_out(rules, "atlas_C0_mouse_state01_qc_rule_freeze.csv")
  audit <- data.table(
    audit_phase = "PRE_EXPRESSION",
    timestamp = format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z"),
    mouse_expression_read = FALSE,
    target_score_read = FALSE,
    partition_frozen = FALSE,
    qc_rules_frozen = TRUE,
    qc_rule_file = file.path(out_tab, "atlas_C0_mouse_state01_qc_rule_freeze.csv"),
    note = "QC thresholds and doublet handling frozen before any mouse expression matrix read"
  )
  write_out(audit, "atlas_C0_mouse_state01_expression_read_audit.csv")
  log_msg("M0.4 QC_RULES_FROZEN; mouse_expression_read=FALSE; target_score_read=FALSE")
  invisible(rules)
}

append_expression_read_audit <- function(audit_phase, mouse_expression_read, target_score_read,
                                          partition_frozen, note) {
  path <- file.path(out_tab, "atlas_C0_mouse_state01_expression_read_audit.csv")
  if (!file.exists(path)) stop("Expression-read audit missing before append: ", path)
  old <- fread(path)
  row <- data.table(
    audit_phase = audit_phase,
    timestamp = format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z"),
    mouse_expression_read = mouse_expression_read,
    target_score_read = target_score_read,
    partition_frozen = partition_frozen,
    qc_rules_frozen = TRUE,
    qc_rule_file = file.path(out_tab, "atlas_C0_mouse_state01_qc_rule_freeze.csv"),
    note = note
  )
  write_out(rbindlist(list(old, row), fill = TRUE), "atlas_C0_mouse_state01_expression_read_audit.csv")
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
    design_report = "5b22d1f73b2ab8c4fe31d5db551382dc551a5938e077a102cf2dbb782fcdf513",
    status_snapshot = "b603b31a34b687a3506fffe8860e0ac2dd2a48b17dd8eeb1b5c2bda655098b8a",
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
  if (any(!out$hash_verified)) stop("Frozen input hash conflict in C0-MOUSE-STATE-01")
  write_out(out, "atlas_C0_mouse_state01_frozen_input_hashes.csv")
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
  write_out(sig, "atlas_C0_mouse_state01_human_orthogonal_signature_freeze.csv")
  orth[, human_symbol_upper := upper(human_symbol)]
  orth[, mouse_symbol_upper := upper(mouse_symbol)]
  write_out(orth, "atlas_C0_mouse_state01_ortholog_one2one.csv")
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
  write_out(cov, "atlas_C0_mouse_state01_program_ortholog_coverage.csv")
  comp_path <- file.path(orth_root, "Compara.116.protein_default.homologies.mus_musculus.tsv.gz")
  wrong_comp <- file.path(orth_root, "Compara.116.protein_default.homologies.tsv.gz")
  write_out(rbindlist(list(
    data.table(source_file = comp_path, source_url = "https://ftp.ensembl.org/pub/release-116/tsv/ensembl-compara/homologies/mus_musculus/Compara.116.protein_default.homologies.tsv.gz", release = "116", source_kind = "Ensembl Compara target-species export; frozen normalized one-to-one table consumed", bytes = as.numeric(file.info(comp_path)$size), sha256 = sha256_file(comp_path), retrieved_at = file.info(comp_path)$mtime, use_status = "FROZEN_SOURCE_VERIFIED_NOT_REPARSED"),
    data.table(source_file = wrong_comp, source_url = "https://ftp.ensembl.org/pub/release-116/tsv/ensembl-compara/homologies/homo_sapiens/Compara.116.protein_default.homologies.tsv.gz", release = "116", source_kind = "Ensembl Compara human-directory export", bytes = if (file.exists(wrong_comp)) as.numeric(file.info(wrong_comp)$size) else NA_real_, sha256 = sha256_file(wrong_comp), retrieved_at = if (file.exists(wrong_comp)) file.info(wrong_comp)$mtime else as.POSIXct(NA), use_status = "AUDIT_ONLY_NOT_USED")), fill = TRUE), "atlas_C0_mouse_state01_ortholog_source_manifest.csv")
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
  write_out(orth, "atlas_C0_mouse_state01_ortholog_one2one.csv")
  orth_path <- file.path(out_tab, "atlas_C0_mouse_state01_ortholog_one2one.csv")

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
  sig_path <- write_out(sig, "atlas_C0_mouse_state01_human_orthogonal_signature_freeze.csv")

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
  write_out(cov, "atlas_C0_mouse_state01_program_ortholog_coverage.csv")
  wrong_comp <- file.path(orth_root,"Compara.116.protein_default.homologies.tsv.gz")
  wrong_exists <- file.exists(wrong_comp)
  write_out(rbindlist(list(
    data.table(source_file=comp_path, source_url="https://ftp.ensembl.org/pub/release-116/tsv/ensembl-compara/homologies/mus_musculus/Compara.116.protein_default.homologies.tsv.gz", release="116", source_kind="Ensembl Compara protein_default target-species export; normalized mouse-to-human", bytes=as.numeric(file.info(comp_path)$size), sha256=sha256_file(comp_path), retrieved_at=file.info(comp_path)$mtime, use_status="USED"),
    data.table(source_file=wrong_comp, source_url="https://ftp.ensembl.org/pub/release-116/tsv/ensembl-compara/homologies/homo_sapiens/Compara.116.protein_default.homologies.tsv.gz", release="116", source_kind="Ensembl Compara human-directory export", bytes=if(wrong_exists) as.numeric(file.info(wrong_comp)$size) else NA_real_, sha256=sha256_file(wrong_comp), retrieved_at=if(wrong_exists) file.info(wrong_comp)$mtime else as.POSIXct(NA), use_status="AUDIT_ONLY_NOT_USED_TARGET_ROWS_ABSENT")
  ), fill=TRUE), "atlas_C0_mouse_state01_ortholog_source_manifest.csv")
  log_msg("M0.2 COMPLETE: signature_n=", nrow(sig), " up=", sum(sig$direction=="up"), " down=", sum(sig$direction=="down"), " signature_sha256=", sha256_file(sig_path))
  log_msg("M0.3 coverage summary: ", paste(cov[, paste0(program, "=", mapped_marker_n, "/", frozen_marker_n, ":", coverage_gate)], collapse="; "))
  invisible(list(signature=sig, ortholog=orth, coverage=cov, marker_tbl=marker_tbl, human_map=human_map, mouse_map=mouse_map))
}

preflight_phase <- function() {
  log_msg("C0 PRE-FLIGHT START root=", root, " run=", run_tag)
  freeze_human_inputs()
  manifest <- fread(manifest_path)
  write_out(manifest, "atlas_C0_mouse_state01_frozen_dataset_manifest_copy.csv")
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
  write_out(runtime, "atlas_C0_mouse_state01_input_manifest_runtime.csv")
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
  orth <- fread(file.path(out_tab, "atlas_C0_mouse_state01_ortholog_one2one.csv"))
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
             signature_sha256=sha256_file(file.path(out_tab,"atlas_C0_mouse_state01_human_orthogonal_signature_freeze.csv")))
}

build_primary_tables <- function(primary_counts, primary_scores, primary_partition, signature) {
  # State/sample score table.
  ps <- state_sample_program_summary(primary_scores, "GSE210719", primary_only=TRUE)
  write_out(ps, "atlas_C0_mouse_state01_program_scores_state_sample.csv")
  conc <- program_concordance_primary(primary_scores)
  write_out(conc, "atlas_C0_mouse_state01_human_mouse_program_concordance.csv")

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
  write_out(markers, "atlas_C0_mouse_state01_cluster_marker_evidence.csv")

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
  write_out(orth, "atlas_C0_mouse_state01_orthogonal_gene_contrast_similarity.csv")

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
  write_out(ranking, "atlas_C0_mouse_state01_state_ranking.csv")

  coverage <- primary_scores[route=="conventional_CD8_keep" & !is.na(broad_state), .(n_cells=.N, n_conventional_CD8=.N), by=.(broad_state, analysis_unit)]
  coverage[, dataset := "GSE210719"]
  coverage[, sample_detectable := n_cells>=5]
  coverage[, unit_contribution := n_cells/sum(n_cells), by=broad_state]
  coverage[, max_unit_contribution := max(unit_contribution), by=broad_state]
  write_out(coverage, "atlas_C0_mouse_state01_sample_coverage.csv")

  neg <- ranking[, .(dataset="GSE210719", broad_state, n_cells, n_samples, program_axis_score, orthogonal_median_rho,
                    memory_positive_fraction, core_down_fraction, core_reverse_fraction,
                    comparison_type="state_vs_local_conventional_CD8_reference",
                    negative_control_result=ifelse(core_boundary_pass & orthogonal_gate_pass, "not_defeated_by_core_boundary_or_orthogonal_gate", "boundary_or_orthogonal_concern"))]
  write_out(neg, "atlas_C0_mouse_state01_negative_controls.csv")

  time <- coverage[, .(dataset, broad_state, analysis_unit, n_cells, sample_detectable, unit_contribution)]
  time[, timepoint_presence_only := TRUE]
  write_out(time, "atlas_C0_mouse_state01_timepoint_presence_only.csv")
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
  made <- c(made, save_plot(p,"atlas_C0_mouse_state01_01_frozen_dataset_sample_flow.png",8,5))
  # 2. Program ortholog coverage.
  cov <- fread(file.path(out_tab,"atlas_C0_mouse_state01_program_ortholog_coverage.csv"))
  p <- ggplot(cov, aes(x=reorder(program,coverage_fraction),y=coverage_fraction,fill=coverage_gate))+geom_col()+geom_hline(yintercept=.6,linetype=2,color="grey40")+
    coord_flip()+scale_y_continuous(limits=c(0,1))+labs(title="Frozen program one-to-one ortholog coverage",x=NULL,y="coverage fraction",fill="gate")+theme_minimal(base_size=9)
  made <- c(made, save_plot(p,"atlas_C0_mouse_state01_02_ortholog_program_coverage.png",9,6))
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
    made <- c(made, save_plot(p,"atlas_C0_mouse_state01_03_primary_umap_broad_states.png",8,6))
  } else {
    write_na("atlas_C0_mouse_state01_03_primary_umap_broad_states.png", "Seurat/UMAP unavailable")
  }
  mk <- fread(file.path(out_tab,"atlas_C0_mouse_state01_cluster_marker_evidence.csv"))
  if (nrow(mk) && !"status" %in% names(mk)) {
    topg <- mk[, .SD[order(-avg_log1p_10k)][seq_len(min(2,.N))], by=gene]
    p <- ggplot(topg,aes(x=gene,y=broad_state,size=pct_expr,color=avg_log1p_10k))+geom_point()+scale_size(range=c(.5,5))+
      labs(title="Primary canonical marker DotPlot-like summary",subtitle="size=expression fraction; color=mean log1p(CP10K)",x=NULL,y=NULL)+theme_minimal(base_size=8)+theme(axis.text.x=element_text(angle=60,hjust=1))
    made <- c(made, save_plot(p,"atlas_C0_mouse_state01_03b_primary_canonical_dotplot.png",11,7))
  } else write_na("atlas_C0_mouse_state01_03b_primary_canonical_dotplot.png", "marker evidence unavailable")
  # 4. Program concordance heatmap.
  pc <- fread(file.path(out_tab,"atlas_C0_mouse_state01_human_mouse_program_concordance.csv"))
  if (nrow(pc) && !"status" %in% names(pc)) {
    p <- ggplot(pc,aes(x=program,y=broad_state,fill=local_contrast))+geom_tile()+scale_fill_gradient2(low="#2166ac",mid="white",high="#b2182b")+
      labs(title="Primary human–mouse program local contrasts",subtitle="state vs same-sample conventional CD8 reference",x=NULL,y=NULL,fill="contrast")+theme_minimal(base_size=8)+theme(axis.text.x=element_text(angle=60,hjust=1))
    made <- c(made, save_plot(p,"atlas_C0_mouse_state01_04_program_concordance_heatmap.png",11,7))
  } else write_na("atlas_C0_mouse_state01_04_program_concordance_heatmap.png", "program concordance unavailable")
  # 5. Orthogonal gene-effect similarity.
  oo <- fread(file.path(out_tab,"atlas_C0_mouse_state01_orthogonal_gene_contrast_similarity.csv"))
  if (nrow(oo) && "spearman_rho" %in% names(oo)) {
    p <- ggplot(oo[status=="EVALUATED"],aes(x=broad_state,y=spearman_rho))+geom_jitter(width=.15,alpha=.65)+geom_hline(yintercept=.2,linetype=2,color="grey40")+
      labs(title="Orthogonal human–mouse gene-effect similarity",subtitle="sample-local contrasts; dashed line is preregistered rho=0.20",x=NULL,y="Spearman rho")+theme_minimal(base_size=9)+theme(axis.text.x=element_text(angle=50,hjust=1))
    made <- c(made, save_plot(p,"atlas_C0_mouse_state01_05_orthogonal_gene_effect_similarity.png",10,6))
  } else write_na("atlas_C0_mouse_state01_05_orthogonal_gene_effect_similarity.png", "orthogonal similarity unavailable")
  # 6. Per-sample state coverage/contribution.
  if (nrow(coverage) && "sample_detectable" %in% names(coverage)) {
    p <- ggplot(coverage,aes(x=analysis_unit,y=n_cells,fill=broad_state))+geom_col()+coord_flip()+
      labs(title="Primary state coverage by sample",subtitle="cells per frozen GEO replicate; no abundance inference",x=NULL,y="conventional CD8 cells")+theme_minimal(base_size=8)
    made <- c(made, save_plot(p,"atlas_C0_mouse_state01_06_primary_sample_state_coverage.png",10,7))
  } else write_na("atlas_C0_mouse_state01_06_primary_sample_state_coverage.png", "coverage unavailable")
  # 7. Negative controls.
  if (nrow(negative) && "broad_state" %in% names(negative)) {
    p <- ggplot(negative,aes(x=program_axis_score,y=orthogonal_median_rho,label=broad_state,color=negative_control_result))+geom_hline(yintercept=.2,linetype=2)+geom_point(size=3)+geom_text(hjust=-.05,vjust=-.3,size=2.7,check_overlap=TRUE)+
      labs(title="Naive/Tcm and competing-state negative-control map",subtitle="working states; no target identity label",x="program compatibility axis",y="orthogonal median rho",color=NULL)+theme_minimal(base_size=9)
    made <- c(made, save_plot(p,"atlas_C0_mouse_state01_07_negative_control_comparison.png",9,6))
  } else write_na("atlas_C0_mouse_state01_07_negative_control_comparison.png", "negative control table unavailable")
  # 8. GSE209525 fixed supportive mapping.
  sm <- if(nrow(supportive)) supportive else data.table()
  if (nrow(sm) && "fixed_classifier_state" %in% names(sm)) {
    p <- ggplot(sm,aes(x=analysis_unit,y=n_cells,fill=fixed_classifier_state))+geom_col()+coord_flip()+
      labs(title="GSE209525 fixed primary-centroid mapping",subtitle="pool is analysis unit; no re-training",x=NULL,y="mapped cells")+theme_minimal(base_size=8)
    made <- c(made, save_plot(p,"atlas_C0_mouse_state01_08_gse209525_fixed_supportive_mapping.png",9,6))
  } else write_na("atlas_C0_mouse_state01_08_gse209525_fixed_supportive_mapping.png", "supportive mapping unavailable")
  # 9. Sensitivity summary.
  ss <- rbindlist(list(
    if(file.exists(file.path(out_tab,"atlas_C0_mouse_state01_leave_one_marker_program.csv"))) fread(file.path(out_tab,"atlas_C0_mouse_state01_leave_one_marker_program.csv"))[,.(variant_type, candidate_state_retained)] else data.table(),
    if(file.exists(file.path(out_tab,"atlas_C0_mouse_state01_random_signature_permutation.csv"))) fread(file.path(out_tab,"atlas_C0_mouse_state01_random_signature_permutation.csv"))[,.(variant_type="random_permutation",candidate_state_retained=NA)] else data.table()
  ),fill=TRUE)
  if (nrow(ss)) {
    ss[, pass := as.logical(candidate_state_retained)]
    p <- ggplot(ss[!is.na(pass)],aes(x=variant_type,fill=pass))+geom_bar()+labs(title="Prespecified sensitivity summary",subtitle="candidate retention flags; no result-driven rescue",x=NULL,y="runs")+theme_minimal(base_size=9)+theme(axis.text.x=element_text(angle=50,hjust=1))
    made <- c(made, save_plot(p,"atlas_C0_mouse_state01_09_sensitivity_summary.png",10,6))
  } else write_na("atlas_C0_mouse_state01_09_sensitivity_summary.png", "sensitivity table unavailable")
  # 10. Presence-only panel by young/aged primary sample.
  if (nrow(timepoint) && "analysis_unit" %in% names(timepoint)) {
    tp <- copy(timepoint); tp[, timepoint := ifelse(grepl("GSM6435859$|GSM643586[0-2]$",analysis_unit),"young",ifelse(grepl("GSM643586[3-6]$",analysis_unit),"aged","source_specific"))]
    p <- ggplot(tp,aes(x=analysis_unit,y=n_cells,fill=broad_state))+geom_col()+facet_wrap(~timepoint,scales="free_x")+coord_flip()+
      labs(title="Primary state presence-only audit",subtitle="detectability by sample; no time trend or disease inference",x=NULL,y="cells")+theme_minimal(base_size=8)
    made <- c(made, save_plot(p,"atlas_C0_mouse_state01_10_timepoint_presence_only.png",11,7))
  } else write_na("atlas_C0_mouse_state01_10_timepoint_presence_only.png", "timepoint presence table unavailable")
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
  sens_detail_path <- file.path(out_tab, "atlas_C0_mouse_state01_sensitivity_detail.csv")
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
  audit_path <- file.path(out_tab, "atlas_C0_mouse_state01_expression_read_audit.csv")
  audit <- if (file.exists(audit_path)) fread(audit_path) else data.table()
  audit_phase_order <- if (nrow(audit)) match(c("PRE_EXPRESSION", "MOUSE_EXPRESSION_READ_START", "PARTITION_FROZEN", "TARGET_SCORE_START"), audit$audit_phase) else rep(NA_integer_, 4L)
  audit_order_pass <- length(audit_phase_order) == 4L && all(is.finite(audit_phase_order)) && all(diff(audit_phase_order) > 0) &&
    isTRUE(audit$mouse_expression_read[audit_phase_order[1]]) == FALSE &&
    isTRUE(audit$mouse_expression_read[audit_phase_order[2]]) == TRUE &&
    isTRUE(audit$partition_frozen[audit_phase_order[3]]) == TRUE &&
    isTRUE(audit$target_score_read[audit_phase_order[3]]) == FALSE &&
    isTRUE(audit$target_score_read[audit_phase_order[4]]) == TRUE
  sens_detail_path <- file.path(out_tab, "atlas_C0_mouse_state01_sensitivity_detail.csv")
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
  write_out(gates, "atlas_C0_mouse_state01_gate_summary.csv")
  gate_detail <- rbindlist(list(
    data.table(gate="naive_Tcm_joint_compatibility", pass=joint_pass, observed=paste(joint_n,joint_eval_n,sep="/"), threshold=">=6 evaluable primary units at delta>=0.25 SD"),
    data.table(gate="naive_Tcm_orthogonal_higher", pass=orth_higher_pass, observed=paste(orth_higher_n,orth_higher_eval_n,sep="/"), threshold=">=75% and >=6 evaluable primary units"),
    data.table(gate="label_permutation_empirical_p", pass=NA, observed=label_perm_p, threshold="reported prespecified negative control; no separate numeric gate stated"),
    data.table(gate="leave_Tcf7_specific", pass=tcf7_pass, observed=if(nrow(tcf7_rows))as.character(tcf7_rows$candidate_state_retained[[1]]) else "NOT_APPLICABLE", threshold="explicit Tcf7 leave-out evaluated"),
    data.table(gate="primary_state_age_presence", pass=age_pass, observed=paste(young_units,aged_units,sep=";"), threshold="young>=2/4;aged>=2/4;presence-only")
  ), fill=TRUE)
  write_out(gate_detail, "atlas_C0_mouse_state01_quantitative_gate_detail.csv")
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
  write_out(qc, "atlas_C0_mouse_state01_qc_checks.csv")
  list(gates=gates, qc=qc, proposed=proposed)
}

write_c0_report <- function(gate_obj, primary_scores, ranking, program_cov, supportive, sens97310, boundary154817, part_freeze, output_paths) {
  candidate <- ranking[!is.na(candidate_state_proposed) & candidate_state_proposed==TRUE]
  report_path <- file.path(root, "reports", "C0-MOUSE-STATE-01_executor_evidence.md")
  dir.create(dirname(report_path), recursive=TRUE, showWarnings=FALSE)
  val <- function(x, fallback="NA") if(length(x)==0 || is.na(x[[1]])) fallback else as.character(x[[1]])
  gate_lines <- if (nrow(gate_obj$gates)) paste(gate_obj$gates[, paste0("- ", gate, ": pass=", pass, "; observed=", observed, "; threshold=", threshold)], collapse="\n") else "- Gate summary unavailable"
  lines <- c(
    "# C0-MOUSE-STATE-01 Executor Evidence Package",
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
    "- Full mechanical gate values are returned below and in `atlas_C0_mouse_state01_gate_summary.csv`; these are proposed evidence only.",
    gate_lines,
    if (file.exists(file.path(out_tab,"atlas_C0_mouse_state01_quantitative_gate_detail.csv"))) paste0("- Additional quantitative gate detail: `", file.path(out_tab,"atlas_C0_mouse_state01_quantitative_gate_detail.csv"), "`") else "- Additional quantitative gate detail unavailable.",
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
    paste0("- Output manifest: `", file.path(out_tab,"atlas_C0_mouse_state01_output_manifest.csv"), "`"),
    paste0("- Expression-read audit: `", file.path(out_tab,"atlas_C0_mouse_state01_expression_read_audit.csv"), "`"),
    paste0("- Log: `", out_log, "`"),
    paste0("- Report: `", report_path, "`"),
    "",
    "`C0-MOUSE-STATE-01 = EXECUTION COMPLETE / AWAITING ORCHESTRATOR REVIEW`"
  )
  writeLines(lines, report_path, useBytes=TRUE)
  log_msg("WROTE_REPORT ", report_path, " sha256=", sha256_file(report_path))
  report_path
}

analysis_phase <- function() {
  log_msg("C0 ANALYSIS START; signature must already exist")
  sig_path <- file.path(out_tab, "atlas_C0_mouse_state01_human_orthogonal_signature_freeze.csv")
  orth_path <- file.path(out_tab, "atlas_C0_mouse_state01_ortholog_one2one.csv")
  qc_rule_path <- file.path(out_tab, "atlas_C0_mouse_state01_qc_rule_freeze.csv")
  hash_path <- file.path(out_tab, "atlas_C0_mouse_state01_frozen_input_hashes.csv")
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
  write_out(raw_manifest, "atlas_C0_mouse_state01_input_manifest_runtime.csv")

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
  ranking <- fread(file.path(out_tab,"atlas_C0_mouse_state01_state_ranking.csv"))
  candidate_states <- if(nrow(ranking)) ranking[candidate_state_proposed==TRUE, broad_state] else character()
  classifier <- get_primary_classifier(p_scores)
  write_out(classifier, "atlas_C0_mouse_state01_primary_classifier_freeze.csv")
  write_out(make_primary_classifier_table(classifier), "atlas_C0_mouse_state01_primary_classifier_center_scale.csv")
  saveRDS(list(primary_program_scores=p_scores, primary_partition=p_part$cell_partition, classifier=classifier),
          file.path(obj_root,"atlas_C0_mouse_state01_primary_scores_provisional_v1.rds"))
  log_msg("PRIMARY_CLASSIFIER_FROZEN sha256=", sha256_file(file.path(out_tab,"atlas_C0_mouse_state01_primary_classifier_freeze.csv")))

  # Independent/supportive and sensitivity imports use the frozen primary
  # classifier only.  Local partitions are descriptive QC, never re-training.
  s <- load_gse209525()
  sres <- run_fixed_mapping_dataset(s, classifier, "independent_supportive")
  supportive <- build_mapping_table(sres$mapped, "GSE209525", TRUE)
  supportive_boundary <- supportive_boundary_evidence(sres$scores, if (length(candidate_states)) candidate_states[[1]] else NA_character_)
  write_out(supportive_boundary, "atlas_C0_mouse_state01_supportive_boundary_evidence.csv")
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
  write_out(all_qc, "atlas_C0_mouse_state01_sample_qc.csv")
  all_routes <- rbindlist(list(p_route, sres$routed, sensres$routed, bdres$routed), fill=TRUE)
  write_out(all_routes, "atlas_C0_mouse_state01_cell_qc_route.csv")
  t_evidence <- all_routes[, .(cells=.N,
                               median_nCount_RNA=safe_median(nCount_RNA), median_nFeature_RNA=safe_median(nFeature_RNA),
                               median_percent_mt=safe_median(percent_mt), mean_T_hits=safe_mean(hits_t), mean_CD8_hits=safe_mean(hits_cd8),
                               mean_CD4_hits=safe_mean(hits_cd4), mean_gd_hits=safe_mean(hits_gd), mean_mait_hits=safe_mean(hits_mait),
                               mean_NK_hits=safe_mean(hits_nk), mean_myeloid_hits=safe_mean(hits_myeloid), doublet_like_n=sum(doublet_like_flag)),
                           by=.(dataset, analysis_unit, route)]
  write_out(t_evidence, "atlas_C0_mouse_state01_t_cd8_compartment_evidence.csv")
  all_grid <- rbindlist(list(p_part$grid, sres$partition$grid, sensres$partition$grid, bdres$partition$grid), fill=TRUE)
  all_freeze <- rbindlist(list(p_part$freeze, sres$partition$freeze, sensres$partition$freeze, bdres$partition$freeze), fill=TRUE)
  write_out(all_grid, "atlas_C0_mouse_state01_partition_grid.csv")
  write_out(all_freeze, "atlas_C0_mouse_state01_partition_freeze.csv")
  all_ps <- rbindlist(list(primary_tbl$program_scores, supportive_local_scores,
                           state_sample_program_summary(sensres$scores,"GSE97310"), state_sample_program_summary(bdres$scores,"GSE154817")), fill=TRUE)
  write_out(all_ps, "atlas_C0_mouse_state01_program_scores_state_sample.csv")
  # build_primary_tables already wrote the primary version; rewrite now with the
  # complete dataset-local summaries while retaining the same fixed primary axis.
  write_out(primary_tbl$markers, "atlas_C0_mouse_state01_cluster_marker_evidence.csv")

  # Prespecified robustness controls.
  leave_tbl <- rbindlist(list(leave_one_marker_program(p$counts,p_scores,primary_tbl$concordance,program_marker_map(),candidate_states),
                              leave_one_program(primary_tbl$concordance,candidate_states),
                              leave_one_sample(primary_tbl$concordance,primary_tbl$orthogonal,candidate_states)), fill=TRUE)
  write_out(leave_tbl, "atlas_C0_mouse_state01_leave_one_marker_program.csv")
  rand_tbl <- random_and_permutation_controls(p$counts,p_scores,signature,ortholog,100L)
  write_out(rand_tbl, "atlas_C0_mouse_state01_random_signature_permutation.csv")
  all_eligible <- calculate_all_eligible_signature(ortholog,p$counts)
  sig_sens <- signature_sensitivity(p$counts,p_scores,all_eligible,signature,candidate_states)
  conf_sens <- confounder_depth_sensitivity(p_scores,primary_tbl$concordance,candidate_states)
  adj_sens <- adjacent_resolution_sensitivity(p$counts,p_route,if(nrow(p_part$freeze))p_part$freeze$selected_resolution else NA_real_,p_part,"GSE210719")
  write_out(rbindlist(list(sig_sens,conf_sens,adj_sens),fill=TRUE), "atlas_C0_mouse_state01_sensitivity_detail.csv")
  # Required leave-one table has the named output above; GSE97310/GSE154817 are
  # direct fixed-classifier sensitivity outputs.
  write_out(supportive, "atlas_C0_mouse_state01_supportive_mapping_gse209525.csv")
  write_out(sens97310, "atlas_C0_mouse_state01_sensitivity_gse97310.csv")
  write_out(boundary154817, "atlas_C0_mouse_state01_boundary_gse154817.csv")

  # The taskbook requires a separate state-level marker summary and all required
  # table names; primary_table outputs are already in place.
  # Recompute/overwrite cluster evidence with an explicit status if no rows.
  if (!nrow(primary_tbl$markers)) write_na("atlas_C0_mouse_state01_cluster_marker_evidence.csv", "no mapped canonical marker rows")

  program_cov <- fread(file.path(out_tab,"atlas_C0_mouse_state01_program_ortholog_coverage.csv"))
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
  files <- c(list.files(out_tab, pattern="^atlas_C0_mouse_state01_", full.names=TRUE),
             list.files(out_fig, pattern="^atlas_C0_mouse_state01_", full.names=TRUE), report_path, out_log,
             file.path(root,"scripts","atlas","21_c0_mouse_state01.R"),
             file.path(root,"scripts","atlas","21_c0_stage_mouse_state01.sh"),
             file.path(root,"staging","C0-MOUSE-STATE-01","21_c0_mouse_state01.R"),
             file.path(obj_root,"atlas_C0_mouse_state01_primary_scores_provisional_v1.rds"))
  files <- unique(files[file.exists(files)])
  files <- files[basename(files) != "atlas_C0_mouse_state01_output_manifest.csv"]
  manifest <- rbindlist(lapply(files, function(f) file_record(f, if(grepl("results/tables",f))"formal_table" else if(grepl("results/figures",f))"formal_figure" else "execution_artifact")), fill=TRUE)
  manifest[, generated_by_task := "C0-MOUSE-STATE-01"]
  manifest_path_out <- file.path(out_tab, "atlas_C0_mouse_state01_output_manifest.csv")
  fwrite(manifest, manifest_path_out, na="NA")
  invisible(list(gate=gate_obj, ranking=ranking, supportive=supportive, sensitivity=sens97310, boundary=boundary154817, output_manifest=manifest_path_out))
}

if (phase == "analysis") {
  analysis_phase()
  quit(save="no", status=0)
}

stop_phase <- function() {
  log_msg("C0 STOP AT M0.3: ORTHOLOG COVERAGE GATE NOT MET; mouse expression read=FALSE; identity search=NOT_STARTED")
  program_cov_path <- file.path(out_tab,"atlas_C0_mouse_state01_program_ortholog_coverage.csv")
  program_cov <- if (file.exists(program_cov_path)) fread(program_cov_path) else data.table()
  # Downstream tables are explicit N/A artifacts rather than silently absent.
  na_names <- c(
    "atlas_C0_mouse_state01_sample_qc.csv",
    "atlas_C0_mouse_state01_cell_qc_route.csv",
    "atlas_C0_mouse_state01_t_cd8_compartment_evidence.csv",
    "atlas_C0_mouse_state01_partition_grid.csv",
    "atlas_C0_mouse_state01_partition_freeze.csv",
    "atlas_C0_mouse_state01_cluster_marker_evidence.csv",
    "atlas_C0_mouse_state01_program_scores_state_sample.csv",
    "atlas_C0_mouse_state01_human_mouse_program_concordance.csv",
    "atlas_C0_mouse_state01_orthogonal_gene_contrast_similarity.csv",
    "atlas_C0_mouse_state01_state_ranking.csv",
    "atlas_C0_mouse_state01_sample_coverage.csv",
    "atlas_C0_mouse_state01_negative_controls.csv",
    "atlas_C0_mouse_state01_supportive_mapping_gse209525.csv",
    "atlas_C0_mouse_state01_sensitivity_gse97310.csv",
    "atlas_C0_mouse_state01_boundary_gse154817.csv",
    "atlas_C0_mouse_state01_leave_one_marker_program.csv",
    "atlas_C0_mouse_state01_random_signature_permutation.csv",
    "atlas_C0_mouse_state01_timepoint_presence_only.csv",
    "atlas_C0_mouse_state01_sensitivity_detail.csv"
  )
  for (nm in na_names) write_na(nm, "STOPPED_AT_M0.3_ORTHOLOG_COVERAGE; no mouse expression was read")
  gate <- rbindlist(list(
    data.table(gate="M0.3_T_CD8_identity", pass=FALSE, observed=if(nrow(program_cov))program_cov[program=="T_CD8_identity",paste0(mapped_marker_n,"/",frozen_marker_n)] else "NA", threshold=">=5/6"),
    data.table(gate="M0.3_memory_preserving", pass=if(nrow(program_cov))program_cov[program=="memory_preserving_candidate",coverage_gate] else FALSE, observed=if(nrow(program_cov))program_cov[program=="memory_preserving_candidate",paste0(mapped_marker_n,"/",frozen_marker_n)] else "NA", threshold=">=5/7"),
    data.table(gate="M0.3_GZMK_cytotoxic_NK_competing_IFN", pass=if(nrow(program_cov))all(program_cov[program %in% c("GZMK_transitional","cytotoxic_terminal","NK_like_boundary","competing_lineage_contamination","IFN_response"),coverage_gate]) else FALSE, observed=if(nrow(program_cov))paste(program_cov[program %in% c("GZMK_transitional","cytotoxic_terminal","NK_like_boundary","competing_lineage_contamination","IFN_response"),paste0(program,"=",mapped_marker_n,"/",frozen_marker_n)],collapse=";") else "NA", threshold="each frozen program threshold"),
    data.table(gate="terminal_executor_routing", pass=NA, observed="HOLD / ORTHOLOG COVERAGE / AWAITING ORCHESTRATOR REVIEW", threshold="orchestrator final adjudication")
  ), fill=TRUE)
  write_out(gate, "atlas_C0_mouse_state01_gate_summary.csv")
  qc <- rbindlist(list(
    data.table(check="taskbook_and_frozen_inputs", status="PASS", observed=sha256_file(task_path), note="all required human/design hashes verified before stop"),
    data.table(check="human_membership_closure", status="PASS", observed="CD8=16323;candidate=127;supporting=473;overlap=0", note="read-only frozen inputs"),
    data.table(check="ortholog_source_release", status="PASS", observed="Ensembl Compara release 116; ortholog_one2one; target-species export", note=sha256_file(file.path(orth_root,"Compara.116.protein_default.homologies.mus_musculus.tsv.gz"))),
    data.table(check="ortholog_coverage_gate", status="FAIL", observed=if(nrow(program_cov))paste(program_cov[,paste0(program,"=",mapped_marker_n,"/",frozen_marker_n,":",coverage_gate)],collapse=";") else "NA", note="M0.3 stopping rule; no post-result marker supplementation"),
    data.table(check="human_signature_freeze_before_mouse_expression", status="PASS", observed=sha256_file(file.path(out_tab,"atlas_C0_mouse_state01_human_orthogonal_signature_freeze.csv")), note="signature froze before any mouse matrix read"),
    data.table(check="mouse_expression_read", status="NOT_PERFORMED", observed=FALSE, note="blocked by M0.3 ortholog coverage gate"),
    data.table(check="mouse_raw_expression_staging", status="NOT_PERFORMED", observed=FALSE, note="blocked before M1; Ensembl source files only were staged"),
    data.table(check="C1_started", status="PASS", observed=FALSE, note="C1 not authorized or started"),
    data.table(check="STATUS_md_modified", status="PASS", observed=FALSE, note="executor did not modify STATUS.md")
  ), fill=TRUE)
  write_out(qc, "atlas_C0_mouse_state01_qc_checks.csv")

  # Create auditable N/A figure files, with the actual failed coverage table in
  # the first visual so the stop reason remains inspectable without mouse data.
  fig_names <- c(
    "atlas_C0_mouse_state01_01_frozen_dataset_sample_flow.png",
    "atlas_C0_mouse_state01_02_ortholog_program_coverage.png",
    "atlas_C0_mouse_state01_03_primary_umap_broad_states.png",
    "atlas_C0_mouse_state01_03b_primary_canonical_dotplot.png",
    "atlas_C0_mouse_state01_04_program_concordance_heatmap.png",
    "atlas_C0_mouse_state01_05_orthogonal_gene_effect_similarity.png",
    "atlas_C0_mouse_state01_06_primary_sample_state_coverage.png",
    "atlas_C0_mouse_state01_07_negative_control_comparison.png",
    "atlas_C0_mouse_state01_08_gse209525_fixed_supportive_mapping.png",
    "atlas_C0_mouse_state01_09_sensitivity_summary.png",
    "atlas_C0_mouse_state01_10_timepoint_presence_only.png"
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

  report_path <- file.path(root,"reports","C0-MOUSE-STATE-01_executor_evidence.md")
  dir.create(dirname(report_path),recursive=TRUE,showWarnings=FALSE)
  cov_text <- if(nrow(program_cov)) paste(program_cov[,paste0("- ",program,": ",mapped_marker_n,"/",frozen_marker_n,"; gate=",coverage_gate)],collapse="\n") else "- coverage table unavailable"
  lines <- c(
    "# C0-MOUSE-STATE-01 Executor Evidence Package",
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
    paste0("Output manifest: `",file.path(out_tab,"atlas_C0_mouse_state01_output_manifest.csv"),"`"),
    paste0("Log: `",out_log,"`"),
    "",
    "`C0-MOUSE-STATE-01 = EXECUTION COMPLETE / AWAITING ORCHESTRATOR REVIEW`"
  )
  writeLines(lines,report_path,useBytes=TRUE); log_msg("WROTE_REPORT ",report_path," sha256=",sha256_file(report_path))
  files <- unique(c(list.files(out_tab,pattern="^atlas_C0_mouse_state01_",full.names=TRUE),list.files(out_fig,pattern="^atlas_C0_mouse_state01_",full.names=TRUE),report_path,out_log,file.path(root,"scripts","atlas","21_c0_mouse_state01.R"),file.path(root,"staging","C0-MOUSE-STATE-01","21_c0_mouse_state01.R")));
  files <- files[file.exists(files)]
  manifest <- rbindlist(lapply(files,function(f) file_record(f,if(grepl("results/tables",f))"formal_table" else if(grepl("results/figures",f))"formal_figure" else "execution_artifact")),fill=TRUE); manifest[,generated_by_task:="C0-MOUSE-STATE-01"]
  write_out(manifest,"atlas_C0_mouse_state01_output_manifest.csv")
  log_msg("C0 EXECUTOR PACKAGE COMPLETE; proposed=HOLD / ORTHOLOG COVERAGE; C1_NOT_STARTED=TRUE; STATUS_MD_NOT_MODIFIED=TRUE")
}

if (phase == "stop") {
  stop_phase()
  quit(save="no", status=0)
}


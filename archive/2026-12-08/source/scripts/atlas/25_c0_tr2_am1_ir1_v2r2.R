#!/usr/bin/env Rscript

# C0-TR2-AM1-IR1 v2r2 — implementation-only repair of the random-gene null
# background and re-evaluation of the directly affected M3–M5 evidence.
#
# This wrapper executes the hash-verified AM1 implementation in a new output
# namespace.  It removes only the four unfrozen background filters identified
# in the IR1 taskbook, reuses the frozen AM1 label-null file, and adds an
# auditable background-flow/stratum gate before random sampling.

options(stringsAsFactors = FALSE, scipen = 999)

argv <- commandArgs(trailingOnly = TRUE)
get_arg <- function(key, default = NULL) {
  hit <- grep(paste0("^", key, "="), argv, value = TRUE)
  if (!length(hit)) return(default)
  sub(paste0("^", key, "="), "", hit[[1]])
}

root <- get_arg("--root", "/home/data/t130627/coronary_Tcell/atlas")
base_script <- get_arg("--base-script", file.path(root, "scripts", "atlas", "24_c0_tr2_am1.R"))
base_expected <- "b7d64e7802071fcf3a5502d24b122993aa97b9b17ec216f137ca996e6506e231"

sha256_file <- function(path) {
  if (!file.exists(path) || dir.exists(path)) return(NA_character_)
  z <- tryCatch(system2("sha256sum", path, stdout = TRUE, stderr = TRUE), error = function(e) character())
  if (!length(z)) return(NA_character_)
  z <- sub("\\s+.*$", "", z[[1]])
  z <- gsub("[^0-9A-Fa-f]", "", z)
  if (nchar(z) != 64L) return(NA_character_)
  tolower(z)
}

if (!identical(sha256_file(base_script), base_expected)) {
  stop("IR1_BASE_AM1_SCRIPT_HASH_CONFLICT")
}

src <- paste(readLines(base_script, warn = FALSE, encoding = "UTF-8"), collapse = "\n")

# New independent namespace and task identity.  The parent AM1 source remains
# read-only and is never overwritten.
src <- gsub("atlas_C0_tr2_am1_", "atlas_C0_tr2_am1_ir1_v2r2_", src, fixed = TRUE)
src <- gsub("C0-TR2-AM1", "C0-TR2-AM1-IR1-v2r2", src, fixed = TRUE)
src <- gsub("24_c0_tr2_am1.R", "25_c0_tr2_am1_ir1_v2r2.R", src, fixed = TRUE)

# IR1 frozen-input identities.
src <- gsub("04a73a69ed381506a788b373cfc8f1c3954944e8940734003e66b08bde8f7154",
            "8058fa1613b6c31d0d80fc2219c9d9627396623c6e8813d704c7d730d6f1067e", src, fixed = TRUE)
src <- gsub("178a2f9becdeaebfb45afe9f9f32154e5dc61a2d3a53dd0020533a3e979a4a5e",
            "3fa0a8e11a5d5ec5e685ac4af821f110ac0c395c3b7f9889c8b9f94ea1bffbc9", src, fixed = TRUE)
src <- gsub("d2c32e14322787d4b503d6bdf96e62c293a363832b8bdc0ac42a3d4ffaf0d79f",
            "0d16de08bf11a4d9700ff0a36774f20c460387351678a3a89c595fd75d89789b", src, fixed = TRUE)
src <- gsub("63529570224f0b39d54ac77baccc2ccd7eb01cf5c7b97151e645a8acd794cccb",
            "5f0551b9982a6b0b072721937aa4c2fff902e3597e39116d932d2b6b2fae571a", src, fixed = TRUE)
src <- gsub(
  'am1_freeze_report = stage_file("C0-TR2_orchestrator_adjudication_and_AM1_freeze.md")',
  'am1_freeze_report = stage_file("C0-TR2-AM1-IR1_hash_conflict_adjudication_and_refreeze.md")',
  src, fixed = TRUE)
src <- gsub(
  'am1_task_freeze = stage_file("atlas_C0_tr2_am1_ir1_v2r2_task_freeze_v1.csv")',
  'am1_task_freeze = stage_file("atlas_C0_tr2_am1_ir1_task_freeze_v2.csv")',
  src, fixed = TRUE)
src <- gsub(
  'am1_decision = stage_file("atlas_C0_tr2_orchestrator_decision_v1.csv")',
  'am1_decision = stage_file("atlas_C0_tr2_am1_ir1_hash_conflict_decision_v1.csv")',
  src, fixed = TRUE)
# The current status context retains the parent AM1 marker.  This is a
# read-only context check, not a status edit.
src <- gsub(
  'grepl("C0-TR2-AM1-IR1-v2r2", status_lines, fixed = TRUE)',
  'grepl("C0-TR2-AM1", status_lines, fixed = TRUE)',
  src, fixed = TRUE)

parent_am1_specs <- c(
  am1_taskbook = "stage_file(\"C0-TR2-AM1_parent_executor_task.md\")",
  am1_executor_report = "stage_file(\"C0-TR2-AM1_parent_executor_report.md\")",
  am1_output_manifest = "stage_file(\"atlas_C0_tr2_am1_parent_output_manifest.csv\")",
  am1_phaseA_gate = "stage_file(\"atlas_C0_tr2_am1_parent_phaseA_gate.csv\")",
  am1_signature_split = "stage_file(\"atlas_C0_tr2_am1_parent_signature_split.csv\")",
  am1_cell_scores = "stage_file(\"atlas_C0_tr2_am1_parent_cell_scores.csv\")",
  am1_label_null = "file.path(root, \"results\", \"tables\", \"atlas_C0_tr2_am1_label_permutation_null_replicates.csv\")",
  am1_program_standardization = "stage_file(\"atlas_C0_tr2_am1_parent_program_standardization.csv\")",
  am1_frozen_input_post = "stage_file(\"atlas_C0_tr2_am1_parent_frozen_input_post.csv\")",
  am1_sealed_log = "stage_file(\"C0-TR2-AM1_parent_log.sealed\")",
  am1_script = "file.path(root, \"scripts\", \"atlas\", \"24_c0_tr2_am1.R\")"
)
parent_am1_expected <- c(
  am1_taskbook = "04a73a69ed381506a788b373cfc8f1c3954944e8940734003e66b08bde8f7154",
  am1_executor_report = "ba96c206dee51eec62b130b8322f626f65b143930f7075c8e07a6125895caffd",
  am1_output_manifest = "d09f0bed5f62354c3a0534baa497ac1a2c4d0536854501df478518c007a3eb4b",
  am1_phaseA_gate = "53217deea9c0da41de9f0298f9378fd3051bc8fdc88e8eec7b28481ca9d4a959",
  am1_signature_split = "46a596182ff6f80db45e19a0f7be3e8c2bb1228ffafaab76c9ed2090ab3a102e",
  am1_cell_scores = "032fa4c0b9bbd2e6589890c63afe3719a90dd700fda96b1d9f993f9638c139cb",
  am1_label_null = "5952b2ac052fc3b115f158223a21b521c0692ccbca1d1b8774b0c1979eb8d2d0",
  am1_program_standardization = "010bb8527c0e2146981cb01f5cabb8f1e2b4a3d687822e19f10c009dbbe3e83a",
  am1_frozen_input_post = "5b6e3852fbf22927e9828d4738e0f3ce4a8bbb844a1eca4f602fa170d590a431",
  am1_sealed_log = "64e95dbddf7539f0ad6fb87e69bbbaaec2ec1077f430554d0b1f9dffda29082a",
  am1_script = "b7d64e7802071fcf3a5502d24b122993aa97b9b17ec216f137ca996e6506e231"
)

# The code below is injected into the hash-verified AM1 source before its
# continuation is evaluated.  It is deliberately explicit so the execution
# order is inspectable in the IR1 script itself.
ir1_parent_code <- c(
  "ir1_stop_reason <- NULL",
  "ir1_parent_am1_specs <- c(",
  paste0("  ", names(parent_am1_specs), " = ", unname(parent_am1_specs), collapse = ",\n"),
  ")",
  "ir1_parent_am1_expected <- c(",
  paste0("  ", names(parent_am1_expected), " = \"", unname(parent_am1_expected), "\"", collapse = ",\n"),
  ")",
  "ir1_parent_am1_pre <- rbindlist(lapply(names(ir1_parent_am1_specs), function(nm) {",
  "  z <- file_record(ir1_parent_am1_specs[[nm]], role = \"parent_AM1_frozen_artifact\", note = \"IR1 read-only preservation preflight\")",
  "  z[, `:=`(artifact = nm, expected_sha256 = unname(ir1_parent_am1_expected[[nm]]), hash_verified = exists && !is.na(sha256) && tolower(sha256) == tolower(unname(ir1_parent_am1_expected[[nm]])))]",
  "  z",
  "}), fill = TRUE)",
  "write_out(ir1_parent_am1_pre, \"atlas_C0_tr2_am1_ir1_v2r2_parent_am1_preservation_pre.csv\")",
  "ir1_sealed_row <- ir1_parent_am1_pre[artifact == \"am1_sealed_log\"]",
  "if (nrow(ir1_sealed_row) != 1L) stop(\"IR1_SEALED_LOG_RECONCILIATION_INPUT_MISSING\")",
  "ir1_hash_literal_reconciliation <- data.table(task_version = \"v2r2\", artifact = \"am1_sealed_log\", old_script_sha256 = \"295c68a145a3470e0bd247f0fc1221c840ba13098e239429d5228be8bcef2352\", old_script_expected_literal = \"64e95dbddf7539f0ad6fb87e69bbbaaec2ec1077f430554d0b1f9dffda29082\", new_script_sha256 = sha256_file(script_path), new_script_expected_literal = unname(ir1_parent_am1_expected[[\"am1_sealed_log\"]]), actual_file_sha256 = ir1_sealed_row$sha256[[1]], old_literal_matches_actual = identical(\"64e95dbddf7539f0ad6fb87e69bbbaaec2ec1077f430554d0b1f9dffda29082\", ir1_sealed_row$sha256[[1]]), new_literal_matches_actual = identical(unname(ir1_parent_am1_expected[[\"am1_sealed_log\"]]), ir1_sealed_row$sha256[[1]]), note = \"v2 provenance correction only; no scientific rule changed\")",
  "write_out(ir1_hash_literal_reconciliation, \"atlas_C0_tr2_am1_ir1_v2r2_hash_literal_reconciliation.csv\")",
  "ir1_parent_am1_conflict <- any(!ir1_parent_am1_pre$hash_verified)",
  "if (ir1_parent_am1_conflict) {",
  "  ir1_bad_parent <- paste(ir1_parent_am1_pre[hash_verified != TRUE, artifact], collapse = \";\")",
  "  ir1_conflict_qc <- rbindlist(list(",
  "    data.table(check = \"IR1_taskbook_hash\", status = ifelse(sha256_file(paths[[\"taskbook\"]]) == \"8058fa1613b6c31d0d80fc2219c9d9627396623c6e8813d704c7d730d6f1067e\", \"PASS\", \"FAIL\"), observed = sha256_file(paths[[\"taskbook\"]]), note = \"frozen IR1 v2 taskbook\"),",
  "    data.table(check = \"IR1_parent_AM1_hash_closure\", status = \"RETURN\", observed = ir1_bad_parent, note = \"parent hash recorded in frozen taskbook does not equal actual artifact hash\"),",
  "    data.table(check = \"IR1_parent_AM1_preservation\", status = \"HOLD\", observed = paste0(sum(ir1_parent_am1_pre$hash_verified), \"/\", nrow(ir1_parent_am1_pre)), note = \"analysis stopped before random-gene null\"),",
  "    data.table(check = \"IR1_C1_started\", status = \"PASS\", observed = \"FALSE\", note = \"executor boundary\"),",
  "    data.table(check = \"IR1_STATUS_modified\", status = \"PASS\", observed = \"FALSE\", note = \"executor did not edit STATUS.md\")",
  "  ), fill = TRUE)",
  "  write_out(ir1_conflict_qc, \"atlas_C0_tr2_am1_ir1_v2r2_qc_checks.csv\")",
  "  ir1_conflict_report <- c(\"# C0-TR2-AM1-IR1 v2r2 Executor Evidence Package\", \"\", \"- Executor status: `INPUT/IMPLEMENTATION CONFLICT / RETURN`\", \"- No random-gene null, M3, M4 or M5 analysis was executed.\", paste0(\"- Conflicting parent artifact(s): `\", ir1_bad_parent, \"`.\"), \"- The v2 taskbook expected parent hashes were used without override.\", \"- The hash-literal reconciliation table records the old script literal, corrected v2 script literal and actual file hash.\", \"- Partial preflight evidence and the active log are retained in the IR1 v2r2 attempt archive.\", \"- C1 was not started and STATUS.md was not modified.\", paste0(\"- Active log: `\", log_path, \"`\"))",
  "  write_text(ir1_conflict_report, report_path)",
  "  log_msg(\"C0_TR2_AM1_IR1 TERMINAL STATUS: INPUT/IMPLEMENTATION CONFLICT / RETURN; C1_NOT_STARTED=TRUE; STATUS_MODIFIED=FALSE\")",
  "  if (!file.copy(log_path, sealed_log_path, overwrite = FALSE)) stop(\"IR1_SEALED_LOG_COPY_FAILED\")",
  "  ir1_manifest_files <- unique(c(list.files(out_tab, pattern = \"^atlas_C0_tr2_am1_ir1_v2r2_\", full.names = TRUE), list.files(out_fig, pattern = \"^atlas_C0_tr2_am1_ir1_v2r2_\", full.names = TRUE), report_path, log_path, sealed_log_path, script_path, file.path(stage_human, basename(script_path))))",
  "  ir1_manifest_files <- ir1_manifest_files[file.exists(ir1_manifest_files) & normalizePath(ir1_manifest_files, mustWork = FALSE) != normalizePath(manifest_path, mustWork = FALSE)]",
  "  ir1_manifest <- rbindlist(lapply(ir1_manifest_files, function(f) file_record(f, if (grepl(\"results/tables\", f, fixed = TRUE)) \"formal_table\" else \"execution_artifact\")), fill = TRUE)",
  "  ir1_manifest[, `:=`(generated_by_task = \"C0-TR2-AM1-IR1-v2r2\", proposed_status = \"INPUT/IMPLEMENTATION CONFLICT / RETURN\")]",
  "  fwrite(ir1_manifest, manifest_path, na = \"NA\")",
  "  quit(save = \"no\", status = 0)",
  "}",
  "ir1_bg_extra_filter <- \" & resample_pass == TRUE & unit_concordance_pass == TRUE & gse_unit_coverage_pass == TRUE & finding_category == \\\"robust_working_unit_supported\\\"\"",
  "if (!grepl(ir1_bg_extra_filter, tail, fixed = TRUE)) stop(\"IR1_BACKGROUND_REPAIR_TARGET_NOT_FOUND\")",
  "tail <- gsub(ir1_bg_extra_filter, \"\", tail, fixed = TRUE)",
  "if (grepl(ir1_bg_extra_filter, tail, fixed = TRUE)) stop(\"IR1_EXTRA_BACKGROUND_FILTER_REMAINS\")"
)

ir1_label_lines <- c(
  "ir1_label_null_parent_path <- file.path(root, \"results\", \"tables\", \"atlas_C0_tr2_am1_label_permutation_null_replicates.csv\")",
  "ir1_label_null_parent_expected <- \"5952b2ac052fc3b115f158223a21b521c0692ccbca1d1b8774b0c1979eb8d2d0\"",
  "if (sha256_file(ir1_label_null_parent_path) != ir1_label_null_parent_expected) stop(\"IR1_LABEL_NULL_PARENT_HASH_CONFLICT\")",
  "ir1_label_null_parent <- fread(ir1_label_null_parent_path)",
  "if (nrow(ir1_label_null_parent) != 1000L || !all(c(\"replicate\", \"max_neighborhood_stat\", \"valid\") %in% names(ir1_label_null_parent)) || sum(as.logical(ir1_label_null_parent$valid), na.rm = TRUE) < 800L) stop(\"IR1_LABEL_NULL_PARENT_SHAPE_CONFLICT\")",
  "if (\"seed\" %in% names(ir1_label_null_parent) && any(as.integer(ir1_label_null_parent$seed) != 1101301L, na.rm = TRUE)) stop(\"IR1_LABEL_NULL_PARENT_SEED_CONFLICT\")",
  "ir1_label_null_reuse <- data.table(source_path = ir1_label_null_parent_path, source_sha256 = sha256_file(ir1_label_null_parent_path), reused = TRUE, requested = 1000L, valid = sum(as.logical(ir1_label_null_parent$valid), na.rm = TRUE), seed = 1101301L, note = \"parent AM1 label null reused; not redrawn\")",
  "write_out(ir1_label_null_reuse, \"atlas_C0_tr2_am1_ir1_v2r2_label_null_reuse_hash.csv\")",
  "label_null_A <- copy(ir1_label_null_parent)"
)

ir1_diag_lines <- c(
  "ir1_background_raw <- fread(paths[[\"b1_gene_effect\"]])",
  "if (!(\"selection_feature\" %in% names(ir1_background_raw))) stop(\"IR1_BACKGROUND_SELECTION_COLUMN_MISSING\")",
  "if (!(\"gene\" %in% names(ir1_background_raw) && \"median_effect\" %in% names(ir1_background_raw) && \"primary_direction\" %in% names(ir1_background_raw))) stop(\"IR1_BACKGROUND_REQUIRED_COLUMN_MISSING\")",
  "ir1_background_raw[, selection_feature := as.logical(selection_feature)]",
  "ir1_background_raw[, ir1_human_symbol := upper(as.character(gene))]",
  "ir1_background_raw[, ir1_effect := as.numeric(median_effect)]",
  "ir1_background_raw[, ir1_direction := tolower(as.character(primary_direction))]",
  "ir1_conf <- upper(c(\"MKI67\", \"TOP2A\", \"TYMS\", \"UBE2C\", \"STMN1\", \"BIRC5\", \"ISG15\", \"IFIT1\", \"IFIT3\", \"MX1\", \"OAS1\", \"OASL\", \"RSAD2\", \"IFI6\", \"FOS\", \"JUN\", \"JUNB\", \"DUSP1\", \"DUSP2\", \"HSPA1A\", \"HSPA1B\", \"DNAJB1\", \"HLA-DRA\", \"HLA-DRB1\", \"HLA-DPA1\", \"HLA-DPB1\"))",
  "ir1_sig_h <- upper(signature$human_symbol)",
  "ir1_sig_m <- upper(signature$mouse_symbol)",
  "if (!(\"homology_type\" %in% names(one2one))) stop(\"IR1_ORTHOLOG_HOMOLOGY_TYPE_MISSING\")",
  "ir1_map_i <- match(ir1_background_raw$ir1_human_symbol, upper(as.character(one2one$human_symbol)))",
  "ir1_map_mouse <- upper(as.character(one2one$mouse_symbol[ir1_map_i]))",
  "ir1_map_release <- upper(as.character(one2one$source_release[ir1_map_i]))",
  "ir1_map_type <- upper(as.character(one2one$homology_type[ir1_map_i]))",
  "ir1_background_raw[, ir1_mouse_symbol := ir1_map_mouse]",
  "ir1_background_raw[, ir1_base_pass := !is.na(selection_feature) & selection_feature == FALSE & is.finite(ir1_effect) & ir1_direction %in% c(\"up\", \"down\")]",
  "ir1_background_raw[, ir1_ortholog_pass := !is.na(ir1_map_i) & !is.na(ir1_mouse_symbol) & nzchar(ir1_mouse_symbol) & grepl(\"ENSEMBL COMPARA RELEASE 116\", ir1_map_release) & ir1_map_type == \"ORTHOLOG_ONE2ONE\"]",
  "ir1_background_raw[, ir1_human_signature_excluded := ir1_human_symbol %in% ir1_sig_h]",
  "ir1_background_raw[, ir1_mouse_signature_excluded := ir1_mouse_symbol %in% ir1_sig_m]",
  "ir1_background_raw[, ir1_mito_ribo_excluded := grepl(\"^(MT-|RPL|RPS)\", ir1_mouse_symbol)]",
  "ir1_background_raw[, ir1_confounder_excluded := ir1_human_symbol %in% ir1_conf]",
  "ir1_background_raw[, ir1_pre_unique_pass := ir1_base_pass & ir1_ortholog_pass & !ir1_human_signature_excluded & !ir1_mouse_signature_excluded & !ir1_mito_ribo_excluded & !ir1_confounder_excluded]",
  "ir1_background_raw[, ir1_mouse_duplicate := FALSE]",
  "ir1_background_raw[ir1_pre_unique_pass == TRUE, ir1_mouse_duplicate := duplicated(ir1_mouse_symbol)]",
  "ir1_background_raw[, ir1_final_eligible := ir1_pre_unique_pass & !ir1_mouse_duplicate]",
  "ir1_reason <- rep(\"ELIGIBLE\", nrow(ir1_background_raw))",
  "ir1_reason[is.na(ir1_background_raw$selection_feature)] <- \"selection_feature_missing\"",
  "ir1_reason[!ir1_background_raw$ir1_base_pass & !is.na(ir1_background_raw$selection_feature)] <- \"base_selection_effect_direction_filter\"",
  "ir1_reason[ir1_background_raw$ir1_base_pass & !ir1_background_raw$ir1_ortholog_pass] <- \"no_release116_one2one_mouse_mapping\"",
  "ir1_reason[ir1_background_raw$ir1_pre_unique_pass & ir1_background_raw$ir1_human_signature_excluded] <- \"human_signature_exclusion\"",
  "ir1_reason[ir1_background_raw$ir1_pre_unique_pass & ir1_background_raw$ir1_mouse_signature_excluded] <- \"mouse_signature_exclusion\"",
  "ir1_reason[ir1_background_raw$ir1_pre_unique_pass & ir1_background_raw$ir1_mito_ribo_excluded] <- \"mitochondrial_or_ribosomal_exclusion\"",
  "ir1_reason[ir1_background_raw$ir1_pre_unique_pass & ir1_background_raw$ir1_confounder_excluded] <- \"frozen_confounder_exclusion\"",
  "ir1_reason[ir1_background_raw$ir1_pre_unique_pass & ir1_background_raw$ir1_mouse_duplicate] <- \"duplicate_mouse_gene\"",
  "ir1_reason[ir1_background_raw$ir1_final_eligible == TRUE] <- \"ELIGIBLE\"",
  "ir1_background_raw[, ir1_exclusion_reason := ir1_reason]",
  "write_out(ir1_background_raw, \"atlas_C0_tr2_am1_ir1_v2r2_background_gene_eligibility.csv\")",
  "ir1_n <- nrow(ir1_background_raw)",
  "ir1_flow <- rbindlist(list(",
  "  data.table(flow_order = 1L, flow_step = \"input_total\", n_genes = ir1_n, rule = \"B1 frozen gene-effect input\"),",
  "  data.table(flow_order = 2L, flow_step = \"selection_feature_false\", n_genes = sum(!is.na(ir1_background_raw$selection_feature) & ir1_background_raw$selection_feature == FALSE), rule = \"selection_feature == FALSE\"),",
  "  data.table(flow_order = 3L, flow_step = \"finite_median_effect\", n_genes = sum(!is.na(ir1_background_raw$selection_feature) & ir1_background_raw$selection_feature == FALSE & is.finite(ir1_background_raw$ir1_effect)), rule = \"median_effect finite\"),",
  "  data.table(flow_order = 4L, flow_step = \"direction_up_or_down\", n_genes = sum(ir1_background_raw$ir1_base_pass), rule = \"primary_direction in up/down\"),",
  "  data.table(flow_order = 5L, flow_step = \"release116_one2one_mapped\", n_genes = sum(ir1_background_raw$ir1_base_pass & ir1_background_raw$ir1_ortholog_pass), rule = \"Ensembl Compara release 116 ortholog_one2one\"),",
  "  data.table(flow_order = 6L, flow_step = \"exclude_human_mouse_signature\", n_genes = sum(ir1_background_raw$ir1_base_pass & ir1_background_raw$ir1_ortholog_pass & !ir1_background_raw$ir1_human_signature_excluded & !ir1_background_raw$ir1_mouse_signature_excluded), rule = \"exclude frozen human/mouse target signature\"),",
  "  data.table(flow_order = 7L, flow_step = \"exclude_mito_ribo_confounder\", n_genes = sum(ir1_background_raw$ir1_base_pass & ir1_background_raw$ir1_ortholog_pass & !ir1_background_raw$ir1_human_signature_excluded & !ir1_background_raw$ir1_mouse_signature_excluded & !ir1_background_raw$ir1_mito_ribo_excluded & !ir1_background_raw$ir1_confounder_excluded), rule = \"exclude frozen mitochondrial/ribosomal/confounder genes\"),",
  "  data.table(flow_order = 8L, flow_step = \"mouse_symbol_unique\", n_genes = sum(ir1_background_raw$ir1_final_eligible), rule = \"mouse gene unique\")",
  "), fill = TRUE)",
  "ir1_flow[, fraction_of_input := n_genes / ir1_n]",
  "write_out(ir1_flow, \"atlas_C0_tr2_am1_ir1_v2r2_background_filter_flow.csv\")",
  "ir1_direction_summary <- ir1_background_raw[ir1_final_eligible == TRUE, .(available = .N), by = .(direction = ir1_direction)]",
  "setorder(ir1_direction_summary, direction)",
  "write_out(ir1_direction_summary, \"atlas_C0_tr2_am1_ir1_v2r2_background_direction_summary.csv\")",
  "ir1_targetA <- sigA[mouse_present == TRUE, .(direction = tolower(as.character(direction)), mouse_symbol = upper(as.character(mouse_symbol)))]",
  "ir1_targetA <- merge(ir1_targetA, expr_means[, .(mouse_symbol = upper(as.character(mouse_symbol)), expression_stratum)], by = \"mouse_symbol\", all.x = TRUE)",
  "if (anyNA(ir1_targetA$expression_stratum)) stop(\"IR1_TARGET_EXPRESSION_STRATUM_CONFLICT\")",
  "ir1_grid <- CJ(direction = c(\"up\", \"down\"), expression_stratum = 1:5, unique = TRUE)",
  "ir1_need <- ir1_targetA[, .(needed = .N), by = .(direction, expression_stratum)]",
  "ir1_avail <- background[, .(available = .N), by = .(direction, expression_stratum)]",
  "ir1_stratum_audit <- merge(ir1_grid, ir1_need, by = c(\"direction\", \"expression_stratum\"), all.x = TRUE)",
  "ir1_stratum_audit <- merge(ir1_stratum_audit, ir1_avail, by = c(\"direction\", \"expression_stratum\"), all.x = TRUE)",
  "ir1_stratum_audit[is.na(needed), needed := 0L]",
  "ir1_stratum_audit[is.na(available), available := 0L]",
  "ir1_stratum_audit[, enough := available >= needed]",
  "setorder(ir1_stratum_audit, direction, expression_stratum)",
  "write_out(ir1_stratum_audit, \"atlas_C0_tr2_am1_ir1_v2r2_direction_expression_stratum_availability.csv\")",
  "ir1_strata_pass <- nrow(ir1_stratum_audit) == 10L && all(ir1_stratum_audit$enough == TRUE)",
  "if (!ir1_strata_pass) { ir1_stop_reason <- \"HOLD — BOUNDED NULL INFEASIBILITY AFTER IMPLEMENTATION REPAIR\"; stop(\"IR1_STRATUM_INFEASIBILITY\") }"
)

parent_literal <- paste(deparse(ir1_parent_code), collapse = "")
label_literal <- paste(deparse(ir1_label_lines), collapse = "")
diag_literal <- paste(deparse(ir1_diag_lines), collapse = "")

needle <- "tryCatch({\n  # sys.source() expects"
pos <- regexpr(needle, src, fixed = TRUE)[1]
if (pos < 1L) stop("IR1_SOURCE_INJECTION_MARKER_MISSING")
injected <- paste0(
  "ir1_parent_code <- ", parent_literal, "\n",
  "eval(parse(text = paste(ir1_parent_code, collapse = \"\\n\")), envir = environment())\n",
  "ir1_label_lines <- ", label_literal, "\n",
  "ir1_label_code <- paste(ir1_label_lines, collapse = \"\\n\")\n",
  "ir1_label_marker <- \"label_null_A <- run_label_null(score_tbl$splitA_signed_score, primary_neigh, score_tbl$analysis_unit, 1000L, 1101301L)\"\n",
  "if (length(grep(ir1_label_marker, tail, fixed = TRUE)) != 1L) stop(\"IR1_LABEL_NULL_INJECTION_MARKER_MISSING\")\n",
  "tail <- sub(ir1_label_marker, paste0(ir1_label_code, \"\\n\", ir1_label_marker), tail, fixed = TRUE)\n",
  "ir1_diag_lines <- ", diag_literal, "\n",
  "ir1_diag_code <- paste(ir1_diag_lines, collapse = \"\\n\")\n",
  "ir1_diag_marker <- \"randomA <- build_random_assignments(sigA, background, 500L, 1101501L)\"\n",
  "if (length(grep(ir1_diag_marker, tail, fixed = TRUE)) != 1L) stop(\"IR1_BACKGROUND_DIAGNOSTIC_MARKER_MISSING\")\n",
  "tail <- sub(ir1_diag_marker, paste0(ir1_diag_code, \"\\n\", ir1_diag_marker), tail, fixed = TRUE)\n",
  "",
  substr(src, pos, nchar(src))
)
src <- paste0(substr(src, 1L, pos - 1L), injected)

# Replace the inherited AM1 report with an IR1-specific evidence report.  The
# post-audit is inserted before the inherited terminal log/manifest block so
# every new artifact is logged and included in the sealed manifest.
report_start_needle <- "\nreport_lines <- c("
report_end_needle <- "\nwrite_text(report_lines, report_path)"
report_start <- regexpr(report_start_needle, src, fixed = TRUE)[1]
report_end <- regexpr(report_end_needle, src, fixed = TRUE)[1]
if (report_start < 1L || report_end <= report_start) stop("IR1_REPORT_REPLACEMENT_MARKER_MISSING")

post_code <- paste(c(
  "ir1_parent_am1_post <- rbindlist(lapply(names(ir1_parent_am1_specs), function(nm) {",
  "  p <- ir1_parent_am1_specs[[nm]]",
  "  z <- file_record(p, role = \"parent_AM1_frozen_artifact\", note = \"IR1 read-only preservation postflight\")",
  "  pre <- ir1_parent_am1_pre[artifact == nm]",
  "  z[, `:=`(artifact = nm, expected_sha256 = unname(ir1_parent_am1_expected[[nm]]), pre_sha256 = pre$sha256[[1]], pre_post_same = !is.na(sha256) && identical(tolower(sha256), tolower(pre$sha256[[1]])), hash_verified = exists && !is.na(sha256) && tolower(sha256) == tolower(unname(ir1_parent_am1_expected[[nm]])))]",
  "  z",
  "}), fill = TRUE)",
  "write_out(ir1_parent_am1_post, \"atlas_C0_tr2_am1_ir1_v2r2_parent_am1_preservation.csv\")",
  "ir1_parent_preservation_pass <- nrow(ir1_parent_am1_post) == length(ir1_parent_am1_specs) && all(ir1_parent_am1_post$hash_verified == TRUE & ir1_parent_am1_post$pre_post_same == TRUE)",
  "ir1_random_valid <- if (exists(\"random_null_A\") && \"valid\" %in% names(random_null_A)) sum(as.logical(random_null_A$valid), na.rm = TRUE) else 0L",
  "ir1_random_requested <- 500L",
  "ir1_strata_pass_final <- exists(\"ir1_stratum_audit\") && nrow(ir1_stratum_audit) == 10L && all(ir1_stratum_audit$enough == TRUE)",
  "ir1_background_repair_pass <- exists(\"ir1_bg_extra_filter\") && !grepl(ir1_bg_extra_filter, tail, fixed = TRUE)",
  "ir1_label_reuse_pass <- exists(\"ir1_label_null_reuse\") && isTRUE(ir1_label_null_reuse$reused[[1]]) && identical(as.character(ir1_label_null_reuse$source_sha256[[1]]), \"5952b2ac052fc3b115f158223a21b521c0692ccbca1d1b8774b0c1979eb8d2d0\")",
  "ir1_random_evaluable <- ir1_random_valid >= 400L",
  "ir1_technical_status <- if (!is.null(tail_error) && identical(ir1_stop_reason, \"HOLD — BOUNDED NULL INFEASIBILITY AFTER IMPLEMENTATION REPAIR\")) \"HOLD — BOUNDED NULL INFEASIBILITY AFTER IMPLEMENTATION REPAIR\" else if (is.null(tail_error) && ir1_background_repair_pass && ir1_strata_pass_final && ir1_random_evaluable && ir1_parent_preservation_pass && ir1_label_reuse_pass) \"IR1 TECHNICAL PASS / SCIENTIFIC RESULT AWAITING ORCHESTRATOR REVIEW\" else if (is.null(tail_error) && ir1_background_repair_pass && ir1_strata_pass_final && !ir1_random_evaluable) \"HOLD — BOUNDED NULL INFEASIBILITY AFTER IMPLEMENTATION REPAIR\" else \"INPUT/IMPLEMENTATION CONFLICT / RETURN\"",
  "ir1_component_n <- if (exists(\"component_rank_obj\")) nrow(component_rank_obj) else NA_integer_",
  "ir1_represented_n <- if (exists(\"component_rank_obj\") && nrow(component_rank_obj) && \"representation_pass\" %in% names(component_rank_obj)) sum(component_rank_obj$representation_pass == TRUE, na.rm = TRUE) else 0L",
  "ir1_summary <- data.table(metric = c(\"technical_status\", \"background_final_n\", \"background_up_n\", \"background_down_n\", \"stratum_gate_pass\", \"random_gene_valid\", \"random_gene_requested\", \"random_gene_gate_pass\", \"label_null_reused\", \"parent_am1_preservation_pass\", \"component_n\", \"represented_component_n\", \"tail_error\", \"C1_started\"), value = c(ir1_technical_status, if (exists(\"background\")) nrow(background) else NA_integer_, if (exists(\"background\")) sum(background$direction == \"up\", na.rm = TRUE) else NA_integer_, if (exists(\"background\")) sum(background$direction == \"down\", na.rm = TRUE) else NA_integer_, as.character(ir1_strata_pass_final), as.character(ir1_random_valid), as.character(ir1_random_requested), as.character(ir1_random_evaluable), as.character(ir1_label_reuse_pass), as.character(ir1_parent_preservation_pass), as.character(ir1_component_n), as.character(ir1_represented_n), ifelse(is.null(tail_error), \"\", tail_error), \"FALSE\"))",
  "write_out(ir1_summary, \"atlas_C0_tr2_am1_ir1_v2r2_technical_summary.csv\")",
  "ir1_gate_extra <- rbindlist(list(",
  "  data.table(gate = \"IR1_background_filter_implementation\", pass = ir1_background_repair_pass, observed = ifelse(ir1_background_repair_pass, \"four extra filters removed from source tail\", \"extra filter remains or target missing\"), threshold = \"only frozen background eligibility rules\", status = ifelse(ir1_background_repair_pass, \"PASS\", \"RETURN\"), reason = \"implementation repair\"),",
  "  data.table(gate = \"IR1_direction_expression_stratum_availability\", pass = ir1_strata_pass_final, observed = if (exists(\"ir1_stratum_audit\")) paste(sum(ir1_stratum_audit$enough), \"/10\") else \"NOT_EVALUABLE\", threshold = \"all direction x expression strata available\", status = ifelse(ir1_strata_pass_final, \"PASS\", \"HOLD\"), reason = \"pre-sampling gate\"),",
  "  data.table(gate = \"IR1_random_gene_null\", pass = ir1_random_evaluable, observed = paste0(ir1_random_valid, \"/\", ir1_random_requested), threshold = \"valid>=400/500\", status = ifelse(ir1_random_evaluable, \"PASS\", \"HOLD\"), reason = \"corrected expression/direction matched null\"),",
  "  data.table(gate = \"IR1_label_null_reuse\", pass = ir1_label_reuse_pass, observed = ifelse(ir1_label_reuse_pass, \"parent 1000-replicate file reused\", \"not reused\"), threshold = \"parent hash verified; no redraw\", status = ifelse(ir1_label_reuse_pass, \"PASS\", \"RETURN\"), reason = \"frozen AM1 result reuse\"),",
  "  data.table(gate = \"IR1_parent_AM1_preservation\", pass = ir1_parent_preservation_pass, observed = paste0(sum(ir1_parent_am1_post$hash_verified & ir1_parent_am1_post$pre_post_same), \"/\", nrow(ir1_parent_am1_post)), threshold = \"all parent AM1 hashes unchanged\", status = ifelse(ir1_parent_preservation_pass, \"PASS\", \"RETURN\"), reason = \"read-only preservation\"),",
  "  data.table(gate = \"IR1_C1\", pass = FALSE, observed = \"NOT_STARTED\", threshold = \"DO NOT START\", status = \"PASS\", reason = \"executor boundary\")",
  "), fill = TRUE)",
  "ir1_gate_existing <- if (file.exists(file.path(out_tab, \"atlas_C0_tr2_am1_ir1_v2r2_gate_summary.csv\"))) fread(file.path(out_tab, \"atlas_C0_tr2_am1_ir1_v2r2_gate_summary.csv\")) else data.table()",
  "write_out(rbindlist(list(ir1_gate_existing, ir1_gate_extra), fill = TRUE), \"atlas_C0_tr2_am1_ir1_v2r2_gate_summary.csv\")",
  "ir1_qc_extra <- data.table(check = c(\"IR1_taskbook_hash\", \"IR1_base_script_hash\", \"IR1_background_repair\", \"IR1_stratum_pre_sampling_gate\", \"IR1_random_null_evaluable\", \"IR1_label_null_reuse\", \"IR1_parent_AM1_preservation\", \"IR1_C1_started\", \"IR1_STATUS_modified\"), status = c(ifelse(sha256_file(paths[[\"taskbook\"]]) == \"8058fa1613b6c31d0d80fc2219c9d9627396623c6e8813d704c7d730d6f1067e\", \"PASS\", \"FAIL\"), ifelse(sha256_file(base_script) == \"b7d64e7802071fcf3a5502d24b122993aa97b9b17ec216f137ca996e6506e231\", \"PASS\", \"FAIL\"), ifelse(ir1_background_repair_pass, \"PASS\", \"RETURN\"), ifelse(ir1_strata_pass_final, \"PASS\", \"HOLD\"), ifelse(ir1_random_evaluable, \"PASS\", \"HOLD\"), ifelse(ir1_label_reuse_pass, \"PASS\", \"RETURN\"), ifelse(ir1_parent_preservation_pass, \"PASS\", \"RETURN\"), \"PASS\", \"PASS\"), observed = c(sha256_file(paths[[\"taskbook\"]]), sha256_file(base_script), paste0(ir1_random_valid, \"/\", ir1_random_requested), if (exists(\"ir1_stratum_audit\")) paste(sum(ir1_stratum_audit$enough), \"/10\") else \"NOT_EVALUABLE\", paste0(ir1_random_valid, \"/\", ir1_random_requested), as.character(ir1_label_reuse_pass), paste0(sum(ir1_parent_am1_post$hash_verified & ir1_parent_am1_post$pre_post_same), \"/\", nrow(ir1_parent_am1_post)), \"FALSE\", \"FALSE\"), note = c(\"frozen IR1 v2 taskbook\", \"frozen AM1 base script\", \"only taskbook-allowed filters removed\", \"pre-sampling availability audit\", \"valid>=400\", \"parent AM1 label null hash reuse\", \"parent AM1 artifacts read-only\", \"prohibited\", \"executor did not edit STATUS.md\"))",
  "ir1_qc_existing <- if (file.exists(file.path(out_tab, \"atlas_C0_tr2_am1_ir1_v2r2_qc_checks.csv\"))) fread(file.path(out_tab, \"atlas_C0_tr2_am1_ir1_v2r2_qc_checks.csv\")) else data.table()",
  "write_out(rbindlist(list(ir1_qc_existing, ir1_qc_extra), fill = TRUE), \"atlas_C0_tr2_am1_ir1_v2r2_qc_checks.csv\")",
  "if (exists(\"ir1_stratum_audit\") && nrow(ir1_stratum_audit)) { p_bg <- ggplot(ir1_stratum_audit, aes(x = factor(expression_stratum), y = available, fill = direction)) + geom_col(position = \"dodge\") + geom_point(aes(y = needed), position = position_dodge(width = 0.9), shape = 4, size = 2) + theme_classic(base_size = 10) + labs(title = \"IR1 background availability by direction and expression stratum\", x = \"Mouse expression quintile\", y = \"Genes (bars=available; x=needed)\"); ggsave(file.path(out_fig, \"atlas_C0_tr2_am1_ir1_v2r2_background_stratum_availability.png\"), p_bg, width = 8, height = 5, dpi = 180) } else blank_png(file.path(out_fig, \"atlas_C0_tr2_am1_ir1_v2r2_background_stratum_availability.png\"), \"NOT EVALUABLE\", \"Stratum audit unavailable\")",
  "if (exists(\"random_null_A\") && nrow(random_null_A)) { p_null <- ggplot(random_null_A[is.finite(max_neighborhood_stat)], aes(x = max_neighborhood_stat)) + geom_histogram(bins = 30, fill = \"grey55\", color = \"white\") + theme_classic(base_size = 10) + labs(title = paste0(\"IR1 random-gene max-stat null (valid=\", ir1_random_valid, \"/\", ir1_random_requested, \")\"), x = \"Maximum local statistic\", y = \"Replicates\"); ggsave(file.path(out_fig, \"atlas_C0_tr2_am1_ir1_v2r2_random_gene_null.png\"), p_null, width = 8, height = 5, dpi = 180) } else blank_png(file.path(out_fig, \"atlas_C0_tr2_am1_ir1_v2r2_random_gene_null.png\"), \"NOT EVALUABLE\", \"No valid random-gene null replicates\")"
), collapse = "\n")

report_code <- paste(c(
  "report_lines <- c(",
  "  \"# C0-TR2-AM1-IR1 v2r2 Executor Evidence Package\", \"\",",
  "  \"- Task: `C0-TR2-AM1-IR1 v2r2 — Random-gene Null Background Implementation Repair and M3 Re-evaluation`\",",
  "  paste0(\"- Frozen IR1 taskbook SHA-256: `\", sha256_file(paths[[\"taskbook\"]]), \"`\"),",
  "  paste0(\"- Base AM1 script SHA-256: `\", sha256_file(base_script), \"`\"),",
  "  paste0(\"- IR1 technical status: `\", ir1_technical_status, \"`\"),",
  "  \"- Scientific interpretation remains with the orchestrator; no AM2 or C1 was authorized.\", \"\",",
  "  \"## Background implementation repair\",",
  "  paste0(\"- Corrected background final size: \", if (exists(\"background\")) nrow(background) else NA_integer_, \" genes; up=\", if (exists(\"background\")) sum(background$direction == \"up\", na.rm = TRUE) else NA_integer_, \"; down=\", if (exists(\"background\")) sum(background$direction == \"down\", na.rm = TRUE) else NA_integer_, \".\"),",
  "  \"- Eligibility used only the frozen selection/effect/direction, release-116 one-to-one, signature/confounder/mitochondrial/ribosomal exclusion and mouse-uniqueness rules.\",",
  "  \"- The four unfrozen AM1 filters were removed; no direction, expression-bin, seed, threshold or signature rule was changed.\",",
  "  \"- Parent AM1 0/500 random-gene result remains preserved as implementation-deviation evidence and was not reinterpreted.\", \"\",",
  "  \"## Null and affected M3–M5 evidence\",",
  "  paste0(\"- Direction × expression-stratum pre-sampling gate: \", if (exists(\"ir1_stratum_audit\")) paste(sum(ir1_stratum_audit$enough), \"/10\") else \"NOT_EVALUABLE\", \".\"),",
  "  paste0(\"- Corrected random-gene null: valid=\", ir1_random_valid, \"/\", ir1_random_requested, \"; evaluable gate=\", ir1_random_evaluable, \".\"),",
  "  paste0(\"- Frozen parent label-null reused by hash: \", ir1_label_reuse_pass, \"; no redraw.\"),",
  "  paste0(\"- Affected component count=\", ir1_component_n, \"; represented component count=\", ir1_represented_n, \". Subsequent M3–M5 results are reported only within the frozen downstream rules.\"),",
  "  \"- Any missing downstream component/validation evidence is method-bounded and is not a biological absence claim.\", \"\",",
  "  \"## Integrity and boundary\",",
  "  paste0(\"- Parent AM1 preservation: \", sum(ir1_parent_am1_post$hash_verified & ir1_parent_am1_post$pre_post_same), \"/\", nrow(ir1_parent_am1_post), \" artifacts unchanged.\"),",
  "  \"- Frozen taskbook, AM1 outputs, 1,390-cell universe, graphs, signature, thresholds and labels were not modified.\",",
  "  \"- C1 was not started; STATUS.md was not edited.\", \"\",",
  "  paste0(\"- Tables: `\", out_tab, \"`\"), paste0(\"- Figures: `\", out_fig, \"`\"),",
  "  paste0(\"- Active log: `\", log_path, \"`\"), paste0(\"- Sealed log: `\", sealed_log_path, \"`\"),",
  "  paste0(\"- Script: `\", script_path, \"`\"), paste0(\"- Output manifest: `\", manifest_path, \"`\")",
  ")"
), collapse = "\n")

replacement <- paste0("\n", post_code, "\n", report_code, "\nwrite_text(report_lines, report_path)")
src <- paste0(substr(src, 1L, report_start - 1L), replacement,
              substr(src, report_end + nchar(report_end_needle), nchar(src)))

parsed <- tryCatch(parse(text = src, keep.source = FALSE), error = function(e) stop("IR1_GENERATED_SOURCE_PARSE_ERROR: ", conditionMessage(e)))
eval(parsed, envir = new.env(parent = globalenv()))



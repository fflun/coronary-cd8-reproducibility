#!/usr/bin/env Rscript

options(stringsAsFactors = FALSE, scipen = 999)
argv <- commandArgs(trailingOnly = TRUE)
get_arg <- function(key, default = NULL) {
  hit <- grep(paste0("^", key, "="), argv, value = TRUE)
  if (!length(hit)) return(default)
  sub(paste0("^", key, "="), "", hit[[1]])
}

phase <- get_arg("--phase", "execute")
root <- get_arg("--root", "/home/data/t130627/coronary_Tcell/atlas")
if (!identical(phase, "execute")) stop("C0-SIGNATURE-TR1 only supports --phase=execute")
if (!requireNamespace("data.table", quietly = TRUE)) stop("data.table is required")
suppressPackageStartupMessages(library(data.table))

out_tab <- file.path(root, "results", "tables")
out_log <- file.path(root, "logs", "C0-SIGNATURE-TR1.log")
report_path <- file.path(root, "reports", "C0-SIGNATURE-TR1_executor_evidence.md")
stage <- file.path(root, "staging", "C0-SIGNATURE-TR1", "input")
raw_orth_root <- file.path(dirname(root), "data", "raw", "C0_mouse", "ortholog", "Ensembl_Compara_release_116")
dir.create(out_tab, recursive = TRUE, showWarnings = FALSE)
dir.create(dirname(out_log), recursive = TRUE, showWarnings = FALSE)
dir.create(dirname(report_path), recursive = TRUE, showWarnings = FALSE)

log_msg <- function(...) {
  msg <- paste0(format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z"), " | ", paste(..., collapse = ""))
  cat(msg, "\n")
  cat(msg, "\n", file = out_log, append = TRUE)
}

sha256_file <- function(path) {
  if (!file.exists(path)) return(NA_character_)
  if (.Platform$OS.type == "windows") {
    x <- tryCatch(system2("certutil", c("-hashfile", shQuote(path), "SHA256"), stdout = TRUE, stderr = TRUE), error = function(e) character())
    if (length(x) >= 2L) return(tolower(gsub("[^0-9a-fA-F]", "", x[[2]])))
  }
  x <- tryCatch(system2("sha256sum", shQuote(path), stdout = TRUE, stderr = TRUE), error = function(e) character())
  if (!length(x)) return(NA_character_)
  sub("\\s+.*$", "", x[[1]])
}

clean_id <- function(x) sub("\\.[0-9]+$", "", as.character(x))
upper <- function(x) toupper(trimws(as.character(x)))
collapse_unique <- function(x) {
  x <- as.character(x)
  x <- x[!is.na(x) & nzchar(x)]
  if (!length(x)) return("")
  paste(unique(x), collapse = ";")
}
collapse_sorted <- function(x) {
  x <- as.character(x)
  x <- sort(unique(x[!is.na(x) & nzchar(x)]))
  if (!length(x)) return("")
  paste(x, collapse = ";")
}
collapse_ordered <- function(x) {
  x <- as.character(x)
  x <- x[!is.na(x) & nzchar(x)]
  if (!length(x)) return("")
  paste(unique(x), collapse = ";")
}
as_bool <- function(x) {
  if (is.logical(x)) return(x)
  tolower(trimws(as.character(x))) %in% c("true", "1", "yes", "pass", "passed")
}
safe_file_info <- function(path) {
  fi <- if (file.exists(path)) file.info(path) else NULL
  list(exists = file.exists(path), bytes = if (!is.null(fi)) as.numeric(fi$size) else NA_real_, sha256 = sha256_file(path))
}
file_record <- function(path, role = NA_character_, expected_sha256 = NA_character_, note = NA_character_) {
  fi <- safe_file_info(path)
  data.table(path = path, role = role, exists = fi$exists, bytes = fi$bytes, sha256 = fi$sha256,
             expected_sha256 = expected_sha256, hash_verified = if (is.na(expected_sha256)) fi$exists else identical(tolower(fi$sha256), tolower(expected_sha256)),
             retrieved_at = if (fi$exists) format(file.info(path)$mtime, "%Y-%m-%d %H:%M:%S %Z") else NA_character_, note = note)
}
write_out <- function(x, name, do_log = TRUE) {
  path <- file.path(out_tab, name)
  fwrite(x, path, na = "NA")
  if (do_log) log_msg("WROTE_TABLE ", path, " rows=", nrow(x), " sha256=", sha256_file(path))
  path
}

expected <- c(
  tr1_taskbook = "3377d6b004e11bd5f9518c4a2af6fe5c24c5846226fdf5a62b10ec1a7ad38efe",
  tr1_task_freeze = "901985954ba0920e01843425aed4fa4269b59708594fff91ba98d8e6730fb2fb",
  adjudication = "1ee52562232c215a75b1237af24d119ceba8e90cf0140e19b1a713a228c8df30",
  original_design = "5b22d1f73b2ab8c4fe31d5db551382dc551a5938e077a102cf2dbb782fcdf513",
  original_taskbook = "0847cd9802b8bfd1332900a6b4d4793d47b0d64a5621b6d0db6052af0205de2d",
  original_report = "253e9a587cfdb2f55534cbf088cf33302bc4180d54a32f0d70871e3a784a567b",
  human_program_freeze = "93b0653f86a772a303e74046ccea06e98788762d0b42681bc236cb0085d0904b",
  design_freeze = "6e900b7d619eecadc4d1dbbca6921a6f2978749f32d99da25b71727229166276",
  one2one_table = "6acd68704f75072b709c079654c7f77cb62087cabf8a3afbc426b9f94604c3c9",
  source_manifest = "57aa43a49a6586bf7ec7b253bf8b9bf007391866379f2c8f7a720e2643277d6b",
  original_program_coverage = "2630453d6a966c24ada8f7fc4e77e19d298b6b68bdc9a06e0e443b1c82352c0f",
  human_signature = "bb8e9336b8bc82b68a4f5c135ed9340356417b9b0bef5dfb091cc803b0f62d49",
  marker_audit = "bf7cd6ba7ad3c6b7a8ba6b7a8d498e93979f37fa92c59282fda0a9664d395261",
  target_summary = "1cbdcc15ef13e4d5e2895c5e9d708722aba94fd615841f294d9bd33580e62c31",
  target_status = "bf06b3ecb0ed3c21a5ff2fe5e3b0ba978b3dbcd2cdd4bc0a046e44a0e43da571",
  target_freeze = "5ec2a3e02175a11a8b995ebb048532964a104843b8143274b622518bc3a527e1",
  b1_gene_effect = "d7e55169240761d3b4430a61bdd3cad20cbd48ad15742c626cc67db66ed87437",
  b1_program_effect = "1378ed43fdf0542bfbecd509ad28f012273752e666c6fc802013752aa95f7143",
  b1_program_definitions = "bd342619866251a8f54c72773141e449f9719793016cb0ca55794079fff02293",
  b1_tr1 = "ccbbdb611ebc12056cc589177a4a12fc7c15101c70b6e4613c92bb51b88f54cd",
  b1_final = "98901bbe0b48363d8a5eefbd3b5e527801162ac9c3adff6ab2bc37eda9c26f51",
  ortholog_export = "5ebd0a7bd141840da13d3d4275ae7050d82e894674cb418f30d5570321bf1e0d",
  human_gtf = "ed992f0eac7197d9627bda618f8f831ba355c95bd5d0796af785387d462828b6",
  mouse_gtf = "5c29fd9e3157cf40fdbbf76ab25bfe7f79aa61313e0b672664ddb0cb251c02e1"
)

in_paths <- c(
  tr1_taskbook = file.path(stage, "C0-SIGNATURE-TR1_executor_task.md"),
  tr1_task_freeze = file.path(stage, "atlas_C0_signature_tr1_task_freeze_v1.csv"),
  adjudication = file.path(stage, "C0-M0.3_orchestrator_adjudication_and_SIGNATURE-TR1_freeze.md"),
  original_design = file.path(stage, "C0-MOUSE-HOMOLOGY-01_design_and_freeze.md"),
  original_taskbook = file.path(stage, "C0-MOUSE-HOMOLOGY-01_executor_task.md"),
  original_report = file.path(stage, "C0-MOUSE-HOMOLOGY-01_executor_evidence.md"),
  human_program_freeze = file.path(stage, "atlas_C0_human_program_freeze_v1.csv"),
  design_freeze = file.path(stage, "atlas_C0_design_freeze_v1.csv"),
  one2one_table = file.path(stage, "atlas_C0_mouse_homology01_ortholog_one2one.csv"),
  source_manifest = file.path(stage, "atlas_C0_mouse_homology01_ortholog_source_manifest.csv"),
  original_program_coverage = file.path(stage, "atlas_C0_mouse_homology01_program_ortholog_coverage.csv"),
  human_signature = file.path(stage, "atlas_C0_mouse_homology01_human_orthogonal_signature_freeze.csv"),
  marker_audit = file.path(stage, "atlas_C0_M0_3_marker_level_ortholog_audit_v1.csv"),
  target_summary = file.path(stage, "atlas_CD8_target01_proposed_freeze_summary.csv"),
  target_status = file.path(stage, "atlas_CD8_target01_cell_proposed_status.csv"),
  target_freeze = file.path(stage, "atlas_CD8_target01_orchestrator_freeze_v1.csv"),
  b1_gene_effect = file.path(stage, "atlas_CD8_B1_function01_gene_effect_summary.csv"),
  b1_program_effect = file.path(stage, "atlas_CD8_B1_function01_program_effect_summary.csv"),
  b1_program_definitions = file.path(stage, "atlas_CD8_B1_function01_program_definitions.csv"),
  b1_tr1 = file.path(stage, "atlas_CD8_B1_match_tr1_orthogonal_direction_stability.csv"),
  b1_final = file.path(stage, "atlas_CD8_B1_final_orchestrator_decision_v1.csv"),
  original_c0_log = file.path(root, "logs", "C0-MOUSE-HOMOLOGY-01.log"),
  ortholog_export = file.path(raw_orth_root, "Compara.116.protein_default.homologies.mus_musculus.tsv.gz"),
  human_gtf = file.path(raw_orth_root, "Homo_sapiens.GRCh38.116.gtf.gz"),
  mouse_gtf = file.path(raw_orth_root, "Mus_musculus.GRCm39.116.gtf.gz")
)

input_roles <- c(
  tr1_taskbook = "TR1_frozen_taskbook", tr1_task_freeze = "TR1_frozen_task_freeze", adjudication = "orchestrator_adjudication",
  original_design = "C0_frozen_design", original_taskbook = "C0_frozen_taskbook", original_report = "C0_executor_report",
  human_program_freeze = "frozen_human_programs", design_freeze = "C0_design_freeze", one2one_table = "C0_normalized_one2one",
  source_manifest = "C0_ortholog_source_manifest", original_program_coverage = "C0_original_coverage", human_signature = "C0_frozen_45_gene_signature",
  marker_audit = "C0_frozen_marker_audit", target_summary = "frozen_target_summary", target_status = "frozen_target_cell_status",
  target_freeze = "frozen_target_membership", b1_gene_effect = "frozen_B1_gene_effect", b1_program_effect = "frozen_B1_program_effect",
  b1_program_definitions = "frozen_B1_program_definitions", b1_tr1 = "frozen_B1_TR1", b1_final = "frozen_B1_final_decision",
  original_c0_log = "C0_execution_audit_log", ortholog_export = "Ensembl_Compara_release116_target_export", human_gtf = "Ensembl_release116_human_GTF", mouse_gtf = "Ensembl_release116_mouse_GTF"
)
source_urls <- c(
  ortholog_export = "https://ftp.ensembl.org/pub/release-116/tsv/ensembl-compara/homologies/mus_musculus/Compara.116.protein_default.homologies.tsv.gz",
  human_gtf = "https://ftp.ensembl.org/pub/release-116/gtf/homo_sapiens/Homo_sapiens.GRCh38.116.gtf.gz",
  mouse_gtf = "https://ftp.ensembl.org/pub/release-116/gtf/mus_musculus/Mus_musculus.GRCm39.116.gtf.gz"
)

log_msg("C0-SIGNATURE-TR1 START; mouse_expression_read=FALSE; downstream_restore=FALSE")
if (any(grepl("GSE210719|GSE209525|GSE97310|GSE154817", in_paths))) stop("Unexpected mouse expression path in TR1 input set")

hash_records <- rbindlist(lapply(names(in_paths), function(nm) {
  exp <- if (nm %in% names(expected)) unname(expected[[nm]]) else NA_character_
  rec <- file_record(in_paths[[nm]], input_roles[[nm]], exp,
                     if (nm == "original_c0_log") "read only for historical C0 analysis-start and mouse-read counters" else NA_character_)
  rec[, input_name := nm]
  rec[, source_url := if (nm %in% names(source_urls)) unname(source_urls[[nm]]) else NA_character_]
  rec
}), fill = TRUE)
if (any(!hash_records$exists)) stop("Missing TR1 input: ", paste(hash_records[!exists, input_name], collapse = ","))
if (any(!hash_records$hash_verified)) stop("TR1 input hash conflict: ", paste(hash_records[!hash_verified, input_name], collapse = ","))
log_msg("TR1-M0 input hash closure PASS; inputs=", nrow(hash_records), "; no mouse expression path staged")

read_gtf_gene_map <- function(path, species) {
  cmd <- sprintf("gzip -cd %s | awk -F '\\t' '$3==\"gene\" {gid=\"\"; gname=\"\"; if (match($9,/gene_id \"[^\"]+\"/)) gid=substr($9,RSTART+9,RLENGTH-10); if (match($9,/gene_name \"[^\"]+\"/)) gname=substr($9,RSTART+11,RLENGTH-12); if (gid!=\"\" && gname!=\"\") print gid\"\\t\"gname}'", shQuote(path))
  x <- fread(cmd = cmd, sep = "\t", header = FALSE, col.names = c("gene_id", "gene_symbol"), quote = "")
  x[, gene_id := clean_id(gene_id)]
  x[, gene_symbol := trimws(as.character(gene_symbol))]
  x[, gene_symbol_upper := upper(gene_symbol)]
  x[, species := species]
  unique(x[gene_symbol != "", .(gene_id, gene_symbol, gene_symbol_upper, species)])
}

programs <- fread(in_paths[["human_program_freeze"]])
if (!all(c("program", "human_markers", "evidence_role", "expected_mouse_compatibility", "selection_relationship") %in% names(programs))) stop("Program freeze schema conflict")
marker_rows <- rbindlist(lapply(seq_len(nrow(programs)), function(i) {
  p <- programs[i]
  mm <- unlist(strsplit(as.character(p$human_markers), ";", fixed = TRUE))
  data.table(program_order = i, program = p$program, evidence_role = p$evidence_role,
             expected_mouse_compatibility = p$expected_mouse_compatibility,
             selection_relationship = p$selection_relationship, human_marker = mm)
}), fill = TRUE)
marker_rows[, marker_order := seq_len(.N), by = program]
marker_rows[, human_marker_upper := upper(human_marker)]
marker_rows[, occurrence_key := paste(program, marker_order, human_marker_upper, sep = "|")]
marker_universe <- sort(unique(marker_rows$human_marker_upper))
if (anyDuplicated(marker_rows$occurrence_key)) stop("Duplicate program-marker occurrence in frozen marker universe")

definitions <- fread(in_paths[["b1_program_definitions"]])
if (!all(c("program", "marker", "marker_role", "available_in_RNA", "selection_related_program", "selection_feature", "orthogonal_program", "program_description", "score_rule", "missing_reason") %in% names(definitions))) stop("Frozen B1 program-definition schema conflict")
definitions[, human_marker_upper := upper(marker)]
definitions[, definition_key := paste(program, human_marker_upper, sep = "|")]
if (anyDuplicated(definitions$definition_key)) stop("Duplicate frozen program-definition key")
definition_cols <- c("program", "human_marker_upper", "marker_role", "available_in_RNA", "selection_related_program", "selection_feature", "orthogonal_program", "program_description", "score_rule", "missing_reason")
marker_rows <- merge(marker_rows, definitions[, ..definition_cols], by = c("program", "human_marker_upper"), all.x = TRUE, sort = FALSE)
marker_rows[, available_in_RNA := as_bool(available_in_RNA)]
marker_rows[, selection_related_program := as_bool(selection_related_program)]
marker_rows[, selection_feature := as_bool(selection_feature)]
marker_rows[, orthogonal_program := as_bool(orthogonal_program)]
definition_join_ok <- nrow(marker_rows) == 97L && all(!is.na(marker_rows$marker_role)) && all(!is.na(marker_rows$available_in_RNA)) && all(!is.na(marker_rows$selection_feature)) && all(!is.na(marker_rows$orthogonal_program))
if (!definition_join_ok) stop("Frozen B1 program-definition join loss")

signature <- fread(in_paths[["human_signature"]])
if (nrow(signature) != 45L) stop("Frozen signature row count changed: ", nrow(signature))
signature[, signature_marker := ifelse(!is.na(human_symbol) & nzchar(human_symbol), human_symbol, gene)]
signature[, human_marker_upper := upper(signature_marker)]
if (anyDuplicated(signature$human_marker_upper)) stop("Frozen signature contains duplicate marker symbols")
signature_info <- signature[, .(
  signature_membership = TRUE, signature_human_gene_id = human_gene_id, signature_gene = gene,
  signature_direction = direction, signature_rank = signature_rank, signature_primary_direction = primary_direction,
  signature_selection_feature = selection_feature, signature_finding_category = finding_category,
  signature_selection_exclusion_effect = selection_exclusion_effect,
  signature_unit_direction_concordance = unit_direction_concordance,
  signature_depth_covariate_effect = depth_covariate_effect,
  signature_resample_pass = resample_pass, signature_unit_concordance_pass = unit_concordance_pass,
  signature_gse_unit_coverage_pass = gse_unit_coverage_pass
), by = human_marker_upper]

human_map <- read_gtf_gene_map(in_paths[["human_gtf"]], "homo_sapiens")
mouse_map <- read_gtf_gene_map(in_paths[["mouse_gtf"]], "mus_musculus")
hm <- human_map[gene_symbol_upper %in% marker_universe, .(human_marker_upper = gene_symbol_upper, human_gene_id = gene_id, human_symbol_from_gtf = gene_symbol)]
hm_counts <- hm[, .(human_id_n = uniqueN(human_gene_id)), by = human_marker_upper]
if (any(hm_counts$human_id_n != 1L) || nrow(hm) != length(marker_universe)) stop("Human marker-to-GTF join conflict or loss")
marker_rows <- merge(marker_rows, hm, by = "human_marker_upper", all.x = TRUE, sort = FALSE)
marker_rows <- merge(marker_rows, signature_info, by = "human_marker_upper", all.x = TRUE, sort = FALSE)
marker_rows[is.na(signature_membership), signature_membership := FALSE]
setorder(marker_rows, program_order, marker_order)

log_msg("TR1-M1 marker universe: occurrences=", nrow(marker_rows), "; unique_markers=", uniqueN(marker_rows$human_marker_upper), "; frozen_signature=", nrow(signature))

relation_cmd <- sprintf("gzip -cd %s | awk -F '\\t' 'NR==1 || ($3==\"mus_musculus\" && $8==\"homo_sapiens\" && ($5==\"ortholog_one2one\" || $5==\"ortholog_one2many\" || $5==\"ortholog_many2many\"))'", shQuote(in_paths[["ortholog_export"]]))
hom <- fread(cmd = relation_cmd, sep = "\t", header = TRUE, quote = "", na.strings = c("NULL", "NA"))
required_hom_cols <- c("gene_stable_id", "species", "homology_type", "homology_gene_stable_id", "homology_species")
if (!all(required_hom_cols %in% names(hom))) stop("Compara schema conflict")
hom[, mouse_gene_id := clean_id(gene_stable_id)]
hom[, human_gene_id := clean_id(homology_gene_stable_id)]
hom <- hom[human_gene_id %in% hm$human_gene_id]
mouse_map_for_join <- mouse_map[, .(mouse_gene_id = gene_id, mouse_symbol = gene_symbol, mouse_symbol_upper = gene_symbol_upper)]
hom <- merge(hom, mouse_map_for_join, by = "mouse_gene_id", all.x = TRUE, sort = FALSE)
hom <- unique(hom[, .(human_gene_id, mouse_gene_id, mouse_symbol, mouse_symbol_upper, homology_type, homology_species)])

one <- fread(in_paths[["one2one_table"]])
if (!all(c("human_gene_id", "human_symbol", "mouse_gene_id", "mouse_symbol", "homology_type", "source_release") %in% names(one))) stop("Normalized one-to-one schema conflict")
one[, human_gene_id := clean_id(human_gene_id)]
one[, mouse_gene_id := clean_id(mouse_gene_id)]
one_marker <- one[human_gene_id %in% hm$human_gene_id]

rel_summary <- hom[, .(
  source_relation_types = collapse_sorted(homology_type),
  source_relation_rows = .N,
  n_one2one_rows = sum(homology_type == "ortholog_one2one"),
  n_one2many_rows = sum(homology_type == "ortholog_one2many"),
  n_many2many_rows = sum(homology_type == "ortholog_many2many"),
  one2one_target_ids = collapse_sorted(mouse_gene_id[homology_type == "ortholog_one2one"]),
  one2one_target_symbols = collapse_sorted(mouse_symbol[homology_type == "ortholog_one2one"]),
  supportive_target_ids = collapse_sorted(mouse_gene_id[homology_type %in% c("ortholog_one2many", "ortholog_many2many")]),
  supportive_target_symbols = collapse_sorted(mouse_symbol[homology_type %in% c("ortholog_one2many", "ortholog_many2many")]),
  all_target_ids = collapse_sorted(mouse_gene_id),
  all_target_symbols = collapse_sorted(mouse_symbol),
  target_symbol_missing_n = sum(is.na(mouse_symbol) | !nzchar(mouse_symbol))
), by = human_gene_id]

one_summary <- one_marker[, .(
  normalized_one2one_target_ids = collapse_sorted(mouse_gene_id),
  normalized_one2one_target_symbols = collapse_sorted(mouse_symbol)
), by = human_gene_id]

marker_summary <- merge(hm, rel_summary, by = "human_gene_id", all.x = TRUE, sort = FALSE)
marker_summary <- merge(marker_summary, one_summary, by = "human_gene_id", all.x = TRUE, sort = FALSE)
for (cc in c("source_relation_types", "one2one_target_ids", "one2one_target_symbols", "supportive_target_ids", "supportive_target_symbols", "all_target_ids", "all_target_symbols", "normalized_one2one_target_ids", "normalized_one2one_target_symbols")) marker_summary[is.na(get(cc)), (cc) := ""]
for (cc in c("source_relation_rows", "n_one2one_rows", "n_one2many_rows", "n_many2many_rows", "target_symbol_missing_n")) marker_summary[is.na(get(cc)), (cc) := 0L]
marker_summary[, relation_class := fifelse(n_one2one_rows > 0, "ortholog_one2one", fifelse(n_one2many_rows > 0, "ortholog_one2many", fifelse(n_many2many_rows > 0, "ortholog_many2many", "no_Compara_protein_default_mouse_ortholog")))]
marker_summary[, normalized_core_pair_match := ifelse(relation_class == "ortholog_one2one", one2one_target_ids == normalized_one2one_target_ids & one2one_target_symbols == normalized_one2one_target_symbols, normalized_one2one_target_ids == "")]
marker_summary[, orthology_evidence_class := fifelse(relation_class == "ortholog_one2one", "confirmatory_one_to_one_conserved_core", fifelse(relation_class %in% c("ortholog_one2many", "ortholog_many2many"), "non_one_to_one_supportive_family_context", "no_ortholog_exclusion"))]
marker_summary[, confirmatory_core := relation_class == "ortholog_one2one" & normalized_core_pair_match]
marker_summary[, supportive_family_context := relation_class %in% c("ortholog_one2many", "ortholog_many2many")]
marker_summary[, no_ortholog_excluded := relation_class == "no_Compara_protein_default_mouse_ortholog"]

qc_programs <- c("T_CD8_identity", "NK_like_boundary", "competing_lineage_contamination", "cycling", "IFN_response", "immediate_early_stress", "activation_HLAII")
marker_rows <- merge(marker_rows, marker_summary[, .(human_marker_upper, relation_class, source_relation_types, source_relation_rows,
  n_one2one_rows, n_one2many_rows, n_many2many_rows, one2one_target_ids, one2one_target_symbols, supportive_target_ids,
  supportive_target_symbols, all_target_ids, all_target_symbols, target_symbol_missing_n, normalized_one2one_target_ids,
  normalized_one2one_target_symbols, normalized_core_pair_match, orthology_evidence_class, confirmatory_core,
  supportive_family_context, no_ortholog_excluded)], by = "human_marker_upper", all.x = TRUE, sort = FALSE)
marker_rows[, within_mouse_qc_only := program %in% qc_programs]
marker_rows[, within_mouse_qc_reason := fifelse(within_mouse_qc_only,
  "Pre-expression lineage/state/confounder QC route; not target-positive identity evidence", "")]
marker_rows[, primary_cross_species_route := fifelse(confirmatory_core, "confirmatory_one2one_core", fifelse(supportive_family_context, "non_one2one_supportive_only", "no_Compara_ortholog_excluded_from_cross_species_score"))]
marker_rows[, route_reason := fifelse(confirmatory_core, "Release-116 ortholog_one2one and exact normalized one-to-one traceability",
  fifelse(supportive_family_context, "Release-116 one-to-many or many-to-many relation; family context only",
    "No qualifying release-116 protein-default mouse ortholog; excluded without symbol guessing"))]
marker_rows[, program_marker_index := paste(program_order, marker_order, sep = ".")]
setorder(marker_rows, program_order, marker_order)

marker_route_out <- marker_rows[, .(
  program_order, program, marker_order, program_marker_index, human_marker, human_marker_upper, human_gene_id, human_symbol_from_gtf,
  evidence_role, expected_mouse_compatibility, selection_relationship, marker_role, available_in_RNA, selection_related_program, selection_feature, orthogonal_program, program_description, score_rule, missing_reason,
  signature_membership, signature_human_gene_id, signature_gene,
  signature_direction, signature_rank, signature_primary_direction, signature_selection_feature, signature_finding_category,
  signature_selection_exclusion_effect, signature_unit_direction_concordance, signature_depth_covariate_effect,
  signature_resample_pass, signature_unit_concordance_pass, signature_gse_unit_coverage_pass, relation_class,
  orthology_evidence_class, primary_cross_species_route, confirmatory_core, supportive_family_context, no_ortholog_excluded,
  source_relation_types, source_relation_rows, n_one2one_rows, n_one2many_rows, n_many2many_rows, one2one_target_ids,
  one2one_target_symbols, supportive_target_ids, supportive_target_symbols, all_target_ids, all_target_symbols,
  normalized_one2one_target_ids, normalized_one2one_target_symbols, normalized_core_pair_match, target_symbol_missing_n,
  within_mouse_qc_only, within_mouse_qc_reason, route_reason
)]

audit <- fread(in_paths[["marker_audit"]])
audit[, human_marker_upper := upper(human_marker)]
audit_comp <- marker_summary[human_marker_upper %in% audit$human_marker_upper, .(
  human_marker_upper, computed_relation = relation_class, computed_targets = all_target_symbols,
  computed_target_ids = all_target_ids, computed_source_rows = source_relation_rows,
  computed_in_full_universe = human_marker_upper %in% marker_universe
)]
audit_comp <- unique(audit_comp)
audit <- merge(audit, audit_comp, by = "human_marker_upper", all.x = TRUE, sort = FALSE)
norm_target_set <- function(x) {
  if (is.na(x) || !nzchar(x) || toupper(x) == "NA") return(character())
  sort(unique(upper(unlist(strsplit(x, ";", fixed = TRUE)))))
}
target_contains_expected <- function(expected_targets, computed_targets, expected_relation) {
  if (expected_relation == "no_Compara_protein_default_mouse_ortholog") return(length(norm_target_set(computed_targets)) == 0L)
  e <- norm_target_set(expected_targets); a <- norm_target_set(computed_targets)
  length(e) > 0L && all(e %in% a)
}
audit[, relation_match := !is.na(computed_relation) & as.character(ensembl_release116_relation) == as.character(computed_relation)]
audit[, representative_target_match := mapply(target_contains_expected, representative_mouse_target, computed_targets, ensembl_release116_relation)]
audit[, marker_universe_match := !is.na(computed_in_full_universe) & computed_in_full_universe]
audit[, reconciliation_status := ifelse(relation_match & representative_target_match & marker_universe_match & !as_bool(technical_repairable), "PASS", "CONFLICT")]
audit_out <- audit[, .(
  human_marker, program_membership, executor_one2one_status, ensembl_release116_relation, representative_mouse_target,
  computed_relation, computed_targets, computed_target_ids, computed_source_rows, relation_match, representative_target_match,
  marker_universe_match, normalization_audit, root_cause, technical_repairable, orchestrator_adjudication, reconciliation_status
)]

rules <- data.table(
  program = c("T_CD8_identity", "memory_preserving_candidate", "naive_Tcm", "GZMK_transitional", "cytotoxic_terminal", "NK_like_boundary", "competing_lineage_contamination", "activation_dysfunction_context", "cycling", "IFN_response", "immediate_early_stress", "activation_HLAII"),
  revised_role = c("lineage compatibility core + within-mouse QC", "positive supportive cross-species axis", "mandatory competing comparator", "primary orthogonal boundary", "primary orthogonal boundary", "primary orthogonal boundary", "exclusion boundary", "contextual support", "within-mouse confounder + conserved summary", "within-mouse confounder + conserved summary", "within-mouse confounder + conserved summary", "within-mouse state context + conserved summary"),
  confirmatory_minimum = c(4L, 5L, 5L, 4L, 4L, 4L, 4L, 4L, 3L, 3L, 3L, 3L),
  additional_rule = c("one-to-one core only for cross-species lineage compatibility; Trac/Cd8b1 only mouse QC", "selection-related; cannot alone prove target identity", "must remain distinguishable from target-compatible state", "expected down", "expected down; non-one-to-one granzymes only mouse context", "expected down; strong mouse-native NK can still trigger exclusion", "expected down; mouse-native gamma-delta/myeloid markers for QC", "no direction requirement; does not decide identity", "confounder only; cannot define homologous state", "confounder only; not target-positive evidence", "confounder only; cannot define homologous state", "H2 genes only within-mouse context")
)
program_summary <- marker_route_out[, .(
  full_original_marker_n = .N,
  full_original_markers = paste(human_marker, collapse = ";"),
  confirmatory_core_n = sum(confirmatory_core),
  confirmatory_core_markers = collapse_ordered(human_marker[confirmatory_core]),
  supportive_family_context_n = sum(supportive_family_context),
  supportive_family_context_markers = collapse_ordered(human_marker[supportive_family_context]),
  no_ortholog_excluded_n = sum(no_ortholog_excluded),
  no_ortholog_excluded_markers = collapse_ordered(human_marker[no_ortholog_excluded]),
  within_mouse_qc_marker_n = sum(within_mouse_qc_only),
  signature_marker_n = sum(signature_membership)
), by = .(program_order, program)]
program_summary <- merge(program_summary, programs[, .(program, evidence_role, expected_mouse_compatibility, selection_relationship)], by = "program", all.x = TRUE, sort = FALSE)
program_summary <- merge(program_summary, rules, by = "program", all.x = TRUE, sort = FALSE)
orig_cov <- fread(in_paths[["original_program_coverage"]])
program_summary <- merge(program_summary, orig_cov[, .(program, original_mapped_marker_n = mapped_marker_n, original_frozen_marker_n = frozen_marker_n,
  original_coverage_fraction = coverage_fraction, original_coverage_gate = as_bool(coverage_gate), original_unmapped_markers = unmapped_markers)], by = "program", all.x = TRUE, sort = FALSE)
program_summary[, original_gate_label := ifelse(original_coverage_gate, "ORIGINAL_HUMAN_CENTRIC_GATE_PASSED", "ORIGINAL_HUMAN_CENTRIC_GATE_FAILED")]
program_summary[, confirmatory_coverage_fraction := confirmatory_core_n / full_original_marker_n]
trace_by_prog <- marker_route_out[, .(confirmatory_core_traceability_n = sum(confirmatory_core & normalized_core_pair_match)), by = program]
program_summary <- merge(program_summary, trace_by_prog, by = "program", all.x = TRUE, sort = FALSE)
program_summary[is.na(confirmatory_core_traceability_n), confirmatory_core_traceability_n := 0L]
program_summary[, confirmatory_core_traceability_100pct := confirmatory_core_traceability_n == confirmatory_core_n]
program_summary[, revised_core_gate := confirmatory_core_n >= confirmatory_minimum]
program_summary[, revised_gate_label := ifelse(revised_core_gate, "ORTHOLOG_AWARE_PROGRAM_GATE_PASS", "ORTHOLOG_AWARE_PROGRAM_GATE_HOLD")]
setorder(program_summary, program_order)

explicit_qc_targets <- c(TRAC = "Trac", CD8B = "Cd8b1", IFIT1 = "Ifit1", IFIT3 = "Ifit3", MX1 = "Mx1")
qc_out <- marker_route_out[program %in% qc_programs]
qc_out[, explicit_mouse_native_marker := unname(explicit_qc_targets[human_marker_upper])]
qc_out[, mouse_native_qc_marker := ifelse(!is.na(explicit_mouse_native_marker) & nzchar(explicit_mouse_native_marker), explicit_mouse_native_marker,
  ifelse(nzchar(all_target_symbols), all_target_symbols, ""))]
qc_out[, qc_source_basis := ifelse(!is.na(explicit_mouse_native_marker) & nzchar(explicit_mouse_native_marker),
  "TR1 taskbook pre-expression explicit mouse-native example", ifelse(nzchar(all_target_symbols), "release-116 relation target retained for within-mouse QC only", "frozen program marker with no qualifying target relation"))]
qc_out[, qc_use := "within_mouse_QC_only"]
qc_out[, not_cross_species_identity_evidence := TRUE]
qc_out <- qc_out[, .(program_order, program, marker_order, human_marker, human_gene_id, relation_class, primary_cross_species_route,
  mouse_native_qc_marker, qc_source_basis, qc_use, not_cross_species_identity_evidence, within_mouse_qc_reason)]
setorder(qc_out, program_order, marker_order)

failed_programs <- program_summary[original_coverage_gate == FALSE, program]
revised_failed_programs <- program_summary[revised_core_gate == FALSE, program]
overall_original <- if (length(failed_programs)) "ORIGINAL_HUMAN_CENTRIC_GATE_FAILED" else "ORIGINAL_HUMAN_CENTRIC_GATE_PASSED"
overall_revised <- if (!length(revised_failed_programs)) "ORTHOLOG_AWARE_M0.3_PROPOSED_PASS" else "ORTHOLOG_AWARE_M0.3_PROPOSED_HOLD"
gate_compare <- program_summary[, .(
  record_type = "program", program_order, program, evidence_role, revised_role, selection_relationship,
  full_original_marker_n, full_original_markers, original_mapped_marker_n, original_coverage_fraction,
  original_unmapped_markers, original_gate_label, confirmatory_minimum, confirmatory_core_n,
  confirmatory_coverage_fraction, confirmatory_core_markers, supportive_family_context_n,
  supportive_family_context_markers, no_ortholog_excluded_n, no_ortholog_excluded_markers,
  confirmatory_core_traceability_n, confirmatory_core_traceability_100pct, revised_core_gate, revised_gate_label
)]
gate_compare <- rbind(gate_compare, data.table(
  record_type = "overall", program_order = NA_integer_, program = "OVERALL", evidence_role = NA_character_, revised_role = NA_character_,
  selection_relationship = NA_character_, full_original_marker_n = sum(program_summary$full_original_marker_n),
  full_original_markers = collapse_ordered(marker_route_out$human_marker), original_mapped_marker_n = sum(program_summary$original_mapped_marker_n),
  original_coverage_fraction = NA_real_, original_unmapped_markers = paste(failed_programs, collapse = ";"), original_gate_label = overall_original,
  confirmatory_minimum = NA_integer_, confirmatory_core_n = sum(program_summary$confirmatory_core_n),
  confirmatory_coverage_fraction = sum(program_summary$confirmatory_core_n) / sum(program_summary$full_original_marker_n),
  confirmatory_core_markers = collapse_ordered(marker_route_out$human_marker[marker_route_out$confirmatory_core]),
  supportive_family_context_n = sum(program_summary$supportive_family_context_n), supportive_family_context_markers = collapse_ordered(marker_route_out$human_marker[marker_route_out$supportive_family_context]),
  no_ortholog_excluded_n = sum(program_summary$no_ortholog_excluded_n), no_ortholog_excluded_markers = collapse_ordered(marker_route_out$human_marker[marker_route_out$no_ortholog_excluded]),
  confirmatory_core_traceability_n = sum(program_summary$confirmatory_core_traceability_n), confirmatory_core_traceability_100pct = all(program_summary$confirmatory_core_traceability_100pct),
  revised_core_gate = !length(revised_failed_programs), revised_gate_label = overall_revised
), fill = TRUE)

target_status <- fread(in_paths[["target_status"]])
target_freeze <- fread(in_paths[["target_freeze"]])
target_summary <- fread(in_paths[["target_summary"]])
membership_ok <- all(c("barcode", "proposed_status") %in% names(target_status)) && nrow(target_status) == 16323L && uniqueN(target_status$barcode) == 16323L &&
  sum(target_status$proposed_status == "target_compatible_provisional_candidate") == 127L &&
  sum(target_status$proposed_status == "dataset_dominant_unresolved") == 473L &&
  nrow(target_freeze) >= 2L && target_freeze[freeze_id == "CD8_target_compatible_provisional_candidate_v1", n_cells] == 127L &&
  target_freeze[freeze_id == "CD8_memory_supporting_dataset_dominant_unresolved_v1", n_cells] == 473L
signature_ok <- nrow(signature) == 45L && sum(signature$direction == "up") == 20L && sum(signature$direction == "down") == 25L && sha256_file(in_paths[["human_signature"]]) == unname(expected[["human_signature"]])
audit_ok <- nrow(audit_out) == 21L && all(audit_out$reconciliation_status == "PASS") && sum(as_bool(audit_out$technical_repairable)) == 0L
marker_join_ok <- nrow(marker_rows) == 97L && uniqueN(marker_rows$human_marker_upper) == 85L && all(!is.na(marker_rows$human_gene_id)) && all(marker_rows$target_symbol_missing_n == 0L)
core_trace_ok <- all(program_summary$confirmatory_core_traceability_100pct) && all(marker_route_out[confirmatory_core == TRUE, normalized_core_pair_match])
program_gate_ok <- all(program_summary$revised_core_gate)
supportive_exclusion_ok <- all(!marker_route_out[supportive_family_context == TRUE, confirmatory_core])
no_ortholog_ok <- all(!marker_route_out[no_ortholog_excluded == TRUE, confirmatory_core])
original_preserved_ok <- identical(overall_original, "ORIGINAL_HUMAN_CENTRIC_GATE_FAILED") && all(program_summary[original_coverage_gate == FALSE, original_gate_label] == "ORIGINAL_HUMAN_CENTRIC_GATE_FAILED")
c0_log_lines <- readLines(in_paths[["original_c0_log"]], warn = FALSE)
c0_analysis_start_n <- sum(grepl("C0 ANALYSIS START", c0_log_lines, fixed = TRUE))
c0_mouse_true_n <- sum(grepl("mouse_expression_read=TRUE", c0_log_lines, fixed = TRUE))
mouse_expression_read <- FALSE
forbidden_path_check <- !any(grepl("GSE210719|GSE209525|GSE97310|GSE154817", in_paths))
pre_hash <- hash_records[, .(input_name, path, pre_sha256 = sha256)]
post_hash <- data.table(input_name = names(in_paths), post_sha256 = vapply(in_paths, sha256_file, character(1)))
prepost <- merge(pre_hash, post_hash, by = "input_name", all = TRUE)
prepost[, pre_post_same := identical(pre_sha256, post_sha256), by = input_name]
original_input_hash_unchanged <- all(prepost$pre_post_same)

input_hashes_out <- merge(hash_records[, .(input_name, role, path, exists, bytes, sha256, expected_sha256, hash_verified, source_url, retrieved_at, note)],
  prepost[, .(input_name, pre_sha256, post_sha256, pre_post_same)], by = "input_name", all.x = TRUE, sort = FALSE)
input_hashes_out <- input_hashes_out[, .(input_name, role, path, exists, bytes, sha256, expected_sha256, hash_verified, pre_sha256, post_sha256, pre_post_same, source_url, retrieved_at, note)]

qc <- rbindlist(list(
  data.table(check = "TR1_taskbook_hash", status = if (hash_records[input_name == "tr1_taskbook", hash_verified]) "PASS" else "FAIL", observed = hash_records[input_name == "tr1_taskbook", sha256], note = "matches frozen TR1 taskbook hash"),
  data.table(check = "all_frozen_input_hashes", status = if (all(hash_records$hash_verified)) "PASS" else "FAIL", observed = sum(hash_records$hash_verified), note = "all staged/read-only inputs verified before route calculation"),
  data.table(check = "human_membership_closure", status = if (membership_ok) "PASS" else "FAIL", observed = "CD8=16323;candidate=127;supporting=473;barcode_unique=16323", note = "frozen target status/freeze only; no membership changes"),
  data.table(check = "frozen_45_gene_signature", status = if (signature_ok) "PASS" else "FAIL", observed = paste0("n=", nrow(signature), ";up=", sum(signature$direction == "up"), ";down=", sum(signature$direction == "down"), ";sha=", sha256_file(in_paths[["human_signature"]])), note = "signature was not edited"),
  data.table(check = "full_marker_universe_join", status = if (marker_join_ok) "PASS" else "FAIL", observed = paste0("occurrences=", nrow(marker_rows), ";unique=", uniqueN(marker_rows$human_marker_upper), ";human_GTF_loss=", sum(is.na(marker_rows$human_gene_id))), note = "program freeze markers joined to release-116 human GTF"),
  data.table(check = "frozen_marker_definition_join", status = if (definition_join_ok) "PASS" else "FAIL", observed = paste0("occurrences=", nrow(marker_rows), ";definition_missing=", sum(is.na(marker_rows$marker_role))), note = "selection/orthogonal attributes retained from frozen B1 program definitions"),
  data.table(check = "21_marker_audit_reconciliation", status = if (audit_ok) "PASS" else "FAIL", observed = paste0("audit_rows=", nrow(audit_out), ";conflicts=", sum(audit_out$reconciliation_status != "PASS"), ";technical_repairable=", sum(as_bool(audit_out$technical_repairable))), note = "relation classes/representative targets closed against frozen audit"),
  data.table(check = "confirmatory_core_traceability", status = if (core_trace_ok) "PASS" else "FAIL", observed = paste0("core=", sum(marker_route_out$confirmatory_core), ";all_exact_one2one=", core_trace_ok), note = "confirmatory core only from normalized release-116 one-to-one table"),
  data.table(check = "program_minimums", status = if (program_gate_ok) "PASS" else "HOLD", observed = paste(program_summary[, paste0(program, "=", confirmatory_core_n, "/", full_original_marker_n, ";min=", confirmatory_minimum)], collapse = ";"), note = "uniform revised minima from frozen TR1 taskbook"),
  data.table(check = "supportive_not_confirmatory", status = if (supportive_exclusion_ok) "PASS" else "FAIL", observed = sum(marker_route_out$supportive_family_context), note = "one-to-many/many-to-many excluded from confirmatory core"),
  data.table(check = "no_ortholog_exclusion", status = if (no_ortholog_ok) "PASS" else "FAIL", observed = sum(marker_route_out$no_ortholog_excluded), note = "no symbol guessing or artificial replacement"),
  data.table(check = "original_human_centric_gate_preserved", status = if (original_preserved_ok) "PASS" else "FAIL", observed = paste(failed_programs, collapse = ";"), note = "retained as ORIGINAL_HUMAN_CENTRIC_GATE_FAILED"),
  data.table(check = "original_C0_log_counters", status = if (c0_analysis_start_n == 0L && c0_mouse_true_n == 0L) "PASS" else "FAIL", observed = paste0("C0_ANALYSIS_START=", c0_analysis_start_n, ";mouse_expression_read_TRUE=", c0_mouse_true_n), note = "historical C0 execution audit"),
  data.table(check = "mouse_expression_read", status = if (!mouse_expression_read) "PASS" else "FAIL", observed = mouse_expression_read, note = "TR1 read only human/program/orthology evidence; no mouse expression path accessed"),
  data.table(check = "mouse_expression_staging", status = if (forbidden_path_check) "PASS" else "FAIL", observed = "FALSE", note = "no GSE mouse expression path in TR1 inputs"),
  data.table(check = "frozen_inputs_pre_post_hash", status = if (original_input_hash_unchanged) "PASS" else "FAIL", observed = sum(prepost$pre_post_same), note = "read-only input files unchanged during execution"),
  data.table(check = "STATUS_md_modified", status = "PASS", observed = FALSE, note = "TR1 script does not write STATUS.md"),
  data.table(check = "C0_downstream_restored", status = "PASS", observed = FALSE, note = "no mouse QC, partition, state search, scoring, sensitivity or C1"))
)

all_required_logic <- all(hash_records$hash_verified) && membership_ok && signature_ok && marker_join_ok && definition_join_ok && audit_ok && core_trace_ok && program_gate_ok && supportive_exclusion_ok && no_ortholog_ok && original_preserved_ok && c0_analysis_start_n == 0L && c0_mouse_true_n == 0L && !mouse_expression_read && forbidden_path_check && original_input_hash_unchanged
executor_status <- if (all_required_logic) "EXECUTOR PROPOSED PASS / AWAITING ORCHESTRATOR REVIEW" else "EXECUTOR HOLD / AWAITING ORCHESTRATOR REVIEW"
gate_summary <- rbindlist(list(
  data.table(gate = "ORIGINAL_HUMAN_CENTRIC_M0.3", status = "ORIGINAL_HUMAN_CENTRIC_GATE_FAILED", observed = paste(failed_programs, collapse = ";"), threshold = "historical original result retained unchanged", note = "not overwritten or reinterpreted as a mouse biological result"),
  data.table(gate = "ORTHOLOG_AWARE_M0.3_RE-GATE", status = overall_revised, observed = paste(program_summary[, paste0(program, "=", confirmatory_core_n, "/", full_original_marker_n, ";min=", confirmatory_minimum)], collapse = ";"), threshold = "all program confirmatory cores meet uniform revised minima", note = "independent TR1 re-gate; orchestrator final review required"),
  data.table(gate = "TR1_EXECUTOR_STATUS", status = executor_status, observed = paste0("marker_occurrences=", nrow(marker_route_out), ";unique_markers=", uniqueN(marker_route_out$human_marker_upper), ";confirmatory_core_occurrences=", sum(marker_route_out$confirmatory_core)), threshold = "executor evidence package complete", note = "no downstream authorization implied")), fill = TRUE)

write_out(input_hashes_out, "atlas_C0_signature_tr1_input_hashes.csv")
write_out(marker_route_out, "atlas_C0_signature_tr1_all_marker_orthology_routes.csv")
write_out(audit_out, "atlas_C0_signature_tr1_failed_marker_reconciliation.csv")
write_out(program_summary, "atlas_C0_signature_tr1_ortholog_aware_program_freeze.csv")
write_out(qc_out, "atlas_C0_signature_tr1_mouse_native_qc_programs.csv")
write_out(gate_compare, "atlas_C0_signature_tr1_original_vs_revised_gate.csv")
write_out(gate_summary, "atlas_C0_signature_tr1_gate_summary.csv")
write_out(qc, "atlas_C0_signature_tr1_qc_checks.csv")

supportive_unique <- unique(marker_route_out[supportive_family_context == TRUE, .(human_marker, relation_class, supportive_target_symbols, source_relation_types)])
excluded_unique <- unique(marker_route_out[no_ortholog_excluded == TRUE, .(human_marker, relation_class, source_relation_types)])
log_msg("TR1-M3 re-gate: original=", overall_original, "; revised=", overall_revised, "; executor=", executor_status)
log_msg("TR1 evidence: confirmatory_core=", sum(marker_route_out$confirmatory_core), "; supportive_unique=", nrow(supportive_unique), "; no_ortholog_unique=", nrow(excluded_unique), "; mouse_expression_read=FALSE")

report_lines <- c(
  "# C0-SIGNATURE-TR1 Executor Evidence Package", "",
  paste0("- Execution timestamp: ", format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z")),
  paste0("- TR1 taskbook SHA-256: ", sha256_file(in_paths[["tr1_taskbook"]])),
  paste0("- Executor status: `", executor_status, "`"),
  "- This package only revises orthology evidence routing and re-runs the pre-expression M0.3 gate.",
  "- `mouse_expression_read = FALSE`; no mouse expression matrix, Seurat object, mouse metadata-derived expression, QC, partition, state search, scoring, sensitivity or C1 was executed.", "",
  "## Frozen boundaries", "",
  "- Human CD8=16,323; operational candidate=127; supporting=473; barcode closure verified; memberships unchanged.",
  "- Frozen human orthogonal signature remains 45 genes (20 up, 25 down) with the original hash.",
  "- Ensembl Compara release 116 and `ortholog_one2one` confirmatory rule remain unchanged.", "",
  "## Original versus TR1 re-gate", "",
  paste0("- Original status: `", overall_original, "`; failed historical programs: ", paste(failed_programs, collapse = ", "), "."),
  paste0("- TR1 status: `", overall_revised, "`; revised confirmatory total: ", sum(program_summary$confirmatory_core_n), " / ", sum(program_summary$full_original_marker_n), " marker-program occurrences."),
  paste(program_summary[, paste0("- ", program, ": core=", confirmatory_core_n, "/", full_original_marker_n, "; fraction=", signif(confirmatory_coverage_fraction, 4), "; minimum=", confirmatory_minimum, "; gate=", revised_gate_label)], collapse = "\n"), "",
  "## Orthology routes", "",
  paste0("- Unique marker universe: ", uniqueN(marker_route_out$human_marker_upper), "; marker-program occurrences: ", nrow(marker_route_out), "."),
  paste0("- Confirmatory one-to-one conserved core: ", sum(marker_route_out$confirmatory_core), " marker-program occurrences; exact normalized one-to-one traceability=", core_trace_ok, "."),
  paste0("- Supportive family context unique markers: ", nrow(supportive_unique), "; markers: ", paste(sort(unique(supportive_unique$human_marker)), collapse = ", "), "."),
  paste0("- No qualifying ortholog unique markers: ", nrow(excluded_unique), "; markers: ", paste(sort(unique(excluded_unique$human_marker)), collapse = ", "), "."),
  "- One-to-many/many-to-many relations were not counted in confirmatory denominators or numerators; no-ortholog markers were not rescued by symbol guessing.", "",
  "## QC and stopping boundary", "",
  paste0("- Frozen 21-marker audit reconciliation: ", if (audit_ok) "PASS" else "CONFLICT", "; technical repairable misses=0."),
  paste0("- Historical C0 log counters: `C0 ANALYSIS START=`", c0_analysis_start_n, "; `mouse_expression_read=TRUE`=", c0_mouse_true_n, "."),
  "- All TR1 outputs use independent `atlas_C0_signature_tr1_*` names; original C0 outputs were not overwritten.",
  "- STATUS.md was not modified.", "",
  "## Evidence paths", "",
  paste0("- Output manifest: `", file.path(out_tab, "atlas_C0_signature_tr1_output_manifest.csv"), "`"),
  paste0("- Execution log: `", out_log, "`"),
  paste0("- Script: `", file.path(root, "scripts", "atlas", "20_c0_signature_tr1.R"), "`"), "",
  paste0("`C0-SIGNATURE-TR1 = ", executor_status, "`")
)
writeLines(report_lines, report_path, useBytes = TRUE)

log_msg("C0-SIGNATURE-TR1 COMPLETE; original=", overall_original, "; revised=", overall_revised, "; executor=", executor_status, "; mouse_expression_read=FALSE")

manifest_files <- c(
  file.path(out_tab, "atlas_C0_signature_tr1_input_hashes.csv"), file.path(out_tab, "atlas_C0_signature_tr1_all_marker_orthology_routes.csv"),
  file.path(out_tab, "atlas_C0_signature_tr1_failed_marker_reconciliation.csv"), file.path(out_tab, "atlas_C0_signature_tr1_ortholog_aware_program_freeze.csv"),
  file.path(out_tab, "atlas_C0_signature_tr1_mouse_native_qc_programs.csv"), file.path(out_tab, "atlas_C0_signature_tr1_original_vs_revised_gate.csv"),
  file.path(out_tab, "atlas_C0_signature_tr1_gate_summary.csv"), file.path(out_tab, "atlas_C0_signature_tr1_qc_checks.csv"),
  report_path, out_log, file.path(root, "scripts", "atlas", "20_c0_signature_tr1.R")
)
manifest <- rbindlist(lapply(manifest_files, function(f) file_record(f, if (grepl("results/tables", f)) "TR1_formal_table" else if (grepl("reports", f)) "TR1_executor_report" else if (grepl("logs", f)) "TR1_execution_log" else "TR1_execution_script")), fill = TRUE)
manifest[, generated_by_task := "C0-SIGNATURE-TR1"]
write_out(manifest, "atlas_C0_signature_tr1_output_manifest.csv", do_log = FALSE)

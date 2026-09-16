#!/usr/bin/env Rscript

# Orchestrator-only governance transform for CD8-GATE-01.
# This script does not rebuild the unified T atlas, rerun Harmony, recluster,
# score stem-like programs, or modify reviewed-v1 annotations. It converts the
# reviewed evidence package into the frozen cell-level CD8 entry decision.

args <- commandArgs(trailingOnly = TRUE)
root <- if (length(args) >= 1L) normalizePath(args[[1L]], winslash = "/", mustWork = TRUE) else normalizePath(getwd(), winslash = "/", mustWork = TRUE)
tab_dir <- file.path(root, "results", "tables")
log_dir <- file.path(root, "logs", "2026-08-27")
dir.create(log_dir, recursive = TRUE, showWarnings = FALSE)

input_file <- file.path(tab_dir, "atlas_CD8_gate01_cell_decisions.csv")
output_file <- file.path(tab_dir, "atlas_CD8_entry_reviewed_v1.csv")
cluster_file <- file.path(tab_dir, "atlas_CD8_entry_reviewed_v1_cluster_decisions.csv")
manifest_file <- file.path(tab_dir, "atlas_CD8_entry_reviewed_v1_manifest.csv")
log_file <- file.path(log_dir, "CD8-GATE-01_orchestrator_freeze.log")

stopifnot(file.exists(input_file))
x <- read.csv(input_file, check.names = FALSE, stringsAsFactors = FALSE)
required <- c(
  "barcode", "dataset", "sample_batch", "cluster", "reviewed_v1_lineage",
  "reviewed_v1_subtype", "candidate_class", "candidate_exclude",
  "T_lineage_hits", "CD8_hits", "CD4_hits", "naive_memory_hits",
  "cytotoxic_hits", "gammadelta_hits", "MAIT_like_hits",
  "myeloid_contamination_hits", "CD8A_B_dropout_guard"
)
stopifnot(all(required %in% names(x)))
stopifnot(nrow(x) == 49783L, !anyDuplicated(x$barcode), setequal(unique(as.integer(x$cluster)), 0:15))

as_flag <- function(z) {
  if (is.logical(z)) return(z)
  z %in% c("TRUE", "True", "true", "1")
}

cl <- as.integer(x$cluster)
hard_exclude <- as_flag(x$candidate_exclude)
cd8_support <- x$CD8_hits >= 2L |
  (x$CD8_hits == 1L & (x$naive_memory_hits >= 2L | x$cytotoxic_hits >= 2L | x$T_lineage_hits >= 3L))
no_competing_lineage <- x$CD4_hits < 1L & x$gammadelta_hits < 2L &
  x$MAIT_like_hits < 2L & x$myeloid_contamination_hits < 2L

core_clusters <- cl %in% c(0L, 2L, 4L, 11L)
mixed_or_state_clusters <- cl %in% c(5L, 12L, 13L, 14L)
mait_cluster <- cl == 8L

core_keep <- core_clusters & !hard_exclude & no_competing_lineage &
  (x$T_lineage_hits >= 2L | x$CD8_hits >= 1L)
gated_keep <- mixed_or_state_clusters & !hard_exclude & no_competing_lineage &
  x$T_lineage_hits >= 2L & cd8_support

decision <- rep("DROP", nrow(x))
decision[(core_clusters | mixed_or_state_clusters) & !hard_exclude] <- "HOLD"
decision[mait_cluster & !hard_exclude] <- "HOLD_MAIT"
decision[core_keep | gated_keep] <- "KEEP"

reason <- rep("DROP_reviewed_non_CD8_lineage", nrow(x))
reason[hard_exclude & (core_clusters | mixed_or_state_clusters | mait_cluster)] <- "DROP_existing_hard_exclude"
reason[cl == 15L] <- "DROP_innate_like_cluster15_reviewed_boundary"
reason[mait_cluster & !hard_exclude] <- "HOLD_MAIT_separate_innate_like_track_TRAV1-2_unavailable"
reason[(core_clusters | mixed_or_state_clusters) & !hard_exclude & decision == "HOLD"] <- "HOLD_lineage_or_cross_lineage_evidence_unresolved"
reason[core_keep] <- "KEEP_reviewed_CD8_backbone_cell_gate"
reason[gated_keep] <- "KEEP_mixed_or_state_cluster_with_cell_level_CD8_support"

role <- ifelse(
  decision == "KEEP", "conventional_CD8_primary",
  ifelse(decision == "HOLD", "conventional_CD8_unresolved_holdout",
         ifelse(decision == "HOLD_MAIT", "MAIT_innate_like_holdout", "non_CD8_or_hard_exclude"))
)

out <- data.frame(
  barcode = x$barcode,
  dataset = x$dataset,
  sample_batch = x$sample_batch,
  cluster = cl,
  reviewed_v1_lineage = x$reviewed_v1_lineage,
  reviewed_v1_subtype = x$reviewed_v1_subtype,
  candidate_class = x$candidate_class,
  CD8_entry_reviewed_v1 = decision,
  CD8_entry_primary = decision == "KEEP",
  CD8_entry_role = role,
  CD8_entry_reason_v1 = reason,
  CD8_entry_rule_version = "CD8-GATE-01_orchestrator_v1",
  source_atlas_status = "atlas-frozen-v1-core/reviewed-v1",
  stringsAsFactors = FALSE
)

stopifnot(sum(out$CD8_entry_primary) == 16323L)
stopifnot(sum(out$CD8_entry_primary & as_flag(x$CD8A_B_dropout_guard)) == 1711L)
observed_decision_counts <- table(factor(out$CD8_entry_reviewed_v1, levels = c("DROP", "HOLD", "HOLD_MAIT", "KEEP")))
stopifnot(all(as.integer(observed_decision_counts) == c(21928L, 8869L, 2663L, 16323L)))

write.csv(out, output_file, row.names = FALSE, na = "")

cluster_meta <- data.frame(
  cluster = 0:15,
  reviewed_v1_subtype = c(
    "CD8_GZMK_memory", "CD4_KLRB1_memory", "CD8_GZMK_effector",
    "CD4_CCR6_memory", "CD8_cytotoxic", "Naive_Tcm_mixed",
    "CD4_naive_Tcm", "CD4_IL7R_KLRB1_memory", "MAIT_like_pending",
    "Treg", "CD4_naive_Tcm", "CD8_Temra", "Mixed_memory_T",
    "Cycling_T_unresolved_lineage", "IFN_high_T_unresolved_lineage",
    "Innate_like_T_pending"
  ),
  final_cluster_decision = c(
    "KEEP_WITH_CELL_LEVEL_GATE", "DROP", "KEEP_WITH_CELL_LEVEL_GATE", "DROP",
    "KEEP_WITH_CELL_LEVEL_GATE", "KEEP_WITH_CELL_LEVEL_GATE", "DROP", "DROP",
    "HOLD_SEPARATE_MAIT_TRACK", "DROP", "DROP", "KEEP_WITH_CELL_LEVEL_GATE",
    "KEEP_WITH_CELL_LEVEL_GATE", "KEEP_WITH_CELL_LEVEL_GATE",
    "KEEP_WITH_CELL_LEVEL_GATE", "DROP"
  ),
  whole_cluster_decision = c(
    FALSE, TRUE, FALSE, TRUE, FALSE, FALSE, TRUE, TRUE,
    FALSE, TRUE, TRUE, FALSE, FALSE, FALSE, FALSE, TRUE
  ),
  cell_level_gate_required = c(
    TRUE, FALSE, TRUE, FALSE, TRUE, TRUE, FALSE, FALSE,
    TRUE, FALSE, FALSE, TRUE, TRUE, TRUE, TRUE, FALSE
  ),
  extra_evidence = c(
    "none_for_primary_entry; held cells may need orthogonal evidence",
    "none", "none_for_primary_entry; held cells may need orthogonal evidence", "none",
    "none_for_primary_entry; held NK-like/myeloid-boundary cells remain sensitivity holdout",
    "ADT_CD4_CD8 or TCR/reference evidence needed to recover double-dropout cells",
    "none", "none",
    "TCR evidence preferred (TRAV1-2/TRAJ33 or equivalent); keep separate from conventional CD8",
    "none", "none",
    "TCR/ADT helpful for held gamma-delta/MAIT/NK boundary, not required for gated TEMRA entry",
    "ADT_CD4_CD8 or TCR/reference evidence needed to recover unresolved cells",
    "lineage evidence required per cell; cycling remains a state",
    "lineage evidence required per cell; IFN-high remains a state",
    "new strong orthogonal evidence required before any reconsideration"
  ),
  rationale = c(
    "Reviewed CD8 memory backbone; retain clean lineage-supported cells and CD8-dropout rescue; hold competing-lineage cells.",
    "Reviewed CD4 memory lineage.",
    "Reviewed CD8 effector backbone; retain clean lineage-supported cells and CD8-dropout rescue; hold competing-lineage cells.",
    "Reviewed CD4 memory lineage.",
    "Reviewed cytotoxic CD8 backbone; NK-like program alone is not an exclusion, but gamma-delta/MAIT/CD4/myeloid conflicts are held.",
    "Mixed naive/Tcm cluster; enter only cells with direct multi-marker CD8 support and no competing lineage. Double-dropout cells remain HOLD.",
    "Reviewed CD4 naive/Tcm lineage.",
    "Reviewed CD4 memory lineage.",
    "MAIT-like evidence is substantial but TRAV1-2 RNA is unavailable; preserve as separate innate-like T holdout, not conventional CD8.",
    "Reviewed Treg lineage.",
    "Reviewed CD4 naive/Tcm lineage.",
    "Reviewed CD8 TEMRA backbone; NK-like cytotoxic program is compatible with TEMRA, while gamma-delta/MAIT/CD4/myeloid conflicts require cell-level hold.",
    "Mixed memory cluster; enter only cells with direct multi-marker CD8 support and no competing lineage.",
    "Cycling is a state, not lineage; recover only lineage-supported CD8 cells and preserve cycling state annotation.",
    "IFN-high is a state, not lineage; recover only lineage-supported CD8 cells and preserve IFN state annotation.",
    "Reviewed-v1 downgraded innate-like boundary with strong cross-lineage/myeloid evidence; no new evidence supports restoration."
  ),
  stringsAsFactors = FALSE
)

counts <- as.data.frame.matrix(table(factor(cl, levels = 0:15), factor(decision, levels = c("KEEP", "HOLD", "HOLD_MAIT", "DROP"))))
names(counts) <- c("n_KEEP", "n_HOLD", "n_HOLD_MAIT", "n_DROP")
cluster_meta$n_cells <- as.integer(table(factor(cl, levels = 0:15)))
cluster_meta <- cbind(cluster_meta, counts)
write.csv(cluster_meta, cluster_file, row.names = FALSE, na = "")

input_hash <- unname(tools::md5sum(input_file))
output_hash <- unname(tools::md5sum(output_file))
cluster_hash <- unname(tools::md5sum(cluster_file))
manifest <- data.frame(
  item = c(
    "source_cell_evidence", "frozen_cell_entry", "frozen_cluster_decisions",
    "source_cells", "candidate_high_confidence", "candidate_ambiguous",
    "candidate_exclude", "entry_KEEP", "entry_HOLD", "entry_HOLD_MAIT",
    "entry_DROP", "entry_KEEP_CD8_dropout_rescue", "entry_KEEP_datasets",
    "entry_KEEP_sample_batches"
  ),
  value = c(
    input_hash, output_hash, cluster_hash,
    nrow(x), sum(x$candidate_class == "candidate_high_confidence"),
    sum(x$candidate_class == "candidate_ambiguous"), sum(x$candidate_class == "candidate_exclude"),
    sum(decision == "KEEP"), sum(decision == "HOLD"), sum(decision == "HOLD_MAIT"),
    sum(decision == "DROP"), sum(decision == "KEEP" & as_flag(x$CD8A_B_dropout_guard)),
    length(unique(x$dataset[decision == "KEEP"])), length(unique(x$sample_batch[decision == "KEEP"]))
  ),
  status = c(rep("frozen_input_hash", 1L), rep("frozen_output_hash", 2L), rep("frozen_count", 11L)),
  stringsAsFactors = FALSE
)
write.csv(manifest, manifest_file, row.names = FALSE, na = "")

log_lines <- c(
  "TASK ID: CD8-GATE-01 ORCHESTRATOR FREEZE",
  paste0("source_file=", input_file),
  paste0("source_md5=", input_hash),
  "source_atlas=atlas-frozen-v1-core/reviewed-v1",
  "large_analysis_rerun=FALSE",
  "reviewed_v1_annotation_modified=FALSE",
  paste0("cells_total=", nrow(x)),
  paste0("entry_KEEP=", sum(decision == "KEEP")),
  paste0("entry_HOLD=", sum(decision == "HOLD")),
  paste0("entry_HOLD_MAIT=", sum(decision == "HOLD_MAIT")),
  paste0("entry_DROP=", sum(decision == "DROP")),
  paste0("dropout_rescued_to_KEEP=", sum(decision == "KEEP" & as_flag(x$CD8A_B_dropout_guard))),
  paste0("KEEP_datasets=", length(unique(x$dataset[decision == "KEEP"]))),
  paste0("KEEP_sample_batches=", length(unique(x$sample_batch[decision == "KEEP"]))),
  "CD8_ENTRY_REVIEWED_V1_FREEZE_PASS"
)
writeLines(log_lines, log_file, useBytes = TRUE)
cat(paste(log_lines, collapse = "\n"), "\n")

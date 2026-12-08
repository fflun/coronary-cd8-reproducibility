#!/usr/bin/env Rscript

# Orchestrator governance transform: freeze the accepted resolution-0.6
# partition and reviewed working broad annotations after CD8-ATLAS-01-TR1.
# No PCA/Harmony/UMAP/neighbors/clustering or biological scoring is run here.

root <- normalizePath(getwd(), winslash = "/", mustWork = TRUE)
tab_dir <- file.path(root, "results", "tables")
log_dir <- file.path(root, "logs", "2026-08-27")
dir.create(log_dir, recursive = TRUE, showWarnings = FALSE)

meta_path <- file.path(tab_dir, "atlas_CD8_only_provisional_v1_metadata.csv")
tr1_qc_path <- file.path(tab_dir, "atlas_CD8_only_TR1_qc_checks.csv")
tr1_ann_path <- file.path(tab_dir, "atlas_CD8_only_TR1_candidate_broad_annotations.csv")
stopifnot(file.exists(meta_path), file.exists(tr1_qc_path), file.exists(tr1_ann_path))

x <- read.csv(meta_path, check.names = FALSE, stringsAsFactors = FALSE)
qc <- read.csv(tr1_qc_path, check.names = FALSE, stringsAsFactors = FALSE)
stopifnot(nrow(x) == 16323L, !anyDuplicated(x$barcode))
stopifnot(all(x$CD8_entry_reviewed_v1 == "KEEP"))
stopifnot(identical(sort(unique(as.integer(x$cd8_only_cluster))), 0:10))
stopifnot(sum(qc$status == "PASS") == 33L, sum(qc$status == "WARN") == 1L, sum(qc$status == "FAIL") == 0L)

cluster_decisions <- data.frame(
  cluster = 0:10,
  n_cells = c(2917L, 2596L, 2583L, 1979L, 1747L, 1706L, 1501L, 597L, 257L, 251L, 189L),
  partition_decision = rep("KEEP_INDEPENDENT", 11L),
  broad_annotation_reviewed_v1 = c(
    "GZMK_memory_effector_like",
    "GZMK_cytotoxic_transition_like",
    "unresolved_CD8",
    "GZMK_memory_effector_like",
    "unresolved_CD8",
    "GZMK_memory_effector_like",
    "naive_Tcm_like",
    "cytotoxic_like",
    "conventional_CD8_background_unresolved",
    "GZMK_like",
    "conventional_CD8_background_unresolved"
  ),
  state_reviewed_v1 = c(
    "none", "none", "activation_like", "HLAII_rich",
    "activation_metabolic_like", "immediate_early_activation", "none", "none",
    "cycling", "activation_stress_response", "IFN_high"
  ),
  NK_like_boundary_reviewed_v1 = c(FALSE, TRUE, TRUE, FALSE, TRUE, FALSE, FALSE, TRUE, TRUE, TRUE, TRUE),
  lineage_resolution_reviewed_v1 = c(
    "broad_resolved", "broad_resolved", "unresolved", "broad_resolved", "unresolved",
    "broad_resolved", "broad_resolved", "broad_resolved", "background_unresolved",
    "broad_resolved", "background_unresolved"
  ),
  merge_with_cluster = NA_integer_,
  review_status = "reviewed_working_annotation",
  freeze_status = "frozen_partition_v1",
  rationale = c(
    "Stable GZMK-leading CD8 program.",
    "Mixed GZMK and cytotoxic/NK-associated program with retained T/CD8 identity.",
    "Cross-sample activated/HLA-II/GZMK-cytotoxic program; module boundary remains unresolved.",
    "GZMK program with HLA-II-rich overlay.",
    "Cross-sample CD8 population with depth/platform-sensitive T-lineage detection and conserved GZMK/activation-metabolic evidence; keep unresolved.",
    "GZMK program with immediate-early activation overlay.",
    "Coherent SELL/CCR7/LEF1/IL7R/KLF2 naive/Tcm-like program; no final candidate-state claim.",
    "Cytotoxic CD8 with NK-associated transcriptional program, not NK contamination.",
    "Cycling is the reviewed state; underlying CD8 background remains unresolved.",
    "GZMK-like CD8 with activation/stress-response overlay.",
    "IFN-high is the reviewed state; underlying CD8 background remains unresolved."
  ),
  stringsAsFactors = FALSE
)

observed_counts <- as.integer(table(factor(as.integer(x$cd8_only_cluster), levels = 0:10)))
stopifnot(all(observed_counts == cluster_decisions$n_cells))

idx <- match(as.integer(x$cd8_only_cluster), cluster_decisions$cluster)
cell_out <- data.frame(
  barcode = x$barcode,
  dataset = x$dataset,
  sample_batch = x$sample_batch,
  CD8_entry_reviewed_v1 = x$CD8_entry_reviewed_v1,
  cd8_partition_reviewed_v1 = as.integer(x$cd8_only_cluster),
  cd8_partition_resolution_reviewed_v1 = 0.6,
  cd8_partition_decision_reviewed_v1 = cluster_decisions$partition_decision[idx],
  cd8_broad_annotation_reviewed_v1 = cluster_decisions$broad_annotation_reviewed_v1[idx],
  cd8_state_reviewed_v1 = cluster_decisions$state_reviewed_v1[idx],
  cd8_NK_like_boundary_reviewed_v1 = cluster_decisions$NK_like_boundary_reviewed_v1[idx],
  cd8_lineage_resolution_reviewed_v1 = cluster_decisions$lineage_resolution_reviewed_v1[idx],
  cd8_partition_version = "CD8_atlas_reviewed_partition_v1",
  source_object_md5 = "43e1d7f3fd37b75de44a2062cea99570",
  stringsAsFactors = FALSE
)

cell_path <- file.path(tab_dir, "atlas_CD8_only_reviewed_partition_v1.csv")
cluster_path <- file.path(tab_dir, "atlas_CD8_only_reviewed_partition_v1_cluster_decisions.csv")
manifest_path <- file.path(tab_dir, "atlas_CD8_only_reviewed_partition_v1_manifest.csv")
write.csv(cell_out, cell_path, row.names = FALSE, na = "")
write.csv(cluster_decisions, cluster_path, row.names = FALSE, na = "")

source_files <- c(
  provisional_metadata = meta_path,
  TR1_qc = tr1_qc_path,
  TR1_candidate_annotations = tr1_ann_path
)
manifest <- data.frame(
  item = c(
    names(source_files), "source_provisional_object", "frozen_cell_partition",
    "frozen_cluster_decisions", "cells", "clusters", "resolution",
    "cluster2_decision", "cluster4_decision", "cluster2_cluster4_merge",
    "TR1_PASS", "TR1_WARN", "TR1_FAIL"
  ),
  value = c(
    unname(tools::md5sum(source_files)), "43e1d7f3fd37b75de44a2062cea99570",
    unname(tools::md5sum(cell_path)), unname(tools::md5sum(cluster_path)),
    nrow(cell_out), nrow(cluster_decisions), "0.6", "KEEP_INDEPENDENT_UNRESOLVED",
    "KEEP_INDEPENDENT_UNRESOLVED", "NO_MERGE", sum(qc$status == "PASS"),
    sum(qc$status == "WARN"), sum(qc$status == "FAIL")
  ),
  status = c(
    rep("reviewed_input_hash", length(source_files) + 1L), rep("frozen_output_hash", 2L),
    rep("frozen_count", 3L), rep("frozen_decision", 3L), rep("reviewed_qc_count", 3L)
  ),
  stringsAsFactors = FALSE
)
write.csv(manifest, manifest_path, row.names = FALSE, na = "")

log_lines <- c(
  "TASK: CD8-ATLAS-01 + CD8-ATLAS-01-TR1 FORMAL ACCEPTANCE",
  "verdict=PASS",
  "resolution=0.6",
  "clusters=11",
  "cells=16323",
  "cluster2=KEEP_INDEPENDENT_UNRESOLVED",
  "cluster4=KEEP_INDEPENDENT_UNRESOLVED",
  "cluster2_cluster4_merge=NO",
  "broad_atlas_stage=CLOSED",
  "next_stage=CD8-STATE-01",
  "large_analysis_rerun=FALSE",
  "source_object_modified=FALSE",
  "CD8_ATLAS_REVIEWED_PARTITION_V1_FREEZE_PASS"
)
writeLines(log_lines, file.path(log_dir, "CD8-ATLAS-01_TR1_formal_acceptance.log"), useBytes = TRUE)
cat(paste(log_lines, collapse = "\n"), "\n")


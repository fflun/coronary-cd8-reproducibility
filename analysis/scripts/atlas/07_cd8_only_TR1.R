#!/usr/bin/env Rscript

## CD8-ATLAS-01-TR1
## Descriptive cross-dataset and neighborhood review of existing CD8-only
## clusters 2 and 4. This script does not recompute PCA, Harmony, UMAP,
## neighbors, or clustering, and it does not modify the input object.

options(stringsAsFactors = FALSE)
set.seed(20260827)

task_id <- "CD8-ATLAS-01-TR1"
base <- normalizePath(getwd(), mustWork = TRUE)
if (basename(base) != "atlas") {
  stop("Run from __MACHINE_ROOT_TO_CONFIGURE__/coronary_Tcell/atlas", call. = FALSE)
}

object_dir <- file.path(base, "objects")
table_dir <- file.path(base, "results", "tables")
dir.create(table_dir, recursive = TRUE, showWarnings = FALSE)

atlas_object_path <- file.path(object_dir, "atlas_CD8_only_provisional_v1.rds")
metadata_path <- file.path(table_dir, "atlas_CD8_only_provisional_v1_metadata.csv")
cluster_markers_path <- file.path(table_dir, "atlas_CD8_only_provisional_v1_cluster_markers.csv")
cluster_x_marker_path <- file.path(table_dir, "atlas_CD8_only_provisional_v1_cluster_x_marker.csv")
adjudication_path <- file.path(table_dir, "atlas_CD8_only_review01_cluster_adjudication.csv")
stability_path <- file.path(table_dir, "atlas_CD8_only_review01_resolution_stability.csv")
mapping_path <- file.path(table_dir, "atlas_CD8_only_review01_resolution_mapping.csv")

out_paths <- c(
  cluster24_dataset_marker_evidence = file.path(table_dir, "atlas_CD8_only_TR1_cluster24_dataset_marker_evidence.csv"),
  cluster24_conserved_markers = file.path(table_dir, "atlas_CD8_only_TR1_cluster24_conserved_markers.csv"),
  cluster24_sample_reproducibility = file.path(table_dir, "atlas_CD8_only_TR1_cluster24_sample_reproducibility.csv"),
  cluster24_neighbor_composition = file.path(table_dir, "atlas_CD8_only_TR1_cluster24_neighbor_composition.csv"),
  Tlineage_detection_by_dataset = file.path(table_dir, "atlas_CD8_only_TR1_Tlineage_detection_by_dataset.csv"),
  candidate_broad_annotations = file.path(table_dir, "atlas_CD8_only_TR1_candidate_broad_annotations.csv"),
  qc_checks = file.path(table_dir, "atlas_CD8_only_TR1_qc_checks.csv")
)

assert_true <- function(condition, message) {
  if (!isTRUE(condition)) stop(paste0("INPUT_GATE_FAIL: ", message), call. = FALSE)
  invisible(TRUE)
}
file_md5 <- function(path) as.character(unname(tools::md5sum(path)))
file_bytes <- function(path) as.numeric(file.info(path)$size)
collapse_unique <- function(x) {
  x <- as.character(x)
  x <- x[!is.na(x) & nzchar(x)]
  paste(unique(x), collapse = ";")
}
safe_mean <- function(x) if (length(x) == 0L) NA_real_ else mean(x, na.rm = TRUE)
safe_median <- function(x) if (length(x) == 0L) NA_real_ else median(x, na.rm = TRUE)
safe_quantile <- function(x, p) if (length(x) == 0L) NA_real_ else as.numeric(stats::quantile(x, probs = p, names = FALSE, type = 7, na.rm = TRUE))
as_numeric_vector <- function(x) as.numeric(as.vector(x))
direction_from_logfc <- function(x, threshold = 0.10) {
  if (length(x) == 0L || is.na(x) || !is.finite(x)) return("not_available")
  if (abs(x) < threshold) return("no_clear_direction")
  if (x > 0) "higher_in_target" else "higher_in_comparator"
}
qc_row <- function(check_id, expected, observed, status, notes = "") {
  data.frame(
    task_id = task_id, check_id = check_id, expected = as.character(expected),
    observed = as.character(observed), status = as.character(status),
    notes = as.character(notes), stringsAsFactors = FALSE
  )
}

if (any(file.exists(out_paths))) {
  stop(
    paste0("Existing TR1 output(s); refusing overwrite: ",
           paste(names(out_paths)[file.exists(out_paths)], collapse = ", ")),
    call. = FALSE
  )
}

input_paths <- c(
  atlas_object = atlas_object_path,
  metadata = metadata_path,
  cluster_markers = cluster_markers_path,
  cluster_x_marker = cluster_x_marker_path,
  review01_adjudication = adjudication_path,
  review01_stability = stability_path,
  review01_mapping = mapping_path
)
expected_md5 <- c(
  atlas_object = "43e1d7f3fd37b75de44a2062cea99570",
  metadata = "e7b9f5e0efebbeb283cb505d31d2fe7d",
  cluster_markers = "7cb977ae9689ce706929e655ef149ed9",
  cluster_x_marker = "93e5a1114ad24d4b05c8ce316e02a75c",
  review01_adjudication = "39712605fe9270126408dfbce8d7077c",
  review01_stability = "f5ccc6d935bbd91c53cb1467c869f6e7",
  review01_mapping = "14af2216f71710b8bae14c11dcbd7c4b"
)
assert_true(
  all(file.exists(input_paths)),
  paste("Missing input file(s):", paste(names(input_paths)[!file.exists(input_paths)], collapse = ", "))
)
observed_md5 <- vapply(input_paths, file_md5, character(1))
cat("INPUT_MD5\n")
for (nm in names(input_paths)) {
  cat(nm, observed_md5[[nm]], "expected", expected_md5[[nm]], "\n")
}
assert_true(all(tolower(observed_md5) == tolower(expected_md5)), "TR1 input MD5 mismatch")

cat("READ_EXISTING_CD8_OBJECT\n")
suppressPackageStartupMessages({
  library(Seurat)
  library(Matrix)
})
cd8 <- readRDS(atlas_object_path)
meta_csv <- read.csv(metadata_path, check.names = FALSE, stringsAsFactors = FALSE)
cluster_markers <- read.csv(cluster_markers_path, check.names = FALSE, stringsAsFactors = FALSE)
cluster_x_marker <- read.csv(cluster_x_marker_path, check.names = FALSE, stringsAsFactors = FALSE)
adjudication <- read.csv(adjudication_path, check.names = FALSE, stringsAsFactors = FALSE)
stability <- read.csv(stability_path, check.names = FALSE, stringsAsFactors = FALSE)
mapping <- read.csv(mapping_path, check.names = FALSE, stringsAsFactors = FALSE)

assert_true(inherits(cd8, "Seurat"), "CD8 provisional object is not a Seurat object")
assert_true(ncol(cd8) == 16323L, paste("Object cell count:", ncol(cd8)))
assert_true("RNA" %in% names(cd8@assays), "RNA assay missing")
assert_true("cd8_only_cluster" %in% colnames(cd8@meta.data), "cd8_only_cluster missing")
assert_true("cd8_provisional_resolution" %in% colnames(cd8@meta.data), "provisional resolution missing")
assert_true(all(as.numeric(cd8$cd8_provisional_resolution) == 0.6), "Object is not the resolution 0.6 working partition")

cells <- colnames(cd8)
meta_obj <- cd8@meta.data
assert_true(length(unique(cells)) == length(cells) && !anyNA(cells), "Object barcodes are not unique/non-missing")
assert_true("barcode" %in% colnames(meta_csv), "Metadata CSV lacks barcode")
meta_csv$barcode <- as.character(meta_csv$barcode)
assert_true(nrow(meta_csv) == 16323L, paste("Metadata CSV rows:", nrow(meta_csv)))
assert_true(length(unique(meta_csv$barcode)) == nrow(meta_csv) && !anyNA(meta_csv$barcode), "Metadata CSV barcodes are not unique/non-missing")
csv_idx <- match(cells, meta_csv$barcode)
assert_true(!anyNA(csv_idx) && setequal(cells, meta_csv$barcode), "Object and metadata CSV barcodes do not match")

key_fields <- c(
  "CD8_entry_reviewed_v1", "reviewed_v1_subtype", "reviewed_v1_state",
  "dataset", "sample_batch", "cd8_only_cluster", "cd8_provisional_annotation"
)
for (field in key_fields) {
  assert_true(field %in% colnames(meta_obj), paste("Object metadata field missing:", field))
  assert_true(field %in% colnames(meta_csv), paste("Metadata CSV field missing:", field))
  object_value <- as.character(meta_obj[[field]])
  csv_value <- as.character(meta_csv[[field]][csv_idx])
  assert_true(
    all((is.na(object_value) & is.na(csv_value)) | object_value == csv_value),
    paste("Object/CSV mismatch:", field)
  )
}

cluster <- as.character(meta_obj$cd8_only_cluster)
dataset <- as.character(meta_obj$dataset)
sample_batch <- as.character(meta_obj$sample_batch)
cluster_levels <- as.character(0:10)
assert_true(length(unique(cluster)) == 11L && all(cluster_levels %in% unique(cluster)), "Unexpected selected clusters")
cluster_counts <- table(factor(cluster, levels = cluster_levels))
assert_true(as.integer(cluster_counts[["2"]]) == 2583L, paste("Cluster 2 count:", cluster_counts[["2"]]))
assert_true(as.integer(cluster_counts[["4"]]) == 1747L, paste("Cluster 4 count:", cluster_counts[["4"]]))
assert_true(all(as.character(meta_obj$CD8_entry_reviewed_v1) == "KEEP"), "Non-KEEP cell entered CD8-only object")
assert_true(sum(as.character(meta_obj$reviewed_v1_subtype) == "MAIT_like_pending") == 0L, "MAIT-like pending cell entered object")
library_values_all <- if ("library" %in% colnames(meta_obj)) as.character(meta_obj$library) else rep(NA_character_, nrow(meta_obj))

assert_true(
  all(c("cluster", "n_cells", "current_annotation", "proposed_broad_annotation", "proposed_state", "rationale") %in% colnames(adjudication)),
  "review01 adjudication schema incomplete"
)
adjudication$cluster <- as.character(adjudication$cluster)
assert_true(setequal(adjudication$cluster, cluster_levels), "review01 adjudication does not cover clusters 0-10")
assert_true(any(adjudication$cluster == "2" & grepl("unresolved", adjudication$current_annotation, ignore.case = TRUE)), "Cluster 2 is not unresolved in review01")
assert_true(any(adjudication$cluster == "4" & grepl("unresolved", adjudication$current_annotation, ignore.case = TRUE)), "Cluster 4 is not unresolved in review01")
assert_true(all(c("resolution_a", "resolution_b", "adjusted_rand_index") %in% colnames(stability)), "review01 stability schema incomplete")
assert_true(any(as.numeric(stability$resolution_a) == 0.6 & as.numeric(stability$resolution_b) == 0.8), "0.6 vs 0.8 stability comparison missing")
assert_true(all(c("resolution_a", "resolution_b", "cluster_a", "cluster_b") %in% colnames(mapping)), "review01 mapping schema incomplete")
assert_true(any(as.numeric(mapping$resolution_a) == 0.6 & as.numeric(mapping$resolution_b) == 0.8), "0.6 to 0.8 mapping missing")

assert_true("cd8_snn" %in% names(cd8@graphs), paste("Existing cd8_snn graph missing; graphs:", paste(names(cd8@graphs), collapse = ",")))
cd8_snn <- cd8@graphs[["cd8_snn"]]
assert_true(all(dim(cd8_snn) == c(length(cells), length(cells))), "Existing cd8_snn dimension mismatch")
assert_true(identical(rownames(cd8_snn), cells) && identical(colnames(cd8_snn), cells), "Existing cd8_snn barcode order mismatch")
graph_row_nnz <- as.numeric(Matrix::rowSums(cd8_snn != 0))
graph_self_edges <- sum(Matrix::diag(cd8_snn) != 0)
assert_true(all(graph_row_nnz > 0), "Existing cd8_snn has empty rows")
graph_t <- as(cd8_snn, "dgTMatrix")
edge_df <- data.frame(from = graph_t@i + 1L, to = graph_t@j + 1L, weight = as.numeric(graph_t@x), stringsAsFactors = FALSE)
edge_df <- edge_df[edge_df$from != edge_df$to & edge_df$weight != 0, , drop = FALSE]
edges_per_source <- as.integer(table(factor(edge_df$from, levels = seq_along(cells))))
cat(
  "EXISTING_GRAPH cd8_snn rows_nnz_min", min(graph_row_nnz),
  "median", median(graph_row_nnz), "max", max(graph_row_nnz),
  "self_edges", graph_self_edges, "nonself_median", median(edges_per_source), "\n"
)

expr <- LayerData(cd8, assay = "RNA", layer = "data")
assert_true(ncol(expr) == length(cells) && identical(colnames(expr), cells), "RNA data layer barcode alignment failed")
gene_features <- rownames(expr)

marker_groups <- list(
  T_lineage = c("CD3D", "CD3E", "TRAC"),
  CD8 = c("CD8A", "CD8B"),
  GZMK_memory_effector = c("GZMK", "CCL5", "IL7R", "LTB", "MAL", "CCR7", "SELL", "TCF7", "LEF1"),
  cytotoxic = c("NKG7", "CCL5", "PRF1", "GZMB", "GNLY", "GZMH", "FGFBP2", "CX3CR1"),
  NK_like = c("NKG7", "GNLY", "KLRD1", "FCGR3A", "KLRF1", "NCAM1", "NCR1"),
  HLAII_activation = c("HLA-DRA", "HLA-DRB1", "HLA-DPA1", "HLA-DPB1", "HLA-DQA1", "HLA-DQB1", "CD69", "CD38", "TNFRSF9", "DUSP4", "IFNG"),
  immediate_early_stress = c("FOS", "JUN", "DUSP1", "DUSP2", "DUSP4", "NR4A1", "NR4A2", "EGR1", "HSPA1A", "HSPA1B", "DNAJB1", "GADD45B", "GADD45G"),
  mitochondrial = c("MT-ND1", "MT-ND2", "MT-CO1", "MT-CO2", "MT-ATP6", "MT-CYB"),
  ribosomal = c("RPLP0", "RPL3", "RPL13", "RPS3", "RPS18", "RPS27", "RPSA"),
  metabolic = c("LDHA", "LDHB", "GAPDH", "GPI", "ENO1", "PKM", "ATP5F1A", "UQCRC1"),
  gammadelta = c("TRDC", "TRGC1", "TRGC2"),
  MAIT_like = c("KLRB1", "SLC4A10", "ZBTB16", "TRAV1-2"),
  myeloid_contamination = c("TYROBP", "LST1", "FCER1G", "CTSS", "LYZ", "S100A8", "S100A9", "CD68")
)
marker_requested <- unique(unlist(marker_groups, use.names = FALSE))
marker_available <- marker_requested %in% gene_features
missing_markers <- marker_requested[!marker_available]
cat("MARKER_AVAILABILITY", sum(marker_available), "/", length(marker_requested), "missing", collapse_unique(missing_markers), "\n")

module_technicality <- function(module_name) {
  if (module_name %in% c("mitochondrial", "ribosomal")) "technical_only"
  else if (module_name %in% c("immediate_early_stress", "metabolic")) "state_or_context_program"
  else "biological_lineage_or_state_program"
}
marker_technicality <- function(marker) {
  groups <- names(marker_groups)[vapply(marker_groups, function(g) marker %in% g, logical(1))]
  if (length(groups) > 0L && all(groups %in% c("mitochondrial", "ribosomal"))) "technical_only" else "biological_or_contextual"
}

target_clusters <- c("2", "4")
comparison_clusters <- c("0", "1", "3", "5", "6", "7")
datasets_to_check <- c("GSE314596", "GSE198750")
assert_true(
  all(vapply(datasets_to_check, function(ds) sum(dataset == ds) > 0L, logical(1))),
  "Required datasets absent from CD8 object"
)
for (target_cluster in target_clusters) {
  for (ds in datasets_to_check) {
    n_target <- sum(dataset == ds & cluster == target_cluster)
    n_compare <- sum(dataset == ds & cluster %in% comparison_clusters)
    assert_true(n_target > 0L && n_compare > 0L, paste("Target/comparator missing:", target_cluster, ds, n_target, n_compare))
  }
}

cat("DATASET_MARKER_EVIDENCE\n")
evidence_rows <- list()
evidence_i <- 0L
for (target_cluster in target_clusters) {
  for (ds in datasets_to_check) {
    target_idx <- which(dataset == ds & cluster == target_cluster)
    compare_idx <- which(dataset == ds & cluster %in% comparison_clusters)
    comparison_label <- paste(comparison_clusters, collapse = ";")
    for (module_name in names(marker_groups)) {
      requested_genes <- marker_groups[[module_name]]
      resolved_genes <- intersect(requested_genes, gene_features)
      for (marker in requested_genes) {
        evidence_i <- evidence_i + 1L
        if (marker %in% gene_features) {
          target_values <- as_numeric_vector(expr[marker, target_idx, drop = TRUE])
          compare_values <- as_numeric_vector(expr[marker, compare_idx, drop = TRUE])
          mean_target <- safe_mean(target_values)
          mean_compare <- safe_mean(compare_values)
          detect_target <- mean(target_values > 0)
          detect_compare <- mean(compare_values > 0)
          logfc <- mean_target - mean_compare
          direction <- direction_from_logfc(logfc)
          available <- TRUE
        } else {
          mean_target <- NA_real_
          mean_compare <- NA_real_
          detect_target <- NA_real_
          detect_compare <- NA_real_
          logfc <- NA_real_
          direction <- "not_available"
          available <- FALSE
        }
        evidence_rows[[evidence_i]] <- data.frame(
          task_id = task_id, target_cluster = target_cluster, dataset = ds,
          dataset_role = "primary_cross_dataset_check", comparison_clusters = comparison_label,
          evidence_type = "marker", marker = marker, marker_group = module_name,
          genes_used = if (available) marker else "", n_genes_used = if (available) 1L else 0L,
          technicality_class = module_technicality(module_name), marker_technicality = marker_technicality(marker),
          available_in_RNA = available, n_target_cells = length(target_idx), n_comparator_cells = length(compare_idx),
          mean_expression_target = mean_target, mean_expression_comparator = mean_compare,
          detection_fraction_target = detect_target, detection_fraction_comparator = detect_compare,
          detection_delta_target_minus_comparator = detect_target - detect_compare,
          logFC_target_minus_comparator = logfc, direction = direction,
          effect_metric = "mean_log1p_normalized_expression_difference; no significance test",
          stringsAsFactors = FALSE
        )
      }
      evidence_i <- evidence_i + 1L
      if (length(resolved_genes) > 0L) {
        target_score <- as_numeric_vector(Matrix::colMeans(expr[resolved_genes, target_idx, drop = FALSE]))
        compare_score <- as_numeric_vector(Matrix::colMeans(expr[resolved_genes, compare_idx, drop = FALSE]))
        mean_target <- safe_mean(target_score)
        mean_compare <- safe_mean(compare_score)
        detect_target <- mean(target_score > 0)
        detect_compare <- mean(compare_score > 0)
        logfc <- mean_target - mean_compare
        direction <- direction_from_logfc(logfc)
      } else {
        mean_target <- NA_real_
        mean_compare <- NA_real_
        detect_target <- NA_real_
        detect_compare <- NA_real_
        logfc <- NA_real_
        direction <- "not_available"
      }
      evidence_rows[[evidence_i]] <- data.frame(
        task_id = task_id, target_cluster = target_cluster, dataset = ds,
        dataset_role = "primary_cross_dataset_check", comparison_clusters = comparison_label,
        evidence_type = "program_summary", marker = paste0("PROGRAM:", module_name),
        marker_group = module_name, genes_used = collapse_unique(resolved_genes), n_genes_used = length(resolved_genes),
        technicality_class = module_technicality(module_name), marker_technicality = module_technicality(module_name),
        available_in_RNA = length(resolved_genes) > 0L, n_target_cells = length(target_idx), n_comparator_cells = length(compare_idx),
        mean_expression_target = mean_target, mean_expression_comparator = mean_compare,
        detection_fraction_target = detect_target, detection_fraction_comparator = detect_compare,
        detection_delta_target_minus_comparator = detect_target - detect_compare,
        logFC_target_minus_comparator = logfc, direction = direction,
        effect_metric = "mean per-cell module score; no significance test",
        stringsAsFactors = FALSE
      )
    }
  }
}
dataset_marker_evidence <- do.call(rbind, evidence_rows)
write.csv(dataset_marker_evidence, out_paths[["cluster24_dataset_marker_evidence"]], row.names = FALSE, na = "")

cat("CONSERVATION_SUMMARY\n")
marker_evidence <- dataset_marker_evidence[
  dataset_marker_evidence$evidence_type == "marker" & dataset_marker_evidence$available_in_RNA,
  , drop = FALSE
]
conserved_rows <- list()
conserved_i <- 0L
conserved_keys <- unique(marker_evidence[, c("target_cluster", "marker", "marker_group"), drop = FALSE])
if (nrow(conserved_keys) > 0L) {
  for (i in seq_len(nrow(conserved_keys))) {
    key <- conserved_keys[i, , drop = FALSE]
    a <- marker_evidence[
      marker_evidence$target_cluster == key$target_cluster &
        marker_evidence$marker == key$marker &
        marker_evidence$marker_group == key$marker_group &
        marker_evidence$dataset == "GSE314596", , drop = FALSE
    ]
    b <- marker_evidence[
      marker_evidence$target_cluster == key$target_cluster &
        marker_evidence$marker == key$marker &
        marker_evidence$marker_group == key$marker_group &
        marker_evidence$dataset == "GSE198750", , drop = FALSE
    ]
    if (nrow(a) != 1L || nrow(b) != 1L) next
    direction_consistent <- a$direction[[1L]] %in% c("higher_in_target", "higher_in_comparator") &&
      identical(a$direction[[1L]], b$direction[[1L]])
    min_abs_logfc <- min(abs(a$logFC_target_minus_comparator[[1L]]), abs(b$logFC_target_minus_comparator[[1L]]))
    nontechnical <- a$marker_technicality[[1L]] != "technical_only" &&
      b$marker_technicality[[1L]] != "technical_only"
    if (isTRUE(direction_consistent) && is.finite(min_abs_logfc) && min_abs_logfc >= 0.10 && isTRUE(nontechnical)) {
      conserved_i <- conserved_i + 1L
      conserved_rows[[conserved_i]] <- data.frame(
        task_id = task_id, target_cluster = key$target_cluster[[1L]], marker = key$marker[[1L]],
        marker_group = key$marker_group[[1L]], marker_technicality = a$marker_technicality[[1L]],
        conserved_direction = a$direction[[1L]],
        GSE314596_logFC = a$logFC_target_minus_comparator[[1L]],
        GSE198750_logFC = b$logFC_target_minus_comparator[[1L]],
        GSE314596_detection_delta = a$detection_delta_target_minus_comparator[[1L]],
        GSE198750_detection_delta = b$detection_delta_target_minus_comparator[[1L]],
        GSE314596_detection_target = a$detection_fraction_target[[1L]],
        GSE198750_detection_target = b$detection_fraction_target[[1L]],
        GSE314596_detection_comparator = a$detection_fraction_comparator[[1L]],
        GSE198750_detection_comparator = b$detection_fraction_comparator[[1L]],
        GSE314596_n_target = a$n_target_cells[[1L]], GSE198750_n_target = b$n_target_cells[[1L]],
        GSE314596_n_comparator = a$n_comparator_cells[[1L]], GSE198750_n_comparator = b$n_comparator_cells[[1L]],
        minimum_abs_logFC = min_abs_logfc, supporting_datasets = "GSE314596;GSE198750",
        n_supporting_datasets = 2L,
        conserved_evidence_rule = "same nontechnical direction in both datasets and minimum absolute mean-log1p difference >= 0.10",
        stringsAsFactors = FALSE
      )
    }
  }
}
if (conserved_i > 0L) {
  conserved_markers <- do.call(rbind, conserved_rows)
} else {
  conserved_markers <- data.frame(
    task_id = character(), target_cluster = character(), marker = character(), marker_group = character(),
    marker_technicality = character(), conserved_direction = character(),
    GSE314596_logFC = numeric(), GSE198750_logFC = numeric(),
    GSE314596_detection_delta = numeric(), GSE198750_detection_delta = numeric(),
    GSE314596_detection_target = numeric(), GSE198750_detection_target = numeric(),
    GSE314596_detection_comparator = numeric(), GSE198750_detection_comparator = numeric(),
    GSE314596_n_target = integer(), GSE198750_n_target = integer(),
    GSE314596_n_comparator = integer(), GSE198750_n_comparator = integer(),
    minimum_abs_logFC = numeric(), supporting_datasets = character(),
    n_supporting_datasets = integer(), conserved_evidence_rule = character(),
    stringsAsFactors = FALSE
  )
}
write.csv(conserved_markers, out_paths[["cluster24_conserved_markers"]], row.names = FALSE, na = "")

cat("SAMPLE_REPRODUCIBILITY\n")
sample_rows <- list()
sample_i <- 0L
sample_make_row <- function(row_type, target_cluster, ds, sb, n_target, n_sample, n_dataset, dataset_sample_count,
                            dataset_samples_with_target, dataset_coverage_fraction, sample_fraction, median_sample_fraction,
                            max_sample_fraction, total_datasets, present_datasets, total_sample_batches, present_sample_batches,
                            library_values) {
  data.frame(
    task_id = task_id, row_type = row_type, target_cluster = target_cluster, dataset = ds, sample_batch = sb,
    n_target_cells = n_target, n_cd8_cells_in_sample = n_sample, target_fraction_of_sample_cd8 = sample_fraction,
    target_pct_of_sample_cd8 = 100 * sample_fraction, n_cd8_cells_in_dataset = n_dataset,
    dataset_sample_count = dataset_sample_count, dataset_samples_with_target = dataset_samples_with_target,
    dataset_coverage_fraction = dataset_coverage_fraction, median_target_fraction_across_samples = median_sample_fraction,
    max_target_fraction_across_samples = max_sample_fraction, total_dataset_count = total_datasets,
    present_dataset_count = present_datasets, total_sample_batch_count = total_sample_batches,
    present_sample_batch_count = present_sample_batches, library_values = library_values,
    analysis_note = "sample-level descriptive coverage; no disease comparison or significance test",
    stringsAsFactors = FALSE
  )
}
global_present_datasets <- sum(vapply(unique(dataset), function(x) any(dataset == x & cluster %in% target_clusters), logical(1)))
for (target_cluster in target_clusters) {
  for (ds in sort(unique(dataset))) {
    ds_idx <- which(dataset == ds)
    ds_target_idx <- ds_idx[cluster[ds_idx] == target_cluster]
    samples <- sort(unique(sample_batch[ds_idx]))
    sample_records <- vector("list", length(samples))
    sample_fraction_values <- numeric(length(samples))
    sample_positive <- logical(length(samples))
    for (j in seq_along(samples)) {
      sb <- samples[[j]]
      sb_idx <- ds_idx[sample_batch[ds_idx] == sb]
      n_target <- sum(cluster[sb_idx] == target_cluster)
      n_sample <- length(sb_idx)
      sample_fraction_values[[j]] <- n_target / n_sample
      sample_positive[[j]] <- n_target > 0L
      sample_records[[j]] <- list(
        sample_batch = sb, n_target = n_target, n_sample = n_sample,
        library_values = collapse_unique(library_values_all[sb_idx])
      )
    }
    for (record in sample_records) {
      sample_i <- sample_i + 1L
      sample_rows[[sample_i]] <- sample_make_row(
        "sample", target_cluster, ds, record$sample_batch, record$n_target, record$n_sample, length(ds_idx),
        length(samples), sum(sample_positive), mean(sample_positive), record$n_target / record$n_sample,
        NA_real_, NA_real_, length(unique(dataset)), global_present_datasets, length(unique(sample_batch)),
        sum(sample_positive), record$library_values
      )
    }
    sample_i <- sample_i + 1L
    sample_rows[[sample_i]] <- sample_make_row(
      "dataset_summary", target_cluster, ds, "__SUMMARY__", length(ds_target_idx), length(ds_idx), length(ds_idx),
      length(samples), sum(sample_positive), mean(sample_positive), NA_real_, safe_median(sample_fraction_values),
      max(sample_fraction_values), length(unique(dataset)), global_present_datasets, length(unique(sample_batch)),
      sum(sample_positive), collapse_unique(library_values_all[ds_idx])
    )
  }
  all_target_idx <- which(cluster == target_cluster)
  all_sample_keys <- unique(paste(dataset, sample_batch, sep = "||"))
  all_sample_fractions <- vapply(all_sample_keys, function(key) {
    parts <- strsplit(key, "||", fixed = TRUE)[[1L]]
    idx <- which(dataset == parts[[1L]] & sample_batch == parts[[2L]])
    sum(cluster[idx] == target_cluster) / length(idx)
  }, numeric(1))
  sample_i <- sample_i + 1L
  sample_rows[[sample_i]] <- sample_make_row(
    "overall_summary", target_cluster, "ALL", "__SUMMARY__", length(all_target_idx), length(cells), length(cells),
    length(all_sample_keys), sum(all_sample_fractions > 0), sum(all_sample_fractions > 0) / length(all_sample_fractions),
    NA_real_, safe_median(all_sample_fractions), max(all_sample_fractions), length(unique(dataset)),
    global_present_datasets, length(all_sample_keys), sum(all_sample_fractions > 0), collapse_unique(library_values_all)
  )
}
sample_reproducibility <- do.call(rbind, sample_rows)
write.csv(sample_reproducibility, out_paths[["cluster24_sample_reproducibility"]], row.names = FALSE, na = "")

cat("NEIGHBOR_COMPOSITION\n")
neighbor_rows <- list()
neighbor_i <- 0L
neighbor_summary <- function(target_cluster, ds_label, source_idx) {
  if (length(source_idx) == 0L) return(invisible(NULL))
  source_edges <- edge_df[edge_df$from %in% source_idx, , drop = FALSE]
  if (nrow(source_edges) > 0L) {
    neighbor_labels <- cluster[source_edges$to]
    counts <- as.matrix(table(factor(source_edges$from, levels = source_idx), factor(neighbor_labels, levels = cluster_levels)))
  } else {
    counts <- matrix(0, nrow = length(source_idx), ncol = length(cluster_levels), dimnames = list(as.character(source_idx), cluster_levels))
  }
  row_totals <- rowSums(counts)
  fractions <- matrix(0, nrow = nrow(counts), ncol = ncol(counts), dimnames = dimnames(counts))
  nonzero_rows <- row_totals > 0
  fractions[nonzero_rows, ] <- counts[nonzero_rows, , drop = FALSE] / row_totals[nonzero_rows]
  mean_fraction <- colMeans(fractions)
  median_fraction <- apply(fractions, 2L, median)
  top_idx <- which.max(mean_fraction)
  top_cluster <- colnames(fractions)[top_idx]
  for (j in seq_along(cluster_levels)) {
    neighbor_i <<- neighbor_i + 1L
    neighbor_rows[[neighbor_i]] <<- data.frame(
      task_id = task_id, target_cluster = target_cluster, dataset = ds_label,
      neighbor_cluster = cluster_levels[[j]], source_target_cells = length(source_idx),
      source_cells_with_nonself_neighbors = sum(nonzero_rows),
      median_nonself_neighbors_per_source = safe_median(row_totals[nonzero_rows]),
      n_neighbor_edges_total = sum(row_totals), n_edges_to_neighbor_cluster = sum(counts[, j]),
      pct_all_neighbor_edges = if (sum(row_totals) > 0) sum(counts[, j]) / sum(row_totals) else NA_real_,
      mean_neighbor_fraction_per_source = mean_fraction[[j]],
      median_neighbor_fraction_per_source = median_fraction[[j]],
      rank_by_mean_neighbor_fraction = rank(-mean_fraction, ties.method = "min")[[j]],
      top_neighbor_cluster = top_cluster, top_neighbor_mean_fraction = mean_fraction[[top_idx]],
      graph_name = "cd8_snn",
      graph_edge_rule = "existing nonzero graph edges; self edge excluded; no graph recomputation",
      stringsAsFactors = FALSE
    )
  }
}
for (target_cluster in target_clusters) {
  neighbor_summary(target_cluster, "ALL", which(cluster == target_cluster))
  for (ds in sort(unique(dataset))) {
    neighbor_summary(target_cluster, ds, which(cluster == target_cluster & dataset == ds))
  }
}
neighbor_composition <- do.call(rbind, neighbor_rows)
write.csv(neighbor_composition, out_paths[["cluster24_neighbor_composition"]], row.names = FALSE, na = "")

cat("TLINEAGE_DETECTION_BY_DATASET\n")
tlineage_rows <- list()
tlineage_i <- 0L
tlineage_groups <- list(
  cluster_2 = "2", cluster_4 = "4",
  adjacent_reference_0_1_3_5_6_7 = comparison_clusters, all_cd8 = cluster_levels
)
tlineage_markers <- list(T_lineage = c("CD3D", "CD3E", "TRAC"), CD8 = c("CD8A", "CD8B"))
for (ds in datasets_to_check) {
  for (group_name in names(tlineage_groups)) {
    group_clusters <- tlineage_groups[[group_name]]
    idx <- which(dataset == ds & cluster %in% group_clusters)
    if (length(idx) == 0L) next
    t_hits <- if ("cd8_module_T_lineage_hits" %in% colnames(meta_obj)) as.numeric(meta_obj$cd8_module_T_lineage_hits[idx]) else rep(NA_real_, length(idx))
    c8_hits <- if ("cd8_module_CD8_hits" %in% colnames(meta_obj)) as.numeric(meta_obj$cd8_module_CD8_hits[idx]) else rep(NA_real_, length(idx))
    for (marker_group in names(tlineage_markers)) {
      for (marker in tlineage_markers[[marker_group]]) {
        if (marker %in% gene_features) {
          values <- as_numeric_vector(expr[marker, idx, drop = TRUE])
          mean_expression <- safe_mean(values)
          detection_fraction <- mean(values > 0)
          available <- TRUE
        } else {
          mean_expression <- NA_real_
          detection_fraction <- NA_real_
          available <- FALSE
        }
        tlineage_i <- tlineage_i + 1L
        tlineage_rows[[tlineage_i]] <- data.frame(
          task_id = task_id, dataset = ds, group_name = group_name,
          clusters_in_group = paste(group_clusters, collapse = ";"), n_cells = length(idx),
          marker_group = marker_group, marker = marker, available_in_RNA = available,
          detection_fraction = detection_fraction, mean_normalized_expression = mean_expression,
          T_lineage_ge2_fraction = if (all(is.na(t_hits))) NA_real_ else mean(t_hits >= 2),
          CD8_ge1_fraction = if (all(is.na(c8_hits))) NA_real_ else mean(c8_hits >= 1),
          median_nFeature_RNA = safe_median(as.numeric(meta_obj$nFeature_RNA[idx])),
          median_nCount_RNA = safe_median(as.numeric(meta_obj$nCount_RNA[idx])),
          q25_nFeature_RNA = safe_quantile(as.numeric(meta_obj$nFeature_RNA[idx]), 0.25),
          q75_nFeature_RNA = safe_quantile(as.numeric(meta_obj$nFeature_RNA[idx]), 0.75),
          q25_nCount_RNA = safe_quantile(as.numeric(meta_obj$nCount_RNA[idx]), 0.25),
          q75_nCount_RNA = safe_quantile(as.numeric(meta_obj$nCount_RNA[idx]), 0.75),
          library_values = collapse_unique(library_values_all[idx]),
          platform_metadata_note = "library field retained; no platform inference",
          analysis_note = "within-dataset descriptive detection/depth comparison; no significance test",
          stringsAsFactors = FALSE
        )
      }
    }
  }
}
tlineage_detection <- do.call(rbind, tlineage_rows)
write.csv(tlineage_detection, out_paths[["Tlineage_detection_by_dataset"]], row.names = FALSE, na = "")

cat("CANDIDATE_BROAD_ANNOTATIONS\n")
candidate_map <- data.frame(
  cluster = as.character(0:10),
  candidate_broad_annotation = c(
    "GZMK_memory_effector_like", "GZMK_cytotoxic_transition_like", "unresolved",
    "GZMK_memory_effector_like", "unresolved", "GZMK_memory_effector_like",
    "naive_Tcm_like", "cytotoxic_like", "conventional_CD8_background_unresolved",
    "GZMK_like", "conventional_CD8_background_unresolved"
  ),
  candidate_state = c(
    "none", "none", "activation_like_pending_cross_dataset_check", "HLAII_rich",
    "dataset_or_metabolic_state_pending", "immediate_early_activation", "none",
    "none", "cycling", "activation_stress_response", "IFN_high"
  ),
  decision_required = c(
    "none", "none", "cross_dataset_conserved_marker_and_neighbor_check", "none",
    "cross_dataset_conserved_marker_and_neighbor_check", "none", "none", "none",
    "none", "none", "none"
  ),
  stringsAsFactors = FALSE
)
candidate_broad_annotations <- candidate_map
candidate_broad_annotations$n_cells <- as.integer(cluster_counts[candidate_broad_annotations$cluster])
candidate_broad_annotations$current_provisional_annotation <- as.character(meta_obj$cd8_provisional_annotation[match(candidate_broad_annotations$cluster, cluster)])
adj_idx <- match(candidate_broad_annotations$cluster, adjudication$cluster)
candidate_broad_annotations$source_review01_adjudication <- adjudication$scientific_adjudication[adj_idx]
candidate_broad_annotations$source_review01_rationale <- adjudication$rationale[adj_idx]
candidate_broad_annotations$candidate_status <- "candidate_only_pending_orchestrator_review"
candidate_broad_annotations$final_partition_decision <- "not_created"
candidate_broad_annotations <- candidate_broad_annotations[, c(
  "cluster", "n_cells", "current_provisional_annotation", "candidate_broad_annotation",
  "candidate_state", "decision_required", "source_review01_adjudication",
  "source_review01_rationale", "candidate_status", "final_partition_decision"
), drop = FALSE]
assert_true(
  !any(grepl("stem|progenitor|tpex", tolower(as.character(candidate_broad_annotations$candidate_broad_annotation)))),
  "Forbidden final-state terminology entered candidate table"
)
write.csv(candidate_broad_annotations, out_paths[["candidate_broad_annotations"]], row.names = FALSE, na = "")

cat("QC\n")
qc <- list()
qc_i <- 0L
add_qc <- function(...) {
  qc_i <<- qc_i + 1L
  qc[[qc_i]] <<- qc_row(...)
}
for (nm in names(input_paths)) {
  add_qc(
    paste0("input_md5_", nm), expected_md5[[nm]], observed_md5[[nm]],
    ifelse(tolower(expected_md5[[nm]]) == tolower(observed_md5[[nm]]), "PASS", "FAIL"),
    input_paths[[nm]]
  )
}
add_qc("input_object_cells", "16323", ncol(cd8), ifelse(ncol(cd8) == 16323L, "PASS", "FAIL"), "Existing CD8-only provisional object")
add_qc("input_working_resolution", "0.6", unique(as.numeric(cd8$cd8_provisional_resolution)), ifelse(all(as.numeric(cd8$cd8_provisional_resolution) == 0.6), "PASS", "FAIL"), "No clustering recomputation")
add_qc("input_cluster_2_count", "2583", cluster_counts[["2"]], ifelse(cluster_counts[["2"]] == 2583L, "PASS", "FAIL"))
add_qc("input_cluster_4_count", "1747", cluster_counts[["4"]], ifelse(cluster_counts[["4"]] == 1747L, "PASS", "FAIL"))
add_qc("input_metadata_barcode_exact", "100%", paste0(length(intersect(cells, meta_csv$barcode)), "/", length(cells)), ifelse(setequal(cells, meta_csv$barcode), "PASS", "FAIL"))
add_qc("input_metadata_barcode_unique", "0 duplicates", sum(duplicated(meta_csv$barcode)), ifelse(sum(duplicated(meta_csv$barcode)) == 0L, "PASS", "FAIL"))
add_qc("input_cd8_entry_only_keep", "all KEEP", paste(unique(as.character(meta_obj$CD8_entry_reviewed_v1)), collapse = ";"), ifelse(all(as.character(meta_obj$CD8_entry_reviewed_v1) == "KEEP"), "PASS", "FAIL"))
add_qc("input_no_mait_pending", "0", sum(as.character(meta_obj$reviewed_v1_subtype) == "MAIT_like_pending"), ifelse(sum(as.character(meta_obj$reviewed_v1_subtype) == "MAIT_like_pending") == 0L, "PASS", "FAIL"), "MAIT-like remains excluded from primary object")
add_qc("existing_cd8_snn", "present and aligned", paste0("dim=", paste(dim(cd8_snn), collapse = "x"), ";self_edges=", graph_self_edges, ";nonself_median=", median(edges_per_source)), ifelse(length(edge_df) > 0L, "PASS", "FAIL"), "Existing graph only; no neighbor recomputation")
add_qc("target_dataset_presence", "clusters 2/4 present in GSE314596 and GSE198750", paste(vapply(target_clusters, function(cl) paste(vapply(datasets_to_check, function(ds) sum(cluster == cl & dataset == ds), integer(1)), collapse = "/"), character(1)), collapse = ";"), ifelse(all(vapply(target_clusters, function(cl) all(vapply(datasets_to_check, function(ds) sum(cluster == cl & dataset == ds) > 0L, logical(1))), logical(1))), "PASS", "FAIL"))
marker_availability_status <- if (length(missing_markers) == 1L && identical(missing_markers[[1L]], "TRAV1-2")) "PASS" else "WARN"
add_qc("marker_availability", "recorded; expected TRAV1-2 unavailable", paste0(sum(marker_available), "/", length(marker_requested), ";missing=", collapse_unique(missing_markers)), marker_availability_status, "Missing marker is retained as explicit unavailable evidence")
add_qc("conserved_marker_output", ">0 nontechnical conserved markers", nrow(conserved_markers), ifelse(nrow(conserved_markers) > 0L, "PASS", "FAIL"), "Same direction in both primary datasets and minimum absolute effect threshold")
add_qc("sample_reproducibility_output", ">0 rows", nrow(sample_reproducibility), ifelse(nrow(sample_reproducibility) > 0L, "PASS", "FAIL"))
add_qc("neighbor_composition_output", ">0 rows", nrow(neighbor_composition), ifelse(nrow(neighbor_composition) > 0L, "PASS", "FAIL"))
add_qc("Tlineage_detection_output", ">0 rows", nrow(tlineage_detection), ifelse(nrow(tlineage_detection) > 0L, "PASS", "FAIL"))
add_qc("candidate_annotation_output", "11 clusters", nrow(candidate_broad_annotations), ifelse(nrow(candidate_broad_annotations) == 11L, "PASS", "FAIL"))
add_qc("forbidden_candidate_terminology", "0", sum(grepl("stem|progenitor|tpex", tolower(as.character(candidate_broad_annotations$candidate_broad_annotation)))), ifelse(!any(grepl("stem|progenitor|tpex", tolower(as.character(candidate_broad_annotations$candidate_broad_annotation)))), "PASS", "FAIL"), "Candidate table only")
add_qc("no_upstream_recompute", "none", "none; existing cd8_snn/reductions used", "PASS", "No PCA, Harmony, UMAP, FindNeighbors, or FindClusters call")
add_qc("no_new_rds", "not written", "not written", "PASS", "TR1 is table-only")
add_qc("no_disease_comparison", "not performed", "not performed", "PASS", "Dataset/sample_batch used only for technical reproducibility")
add_qc("final_status", "EXECUTION COMPLETE / AWAITING ORCHESTRATOR REVIEW", "EXECUTION COMPLETE / AWAITING ORCHESTRATOR REVIEW", "PASS", "Executor does not freeze partition")

file_qc <- lapply(setdiff(names(out_paths), "qc_checks"), function(nm) {
  p <- unname(out_paths[[nm]])
  qc_row(
    paste0("file_", nm), "exists and non-empty", paste(file.exists(p), file_bytes(p)),
    ifelse(file.exists(p) && file_bytes(p) > 0, "PASS", "FAIL"), p
  )
})
qc_df <- do.call(rbind, c(qc, file_qc))
write.csv(qc_df, out_paths[["qc_checks"]], row.names = FALSE, na = "")

cat("QC_STATUS_COUNTS\n")
print(table(qc_df$status, useNA = "ifany"))
cat("TR1_CLUSTER24_SUMMARY\n")
print(candidate_broad_annotations[, c("cluster", "n_cells", "candidate_broad_annotation", "candidate_state", "decision_required"), drop = FALSE])
cat("TR1_CONSERVED_MARKER_COUNTS\n")
print(table(conserved_markers$target_cluster, useNA = "ifany"))
cat("SESSION_INFO_BEGIN\n")
print(sessionInfo())
cat("SESSION_INFO_END\n")
cat("EXECUTION COMPLETE\n")
cat("AWAITING ORCHESTRATOR REVIEW\n")

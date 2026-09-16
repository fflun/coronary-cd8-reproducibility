#!/usr/bin/env Rscript

# CD8-ATLAS-01 — Conventional CD8-only atlas.
# This executor script uses only the frozen CD8_entry_reviewed_v1 == KEEP
# cells. It produces provisional evidence and broad working annotations only.

options(stringsAsFactors = FALSE)
set.seed(20260827)

task_id <- "CD8-ATLAS-01"
base <- normalizePath(getwd(), mustWork = TRUE)
if (basename(base) != "atlas") {
  stop("Run from __MACHINE_ROOT_TO_CONFIGURE__/coronary_Tcell/atlas", call. = FALSE)
}

object_dir <- file.path(base, "objects")
table_dir <- file.path(base, "results", "tables")
figure_dir <- file.path(base, "results", "figures")
dir.create(table_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)

atlas_path <- file.path(object_dir, "atlas_Tcells_annotated.rds")
reviewed_path <- file.path(object_dir, "atlas_T_reviewed_v1_metadata.rds")
entry_path <- file.path(table_dir, "atlas_CD8_entry_reviewed_v1.csv")
decision_path <- file.path(table_dir, "atlas_CD8_entry_reviewed_v1_cluster_decisions.csv")
freeze_manifest_path <- file.path(table_dir, "atlas_CD8_entry_reviewed_v1_manifest.csv")
provisional_object_path <- file.path(object_dir, "atlas_CD8_only_provisional_v1.rds")

out_paths <- c(
  provisional_object = provisional_object_path,
  metadata = file.path(table_dir, "atlas_CD8_only_provisional_v1_metadata.csv"),
  cluster_markers = file.path(table_dir, "atlas_CD8_only_provisional_v1_cluster_markers.csv"),
  cluster_decisions = file.path(table_dir, "atlas_CD8_only_provisional_v1_cluster_decisions.csv"),
  cluster_x_dataset = file.path(table_dir, "atlas_CD8_only_provisional_v1_cluster_x_dataset.csv"),
  cluster_x_sample = file.path(table_dir, "atlas_CD8_only_provisional_v1_cluster_x_sample.csv"),
  qc_checks = file.path(table_dir, "atlas_CD8_only_provisional_v1_qc_checks.csv"),
  input_manifest = file.path(table_dir, "atlas_CD8_only_provisional_v1_input_manifest.csv"),
  cluster_x_marker = file.path(table_dir, "atlas_CD8_only_provisional_v1_cluster_x_marker.csv"),
  cluster_module_scores = file.path(table_dir, "atlas_CD8_only_provisional_v1_cluster_module_scores.csv"),
  boundary_evidence = file.path(table_dir, "atlas_CD8_only_provisional_v1_boundary_evidence.csv"),
  cluster_concentration = file.path(table_dir, "atlas_CD8_only_provisional_v1_cluster_concentration.csv"),
  resolution_grid = file.path(table_dir, "atlas_CD8_only_provisional_v1_resolution_grid.csv"),
  batch_diagnostics = file.path(table_dir, "atlas_CD8_only_provisional_v1_batch_diagnostics.csv"),
  cluster_x_reviewed_v1 = file.path(table_dir, "atlas_CD8_only_provisional_v1_cluster_x_reviewed_v1.csv"),
  umap_cluster = file.path(figure_dir, "atlas_CD8_only_provisional_v1_UMAP_cluster.png"),
  umap_annotation = file.path(figure_dir, "atlas_CD8_only_provisional_v1_UMAP_annotation.png"),
  umap_dataset = file.path(figure_dir, "atlas_CD8_only_provisional_v1_UMAP_dataset.png"),
  umap_sample = file.path(figure_dir, "atlas_CD8_only_provisional_v1_UMAP_sample.png"),
  dotplot_canonical = file.path(figure_dir, "atlas_CD8_only_provisional_v1_DotPlot_canonical.png"),
  dotplot_boundary = file.path(figure_dir, "atlas_CD8_only_provisional_v1_DotPlot_boundary.png"),
  featureplot_boundary = file.path(figure_dir, "atlas_CD8_only_provisional_v1_FeaturePlot_boundary.png"),
  featureplot_state = file.path(figure_dir, "atlas_CD8_only_provisional_v1_FeaturePlot_state.png")
)

if (any(file.exists(out_paths))) {
  stop(paste0(
    "Existing CD8-ATLAS-01 provisional output(s); refusing overwrite: ",
    paste(names(out_paths)[file.exists(out_paths)], collapse = ", ")
  ), call. = FALSE)
}

assert_true <- function(condition, message) {
  if (!isTRUE(condition)) stop(paste0("INPUT_GATE_FAIL: ", message), call. = FALSE)
  invisible(TRUE)
}
file_md5 <- function(path) as.character(unname(tools::md5sum(path)))
file_bytes <- function(path) as.numeric(file.info(path)$size)
as_bool <- function(x) {
  if (is.logical(x)) return(x)
  tolower(trimws(as.character(x))) %in% c("true", "t", "1", "yes", "y")
}
cluster_levels <- function(x) {
  z <- unique(as.character(x))
  if (length(z) > 0L && all(grepl("^-?[0-9]+$", z))) as.character(sort(as.integer(z))) else sort(z)
}
safe_resolution_name <- function(x) gsub("\\.", "_", formatC(x, format = "f", digits = 1L))
collapse_unique <- function(x, sep = ";") {
  x <- unique(as.character(x))
  x <- x[!is.na(x) & nzchar(x)]
  if (length(x) == 0L) "" else paste(x, collapse = sep)
}
fmt_num <- function(x, digits = 4L) {
  if (length(x) == 0L || is.na(x)) NA_character_ else formatC(x, format = "f", digits = digits)
}

cat("TASK_ID", task_id, "\n")
cat("START_TIME", format(Sys.time(), tz = "UTC"), "UTC\n")
cat("BASE", base, "\n")
cat("PRE_RUN_PROCESS_AUDIT", Sys.getenv("CD8_ATLAS_PROCESS_AUDIT", "not supplied"), "\n")
cat("PRE_RUN_SAME_NAME_OUTPUTS", "none observed by executor preflight", "\n")
cat("SELECTED_RESOLUTION_ENV", Sys.getenv("CD8_ATLAS_SELECTED_RESOLUTION", "automatic_grid_selection"), "\n")

required_packages <- c("Seurat", "ggplot2", "Matrix", "harmony", "patchwork", "RANN")
missing_packages <- required_packages[!vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)]
assert_true(length(missing_packages) == 0L, paste("Required package(s) unavailable:", paste(missing_packages, collapse = ", ")))
suppressPackageStartupMessages({
  library(Seurat)
  library(ggplot2)
  library(Matrix)
  library(harmony)
  library(patchwork)
})
cat("R_VERSION", R.version.string, "\n")
cat("SEURAT_VERSION", as.character(packageVersion("Seurat")), "\n")
cat("HARMONY_VERSION", as.character(packageVersion("harmony")), "\n")
cat("GGPlot2_VERSION", as.character(packageVersion("ggplot2")), "\n")

input_paths <- c(
  atlas_object = atlas_path,
  reviewed_metadata = reviewed_path,
  frozen_entry = entry_path,
  frozen_cluster_decisions = decision_path,
  frozen_entry_manifest = freeze_manifest_path
)
assert_true(all(file.exists(input_paths)), paste("Missing input file(s):", paste(names(input_paths)[!file.exists(input_paths)], collapse = ", ")))
expected_md5 <- c(
  atlas_object = "b67b6fb6eb175330897497dd49b8ee6e",
  reviewed_metadata = "3954056e4da167eadcce4e6639e25aac",
  frozen_entry = "666f0595dfd644771284e4b7f415889d",
  frozen_cluster_decisions = "c83db5edab5f30eca3d690218b17ee2e",
  frozen_entry_manifest = "c05dda84eb830aebf0f6452c6f672aa4"
)
observed_md5 <- vapply(input_paths, file_md5, character(1))
cat("INPUT_MD5\n")
for (nm in names(input_paths)) cat(nm, observed_md5[[nm]], "expected", expected_md5[[nm]], "\n")
assert_true(all(tolower(observed_md5) == tolower(expected_md5)), "Frozen input MD5 mismatch")

cat("READ_INPUTS\n")
atlas <- readRDS(atlas_path)
reviewed <- readRDS(reviewed_path)
entry <- read.csv(entry_path, check.names = FALSE, stringsAsFactors = FALSE)
frozen_cluster_decisions <- read.csv(decision_path, check.names = FALSE, stringsAsFactors = FALSE)
frozen_manifest <- read.csv(freeze_manifest_path, check.names = FALSE, stringsAsFactors = FALSE)

assert_true(inherits(atlas, "Seurat"), "T atlas is not a Seurat object")
assert_true(is.data.frame(reviewed), "reviewed-v1 metadata is not a data.frame")
assert_true(ncol(atlas) == 49783L, paste("T atlas cells:", ncol(atlas)))
assert_true(nrow(reviewed) == 49783L, paste("reviewed metadata rows:", nrow(reviewed)))
assert_true(nrow(entry) == 49783L, paste("entry rows:", nrow(entry)))
atlas_cells <- colnames(atlas)
assert_true(length(unique(atlas_cells)) == length(atlas_cells) && !anyNA(atlas_cells) && all(nzchar(atlas_cells)), "T atlas barcodes are not unique/non-missing")
assert_true(length(unique(reviewed$barcode)) == nrow(reviewed), "reviewed-v1 barcode field is duplicated")
assert_true(length(unique(entry$barcode)) == nrow(entry), "entry barcode field is duplicated")
assert_true(all(c("barcode", "CD8_entry_reviewed_v1", "CD8_entry_primary", "dataset", "sample_batch", "cluster") %in% colnames(entry)), "entry table missing required fields")
assert_true(all(c("barcode", "dataset", "sample_batch", "composition_eligible", "cluster", "t_lineage_reviewed", "t_subtype_reviewed", "t_state_reviewed", "t_annotation_confidence", "t_qc_flag_reviewed", "t_keep_for_subtype_analysis", "t_label_status") %in% colnames(reviewed)), "reviewed metadata missing required fields")
atlas_clusters <- as.character(Idents(atlas))
assert_true(setequal(unique(atlas_clusters), as.character(0:15)), "T atlas identities are not exactly 0-15")

entry_counts <- table(factor(as.character(entry$CD8_entry_reviewed_v1), levels = c("KEEP", "HOLD", "HOLD_MAIT", "DROP")))
assert_true(all(as.integer(entry_counts) == c(16323L, 8869L, 2663L, 21928L)), paste("entry counts:", paste(names(entry_counts), as.integer(entry_counts), sep = "=", collapse = "; ")))
keep_entry <- entry[as.character(entry$CD8_entry_reviewed_v1) == "KEEP", , drop = FALSE]
keep_barcodes <- unique(as.character(keep_entry$barcode))
assert_true(length(keep_barcodes) == 16323L, "KEEP barcode count is not 16323")
assert_true(sum(as_bool(entry$CD8_entry_primary)) == 16323L, "CD8_entry_primary is not exact")
assert_true(length(unique(keep_entry$dataset)) == 5L, "KEEP dataset coverage is not five")
assert_true(length(unique(keep_entry$sample_batch)) == 49L, "KEEP sample_batch coverage is not 49")
assert_true(sum(keep_entry$dataset == "GSE218166") == 0L, "GSE218166 is present in KEEP")
assert_true(all(as.character(entry$CD8_entry_reviewed_v1[as.character(entry$cluster) == "15"]) == "DROP"), "cluster 15 DROP boundary changed")
assert_true(sum(as.character(keep_entry$cluster) == "15") == 0L, "cluster 15 entered KEEP")

entry_idx <- match(atlas_cells, entry$barcode)
reviewed_idx <- match(atlas_cells, reviewed$barcode)
assert_true(!anyNA(entry_idx) && !anyNA(reviewed_idx), "atlas barcode missing from entry/reviewed metadata")
entry_aligned <- entry[entry_idx, , drop = FALSE]
reviewed_aligned <- reviewed[reviewed_idx, , drop = FALSE]
atlas_meta <- atlas@meta.data
assert_true(all(rownames(atlas_meta) == atlas_cells), "Seurat metadata rownames differ from barcodes")
assert_true(all(as.character(entry_aligned$barcode) == atlas_cells), "entry barcode alignment failed")
assert_true(all(as.character(reviewed_aligned$barcode) == atlas_cells), "reviewed barcode alignment failed")
assert_true(all(as.character(entry_aligned$dataset) == as.character(atlas_meta$dataset)), "entry dataset differs from atlas")
assert_true(all(as.character(entry_aligned$sample_batch) == as.character(atlas_meta$sample_batch)), "entry sample_batch differs from atlas")
assert_true(all(as.character(entry_aligned$cluster) == atlas_clusters), "entry cluster differs from atlas identity")
assert_true(all(as.character(reviewed_aligned$dataset) == as.character(atlas_meta$dataset)), "reviewed dataset differs from atlas")
assert_true(all(as.character(reviewed_aligned$sample_batch) == as.character(atlas_meta$sample_batch)), "reviewed sample_batch differs from atlas")
assert_true(all(as.character(reviewed_aligned$cluster) == atlas_clusters), "reviewed cluster differs from atlas identity")

keep_mask <- as.character(entry_aligned$CD8_entry_reviewed_v1) == "KEEP"
assert_true(sum(keep_mask) == 16323L, "aligned KEEP mask is not 16323")
keep_reviewed <- reviewed_aligned[keep_mask, , drop = FALSE]
assert_true(all(as_bool(keep_reviewed$t_keep_for_subtype_analysis)), "a KEEP cell is not marked subtype-analysis eligible")
assert_true(sum(keep_reviewed$t_subtype_reviewed == "MAIT_like_pending") == 0L, "MAIT_like_pending entered KEEP")
assert_true(sum(keep_reviewed$t_lineage_reviewed == "MAIT_like") == 0L, "MAIT_like lineage entered KEEP")
g184_keep <- keep_reviewed$dataset == "GSE184073"
assert_true(sum(g184_keep) == 382L, paste("GSE184073 KEEP count:", sum(g184_keep)))
assert_true(all(!as_bool(keep_reviewed$composition_eligible[g184_keep])), "GSE184073 composition eligibility was changed")
assert_true(sum(keep_reviewed$dataset == "GSE314596") == 13330L, "GSE314596 KEEP count is not 13330")

cat("INPUT_GATE_COUNTS", paste(names(entry_counts), as.integer(entry_counts), sep = "=", collapse = ";"), "\n")
cat("KEEP_DATASET_COUNTS\n")
print(table(keep_entry$dataset))
cat("KEEP_SAMPLE_BATCH_COUNT", length(unique(keep_entry$sample_batch)), "\n")
cat("GSE314596_KEEP_FRACTION", fmt_num(sum(keep_entry$dataset == "GSE314596") / nrow(keep_entry) * 100, 2), "%\n")

keep_cells <- keep_entry$barcode
atlas_keep_idx <- match(keep_cells, atlas_cells)
assert_true(!anyNA(atlas_keep_idx) && length(unique(atlas_keep_idx)) == 16323L, "KEEP-to-atlas barcode mapping is not one-to-one")
cat("SUBSET_KEEP\n")
cd8 <- subset(atlas, cells = keep_cells)
assert_true(ncol(cd8) == 16323L && setequal(colnames(cd8), keep_cells), "CD8 subset is not exact KEEP")
DefaultAssay(cd8) <- "RNA"
rna_layers <- Layers(cd8, assay = "RNA")
cat("RNA_LAYERS_BEFORE", paste(rna_layers, collapse = ","), "\n")
if (any(grepl("^(counts|data)\\.", rna_layers))) {
  cd8 <- JoinLayers(cd8, assay = "RNA")
  cat("RNA_LAYERS_JOINED", paste(Layers(cd8, assay = "RNA"), collapse = ","), "\n")
}

# Attach frozen entry/reviewed fields without changing the upstream object.
cd8_entry_idx <- match(colnames(cd8), entry$barcode)
cd8_reviewed_idx <- match(colnames(cd8), reviewed$barcode)
cd8$CD8_entry_reviewed_v1 <- as.character(entry$CD8_entry_reviewed_v1[cd8_entry_idx])
cd8$CD8_entry_primary <- as_bool(entry$CD8_entry_primary[cd8_entry_idx])
cd8$CD8_entry_role <- as.character(entry$CD8_entry_role[cd8_entry_idx])
cd8$CD8_entry_reason_v1 <- as.character(entry$CD8_entry_reason_v1[cd8_entry_idx])
cd8$reviewed_v1_lineage <- as.character(reviewed$t_lineage_reviewed[cd8_reviewed_idx])
cd8$reviewed_v1_subtype <- as.character(reviewed$t_subtype_reviewed[cd8_reviewed_idx])
cd8$reviewed_v1_state <- as.character(reviewed$t_state_reviewed[cd8_reviewed_idx])
cd8$reviewed_v1_composition_eligible <- as_bool(reviewed$composition_eligible[cd8_reviewed_idx])
cd8$reviewed_v1_entry_version <- "atlas_CD8_entry_reviewed_v1"
assert_true(all(cd8$CD8_entry_reviewed_v1 == "KEEP"), "subset does not contain only KEEP")

cat("NORMALIZE_RNA\n")
cd8 <- NormalizeData(cd8, assay = "RNA", normalization.method = "LogNormalize", scale.factor = 10000, verbose = FALSE)
cat("FIND_VARIABLE_FEATURES\n")
cd8 <- FindVariableFeatures(cd8, assay = "RNA", selection.method = "vst", nfeatures = min(3000L, nrow(cd8)), verbose = FALSE)
variable_features <- VariableFeatures(cd8)
assert_true(length(variable_features) >= 1000L, "too few variable features")
cat("VARIABLE_FEATURES", length(variable_features), "\n")
cd8 <- ScaleData(cd8, assay = "RNA", features = variable_features, verbose = FALSE)
cat("RUN_PCA\n")
cd8 <- RunPCA(cd8, assay = "RNA", features = variable_features, npcs = 50L, reduction.name = "cd8_pca", reduction.key = "CD8PC_", verbose = FALSE)
dims_use <- seq_len(min(30L, ncol(Embeddings(cd8, "cd8_pca"))))
assert_true(length(dims_use) >= 20L, "fewer than 20 PCA dimensions")
cat("PCA_DIMS_USED", paste(range(dims_use), collapse = ":"), "\n")

cat("RUN_HARMONY_SAMPLE_BATCH\n")
cd8 <- RunHarmony(cd8, group.by.vars = "sample_batch", reduction = "cd8_pca", dims.use = dims_use, reduction.save = "cd8_harmony", max_iter = 20, verbose = FALSE)
assert_true("cd8_harmony" %in% Reductions(cd8), "cd8_harmony reduction missing")
cat("RUN_UMAP_UNCORRECTED\n")
cd8 <- RunUMAP(cd8, reduction = "cd8_pca", dims = dims_use, reduction.name = "cd8_umap_pca", reduction.key = "CD8PCAUMAP_", n.neighbors = 30L, min.dist = 0.3, metric = "cosine", seed.use = 20260827, verbose = FALSE)
cat("RUN_UMAP_CORRECTED\n")
cd8 <- RunUMAP(cd8, reduction = "cd8_harmony", dims = dims_use, reduction.name = "cd8_umap_harmony", reduction.key = "CD8HARMUMAP_", n.neighbors = 30L, min.dist = 0.3, metric = "cosine", seed.use = 20260827, verbose = FALSE)
assert_true(all(c("cd8_umap_pca", "cd8_umap_harmony") %in% Reductions(cd8)), "required UMAP reductions missing")

batch_labels <- as.character(cd8$sample_batch)
dataset_labels <- as.character(cd8$dataset)
neighbor_diagnostic <- function(reduction_name, k = 20L) {
  emb <- Embeddings(cd8, reduction_name)[, dims_use, drop = FALSE]
  nn <- RANN::nn2(emb, k = k + 1L)$nn.idx[, -1L, drop = FALSE]
  same_sample <- rowMeans(matrix(batch_labels[nn], nrow = nrow(nn)) == batch_labels)
  same_dataset <- rowMeans(matrix(dataset_labels[nn], nrow = nrow(nn)) == dataset_labels)
  unique_sample <- apply(nn, 1L, function(ii) length(unique(batch_labels[ii])))
  data.frame(task_id = task_id, reduction = reduction_name, k_neighbors = k, n_cells = nrow(nn),
             metric = c("same_sample_batch_fraction", "same_dataset_fraction", "unique_sample_batch_count"),
             mean = c(mean(same_sample), mean(same_dataset), mean(unique_sample)),
             median = c(median(same_sample), median(same_dataset), median(unique_sample)),
             p90 = c(as.numeric(quantile(same_sample, 0.90)), as.numeric(quantile(same_dataset, 0.90)), as.numeric(quantile(unique_sample, 0.90))),
             stringsAsFactors = FALSE)
}
batch_diagnostics <- rbind(neighbor_diagnostic("cd8_pca"), neighbor_diagnostic("cd8_harmony"))
write.csv(batch_diagnostics, out_paths[["batch_diagnostics"]], row.names = FALSE, na = "")

cat("FIND_NEIGHBORS_CORRECTED\n")
cd8 <- FindNeighbors(cd8, reduction = "cd8_harmony", dims = dims_use, k.param = 20L, graph.name = "cd8_snn", verbose = FALSE)
assert_true("cd8_snn" %in% names(cd8@graphs), paste("cd8_snn graph missing; graphs:", paste(names(cd8@graphs), collapse = ",")))

cross_tab <- function(cluster, group, cluster_name = "cluster", group_name = "group") {
  x <- data.frame(cluster = as.character(cluster), group = as.character(group), stringsAsFactors = FALSE)
  tab <- as.data.frame(table(x$cluster, x$group), stringsAsFactors = FALSE)
  colnames(tab) <- c(cluster_name, group_name, "n_cells")
  ct <- aggregate(tab$n_cells, list(cluster = tab[[cluster_name]]), sum)
  names(ct) <- c(cluster_name, "cluster_total")
  gt <- aggregate(tab$n_cells, list(group = tab[[group_name]]), sum)
  names(gt) <- c(group_name, "group_total")
  tab <- merge(tab, ct, by = cluster_name, sort = FALSE)
  tab <- merge(tab, gt, by = group_name, sort = FALSE)
  tab$cluster_fraction <- ifelse(tab$cluster_total > 0, tab$n_cells / tab$cluster_total, NA_real_)
  tab$group_fraction <- ifelse(tab$group_total > 0, tab$n_cells / tab$group_total, NA_real_)
  tab[order(match(tab[[cluster_name]], cluster_levels(tab[[cluster_name]])), tab[[group_name]]), , drop = FALSE]
}

resolution_grid <- c(0.2, 0.4, 0.6, 0.8, 1.0)
requested_selected_resolution <- Sys.getenv("CD8_ATLAS_SELECTED_RESOLUTION", "")
if (nzchar(requested_selected_resolution)) {
  requested_selected_resolution <- as.numeric(requested_selected_resolution)
  assert_true(is.finite(requested_selected_resolution) && requested_selected_resolution %in% resolution_grid, "selected resolution is not in resolution grid")
}
marker_test_features <- variable_features
marker_test_min_pct <- 0.10
marker_test_logfc <- 0.25
marker_test_max_cells <- 2000L
resolution_results <- list()
resolution_marker_results <- list()

for (res in resolution_grid) {
  res_col <- paste0("cd8_cluster_res_", safe_resolution_name(res))
  cat("FIND_CLUSTERS", res, res_col, "\n")
  cd8 <- FindClusters(cd8, graph.name = "cd8_snn", resolution = res, algorithm = 1L, cluster.name = res_col, random.seed = 20260827, verbose = FALSE)
  assert_true(res_col %in% colnames(cd8@meta.data), paste("cluster column missing:", res_col))
  cl_res <- as.character(cd8@meta.data[[res_col]])
  cl_levels <- cluster_levels(cl_res)
  cl_sizes <- table(factor(cl_res, levels = cl_levels))
  cat("CLUSTER_COUNT", res, length(cl_levels), "\n")
  print(cl_sizes)
  Idents(cd8) <- factor(cl_res, levels = cl_levels)
  mk_res <- FindAllMarkers(cd8, assay = "RNA", features = marker_test_features, only.pos = TRUE, min.pct = marker_test_min_pct, logfc.threshold = marker_test_logfc, return.thresh = 0.05, test.use = "wilcox", max.cells.per.ident = marker_test_max_cells, verbose = FALSE)
  if (nrow(mk_res) > 0L) {
    fc_res_col <- if ("avg_log2FC" %in% colnames(mk_res)) "avg_log2FC" else "avg_logFC"
    mk_res <- mk_res[order(mk_res$p_val_adj, -mk_res[[fc_res_col]]), , drop = FALSE]
    mk_res$task_id <- task_id
    mk_res$provisional_resolution <- res
    mk_res$marker_test <- "Wilcoxon"
    mk_res$marker_test_max_cells_per_ident <- marker_test_max_cells
    mk_res$marker_test_min_pct <- marker_test_min_pct
    mk_res$marker_test_logfc_threshold <- marker_test_logfc
  } else {
    fc_res_col <- "avg_log2FC"
  }
  resolution_marker_results[[res_col]] <- mk_res
  marker_counts <- table(factor(if (nrow(mk_res) > 0L) as.character(mk_res$cluster) else character(0), levels = cl_levels))
  top10 <- if (nrow(mk_res) > 0L) do.call(rbind, lapply(split(mk_res, mk_res$cluster), function(d) head(d, 10L))) else data.frame()
  fc_top <- if (nrow(top10) > 0L) top10[[fc_res_col]] else numeric(0)
  pct_delta <- if (nrow(top10) > 0L && all(c("pct.1", "pct.2") %in% names(top10))) top10$pct.1 - top10$pct.2 else numeric(0)
  ds_tab <- cross_tab(cl_res, dataset_labels, "cluster", "dataset")
  sb_tab <- cross_tab(cl_res, batch_labels, "cluster", "sample_batch")
  ds_max <- tapply(ds_tab$cluster_fraction, ds_tab$cluster, max, na.rm = TRUE)
  sb_max <- tapply(sb_tab$cluster_fraction, sb_tab$cluster, max, na.rm = TRUE)
  marker_ge5 <- sum(as.integer(marker_counts) >= 5L)
  resolution_results[[res_col]] <- data.frame(
    task_id = task_id, resolution = res, cluster_column = res_col,
    n_clusters = length(cl_levels), min_cluster_cells = min(as.integer(cl_sizes)),
    median_cluster_cells = median(as.integer(cl_sizes)), max_cluster_cells = max(as.integer(cl_sizes)),
    n_clusters_lt_100_cells = sum(as.integer(cl_sizes) < 100L),
    n_marker_rows = nrow(mk_res), n_clusters_with_ge5_markers = marker_ge5,
    fraction_clusters_with_ge5_markers = marker_ge5 / length(cl_levels),
    median_markers_per_cluster = median(as.integer(marker_counts)),
    median_top10_avg_log2FC = if (length(fc_top) > 0L) median(fc_top, na.rm = TRUE) else NA_real_,
    median_top10_pct_delta = if (length(pct_delta) > 0L) median(pct_delta, na.rm = TRUE) else NA_real_,
    median_max_dataset_fraction = median(ds_max, na.rm = TRUE),
    p90_max_dataset_fraction = as.numeric(quantile(ds_max, 0.90, names = FALSE)),
    n_clusters_max_dataset_fraction_ge_0_80 = sum(ds_max >= 0.80),
    median_max_sample_batch_fraction = median(sb_max, na.rm = TRUE),
    p90_max_sample_batch_fraction = as.numeric(quantile(sb_max, 0.90, names = FALSE)),
    n_clusters_max_sample_batch_fraction_ge_0_50 = sum(sb_max >= 0.50),
    stringsAsFactors = FALSE
  )
  gc(verbose = FALSE)
}
resolution_summary <- do.call(rbind, resolution_results)
resolution_summary <- resolution_summary[order(resolution_summary$resolution), , drop = FALSE]
eligible_resolution <- resolution_summary$n_clusters >= 8L & resolution_summary$n_clusters <= 20L &
  resolution_summary$n_clusters_lt_100_cells <= pmax(2L, ceiling(0.20 * resolution_summary$n_clusters)) &
  resolution_summary$fraction_clusters_with_ge5_markers >= 0.75
resolution_summary$selection_eligible_by_executor_heuristic <- eligible_resolution
resolution_summary$selection_score <- ifelse(eligible_resolution,
  resolution_summary$fraction_clusters_with_ge5_markers - 0.25 * (resolution_summary$n_clusters_lt_100_cells / resolution_summary$n_clusters), NA_real_)
if (nzchar(as.character(requested_selected_resolution))) {
  selected_resolution <- requested_selected_resolution
  selected_reason <- "Executor-specified grid value; provisional only."
} else if (any(eligible_resolution)) {
  eligible_rows <- which(eligible_resolution)
  target_mid <- median(resolution_grid)
  selected_row <- eligible_rows[order(-resolution_summary$selection_score[eligible_rows], abs(resolution_summary$resolution[eligible_rows] - target_mid), resolution_summary$resolution[eligible_rows])][1L]
  selected_resolution <- resolution_summary$resolution[selected_row]
  selected_reason <- "Predeclared bounded heuristic: 8-20 clusters, limited <100-cell fragmentation, >=75% clusters with >=5 positive markers; ties favor grid midpoint."
} else {
  selected_resolution <- median(resolution_grid)
  selected_reason <- "No grid value met every bounded heuristic; grid midpoint retained for provisional review and flagged."
}
selected_col <- paste0("cd8_cluster_res_", safe_resolution_name(selected_resolution))
assert_true(selected_col %in% names(resolution_marker_results), paste("selected resolution missing:", selected_col))
selected_clusters <- as.character(cd8@meta.data[[selected_col]])
selected_cluster_levels <- cluster_levels(selected_clusters)
Idents(cd8) <- factor(selected_clusters, levels = selected_cluster_levels)
resolution_summary$selected_provisional_resolution <- resolution_summary$resolution == selected_resolution
resolution_summary$selection_reason <- selected_reason
resolution_summary$selection_status <- "provisional_awaiting_orchestrator_review"
write.csv(resolution_summary, out_paths[["resolution_grid"]], row.names = FALSE, na = "")
cat("SELECTED_PROVISIONAL_RESOLUTION", selected_resolution, "\n")
cat("SELECTION_REASON", selected_reason, "\n")

marker_results <- resolution_marker_results[[selected_col]]
assert_true(nrow(marker_results) > 0L, "selected resolution has no positive cluster-vs-rest markers")
fc_col <- if ("avg_log2FC" %in% names(marker_results)) "avg_log2FC" else "avg_logFC"

marker_groups <- list(
  T_lineage = c("CD3D", "CD3E", "TRAC"),
  CD8 = c("CD8A", "CD8B"),
  CD4 = c("CD4"),
  naive_memory = c("CCR7", "SELL", "IL7R", "TCF7", "LEF1", "LTB", "MAL"),
  GZMK_memory_effector = c("GZMK", "CCL5", "IL7R", "LTB", "MAL", "CCR7", "SELL"),
  cytotoxic = c("NKG7", "CCL5", "PRF1", "GZMB", "GNLY", "GZMH", "FGFBP2", "CX3CR1"),
  Temra = c("FGFBP2", "CX3CR1", "KLRD1", "FCGR3A", "GNLY", "NKG7"),
  gammadelta = c("TRDC", "TRGC1", "TRGC2"),
  MAIT_like = c("KLRB1", "SLC4A10", "ZBTB16", "TRAV1-2"),
  NK_like = c("NKG7", "GNLY", "KLRD1", "FCGR3A", "KLRF1", "NCAM1", "NCR1"),
  myeloid_contamination = c("TYROBP", "LST1", "FCER1G", "CTSS", "LYZ", "S100A8", "S100A9", "CD68"),
  proliferation = c("MKI67", "TOP2A", "STMN1", "TYMS", "UBE2C"),
  IFN_response = c("IFIT1", "ISG15", "MX1", "IFIT3", "IFITM1", "IFITM3", "IFI6", "OAS1", "OASL", "RSAD2")
)
gene_features <- rownames(cd8[["RNA"]])
marker_requested <- unique(unlist(marker_groups, use.names = FALSE))
marker_resolved <- vapply(marker_requested, function(x) if (x %in% gene_features) x else NA_character_, character(1))
cat("MARKER_AVAILABILITY", sum(!is.na(marker_resolved)), "/", length(marker_resolved), "\n")
data_matrix <- LayerData(cd8, assay = "RNA", layer = "data")
assert_true(ncol(data_matrix) == ncol(cd8) && all(colnames(data_matrix) == colnames(cd8)), "RNA data layer alignment failed")

cell_module_hits <- matrix(NA_real_, nrow = ncol(cd8), ncol = length(marker_groups), dimnames = list(colnames(cd8), names(marker_groups)))
cell_module_scores <- matrix(NA_real_, nrow = ncol(cd8), ncol = length(marker_groups), dimnames = list(colnames(cd8), names(marker_groups)))
module_rows <- list(); row_i <- 0L
for (module_name in names(marker_groups)) {
  requested <- marker_groups[[module_name]]
  resolved <- unique(na.omit(marker_resolved[match(requested, marker_requested)]))
  if (length(resolved) > 0L) {
    hit_count <- Matrix::colSums(data_matrix[resolved, , drop = FALSE] > 0)
    score <- Matrix::colMeans(data_matrix[resolved, , drop = FALSE])
    cell_module_hits[, module_name] <- as.numeric(hit_count)
    cell_module_scores[, module_name] <- as.numeric(score)
  } else {
    hit_count <- rep(NA_real_, ncol(cd8)); score <- rep(NA_real_, ncol(cd8))
  }
  for (cl in selected_cluster_levels) {
    idx <- which(selected_clusters == cl); h <- hit_count[idx]; s <- score[idx]; row_i <- row_i + 1L
    module_rows[[row_i]] <- data.frame(
      task_id = task_id, provisional_resolution = selected_resolution, cluster = cl, n_cells = length(idx),
      module = module_name, genes_requested = collapse_unique(requested), genes_used = collapse_unique(resolved),
      n_genes_used = length(resolved),
      mean_expression = if (all(is.na(s))) NA_real_ else mean(s, na.rm = TRUE),
      median_expression = if (all(is.na(s))) NA_real_ else median(s, na.rm = TRUE),
      mean_marker_hits = if (all(is.na(h))) NA_real_ else mean(h, na.rm = TRUE),
      pct_cells_ge_1_hit = if (all(is.na(h))) NA_real_ else 100 * mean(h >= 1, na.rm = TRUE),
      pct_cells_ge_2_hits = if (all(is.na(h))) NA_real_ else 100 * mean(h >= 2, na.rm = TRUE),
      stringsAsFactors = FALSE
    )
  }
}
cluster_module_scores <- do.call(rbind, module_rows)
write.csv(cluster_module_scores, out_paths[["cluster_module_scores"]], row.names = FALSE, na = "")

for (module_name in names(marker_groups)) {
  cd8@meta.data[[paste0("cd8_module_", module_name, "_hits")]] <- as.numeric(cell_module_hits[, module_name])
  cd8@meta.data[[paste0("cd8_module_", module_name, "_score")]] <- as.numeric(cell_module_scores[, module_name])
}
module_lookup <- function(module_name, field) {
  z <- cluster_module_scores[cluster_module_scores$module == module_name, c("cluster", field), drop = FALSE]
  x <- z[[2L]]; names(x) <- z$cluster; x[selected_cluster_levels]
}
base_modules <- c("naive_memory", "GZMK_memory_effector", "cytotoxic", "Temra")
base_means <- sapply(base_modules, function(m) module_lookup(m, "mean_expression"))
base_hit_pct <- sapply(base_modules, function(m) module_lookup(m, "pct_cells_ge_2_hits"))
base_composite <- matrix(NA_real_, nrow = length(selected_cluster_levels), ncol = length(base_modules), dimnames = list(selected_cluster_levels, base_modules))
scale01 <- function(x) {
  if (all(is.na(x))) return(rep(NA_real_, length(x)))
  lo <- min(x, na.rm = TRUE); hi <- max(x, na.rm = TRUE)
  if (!is.finite(lo) || hi <= lo) rep(0, length(x)) else (x - lo) / (hi - lo)
}
for (cl in selected_cluster_levels) base_composite[cl, ] <- 0.5 * scale01(as.numeric(base_means[cl, ])) + 0.5 * scale01(as.numeric(base_hit_pct[cl, ]))

state_cycling_pct <- module_lookup("proliferation", "pct_cells_ge_2_hits")
state_ifn_pct <- module_lookup("IFN_response", "pct_cells_ge_2_hits")
reviewed_state_cycling_cell <- tolower(as.character(cd8$reviewed_v1_state)) == "cycling"
reviewed_state_ifn_cell <- tolower(as.character(cd8$reviewed_v1_state)) == "ifn_high"
reviewed_state_cycling_fraction <- tapply(reviewed_state_cycling_cell, selected_clusters, mean)[selected_cluster_levels]
reviewed_state_ifn_fraction <- tapply(reviewed_state_ifn_cell, selected_clusters, mean)[selected_cluster_levels]
cd4_pct <- module_lookup("CD4", "pct_cells_ge_1_hit")
gammadelta_pct <- module_lookup("gammadelta", "pct_cells_ge_2_hits")
mait_pct <- module_lookup("MAIT_like", "pct_cells_ge_2_hits")
nk_pct <- module_lookup("NK_like", "pct_cells_ge_2_hits")
myeloid_pct <- module_lookup("myeloid_contamination", "pct_cells_ge_2_hits")
t_lineage_pct <- module_lookup("T_lineage", "pct_cells_ge_2_hits")
cd8_pct <- module_lookup("CD8", "pct_cells_ge_1_hit")

annotation_map <- setNames(rep("provisional_unresolved", length(selected_cluster_levels)), selected_cluster_levels)
annotation_rule_map <- setNames(rep("insufficient_or_competing_multi_marker_evidence", length(selected_cluster_levels)), selected_cluster_levels)
state_cycling_map <- setNames(reviewed_state_cycling_fraction >= 0.5, selected_cluster_levels)
state_ifn_map <- setNames(reviewed_state_ifn_fraction >= 0.5, selected_cluster_levels)
boundary_map <- setNames(rep("", length(selected_cluster_levels)), selected_cluster_levels)
top_module_map <- setNames(rep(NA_character_, length(selected_cluster_levels)), selected_cluster_levels)
second_module_map <- setNames(rep(NA_character_, length(selected_cluster_levels)), selected_cluster_levels)
margin_map <- setNames(rep(NA_real_, length(selected_cluster_levels)), selected_cluster_levels)
annotation_rows <- list()

for (cl in selected_cluster_levels) {
  comp <- base_composite[cl, ]; ord <- order(comp, decreasing = TRUE, na.last = NA)
  top_module <- if (length(ord) >= 1L) names(comp)[ord[1L]] else NA_character_
  second_module <- if (length(ord) >= 2L) names(comp)[ord[2L]] else NA_character_
  top_value <- if (length(ord) >= 1L) comp[ord[1L]] else NA_real_
  second_value <- if (length(ord) >= 2L) comp[ord[2L]] else NA_real_
  margin <- if (is.finite(top_value) && is.finite(second_value)) top_value - second_value else NA_real_
  top_module_map[[cl]] <- top_module; second_module_map[[cl]] <- second_module; margin_map[[cl]] <- margin
  flags <- character(0)
  if (is.finite(cd4_pct[[cl]]) && cd4_pct[[cl]] >= 5) flags <- c(flags, "CD4_boundary")
  if (is.finite(gammadelta_pct[[cl]]) && gammadelta_pct[[cl]] >= 5) flags <- c(flags, "gammadelta_boundary")
  if (is.finite(mait_pct[[cl]]) && mait_pct[[cl]] >= 5) flags <- c(flags, "MAIT_like_boundary")
  if (is.finite(myeloid_pct[[cl]]) && myeloid_pct[[cl]] >= 5) flags <- c(flags, "myeloid_contamination_boundary")
  if (is.finite(nk_pct[[cl]]) && nk_pct[[cl]] >= 20) flags <- c(flags, "NK_like_program")
  boundary_map[[cl]] <- collapse_unique(flags)
  support_ok <- is.finite(top_value) && is.finite(margin) && margin >= 0.05 && is.finite(base_hit_pct[cl, top_module])
  if (support_ok) {
    top_hit <- base_hit_pct[cl, top_module]
    if (top_module == "naive_memory" && top_hit >= 20) {
      annotation_map[[cl]] <- "provisional_naive_Tcm_like"; annotation_rule_map[[cl]] <- "naive_memory_multi_marker_top_with_ge20pct_two_hit_support"
    } else if (top_module == "GZMK_memory_effector" && top_hit >= 15) {
      annotation_map[[cl]] <- "provisional_GZMK_memory_effector_like"; annotation_rule_map[[cl]] <- "GZMK_memory_effector_multi_marker_top_with_ge15pct_two_hit_support"
    } else if (top_module == "Temra" && top_hit >= 10 && is.finite(base_hit_pct[cl, "cytotoxic"]) && base_hit_pct[cl, "cytotoxic"] >= 10) {
      annotation_map[[cl]] <- "provisional_Temra_like"; annotation_rule_map[[cl]] <- "Temra_multi_marker_top_with_cytotoxic_support"
    } else if (top_module == "cytotoxic" && top_hit >= 20) {
      annotation_map[[cl]] <- "provisional_cytotoxic_like"; annotation_rule_map[[cl]] <- "cytotoxic_multi_marker_top_with_ge20pct_two_hit_support"
    }
  }
  if (nzchar(boundary_map[[cl]]) && grepl("CD4_boundary|gammadelta_boundary|MAIT_like_boundary|myeloid_contamination_boundary", boundary_map[[cl]])) {
    annotation_map[[cl]] <- "provisional_unresolved"; annotation_rule_map[[cl]] <- "competing_lineage_boundary_requires_orchestrator_review"
  }
  mk <- marker_results[as.character(marker_results$cluster) == cl, , drop = FALSE]
  annotation_rows[[length(annotation_rows) + 1L]] <- data.frame(
    task_id = task_id, provisional_resolution = selected_resolution, cluster = cl, n_cells = sum(selected_clusters == cl),
    provisional_annotation = annotation_map[[cl]], provisional_annotation_rule = annotation_rule_map[[cl]],
    provisional_cycling_state = isTRUE(state_cycling_map[[cl]]), provisional_IFN_high_state = isTRUE(state_ifn_map[[cl]]),
    reviewed_v1_cycling_fraction = reviewed_state_cycling_fraction[[cl]], reviewed_v1_IFN_high_fraction = reviewed_state_ifn_fraction[[cl]],
    top_base_module = top_module_map[[cl]], second_base_module = second_module_map[[cl]], base_module_composite_margin = margin_map[[cl]],
    reviewed_v1_subtypes = collapse_unique(cd8$reviewed_v1_subtype[selected_clusters == cl]),
    reviewed_v1_states = collapse_unique(cd8$reviewed_v1_state[selected_clusters == cl]),
    top_cluster_markers = collapse_unique(head(mk$gene, 10L)),
    T_lineage_pct_ge_2_hits = t_lineage_pct[[cl]], CD8_pct_ge_1_hit = cd8_pct[[cl]], CD4_pct_ge_1_hit = cd4_pct[[cl]],
    gammadelta_pct_ge_2_hits = gammadelta_pct[[cl]], MAIT_like_pct_ge_2_hits = mait_pct[[cl]], NK_like_pct_ge_2_hits = nk_pct[[cl]],
    myeloid_pct_ge_2_hits = myeloid_pct[[cl]], proliferation_pct_ge_2_hits = state_cycling_pct[[cl]], IFN_response_pct_ge_2_hits = state_ifn_pct[[cl]],
    boundary_flags = boundary_map[[cl]], stringsAsFactors = FALSE
  )
}
cluster_decisions <- do.call(rbind, annotation_rows)

cd8$cd8_only_cluster <- factor(selected_clusters, levels = selected_cluster_levels)
cd8$cd8_provisional_annotation <- unname(annotation_map[selected_clusters])
cd8$cd8_provisional_cycling_state <- unname(state_cycling_map[selected_clusters])
cd8$cd8_provisional_IFN_high_state <- unname(state_ifn_map[selected_clusters])
cd8$cd8_provisional_resolution <- selected_resolution
cd8$cd8_provisional_status <- "provisional_awaiting_orchestrator_review"
cd8$cd8_reviewed_v1_cycling_state <- reviewed_state_cycling_cell
cd8$cd8_reviewed_v1_IFN_high_state <- reviewed_state_ifn_cell

cluster_markers <- marker_results
cluster_markers$provisional_cluster <- as.character(cluster_markers$cluster)
cluster_markers$provisional_annotation <- unname(annotation_map[as.character(cluster_markers$cluster)])
cluster_markers$annotation_status <- "provisional_awaiting_orchestrator_review"
cluster_markers <- cluster_markers[, c("task_id", "provisional_resolution", "provisional_cluster", "provisional_annotation", setdiff(names(cluster_markers), c("task_id", "provisional_resolution", "provisional_cluster", "provisional_annotation"))), drop = FALSE]

cluster_x_dataset <- cross_tab(selected_clusters, cd8$dataset, "cluster", "dataset")
cluster_x_sample <- cross_tab(selected_clusters, cd8$sample_batch, "cluster", "sample_batch")
cluster_x_reviewed_v1 <- cross_tab(selected_clusters, cd8$reviewed_v1_subtype, "cluster", "reviewed_v1_subtype")
write.csv(cluster_x_dataset, out_paths[["cluster_x_dataset"]], row.names = FALSE, na = "")
write.csv(cluster_x_sample, out_paths[["cluster_x_sample"]], row.names = FALSE, na = "")
write.csv(cluster_x_reviewed_v1, out_paths[["cluster_x_reviewed_v1"]], row.names = FALSE, na = "")

concentration_rows <- lapply(selected_cluster_levels, function(cl) {
  ds <- cluster_x_dataset[cluster_x_dataset$cluster == cl, , drop = FALSE]
  sb <- cluster_x_sample[cluster_x_sample$cluster == cl, , drop = FALSE]
  ds <- ds[order(ds$cluster_fraction, decreasing = TRUE), , drop = FALSE]
  sb <- sb[order(sb$cluster_fraction, decreasing = TRUE), , drop = FALSE]
  data.frame(task_id = task_id, provisional_resolution = selected_resolution, cluster = cl, n_cells = sum(selected_clusters == cl),
             provisional_annotation = annotation_map[[cl]], max_dataset = ds$dataset[[1L]], max_dataset_n = ds$n_cells[[1L]],
             max_dataset_fraction = ds$cluster_fraction[[1L]], max_sample_batch = sb$sample_batch[[1L]], max_sample_batch_n = sb$n_cells[[1L]],
             max_sample_batch_fraction = sb$cluster_fraction[[1L]], stringsAsFactors = FALSE)
})
cluster_concentration <- do.call(rbind, concentration_rows)
write.csv(cluster_concentration, out_paths[["cluster_concentration"]], row.names = FALSE, na = "")
for (nm in c("max_dataset", "max_dataset_n", "max_dataset_fraction", "max_sample_batch", "max_sample_batch_n", "max_sample_batch_fraction")) {
  cluster_decisions[[nm]] <- cluster_concentration[[nm]][match(cluster_decisions$cluster, cluster_concentration$cluster)]
}

cluster_markers$provisional_resolution <- selected_resolution
write.csv(cluster_markers, out_paths[["cluster_markers"]], row.names = FALSE)
write.csv(cluster_decisions, out_paths[["cluster_decisions"]], row.names = FALSE, na = "")

cluster_marker_rows <- list(); row_i <- 0L
for (cl in selected_cluster_levels) {
  idx <- which(selected_clusters == cl)
  for (marker_name in marker_requested) {
    row_i <- row_i + 1L
    resolved <- unname(marker_resolved[[marker_name]])
    values <- if (!is.na(resolved)) as.numeric(data_matrix[resolved, idx, drop = TRUE]) else numeric(0)
    cluster_marker_rows[[row_i]] <- data.frame(
      task_id = task_id, provisional_resolution = selected_resolution, cluster = cl, n_cells = length(idx), marker = marker_name,
      marker_group = collapse_unique(names(marker_groups)[vapply(marker_groups, function(x) marker_name %in% x, logical(1))]),
      resolved_feature = ifelse(is.na(resolved), "", resolved), available_in_RNA = !is.na(resolved), assay = "RNA", layer = "data",
      average_normalized_expression = if (!is.na(resolved)) mean(values) else NA_real_,
      median_normalized_expression = if (!is.na(resolved)) median(values) else NA_real_,
      pct_cells_expressing = if (!is.na(resolved)) 100 * mean(values > 0) else NA_real_,
      stringsAsFactors = FALSE
    )
  }
}
cluster_x_marker <- do.call(rbind, cluster_marker_rows)
write.csv(cluster_x_marker, out_paths[["cluster_x_marker"]], row.names = FALSE, na = "")

boundary_evidence <- cluster_module_scores[cluster_module_scores$module %in% c("gammadelta", "MAIT_like", "NK_like", "myeloid_contamination", "proliferation", "IFN_response"), , drop = FALSE]
boundary_evidence$boundary_role <- ifelse(boundary_evidence$module %in% c("proliferation", "IFN_response"), "state_only", "lineage_or_contamination_boundary")
boundary_evidence$review_status <- "provisional_evidence_awaiting_orchestrator_review"
write.csv(boundary_evidence, out_paths[["boundary_evidence"]], row.names = FALSE, na = "")

high_complexity_threshold <- as.numeric(quantile(as.numeric(cd8$nFeature_RNA), 0.99, na.rm = TRUE, names = FALSE))
high_complexity_flag <- as.numeric(cd8$nFeature_RNA) >= high_complexity_threshold
doublet_flag <- if ("doublet_call" %in% names(cd8@meta.data)) !is.na(cd8$doublet_call) & tolower(as.character(cd8$doublet_call)) != "singlet" else rep(NA, ncol(cd8))
contam_flag <- if ("contamination_flag_v2" %in% names(cd8@meta.data)) {
  z <- tolower(as.character(cd8$contamination_flag_v2)); !is.na(z) & z %in% c("true", "yes", "contaminated", "myeloid_contaminated", "high_contamination")
} else rep(NA, ncol(cd8))
cluster_decisions$n_high_complexity_99pct <- integer(nrow(cluster_decisions))
cluster_decisions$pct_high_complexity_99pct <- numeric(nrow(cluster_decisions))
cluster_decisions$n_source_doublet_non_singlet <- integer(nrow(cluster_decisions))
cluster_decisions$pct_source_doublet_non_singlet <- numeric(nrow(cluster_decisions))
cluster_decisions$n_source_contamination_flag <- integer(nrow(cluster_decisions))
cluster_decisions$pct_source_contamination_flag <- numeric(nrow(cluster_decisions))
cluster_decisions$high_complexity_threshold_nFeature_RNA <- numeric(nrow(cluster_decisions))
cluster_decisions$source_doublet_field <- character(nrow(cluster_decisions))
cluster_decisions$source_contamination_field <- character(nrow(cluster_decisions))
for (i in seq_len(nrow(cluster_decisions))) {
  idx <- which(selected_clusters == cluster_decisions$cluster[[i]])
  cluster_decisions$n_high_complexity_99pct[[i]] <- sum(high_complexity_flag[idx], na.rm = TRUE)
  cluster_decisions$pct_high_complexity_99pct[[i]] <- 100 * mean(high_complexity_flag[idx], na.rm = TRUE)
  cluster_decisions$n_source_doublet_non_singlet[[i]] <- sum(doublet_flag[idx], na.rm = TRUE)
  cluster_decisions$pct_source_doublet_non_singlet[[i]] <- if (all(is.na(doublet_flag[idx]))) NA_real_ else 100 * mean(doublet_flag[idx], na.rm = TRUE)
  cluster_decisions$n_source_contamination_flag[[i]] <- sum(contam_flag[idx], na.rm = TRUE)
  cluster_decisions$pct_source_contamination_flag[[i]] <- if (all(is.na(contam_flag[idx]))) NA_real_ else 100 * mean(contam_flag[idx], na.rm = TRUE)
  cluster_decisions$high_complexity_threshold_nFeature_RNA[[i]] <- high_complexity_threshold
  cluster_decisions$source_doublet_field[[i]] <- ifelse("doublet_call" %in% names(cd8@meta.data), "doublet_call", "unavailable")
  cluster_decisions$source_contamination_field[[i]] <- ifelse("contamination_flag_v2" %in% names(cd8@meta.data), "contamination_flag_v2", "unavailable")
}
cluster_decisions <- cluster_decisions[match(selected_cluster_levels, cluster_decisions$cluster), , drop = FALSE]
write.csv(cluster_decisions, out_paths[["cluster_decisions"]], row.names = FALSE, na = "")

saveRDS(cd8, provisional_object_path, compress = TRUE)
cat("SAVED_OBJECT", provisional_object_path, "bytes", file_bytes(provisional_object_path), "md5", file_md5(provisional_object_path), "\n")

theme_cd8 <- theme_minimal(base_size = 11) + theme(
  plot.title = element_text(face = "bold", colour = "#1F2933"),
  plot.subtitle = element_text(colour = "#52606D"),
  panel.grid.minor = element_blank(),
  legend.title = element_text(colour = "#1F2933"),
  legend.text = element_text(colour = "#1F2933")
)
save_plot <- function(plot, path, width, height) ggsave(filename = path, plot = plot, width = width, height = height, units = "in", dpi = 180, bg = "white", limitsize = FALSE)
cluster_palette <- setNames(grDevices::hcl.colors(length(selected_cluster_levels), palette = "Dark 3"), selected_cluster_levels)
annotation_levels <- sort(unique(as.character(cd8$cd8_provisional_annotation)))
annotation_palette <- setNames(rep(c("#2F6690", "#7A5195", "#D97706", "#B33C86", "#5F6F52", "#667085"), length.out = length(annotation_levels)), annotation_levels)
dataset_levels <- sort(unique(as.character(cd8$dataset)))
dataset_palette <- setNames(rep(c("#2F6690", "#D97706", "#7A5195", "#5F6F52", "#B33C86"), length.out = length(dataset_levels)), dataset_levels)
sample_levels <- sort(unique(as.character(cd8$sample_batch)))
sample_palette <- setNames(grDevices::hcl.colors(length(sample_levels), palette = "Dynamic"), sample_levels)
plot_suffix <- paste0("CD8-only provisional atlas | n=", ncol(cd8), " | res=", formatC(selected_resolution, format = "f", digits = 1), " | corrected UMAP")

save_plot(DimPlot(cd8, reduction = "cd8_umap_harmony", group.by = "cd8_only_cluster", label = TRUE, repel = TRUE, raster = TRUE) +
            scale_color_manual(values = cluster_palette, drop = FALSE) + ggtitle("CD8-only provisional clusters", subtitle = plot_suffix) + theme_cd8,
          out_paths[["umap_cluster"]], 10, 8)
save_plot(DimPlot(cd8, reduction = "cd8_umap_harmony", group.by = "cd8_provisional_annotation", label = TRUE, repel = TRUE, raster = TRUE) +
            scale_color_manual(values = annotation_palette, drop = FALSE) + ggtitle("CD8-only provisional broad annotation", subtitle = plot_suffix) + theme_cd8,
          out_paths[["umap_annotation"]], 10, 8)
save_plot(DimPlot(cd8, reduction = "cd8_umap_harmony", group.by = "dataset", label = FALSE, raster = TRUE) +
            scale_color_manual(values = dataset_palette, drop = FALSE) + ggtitle("CD8-only atlas by dataset", subtitle = paste0(plot_suffix, " | no disease comparison")) + theme_cd8,
          out_paths[["umap_dataset"]], 10, 8)
save_plot(DimPlot(cd8, reduction = "cd8_umap_harmony", group.by = "sample_batch", label = FALSE, raster = TRUE) +
            scale_color_manual(values = sample_palette, drop = FALSE, guide = "none") + ggtitle("CD8-only atlas by sample_batch", subtitle = paste0(plot_suffix, " | 49 sample_batch values")) + theme_cd8,
          out_paths[["umap_sample"]], 10, 8)

canonical_groups <- lapply(marker_groups[c("T_lineage", "CD8", "CD4", "naive_memory", "GZMK_memory_effector", "cytotoxic", "Temra")], function(x) intersect(unique(x), gene_features))
boundary_groups <- lapply(marker_groups[c("gammadelta", "MAIT_like", "NK_like", "myeloid_contamination", "proliferation", "IFN_response")], function(x) intersect(unique(x), gene_features))
canonical_groups <- canonical_groups[lengths(canonical_groups) > 0L]
boundary_groups <- boundary_groups[lengths(boundary_groups) > 0L]
canonical_plot_features <- unique(unlist(canonical_groups, use.names = FALSE))
boundary_plot_features <- unique(unlist(boundary_groups, use.names = FALSE))
if (length(canonical_plot_features) > 0L) save_plot(DotPlot(cd8, assay = "RNA", features = canonical_plot_features, group.by = "cd8_only_cluster", dot.scale = 5) + scale_color_gradient(low = "#F2F4F7", high = "#2F6690") + RotatedAxis() + ggtitle("Canonical CD8-only marker DotPlot", subtitle = "Average normalized RNA expression and detection fraction by provisional cluster") + theme_cd8, out_paths[["dotplot_canonical"]], 18, 8)
if (length(boundary_plot_features) > 0L) save_plot(DotPlot(cd8, assay = "RNA", features = boundary_plot_features, group.by = "cd8_only_cluster", dot.scale = 5) + scale_color_gradient(low = "#F2F4F7", high = "#B33C86") + RotatedAxis() + ggtitle("CD8-only boundary and state DotPlot", subtitle = "γδT, MAIT-like, NK-like, myeloid, cycling and IFN-response evidence") + theme_cd8, out_paths[["dotplot_boundary"]], 18, 8)

feature_boundary <- intersect(c("CD8A", "CD8B", "CD4", "TRDC", "SLC4A10", "NKG7", "TYROBP"), gene_features)
feature_state <- intersect(c("MKI67", "TOP2A", "IFIT1", "ISG15", "GZMK", "CCL5"), gene_features)
if (length(feature_boundary) > 0L) save_plot(FeaturePlot(cd8, assay = "RNA", reduction = "cd8_umap_harmony", features = feature_boundary, ncol = 3, order = TRUE, raster = TRUE, combine = TRUE) & theme_cd8, out_paths[["featureplot_boundary"]], 14, 10)
if (length(feature_state) > 0L) save_plot(FeaturePlot(cd8, assay = "RNA", reduction = "cd8_umap_harmony", features = feature_state, ncol = 3, order = TRUE, raster = TRUE, combine = TRUE) & theme_cd8, out_paths[["featureplot_state"]], 14, 10)

metadata_out <- as.data.frame(cd8@meta.data, check.names = FALSE, stringsAsFactors = FALSE)
metadata_out$barcode <- rownames(metadata_out)
metadata_out <- metadata_out[, c("barcode", setdiff(names(metadata_out), "barcode")), drop = FALSE]
metadata_names <- names(metadata_out)
metadata_name_keys <- tolower(metadata_names)
metadata_name_occurrence <- ave(seq_along(metadata_name_keys), metadata_name_keys, FUN = seq_along)
names(metadata_out) <- ifelse(metadata_name_occurrence == 1L, metadata_names, paste0(metadata_names, "__dup", metadata_name_occurrence))
write.csv(metadata_out, out_paths[["metadata"]], row.names = FALSE, na = "")

input_manifest <- data.frame(
  task_id = task_id, input_role = names(input_paths), path = unname(input_paths), exists = file.exists(input_paths),
  size_bytes = vapply(input_paths, file_bytes, numeric(1)), observed_md5 = unname(observed_md5),
  expected_md5 = unname(expected_md5[names(input_paths)]),
  md5_status = ifelse(tolower(unname(observed_md5)) == tolower(unname(expected_md5[names(input_paths)])), "MATCH", "MISMATCH"),
  provenance = c("frozen reviewed-v1 T atlas", "frozen reviewed-v1 metadata", "frozen CD8 entry table", "frozen entry cluster decisions", "frozen entry manifest"),
  stringsAsFactors = FALSE
)
input_manifest <- rbind(input_manifest, data.frame(
  task_id = task_id,
  input_role = c("pre_run_process_audit", "pre_run_same_name_output_audit", "selected_provisional_resolution", "selection_reason"),
  path = c("server ps audit", "server atlas output directories", selected_col, "executor heuristic"),
  exists = NA, size_bytes = NA,
  observed_md5 = c(Sys.getenv("CD8_ATLAS_PROCESS_AUDIT", "not supplied"), "none observed", "not_applicable", "not_applicable"),
  expected_md5 = NA, md5_status = c("RECORDED", "RECORDED", "NOT_APPLICABLE", "NOT_APPLICABLE"),
  provenance = c("executor preflight", "executor preflight", "CD8-ATLAS-01 resolution grid", selected_reason),
  stringsAsFactors = FALSE
))
write.csv(input_manifest, out_paths[["input_manifest"]], row.names = FALSE, na = "")

qc_row <- function(check_id, description, expected, observed, status, notes = "") data.frame(
  task_id = task_id, check_id = check_id, description = description, expected = as.character(expected),
  observed = as.character(observed), status = status, notes = notes, stringsAsFactors = FALSE
)
qc <- list()
qc[[length(qc) + 1L]] <- qc_row("input_atlas_cells", "Frozen T atlas cell count", "49783", ncol(atlas), ifelse(ncol(atlas) == 49783L, "PASS", "FAIL"))
qc[[length(qc) + 1L]] <- qc_row("input_atlas_barcode_unique", "Frozen T atlas barcode uniqueness", "unique/non-missing", ifelse(length(unique(atlas_cells)) == length(atlas_cells) && !anyNA(atlas_cells), "unique_nonmissing", "invalid"), ifelse(length(unique(atlas_cells)) == length(atlas_cells) && !anyNA(atlas_cells), "PASS", "FAIL"))
qc[[length(qc) + 1L]] <- qc_row("input_reviewed_metadata", "reviewed-v1 rows", "49783", nrow(reviewed), ifelse(nrow(reviewed) == 49783L, "PASS", "FAIL"))
qc[[length(qc) + 1L]] <- qc_row("input_entry_keep_count", "Frozen KEEP count", "16323", sum(keep_mask), ifelse(sum(keep_mask) == 16323L, "PASS", "FAIL"))
qc[[length(qc) + 1L]] <- qc_row("input_entry_barcode_match", "KEEP barcode exact match", "100%", paste0(length(intersect(keep_cells, atlas_cells)), "/", length(keep_cells)), ifelse(setequal(keep_cells, atlas_cells[atlas_keep_idx]), "PASS", "FAIL"))
qc[[length(qc) + 1L]] <- qc_row("input_keep_unique", "KEEP barcode duplicates", "0", sum(duplicated(keep_cells)), ifelse(sum(duplicated(keep_cells)) == 0L, "PASS", "FAIL"))
qc[[length(qc) + 1L]] <- qc_row("input_keep_datasets", "KEEP dataset coverage", "5", length(unique(keep_entry$dataset)), ifelse(length(unique(keep_entry$dataset)) == 5L, "PASS", "FAIL"))
qc[[length(qc) + 1L]] <- qc_row("input_keep_sample_batches", "KEEP sample_batch coverage", "49", length(unique(keep_entry$sample_batch)), ifelse(length(unique(keep_entry$sample_batch)) == 49L, "PASS", "FAIL"))
qc[[length(qc) + 1L]] <- qc_row("input_gse218166_zero", "GSE218166 in primary KEEP", "0", sum(keep_entry$dataset == "GSE218166"), ifelse(sum(keep_entry$dataset == "GSE218166") == 0L, "PASS", "FAIL"))
qc[[length(qc) + 1L]] <- qc_row("input_gse184073_composition", "GSE184073 composition eligibility", "FALSE for all 382", paste0(sum(g184_keep), " cells; TRUE=", sum(as_bool(keep_reviewed$composition_eligible[g184_keep]))), ifelse(sum(g184_keep) == 382L && sum(as_bool(keep_reviewed$composition_eligible[g184_keep])) == 0L, "PASS", "FAIL"))
qc[[length(qc) + 1L]] <- qc_row("input_holdout_counts", "HOLD/HOLD_MAIT/DROP excluded", "8869/2663/21928", paste(as.integer(entry_counts[c("HOLD", "HOLD_MAIT", "DROP")]), collapse = "/"), ifelse(all(as.integer(entry_counts[c("HOLD", "HOLD_MAIT", "DROP")]) == c(8869L, 2663L, 21928L)), "PASS", "FAIL"))
qc[[length(qc) + 1L]] <- qc_row("input_cluster15_boundary", "cluster 15 remains outside KEEP", "278 and 0 KEEP", paste0(sum(atlas_clusters == "15"), " and ", sum(keep_mask & atlas_clusters == "15")), ifelse(sum(keep_mask & atlas_clusters == "15") == 0L, "PASS", "FAIL"))
qc[[length(qc) + 1L]] <- qc_row("input_mait_boundary", "MAIT-like holdout excluded", "0 reviewed MAIT-like", sum(keep_reviewed$t_subtype_reviewed == "MAIT_like_pending"), ifelse(sum(keep_reviewed$t_subtype_reviewed == "MAIT_like_pending") == 0L, "PASS", "FAIL"), "MAIT-like markers retained only as boundary evidence")
qc[[length(qc) + 1L]] <- qc_row("output_cells", "New object cell count", "16323", ncol(cd8), ifelse(ncol(cd8) == 16323L, "PASS", "FAIL"))
qc[[length(qc) + 1L]] <- qc_row("output_barcode_unique", "New object barcode uniqueness", "unique/non-missing", ifelse(length(unique(colnames(cd8))) == ncol(cd8) && !anyNA(colnames(cd8)), "unique_nonmissing", "invalid"), ifelse(length(unique(colnames(cd8))) == ncol(cd8) && !anyNA(colnames(cd8)), "PASS", "FAIL"))
qc[[length(qc) + 1L]] <- qc_row("output_barcode_exact", "New object equals frozen KEEP", "100%", paste0(length(intersect(colnames(cd8), keep_cells)), "/", length(keep_cells)), ifelse(setequal(colnames(cd8), keep_cells), "PASS", "FAIL"))
qc[[length(qc) + 1L]] <- qc_row("output_metadata_columns_unique", "Metadata CSV column names are unique for audit tools", "0 duplicate column names (case-insensitive)", sum(duplicated(tolower(names(metadata_out)))), ifelse(sum(duplicated(tolower(names(metadata_out)))) == 0L, "PASS", "FAIL"), "Duplicate historical names are disambiguated only in the CSV export")
qc[[length(qc) + 1L]] <- qc_row("output_cluster_count", "Selected provisional cluster count", "positive/documented", length(selected_cluster_levels), ifelse(length(selected_cluster_levels) > 0L, "PASS", "FAIL"), selected_reason)
qc[[length(qc) + 1L]] <- qc_row("output_cluster_markers", "Every selected cluster has markers", paste0(length(selected_cluster_levels), " clusters"), paste0(sum(table(factor(as.character(cluster_markers$provisional_cluster), levels = selected_cluster_levels)) > 0), "/", length(selected_cluster_levels)), ifelse(all(table(factor(as.character(cluster_markers$provisional_cluster), levels = selected_cluster_levels)) > 0), "PASS", "FAIL"), "Wilcoxon cluster-vs-rest on variable features")
qc[[length(qc) + 1L]] <- qc_row("output_marker_table", "Cluster x marker table complete", paste0(length(selected_cluster_levels) * length(marker_requested), " rows"), nrow(cluster_x_marker), ifelse(nrow(cluster_x_marker) == length(selected_cluster_levels) * length(marker_requested), "PASS", "FAIL"), paste0(sum(!is.na(marker_resolved)), " marker genes available in RNA"))
qc[[length(qc) + 1L]] <- qc_row("output_resolution_grid", "Resolution grid documented", paste(resolution_grid, collapse = ","), paste(resolution_summary$resolution, collapse = ","), ifelse(setequal(resolution_summary$resolution, resolution_grid), "PASS", "FAIL"), selected_reason)
qc[[length(qc) + 1L]] <- qc_row("output_dataset_sample_tables", "Dataset/sample_batch coverage retained", "5/49", paste(length(unique(cd8$dataset)), length(unique(cd8$sample_batch)), sep = "/"), ifelse(length(unique(cd8$dataset)) == 5L && length(unique(cd8$sample_batch)) == 49L, "PASS", "FAIL"))
qc[[length(qc) + 1L]] <- qc_row("output_state_separation", "Cycling/IFN-high retained as reviewed-v1 state", "state columns only", paste0("cycling=", sum(cd8$cd8_reviewed_v1_cycling_state), ";IFN=", sum(cd8$cd8_reviewed_v1_IFN_high_state)), "PASS", "Marker programs remain separate evidence; no cycling/IFN lineage label")
qc[[length(qc) + 1L]] <- qc_row("output_forbidden_final_labels", "No final stem/progenitor/Tpex label", "0 forbidden labels", ifelse(any(grepl("stem|progenitor|tpex", tolower(as.character(cluster_decisions$provisional_annotation)))), "found", "0"), ifelse(!any(grepl("stem|progenitor|tpex", tolower(as.character(cluster_decisions$provisional_annotation)))), "PASS", "FAIL"), "TCF7/LEF1 are marker evidence only")
qc[[length(qc) + 1L]] <- qc_row("output_no_disease_comparison", "No disease comparison", "not performed", "not performed", "PASS", "dataset/sample_batch used only for technical diagnostics")
qc[[length(qc) + 1L]] <- qc_row("output_status", "Result status", "provisional/awaiting orchestrator review", "provisional/awaiting orchestrator review", "PASS", "Executor does not declare reviewed/frozen/PASS")
file_qc <- lapply(setdiff(names(out_paths), "qc_checks"), function(nm) {
  p <- unname(out_paths[[nm]])
  qc_row(paste0("file_", nm), "Expected output exists/non-empty", "TRUE", file.exists(p) && file_bytes(p) > 0, ifelse(file.exists(p) && file_bytes(p) > 0, "PASS", "FAIL"), p)
})
qc_df <- do.call(rbind, c(qc, file_qc))
write.csv(qc_df, out_paths[["qc_checks"]], row.names = FALSE, na = "")

cat("QC_STATUS_COUNTS\n")
print(table(qc_df$status, useNA = "ifany"))
cat("PROVISIONAL_CLUSTER_ANNOTATIONS\n")
print(cluster_decisions[, c("cluster", "n_cells", "provisional_annotation", "provisional_cycling_state", "provisional_IFN_high_state", "max_dataset", "max_dataset_fraction", "max_sample_batch", "max_sample_batch_fraction"), drop = FALSE])
cat("SESSION_INFO_BEGIN\n")
print(sessionInfo())
cat("SESSION_INFO_END\n")
cat("EXECUTION COMPLETE\n")

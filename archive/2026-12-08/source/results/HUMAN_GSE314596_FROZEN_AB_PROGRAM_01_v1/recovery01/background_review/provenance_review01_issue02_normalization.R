# UPSTREAM-PROVENANCE-REVIEW-01 / ISSUE-02
# Read-only targeted verification of RNA normalization provenance.
# This script does not modify any Seurat object and does not rerun PCA,
# Harmony, UMAP, neighbors, or clustering.

.libPaths("/home/data/t130627/R_libs")
suppressPackageStartupMessages({
  library(Seurat)
  library(Matrix)
})

set.seed(20260827)

base <- "/home/data/t130627/coronary_Tcell"
atlas_dir <- file.path(base, "atlas")
obj_dir <- file.path(atlas_dir, "objects")
tab_dir <- file.path(atlas_dir, "results", "tables")
log_dir <- file.path(atlas_dir, "logs")
dir.create(tab_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(log_dir, recursive = TRUE, showWarnings = FALSE)

out_prefix <- file.path(tab_dir, "provenance_review01_issue02")
log_file <- file.path(log_dir, "provenance_review01_issue02.log")
sink(log_file, split = TRUE)
on.exit({
  while (sink.number() > 0) sink()
}, add = TRUE)

cat("TASK UPSTREAM-PROVENANCE-REVIEW-01 ISSUE-02\n")
cat("START", format(Sys.time(), "%Y-%m-%d %H:%M:%S %z"), "\n")
cat("R", R.version.string, "\n")
cat("Seurat", as.character(packageVersion("Seurat")), "\n")
cat("SeuratObject", as.character(packageVersion("SeuratObject")), "\n")

datasets <- c("GSE314596", "GSE131778", "GSE198750", "GSE317680")
slim_paths <- setNames(file.path(obj_dir, paste0(datasets, "_slim.rds")), datasets)
atlas_path <- file.path(obj_dir, "atlas_integrated.rds")

file_inventory <- function(paths) {
  fi <- file.info(paths)
  data.frame(
    file = normalizePath(paths, winslash = "/", mustWork = TRUE),
    size_bytes = as.numeric(fi$size),
    mtime = format(fi$mtime, "%Y-%m-%d %H:%M:%S %z"),
    stringsAsFactors = FALSE
  )
}
write.csv(file_inventory(c(slim_paths, atlas_path)),
          paste0(out_prefix, "_input_inventory.csv"), row.names = FALSE)

layer_inventory <- list()
add_layer_inventory <- function(o, object_label) {
  assay <- o[["RNA"]]
  lyrs <- Layers(assay)
  rows <- lapply(lyrs, function(lyr) {
    ld <- LayerData(assay, layer = lyr)
    data.frame(
      object = object_label,
      assay_class = class(assay)[1],
      layer = lyr,
      n_features = nrow(ld),
      n_cells = ncol(ld),
      object_n_features = nrow(o),
      object_n_cells = ncol(o),
      matrix_class = class(ld)[1],
      stringsAsFactors = FALSE
    )
  })
  do.call(rbind, rows)
}

cat("READ atlas", atlas_path, "\n")
atlas <- readRDS(atlas_path)
DefaultAssay(atlas) <- "RNA"
layer_inventory[["atlas_integrated"]] <- add_layer_inventory(atlas, "atlas_integrated")
cat("atlas dims", nrow(atlas), ncol(atlas), "\n")
cat("atlas layers", paste(Layers(atlas[["RNA"]]), collapse = ","), "\n")

counts <- GetAssayData(atlas, assay = "RNA", layer = "counts")
ndata <- GetAssayData(atlas, assay = "RNA", layer = "data")
stopifnot(identical(dim(counts), dim(ndata)))
stopifnot(identical(rownames(counts), rownames(ndata)))
stopifnot(identical(colnames(counts), colnames(ndata)))

# Stratified cells plus mixed zero/non-zero genes. Seurat LogNormalize expectation:
# log1p(count_ij / total_counts_j * 10000).
cells_by_ds <- split(colnames(atlas), as.character(atlas$dataset))
sample_cell_dataset <- setNames(as.character(atlas$dataset), colnames(atlas))
sample_cells <- unlist(lapply(datasets, function(ds) {
  z <- cells_by_ds[[ds]]
  sample(z, min(100L, length(z)))
}), use.names = FALSE)

all_genes <- rownames(atlas)
marker_genes <- intersect(c(
  "CD3D", "CD3E", "TRAC", "CD8A", "CD8B", "NKG7", "GNLY", "GZMK",
  "LYZ", "C1QA", "MS4A1", "VWF", "ACTA2", "COL1A1", "MKI67",
  "MT-CO1", "MALAT1", "RPLP0", "RPS18"
), all_genes)
random_genes <- sample(setdiff(all_genes, marker_genes), min(181L, length(setdiff(all_genes, marker_genes))))
sample_genes <- unique(c(marker_genes, random_genes))

lib_size <- Matrix::colSums(counts)
obs <- as.matrix(ndata[sample_genes, sample_cells, drop = FALSE])
cnt <- as.matrix(counts[sample_genes, sample_cells, drop = FALSE])
expv <- log1p(sweep(cnt, 2, lib_size[sample_cells] / 10000, "/"))
err <- abs(obs - expv)

closure_rows <- lapply(datasets, function(ds) {
  cc <- sample_cells[sample_cell_dataset[sample_cells] == ds]
  e <- as.vector(err[, cc, drop = FALSE])
  data.frame(
    dataset = ds,
    sampled_cells = length(cc),
    sampled_genes = length(sample_genes),
    tested_values = length(e),
    observed_nonzero = sum(obs[, cc, drop = FALSE] != 0),
    expected_nonzero = sum(expv[, cc, drop = FALSE] != 0),
    na_or_nonfinite = sum(!is.finite(e)),
    abs_error_p50 = unname(quantile(e, 0.50, na.rm = TRUE)),
    abs_error_p95 = unname(quantile(e, 0.95, na.rm = TRUE)),
    abs_error_p99 = unname(quantile(e, 0.99, na.rm = TRUE)),
    abs_error_max = max(e, na.rm = TRUE),
    n_error_gt_1e8 = sum(e > 1e-8, na.rm = TRUE),
    n_error_gt_1e6 = sum(e > 1e-6, na.rm = TRUE),
    stringsAsFactors = FALSE
  )
})
closure_rows[[length(closure_rows) + 1L]] <- data.frame(
  dataset = "ALL",
  sampled_cells = length(sample_cells),
  sampled_genes = length(sample_genes),
  tested_values = length(err),
  observed_nonzero = sum(obs != 0),
  expected_nonzero = sum(expv != 0),
  na_or_nonfinite = sum(!is.finite(err)),
  abs_error_p50 = unname(quantile(err, 0.50, na.rm = TRUE)),
  abs_error_p95 = unname(quantile(err, 0.95, na.rm = TRUE)),
  abs_error_p99 = unname(quantile(err, 0.99, na.rm = TRUE)),
  abs_error_max = max(err, na.rm = TRUE),
  n_error_gt_1e8 = sum(err > 1e-8, na.rm = TRUE),
  n_error_gt_1e6 = sum(err > 1e-6, na.rm = TRUE),
  stringsAsFactors = FALSE
)
closure <- do.call(rbind, closure_rows)
write.csv(closure, paste0(out_prefix, "_normalization_closure.csv"), row.names = FALSE)
print(closure)

# Preserve small final-count slices, then compare them to each slim source.
source_genes <- sample(sample_genes, min(120L, length(sample_genes)))
source_slices <- lapply(datasets, function(ds) {
  cc <- sample(cells_by_ds[[ds]], min(40L, length(cells_by_ds[[ds]])))
  prefix <- paste0(ds, "_")
  list(
    atlas_cells = cc,
    source_cells = sub(paste0("^", prefix), "", cc),
    genes = source_genes,
    values = as.matrix(counts[source_genes, cc, drop = FALSE])
  )
})
names(source_slices) <- datasets

# Verify stored scale.data is the current normalized data scaling, and stored PCA
# embeddings are a projection of that scale.data and the stored PCA loadings.
scale_mat <- GetAssayData(atlas, assay = "RNA", layer = "scale.data")
pca_load <- Loadings(atlas, reduction = "pca")
pca_emb <- Embeddings(atlas, reduction = "pca")
pca_features <- intersect(rownames(pca_load), rownames(scale_mat))
pca_cells <- unlist(lapply(datasets, function(ds) sample(cells_by_ds[[ds]], 25L)), use.names = FALSE)
pcs <- seq_len(min(10L, ncol(pca_load)))
pc_reconstructed <- t(as.matrix(scale_mat[pca_features, pca_cells, drop = FALSE])) %*%
  as.matrix(pca_load[pca_features, pcs, drop = FALSE])
pc_observed <- pca_emb[pca_cells, pcs, drop = FALSE]
pc_err <- abs(pc_observed - pc_reconstructed)

scale_genes <- sample(pca_features, min(30L, length(pca_features)))
scale_cells <- sample_cells
scale_rows <- lapply(scale_genes, function(g) {
  x <- as.numeric(ndata[g, ])
  mu <- mean(x)
  sdev <- stats::sd(x)
  expected <- pmin((x[match(scale_cells, colnames(ndata))] - mu) / sdev, 10)
  observed <- as.numeric(scale_mat[g, scale_cells, drop = FALSE])
  e <- abs(observed - expected)
  data.frame(
    gene = g,
    all_cell_data_mean = mu,
    all_cell_data_sd = sdev,
    stored_scale_mean_all_cells = mean(as.numeric(scale_mat[g, ])),
    stored_scale_sd_all_cells = sd(as.numeric(scale_mat[g, ])),
    sampled_cells = length(scale_cells),
    abs_error_p95 = unname(quantile(e, 0.95, na.rm = TRUE)),
    abs_error_max = max(e, na.rm = TRUE),
    n_error_gt_1e6 = sum(e > 1e-6, na.rm = TRUE),
    stringsAsFactors = FALSE
  )
})
scale_rows <- do.call(rbind, scale_rows)
write.csv(scale_rows, paste0(out_prefix, "_scale_closure_by_gene.csv"), row.names = FALSE)

scale_pca_summary <- data.frame(
  check = c("scale_data_formula", "pca_projection"),
  tested_values = c(nrow(scale_rows) * length(scale_cells), length(pc_err)),
  abs_error_p50 = c(NA_real_, unname(quantile(pc_err, 0.50, na.rm = TRUE))),
  abs_error_p95 = c(max(scale_rows$abs_error_p95), unname(quantile(pc_err, 0.95, na.rm = TRUE))),
  abs_error_p99 = c(NA_real_, unname(quantile(pc_err, 0.99, na.rm = TRUE))),
  abs_error_max = c(max(scale_rows$abs_error_max), max(pc_err, na.rm = TRUE)),
  n_error_gt_1e6 = c(sum(scale_rows$n_error_gt_1e6), sum(pc_err > 1e-6, na.rm = TRUE)),
  stringsAsFactors = FALSE
)
write.csv(scale_pca_summary, paste0(out_prefix, "_scale_pca_closure.csv"), row.names = FALSE)
print(scale_pca_summary)

rm(counts, ndata, scale_mat, pca_load, pca_emb, atlas)
gc()

source_comparison <- list()
for (ds in datasets) {
  cat("READ slim", ds, slim_paths[[ds]], "\n")
  slim <- readRDS(slim_paths[[ds]])
  DefaultAssay(slim) <- "RNA"
  layer_inventory[[ds]] <- add_layer_inventory(slim, ds)
  sc <- source_slices[[ds]]
  source_counts <- GetAssayData(slim, assay = "RNA", layer = "counts")
  missing_cells <- setdiff(sc$source_cells, colnames(source_counts))
  missing_genes <- setdiff(sc$genes, rownames(source_counts))
  if (length(missing_cells) == 0L && length(missing_genes) == 0L) {
    src <- as.matrix(source_counts[sc$genes, sc$source_cells, drop = FALSE])
    dimnames(src) <- dimnames(sc$values)
    e <- abs(src - sc$values)
    neq <- sum(src != sc$values)
    maxe <- max(e)
  } else {
    neq <- NA_integer_
    maxe <- NA_real_
  }
  source_comparison[[ds]] <- data.frame(
    dataset = ds,
    sampled_cells = length(sc$source_cells),
    sampled_genes = length(sc$genes),
    tested_values = length(sc$source_cells) * length(sc$genes),
    missing_cells = length(missing_cells),
    missing_genes = length(missing_genes),
    unequal_count_values = neq,
    abs_difference_max = maxe,
    source_counts_integer_sample = if (length(missing_cells) == 0L && length(missing_genes) == 0L)
      all(src == round(src)) else NA,
    stringsAsFactors = FALSE
  )
  rm(slim, source_counts)
  gc()
}

source_comparison <- do.call(rbind, source_comparison)
write.csv(source_comparison, paste0(out_prefix, "_counts_source_closure.csv"), row.names = FALSE)
print(source_comparison)

layer_inventory <- do.call(rbind, layer_inventory)
write.csv(layer_inventory, paste0(out_prefix, "_layer_inventory.csv"), row.names = FALSE)
print(layer_inventory)

cat("END", format(Sys.time(), "%Y-%m-%d %H:%M:%S %z"), "\n")
cat("ISSUE02_TARGETED_VERIFICATION_COMPLETE\n")

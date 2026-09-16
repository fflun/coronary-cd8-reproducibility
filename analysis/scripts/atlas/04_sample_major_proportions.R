# Sample-level major-cell proportions for the primary whole-tissue atlas.
# GSE184073 (CD45+ sorted) and GSE218166 (plate-seq mapping) are excluded.
# Important: sample_batch is an analysis unit, not automatically a biological donor.
.libPaths("__MACHINE_ROOT_TO_CONFIGURE__/R_libs")
suppressPackageStartupMessages({
  library(Seurat)
  library(ggplot2)
})
base <- "__MACHINE_ROOT_TO_CONFIGURE__/coronary_Tcell"
out <- file.path(base, "atlas")
obj <- readRDS(file.path(out, "objects", "atlas_integrated.rds"))
reviewed <- readRDS(file.path(out, "objects", "atlas_major_reviewed_v1_metadata.rds"))
idx <- match(colnames(obj), reviewed$barcode)
if (anyNA(idx) || anyDuplicated(reviewed$barcode)) stop("reviewed metadata barcode gate failed")
keep <- as.logical(reviewed$composition_eligible_reviewed[idx])
maj <- as.character(reviewed$major_type_reviewed[idx][keep])
ds <- as.character(obj$dataset[keep])
sb <- as.character(obj$sample_batch[keep])

# Each sample_batch must belong to exactly one dataset.
sample_map <- unique(data.frame(
  sample_batch = sb,
  dataset = ds,
  stringsAsFactors = FALSE
))
dup <- table(sample_map$sample_batch)
if (any(dup != 1L)) {
  stop("sample_batch maps to more than one dataset")
}
sample_map <- sample_map[order(sample_map$dataset, sample_map$sample_batch), ]
major_levels <- sort(unique(maj))

# Keep structural zeros. Dropping n == 0 biases medians/IQR upward.
count_mat <- table(
  factor(sb, levels = sample_map$sample_batch),
  factor(maj, levels = major_levels)
)
counts <- as.data.frame(count_mat, stringsAsFactors = FALSE)
names(counts) <- c("sample_batch", "major_type_reviewed", "n")
counts$sample_batch <- as.character(counts$sample_batch)
counts$major_type_reviewed <- as.character(counts$major_type_reviewed)
counts$dataset <- sample_map$dataset[match(counts$sample_batch, sample_map$sample_batch)]
tot <- data.frame(
  sample_batch = rownames(count_mat),
  n_sample = as.numeric(rowSums(count_mat)),
  stringsAsFactors = FALSE
)
counts$n_sample <- tot$n_sample[match(counts$sample_batch, tot$sample_batch)]
counts$prop <- counts$n / counts$n_sample
counts$pct <- 100 * counts$prop
counts$analysis_unit <- "sample_batch"
counts$label_status <- "reviewed_v1"
counts <- counts[, c(
  "sample_batch", "dataset", "analysis_unit", "major_type_reviewed",
  "n", "n_sample", "prop", "pct", "label_status"
)]
write.csv(
  counts,
  file.path(out, "results", "tables", "atlas_reviewed_v1_sample_major_counts.csv"),
  row.names = FALSE
)

wide <- as.data.frame.matrix(count_mat / rowSums(count_mat))
wide$sample_batch <- rownames(wide)
wide$dataset <- sample_map$dataset[match(wide$sample_batch, sample_map$sample_batch)]
wide$n_sample <- tot$n_sample[match(wide$sample_batch, tot$sample_batch)]
wide$analysis_unit <- "sample_batch"
wide <- wide[, c("sample_batch", "dataset", "analysis_unit", "n_sample", major_levels)]
write.csv(
  wide,
  file.path(out, "results", "tables", "atlas_reviewed_v1_sample_major_props.csv"),
  row.names = FALSE
)

# Dataset summaries include zero-valued samples. Means are used for stacked bars
# because the cell-type means within each dataset sum to 100%; medians do not.
dataset_summary <- do.call(rbind, lapply(split(counts, counts$dataset), function(d) {
  do.call(rbind, lapply(split(d, d$major_type_reviewed), function(x) {
    data.frame(
      dataset = x$dataset[1],
      major_type_reviewed = x$major_type_reviewed[1],
      n_samples = length(unique(x$sample_batch)),
      mean_pct = mean(x$pct),
      median_pct = median(x$pct),
      q25_pct = as.numeric(quantile(x$pct, 0.25)),
      q75_pct = as.numeric(quantile(x$pct, 0.75)),
      stringsAsFactors = FALSE
    )
  }))
}))
num_cols <- c("mean_pct", "median_pct", "q25_pct", "q75_pct")
dataset_summary[num_cols] <- lapply(dataset_summary[num_cols], round, 3)
write.csv(
  dataset_summary,
  file.path(out, "results", "tables", "atlas_reviewed_v1_dataset_major_sample_summary.csv"),
  row.names = FALSE
)

# Gate: every sample must sum to 100%, and dataset mean stacks must sum to 100%.
sample_sums <- aggregate(pct ~ sample_batch, counts, sum)
mean_sums <- aggregate(mean_pct ~ dataset, dataset_summary, sum)
if (any(abs(sample_sums$pct - 100) > 1e-8)) stop("sample proportions do not sum to 100%")
if (any(abs(mean_sums$mean_pct - 100) > 0.05)) stop("dataset mean proportions do not sum to 100%")

p1 <- ggplot(counts, aes(sample_batch, pct, fill = major_type_reviewed)) +
  geom_col(width = 0.9) +
  facet_wrap(~dataset, scales = "free_x", ncol = 1) +
  theme_bw(base_size = 10) +
  theme(
    axis.text.x = element_text(angle = 90, hjust = 1, size = 6),
    panel.grid.major.x = element_blank()
  ) +
  labs(
    title = "Sample-level major cell proportions (reviewed v1 labels)",
    subtitle = "Primary whole-tissue atlas only; mixed-lineage exclusions removed; structural zeros retained",
    x = "sample_batch (analysis unit; donor mapping not yet verified)",
    y = "% of sample",
    fill = "major_type_reviewed"
  )
ggsave(
  file.path(out, "results", "figures", "FigA_reviewed_v1_sample_major_stacked.png"),
  p1, width = 12, height = 14, dpi = 140, bg = "white"
)

p2 <- ggplot(dataset_summary, aes(dataset, mean_pct, fill = major_type_reviewed)) +
  geom_col(position = "stack") +
  theme_bw(base_size = 11) +
  labs(
    title = "Dataset mean of sample-level major proportions",
    subtitle = "Unit = sample_batch; each stacked bar sums to 100%; reviewed-v1 labels",
    y = "mean %",
    fill = "major_type_reviewed"
  )
ggsave(
  file.path(out, "results", "figures", "FigA_reviewed_v1_dataset_major_mean.png"),
  p2, width = 8, height = 5, dpi = 140, bg = "white"
)

p3 <- ggplot(counts, aes(dataset, pct, colour = dataset)) +
  geom_boxplot(outlier.shape = NA, width = 0.65, alpha = 0.25) +
  geom_jitter(width = 0.15, size = 0.9, alpha = 0.7) +
  facet_wrap(~major_type_reviewed, scales = "free_y") +
  theme_bw(base_size = 10) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    legend.position = "none"
  ) +
  labs(
    title = "Sample-level distributions of major-cell proportions",
    subtitle = "Each point = sample_batch; zeros retained; not yet donor-level inference",
    x = NULL,
    y = "% of sample"
  )
ggsave(
  file.path(out, "results", "figures", "FigA_reviewed_v1_dataset_major_sample_distribution.png"),
  p3, width = 12, height = 9, dpi = 140, bg = "white"
)

cat("PROPORTIONS_DONE n_sample_batches", nrow(sample_map), "zeros_retained", sum(counts$n == 0), "\n")

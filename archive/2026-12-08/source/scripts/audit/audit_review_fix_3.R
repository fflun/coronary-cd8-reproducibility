source("config/paths.R")
suppressPackageStartupMessages(library(Seurat))

root <- paths$root
tab_dir <- paths$tables
cd8_path <- "data/objects/GSE314596_CD8_purified.rds"
stopifnot(file.exists(cd8_path))
cd8 <- readRDS(cd8_path)
DefaultAssay(cd8) <- "RNA"

expected <- c(
  Stem_like_CD8_candidate = 691,
  Memory_transition_CD8_candidate = 1434,
  Effector_CD8 = 10210,
  Effector_CD8_high_cytotoxic = 911,
  Terminal_Temra_like = 483
)
observed <- table(cd8$cd8_state, useNA = "ifany")
cat("STATE_COUNTS\n")
print(observed)
cat("TOTAL", sum(observed), "NA", sum(is.na(cd8$cd8_state)), "\n")
stopifnot(identical(as.integer(observed[names(expected)]), as.integer(expected)))

mapping <- as.data.frame.matrix(table(cd8$seurat_clusters, cd8$cd8_state))
mapping$cluster <- rownames(mapping)
rownames(mapping) <- NULL
mapping <- mapping[, c("cluster", setdiff(colnames(mapping), "cluster")), drop = FALSE]
write.csv(mapping, file.path(tab_dir, "GSE314596_review3_state_x_cluster.csv"), row.names = FALSE)

assert_one_state <- function(cluster, state, n) {
  row <- mapping[mapping$cluster == as.character(cluster), , drop = FALSE]
  stopifnot(nrow(row) == 1L, row[[state]] == n, sum(row[, setdiff(colnames(row), "cluster")]) == n)
}
assert_one_state(9, "Stem_like_CD8_candidate", 691)
assert_one_state(1, "Memory_transition_CD8_candidate", 1434)
assert_one_state(6, "Effector_CD8_high_cytotoxic", 911)
assert_one_state(12, "Terminal_Temra_like", 483)

markers <- c("TCF7", "LEF1", "CCR7", "SELL", "IL7R", "BCL2", "CD27", "CD28",
             "GZMK", "GZMH", "GZMB", "PRF1", "NKG7", "GNLY", "KLRG1", "CX3CR1",
             "MKI67", "TOP2A")
data <- GetAssayData(cd8, assay = "RNA", layer = "data")
present <- intersect(markers, rownames(data))
recalc <- do.call(rbind, lapply(levels(cd8$cd8_state), function(s) {
  cells <- colnames(cd8)[cd8$cd8_state == s]
  vals <- vapply(present, function(g) round(100 * mean(data[g, cells, drop = TRUE] > 0), 1), numeric(1))
  data.frame(state = s, n = length(cells), as.list(vals), check.names = FALSE)
}))

archived <- read.csv(file.path(tab_dir, "GSE314596_cd8_state_markers_v2.csv"), check.names = FALSE)
marker_match <- isTRUE(all.equal(archived, recalc, check.attributes = FALSE, tolerance = 0.01))
cat("MARKER_TABLE_MATCH", marker_match, "\n")
stopifnot(marker_match)

sample_counts <- as.data.frame.matrix(table(cd8$sampleID, cd8$cd8_state))
sample_counts$sampleID <- rownames(sample_counts)
rownames(sample_counts) <- NULL
sample_counts$n_cd8 <- rowSums(sample_counts[, setdiff(colnames(sample_counts), "sampleID"), drop = FALSE])
sample_counts$stem_candidate_pct <- 100 * sample_counts$Stem_like_CD8_candidate / sample_counts$n_cd8
sample_counts$HF <- as.character(cd8$HF[match(sample_counts$sampleID, cd8$sampleID)])
sample_counts <- sample_counts[, c("sampleID", "HF", "n_cd8", "Stem_like_CD8_candidate", "stem_candidate_pct",
                                   setdiff(colnames(sample_counts), c("sampleID", "HF", "n_cd8", "Stem_like_CD8_candidate", "stem_candidate_pct"))), drop = FALSE]
write.csv(sample_counts, file.path(tab_dir, "GSE314596_review3_sample_level_cd8_state.csv"), row.names = FALSE)

hf_summary <- do.call(rbind, lapply(sort(unique(sample_counts$HF)), function(h) {
  x <- sample_counts[sample_counts$HF == h, , drop = FALSE]
  data.frame(HF = h, n_samples = nrow(x), median_stem_candidate_pct = median(x$stem_candidate_pct),
             min_pct = min(x$stem_candidate_pct), max_pct = max(x$stem_candidate_pct))
}))
write.csv(hf_summary, file.path(tab_dir, "GSE314596_review3_sample_level_HF_summary.csv"), row.names = FALSE)

top_samples <- sample_counts[order(-sample_counts$Stem_like_CD8_candidate),
                             c("sampleID", "HF", "n_cd8", "Stem_like_CD8_candidate", "stem_candidate_pct")]
cat("TOP_STEM_CANDIDATE_SAMPLES\n")
print(head(top_samples, 8), row.names = FALSE)
cat("HF_SAMPLE_LEVEL_SUMMARY\n")
print(hf_summary, row.names = FALSE)

old_stem <- file.path(tab_dir, "GSE314596_donor_stem_pct.csv")
cat("OLD_DONOR_STEM_TABLE_EXISTS", file.exists(old_stem), "\n")
if (file.exists(old_stem)) {
  old <- read.csv(old_stem, check.names = FALSE)
  cat("OLD_DONOR_STEM_ROWS", nrow(old), "MAX_OLD_STEM_PCT", max(old$stem_pct), "\n")
}

cat("AUDIT_REVIEW_FIX_3_DONE\n")

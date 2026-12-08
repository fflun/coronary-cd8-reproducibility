#!/usr/bin/env Rscript

# Lightweight, read-only scientific acceptance checks for CD8-ATLAS-01.
# No clustering, Harmony, embedding, annotation mutation, or disease analysis.

root <- normalizePath(getwd(), winslash = "/", mustWork = TRUE)
tab_dir <- file.path(root, "results", "tables")
log_dir <- file.path(root, "logs", "2026-08-27")
dir.create(log_dir, recursive = TRUE, showWarnings = FALSE)

meta_path <- file.path(tab_dir, "atlas_CD8_only_provisional_v1_metadata.csv")
stopifnot(file.exists(meta_path))
x <- read.csv(meta_path, check.names = FALSE, stringsAsFactors = FALSE)
stopifnot(nrow(x) == 16323L, !anyDuplicated(x$barcode))

choose2 <- function(z) z * (z - 1) / 2
adjusted_rand <- function(a, b) {
  z <- table(a, b)
  n <- sum(z)
  sij <- sum(choose2(z))
  sa <- sum(choose2(rowSums(z)))
  sb <- sum(choose2(colSums(z)))
  expected <- sa * sb / choose2(n)
  maximum <- (sa + sb) / 2
  (sij - expected) / (maximum - expected)
}

pairs <- list(c("0.4", "0.6"), c("0.6", "0.8"), c("0.4", "0.8"))
stability <- do.call(rbind, lapply(pairs, function(p) {
  ca <- paste0("cd8_cluster_res_", gsub("\\.", "_", p[[1L]]))
  cb <- paste0("cd8_cluster_res_", gsub("\\.", "_", p[[2L]]))
  data.frame(
    task_id = "CD8-ATLAS-01-REVIEW-01",
    resolution_a = p[[1L]],
    resolution_b = p[[2L]],
    n_clusters_a = length(unique(x[[ca]])),
    n_clusters_b = length(unique(x[[cb]])),
    adjusted_rand_index = adjusted_rand(x[[ca]], x[[cb]]),
    stringsAsFactors = FALSE
  )
}))
write.csv(stability, file.path(tab_dir, "atlas_CD8_only_review01_resolution_stability.csv"), row.names = FALSE)

mapping_for <- function(res_a, res_b) {
  ca <- paste0("cd8_cluster_res_", gsub("\\.", "_", res_a))
  cb <- paste0("cd8_cluster_res_", gsub("\\.", "_", res_b))
  z <- as.data.frame(table(cluster_a = x[[ca]], cluster_b = x[[cb]]), stringsAsFactors = FALSE)
  z <- z[z$Freq > 0L, , drop = FALSE]
  names(z)[names(z) == "Freq"] <- "n_cells"
  totals_a <- table(x[[ca]])
  totals_b <- table(x[[cb]])
  z$fraction_of_cluster_a <- z$n_cells / as.numeric(totals_a[as.character(z$cluster_a)])
  z$fraction_of_cluster_b <- z$n_cells / as.numeric(totals_b[as.character(z$cluster_b)])
  z$resolution_a <- res_a
  z$resolution_b <- res_b
  z[, c("resolution_a", "cluster_a", "resolution_b", "cluster_b", "n_cells", "fraction_of_cluster_a", "fraction_of_cluster_b")]
}
mapping <- rbind(mapping_for("0.4", "0.6"), mapping_for("0.6", "0.8"))
mapping$task_id <- "CD8-ATLAS-01-REVIEW-01"
mapping <- mapping[, c("task_id", names(mapping)[names(mapping) != "task_id"])]
write.csv(mapping, file.path(tab_dir, "atlas_CD8_only_review01_resolution_mapping.csv"), row.names = FALSE)

subset24 <- x[x$cd8_only_cluster %in% c(2L, 4L), , drop = FALSE]
split_key <- interaction(subset24$cd8_only_cluster, subset24$dataset, drop = TRUE, lex.order = TRUE)
cluster24 <- do.call(rbind, lapply(split(subset24, split_key), function(z) {
  data.frame(
    task_id = "CD8-ATLAS-01-REVIEW-01",
    cluster = unique(z$cd8_only_cluster),
    dataset = unique(z$dataset),
    n_cells = nrow(z),
    pct_T_lineage_ge2 = mean(z$cd8_module_T_lineage_hits >= 2L) * 100,
    pct_CD8_ge1 = mean(z$cd8_module_CD8_hits >= 1L) * 100,
    pct_NK_like_ge2 = mean(z$cd8_module_NK_like_hits >= 2L) * 100,
    pct_myeloid_ge2 = mean(z$cd8_module_myeloid_contamination_hits >= 2L) * 100,
    mean_T_lineage_score = mean(z$cd8_module_T_lineage_score),
    mean_CD8_score = mean(z$cd8_module_CD8_score),
    mean_NK_like_score = mean(z$cd8_module_NK_like_score),
    stringsAsFactors = FALSE
  )
}))
cluster24 <- cluster24[order(cluster24$cluster, cluster24$dataset), ]
write.csv(cluster24, file.path(tab_dir, "atlas_CD8_only_review01_cluster24_by_dataset.csv"), row.names = FALSE)

log_lines <- c(
  "TASK ID: CD8-ATLAS-01-REVIEW-01",
  "analysis_type=lightweight_read_only_acceptance_audit",
  "clustering_rerun=FALSE",
  "harmony_rerun=FALSE",
  "annotation_modified=FALSE",
  paste0("n_cells=", nrow(x)),
  paste0("ARI_0.4_0.6=", stability$adjusted_rand_index[stability$resolution_a == "0.4" & stability$resolution_b == "0.6"]),
  paste0("ARI_0.6_0.8=", stability$adjusted_rand_index[stability$resolution_a == "0.6" & stability$resolution_b == "0.8"]),
  "CD8_ATLAS01_SCIENTIFIC_ACCEPTANCE_AUDIT_COMPLETE"
)
writeLines(log_lines, file.path(log_dir, "CD8-ATLAS-01_scientific_acceptance_audit.log"), useBytes = TRUE)
cat(paste(log_lines, collapse = "\n"), "\n")


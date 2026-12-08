#!/usr/bin/env Rscript

options(stringsAsFactors = FALSE, width = 220)

task_id <- "UPSTREAM-PROVENANCE-REVIEW-01-ISSUE01"
audit_threshold <- 0.2
root <- if (length(commandArgs(trailingOnly = TRUE)) >= 1L) commandArgs(trailingOnly = TRUE)[1] else "/home/data/t130627/coronary_Tcell"
atlas_root <- file.path(root, "atlas")
table_dir <- file.path(atlas_root, "results", "tables")
log_dir <- file.path(atlas_root, "logs", "2026-08-27")
dir.create(table_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(log_dir, recursive = TRUE, showWarnings = FALSE)
log_path <- file.path(log_dir, "UPSTREAM-PROVENANCE-REVIEW-01_issue01.log")

sink(log_path, split = TRUE)
on.exit({
  cat("END_TIME", format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z"), "\n")
  sink()
}, add = TRUE)

cat("TASK_ID", task_id, "\n")
cat("START_TIME", format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z"), "\n")
cat("SCOPE read-only metadata joins and sensitivity exclusion; no object edits; no PCA/Harmony/UMAP/neighbors/clustering\n")
cat("AUDIT_THRESHOLD", audit_threshold, "operator >; this is an audit sensitivity threshold, not assumed to be an author doublet call\n")
cat("PRE_RUN_PROCESS_AUDIT", Sys.getenv("PROVENANCE_PROCESS_AUDIT", "not supplied"), "\n")

paths <- c(
  g314_slim = file.path(atlas_root, "objects", "GSE314596_slim.rds"),
  major = file.path(table_dir, "atlas_major_reviewed_v1_cell_labels.csv"),
  t_reviewed = file.path(table_dir, "atlas_T_reviewed_v1_cell_labels.csv"),
  cd8_partition = file.path(table_dir, "atlas_CD8_only_reviewed_partition_v1.csv"),
  target_status = file.path(table_dir, "atlas_CD8_target01_cell_proposed_status.csv"),
  target_freeze = file.path(table_dir, "atlas_CD8_target01_orchestrator_freeze_v1.csv")
)
required_path_names <- setdiff(names(paths), "target_freeze")
stopifnot(all(file.exists(paths[required_path_names])))

file_md5 <- function(p) unname(tools::md5sum(p))
manifest <- data.frame(
  task_id = task_id,
  item = names(paths),
  path = unname(paths),
  bytes = as.numeric(file.info(paths)$size),
  md5 = vapply(paths, file_md5, character(1)),
  present = file.exists(paths),
  role = c("source metadata with scrublet_score", "reviewed-v1 major labels", "reviewed-v1 unified T labels", "frozen CD8 partition", "target01 proposed cell status", "orchestrator frozen target manifest"),
  stringsAsFactors = FALSE
)

safe_write <- function(x, suffix) {
  p <- file.path(table_dir, paste0("provenance_review01_issue01_", suffix, ".csv"))
  write.csv(x, p, row.names = FALSE, na = "")
  cat("WROTE", p, "ROWS", nrow(x), "BYTES", file.info(p)$size, "\n")
  p
}

to_bool <- function(x) {
  if (is.logical(x)) return(x)
  toupper(as.character(x)) %in% c("TRUE", "T", "1", "YES")
}

add_counts <- function(df, group_cols, high_col = "scrublet_high") {
  if (!length(group_cols)) stop("group_cols required")
  key <- interaction(df[group_cols], drop = TRUE, lex.order = TRUE, sep = "\r")
  idx <- split(seq_len(nrow(df)), key)
  out <- lapply(idx, function(ii) {
    base <- df[ii[1], group_cols, drop = FALSE]
    base$n_before <- length(ii)
    base$n_audit_high <- sum(df[[high_col]][ii], na.rm = TRUE)
    base$n_after_exclusion <- base$n_before - base$n_audit_high
    base$audit_high_rate_pct <- 100 * base$n_audit_high / base$n_before
    base
  })
  ans <- do.call(rbind, out)
  rownames(ans) <- NULL
  total_before <- sum(ans$n_before)
  total_after <- sum(ans$n_after_exclusion)
  total_high <- sum(ans$n_audit_high)
  ans$share_before_pct <- 100 * ans$n_before / total_before
  ans$share_after_pct <- if (total_after > 0) 100 * ans$n_after_exclusion / total_after else NA_real_
  ans$share_delta_pp <- ans$share_after_pct - ans$share_before_pct
  ans$share_of_audit_high_pct <- if (total_high > 0) 100 * ans$n_audit_high / total_high else 0
  ans$high_share_enrichment_vs_background <- ifelse(ans$share_before_pct > 0, ans$share_of_audit_high_pct / ans$share_before_pct, NA_real_)
  ans[order(-ans$n_audit_high, -ans$n_before), , drop = FALSE]
}

binary_enrichment <- function(flag, high, layer, definition) {
  flag <- as.logical(flag)
  high <- as.logical(high)
  ok <- !is.na(flag) & !is.na(high)
  flag <- flag[ok]; high <- high[ok]
  a <- sum(flag & high); b <- sum(!flag & high); c <- sum(flag & !high); d <- sum(!flag & !high)
  ft <- fisher.test(matrix(c(a, b, c, d), nrow = 2, byrow = TRUE))
  data.frame(
    task_id = task_id, layer = layer, flag_definition = definition,
    n_total = length(flag), n_flag = sum(flag), n_audit_high = sum(high), n_flag_and_audit_high = a,
    audit_high_rate_flag_pct = if (sum(flag)) 100 * a / sum(flag) else NA_real_,
    audit_high_rate_nonflag_pct = if (sum(!flag)) 100 * b / sum(!flag) else NA_real_,
    odds_ratio = unname(ft$estimate), fisher_p = ft$p.value,
    stringsAsFactors = FALSE
  )
}

cat("LOAD_GSE314596_SLIM", paths[["g314_slim"]], "\n")
suppressPackageStartupMessages(library(SeuratObject))
g314 <- readRDS(paths[["g314_slim"]])
src_meta <- g314[[]]
src_cells <- colnames(g314)
cat("G314_DIM", nrow(g314), ncol(g314), "\n")
cat("G314_METADATA_FIELDS", paste(names(src_meta), collapse = "|"), "\n")

score_fields <- grep("doublet|scrublet|predicted", names(src_meta), ignore.case = TRUE, value = TRUE)
call_fields <- grep("doublet.*call|predicted.*doublet|doublet.*class|classification", names(src_meta), ignore.case = TRUE, value = TRUE)
cat("DOUBLETLABEL_RELATED_FIELDS", paste(score_fields, collapse = "|"), "\n")
cat("EXPLICIT_CALL_FIELDS", if (length(call_fields)) paste(call_fields, collapse = "|") else "NONE", "\n")
if (!"scrublet_score" %in% names(src_meta)) stop("GSE314596 slim lacks scrublet_score")
score <- suppressWarnings(as.numeric(src_meta$scrublet_score))
audit_high <- !is.na(score) & score > audit_threshold

source_df <- data.frame(
  source_barcode = src_cells,
  major_barcode = paste0("GSE314596_", src_cells),
  t_barcode = paste0("atlas_GSE314596_", src_cells),
  sampleID = if ("sampleID" %in% names(src_meta)) as.character(src_meta$sampleID) else NA_character_,
  scrublet_score = score,
  scrublet_cluster_score = if ("scrublet_cluster_score" %in% names(src_meta)) suppressWarnings(as.numeric(src_meta$scrublet_cluster_score)) else NA_real_,
  bh_pval = if ("bh_pval" %in% names(src_meta)) suppressWarnings(as.numeric(src_meta$bh_pval)) else NA_real_,
  scrublet_high = audit_high,
  stringsAsFactors = FALSE
)
cat("SCRUBLET_SCORE_NA", sum(is.na(score)), "AUDIT_HIGH", sum(audit_high), "OF", length(score), "RATE_PCT", 100 * mean(audit_high), "\n")
print(quantile(score, probs = c(0, .01, .05, .25, .5, .75, .9, .95, .99, 1), na.rm = TRUE))

score_quantiles <- data.frame(
  task_id = task_id,
  scope = c("all", "audit_high", "audit_not_high"),
  n = c(length(score), sum(audit_high), sum(!audit_high)),
  n_missing = c(sum(is.na(score)), 0L, sum(is.na(score))),
  min = c(min(score, na.rm = TRUE), min(score[audit_high], na.rm = TRUE), min(score[!audit_high], na.rm = TRUE)),
  q25 = c(quantile(score, .25, na.rm = TRUE), quantile(score[audit_high], .25, na.rm = TRUE), quantile(score[!audit_high], .25, na.rm = TRUE)),
  median = c(median(score, na.rm = TRUE), median(score[audit_high], na.rm = TRUE), median(score[!audit_high], na.rm = TRUE)),
  q75 = c(quantile(score, .75, na.rm = TRUE), quantile(score[audit_high], .75, na.rm = TRUE), quantile(score[!audit_high], .75, na.rm = TRUE)),
  q95 = c(quantile(score, .95, na.rm = TRUE), quantile(score[audit_high], .95, na.rm = TRUE), quantile(score[!audit_high], .95, na.rm = TRUE)),
  max = c(max(score, na.rm = TRUE), max(score[audit_high], na.rm = TRUE), max(score[!audit_high], na.rm = TRUE)),
  threshold = audit_threshold,
  threshold_provenance = "audit sensitivity threshold supplied by provenance review; not treated as author formal call without an explicit call field or documented cutoff",
  explicit_author_call_field = if (length(call_fields)) paste(call_fields, collapse = ";") else "NONE_FOUND_IN_SLIM_METADATA",
  stringsAsFactors = FALSE
)

aux_cluster_score <- source_df$scrublet_cluster_score
aux_bh <- source_df$bh_pval
auxiliary_summary <- data.frame(
  task_id = task_id,
  metric = c("scrublet_score_gt_0.2", "scrublet_cluster_score_gt_0.2", "bh_pval_lt_0.05", "score_gt_0.2_and_bh_pval_lt_0.05"),
  n_evaluable = c(sum(!is.na(score)), sum(!is.na(aux_cluster_score)), sum(!is.na(aux_bh)), sum(!is.na(score) & !is.na(aux_bh))),
  n_flagged = c(sum(audit_high), sum(aux_cluster_score > 0.2, na.rm = TRUE), sum(aux_bh < 0.05, na.rm = TRUE), sum(audit_high & aux_bh < 0.05, na.rm = TRUE)),
  flagged_pct = 100 * c(sum(audit_high), sum(aux_cluster_score > 0.2, na.rm = TRUE), sum(aux_bh < 0.05, na.rm = TRUE), sum(audit_high & aux_bh < 0.05, na.rm = TRUE)) /
    c(sum(!is.na(score)), sum(!is.na(aux_cluster_score)), sum(!is.na(aux_bh)), sum(!is.na(score) & !is.na(aux_bh))),
  role = c("requested audit sensitivity threshold", "descriptive auxiliary author metadata; no cutoff adopted", "descriptive auxiliary author metadata; no cutoff adopted", "descriptive overlap only"),
  formal_author_call_status = "NO EXPLICIT doublet/predicted/classification FIELD FOUND; no threshold is promoted to an author formal call",
  stringsAsFactors = FALSE
)

rm(g314, src_meta); gc()

cat("READ_REVIEWED_TABLES\n")
major <- read.csv(paths[["major"]], check.names = FALSE)
t_rev <- read.csv(paths[["t_reviewed"]], check.names = FALSE)
cd8 <- read.csv(paths[["cd8_partition"]], check.names = FALSE)
target <- read.csv(paths[["target_status"]], check.names = FALSE)
freeze <- if (file.exists(paths[["target_freeze"]])) read.csv(paths[["target_freeze"]], check.names = FALSE) else data.frame()

stopifnot(!anyDuplicated(major$barcode), !anyDuplicated(t_rev$barcode), !anyDuplicated(cd8$barcode), !anyDuplicated(target$barcode))
major$scrublet_high <- major$barcode %in% source_df$major_barcode[audit_high]
t_rev$scrublet_high <- t_rev$barcode %in% source_df$t_barcode[audit_high]
cd8$scrublet_high <- cd8$barcode %in% source_df$t_barcode[audit_high]
target$scrublet_high <- target$barcode %in% source_df$t_barcode[audit_high]

major_map <- match(source_df$major_barcode, major$barcode)
t_map <- match(source_df$t_barcode, t_rev$barcode)
cd8_map <- match(source_df$t_barcode, cd8$barcode)
target_map <- match(source_df$t_barcode, target$barcode)

trace <- source_df[audit_high, , drop = FALSE]
trace$major_tracked <- !is.na(major_map[audit_high])
trace$major_cluster <- major$cluster[major_map[audit_high]]
trace$major_type_reviewed <- major$major_type_reviewed[major_map[audit_high]]
trace$major_label_status <- major$major_label_status[major_map[audit_high]]
trace$major_composition_eligible <- major$composition_eligible_reviewed[major_map[audit_high]]
trace$entered_unified_T <- !is.na(t_map[audit_high])
trace$t_cluster <- t_rev$cluster[t_map[audit_high]]
trace$t_lineage_reviewed <- t_rev$t_lineage_reviewed[t_map[audit_high]]
trace$t_subtype_reviewed <- t_rev$t_subtype_reviewed[t_map[audit_high]]
trace$t_state_reviewed <- t_rev$t_state_reviewed[t_map[audit_high]]
trace$t_qc_flag_reviewed <- t_rev$t_qc_flag_reviewed[t_map[audit_high]]
trace$entered_frozen_CD8 <- !is.na(cd8_map[audit_high])
trace$cd8_cluster <- cd8$cd8_partition_reviewed_v1[cd8_map[audit_high]]
trace$cd8_broad_annotation <- cd8$cd8_broad_annotation_reviewed_v1[cd8_map[audit_high]]
trace$cd8_state <- cd8$cd8_state_reviewed_v1[cd8_map[audit_high]]
trace$cd8_NK_like_boundary <- cd8$cd8_NK_like_boundary_reviewed_v1[cd8_map[audit_high]]
trace$cd8_lineage_resolution <- cd8$cd8_lineage_resolution_reviewed_v1[cd8_map[audit_high]]
trace$target_proposed_status <- target$proposed_status[target_map[audit_high]]
trace$in_127_target_set <- trace$target_proposed_status == "target_compatible_provisional_candidate"
trace$in_127_target_set[is.na(trace$in_127_target_set)] <- FALSE

cat("TRACE_COUNTS major", sum(trace$major_tracked), "T", sum(trace$entered_unified_T), "CD8", sum(trace$entered_frozen_CD8), "target127", sum(trace$in_127_target_set), "\n")

major_g314 <- major$dataset == "GSE314596"
major_formal <- to_bool(major$composition_eligible_reviewed)
major_type_sens <- add_counts(major[major_formal, ], c("major_type_reviewed"))
major_type_sens$universe <- "formal primary whole-tissue composition eligible cells across four datasets"
major_cluster_sens <- add_counts(major[major_g314, ], c("cluster", "major_type_reviewed", "major_label_status", "composition_eligible_reviewed"))
major_cluster_sens$universe <- "GSE314596 reviewed major atlas"

major_sample_df <- major[major_g314 & major_formal, c("sample_batch", "major_type_reviewed", "scrublet_high")]
major_sample_before <- aggregate(scrublet_high ~ sample_batch + major_type_reviewed, major_sample_df, length)
names(major_sample_before)[3] <- "n_before"
major_sample_high <- aggregate(scrublet_high ~ sample_batch + major_type_reviewed, major_sample_df, sum)
names(major_sample_high)[3] <- "n_audit_high"
major_sample_sens <- merge(major_sample_before, major_sample_high, by = c("sample_batch", "major_type_reviewed"), all = TRUE)
major_sample_sens$n_after_exclusion <- major_sample_sens$n_before - major_sample_sens$n_audit_high
sample_tot_before <- aggregate(n_before ~ sample_batch, major_sample_sens, sum)
sample_tot_after <- aggregate(n_after_exclusion ~ sample_batch, major_sample_sens, sum)
major_sample_sens$total_sample_before <- sample_tot_before$n_before[match(major_sample_sens$sample_batch, sample_tot_before$sample_batch)]
major_sample_sens$total_sample_after <- sample_tot_after$n_after_exclusion[match(major_sample_sens$sample_batch, sample_tot_after$sample_batch)]
major_sample_sens$share_before_pct <- 100 * major_sample_sens$n_before / major_sample_sens$total_sample_before
major_sample_sens$share_after_pct <- 100 * major_sample_sens$n_after_exclusion / major_sample_sens$total_sample_after
major_sample_sens$share_delta_pp <- major_sample_sens$share_after_pct - major_sample_sens$share_before_pct
major_sample_sens$audit_high_rate_pct <- 100 * major_sample_sens$n_audit_high / major_sample_sens$n_before
major_sample_sens <- major_sample_sens[order(-abs(major_sample_sens$share_delta_pp), major_sample_sens$sample_batch, major_sample_sens$major_type_reviewed), ]

t_cluster_sens <- add_counts(t_rev, c("cluster", "t_lineage_reviewed", "t_subtype_reviewed", "t_state_reviewed", "t_qc_flag_reviewed"))
t_cluster_sens$universe <- "49,783-cell unified T atlas"
cd8_cluster_sens <- add_counts(cd8, c("cd8_partition_reviewed_v1", "cd8_broad_annotation_reviewed_v1", "cd8_state_reviewed_v1", "cd8_NK_like_boundary_reviewed_v1", "cd8_lineage_resolution_reviewed_v1"))
cd8_cluster_sens$universe <- "16,323-cell frozen conventional CD8 atlas"

sample_sens <- add_counts(data.frame(
  sampleID = source_df$sampleID,
  scrublet_high = source_df$scrublet_high,
  stringsAsFactors = FALSE
), c("sampleID"))
sample_sens$n_entered_T <- vapply(sample_sens$sampleID, function(s) sum(trace$sampleID == s & trace$entered_unified_T), integer(1))
sample_sens$n_entered_CD8 <- vapply(sample_sens$sampleID, function(s) sum(trace$sampleID == s & trace$entered_frozen_CD8), integer(1))
sample_sens$n_entered_target127 <- vapply(sample_sens$sampleID, function(s) sum(trace$sampleID == s & trace$in_127_target_set), integer(1))
sample_sens$threshold <- audit_threshold
sample_sens$threshold_role <- "audit_sensitivity_only"

target127 <- target$proposed_status == "target_compatible_provisional_candidate"
target_before <- target[target127, , drop = FALSE]
target_after <- target[target127 & !target$scrublet_high, , drop = FALSE]
lost_samples <- setdiff(unique(target_before$sample_batch), unique(target_after$sample_batch))
lost_datasets <- setdiff(unique(target_before$dataset), unique(target_after$dataset))
target_summary <- data.frame(
  task_id = task_id,
  population = "CD8_target_compatible_provisional_candidate_v1",
  n_before = nrow(target_before),
  n_audit_high = sum(target_before$scrublet_high),
  n_after_sensitivity_exclusion = nrow(target_after),
  retained_pct = 100 * nrow(target_after) / nrow(target_before),
  datasets_before_n = length(unique(target_before$dataset)),
  datasets_after_n = length(unique(target_after$dataset)),
  datasets_before = paste(sort(unique(target_before$dataset)), collapse = ";"),
  datasets_after = paste(sort(unique(target_after$dataset)), collapse = ";"),
  datasets_lost = paste(sort(lost_datasets), collapse = ";"),
  sample_batches_before_n = length(unique(target_before$sample_batch)),
  sample_batches_after_n = length(unique(target_after$sample_batch)),
  sample_batches_lost = paste(sort(lost_samples), collapse = ";"),
  interpretation_boundary = "sensitivity exclusion only; frozen barcode set is not modified",
  stringsAsFactors = FALSE
)

target_sample_sens <- merge(
  aggregate(barcode ~ dataset + sample_batch, target_before, length),
  aggregate(barcode ~ dataset + sample_batch, target_after, length),
  by = c("dataset", "sample_batch"), all = TRUE, suffixes = c("_before", "_after")
)
target_sample_sens$barcode_before[is.na(target_sample_sens$barcode_before)] <- 0
target_sample_sens$barcode_after[is.na(target_sample_sens$barcode_after)] <- 0
names(target_sample_sens)[names(target_sample_sens) == "barcode_before"] <- "n_before"
names(target_sample_sens)[names(target_sample_sens) == "barcode_after"] <- "n_after_sensitivity_exclusion"
target_sample_sens$n_audit_high <- target_sample_sens$n_before - target_sample_sens$n_after_sensitivity_exclusion
target_sample_sens$retained_pct <- ifelse(target_sample_sens$n_before > 0, 100 * target_sample_sens$n_after_sensitivity_exclusion / target_sample_sens$n_before, NA_real_)

major_mixed_flag <- grepl("mixed|cross", paste(major$major_type_reviewed, major$major_label_status), ignore.case = TRUE) | !to_bool(major$composition_eligible_reviewed)
t_boundary_text <- do.call(paste, c(t_rev[c("t_lineage_reviewed", "t_subtype_reviewed", "t_state_reviewed", "t_qc_flag_reviewed", "t_label_status")], sep = "|"))
t_boundary_flag <- grepl("mixed|cross|unresolved|pending|innate|nk|gamma|mait", t_boundary_text, ignore.case = TRUE)
cd8_nk_flag <- to_bool(cd8$cd8_NK_like_boundary_reviewed_v1)
cd8_unresolved_flag <- grepl("unresolved", paste(cd8$cd8_broad_annotation_reviewed_v1, cd8$cd8_lineage_resolution_reviewed_v1), ignore.case = TRUE)
cd8_state_flag <- !is.na(cd8$cd8_state_reviewed_v1) & cd8$cd8_state_reviewed_v1 != "none"

boundary_enrichment <- do.call(rbind, list(
  binary_enrichment(major_mixed_flag[major$dataset == "GSE314596"], major$scrublet_high[major$dataset == "GSE314596"], "major_atlas_GSE314596", "major_type/label contains mixed or cross, or composition_eligible_reviewed is FALSE"),
  binary_enrichment(t_boundary_flag[t_rev$dataset == "GSE314596"], t_rev$scrublet_high[t_rev$dataset == "GSE314596"], "unified_T_GSE314596", "reviewed T lineage/subtype/state/QC/label contains mixed, cross, unresolved, pending, innate, NK, gamma, or MAIT"),
  binary_enrichment(cd8_nk_flag[cd8$dataset == "GSE314596"], cd8$scrublet_high[cd8$dataset == "GSE314596"], "frozen_CD8_GSE314596", "cd8_NK_like_boundary_reviewed_v1 is TRUE"),
  binary_enrichment(cd8_unresolved_flag[cd8$dataset == "GSE314596"], cd8$scrublet_high[cd8$dataset == "GSE314596"], "frozen_CD8_GSE314596", "reviewed broad annotation or lineage resolution contains unresolved"),
  binary_enrichment(cd8_state_flag[cd8$dataset == "GSE314596"], cd8$scrublet_high[cd8$dataset == "GSE314596"], "frozen_CD8_GSE314596", "cd8_state_reviewed_v1 is not none")
))

summary_rows <- data.frame(
  task_id = task_id,
  layer = c("GSE314596_slim", "reviewed_major_atlas", "unified_T_atlas", "frozen_CD8_atlas", "frozen_127_candidate_set"),
  denominator = c(nrow(source_df), nrow(major), nrow(t_rev), nrow(cd8), sum(target127)),
  GSE314596_denominator = c(nrow(source_df), sum(major$dataset == "GSE314596"), sum(t_rev$dataset == "GSE314596"), sum(cd8$dataset == "GSE314596"), sum(target127 & target$dataset == "GSE314596")),
  audit_high_n = c(sum(audit_high), sum(major$scrublet_high), sum(t_rev$scrublet_high), sum(cd8$scrublet_high), sum(target127 & target$scrublet_high)),
  audit_high_pct_of_layer = 100 * c(sum(audit_high), sum(major$scrublet_high), sum(t_rev$scrublet_high), sum(cd8$scrublet_high), sum(target127 & target$scrublet_high)) / c(nrow(source_df), nrow(major), nrow(t_rev), nrow(cd8), sum(target127)),
  audit_high_pct_within_GSE314596 = 100 * c(sum(audit_high), sum(major$scrublet_high), sum(t_rev$scrublet_high), sum(cd8$scrublet_high), sum(target127 & target$scrublet_high)) / c(nrow(source_df), sum(major$dataset == "GSE314596"), sum(t_rev$dataset == "GSE314596"), sum(cd8$dataset == "GSE314596"), sum(target127 & target$dataset == "GSE314596")),
  barcode_untracked_n = c(
    0L,
    sum(major$dataset == "GSE314596" & is.na(match(major$barcode, source_df$major_barcode))),
    sum(t_rev$dataset == "GSE314596" & is.na(match(t_rev$barcode, source_df$t_barcode))),
    sum(cd8$dataset == "GSE314596" & is.na(match(cd8$barcode, source_df$t_barcode))),
    sum(target127 & target$dataset == "GSE314596" & is.na(match(target$barcode, source_df$t_barcode)))
  ),
  interpretation = c("source threshold audit", "all audit-high cells should map to major atlas", "subset entering reviewed unified T", "subset entering frozen KEEP CD8", "subset of the frozen operational 127-cell candidate set"),
  stringsAsFactors = FALSE
)

qc <- data.frame(
  task_id = task_id,
  check = c(
    "input_files_exist", "source_cells", "source_barcode_unique", "scrublet_score_present", "audit_high_count",
    "major_rows", "major_barcode_unique", "audit_high_major_trace", "T_rows", "T_barcode_unique",
    "CD8_rows", "CD8_barcode_unique", "target_rows", "target_barcode_unique", "target127_count",
    "target_freeze_manifest_count", "explicit_author_doublet_call_field", "forbidden_recomputation"
  ),
  expected = c("all required TRUE; target freeze manifest optional on server", "150277", "unique", "present", "1608", "262773", "unique", "1608", "49783", "unique", "16323", "unique", "16323", "unique", "127", "127 if present; otherwise INFO", "document presence/absence", "none performed"),
  observed = c(
    paste(paste(names(paths), file.exists(paths), sep = "="), collapse = ";"), nrow(source_df), anyDuplicated(source_df$source_barcode), "scrublet_score" %in% names(source_df), sum(audit_high),
    nrow(major), anyDuplicated(major$barcode), sum(trace$major_tracked), nrow(t_rev), anyDuplicated(t_rev$barcode),
    nrow(cd8), anyDuplicated(cd8$barcode), nrow(target), anyDuplicated(target$barcode), sum(target127),
    if ("n_cells" %in% names(freeze)) paste(freeze$n_cells, collapse = ";") else "OPTIONAL_MANIFEST_NOT_ON_SERVER", if (length(call_fields)) paste(call_fields, collapse = ";") else "NONE_FOUND", "metadata joins and arithmetic exclusion only"
  ),
  status = c(
    ifelse(all(file.exists(paths[required_path_names])), "PASS", "FAIL"), ifelse(nrow(source_df) == 150277L, "PASS", "FAIL"), ifelse(!anyDuplicated(source_df$source_barcode), "PASS", "FAIL"), "PASS", ifelse(sum(audit_high) == 1608L, "PASS", "WARN"),
    ifelse(nrow(major) == 262773L, "PASS", "FAIL"), ifelse(!anyDuplicated(major$barcode), "PASS", "FAIL"), ifelse(sum(trace$major_tracked) == sum(audit_high), "PASS", "FAIL"), ifelse(nrow(t_rev) == 49783L, "PASS", "FAIL"), ifelse(!anyDuplicated(t_rev$barcode), "PASS", "FAIL"),
    ifelse(nrow(cd8) == 16323L, "PASS", "FAIL"), ifelse(!anyDuplicated(cd8$barcode), "PASS", "FAIL"), ifelse(nrow(target) == 16323L, "PASS", "FAIL"), ifelse(!anyDuplicated(target$barcode), "PASS", "FAIL"), ifelse(sum(target127) == 127L, "PASS", "FAIL"),
    ifelse(!nrow(freeze), "INFO", ifelse("n_cells" %in% names(freeze) && any(freeze$n_cells == 127L), "PASS", "FAIL")), "INFO", "PASS"
  ),
  note = c(
    "authoritative inputs present", "post-QC slim cell universe", "source key integrity", "numeric score available", "threshold supplied by Grok review request", "frozen whole-tissue universe", "major key integrity", "all 1,608 audit-high source cells trace to reviewed major labels", "reviewed unified T universe", "T key integrity", "frozen conventional CD8 universe", "CD8 key integrity", "target evidence universe", "target key integrity", "operational target candidate count", "orchestrator freeze manifest", "NONE_FOUND means >0.2 is not promoted to an author formal doublet call", "no object/labels altered; no PCA/Harmony/UMAP/neighbors/clustering"
  ),
  stringsAsFactors = FALSE
)

out_paths <- c(
  safe_write(manifest, "input_manifest"),
  safe_write(score_quantiles, "scrublet_score_distribution"),
  safe_write(auxiliary_summary, "scrublet_auxiliary_fields_summary"),
  safe_write(sample_sens, "scrublet_by_sample"),
  safe_write(summary_rows, "layer_trace_summary"),
  safe_write(trace, "audit_high_cell_trace"),
  safe_write(major_type_sens, "major_composition_sensitivity"),
  safe_write(major_sample_sens, "major_sample_composition_sensitivity"),
  safe_write(major_cluster_sens, "major_cluster_sensitivity"),
  safe_write(t_cluster_sens, "T_cluster_sensitivity"),
  safe_write(cd8_cluster_sens, "CD8_cluster_sensitivity"),
  safe_write(boundary_enrichment, "boundary_enrichment"),
  safe_write(target_summary, "target127_sensitivity_summary"),
  safe_write(target_sample_sens, "target127_sample_sensitivity"),
  safe_write(qc, "qc_checks")
)

cat("QC_STATUS_COUNTS\n")
print(table(qc$status))
cat("BOUNDARY_ENRICHMENT\n")
print(boundary_enrichment)
cat("TARGET127_SENSITIVITY\n")
print(target_summary)
cat("OUTPUT_MD5\n")
print(data.frame(path = out_paths, md5 = vapply(out_paths, file_md5, character(1)), row.names = NULL))
cat("EXECUTION_COMPLETE\n")

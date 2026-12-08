# GSE314596 donor-level descriptive stats for revision_v5 stem-like CD8.
# Do not modify v4 RDS. Do not use GSE196943 sample fields.
#
# Proportion transform copied from speckle::getTransformedProps
# https://github.com/phipsonlab/speckle/blob/master/R/getTransformedProps.R
# (Phipson et al.; arcsin-sqrt / logit). Used here for descriptive tables only.
# Formal propeller testing is not reported as a result: n=26, many zeros, HF
# encoding is inferred.

args <- commandArgs(trailingOnly = TRUE)
cd8_csv <- if (length(args) >= 1) args[[1]] else "results/tables/revision_v5_CD8_reannotation.csv"
meta_csv <- if (length(args) >= 2) args[[2]] else "results/tables/GSE314596_donor_level_stem_mapping.csv"
old_rds <- if (length(args) >= 3) args[[3]] else "/home/data/t130627/coronary_Tcell/GSE314596_CD8_purified.rds"
out_dir <- if (length(args) >= 4) args[[4]] else "results/tables"

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
write_safe <- function(df, name) {
  path <- file.path(out_dir, name)
  write.csv(df, path, row.names = FALSE, na = "")
  cat("WROTE", path, "nrow", nrow(df), "\n")
}

# ---- speckle getTransformedProps (GitHub, lightly adapted) ----
getTransformedProps <- function(clusters, sample, transform = "asin") {
  tab <- table(sample, clusters)
  props <- tab / rowSums(tab)
  if (transform == "asin") {
    prop.trans <- asin(sqrt(props))
  } else if (transform == "logit") {
    props.pseudo <- (tab + 0.5) / rowSums(tab + 0.5)
    prop.trans <- log(props.pseudo / (1 - props.pseudo))
  } else {
    stop("transform must be asin or logit")
  }
  list(Counts = t(tab), TransformedProps = t(prop.trans), Proportions = t(props))
}

cd8 <- read.csv(cd8_csv, stringsAsFactors = FALSE)
stopifnot(all(c("dataset", "sampleID", "keep_for_type_analysis", "stemlike_v5",
                "cd8_state_v5", "barcode") %in% names(cd8)))
g <- cd8[cd8$dataset == "GSE314596" & cd8$keep_for_type_analysis, ]
if (!nrow(g)) stop("No kept GSE314596 CD8 rows")

# old 691 barcodes from the historical purified object
old_stem <- character(0)
if (file.exists(old_rds)) {
  suppressPackageStartupMessages(library(Seurat))
  old <- readRDS(old_rds)
  old_stem <- colnames(old)[as.character(old$cd8_state) == "Stem_like_CD8_candidate"]
  write_safe(data.frame(barcode = old_stem), "revision_v5_old691_barcodes.csv")
  rm(old)
  gc(verbose = FALSE)
} else {
  warning("old CD8 RDS not found; 691 overlap columns will be NA")
}

g$in_old691 <- g$barcode %in% old_stem
meta <- read.csv(meta_csv, stringsAsFactors = FALSE)
meta$sampleID <- as.character(meta$sampleID)

# donor-level counts
agg <- aggregate(
  cbind(
    n_cd8_v5 = rep(1L, nrow(g)),
    n_stem_v5 = as.integer(g$stemlike_v5),
    n_stem_v4 = as.integer(g$cd8_state_v4 == "Stem_like_CD8_candidate"),
    n_old691_in_unified = as.integer(g$in_old691)
  ),
  by = list(sampleID = g$sampleID),
  FUN = sum
)
agg$pct_stem_v5 <- round(100 * agg$n_stem_v5 / agg$n_cd8_v5, 3)
agg$pct_stem_v4 <- round(100 * agg$n_stem_v4 / agg$n_cd8_v5, 3)
agg$pct_old691_in_unified <- round(100 * agg$n_old691_in_unified / agg$n_cd8_v5, 3)

keep_meta <- c("sampleID", "Age", "Sex", "Race", "HF", "Disease", "Stent",
               "n_cd8", "n_stem_candidate", "stem_candidate_pct")
keep_meta <- intersect(keep_meta, names(meta))
res <- merge(meta[, keep_meta, drop = FALSE], agg, by = "sampleID", all = TRUE)
names(res)[names(res) == "n_cd8"] <- "n_cd8_old_object"
names(res)[names(res) == "n_stem_candidate"] <- "n_stem_old691_old_object"
names(res)[names(res) == "stem_candidate_pct"] <- "pct_stem_old691_old_object"
res <- res[order(-res$pct_stem_v5, res$sampleID), ]
write_safe(res, "revision_v5_GSE314596_donor_stemlike.csv")

# speckle-style transformed proportions of v5 CD8 states
pr <- getTransformedProps(clusters = g$cd8_state_v5, sample = g$sampleID, transform = "asin")
prop_df <- as.data.frame(t(pr$Proportions))
prop_df$sampleID <- rownames(prop_df)
count_df <- as.data.frame(t(pr$Counts))
count_df$sampleID <- rownames(count_df)
asin_df <- as.data.frame(t(pr$TransformedProps))
asin_df$sampleID <- rownames(asin_df)
write_safe(count_df, "revision_v5_GSE314596_donor_cd8state_counts.csv")
write_safe(prop_df, "revision_v5_GSE314596_donor_cd8state_props.csv")
write_safe(asin_df, "revision_v5_GSE314596_donor_cd8state_asin.csv")

# descriptive HF medians (n_cd8_v5 >= 20), no inferential claim
hf_rows <- function(pct_col, n_min = 20) {
  x <- res[!is.na(res[[pct_col]]) & !is.na(res$n_cd8_v5) & res$n_cd8_v5 >= n_min, ]
  out <- do.call(rbind, lapply(split(x, x$HF), function(d) {
    data.frame(
      HF = d$HF[1],
      n_donors = nrow(d),
      n_donors_zero = sum(d[[pct_col]] == 0),
      median_pct = round(median(d[[pct_col]]), 3),
      q25_pct = round(as.numeric(quantile(d[[pct_col]], 0.25)), 3),
      q75_pct = round(as.numeric(quantile(d[[pct_col]], 0.75)), 3),
      min_pct = round(min(d[[pct_col]]), 3),
      max_pct = round(max(d[[pct_col]]), 3),
      stringsAsFactors = FALSE
    )
  }))
  out$metric <- pct_col
  out$n_cd8_min <- n_min
  out
}
hf <- rbind(
  hf_rows("pct_stem_v5"),
  hf_rows("pct_old691_in_unified"),
  hf_rows("pct_stem_old691_old_object")
)
write_safe(hf, "revision_v5_GSE314596_donor_stemlike_HF_descriptive.csv")

# leave-one-out of the three historically enriched donors
hot <- c("sample25", "sample50", "WashU1")
sens <- data.frame(
  subset = c("all_donors_n>=20", "drop_sample25", "drop_sample25_50_WashU1"),
  n_donors = NA_integer_,
  median_Donor = NA_real_,
  median_ICM = NA_real_,
  median_NICM = NA_real_,
  stringsAsFactors = FALSE
)
base20 <- res[!is.na(res$n_cd8_v5) & res$n_cd8_v5 >= 20, ]
fill_med <- function(d) {
  c(
    n_donors = nrow(d),
    median_Donor = unname(median(d$pct_stem_v5[d$HF == "Donor"])),
    median_ICM = unname(median(d$pct_stem_v5[d$HF == "ICM"])),
    median_NICM = unname(median(d$pct_stem_v5[d$HF == "NICM"]))
  )
}
sens[1, 2:5] <- fill_med(base20)
sens[2, 2:5] <- fill_med(base20[base20$sampleID != "sample25", ])
sens[3, 2:5] <- fill_med(base20[!base20$sampleID %in% hot, ])
write_safe(sens, "revision_v5_GSE314596_donor_stemlike_sensitivity.csv")

cat("GSE314596 kept CD8", nrow(g), "stem_v5", sum(g$stemlike_v5),
    "old691_in_unified", sum(g$in_old691), "donors", length(unique(g$sampleID)), "\n")
cat("HF medians n>=20 (pct_stem_v5):\n")
print(hf[hf$metric == "pct_stem_v5", ])
cat("DONOR_V5_DONE\n")

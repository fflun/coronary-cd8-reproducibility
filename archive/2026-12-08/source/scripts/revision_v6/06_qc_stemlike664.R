# Quality review of the frozen 664 stem-like CD8 candidates.
# Read only coronary_Tcell. Do not saveRDS. Do not overwrite old objects.

suppressPackageStartupMessages(library(Seurat))
suppressPackageStartupMessages(library(Matrix))

base <- "/home/data/t130627/coronary_Tcell"
out <- file.path(base, "revision_v6", "results", "tables")
dir.create(out, recursive = TRUE, showWarnings = FALSE)

write_safe <- function(df, name) {
  path <- file.path(out, name)
  write.csv(df, path, row.names = FALSE, na = "")
  cat("WROTE", path, "nrow", nrow(df), "\n")
}

b664 <- read.csv(file.path(out, "revision_v6_stemlike664_barcodes.csv"), stringsAsFactors = FALSE)
old691_path <- file.path(out, "revision_v5_old691_barcodes.csv")
if (!file.exists(old691_path)) {
  old691_path <- file.path(base, "revision_v5", "results", "tables", "revision_v5_old691_barcodes.csv")
}
old691 <- read.csv(old691_path, stringsAsFactors = FALSE)
if (!"barcode" %in% names(old691)) stop("old691 barcode file missing")
id664 <- unique(b664$barcode)
id691 <- unique(old691$barcode)

cat("n664_file", length(id664), "n691_file", length(id691), "\n")

# ---- unified CD8 ----
u <- readRDS(file.path(base, "revision_v4", "objects", "unified_CD8_annotated.rds"))
DefaultAssay(u) <- "RNA"
if (inherits(u[["RNA"]], "Assay5") && length(Layers(u, assay = "RNA")) > 1) u <- JoinLayers(u)
md <- u@meta.data
md$barcode <- colnames(u)
g314 <- md$dataset == "GSE314596"
stopifnot(sum(g314) > 0)
cat("unified GSE314596 CD8", sum(g314), "\n")
cat("unified meta", paste(colnames(md), collapse = ","), "\n")
cat("unified assays", paste(Assays(u), collapse = ","), "\n")

# ---- old purified CD8 (ADT + scrublet + original cluster) ----
old <- readRDS(file.path(base, "GSE314596_CD8_purified.rds"))
cat("old CD8", ncol(old), "assays", paste(Assays(old), collapse = ","), "\n")
cat("old meta", paste(head(colnames(old@meta.data), 40), collapse = ","), "\n")
tcr_like <- grep("TCR|clon|CTaa|CTgene|TRA_|TRB_|raw_clonotype", colnames(old@meta.data), ignore.case = TRUE, value = TRUE)
cat("old TCR-like fields:", paste(tcr_like, collapse = ","), "\n")

# ---- v4 doublet on T cells ----
df_path <- file.path(base, "revision_v4", "objects", "GSE314596_TCells_doublet_audited.rds")
df_call <- NULL
if (file.exists(df_path)) {
  df <- readRDS(df_path)
  cat("DF object", ncol(df), "cols", paste(intersect(c("doublet_call", "t_identity", "DF.classifications"), colnames(df@meta.data)), collapse = ","), "\n")
  df_call <- data.frame(
    barcode = colnames(df),
    doublet_call = if ("doublet_call" %in% colnames(df@meta.data)) as.character(df$doublet_call) else NA,
    t_identity = if ("t_identity" %in% colnames(df@meta.data)) as.numeric(df$t_identity) else NA,
    stringsAsFactors = FALSE
  )
  rm(df); gc()
}

rna <- GetAssayData(u, assay = "RNA", layer = "data")
genes <- c(
  "CD3D", "CD3E", "CD8A", "CD8B", "CD4", "TRDC", "SLC4A10",
  "TCF7", "LEF1", "CCR7", "SELL", "MAL", "IL7R", "CD27", "CD28", "BCL2",
  "GZMK", "GZMH", "GZMB", "NKG7", "PRF1", "FGFBP2", "GNLY",
  "FOXP3", "MS4A1", "HBB", "MKI67", "TYROBP"
)
present <- intersect(genes, rownames(rna))
cat("RNA genes present", length(present), "/", length(genes), "missing", paste(setdiff(genes, present), collapse = ","), "\n")

# ADT from old object (GSE314596 only)
adt_mat <- NULL
adt_names <- character(0)
if ("ADT" %in% Assays(old)) {
  DefaultAssay(old) <- "ADT"
  adt_mat <- tryCatch(GetAssayData(old, assay = "ADT", layer = "data"), error = function(e) NULL)
  if (is.null(adt_mat)) adt_mat <- GetAssayData(old, assay = "ADT")
  adt_names <- rownames(adt_mat)
  cat("ADT n features", length(adt_names), "\n")
}
adt_use <- intersect(
  c("CD8A.1", "CD4.1", "CD45RA", "CD45RO", "CCR7.1", "CD27.1",
    "TCR.alpha.beta", "TCR.gamma.delta", "TCRvdelta2", "TCRvgamma9"),
  adt_names
)
cat("ADT used", paste(adt_use, collapse = ","), "\n")

idx314 <- which(g314)
cells314 <- colnames(u)[idx314]
cl <- as.character(u$seurat_clusters[idx314])
sid <- if ("sampleID" %in% colnames(md)) as.character(md$sampleID[idx314]) else NA_character_
nfeat <- if ("nFeature_RNA" %in% colnames(md)) as.numeric(md$nFeature_RNA[idx314]) else NA_real_
mt <- if ("percent.mt" %in% colnames(md)) as.numeric(md$percent.mt[idx314]) else NA_real_

grp <- rep("other_cd8", length(cells314))
wide <- cl %in% c("0", "10")
in691 <- cells314 %in% id691
in664 <- cells314 %in% id664
grp[wide & !in691] <- "wide1904_not_old691"
grp[in691 & !wide] <- "old691_not_0_10"
grp[in664] <- "strict664"
# leftover 691 in 0/10 should be 664; if file/object mismatch, flag
grp[wide & in691 & !in664] <- "old691_in_0_10_not_in_664file"

tab <- data.frame(
  barcode = cells314,
  sampleID = sid,
  cluster = cl,
  qc_group = grp,
  nFeature_RNA = nfeat,
  percent.mt = mt,
  stringsAsFactors = FALSE
)
for (g in present) {
  tab[[paste0("rna_", gsub("-", ".", g))]] <- as.numeric(rna[g, cells314] > 0)
}

# join old metadata / ADT / scrublet
old_md <- old@meta.data
old_md$barcode <- colnames(old)
keep_old <- intersect(
  c("barcode", "cd8_state", "seurat_clusters", "scrublet_score", "scrublet_cluster_score",
    "bh_pval", "nFeature_RNA", "percent.mt"),
  colnames(old_md)
)
old_s <- old_md[, keep_old, drop = FALSE]
names(old_s)[names(old_s) != "barcode"] <- paste0("old_", names(old_s)[names(old_s) != "barcode"])
tab <- merge(tab, old_s, by = "barcode", all.x = TRUE)

if (!is.null(adt_mat) && length(adt_use)) {
  common <- intersect(tab$barcode, colnames(adt_mat))
  adt_df <- as.data.frame(t(as.matrix(adt_mat[adt_use, common, drop = FALSE])))
  names(adt_df) <- paste0("adt_", gsub("[^A-Za-z0-9]+", "_", names(adt_df)))
  adt_df$barcode <- common
  tab <- merge(tab, adt_df, by = "barcode", all.x = TRUE)
}

if (!is.null(df_call)) {
  tab <- merge(tab, df_call, by = "barcode", all.x = TRUE)
}

write_safe(tab, "revision_v6_stemlike664_cell_qc.csv")

summarize_group <- function(d, name) {
  numcol <- function(x) {
    if (is.null(x) || all(is.na(x))) return(c(med = NA, q25 = NA, q75 = NA, mean = NA))
    c(med = median(x, na.rm = TRUE), q25 = as.numeric(quantile(x, 0.25, na.rm = TRUE)),
      q75 = as.numeric(quantile(x, 0.75, na.rm = TRUE)), mean = mean(x, na.rm = TRUE))
  }
  pct_pos <- function(x) if (is.null(x) || all(is.na(x))) NA else round(100 * mean(x > 0, na.rm = TRUE), 1)
  rec <- data.frame(
    qc_group = name,
    n = nrow(d),
    n_sample = length(unique(d$sampleID[!is.na(d$sampleID)])),
    med_nFeature = numcol(d$nFeature_RNA)["med"],
    med_percent.mt = numcol(d$percent.mt)["med"],
    stringsAsFactors = FALSE
  )
  for (g in present) {
    rec[[paste0("pct_", g)]] <- pct_pos(d[[paste0("rna_", gsub("-", ".", g))]])
  }
  adt_cols <- grep("^adt_", names(d), value = TRUE)
  for (g in adt_cols) {
    rec[[paste0("med_", g)]] <- numcol(d[[g]])["med"]
    rec[[paste0("pctpos_", g)]] <- pct_pos(d[[g]])
  }
  if ("scrublet_score" %in% names(d) || "old_scrublet_score" %in% names(d)) {
    sc <- if ("old_scrublet_score" %in% names(d)) d$old_scrublet_score else d$scrublet_score
    rec$med_scrublet <- numcol(sc)["med"]
    rec$pct_scrublet_gt_0_2 <- round(100 * mean(sc > 0.2, na.rm = TRUE), 2)
  }
  if ("doublet_call" %in% names(d)) {
    rec$n_DF_doublet <- sum(d$doublet_call == "Doublet", na.rm = TRUE)
    rec$n_DF_singlet <- sum(d$doublet_call == "Singlet", na.rm = TRUE)
    rec$n_DF_NA <- sum(is.na(d$doublet_call) | d$doublet_call == "")
  }
  rec
}

groups <- unique(tab$qc_group)
summ <- do.call(rbind, lapply(groups, function(g) summarize_group(tab[tab$qc_group == g, ], g)))
write_safe(summ, "revision_v6_stemlike664_group_qc_summary.csv")

# fail gates on 664
s <- tab[tab$qc_group == "strict664", ]
gates <- data.frame(
  gate = c(
    "n_664",
    "RNA_CD8A_pos",
    "RNA_CD4_pos",
    "RNA_CD8A_pos_CD4_neg",
    "RNA_TCF7_pos",
    "RNA_CCR7_pos",
    "RNA_SELL_pos",
    "RNA_LEF1_pos",
    "RNA_GZMK_pos",
    "RNA_GZMB_pos",
    "RNA_FGFBP2_pos",
    "RNA_TRDC_pos",
    "RNA_SLC4A10_pos",
    "RNA_MS4A1_pos",
    "RNA_HBB_pos",
    "RNA_MKI67_pos",
    "nFeature_lt_800",
    "percent.mt_gt_10",
    "ADT_available",
    "ADT_CD8_gt_0",
    "ADT_CD4_gt_0",
    "ADT_CD45RA_gt_CD45RO",
    "DF_Doublet",
    "DF_Singlet",
    "DF_unmatched",
    "scrublet_gt_0_2"
  ),
  n = NA_integer_,
  pct = NA_real_,
  stringsAsFactors = FALSE
)
set_gate <- function(name, x) {
  gates$n[gates$gate == name] <<- sum(x, na.rm = TRUE)
  gates$pct[gates$gate == name] <<- round(100 * mean(x, na.rm = TRUE), 2)
}
set_gate("n_664", rep(TRUE, nrow(s)))
set_gate("RNA_CD8A_pos", s$rna_CD8A == 1)
set_gate("RNA_CD4_pos", s$rna_CD4 == 1)
set_gate("RNA_CD8A_pos_CD4_neg", s$rna_CD8A == 1 & s$rna_CD4 == 0)
set_gate("RNA_TCF7_pos", s$rna_TCF7 == 1)
set_gate("RNA_CCR7_pos", s$rna_CCR7 == 1)
set_gate("RNA_SELL_pos", s$rna_SELL == 1)
set_gate("RNA_LEF1_pos", s$rna_LEF1 == 1)
set_gate("RNA_GZMK_pos", s$rna_GZMK == 1)
set_gate("RNA_GZMB_pos", s$rna_GZMB == 1)
set_gate("RNA_FGFBP2_pos", s$rna_FGFBP2 == 1)
set_gate("RNA_TRDC_pos", s$rna_TRDC == 1)
set_gate("RNA_SLC4A10_pos", s$rna_SLC4A10 == 1)
set_gate("RNA_MS4A1_pos", s$rna_MS4A1 == 1)
set_gate("RNA_HBB_pos", s$rna_HBB == 1)
set_gate("RNA_MKI67_pos", s$rna_MKI67 == 1)
set_gate("nFeature_lt_800", s$nFeature_RNA < 800)
set_gate("percent.mt_gt_10", s$percent.mt > 10)
if ("adt_CD8A_1" %in% names(s) || "adt_CD8A.1" %in% names(s)) {
  c8 <- if ("adt_CD8A_1" %in% names(s)) s$adt_CD8A_1 else s$adt_CD8A.1
  c4 <- if ("adt_CD4_1" %in% names(s)) s$adt_CD4_1 else s$adt_CD4.1
  ra <- if ("adt_CD45RA" %in% names(s)) s$adt_CD45RA else NA
  ro <- if ("adt_CD45RO" %in% names(s)) s$adt_CD45RO else NA
  set_gate("ADT_available", !is.na(c8))
  set_gate("ADT_CD8_gt_0", !is.na(c8) & c8 > 0)
  set_gate("ADT_CD4_gt_0", !is.na(c4) & c4 > 0)
  if (!all(is.na(ra))) set_gate("ADT_CD45RA_gt_CD45RO", !is.na(ra) & !is.na(ro) & ra > ro)
}
if ("doublet_call" %in% names(s)) {
  set_gate("DF_Doublet", s$doublet_call == "Doublet")
  set_gate("DF_Singlet", s$doublet_call == "Singlet")
  set_gate("DF_unmatched", is.na(s$doublet_call) | s$doublet_call == "")
}
sc <- if ("old_scrublet_score" %in% names(s)) s$old_scrublet_score else NULL
if (!is.null(sc)) set_gate("scrublet_gt_0_2", sc > 0.2)
write_safe(gates, "revision_v6_stemlike664_fail_gates.csv")

cat("group counts\n")
print(table(tab$qc_group))
cat("STEMLIKE664_QC_DONE\n")

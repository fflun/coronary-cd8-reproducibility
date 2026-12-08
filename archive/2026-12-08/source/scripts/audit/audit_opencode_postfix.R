source("config/paths.R")
suppressPackageStartupMessages(library(Seurat))

out_dir <- "C:/Users/CYZ20/Documents/单细胞测序/results/tables"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

t_path <- "data/objects/GSE314596_TCells_annotated.rds"
cd8_path <- "data/objects/GSE314596_CD8_purified.rds"

stopifnot(file.exists(t_path), file.exists(cd8_path))
tobj <- readRDS(t_path)
cd8 <- readRDS(cd8_path)

cat("T object cells:", ncol(tobj), "\n")
cat("CD8 object cells:", ncol(cd8), "\n")
cat("T object reductions:", paste(Reductions(tobj), collapse = ", "), "\n")
cat("CD8 object reductions:", paste(Reductions(cd8), collapse = ", "), "\n")
cat("T metadata columns:\n")
print(colnames(tobj@meta.data))

key_fields <- intersect(
  c("orig.ident", "sampleID", "donor", "patient", "Patient", "HF", "Disease", "Stent"),
  colnames(tobj@meta.data)
)
key_summary <- data.frame(
  field = key_fields,
  n_nonmissing = vapply(key_fields, function(x) sum(!is.na(tobj@meta.data[[x]])), integer(1)),
  n_unique = vapply(key_fields, function(x) length(unique(na.omit(tobj@meta.data[[x]]))), integer(1)),
  stringsAsFactors = FALSE
)
write.csv(key_summary, file.path(out_dir, "GSE314596_postfix_metadata_field_summary.csv"), row.names = FALSE)

DefaultAssay(cd8) <- "RNA"
rna <- GetAssayData(cd8, assay = "RNA", layer = "data")
markers <- c(
  "CD3D", "CD3E", "TRAC", "CD8A", "CD8B", "CD4", "TRDC", "SLC4A10",
  "TCF7", "LEF1", "CCR7", "SELL", "IL7R", "BCL2", "CD27", "CD28",
  "GZMB", "GZMH", "GZMK", "PRF1", "NKG7", "GNLY", "KLRG1", "CX3CR1",
  "PDCD1", "TOX", "LAG3", "HAVCR2", "TIGIT", "CTLA4",
  "MKI67", "TOP2A", "STMN1", "TYMS", "UBE2C"
)
present <- intersect(markers, rownames(rna))

pct_by <- function(group) {
  lv <- unique(as.character(group))
  do.call(rbind, lapply(lv, function(g) {
    cells <- colnames(cd8)[as.character(group) == g]
    vals <- vapply(present, function(m) 100 * mean(rna[m, cells, drop = TRUE] > 0), numeric(1))
    data.frame(group = g, n = length(cells), as.list(round(vals, 3)), check.names = FALSE)
  }))
}

cluster_pct <- pct_by(cd8$seurat_clusters)
state_pct <- pct_by(cd8$cd8_state)
write.csv(cluster_pct, file.path(out_dir, "GSE314596_postfix_CD8_cluster_marker_pct.csv"), row.names = FALSE)
write.csv(state_pct, file.path(out_dir, "GSE314596_postfix_CD8_state_marker_pct.csv"), row.names = FALSE)

state_cluster <- as.data.frame.matrix(table(cd8$seurat_clusters, cd8$cd8_state))
state_cluster$cluster <- rownames(state_cluster)
rownames(state_cluster) <- NULL
state_cluster <- state_cluster[, c("cluster", setdiff(colnames(state_cluster), "cluster")), drop = FALSE]
write.csv(state_cluster, file.path(out_dir, "GSE314596_postfix_CD8_state_x_cluster.csv"), row.names = FALSE)

if ("subtype8" %in% colnames(cd8@meta.data)) {
  source_subtype <- as.data.frame.matrix(table(cd8$subtype8, cd8$cd8_state))
  source_subtype$source_subtype8 <- rownames(source_subtype)
  rownames(source_subtype) <- NULL
  source_subtype <- source_subtype[, c("source_subtype8", setdiff(colnames(source_subtype), "source_subtype8")), drop = FALSE]
  write.csv(source_subtype, file.path(out_dir, "GSE314596_postfix_CD8_state_x_source_subtype.csv"), row.names = FALSE)
}

if ("cell.type" %in% colnames(cd8@meta.data)) {
  author_celltype <- as.data.frame.matrix(table(cd8$cell.type, cd8$cd8_state))
  author_celltype$author_cell_type <- rownames(author_celltype)
  rownames(author_celltype) <- NULL
  author_celltype <- author_celltype[, c("author_cell_type", setdiff(colnames(author_celltype), "author_cell_type")), drop = FALSE]
  write.csv(author_celltype, file.path(out_dir, "GSE314596_postfix_CD8_state_x_author_celltype.csv"), row.names = FALSE)
}

qc_fields <- intersect(c("scrublet_score", "scrublet_cluster_score", "bh_pval", "percent.mt", "nFeature_RNA"), colnames(cd8@meta.data))
qc_state <- do.call(rbind, lapply(levels(cd8$cd8_state), function(s) {
  cells <- colnames(cd8)[cd8$cd8_state == s]
  row <- data.frame(state = s, n = length(cells), stringsAsFactors = FALSE)
  for (f in qc_fields) {
    x <- as.numeric(cd8@meta.data[cells, f])
    row[[paste0(f, "_median")]] <- median(x, na.rm = TRUE)
    row[[paste0(f, "_q95")]] <- quantile(x, 0.95, na.rm = TRUE, names = FALSE)
  }
  if ("bh_pval" %in% qc_fields) row$bh_pval_lt_0_05_pct <- 100 * mean(cd8@meta.data[cells, "bh_pval"] < 0.05, na.rm = TRUE)
  row
}))
write.csv(qc_state, file.path(out_dir, "GSE314596_postfix_CD8_state_QC_summary.csv"), row.names = FALSE)

sample_tab <- as.data.frame.matrix(table(cd8$sampleID, cd8$cd8_state))
sample_tab$sampleID <- rownames(sample_tab)
rownames(sample_tab) <- NULL
sample_tab$n_cd8 <- rowSums(sample_tab[, setdiff(colnames(sample_tab), "sampleID"), drop = FALSE])
sample_tab$stem_pct <- 100 * sample_tab$Stem_like_CD8 / sample_tab$n_cd8
sample_tab$HF <- as.character(cd8$HF[match(sample_tab$sampleID, cd8$sampleID)])

summarize_stem <- function(d, scenario) {
  groups <- sort(unique(d$HF))
  do.call(rbind, lapply(groups, function(g) {
    x <- d[d$HF == g, , drop = FALSE]
    data.frame(
      scenario = scenario,
      HF = g,
      n_samples = nrow(x),
      median_stem_pct = median(x$stem_pct),
      min_stem_pct = min(x$stem_pct),
      max_stem_pct = max(x$stem_pct),
      stringsAsFactors = FALSE
    )
  }))
}

sens <- rbind(
  summarize_stem(sample_tab, "all_samples"),
  summarize_stem(sample_tab[sample_tab$n_cd8 >= 50, , drop = FALSE], "n_cd8_ge_50"),
  summarize_stem(sample_tab[!sample_tab$sampleID %in% c("sample10", "sample22"), , drop = FALSE], "exclude_sample10_22")
)
write.csv(sens, file.path(out_dir, "GSE314596_postfix_stem_sample_sensitivity.csv"), row.names = FALSE)

assay_summary <- data.frame(
  assay = Assays(tobj),
  n_features = vapply(Assays(tobj), function(a) nrow(tobj[[a]]), integer(1)),
  stringsAsFactors = FALSE
)
write.csv(assay_summary, file.path(out_dir, "GSE314596_postfix_assay_summary.csv"), row.names = FALSE)
if ("ADT" %in% Assays(tobj)) {
  adt_features <- rownames(tobj[["ADT"]])
  writeLines(adt_features[grepl("CD4|CD8|TRAV|TCR|V[A-Z]", adt_features, ignore.case = TRUE)],
             file.path(out_dir, "GSE314596_postfix_relevant_ADT_features.txt"))

  adt_present <- intersect(c("CD4.1", "CD8A.1", "TCR.alpha.beta", "TCR.gamma.delta", "TCRvgamma9", "TCRvdelta2"), adt_features)
  adt <- GetAssayData(cd8, assay = "ADT", layer = "data")
  adt_state <- do.call(rbind, lapply(levels(cd8$cd8_state), function(s) {
    cells <- colnames(cd8)[cd8$cd8_state == s]
    row <- data.frame(state = s, n = length(cells), stringsAsFactors = FALSE)
    for (f in adt_present) {
      x <- as.numeric(adt[f, cells])
      row[[paste0(f, "_median")]] <- median(x, na.rm = TRUE)
      row[[paste0(f, "_q25")]] <- quantile(x, 0.25, na.rm = TRUE, names = FALSE)
      row[[paste0(f, "_q75")]] <- quantile(x, 0.75, na.rm = TRUE, names = FALSE)
    }
    row
  }))
  write.csv(adt_state, file.path(out_dir, "GSE314596_postfix_CD8_state_ADT_summary.csv"), row.names = FALSE)
}

old_table <- file.path(out_dir, "GSE314596_CD8_cluster_stem_cyto.csv")
if (file.exists(old_table)) {
  old <- read.csv(old_table, check.names = FALSE)
  comparable <- intersect(colnames(old), colnames(cluster_pct))
  old <- old[order(as.integer(old$cluster)), comparable, drop = FALSE]
  now <- cluster_pct[order(as.integer(cluster_pct$group)), comparable, drop = FALSE]
  names(now)[names(now) == "group"] <- "cluster"
  same <- identical(as.character(old$cluster), as.character(now$cluster)) &&
    isTRUE(all.equal(old[, setdiff(comparable, "cluster"), drop = FALSE],
                     now[, setdiff(comparable, "cluster"), drop = FALSE],
                     tolerance = 0.11, check.attributes = FALSE))
  cat("Archived stem/cyto table reproducible from current object:", same, "\n")
}

cat("CD8 state counts:\n")
print(table(cd8$cd8_state))
cat("Sample sensitivity:\n")
print(sens)
cat("POSTFIX_AUDIT_DONE\n")

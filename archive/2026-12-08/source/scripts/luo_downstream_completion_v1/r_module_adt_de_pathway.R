args <- commandArgs(TRUE)
phase <- args[1]
setwd(args[2])
options(warn = 1, stringsAsFactors = FALSE, mc.cores = 1, timeout = 90)
Sys.setenv(OMP_NUM_THREADS = "1", OPENBLAS_NUM_THREADS = "1", MKL_NUM_THREADS = "1")

.libPaths(c(
  "/home/data/t130627/coronary_Tcell/atlas/results/LUO_UPSTREAM_RECOMPUTE_v1/run01/task_library",
  "/home/data/t130627/coronary_Tcell/atlas/results/HUMAN_CD8_LUO_TARGET_FUNCTION_COMPARISON_01_v1/run01/task_library",
  "/home/data/t130627/coronary_Tcell/atlas/results/HUMAN_GSE222318_AZ_AT3_CD8_IDENTITY_STATE_TCR_02_v1/private_R_library",
  "/home/data/t130627/coronary_Tcell/atlas/results/HUMAN_GSE253903_CAI41_PROGRAM_ANALYSIS_01_v1/Rlib",
  "/home/data/t130627/R_libs",
  .libPaths()
))

suppressPackageStartupMessages({
  library(Seurat)
  library(Matrix)
  library(edgeR)
  library(limma)
  library(statmod)
  library(clusterProfiler)
  library(AnnotationDbi)
  library(org.Hs.eg.db)
  library(fgsea)
  library(BiocParallel)
  library(data.table)
  library(jsonlite)
  library(digest)
})

data.table::setDTthreads(2)
future::plan("sequential")

cfg <- jsonlite::fromJSON("config.json", simplifyVector = TRUE)
seed <- as.integer(cfg$seed)
set.seed(seed)

check <- function(cond, label) {
  if (!isTRUE(cond)) stop(paste("CHECK_FAIL:", label))
  cat(sprintf("[%s] PASS %s\n", format(Sys.time(), "%H:%M:%S"), label))
  flush.console()
}

json_out <- function(x, p) jsonlite::write_json(x, p, auto_unbox = TRUE, pretty = TRUE, digits = NA, na = "null")
csv_out <- function(x, p) write.csv(x, p, row.names = FALSE, na = "NA")
gz_out <- function(x, p) {
  con <- gzfile(p, "wt")
  on.exit(close(con))
  write.csv(x, con, row.names = FALSE, na = "NA")
}
gz_read <- function(p) {
  read.csv(gzfile(p), check.names = FALSE, stringsAsFactors = FALSE)
}

build_and_load_kegg_cache <- function() {
  links <- read.delim("resources/pathway_hsa_links.tsv", header = FALSE, sep = "\t", colClasses = "character", quote = "", check.names = FALSE)
  pnames <- read.delim("resources/pathway_hsa_names.tsv", header = FALSE, sep = "\t", colClasses = "character", quote = "", check.names = FALSE)
  check(ncol(links) == 2L && all(grepl("^path:hsa[0-9]{5}$", links[, 1])) && all(grepl("^hsa:[0-9]+$", links[, 2])), "kegg_links_schema")
  check(ncol(pnames) == 2L && all(grepl("^hsa[0-9]{5}$", pnames[, 1])) && !anyDuplicated(pnames[, 1]), "kegg_names_schema")
  links[, 1] <- gsub("[^:]+:", "", links[, 1])
  links[, 2] <- gsub("[^:]+:", "", links[, 2])
  pnames[, 2] <- sub("\\s-\\s[^-]+$", "", pnames[, 2])
  links <- links[links[, 1] %in% pnames[, 1], , drop = FALSE]
  cache <- list(organism = "hsa", `_type_` = "KEGG", KEGGPATHID2NAME = pnames, KEGGPATHID2EXTID = links)
  saveRDS(cache, "KEGG_cache.rds")
  env <- get("get_KEGG_Env", asNamespace("clusterProfiler"))()
  list2env(cache, envir = env)
  cache
}

map_symbols_unique <- function(syms) {
  syms <- unique(as.character(syms))
  raw_map <- suppressMessages(AnnotationDbi::select(org.Hs.eg.db, keys = syms, columns = "ENTREZID", keytype = "SYMBOL"))
  raw_map <- raw_map[!is.na(raw_map$ENTREZID) & nzchar(raw_map$ENTREZID), , drop = FALSE]
  raw_map <- unique(raw_map[, c("SYMBOL", "ENTREZID")])
  sym_n <- table(raw_map$SYMBOL)
  ent_n <- table(raw_map$ENTREZID)
  keep <- raw_map$SYMBOL %in% names(sym_n)[sym_n == 1L] & raw_map$ENTREZID %in% names(ent_n)[ent_n == 1L]
  raw_map[keep, , drop = FALSE]
}

tag_genes <- function(df, gene_col = "gene") {
  g <- as.character(df[[gene_col]])
  scored_all <- unique(unlist(cfg$gene_programs[c("Luo_Stemness", "Luo_Cytotoxicity", "Luo_Exhaustion", "Luo_Proliferation")]))
  df$annotation_related <- g %in% cfg$annotation_related_genes
  df$table210_scored <- g %in% scored_all
  df$lineage_related <- g %in% cfg$lineage_related_genes
  df$role_class <- ifelse(
    df$annotation_related | df$lineage_related, "ANNOTATION_OR_LINEAGE_MARKER",
    ifelse(df$table210_scored, "LUO_TABLE210_PROGRAM_GENE", "NON_CIRCULAR_CONTEXT_GENE")
  )
  df
}

run_ora_suite <- function(up_syms, down_syms, bg_syms, prefix, kegg_cache) {
  umap <- map_symbols_unique(bg_syms)
  ent_to_sym <- setNames(umap$SYMBOL, umap$ENTREZID)
  bg_ent <- unique(umap$ENTREZID)
  up_ent <- unique(umap$ENTREZID[umap$SYMBOL %in% up_syms])
  down_ent <- unique(umap$ENTREZID[umap$SYMBOL %in% down_syms])
  overlap_conflict <- intersect(up_ent, down_ent)
  if (length(overlap_conflict) > 0L) {
    up_ent <- setdiff(up_ent, overlap_conflict)
    down_ent <- setdiff(down_ent, overlap_conflict)
  }

  all_rows <- list()
  fam_rows <- list()
  dir_inputs <- list(up = up_ent, down = down_ent)

  for (dir_nm in c("up", "down")) {
    genes_in <- dir_inputs[[dir_nm]]
    for (ont_nm in c("BP", "CC", "MF")) {
      fam_id <- paste0(prefix, "_", dir_nm, "_GO_", ont_nm)
      if (length(genes_in) >= 3L) {
        eg <- suppressMessages(clusterProfiler::enrichGO(
          gene = genes_in, universe = bg_ent, OrgDb = org.Hs.eg.db, keyType = "ENTREZID",
          ont = ont_nm, pAdjustMethod = "BH", pvalueCutoff = 1, qvalueCutoff = 1,
          minGSSize = 10, maxGSSize = 500, readable = TRUE
        ))
      } else {
        eg <- NULL
      }
      res_df <- if (!is.null(eg) && nrow(eg@result) > 0L) as.data.frame(eg@result) else data.frame()
      if (nrow(res_df) > 0L) {
        res_df$analysis_prefix <- prefix
        res_df$direction <- dir_nm
        res_df$database <- paste0("GO_", ont_nm)
        all_rows[[fam_id]] <- res_df
      }
      fam_rows[[fam_id]] <- data.frame(
        analysis_prefix = prefix, direction = dir_nm, database = paste0("GO_", ont_nm),
        input_entrez = length(genes_in), background_entrez = length(bg_ent),
        tested_terms = nrow(res_df),
        sig_BH_005 = if (nrow(res_df) > 0L) sum(res_df$p.adjust < 0.05, na.rm = TRUE) else 0L,
        sig_raw_005 = if (nrow(res_df) > 0L) sum(res_df$pvalue < 0.05, na.rm = TRUE) else 0L
      )
    }

    # Offline KEGG ORA
    fam_k <- paste0(prefix, "_", dir_nm, "_KEGG")
    if (length(genes_in) >= 3L) {
      ek <- suppressMessages(clusterProfiler::enrichKEGG(
        gene = genes_in, organism = "hsa", keyType = "kegg", universe = bg_ent,
        pvalueCutoff = 1, qvalueCutoff = 1, pAdjustMethod = "BH",
        minGSSize = 10, maxGSSize = 500, use_internal_data = FALSE
      ))
    } else {
      ek <- NULL
    }
    k_df <- if (!is.null(ek) && nrow(ek@result) > 0L) as.data.frame(ek@result) else data.frame()
    if (nrow(k_df) > 0L) {
      # Add readable gene symbols alongside entrez IDs
      k_df$geneSymbol <- vapply(strsplit(k_df$geneID, "/"), function(ids) {
        s <- ent_to_sym[ids]
        paste(ifelse(is.na(s), ids, s), collapse = "/")
      }, character(1))
      k_df$analysis_prefix <- prefix
      k_df$direction <- dir_nm
      k_df$database <- "KEGG"
      all_rows[[fam_k]] <- k_df
    }
    fam_rows[[fam_k]] <- data.frame(
      analysis_prefix = prefix, direction = dir_nm, database = "KEGG",
      input_entrez = length(genes_in), background_entrez = length(bg_ent),
      tested_terms = nrow(k_df),
      sig_BH_005 = if (nrow(k_df) > 0L) sum(k_df$p.adjust < 0.05, na.rm = TRUE) else 0L,
      sig_raw_005 = if (nrow(k_df) > 0L) sum(k_df$pvalue < 0.05, na.rm = TRUE) else 0L
    )
  }

  list(
    results = as.data.frame(data.table::rbindlist(all_rows, fill = TRUE)),
    summary = as.data.frame(data.table::rbindlist(fam_rows, fill = TRUE)),
    mapped_bg = umap
  )
}

if (phase == "preflight") {
  check(!file.exists("r_preflight.json"), "fresh_r_preflight")
  pkg_versions <- sapply(
    c("Seurat", "Matrix", "edgeR", "limma", "statmod", "clusterProfiler", "AnnotationDbi", "org.Hs.eg.db", "fgsea", "data.table", "jsonlite", "digest"),
    function(p) as.character(packageVersion(p))
  )
  check(pkg_versions[["Seurat"]] == "5.6.0", "Seurat_5_6_0")
  check(pkg_versions[["edgeR"]] == "4.8.2", "edgeR_4_8_2")
  check(pkg_versions[["clusterProfiler"]] == "4.18.4", "clusterProfiler_4_18_4")

  # 1. Synthetic Seurat FindMarkers check (no real data read)
  set.seed(seed)
  syn_m <- Matrix::Matrix(matrix(rpois(400 * 80, 1.5), nrow = 400, dimnames = list(paste0("SYNG", 1:400), paste0("SYNC", 1:80))), sparse = TRUE)
  syn_m[1:25, 1:40] <- syn_m[1:25, 1:40] + 8L
  syn_o <- Seurat::CreateSeuratObject(counts = syn_m, min.cells = 0, min.features = 0)
  syn_o <- Seurat::NormalizeData(syn_o, verbose = FALSE)
  Seurat::Idents(syn_o) <- factor(rep(c("A", "B"), each = 40))
  syn_fm <- Seurat::FindMarkers(syn_o, ident.1 = "A", ident.2 = "B", test.use = "wilcox", min.pct = 0.1, logfc.threshold = 0, verbose = FALSE)
  check(nrow(syn_fm) > 25L && all(syn_fm[paste0("SYNG", 1:10), "avg_log2FC"] > 0), "synthetic_Seurat_FindMarkers")

  # 2. Synthetic paired edgeR QLF check
  ds <- data.frame(donor = factor(rep(paste0("D", 1:12), each = 2)), arm = factor(rep(c("ref", "target"), 12), levels = c("ref", "target")))
  pb <- matrix(rnbinom(300 * 24, mu = 80, size = 15), nrow = 300, dimnames = list(paste0("G", 1:300), paste0("L", 1:24)))
  pb[1:15, ds$arm == "target"] <- pb[1:15, ds$arm == "target"] * 4L
  dge <- edgeR::DGEList(counts = pb)
  keep <- edgeR::filterByExpr(dge, group = ds$arm)
  dge <- dge[keep, , keep.lib.sizes = FALSE]
  dge <- edgeR::calcNormFactors(dge)
  des <- model.matrix(~ donor + arm, data = ds)
  dge <- edgeR::estimateDisp(dge, des, robust = TRUE)
  fit <- edgeR::glmQLFit(dge, des, robust = TRUE)
  qlf <- edgeR::glmQLFTest(fit, coef = "armtarget")$table
  check(all(qlf[paste0("G", 1:15), "logFC"] > 1) && all(is.finite(qlf$PValue)), "synthetic_edgeR_paired_QLF")

  # 3. Synthetic org.Hs.eg.db + GO + offline KEGG + fgsea check
  kcache <- build_and_load_kegg_cache()
  test_syms <- c("TCF7", "LEF1", "CCR7", "SELL", "IL7R", "CD69", "GZMK", "GZMB", "PRF1", "NKG7", "IFNG", "CD3D", "CD3E", "CD8A", "LCK", "ZAP70", "LAT", "ITK", "CD28", "PDCD1", "CTLA4", "HLA-DRA", "HLA-DRB1", "FOS", "JUN")
  um <- map_symbols_unique(test_syms)
  check(nrow(um) >= 20L, "synthetic_org_Hs_mapping")
  sizes <- table(kcache$KEGGPATHID2EXTID[, 1])
  term1 <- sort(names(sizes)[sizes >= 10L & sizes <= 500L])[1]
  ex_ent <- head(sort(kcache$KEGGPATHID2EXTID[kcache$KEGGPATHID2EXTID[, 1] == term1, 2]), 12)
  ek_syn <- clusterProfiler::enrichKEGG(gene = ex_ent, organism = "hsa", keyType = "kegg", universe = unique(kcache$KEGGPATHID2EXTID[, 2]), pvalueCutoff = 1, qvalueCutoff = 1, pAdjustMethod = "BH", minGSSize = 10, maxGSSize = 500, use_internal_data = FALSE)
  check(!is.null(ek_syn) && nrow(ek_syn@result) > 0L, "synthetic_offline_enrichKEGG")

  rk <- setNames(seq(3, -3, length.out = 200), paste0("G", 1:200))
  fg_syn <- fgsea::fgseaSimple(pathways = list(p_up = paste0("G", 1:20), p_dn = paste0("G", 181:200)), stats = rk, nperm = 1000, minSize = 5, maxSize = 500, scoreType = "std", BPPARAM = BiocParallel::SerialParam())
  check(nrow(fg_syn) == 2L && fg_syn[pathway == "p_up", NES] > 0 && fg_syn[pathway == "p_dn", NES] < 0, "synthetic_fgseaSimple")

  # 4. Synthetic gzfile read/write check
  gz_out(data.frame(id = c("c1", "c2"), val = c(1.5, 2.5)), "syn_test.csv.gz")
  syn_back <- gz_read("syn_test.csv.gz")
  check(nrow(syn_back) == 2L && identical(syn_back$id, c("c1", "c2")), "synthetic_gzfile_io")
  unlink("syn_test.csv.gz")

  capture.output(sessionInfo(), file = "r_preflight_sessionInfo.txt")
  json_out(list(
    status = "R_PREFLIGHT_PASS",
    real_data_read = FALSE,
    versions = as.list(pkg_versions),
    kegg_cache_sha256 = digest::digest(file = "KEGG_cache.rds", algo = "sha256"),
    kegg_pathways = nrow(kcache$KEGGPATHID2NAME),
    kegg_links = nrow(kcache$KEGGPATHID2EXTID)
  ), "r_preflight.json")
  quit(status = 0)
}

check(phase %in% c("compute", "resume_a3"), "r_compute_or_resume_phase")
check(file.exists("r_preflight.json"), "r_preflight_exists")
pf <- jsonlite::fromJSON("r_preflight.json")
check(pf$status == "R_PREFLIGHT_PASS", "r_preflight_passed")
check(!file.exists("r_compute_done.json"), "no_duplicate_r_compute")
as_bool <- function(x) tolower(as.character(x)) %in% c("true", "t", "1")

# Load offline KEGG cache into clusterProfiler session env
kcache <- readRDS("KEGG_cache.rds")
check(digest::digest(file = "KEGG_cache.rds", algo = "sha256") == pf$kegg_cache_sha256, "kegg_cache_hash_verified")
env_kegg <- get("get_KEGG_Env", asNamespace("clusterProfiler"))()
list2env(kcache, envir = env_kegg)

# Verify source RDS SHA256 before reading
rds_cd8 <- cfg$remote_inputs$luo_cd8ab_rds
rds_adt <- cfg$remote_inputs$bounded_adt_rds
sha_cd8_before <- digest::digest(file = rds_cd8, algo = "sha256")
sha_adt_before <- digest::digest(file = rds_adt, algo = "sha256")
check(sha_cd8_before == cfg$remote_inputs$luo_cd8ab_sha256, "luo_cd8ab_rds_sha_match")
check(file.info(rds_adt)$size == cfg$remote_inputs$bounded_adt_bytes, "bounded_adt_rds_bytes_match")

cells_df <- gz_read("cells_16657.csv.gz")
clin_df <- read.csv("clinical_26.csv", check.names = FALSE, stringsAsFactors = FALSE)
check(nrow(cells_df) == 16657L && nrow(clin_df) == 26L, "staged_metadata_dimensions")

cat("Loading LUO_CD8AB_result.rds and bounded_nonRNA_layers.rds...\n")
flush.console()
obj <- readRDS(rds_cd8)
adt_bundle <- readRDS(rds_adt)

check(identical(colnames(obj), cells_df$barcode), "exact_barcode_order_16657")
rna_counts <- Seurat::GetAssayData(obj, assay = "RNA", layer = "counts")
rna_data <- Seurat::GetAssayData(obj, assay = "RNA", layer = "data")
harm_emb <- Seurat::Embeddings(obj, "luo_harmony")
umap_emb <- Seurat::Embeddings(obj, "luo_umap")
check(ncol(harm_emb) == 30L && nrow(harm_emb) == 16657L, "harmony_30d_verified")

adt_counts_full <- adt_bundle$assays$ADT$counts
adt_clr_full <- adt_bundle$assays$ADT$data
check(all(cells_df$raw_id %in% colnames(adt_counts_full)), "all_16657_cells_in_ADT_counts")
check(identical(colnames(adt_counts_full), colnames(adt_clr_full)), "adt_counts_clr_colnames_match")

ix_adt <- match(cells_df$raw_id, colnames(adt_counts_full))
adt_counts <- adt_counts_full[, ix_adt, drop = FALSE]
adt_clr <- as.matrix(adt_clr_full[, ix_adt, drop = FALSE])
colnames(adt_counts) <- colnames(adt_clr) <- cells_df$barcode
rm(adt_bundle, adt_counts_full, adt_clr_full)
gc()

check(nrow(adt_clr) == 279L && ncol(adt_clr) == 16657L, "adt_279x16657_aligned")

# ==============================================================================
# PART A1: MULTI-MODAL CITE-SEQ SURFACE PROTEIN & TISSUE-RESIDENCY PROOF
# ==============================================================================
cat("Running Part A1: Multi-modal CITE-seq ADT & RNA tissue-residency analysis...\n")
flush.console()

cur_adt <- intersect(cfg$curated_adt_panel, rownames(adt_clr))
cur_rna <- intersect(cfg$curated_rna_panel, rownames(rna_data))
check(length(cur_adt) >= 30L && length(cur_rna) >= 55L, "curated_panels_present")

# Compute per-cell scores for all 8 biological gene programs
prog_scores <- data.frame(barcode = cells_df$barcode, stringsAsFactors = FALSE)
for (pnm in names(cfg$gene_programs)) {
  gs <- intersect(cfg$gene_programs[[pnm]], rownames(rna_data))
  check(length(gs) >= 3L, paste0("program_genes_", pnm))
  prog_scores[[paste0("prog_", pnm)]] <- as.numeric(Matrix::colMeans(rna_data[gs, , drop = FALSE]))
}
is_c2 <- cells_df$new_cluster == "LUO_V1_C2"
is_gzmk <- cells_df$luo_broad_state == "GZMK+ TCF7lo CD8+ T"
is_prf1 <- cells_df$luo_broad_state == "PRF1+GZMB+ TCF7lo CD8+ T"

if (phase == "compute") {
# 1. Broad-state & 11-cluster summary across all 279 ADT features
summarize_adt_by_group <- function(grp_vec, grp_type) {
  levs <- sort(unique(as.character(grp_vec)))
  rows <- lapply(levs, function(lv) {
    idx <- which(grp_vec == lv)
    sub_clr <- adt_clr[, idx, drop = FALSE]
    sub_cnt <- adt_counts[, idx, drop = FALSE]
    data.frame(
      group_type = grp_type,
      group = lv,
      cells = length(idx),
      adt_feature = rownames(adt_clr),
      mean_CLR = rowMeans(sub_clr),
      median_CLR = apply(sub_clr, 1, median),
      q25_CLR = apply(sub_clr, 1, quantile, probs = 0.25),
      q75_CLR = apply(sub_clr, 1, quantile, probs = 0.75),
      raw_gt0_pct = Matrix::rowMeans(sub_cnt > 0) * 100,
      CLR_gt05_pct = rowMeans(sub_clr > 0.5) * 100,
      CLR_gt10_pct = rowMeans(sub_clr > 1.0) * 100,
      stringsAsFactors = FALSE
    )
  })
  do.call(rbind, rows)
}

adt_summary_state <- rbind(
  summarize_adt_by_group(cells_df$luo_broad_state, "broad_state"),
  summarize_adt_by_group(cells_df$new_cluster, "cluster_11")
)
gz_out(adt_summary_state, "A1_all279_ADT_by_state_and_cluster.csv.gz")

# 2. Unbiased All-279-ADT Within-Donor Paired Screen (C2 TCF7hi vs GZMK+ TCF7lo, vs All_Other_CD8, vs PRF1+GZMB+ TCF7lo)
paired_adt_screen <- function(target_mask, ref_mask, contrast_name, min_n = 10L) {
  samps <- sort(unique(cells_df$sample_batch))
  valid_samps <- character()
  t_means <- list()
  r_means <- list()
  for (sb in samps) {
    it <- which(cells_df$sample_batch == sb & target_mask)
    ir <- which(cells_df$sample_batch == sb & ref_mask)
    if (length(it) >= min_n && length(ir) >= min_n) {
      valid_samps <- c(valid_samps, sb)
      t_means[[sb]] <- rowMeans(adt_clr[, it, drop = FALSE])
      r_means[[sb]] <- rowMeans(adt_clr[, ir, drop = FALSE])
    }
  }
  tm <- do.call(cbind, t_means)
  rm_mat <- do.call(cbind, r_means)
  diff_mat <- tm - rm_mat
  n_donors <- ncol(diff_mat)
  res <- data.frame(
    contrast = contrast_name,
    adt_feature = rownames(adt_clr),
    n_paired_donors = n_donors,
    mean_CLR_target = rowMeans(tm),
    mean_CLR_ref = rowMeans(rm_mat),
    mean_paired_diff_CLR = rowMeans(diff_mat),
    median_paired_diff_CLR = apply(diff_mat, 1, median),
    pos_diff_donors = rowSums(diff_mat > 0),
    neg_diff_donors = rowSums(diff_mat < 0),
    wilcox_p = apply(diff_mat, 1, function(d) {
      if (all(d == 0)) return(1.0)
      suppressWarnings(wilcox.test(d, mu = 0, exact = FALSE)$p.value)
    }),
    ttest_p = apply(diff_mat, 1, function(d) {
      if (sd(d) == 0) return(1.0)
      t.test(d, mu = 0)$p.value
    }),
    stringsAsFactors = FALSE
  )
  res$wilcox_FDR <- p.adjust(res$wilcox_p, method = "BH")
  res$ttest_FDR <- p.adjust(res$ttest_p, method = "BH")
  res[order(res$wilcox_p, -abs(res$mean_paired_diff_CLR)), ]
}

adt_paired_all <- rbind(
  paired_adt_screen(is_c2, !is_c2, "C2_TCF7hi_vs_AllOtherCD8", 10L),
  paired_adt_screen(is_c2, is_gzmk, "C2_TCF7hi_vs_GZMK_TCF7lo", 10L),
  paired_adt_screen(is_c2, is_prf1, "C2_TCF7hi_vs_PRF1_GZMB_TCF7lo", 10L)
)
csv_out(adt_paired_all, "A1_all279_ADT_paired_donor_tests.csv")

# 3. Donor x Broad-State multi-modal matrix (curated ADT + curated RNA + 8 programs)
donor_state_rows <- list()
for (sb in sort(unique(cells_df$sample_batch))) {
  for (st in sort(unique(cells_df$luo_broad_state))) {
    idx <- which(cells_df$sample_batch == sb & cells_df$luo_broad_state == st)
    if (length(idx) == 0L) next
    row_l <- list(sample_batch = sb, luo_broad_state = st, cells = length(idx))
    for (pnm in colnames(prog_scores)[-1]) {
      row_l[[pnm]] <- mean(prog_scores[[pnm]][idx])
    }
    for (af in cur_adt) {
      row_l[[paste0("ADT_CLR_", af)]] <- mean(adt_clr[af, idx])
    }
    for (rf in c("TCF7", "LEF1", "CCR7", "SELL", "IL7R", "MAL", "CD69", "ITGAE", "CXCR6", "CD44", "FAS", "GZMK", "GZMB", "PRF1", "NKG7", "IFNG", "FOS", "JUN", "NR4A1", "PDCD1", "TIGIT", "TOX", "ISG15", "HLA-DRA", "HLA-DRB1")) {
      if (rf %in% rownames(rna_data)) {
        row_l[[paste0("RNA_log_", rf)]] <- mean(rna_data[rf, idx])
        row_l[[paste0("RNA_pct_", rf)]] <- mean(rna_counts[rf, idx] > 0) * 100
      }
    }
    donor_state_rows[[paste(sb, st, sep = "::")]] <- as.data.frame(row_l, check.names = FALSE)
  }
}
donor_state_df <- as.data.frame(data.table::rbindlist(donor_state_rows, fill = TRUE))
gz_out(donor_state_df, "A1_donor_by_broadstate_multimodal.csv.gz")

# 4. Internal C2 (2,440 cells) Tissue-Residency Stratification (CD69 RNA+ vs RNA- and CD69.1 ADT quartiles)
c2_idx <- which(is_c2)
c2_cd69_rna_pos <- rna_counts["CD69", c2_idx] > 0
c2_cd69_adt_med <- median(adt_clr["CD69.1", c2_idx])
c2_strata <- list(
  C2_all_2440 = c2_idx,
  C2_CD69_RNA_pos = c2_idx[c2_cd69_rna_pos],
  C2_CD69_RNA_neg = c2_idx[!c2_cd69_rna_pos],
  C2_CD69_ADT_aboveMed = c2_idx[adt_clr["CD69.1", c2_idx] >= c2_cd69_adt_med],
  C2_CD69_ADT_belowMed = c2_idx[adt_clr["CD69.1", c2_idx] < c2_cd69_adt_med],
  Ref_GZMK_TCF7lo = which(is_gzmk),
  Ref_PRF1_GZMB_TCF7lo = which(is_prf1)
)
strata_rows <- list()
for (snm in names(c2_strata)) {
  ix <- c2_strata[[snm]]
  rl <- list(stratum = snm, cells = length(ix))
  for (af in c("CD69.1", "ITGAE.1", "CXCR6.1", "CD45RA", "CD45RO", "FAS.1", "CCR7.1", "SELL.1", "IL7R.1", "CD44.1", "CD27.1", "CD28.1", "CXCR3.1", "PDCD1.1", "TIGIT.1", "KLRG1.1", "HLA-DR", "CD3D.1", "CD8A.1", "CD4.1", "TCR.alpha.beta")) {
    if (af %in% rownames(adt_clr)) {
      rl[[paste0("mean_CLR_", af)]] <- mean(adt_clr[af, ix])
      rl[[paste0("median_CLR_", af)]] <- median(adt_clr[af, ix])
      rl[[paste0("pct_raw_gt0_", af)]] <- mean(adt_counts[af, ix] > 0) * 100
    }
  }
  for (rf in c("TCF7", "LEF1", "CCR7", "SELL", "IL7R", "MAL", "CD69", "CD44", "FAS", "FOS", "JUN", "NR4A1", "XCL1", "CCL5", "GZMK", "GZMB", "PRF1", "NKG7", "PDCD1", "TOX")) {
    if (rf %in% rownames(rna_data)) {
      rl[[paste0("mean_RNA_", rf)]] <- mean(rna_data[rf, ix])
      rl[[paste0("pct_RNA_", rf)]] <- mean(rna_counts[rf, ix] > 0) * 100
    }
  }
  strata_rows[[snm]] <- as.data.frame(rl, check.names = FALSE)
}
csv_out(as.data.frame(data.table::rbindlist(strata_rows, fill = TRUE)), "A1_C2_internal_CD69_residency_strata.csv")

# ==============================================================================
# PART A2: LUO FIG 3.4 & 3.6 STATE DE (WILCOX + PAIRED PSEUDOBULK) & GO/KEGG/GSEA
# ==============================================================================
cat("Running Part A2: State DE (Wilcox & Paired Pseudobulk edgeR) + GO/KEGG/fgsea...\n")
flush.console()

obj$state_c2_vs_rest <- ifelse(is_c2, "C2_TCF7hi", "All_Other_CD8")
obj$broad_state <- cells_df$luo_broad_state

run_wilcox_de <- function(o, group_col, id1, id2, comp_name) {
  Seurat::Idents(o) <- o@meta.data[[group_col]]
  set.seed(seed)
  fm <- Seurat::FindMarkers(
    o, ident.1 = id1, ident.2 = id2, assay = "RNA",
    test.use = "wilcox", min.pct = 0.1, logfc.threshold = 0,
    only.pos = FALSE, max.cells.per.ident = Inf, verbose = FALSE
  )
  fm$gene <- rownames(fm)
  fm$comparison <- comp_name
  fm$p_val_BH <- p.adjust(fm$p_val, method = "BH")
  fm <- tag_genes(fm, "gene")
  fm <- fm[order(fm$p_val, -abs(fm$avg_log2FC)), ]
  rownames(fm) <- NULL
  fm
}

wc_rest <- run_wilcox_de(obj, "state_c2_vs_rest", "C2_TCF7hi", "All_Other_CD8", "Wilcox_C2_vs_AllOtherCD8")
wc_gzmk <- run_wilcox_de(obj, "broad_state", "TCF7hi CD8+ T", "GZMK+ TCF7lo CD8+ T", "Wilcox_C2_vs_GZMK_TCF7lo")
wc_prf1 <- run_wilcox_de(obj, "broad_state", "TCF7hi CD8+ T", "PRF1+GZMB+ TCF7lo CD8+ T", "Wilcox_C2_vs_PRF1_GZMB_TCF7lo")

gz_out(wc_rest, "A2_Wilcox_C2_vs_AllOtherCD8.csv.gz")
gz_out(wc_gzmk, "A2_Wilcox_C2_vs_GZMK_TCF7lo.csv.gz")
gz_out(wc_prf1, "A2_Wilcox_C2_vs_PRF1_GZMB_TCF7lo.csv.gz")

# Paired Donor Pseudobulk edgeR QLF for State Comparisons
run_paired_pb_edgeR <- function(target_mask, ref_mask, comp_name, min_n = 10L) {
  samps <- sort(unique(cells_df$sample_batch))
  cols_list <- list()
  meta_rows <- list()
  for (sb in samps) {
    it <- which(cells_df$sample_batch == sb & target_mask)
    ir <- which(cells_df$sample_batch == sb & ref_mask)
    if (length(it) >= min_n && length(ir) >= min_n) {
      id_r <- paste0(sb, "__ref")
      id_t <- paste0(sb, "__target")
      cols_list[[id_r]] <- Matrix::rowSums(rna_counts[, ir, drop = FALSE])
      cols_list[[id_t]] <- Matrix::rowSums(rna_counts[, it, drop = FALSE])
      meta_rows[[id_r]] <- data.frame(lib_id = id_r, sample_batch = sb, arm = "ref", cells = length(ir))
      meta_rows[[id_t]] <- data.frame(lib_id = id_t, sample_batch = sb, arm = "target", cells = length(it))
    }
  }
  pb_mat <- do.call(cbind, cols_list)
  pb_md <- do.call(rbind, meta_rows)
  pb_md$sample_batch <- factor(pb_md$sample_batch)
  pb_md$arm <- factor(pb_md$arm, levels = c("ref", "target"))

  dge <- edgeR::DGEList(counts = pb_mat)
  keep <- edgeR::filterByExpr(dge, group = pb_md$arm)
  dge <- dge[keep, , keep.lib.sizes = FALSE]
  dge <- edgeR::calcNormFactors(dge)
  des <- model.matrix(~ sample_batch + arm, data = pb_md)
  dge <- edgeR::estimateDisp(dge, des, robust = TRUE)
  fit <- edgeR::glmQLFit(dge, des, robust = TRUE)
  tt <- edgeR::glmQLFTest(fit, coef = "armtarget")$table
  tt$gene <- rownames(tt)
  tt$FDR <- p.adjust(tt$PValue, method = "BH")
  tt$comparison <- comp_name
  tt$n_paired_donors <- length(unique(pb_md$sample_batch))
  tt <- tag_genes(tt, "gene")
  tt <- tt[order(tt$PValue, -abs(tt$logFC)), ]
  rownames(tt) <- NULL
  tt
}

pb_rest <- run_paired_pb_edgeR(is_c2, !is_c2, "PairedPB_C2_vs_AllOtherCD8", 10L)
pb_gzmk <- run_paired_pb_edgeR(is_c2, is_gzmk, "PairedPB_C2_vs_GZMK_TCF7lo", 10L)
pb_prf1 <- run_paired_pb_edgeR(is_c2, is_prf1, "PairedPB_C2_vs_PRF1_GZMB_TCF7lo", 10L)

gz_out(pb_rest, "A2_PairedPB_edgeR_C2_vs_AllOtherCD8.csv.gz")
gz_out(pb_gzmk, "A2_PairedPB_edgeR_C2_vs_GZMK_TCF7lo.csv.gz")
gz_out(pb_prf1, "A2_PairedPB_edgeR_C2_vs_PRF1_GZMB_TCF7lo.csv.gz")

# GO (BP/CC/MF) & Offline KEGG ORA on both Wilcox DE and Paired-Donor Pseudobulk DE
ora_wc <- run_ora_suite(
  up_syms = wc_rest$gene[wc_rest$p_val_adj < 0.05 & wc_rest$avg_log2FC >= 0.25],
  down_syms = wc_rest$gene[wc_rest$p_val_adj < 0.05 & wc_rest$avg_log2FC <= -0.25],
  bg_syms = wc_rest$gene[is.finite(wc_rest$p_val)],
  prefix = "Wilcox_C2_vs_Rest",
  kegg_cache = kcache
)
ora_pb <- run_ora_suite(
  up_syms = pb_rest$gene[pb_rest$FDR < 0.05 & pb_rest$logFC >= 0.5],
  down_syms = pb_rest$gene[pb_rest$FDR < 0.05 & pb_rest$logFC <= -0.5],
  bg_syms = pb_rest$gene[is.finite(pb_rest$PValue)],
  prefix = "PairedPB_C2_vs_Rest",
  kegg_cache = kcache
)

ora_all_results <- rbind(ora_wc$results, ora_pb$results)
ora_all_summary <- rbind(ora_wc$summary, ora_pb$summary)
gz_out(ora_all_results, "A2_State_ORA_GO_KEGG_all_results.csv.gz")
csv_out(ora_all_summary, "A2_State_ORA_GO_KEGG_family_summary.csv")

# Build symbol-level KEGG pathway list + 8 curated programs for fgsea
umap_all <- map_symbols_unique(rownames(rna_counts))
ent2sym_all <- setNames(umap_all$SYMBOL, umap_all$ENTREZID)
kegg_pnames <- setNames(kcache$KEGGPATHID2NAME[, 2], kcache$KEGGPATHID2NAME[, 1])
kegg_split <- split(kcache$KEGGPATHID2EXTID[, 2], kcache$KEGGPATHID2EXTID[, 1])
kegg_sym_sets <- lapply(names(kegg_split), function(pid) {
  s <- unique(na.omit(ent2sym_all[kegg_split[[pid]]]))
  s
})
names(kegg_sym_sets) <- paste0("KEGG_", names(kegg_split), ": ", kegg_pnames[names(kegg_split)])
kegg_sym_sets <- kegg_sym_sets[vapply(kegg_sym_sets, length, integer(1)) >= 10L]

prog_sym_sets <- lapply(cfg$gene_programs, function(gs) intersect(gs, rownames(rna_counts)))
names(prog_sym_sets) <- paste0("PROG_", names(prog_sym_sets))
combined_gsea_sets <- c(prog_sym_sets, kegg_sym_sets)

run_fgsea_ranked <- function(tt_df, stat_col, gene_col, label_nm) {
  sub <- tt_df[is.finite(tt_df[[stat_col]]), , drop = FALSE]
  v <- sub[[stat_col]]
  names(v) <- sub[[gene_col]]
  v <- v[order(-v, names(v))]
  set.seed(seed)
  fg <- fgsea::fgseaSimple(
    pathways = combined_gsea_sets, stats = v, nperm = 10000,
    minSize = 4, maxSize = 500, scoreType = "std", BPPARAM = BiocParallel::SerialParam()
  )
  fg <- as.data.frame(fg)
  fg$leadingEdge <- vapply(fg$leadingEdge, function(x) paste(x, collapse = "/"), character(1))
  fg$comparison <- label_nm
  fg$set_type <- ifelse(grepl("^PROG_", fg$pathway), "Curated_Program", "KEGG_Pathway")
  # Separate BH-FDR within Curated_Program and KEGG_Pathway families
  fg$padj_within_family <- NA_real_
  for (st in unique(fg$set_type)) {
    ix <- which(fg$set_type == st & is.finite(fg$pval))
    fg$padj_within_family[ix] <- p.adjust(fg$pval[ix], method = "BH")
  }
  fg[order(fg$set_type, fg$pval), ]
}

fg_state_pb <- run_fgsea_ranked(pb_rest, "logFC", "gene", "PairedPB_C2_vs_AllOtherCD8")
gz_out(fg_state_pb, "A2_State_fgsea_KEGG_and_Programs.csv.gz")
} else {
  req_done <- c(
    "A1_all279_ADT_by_state_and_cluster.csv.gz",
    "A1_all279_ADT_paired_donor_tests.csv",
    "A1_donor_by_broadstate_multimodal.csv.gz",
    "A1_C2_internal_CD69_residency_strata.csv",
    "A2_Wilcox_C2_vs_AllOtherCD8.csv.gz",
    "A2_Wilcox_C2_vs_GZMK_TCF7lo.csv.gz",
    "A2_Wilcox_C2_vs_PRF1_GZMB_TCF7lo.csv.gz",
    "A2_PairedPB_edgeR_C2_vs_AllOtherCD8.csv.gz",
    "A2_PairedPB_edgeR_C2_vs_GZMK_TCF7lo.csv.gz",
    "A2_PairedPB_edgeR_C2_vs_PRF1_GZMB_TCF7lo.csv.gz",
    "A2_State_ORA_GO_KEGG_all_results.csv.gz",
    "A2_State_ORA_GO_KEGG_family_summary.csv",
    "A2_State_fgsea_KEGG_and_Programs.csv.gz"
  )
  check(all(file.exists(req_done)), "resume_a3_verified_A1_A2_complete")
  umap_all <- map_symbols_unique(rownames(rna_counts))
  ent2sym_all <- setNames(umap_all$SYMBOL, umap_all$ENTREZID)
  kegg_pnames <- setNames(kcache$KEGGPATHID2NAME[, 2], kcache$KEGGPATHID2NAME[, 1])
  kegg_split <- split(kcache$KEGGPATHID2EXTID[, 2], kcache$KEGGPATHID2EXTID[, 1])
  kegg_sym_sets <- lapply(names(kegg_split), function(pid) unique(na.omit(ent2sym_all[kegg_split[[pid]]])))
  names(kegg_sym_sets) <- paste0("KEGG_", names(kegg_split), ": ", kegg_pnames[names(kegg_split)])
  kegg_sym_sets <- kegg_sym_sets[vapply(kegg_sym_sets, length, integer(1)) >= 10L]
  prog_sym_sets <- lapply(cfg$gene_programs, function(gs) intersect(gs, rownames(rna_counts)))
  names(prog_sym_sets) <- paste0("PROG_", names(prog_sym_sets))
  combined_gsea_sets <- c(prog_sym_sets, kegg_sym_sets)
  run_fgsea_ranked <- function(tt_df, stat_col, gene_col, label_nm) {
    sub <- tt_df[is.finite(tt_df[[stat_col]]), , drop = FALSE]
    v <- sub[[stat_col]]
    names(v) <- sub[[gene_col]]
    v <- v[order(-v, names(v))]
    set.seed(seed)
    fg <- fgsea::fgseaSimple(
      pathways = combined_gsea_sets, stats = v, nperm = 10000,
      minSize = 4, maxSize = 500, scoreType = "std", BPPARAM = BiocParallel::SerialParam()
    )
    fg <- as.data.frame(fg)
    fg$leadingEdge <- vapply(fg$leadingEdge, function(x) paste(x, collapse = "/"), character(1))
    fg$comparison <- label_nm
    fg$set_type <- ifelse(grepl("^PROG_", fg$pathway), "Curated_Program", "KEGG_Pathway")
    fg$padj_within_family <- NA_real_
    for (st in unique(fg$set_type)) {
      ix <- which(fg$set_type == st & is.finite(fg$pval))
      fg$padj_within_family[ix] <- p.adjust(fg$pval[ix], method = "BH")
    }
    fg[order(fg$set_type, fg$pval), ]
  }
}

# ==============================================================================
# PART A3: LUO FIG 3.7 & 3.10 WITHIN-C2 (TCF7hi) DISEASE CONDITION PSEUDOBULK & PROGRAMS
# ==============================================================================
cat("Running Part A3: Within-C2 (TCF7hi) donor-level disease pseudobulk DE, fgsea, and multi-modal tests...\n")
flush.console()

# Build 26-donor within-C2 multi-modal table + pseudobulk counts for the 25 donors with >=10 C2 cells
c2_pb_cols <- list()
c2_donor_rows <- list()

for (i in seq_len(nrow(clin_df))) {
  sb <- clin_df$sample_batch[i]
  ix <- which(cells_df$sample_batch == sb & is_c2)
  check(length(ix) == clin_df$LUO_CD8AB_TCF7hi[i], paste0("c2_count_", sb))
  rl <- as.list(clin_df[i, ])
  rl$c2_cells <- length(ix)
  rl$c2_total_UMI <- sum(rna_counts[, ix, drop = FALSE])
  for (pnm in colnames(prog_scores)[-1]) {
    rl[[paste0("C2_", pnm)]] <- mean(prog_scores[[pnm]][ix])
  }
  for (af in c("CD69.1", "ITGAE.1", "CXCR6.1", "CD45RA", "CD45RO", "FAS.1", "CCR7.1", "SELL.1", "IL7R.1", "CD44.1", "CD27.1", "CD28.1", "PDCD1.1", "TIGIT.1", "HLA-DR", "HLAII", "CD38.1", "CD274.1")) {
    if (af %in% rownames(adt_clr)) {
      rl[[paste0("C2_ADT_", af)]] <- mean(adt_clr[af, ix])
    }
  }
  for (rf in c("TCF7", "LEF1", "CCR7", "SELL", "IL7R", "CD69", "CD44", "FOS", "JUN", "NR4A1", "IFNG", "CCL4", "TNF", "GZMK", "ISG15", "STAT1", "HLA-DRA", "HLA-DRB1", "PDCD1", "TOX")) {
    if (rf %in% rownames(rna_data)) {
      rl[[paste0("C2_RNA_", rf)]] <- mean(rna_data[rf, ix])
    }
  }
  c2_donor_rows[[sb]] <- as.data.frame(rl, check.names = FALSE)
  if (length(ix) >= cfg$min_cells_per_donor_arm) {
    c2_pb_cols[[sb]] <- Matrix::rowSums(rna_counts[, ix, drop = FALSE])
  }
}

c2_donor_df <- as.data.frame(data.table::rbindlist(c2_donor_rows, fill = TRUE))
csv_out(c2_donor_df, "A3_within_C2_donor26_multimodal_profiles.csv")

c2_pb_mat <- do.call(cbind, c2_pb_cols)
c2_md <- clin_df[match(colnames(c2_pb_mat), clin_df$sample_batch), , drop = FALSE]
check(nrow(c2_md) == 25L, "25_evaluable_donors_in_C2_pseudobulk")
c2_md$HF_group <- factor(c2_md$HF_group, levels = c("Donor", "NICM", "ICM"))
c2_md$Age_z <- as.numeric(scale(c2_md$Age))
c2_md$EF_z <- as.numeric(scale(c2_md$EF_pct))
c2_md$SexM <- ifelse(c2_md$Sex == "M", 1, 0)

# 1. Unadjusted 3-group edgeR QLF within C2 (n = 25: Donor=5, NICM=9, ICM=11)
dge_c2 <- edgeR::DGEList(counts = c2_pb_mat)
keep_c2 <- edgeR::filterByExpr(dge_c2, group = c2_md$HF_group)
dge_c2 <- dge_c2[keep_c2, , keep.lib.sizes = FALSE]
dge_c2 <- edgeR::calcNormFactors(dge_c2)

des_unadj <- model.matrix(~ 0 + HF_group, data = c2_md)
colnames(des_unadj) <- levels(c2_md$HF_group)
dge_unadj <- edgeR::estimateDisp(dge_c2, des_unadj, robust = TRUE)
fit_unadj <- edgeR::glmQLFit(dge_unadj, des_unadj, robust = TRUE)

contr_unadj <- limma::makeContrasts(
  ICM_vs_NICM = ICM - NICM,
  ICM_vs_Donor = ICM - Donor,
  NICM_vs_Donor = NICM - Donor,
  HF_vs_Donor = 0.5 * (ICM + NICM) - Donor,
  levels = des_unadj
)

extract_qlf <- function(fit_obj, contr_vec, comp_label, model_label, n_units) {
  tt <- edgeR::glmQLFTest(fit_obj, contrast = contr_vec)$table
  tt$gene <- rownames(tt)
  tt$FDR <- p.adjust(tt$PValue, method = "BH")
  tt$comparison <- comp_label
  tt$model <- model_label
  tt$n_donors <- n_units
  tt <- tt[order(tt$PValue, -abs(tt$logFC)), ]
  rownames(tt) <- NULL
  tt
}

c2_de_list <- list()
for (cn in colnames(contr_unadj)) {
  c2_de_list[[paste0("Unadj_", cn)]] <- extract_qlf(fit_unadj, contr_unadj[, cn], cn, "Unadjusted_25donors", 25L)
}

# 2. Age + Sex adjusted edgeR QLF within C2 (n = 25)
des_adj <- model.matrix(~ 0 + HF_group + Age_z + SexM, data = c2_md)
colnames(des_adj)[1:3] <- levels(c2_md$HF_group)
dge_adj <- edgeR::estimateDisp(dge_c2, des_adj, robust = TRUE)
fit_adj <- edgeR::glmQLFit(dge_adj, des_adj, robust = TRUE)
contr_adj <- limma::makeContrasts(
  ICM_vs_NICM = ICM - NICM,
  ICM_vs_Donor = ICM - Donor,
  NICM_vs_Donor = NICM - Donor,
  HF_vs_Donor = 0.5 * (ICM + NICM) - Donor,
  levels = des_adj
)
for (cn in colnames(contr_adj)) {
  c2_de_list[[paste0("AgeSexAdj_", cn)]] <- extract_qlf(fit_adj, contr_adj[, cn], cn, "AgeSexAdjusted_25donors", 25L)
}

# 3. Continuous EF% association model adjusted for Age + Sex (n = 25)
des_ef <- model.matrix(~ EF_z + Age_z + SexM, data = c2_md)
dge_ef <- edgeR::estimateDisp(dge_c2, des_ef, robust = TRUE)
fit_ef <- edgeR::glmQLFit(dge_ef, des_ef, robust = TRUE)
tt_ef <- edgeR::glmQLFTest(fit_ef, coef = "EF_z")$table
tt_ef$gene <- rownames(tt_ef)
tt_ef$FDR <- p.adjust(tt_ef$PValue, method = "BH")
tt_ef$comparison <- "EF_per_SD"
tt_ef$model <- "EF_AgeSexAdjusted_25donors"
tt_ef$n_donors <- 25L
tt_ef <- tt_ef[order(tt_ef$PValue, -abs(tt_ef$logFC)), ]
rownames(tt_ef) <- NULL
c2_de_list[["EF_AgeSexAdj"]] <- tt_ef

# 4. Strict 21-donor composite-unique sensitivity subset (ICM=7, NICM=9, Donor=5)
idx_u21 <- which(as_bool(c2_md$composite_unique_22))
check(length(idx_u21) == 21L, "21_composite_unique_evaluable_donors")
dge_u21 <- edgeR::DGEList(counts = c2_pb_mat[, idx_u21, drop = FALSE])
md_u21 <- c2_md[idx_u21, , drop = FALSE]
keep_u21 <- edgeR::filterByExpr(dge_u21, group = md_u21$HF_group)
dge_u21 <- dge_u21[keep_u21, , keep.lib.sizes = FALSE]
dge_u21 <- edgeR::calcNormFactors(dge_u21)
des_u21 <- model.matrix(~ 0 + HF_group, data = md_u21)
colnames(des_u21) <- levels(md_u21$HF_group)
dge_u21 <- edgeR::estimateDisp(dge_u21, des_u21, robust = TRUE)
fit_u21 <- edgeR::glmQLFit(dge_u21, des_u21, robust = TRUE)
contr_u21 <- limma::makeContrasts(
  ICM_vs_NICM = ICM - NICM,
  HF_vs_Donor = 0.5 * (ICM + NICM) - Donor,
  levels = des_u21
)
for (cn in colnames(contr_u21)) {
  c2_de_list[[paste0("Unique21_", cn)]] <- extract_qlf(fit_u21, contr_u21[, cn], cn, "CompositeUnique21_Sensitivity", 21L)
}

c2_de_all <- as.data.frame(data.table::rbindlist(c2_de_list, fill = TRUE))
gz_out(c2_de_all, "A3_within_C2_disease_pseudobulk_edgeR_all.csv.gz")

# Summary table of DE gene counts across all within-C2 disease models
c2_de_summary <- do.call(rbind, lapply(names(c2_de_list), function(nm) {
  d <- c2_de_list[[nm]]
  data.frame(
    analysis_id = nm,
    model = d$model[1],
    comparison = d$comparison[1],
    n_donors = d$n_donors[1],
    tested_genes = nrow(d),
    sig_FDR_005 = sum(d$FDR < 0.05, na.rm = TRUE),
    sig_FDR_010 = sum(d$FDR < 0.10, na.rm = TRUE),
    nominal_P_001 = sum(d$PValue < 0.01, na.rm = TRUE),
    nominal_P_005 = sum(d$PValue < 0.05, na.rm = TRUE),
    top_up_genes = paste(head(d$gene[d$logFC > 0], 6), collapse = ";"),
    top_down_genes = paste(head(d$gene[d$logFC < 0], 6), collapse = ";")
  )
}))
csv_out(c2_de_summary, "A3_within_C2_disease_DE_summary.csv")

# Ranked fgsea within C2 across disease contrasts (Unadjusted & AgeSexAdjusted)
fg_c2_list <- list()
for (nm in c("Unadj_ICM_vs_NICM", "Unadj_ICM_vs_Donor", "Unadj_NICM_vs_Donor", "Unadj_HF_vs_Donor",
             "AgeSexAdj_ICM_vs_NICM", "AgeSexAdj_ICM_vs_Donor", "AgeSexAdj_HF_vs_Donor")) {
  fg_c2_list[[nm]] <- run_fgsea_ranked(c2_de_list[[nm]], "logFC", "gene", nm)
}
gz_out(as.data.frame(data.table::rbindlist(fg_c2_list, fill = TRUE)), "A3_within_C2_disease_fgsea_all.csv.gz")

# Donor-level (n=25) nonparametric & Age+Sex OLS tests on the 8 RNA programs + key surface ADTs within C2
c2_eval <- c2_donor_df[c2_donor_df$c2_cells >= cfg$min_cells_per_donor_arm, , drop = FALSE]
feature_cols <- grep("^C2_(prog_|ADT_)", colnames(c2_eval), value = TRUE)
prog_adt_tests <- do.call(rbind, lapply(feature_cols, function(fc) {
  y <- as.numeric(c2_eval[[fc]])
  g <- factor(c2_eval$HF_group, levels = c("Donor", "NICM", "ICM"))
  kw_p <- kruskal.test(y ~ g)$p.value
  mw_icm_nicm <- wilcox.test(y[g == "ICM"], y[g == "NICM"], exact = FALSE)$p.value
  mw_icm_don <- wilcox.test(y[g == "ICM"], y[g == "Donor"], exact = FALSE)$p.value
  mw_nicm_don <- wilcox.test(y[g == "NICM"], y[g == "Donor"], exact = FALSE)$p.value
  mw_hf_don <- wilcox.test(y[g != "Donor"], y[g == "Donor"], exact = FALSE)$p.value
  sp_ef <- suppressWarnings(cor.test(y, c2_eval$EF_pct, method = "spearman", exact = FALSE))
  # Age + Sex adjusted linear model for HF vs Donor and ICM vs NICM
  df_lm <- data.frame(y = y, is_HF = as.numeric(g != "Donor"), Age = c2_eval$Age, SexM = ifelse(c2_eval$Sex == "M", 1, 0))
  lm_hf_p <- summary(lm(y ~ is_HF + Age + SexM, data = df_lm))$coefficients["is_HF", "Pr(>|t|)"]
  df_in <- data.frame(y = y[g != "Donor"], is_ICM = as.numeric(g[g != "Donor"] == "ICM"), Age = c2_eval$Age[g != "Donor"], SexM = ifelse(c2_eval$Sex[g != "Donor"] == "M", 1, 0))
  lm_in_p <- summary(lm(y ~ is_ICM + Age + SexM, data = df_in))$coefficients["is_ICM", "Pr(>|t|)"]
  data.frame(
    feature = fc,
    modality = ifelse(grepl("^C2_prog_", fc), "RNA_Program", "Surface_ADT"),
    n_donors = nrow(c2_eval),
    median_Donor = median(y[g == "Donor"]),
    median_NICM = median(y[g == "NICM"]),
    median_ICM = median(y[g == "ICM"]),
    mean_Donor = mean(y[g == "Donor"]),
    mean_NICM = mean(y[g == "NICM"]),
    mean_ICM = mean(y[g == "ICM"]),
    KW_3group_p = kw_p,
    MW_ICM_vs_NICM_p = mw_icm_nicm,
    MW_ICM_vs_Donor_p = mw_icm_don,
    MW_NICM_vs_Donor_p = mw_nicm_don,
    MW_HF_vs_Donor_p = mw_hf_don,
    OLS_AgeSex_HF_vs_Donor_p = lm_hf_p,
    OLS_AgeSex_ICM_vs_NICM_p = lm_in_p,
    Spearman_EF_rho = unname(sp_ef$estimate),
    Spearman_EF_p = sp_ef$p.value
  )
}))
prog_adt_tests$KW_3group_BH <- p.adjust(prog_adt_tests$KW_3group_p, method = "BH")
prog_adt_tests$MW_ICM_vs_NICM_BH <- p.adjust(prog_adt_tests$MW_ICM_vs_NICM_p, method = "BH")
prog_adt_tests$MW_HF_vs_Donor_BH <- p.adjust(prog_adt_tests$MW_HF_vs_Donor_p, method = "BH")
prog_adt_tests$Spearman_EF_BH <- p.adjust(prog_adt_tests$Spearman_EF_p, method = "BH")
csv_out(prog_adt_tests, "A3_within_C2_donor25_program_and_ADT_tests.csv")

# ==============================================================================
# EXPORT COMPACT TRAJECTORY INPUT BUNDLE FOR MODULE B (SCANPY PAGA + DPT)
# ==============================================================================
cat("Exporting compact trajectory input bundle for Scanpy Module B...\n")
flush.console()

harm_df <- as.data.frame(harm_emb)
colnames(harm_df) <- paste0("HARM_", seq_len(ncol(harm_df)))
traj_meta <- cbind(
  cells_df[, c("barcode", "sample_batch", "new_cluster", "luo_broad_state", "LUOUMAP_1", "LUOUMAP_2")],
  prog_scores[, setdiff(colnames(prog_scores), "barcode"), drop = FALSE],
  harm_df
)
gz_out(traj_meta, "traj_meta_harmony.csv.gz")

traj_rna_genes <- intersect(c(
  "TCF7", "LEF1", "CCR7", "SELL", "IL7R", "MAL", "ACTN1", "BCL2",
  "CD69", "ITGAE", "CXCR6", "CD44", "FAS", "CD27", "CD28", "CXCR3", "XCL1",
  "FOS", "JUN", "NR4A1", "GZMK", "GZMA", "CCL5", "CCL4", "IFNG", "TNF",
  "PRF1", "GZMB", "GZMH", "GNLY", "NKG7", "CX3CR1",
  "PDCD1", "TIGIT", "LAG3", "HAVCR2", "CTLA4", "TOX",
  "MKI67", "TOP2A", "ISG15", "IFIT1", "HLA-DRA", "HLA-DRB1"
), rownames(rna_data))
traj_rna_df <- cbind(
  data.frame(barcode = cells_df$barcode, stringsAsFactors = FALSE),
  as.data.frame(t(as.matrix(rna_data[traj_rna_genes, , drop = FALSE])), check.names = FALSE)
)
gz_out(traj_rna_df, "traj_rna_log.csv.gz")

traj_adt_feats <- intersect(c(
  "CD45RA", "CD45RO", "CCR7.1", "SELL.1", "IL7R.1", "CD27.1", "CD28.1",
  "CD69.1", "ITGAE.1", "CXCR6.1", "CD44.1", "FAS.1", "CXCR3.1",
  "PDCD1.1", "TIGIT.1", "LAG3.1", "HAVCR2.1", "KLRG1.1", "CD38.1", "HLA-DR",
  "CD3D.1", "CD8A.1", "CD4.1", "TCR.alpha.beta"
), rownames(adt_clr))
traj_adt_df <- cbind(
  data.frame(barcode = cells_df$barcode, stringsAsFactors = FALSE),
  as.data.frame(t(adt_clr[traj_adt_feats, , drop = FALSE]), check.names = FALSE)
)
gz_out(traj_adt_df, "traj_adt_clr.csv.gz")

rm(obj, rna_counts, rna_data, adt_counts, adt_clr)
gc()

# Verify source RDS SHA256 unchanged after reading
sha_cd8_after <- digest::digest(file = rds_cd8, algo = "sha256")
sha_adt_after <- digest::digest(file = rds_adt, algo = "sha256")
check(identical(sha_cd8_before, sha_cd8_after), "luo_cd8ab_rds_unchanged_post")
check(identical(sha_adt_before, sha_adt_after), "bounded_adt_rds_unchanged_post")

capture.output(sessionInfo(), file = "r_compute_sessionInfo.txt")
json_out(list(
  status = "R_COMPUTE_COMPLETE",
  cells = 16657L,
  adt_features = 279L,
  c2_cells = sum(is_c2),
  c2_evaluable_donors = 25L,
  luo_cd8ab_sha_pre_post_equal = TRUE,
  bounded_adt_sha_pre_post_equal = TRUE,
  bounded_adt_sha256 = sha_adt_before
), "r_compute_done.json")

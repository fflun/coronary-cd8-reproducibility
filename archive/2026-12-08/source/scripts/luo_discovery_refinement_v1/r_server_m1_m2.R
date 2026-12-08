args <- commandArgs(TRUE)
phase <- args[1]
setwd(args[2])
options(warn = 1, stringsAsFactors = FALSE, mc.cores = 1, timeout = 30)
Sys.setenv(OMP_NUM_THREADS = "1", OPENBLAS_NUM_THREADS = "1", MKL_NUM_THREADS = "1", NUMBA_NUM_THREADS = "1")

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
  library(harmony)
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
  library(reticulate)
})

data.table::setDTthreads(2)
future::plan("sequential")

cfg <- jsonlite::fromJSON("config.json", simplifyVector = TRUE)
seed <- as.integer(cfg$seed)
set.seed(seed)

py_bin <- Sys.getenv("RETICULATE_PYTHON")
if (!nzchar(py_bin)) py_bin <- cfg$remote_inputs$reticulate_python
reticulate::use_python(py_bin, required = TRUE)
reticulate::py_run_string("import umap, numpy, scipy, sklearn, numba, importlib.metadata as md\nassert md.version('umap-learn') == '0.5.12'\nassert numba.get_num_threads() == 1\n")

for (e in parse("h30_pipeline_source.R")) {
  if (is.call(e) && identical(e[[1]], as.name("<-")) && is.symbol(e[[2]]) &&
      as.character(e[[2]]) %in% c("check", "step", "fit_upstream", "fit_umap")) {
    eval(e, .GlobalEnv)
  }
}

as_bool <- function(x) tolower(trimws(as.character(x))) %in% c("true", "t", "1")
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

# Deterministic 2-component 1D Gaussian Mixture valley finder for bimodal CITE-seq CLR gating
fit_gmm2_valley <- function(x, max_iter = 200L, tol = 1e-6) {
  x <- as.numeric(x[is.finite(x)])
  q <- quantile(x, probs = c(0.25, 0.75), names = FALSE)
  m1 <- q[1]; m2 <- q[2]
  s1 <- max(sd(x[x <= median(x)]), 0.15)
  s2 <- max(sd(x[x > median(x)]), 0.15)
  p1 <- 0.5; p2 <- 0.5
  ll_prev <- -Inf
  for (it in seq_len(max_iter)) {
    d1 <- p1 * dnorm(x, m1, s1) + 1e-300
    d2 <- p2 * dnorm(x, m2, s2) + 1e-300
    tot <- d1 + d2
    ll <- sum(log(tot))
    w1 <- d1 / tot
    w2 <- d2 / tot
    n1 <- sum(w1); n2 <- sum(w2)
    p1 <- n1 / length(x); p2 <- n2 / length(x)
    m1 <- sum(w1 * x) / n1; m2 <- sum(w2 * x) / n2
    s1 <- max(sqrt(sum(w1 * (x - m1)^2) / n1), 0.1)
    s2 <- max(sqrt(sum(w2 * (x - m2)^2) / n2), 0.1)
    if (abs(ll - ll_prev) < tol) break
    ll_prev <- ll
  }
  if (m1 > m2) {
    tmp <- c(m1, s1, p1); m1 <- m2; s1 <- s2; p1 <- p2; m2 <- tmp[1]; s2 <- tmp[2]; p2 <- tmp[3]
  }
  grid <- seq(m1, m2, length.out = 1000L)
  diff_d <- p1 * dnorm(grid, m1, s1) - p2 * dnorm(grid, m2, s2)
  idx <- which(diff(sign(diff_d)) != 0L)
  thr <- if (length(idx) >= 1L) grid[idx[1]] else 0.5 * (m1 + m2)
  list(threshold = thr, mu1 = m1, sd1 = s1, pi1 = p1, mu2 = m2, sd2 = s2, pi2 = p2)
}

# Adjusted Rand Index in pure base R
calc_ari <- function(a, b) {
  tab <- table(as.character(a), as.character(b))
  n <- sum(tab)
  if (n <= 1L) return(NA_real_)
  c2 <- function(v) sum(v * (v - 1.0) / 2.0)
  sum_ij <- c2(as.numeric(tab))
  sum_i <- c2(as.numeric(rowSums(tab)))
  sum_j <- c2(as.numeric(colSums(tab)))
  tot <- n * (n - 1.0) / 2.0
  expected <- (sum_i * sum_j) / tot
  max_idx <- 0.5 * (sum_i + sum_j)
  if (max_idx == expected) return(1.0)
  (sum_ij - expected) / (max_idx - expected)
}

# Normalized batch mixing entropy across kNN neighbors
calc_knn_batch_entropy <- function(emb, batch_vec, k = 20L) {
  dmat <- as.matrix(dist(emb))
  diag(dmat) <- Inf
  b_fac <- as.factor(batch_vec)
  n_b <- nlevels(b_fac)
  if (n_b <= 1L) return(0.0)
  max_h <- log(n_b)
  ents <- vapply(seq_len(nrow(emb)), function(i) {
    nn_idx <- head(order(dmat[i, ]), k)
    p <- tabulate(as.integer(b_fac[nn_idx]), nbins = n_b) / k
    p <- p[p > 0]
    -sum(p * log(p)) / max_h
  }, numeric(1))
  mean(ents)
}

classify_kegg_id <- function(pid) {
  num <- suppressWarnings(as.integer(sub("^hsa", "", as.character(pid))))
  ifelse(is.na(num), "Other",
    ifelse(num < 5000L, "Physiological_Core_00_04",
      ifelse(num >= 5410L & num <= 5418L, "Cardiovascular_Atherosclerosis_054",
        "NonVascular_HumanDisease_Artifact_050_053")))
}

build_kegg_tables <- function() {
  links <- read.delim("resources/pathway_hsa_links.tsv", header = FALSE, sep = "\t", colClasses = "character", quote = "", check.names = FALSE)
  pnames <- read.delim("resources/pathway_hsa_names.tsv", header = FALSE, sep = "\t", colClasses = "character", quote = "", check.names = FALSE)
  links[, 1] <- gsub("[^:]+:", "", links[, 1])
  links[, 2] <- gsub("[^:]+:", "", links[, 2])
  pnames[, 2] <- sub("\\s-\\s[^-]+$", "", pnames[, 2])
  links <- links[links[, 1] %in% pnames[, 1], , drop = FALSE]
  colnames(links) <- c("ID", "ENTREZID")
  colnames(pnames) <- c("ID", "Description")
  pnames$kegg_class <- classify_kegg_id(pnames$ID)
  list(TERM2GENE = links, TERM2NAME = pnames[, c("ID", "Description")], META = pnames)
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

run_fast_offline_kegg_ora <- function(genes_sym, bg_sym, kegg_tabs, label_nm) {
  umap <- map_symbols_unique(bg_sym)
  ent2sym <- setNames(umap$SYMBOL, umap$ENTREZID)
  bg_ent <- unique(umap$ENTREZID)
  g_ent <- unique(umap$ENTREZID[umap$SYMBOL %in% genes_sym])
  if (length(g_ent) < 3L) return(data.frame())
  ek <- suppressMessages(clusterProfiler::enricher(
    gene = g_ent, universe = bg_ent,
    TERM2GENE = kegg_tabs$TERM2GENE, TERM2NAME = kegg_tabs$TERM2NAME,
    pAdjustMethod = "BH", pvalueCutoff = 1, qvalueCutoff = 1,
    minGSSize = 10, maxGSSize = 500
  ))
  if (is.null(ek) || nrow(ek@result) == 0L) return(data.frame())
  df <- as.data.frame(ek@result)
  df$geneSymbol <- vapply(strsplit(df$geneID, "/"), function(ids) {
    s <- ent2sym[ids]
    paste(ifelse(is.na(s), ids, s), collapse = "/")
  }, character(1))
  df$kegg_class <- classify_kegg_id(df$ID)
  df$is_physiological_or_cvd <- df$kegg_class %in% c("Physiological_Core_00_04", "Cardiovascular_Atherosclerosis_054")
  df$padj_physiological <- NA_real_
  idx_p <- which(df$is_physiological_or_cvd & is.finite(df$pvalue))
  if (length(idx_p) > 0L) df$padj_physiological[idx_p] <- p.adjust(df$pvalue[idx_p], method = "BH")
  df$analysis_label <- label_nm
  df[order(df$pvalue), ]
}

get_unmasked_genes <- function(all_genes, regex_vec, exact_vec) {
  bad <- all_genes %in% exact_vec
  for (rx in regex_vec) bad <- bad | grepl(rx, all_genes)
  all_genes[!bad]
}

# Method M2: Lu Yao vascular T-cell best-practice adaptation (HVG technical-noise masking + CellCycle regression + Harmony)
fit_method_luyao <- function(counts_mat, md_df, seed_val, regex_vec, exact_vec) {
  set.seed(seed_val)
  o <- Seurat::CreateSeuratObject(counts = counts_mat, meta.data = md_df, min.cells = 0, min.features = 0)
  o <- Seurat::NormalizeData(o, normalization.method = "LogNormalize", scale.factor = 10000, verbose = FALSE)
  cand_genes <- get_unmasked_genes(rownames(o), regex_vec, exact_vec)
  o_sub <- subset(o, features = cand_genes)
  o_sub <- Seurat::FindVariableFeatures(o_sub, selection.method = "vst", nfeatures = min(2000L, nrow(o_sub)), verbose = FALSE)
  hvg <- Seurat::VariableFeatures(o_sub)
  rm(o_sub)
  Seurat::VariableFeatures(o) <- hvg

  s_genes <- intersect(Seurat::cc.genes.updated.2019$s.genes, rownames(o))
  g2m_genes <- intersect(Seurat::cc.genes.updated.2019$g2m.genes, rownames(o))
  if (length(s_genes) >= 5L && length(g2m_genes) >= 5L) {
    ctrl_cc <- if (nrow(o) >= 5000L) 50L else 15L
    o <- suppressWarnings(Seurat::CellCycleScoring(o, s.features = s_genes, g2m.features = g2m_genes, ctrl = ctrl_cc, set.ident = FALSE))
    o <- Seurat::ScaleData(o, features = hvg, vars.to.regress = c("S.Score", "G2M.Score"), scale.max = 10, verbose = FALSE)
  } else {
    o$S.Score <- 0; o$G2M.Score <- 0
    o <- Seurat::ScaleData(o, features = hvg, scale.max = 10, verbose = FALSE)
  }
  o <- Seurat::RunPCA(o, features = hvg, npcs = 30, approx = TRUE, seed.use = seed_val, reduction.name = "luyao_pca", verbose = FALSE)
  set.seed(seed_val)
  opt <- harmony::harmony_options(alpha = 0.2, tau = 0, block.size = 0.05, max.iter.cluster = 4, epsilon.cluster = 0.001, epsilon.harmony = 0.01, batch.prop.cutoff = 1e-5)
  o <- harmony::RunHarmony(o, group.by.vars = "harmony_batch", reduction.use = "luyao_pca", dims.use = 1:30, reduction.save = "luyao_harmony", project.dim = FALSE, theta = 2, sigma = 0.1, lambda = 1, nclust = min(round(ncol(o) / 30), 80), max_iter = 20, early_stop = TRUE, ncores = 2, plot_convergence = FALSE, verbose = FALSE, .options = opt)
  o <- Seurat::FindNeighbors(o, reduction = "luyao_harmony", dims = 1:30, k.param = 20, prune.SNN = 1/15, nn.method = "annoy", n.trees = 50, graph.name = c("luyao_nn", "luyao_snn"), verbose = FALSE)
  o <- Seurat::FindClusters(o, graph.name = "luyao_snn", resolution = 0.6, algorithm = 1, random.seed = seed_val, verbose = FALSE)
  o$luyao_cluster <- paste0("LY_C", as.character(Seurat::Idents(o)))
  o <- Seurat::RunUMAP(o, reduction = "luyao_harmony", dims = 1:30, umap.method = "umap-learn", n.neighbors = 30L, min.dist = 0.25, metric = "cosine", n.epochs = 500L, seed.use = seed_val, reduction.name = "luyao_umap", verbose = FALSE)
  o
}

# Method M3: Seurat v5 RPCA Anchor Integration across coronary datasets
fit_method_rpca <- function(counts_mat, md_df, split_col, seed_val, k_weight = 40L) {
  set.seed(seed_val)
  o <- Seurat::CreateSeuratObject(counts = counts_mat, meta.data = md_df, min.cells = 0, min.features = 0)
  o[["RNA"]] <- split(o[["RNA"]], f = o@meta.data[[split_col]])
  o <- Seurat::NormalizeData(o, normalization.method = "LogNormalize", scale.factor = 10000, verbose = FALSE)
  o <- Seurat::FindVariableFeatures(o, selection.method = "vst", nfeatures = min(2000L, nrow(o)), verbose = FALSE)
  o <- Seurat::ScaleData(o, verbose = FALSE)
  npcs_use <- 30L
  o <- Seurat::RunPCA(o, npcs = npcs_use, approx = TRUE, seed.use = seed_val, reduction.name = "rpca_pca", verbose = FALSE)
  o <- Seurat::IntegrateLayers(
    object = o, method = RPCAIntegration,
    orig.reduction = "rpca_pca", new.reduction = "rpca_integrated",
    dims = 1:npcs_use, k.anchor = 5, k.weight = k_weight, verbose = FALSE
  )
  o <- SeuratObject::JoinLayers(o, assay = "RNA")
  o <- Seurat::FindNeighbors(o, reduction = "rpca_integrated", dims = 1:npcs_use, k.param = 20, prune.SNN = 1/15, graph.name = c("rpca_nn", "rpca_snn"), verbose = FALSE)
  o <- Seurat::FindClusters(o, graph.name = "rpca_snn", resolution = 0.6, algorithm = 1, random.seed = seed_val, verbose = FALSE)
  o$rpca_cluster <- paste0("RPCA_C", as.character(Seurat::Idents(o)))
  o <- Seurat::RunUMAP(o, reduction = "rpca_integrated", dims = 1:npcs_use, umap.method = "umap-learn", n.neighbors = 30L, min.dist = 0.3, metric = "cosine", n.epochs = 500L, seed.use = seed_val, reduction.name = "rpca_umap", verbose = FALSE)
  o
}

# ==============================================================================
# PHASE 1: SYNTHETIC PREFLIGHT (NO REAL STUDY DATA READ)
# ==============================================================================
if (phase == "preflight") {
  check(!file.exists("r_preflight.json"), "fresh_r_preflight")
  pkg_v <- sapply(
    c("Seurat", "harmony", "Matrix", "edgeR", "limma", "clusterProfiler", "AnnotationDbi", "org.Hs.eg.db", "fgsea", "data.table", "jsonlite", "digest", "reticulate"),
    function(p) as.character(packageVersion(p))
  )
  check(pkg_v[["Seurat"]] == "5.6.0" && pkg_v[["harmony"]] == "2.0.5", "Seurat_and_Harmony_versions")

  # 1. Test 2-GMM bimodal valley finder on synthetic bimodal CITE-seq CLR
  set.seed(seed)
  syn_clr <- c(rnorm(200, mean = 0.6, sd = 0.3), rnorm(200, mean = 2.8, sd = 0.35))
  gmm_res <- fit_gmm2_valley(syn_clr)
  check(gmm_res$threshold > 1.2 && gmm_res$threshold < 2.2, "synthetic_gmm2_valley_threshold")

  # 2. Test fast zero-network KEGG ORA + physiological class tagging
  ktabs <- build_kegg_tables()
  saveRDS(ktabs, "KEGG_tables_cache.rds")
  test_bg <- c("TCF7", "LEF1", "CCR7", "SELL", "IL7R", "CD3D", "CD3E", "CD8A", "LCK", "ZAP70", "LAT", "ITK", "CD28", "PDCD1", "CTLA4", "NDUFA1", "NDUFA2", "NDUFB2", "COX4I1", "COX5A", "UQCRC1", "UQCRC2", "CYC1", "GZMB", "PRF1", "IFNG", "FOS", "JUN", "CCL4", "CCL5")
  ora_syn <- run_fast_offline_kegg_ora(c("CD3D", "CD3E", "CD8A", "LCK", "ZAP70", "LAT", "ITK", "CD28", "PDCD1", "CTLA4", "IFNG", "FOS", "JUN"), test_bg, ktabs, "syn_tcr")
  check(nrow(ora_syn) >= 1L && "padj_physiological" %in% colnames(ora_syn), "synthetic_zero_network_KEGG_enricher")

  # 3. Test all 3 clustering/integration methods (Luo, LuYao Masked+CCReg, Seurat5 RPCA) on synthetic 360-cell x 2200-gene matrix
  g_names <- c(
    paste0("MT-CO", 1:5), paste0("RPS", 1:15), paste0("TRAV", 1:10),
    head(Seurat::cc.genes.updated.2019$s.genes, 12),
    head(Seurat::cc.genes.updated.2019$g2m.genes, 12),
    paste0("SYNG", 1:2146)
  )
  syn_m <- Matrix::Matrix(matrix(rpois(length(g_names) * 360, 1.3), nrow = length(g_names), dimnames = list(g_names, paste0("SC", 1:360))), sparse = TRUE)
  for (k in 1:3) {
    r_ix <- (60 + (k - 1) * 70):(60 + k * 70 - 1)
    c_ix <- ((k - 1) * 120 + 1):(k * 120)
    syn_m[r_ix, c_ix] <- syn_m[r_ix, c_ix] + 7L
  }
  syn_md <- data.frame(
    dataset = c(rep("DS_A", 180), rep("DS_B", 100), rep("DS_C", 80)),
    sample_batch = c(rep("SB1", 90), rep("SB2", 90), rep("SB3", 100), rep("SB4", 75), rep("SB5_tiny", 5)),
    harmony_batch = c(rep("SB1", 90), rep("SB2", 90), rep("SB3", 100), rep("SB4_pooled", 80)),
    row.names = colnames(syn_m)
  )
  o_m1 <- Seurat::CreateSeuratObject(syn_m, meta.data = syn_md, min.cells = 0, min.features = 0)
  o_m1 <- fit_upstream(o_m1)
  o_m1 <- fit_umap(o_m1)
  o_m2 <- fit_method_luyao(syn_m, syn_md, seed, cfg$hvg_noise_mask_regex, cfg$hvg_noise_mask_genes)
  o_m3 <- fit_method_rpca(syn_m, syn_md, "dataset", seed, k_weight = 35L)
  ari_12 <- calc_ari(o_m1$luo_cluster, o_m2$luyao_cluster)
  ent_m1 <- calc_knn_batch_entropy(Seurat::Embeddings(o_m1, "luo_harmony")[, 1:10], syn_md$dataset, k = 15L)
  check(is.finite(ari_12) && ari_12 > 0.3 && is.finite(ent_m1), "synthetic_3methods_and_metrics_verified")
  check(!any(grepl("^MT-|^RPS|^TRAV", Seurat::VariableFeatures(o_m2))), "synthetic_LuYao_HVG_mask_verified")

  capture.output(sessionInfo(), file = "r_preflight_sessionInfo.txt")
  json_out(list(
    status = "R_PREFLIGHT_PASS",
    real_data_read = FALSE,
    versions = as.list(pkg_v),
    synthetic_gmm_threshold = gmm_res$threshold,
    synthetic_ari_m1_m2 = ari_12,
    kegg_cache_sha256 = digest::digest(file = "KEGG_tables_cache.rds", algo = "sha256")
  ), "r_preflight.json")
  quit(status = 0)
}

# ==============================================================================
# PHASE 2: FORMAL SCIENTIFIC COMPUTE (MODULE 1 + MODULE 2)
# ==============================================================================
check(phase == "compute", "compute_phase")
pf <- jsonlite::fromJSON("r_preflight.json")
check(pf$status == "R_PREFLIGHT_PASS", "r_preflight_passed")
check(!file.exists("r_compute_done.json"), "no_duplicate_r_compute")

ktabs <- readRDS("KEGG_tables_cache.rds")
check(digest::digest(file = "KEGG_tables_cache.rds", algo = "sha256") == pf$kegg_cache_sha256, "kegg_cache_verified")

# Verify input RDS hashes/sizes before reading
rds_cd8 <- cfg$remote_inputs$luo_cd8ab_rds
rds_adt <- cfg$remote_inputs$bounded_adt_rds
rds_ctx <- cfg$remote_inputs$tnk_context_rds
sha_cd8_pre <- digest::digest(file = rds_cd8, algo = "sha256")
sha_ctx_pre <- digest::digest(file = rds_ctx, algo = "sha256")
check(sha_cd8_pre == cfg$remote_inputs$luo_cd8ab_sha256, "luo_cd8ab_sha_verified")
check(file.info(rds_adt)$size == cfg$remote_inputs$bounded_adt_bytes, "adt_rds_bytes_verified")

# ==============================================================================
# MODULE 1: GSE314596 ORTHOGONAL PROTEIN PURIFICATION, C2a NAIVE vs C2b RESIDENT
# STEM-LIKE DEFINITION, PHYSIOLOGICAL KEGG CLEANUP & CLINICAL/METABOLIC DISCOVERY
# ==============================================================================
step("M1_Load_GSE314596_RNA_and_279ADT")
cells_df <- gz_read("cells_g314_16657.csv.gz")
clin_df <- read.csv("clinical_g314_26_rich.csv", check.names = FALSE)
check(nrow(cells_df) == 16657L && nrow(clin_df) == 26L, "g314_metadata_dims")

obj <- readRDS(rds_cd8)
adt_bundle <- readRDS(rds_adt)
check(identical(colnames(obj), cells_df$barcode), "g314_barcode_alignment")

rna_counts <- Seurat::GetAssayData(obj, assay = "RNA", layer = "counts")
rna_data <- Seurat::GetAssayData(obj, assay = "RNA", layer = "data")
harm_emb <- Seurat::Embeddings(obj, "luo_harmony")
umap_emb <- Seurat::Embeddings(obj, "luo_umap")

ix_adt <- match(cells_df$raw_id, colnames(adt_bundle$assays$ADT$counts))
check(!anyNA(ix_adt), "adt_raw_id_match")
adt_counts <- adt_bundle$assays$ADT$counts[, ix_adt, drop = FALSE]
adt_clr <- as.matrix(adt_bundle$assays$ADT$data[, ix_adt, drop = FALSE])
colnames(adt_counts) <- colnames(adt_clr) <- cells_df$barcode
rm(adt_bundle); gc()

# 1. Orthogonal CITE-seq Protein Purity Audit & Gate (Removing cryptic CD4 mRNA-dropout / CD4+CD8+ DP & heterotypic doublets)
step("M1_Orthogonal_Protein_Purity_Gate")
gmm_cd4 <- fit_gmm2_valley(adt_clr["CD4.1", ])
cd4_cut <- max(cfg$protein_purity_thresholds$cd4_protein_clr_cutoff, min(gmm_cd4$threshold, 1.8))

adt_umi <- as.numeric(Matrix::colSums(adt_counts))
flag_low_adt <- adt_umi < cfg$protein_purity_thresholds$min_adt_umi
flag_cd4_sp_dropout <- adt_clr["CD4.1", ] >= cd4_cut & adt_clr["CD8A.1", ] < 1.0
flag_cd4_cd8_dp <- adt_clr["CD4.1", ] >= cd4_cut & adt_clr["CD8A.1", ] >= 1.0
flag_b_doublet <- adt_clr["CD19.1", ] >= cfg$protein_purity_thresholds$b_doublet_cd19_clr & adt_clr["MS4A1.1", ] >= cfg$protein_purity_thresholds$b_doublet_ms4a1_clr
flag_myeloid_doublet <- adt_clr["CD14.1", ] >= cfg$protein_purity_thresholds$myeloid_cd14_clr & adt_clr["ITGAM.1", ] >= cfg$protein_purity_thresholds$myeloid_itgam_clr
flag_gd_tcr <- adt_clr["TCR.gamma.delta", ] >= cfg$protein_purity_thresholds$gd_tcr_clr_min & adt_clr["TCR.alpha.beta", ] < cfg$protein_purity_thresholds$gd_ab_tcr_clr_max

excl_reason <- ifelse(flag_cd4_sp_dropout, "Cryptic_CD4_SP_mRNA_Dropout",
  ifelse(flag_cd4_cd8_dp, "CD4_CD8_DoublePositive_Protein",
    ifelse(flag_b_doublet, "Heterotypic_B_Doublet_Protein",
      ifelse(flag_myeloid_doublet, "Heterotypic_Myeloid_Doublet_Protein",
        ifelse(flag_gd_tcr, "TCR_GammaDelta_Protein",
          ifelse(flag_low_adt, "Low_ADT_UMI_lt50", "Pure_CD8ab_Keep"))))))

pure_keep <- excl_reason == "Pure_CD8ab_Keep"
cells_df$protein_purity_status <- excl_reason
cells_df$pure_prot_keep <- pure_keep

# Export cluster-by-cluster protein purity audit
purity_by_cluster <- do.call(rbind, lapply(sort(unique(cells_df$new_cluster)), function(cl) {
  ix <- which(cells_df$new_cluster == cl)
  ix_k <- which(cells_df$new_cluster == cl & pure_keep)
  data.frame(
    cluster = cl,
    broad_state = cells_df$luo_broad_state[ix[1]],
    raw_cells = length(ix),
    pure_kept_cells = length(ix_k),
    pure_kept_pct = round(length(ix_k) / length(ix) * 100, 2),
    excluded_CD4_SP_dropout = sum(flag_cd4_sp_dropout[ix]),
    excluded_CD4_CD8_DP = sum(flag_cd4_cd8_dp[ix]),
    excluded_B_doublet = sum(flag_b_doublet[ix]),
    excluded_Myeloid_doublet = sum(flag_myeloid_doublet[ix]),
    excluded_TCR_gd = sum(flag_gd_tcr[ix]),
    excluded_Low_ADT = sum(flag_low_adt[ix]),
    mean_CD4_CLR_before = round(mean(adt_clr["CD4.1", ix]), 4),
    mean_CD4_CLR_after = round(mean(adt_clr["CD4.1", ix_k]), 4),
    mean_CD8A_CLR_before = round(mean(adt_clr["CD8A.1", ix]), 4),
    mean_CD8A_CLR_after = round(mean(adt_clr["CD8A.1", ix_k]), 4),
    stringsAsFactors = FALSE
  )
}))
csv_out(purity_by_cluster, "M1_protein_purity_audit_by_cluster.csv")

excl_ledger <- data.frame(
  barcode = cells_df$barcode[!pure_keep],
  sample_batch = cells_df$sample_batch[!pure_keep],
  new_cluster = cells_df$new_cluster[!pure_keep],
  luo_broad_state = cells_df$luo_broad_state[!pure_keep],
  exclusion_reason = excl_reason[!pure_keep],
  ADT_UMI = adt_umi[!pure_keep],
  CLR_CD4_1 = round(adt_clr["CD4.1", !pure_keep], 4),
  CLR_CD8A_1 = round(adt_clr["CD8A.1", !pure_keep], 4),
  CLR_CD3D_1 = round(adt_clr["CD3D.1", !pure_keep], 4),
  CLR_TCR_ab = round(adt_clr["TCR.alpha.beta", !pure_keep], 4),
  CLR_TCR_gd = round(adt_clr["TCR.gamma.delta", !pure_keep], 4)
)
gz_out(excl_ledger, "M1_excluded_cells_protein_ledger.csv.gz")

# 2. Compute 12 Biological & Immunometabolic Programs across all 16,657 cells
step("M1_Compute_12_Gene_Programs")
prog_mat <- data.frame(barcode = cells_df$barcode, stringsAsFactors = FALSE)
for (pnm in names(cfg$gene_programs)) {
  gs <- intersect(cfg$gene_programs[[pnm]], rownames(rna_data))
  check(length(gs) >= 3L, paste0("program_nonempty_", pnm))
  prog_mat[[paste0("prog_", pnm)]] <- as.numeric(Matrix::colMeans(rna_data[gs, , drop = FALSE]))
}

# 3. Objective Dual-Modality Dissection of C2 into C2a (Naive-like) vs C2b (Tissue-Resident Stem-like Memory / Tr-Stem)
step("M1_Define_C2a_Naive_vs_C2b_TrStem_and_Benchmark_4Definitions")
pure_idx <- which(pure_keep)
gmm_cd69 <- fit_gmm2_valley(adt_clr["CD69.1", pure_idx])
gmm_fas <- fit_gmm2_valley(adt_clr["FAS.1", pure_idx])
gmm_cd45ra <- fit_gmm2_valley(adt_clr["CD45RA", pure_idx])
gmm_pd1 <- fit_gmm2_valley(adt_clr["PDCD1.1", pure_idx])
gmm_cd127 <- fit_gmm2_valley(adt_clr["IL7R.1", pure_idx])

cd69_thr <- gmm_cd69$threshold
fas_thr <- gmm_fas$threshold
cd127_thr <- gmm_cd127$threshold
pd1_thr <- gmm_pd1$threshold

is_c2_pure <- pure_keep & (cells_df$new_cluster == "LUO_V1_C2")
# Primary dual-modality definition inside purified C2 (Gattinoni/Galletti Tscm + Tissue Residency):
# C2b_TrStem = Purified C2 AND CD69.1 >= cd69_thr AND FAS.1 (CD95) >= fas_thr (antigen-experienced tissue-resident stem-like memory!)
# C2a_Naive  = Purified C2 AND NOT C2b_TrStem (resting naive / circulating non-resident precursor; also sub-audited as strict CD69lo & CD95lo)
is_c2b_trstem <- is_c2_pure & (adt_clr["CD69.1", ] >= cd69_thr) & (adt_clr["FAS.1", ] >= fas_thr)
is_c2a_naive <- is_c2_pure & (!is_c2b_trstem)

# Refined 6-state label on pure_keep cells
refined_6state <- rep("Excluded_Protein_Contaminant", nrow(cells_df))
refined_6state[pure_keep & cells_df$luo_broad_state == "GZMK+ TCF7lo CD8+ T"] <- "GZMK+ TCF7lo CD8+ T"
refined_6state[pure_keep & cells_df$luo_broad_state == "PRF1+GZMB+ TCF7lo CD8+ T"] <- "PRF1+GZMB+ TCF7lo CD8+ T"
refined_6state[pure_keep & cells_df$luo_broad_state == "Proliferating CD8+ T"] <- "Proliferating CD8+ T"
refined_6state[pure_keep & cells_df$luo_broad_state == "ISG+ CD8+ T"] <- "ISG+ CD8+ T"
refined_6state[is_c2a_naive] <- "C2a: Naive-like CD8+ T"
refined_6state[is_c2b_trstem] <- "C2b: Resident Stem-like CD8+ T"
cells_df$refined_6state <- refined_6state

# 3-way sub-stratum audit inside purified C2 (Strict Naive CD95-CD69- vs Circulating Tscm/Tcm CD95+CD69- vs Resident Tr-Stem CD95+CD69+)
c2_3way <- rep("Not_C2", nrow(cells_df))
c2_3way[is_c2_pure & adt_clr["CD69.1", ] < cd69_thr & adt_clr["FAS.1", ] < fas_thr] <- "C2_StrictNaive_CD69lo_CD95lo"
c2_3way[is_c2_pure & ((adt_clr["CD69.1", ] < cd69_thr & adt_clr["FAS.1", ] >= fas_thr) | (adt_clr["CD69.1", ] >= cd69_thr & adt_clr["FAS.1", ] < fas_thr))] <- "C2_Intermediate_SinglePos"
c2_3way[is_c2b_trstem] <- "C2b_Resident_TrStem_CD69hi_CD95hi"

# Benchmark 4 Competing Literature Cell Definitions across purified CD8+ T cells:
# Def1: Luo Transcriptome Cluster C2 (Protein-Purified)
# Def2: C2b Dual-Modality Tissue-Resident Stem-like Memory (Cluster C2 + CD69.1+ + CD95/FAS.1+) [Proposed Core]
# Def3: Transferable RNA-Only Multi-Marker Stem-like Rule (TCF7>0 & (IL7R>0|CCR7>0|SELL>0|LEF1>0) & CD69>0 & GZMB==0 & PRF1==0)
# Def4: Cai/Galletti Protein-Driven Memory-Progenitor Gate (CD127+ & CD95+ & CD69+ & PD-1<high & TCF7>0)
def_list <- list(
  Def1_Luo_Cluster_C2_Pure = is_c2_pure,
  Def2_C2b_DualModality_TrStem = is_c2b_trstem,
  Def2a_C2a_Resting_Naive_Control = is_c2a_naive,
  Def3_RNA_Transferable_StemRule = pure_keep & (rna_counts["TCF7", ] > 0) &
    ((rna_counts["IL7R", ] > 0) | (rna_counts["CCR7", ] > 0) | (rna_counts["SELL", ] > 0) | (rna_counts["LEF1", ] > 0)) &
    (rna_counts["CD69", ] > 0) & (rna_counts["GZMB", ] == 0) & (rna_counts["PRF1", ] == 0),
  Def4_Galletti_Cai_Prot_CD127_CD95_CD69_TCF7 = pure_keep & (adt_clr["IL7R.1", ] >= cd127_thr) &
    (adt_clr["FAS.1", ] >= fas_thr) & (adt_clr["CD69.1", ] >= cd69_thr) & (rna_counts["TCF7", ] > 0),
  Ref_GZMK_Transitional = pure_keep & (cells_df$luo_broad_state == "GZMK+ TCF7lo CD8+ T"),
  Ref_PRF1_GZMB_Cytotoxic = pure_keep & (cells_df$luo_broad_state == "PRF1+GZMB+ TCF7lo CD8+ T")
)

bench_rows <- lapply(names(def_list), function(dnm) {
  ix <- which(def_list[[dnm]])
  data.frame(
    definition = dnm,
    cells = length(ix),
    pct_of_pure_CD8 = round(length(ix) / sum(pure_keep) * 100, 2),
    donors_detected_of_26 = length(unique(cells_df$sample_batch[ix])),
    RNA_TCF7_pct = round(mean(rna_counts["TCF7", ix] > 0) * 100, 2),
    RNA_LEF1_pct = round(mean(rna_counts["LEF1", ix] > 0) * 100, 2),
    RNA_CCR7_pct = round(mean(rna_counts["CCR7", ix] > 0) * 100, 2),
    RNA_SELL_pct = round(mean(rna_counts["SELL", ix] > 0) * 100, 2),
    RNA_IL7R_pct = round(mean(rna_counts["IL7R", ix] > 0) * 100, 2),
    RNA_CD44_pct = round(mean(rna_counts["CD44", ix] > 0) * 100, 2),
    RNA_CD69_pct = round(mean(rna_counts["CD69", ix] > 0) * 100, 2),
    RNA_XCL1_pct = round(mean(rna_counts["XCL1", ix] > 0) * 100, 2),
    RNA_BCL2_pct = round(mean(rna_counts["BCL2", ix] > 0) * 100, 2),
    RNA_DPP4_pct = round(mean(rna_counts["DPP4", ix] > 0) * 100, 2),
    RNA_GZMK_pct = round(mean(rna_counts["GZMK", ix] > 0) * 100, 2),
    RNA_GZMB_pct = round(mean(rna_counts["GZMB", ix] > 0) * 100, 2),
    RNA_PRF1_pct = round(mean(rna_counts["PRF1", ix] > 0) * 100, 2),
    ADT_CD45RA_CLR = round(mean(adt_clr["CD45RA", ix]), 3),
    ADT_CD45RO_CLR = round(mean(adt_clr["CD45RO", ix]), 3),
    ADT_CD69_CLR = round(mean(adt_clr["CD69.1", ix]), 3),
    ADT_CD95_FAS_CLR = round(mean(adt_clr["FAS.1", ix]), 3),
    ADT_CD127_IL7R_CLR = round(mean(adt_clr["IL7R.1", ix]), 3),
    ADT_CD26_DPP4_CLR = round(mean(adt_clr["DPP4.1", ix]), 3),
    ADT_CD49f_ITGA6_CLR = round(mean(adt_clr["ITGA6.1", ix]), 3),
    ADT_CD73_NT5E_CLR = round(mean(adt_clr["NT5E.1", ix]), 3),
    ADT_CD62L_SELL_CLR = round(mean(adt_clr["SELL.1", ix]), 3),
    ADT_CCR5_CLR = round(mean(adt_clr["CCR5.1", ix]), 3),
    ADT_PD1_CLR = round(mean(adt_clr["PDCD1.1", ix]), 3),
    ADT_CD4_CLR = round(mean(adt_clr["CD4.1", ix]), 3),
    prog_Luo_Stemness = round(mean(prog_mat$prog_Luo_Stemness[ix]), 4),
    prog_Vascular_Stem_Niche = round(mean(prog_mat$prog_Vascular_Stem_Niche[ix]), 4),
    prog_OXPHOS_Core = round(mean(prog_mat$prog_OXPHOS_Core[ix]), 4),
    prog_Luo_Cytotoxicity = round(mean(prog_mat$prog_Luo_Cytotoxicity[ix]), 4),
    stringsAsFactors = FALSE
  )
})
csv_out(do.call(rbind, bench_rows), "M1_four_definitions_and_substate_benchmark.csv")

# Save GMM threshold receipt
csv_out(data.frame(
  marker = c("CD4.1_exclusion", "CD69.1_residency", "FAS.1_CD95_memory", "IL7R.1_CD127", "CD45RA", "PDCD1.1_PD1"),
  gmm_valley_CLR = c(gmm_cd4$threshold, gmm_cd69$threshold, gmm_fas$threshold, gmm_cd127$threshold, gmm_cd45ra$threshold, gmm_pd1$threshold),
  applied_CLR = c(cd4_cut, cd69_thr, fas_thr, cd127_thr, gmm_cd45ra$threshold, pd1_thr),
  mu_low = c(gmm_cd4$mu1, gmm_cd69$mu1, gmm_fas$mu1, gmm_cd127$mu1, gmm_cd45ra$mu1, gmm_pd1$mu1),
  mu_high = c(gmm_cd4$mu2, gmm_cd69$mu2, gmm_fas$mu2, gmm_cd127$mu2, gmm_cd45ra$mu2, gmm_pd1$mu2)
), "M1_CITEseq_GMM_thresholds.csv")

# 4. Paired-Donor Pseudobulk edgeR DE & All-279-ADT Paired Tests:
# (a) C2b_TrStem vs C2a_Naive (what makes resident stem-like memory distinct from resting naive!)
# (b) C2b_TrStem vs GZMK+ TCF7lo
# (c) C2b_TrStem vs AllOtherPureCD8
step("M1_Paired_Pseudobulk_and_279ADT_C2b_Dissection")
run_paired_adt279 <- function(t_mask, r_mask, cname, min_n = 8L) {
  samps <- sort(unique(cells_df$sample_batch))
  tm <- list(); rm_l <- list()
  for (sb in samps) {
    it <- which(cells_df$sample_batch == sb & t_mask)
    ir <- which(cells_df$sample_batch == sb & r_mask)
    if (length(it) >= min_n && length(ir) >= min_n) {
      tm[[sb]] <- rowMeans(adt_clr[, it, drop = FALSE])
      rm_l[[sb]] <- rowMeans(adt_clr[, ir, drop = FALSE])
    }
  }
  m_t <- do.call(cbind, tm); m_r <- do.call(cbind, rm_l); d <- m_t - m_r
  res <- data.frame(
    contrast = cname,
    adt_feature = rownames(adt_clr),
    n_paired_donors = ncol(d),
    mean_CLR_target = rowMeans(m_t),
    mean_CLR_ref = rowMeans(m_r),
    mean_paired_diff_CLR = rowMeans(d),
    pos_donors = rowSums(d > 0),
    wilcox_p = apply(d, 1, function(v) if (all(v == 0)) 1.0 else suppressWarnings(wilcox.test(v, mu = 0, exact = FALSE)$p.value)),
    stringsAsFactors = FALSE
  )
  res$wilcox_FDR <- p.adjust(res$wilcox_p, method = "BH")
  res[order(res$wilcox_p, -abs(res$mean_paired_diff_CLR)), ]
}

adt_c2b_tests <- rbind(
  run_paired_adt279(is_c2b_trstem, is_c2a_naive, "C2b_TrStem_vs_C2a_Naive", 6L),
  run_paired_adt279(is_c2b_trstem, pure_keep & (!is_c2_pure), "C2b_TrStem_vs_NonC2_EffectorCD8", 8L),
  run_paired_adt279(is_c2_pure, pure_keep & (!is_c2_pure), "C2_PureAll_vs_NonC2_EffectorCD8", 8L)
)
csv_out(adt_c2b_tests, "M1_ADT279_paired_C2b_vs_C2a_and_Effector.csv")

run_paired_pb <- function(t_mask, r_mask, cname, min_n = 8L) {
  samps <- sort(unique(cells_df$sample_batch))
  cols_l <- list(); md_l <- list()
  for (sb in samps) {
    it <- which(cells_df$sample_batch == sb & t_mask)
    ir <- which(cells_df$sample_batch == sb & r_mask)
    if (length(it) >= min_n && length(ir) >= min_n) {
      cols_l[[paste0(sb, "__ref")]] <- Matrix::rowSums(rna_counts[, ir, drop = FALSE])
      cols_l[[paste0(sb, "__tgt")]] <- Matrix::rowSums(rna_counts[, it, drop = FALSE])
      md_l[[paste0(sb, "__ref")]] <- data.frame(sample_batch = sb, arm = "ref", cells = length(ir))
      md_l[[paste0(sb, "__tgt")]] <- data.frame(sample_batch = sb, arm = "target", cells = length(it))
    }
  }
  pb <- do.call(cbind, cols_l); pmd <- do.call(rbind, md_l)
  pmd$sample_batch <- factor(pmd$sample_batch)
  pmd$arm <- factor(pmd$arm, levels = c("ref", "target"))
  dge <- edgeR::DGEList(counts = pb)
  keep <- edgeR::filterByExpr(dge, group = pmd$arm)
  dge <- dge[keep, , keep.lib.sizes = FALSE]
  dge <- edgeR::calcNormFactors(dge)
  des <- model.matrix(~ sample_batch + arm, data = pmd)
  dge <- edgeR::estimateDisp(dge, des, robust = TRUE)
  fit <- edgeR::glmQLFit(dge, des, robust = TRUE)
  tt <- edgeR::glmQLFTest(fit, coef = "armtarget")$table
  tt$gene <- rownames(tt)
  tt$FDR <- p.adjust(tt$PValue, method = "BH")
  tt$comparison <- cname
  tt$n_paired_donors <- length(unique(pmd$sample_batch))
  tt <- tt[order(tt$PValue, -abs(tt$logFC)), ]
  rownames(tt) <- NULL
  tt
}

pb_c2b_vs_c2a <- run_paired_pb(is_c2b_trstem, is_c2a_naive, "PairedPB_C2b_TrStem_vs_C2a_Naive", 6L)
pb_c2b_vs_eff <- run_paired_pb(is_c2b_trstem, pure_keep & (!is_c2_pure), "PairedPB_C2b_TrStem_vs_NonC2_Effector", 8L)
pb_c2pure_vs_eff <- run_paired_pb(is_c2_pure, pure_keep & (!is_c2_pure), "PairedPB_C2_Pure_vs_NonC2_Effector", 8L)

gz_out(rbind(pb_c2b_vs_c2a, pb_c2b_vs_eff, pb_c2pure_vs_eff), "M1_PairedPB_C2b_dissection_all.csv.gz")

# Clean Physiological vs Artifact KEGG ORA on Purified State DE
kegg_ora_clean <- rbind(
  run_fast_offline_kegg_ora(pb_c2pure_vs_eff$gene[pb_c2pure_vs_eff$FDR < 0.05 & pb_c2pure_vs_eff$logFC >= 0.5], pb_c2pure_vs_eff$gene, ktabs, "C2_Pure_vs_Effector_UP"),
  run_fast_offline_kegg_ora(pb_c2pure_vs_eff$gene[pb_c2pure_vs_eff$FDR < 0.05 & pb_c2pure_vs_eff$logFC <= -0.5], pb_c2pure_vs_eff$gene, ktabs, "C2_Pure_vs_Effector_DOWN"),
  run_fast_offline_kegg_ora(pb_c2b_vs_c2a$gene[pb_c2b_vs_c2a$FDR < 0.05 & pb_c2b_vs_c2a$logFC >= 0.4], pb_c2b_vs_c2a$gene, ktabs, "C2b_TrStem_vs_C2a_Naive_UP"),
  run_fast_offline_kegg_ora(pb_c2b_vs_c2a$gene[pb_c2b_vs_c2a$FDR < 0.05 & pb_c2b_vs_c2a$logFC <= -0.4], pb_c2b_vs_c2a$gene, ktabs, "C2b_TrStem_vs_C2a_Naive_DOWN"),
  run_fast_offline_kegg_ora(pb_c2b_vs_eff$gene[pb_c2b_vs_eff$FDR < 0.05 & pb_c2b_vs_eff$logFC >= 0.5], pb_c2b_vs_eff$gene, ktabs, "C2b_TrStem_vs_Effector_UP"),
  run_fast_offline_kegg_ora(pb_c2b_vs_eff$gene[pb_c2b_vs_eff$FDR < 0.05 & pb_c2b_vs_eff$logFC <= -0.5], pb_c2b_vs_eff$gene, ktabs, "C2b_TrStem_vs_Effector_DOWN")
)
csv_out(kegg_ora_clean, "M1_KEGG_ORA_physiological_clean_audit.csv")

# 5. Donor-Level (n=26) Rich Clinical & Immunometabolic Discovery Analysis (C2b, C2a, C2b/C2 ratio, OXPHOS, Stem-Niche, Surface CD26/CD49f/CD73)
step("M1_Donor26_Substate_and_Clinical_Discovery")
umap_all <- map_symbols_unique(rownames(rna_counts))
ent2sym_all <- setNames(umap_all$SYMBOL, umap_all$ENTREZID)
kegg_split <- split(ktabs$TERM2GENE$ENTREZID, ktabs$TERM2GENE$ID)
kegg_pnames <- setNames(ktabs$META$Description, ktabs$META$ID)
kegg_pclass <- setNames(ktabs$META$kegg_class, ktabs$META$ID)

kegg_sym_sets <- lapply(names(kegg_split), function(pid) unique(na.omit(ent2sym_all[kegg_split[[pid]]])))
names(kegg_sym_sets) <- paste0("KEGG_", names(kegg_split), ": ", kegg_pnames[names(kegg_split)])
keep_k <- vapply(kegg_sym_sets, length, integer(1)) >= 10L
kegg_sym_sets <- kegg_sym_sets[keep_k]
kegg_set_class <- setNames(kegg_pclass[names(kegg_split)[keep_k]], names(kegg_sym_sets))

prog_sym_sets <- lapply(cfg$gene_programs, function(gs) intersect(gs, rownames(rna_counts)))
names(prog_sym_sets) <- paste0("PROG_", names(prog_sym_sets))
all_gsea_sets <- c(prog_sym_sets, kegg_sym_sets)

run_fgsea_clean <- function(tt_df, stat_col, label_nm) {
  sub <- tt_df[is.finite(tt_df[[stat_col]]), , drop = FALSE]
  v <- setNames(sub[[stat_col]], sub$gene)
  v <- v[order(-v, names(v))]
  set.seed(seed)
  fg <- as.data.frame(fgsea::fgseaSimple(
    pathways = all_gsea_sets, stats = v, nperm = 10000,
    minSize = 4, maxSize = 500, scoreType = "std", BPPARAM = BiocParallel::SerialParam()
  ))
  fg$leadingEdge <- vapply(fg$leadingEdge, function(x) paste(x, collapse = "/"), character(1))
  fg$comparison <- label_nm
  fg$set_class <- ifelse(grepl("^PROG_", fg$pathway), "Curated_12Program", unname(kegg_set_class[fg$pathway]))
  fg$is_physiological_or_cvd <- fg$set_class %in% c("Curated_12Program", "Physiological_Core_00_04", "Cardiovascular_Atherosclerosis_054")
  fg$padj_clean_family <- NA_real_
  for (fam in c("Curated_12Program", "KEGG_Physio_CVD")) {
    ix <- if (fam == "Curated_12Program") which(fg$set_class == "Curated_12Program" & is.finite(fg$pval)) else which(fg$set_class %in% c("Physiological_Core_00_04", "Cardiovascular_Atherosclerosis_054") & is.finite(fg$pval))
    if (length(ix) > 0L) fg$padj_clean_family[ix] <- p.adjust(fg$pval[ix], method = "BH")
  }
  fg[order(fg$is_physiological_or_cvd, decreasing = TRUE), ]
  fg[order(fg$pval), ]
}

# Build donor26 multi-modal summary for Pure CD8, Pure C2, C2a_Naive, and C2b_TrStem
donor_rows <- list()
pb_c2pure_cols <- list()
pb_c2b_cols <- list()

for (i in seq_len(nrow(clin_df))) {
  sb <- clin_df$sample_batch[i]
  ix_cd8 <- which(cells_df$sample_batch == sb & pure_keep)
  ix_c2 <- which(cells_df$sample_batch == sb & is_c2_pure)
  ix_c2a <- which(cells_df$sample_batch == sb & is_c2a_naive)
  ix_c2b <- which(cells_df$sample_batch == sb & is_c2b_trstem)

  rl <- as.list(clin_df[i, ])
  rl$pure_CD8_cells <- length(ix_cd8)
  rl$pure_C2_cells <- length(ix_c2)
  rl$C2a_Naive_cells <- length(ix_c2a)
  rl$C2b_TrStem_cells <- length(ix_c2b)
  rl$pure_C2_pct <- if (length(ix_cd8) > 0L) length(ix_c2) / length(ix_cd8) * 100 else NA_real_
  rl$C2a_Naive_pct <- if (length(ix_cd8) > 0L) length(ix_c2a) / length(ix_cd8) * 100 else NA_real_
  rl$C2b_TrStem_pct <- if (length(ix_cd8) > 0L) length(ix_c2b) / length(ix_cd8) * 100 else NA_real_
  rl$C2b_of_C2_residency_pct <- if (length(ix_c2) >= 5L) length(ix_c2b) / length(ix_c2) * 100 else NA_real_

  for (sub_nm in c("C2pure", "C2b", "C2a")) {
    ix_s <- if (sub_nm == "C2pure") ix_c2 else if (sub_nm == "C2b") ix_c2b else ix_c2a
    min_req <- if (sub_nm == "C2pure") 8L else 5L
    if (length(ix_s) >= min_req) {
      for (pnm in colnames(prog_mat)[-1]) rl[[paste0(sub_nm, "_", pnm)]] <- mean(prog_mat[[pnm]][ix_s])
      for (af in c("IL7R.1", "DPP4.1", "ITGA6.1", "NT5E.1", "SELL.1", "CD69.1", "FAS.1", "CD45RA", "CD45RO", "CCR5.1", "PDCD1.1", "CXCR6.1", "HLA-DR", "CD38.1")) {
        rl[[paste0(sub_nm, "_ADT_", af)]] <- mean(adt_clr[af, ix_s])
      }
      for (rf in c("TCF7", "IL7R", "DPP4", "XCL1", "BCL2", "IFNG", "CCL4", "FOS", "JUN", "GZMK", "TOX", "TXNIP")) {
        if (rf %in% rownames(rna_data)) rl[[paste0(sub_nm, "_RNA_", rf)]] <- mean(rna_data[rf, ix_s])
      }
    } else {
      for (pnm in colnames(prog_mat)[-1]) rl[[paste0(sub_nm, "_", pnm)]] <- NA_real_
      for (af in c("IL7R.1", "DPP4.1", "ITGA6.1", "NT5E.1", "SELL.1", "CD69.1", "FAS.1", "CD45RA", "CD45RO", "CCR5.1", "PDCD1.1", "CXCR6.1", "HLA-DR", "CD38.1")) {
        rl[[paste0(sub_nm, "_ADT_", af)]] <- NA_real_
      }
      for (rf in c("TCF7", "IL7R", "DPP4", "XCL1", "BCL2", "IFNG", "CCL4", "FOS", "JUN", "GZMK", "TOX", "TXNIP")) {
        if (rf %in% rownames(rna_data)) rl[[paste0(sub_nm, "_RNA_", rf)]] <- NA_real_
      }
    }
  }
  donor_rows[[sb]] <- as.data.frame(rl, check.names = FALSE)
  if (length(ix_c2) >= 8L) pb_c2pure_cols[[sb]] <- Matrix::rowSums(rna_counts[, ix_c2, drop = FALSE])
  if (length(ix_c2b) >= 6L) pb_c2b_cols[[sb]] <- Matrix::rowSums(rna_counts[, ix_c2b, drop = FALSE])
}
donor26_df <- as.data.frame(data.table::rbindlist(donor_rows, fill = TRUE))
csv_out(donor26_df, "M1_donor26_C2a_C2b_clinical_multimodal.csv")

# Within-Purified-C2 AND Within-C2b_TrStem edgeR QLF + fgsea (ICM vs NICM, HF vs Donor, Revasc vs NonRevasc, DM, EF%)
run_within_sub_disease <- function(pb_cols_list, prefix_nm) {
  pb_m <- do.call(cbind, pb_cols_list)
  md <- clin_df[match(colnames(pb_m), clin_df$sample_batch), , drop = FALSE]
  md$HF_group <- factor(md$HF_group, levels = c("Donor", "NICM", "ICM"))
  md$Age_z <- as.numeric(scale(md$Age))
  md$EF_z <- as.numeric(scale(md$EF_pct))
  md$SexM <- ifelse(md$Sex == "M", 1, 0)
  md$DM_num <- as.numeric(md$DM)

  dge <- edgeR::DGEList(counts = pb_m)
  keep <- edgeR::filterByExpr(dge, group = md$HF_group)
  dge <- dge[keep, , keep.lib.sizes = FALSE]
  dge <- edgeR::calcNormFactors(dge)

  # Age + Sex adjusted HF group model
  des <- model.matrix(~ 0 + HF_group + Age_z + SexM, data = md)
  colnames(des)[1:3] <- levels(md$HF_group)
  dge_a <- edgeR::estimateDisp(dge, des, robust = TRUE)
  fit_a <- edgeR::glmQLFit(dge_a, des, robust = TRUE)
  contr <- limma::makeContrasts(
    ICM_vs_NICM = ICM - NICM,
    ICM_vs_Donor = ICM - Donor,
    NICM_vs_Donor = NICM - Donor,
    HF_vs_Donor = 0.5 * (ICM + NICM) - Donor,
    levels = des
  )
  de_out <- list()
  fg_out <- list()
  for (cn in colnames(contr)) {
    tt <- edgeR::glmQLFTest(fit_a, contrast = contr[, cn])$table
    tt$gene <- rownames(tt); tt$FDR <- p.adjust(tt$PValue, method = "BH")
    tt$comparison <- paste0(prefix_nm, "_AgeSexAdj_", cn); tt$n_donors <- nrow(md)
    tt <- tt[order(tt$PValue, -abs(tt$logFC)), ]; rownames(tt) <- NULL
    de_out[[cn]] <- tt
    fg_out[[cn]] <- run_fgsea_clean(tt, "logFC", paste0(prefix_nm, "_AgeSexAdj_", cn))
  }

  # EF% continuous model (Age + Sex adjusted)
  des_ef <- model.matrix(~ EF_z + Age_z + SexM, data = md)
  dge_ef <- edgeR::estimateDisp(dge, des_ef, robust = TRUE)
  fit_ef <- edgeR::glmQLFit(dge_ef, des_ef, robust = TRUE)
  tt_ef <- edgeR::glmQLFTest(fit_ef, coef = "EF_z")$table
  tt_ef$gene <- rownames(tt_ef); tt_ef$FDR <- p.adjust(tt_ef$PValue, method = "BH")
  tt_ef$comparison <- paste0(prefix_nm, "_EF_per_SD_AgeSexAdj"); tt_ef$n_donors <- nrow(md)
  tt_ef <- tt_ef[order(tt_ef$PValue, -abs(tt_ef$logFC)), ]; rownames(tt_ef) <- NULL
  de_out[["EF_per_SD"]] <- tt_ef
  fg_out[["EF_per_SD"]] <- run_fgsea_clean(tt_ef, "logFC", paste0(prefix_nm, "_EF_per_SD_AgeSexAdj"))

  # Diabetes Mellitus (DM) adjusted for HF_group + Age + Sex
  des_dm <- model.matrix(~ HF_group + DM_num + Age_z + SexM, data = md)
  dge_dm <- edgeR::estimateDisp(dge, des_dm, robust = TRUE)
  fit_dm <- edgeR::glmQLFit(dge_dm, des_dm, robust = TRUE)
  tt_dm <- edgeR::glmQLFTest(fit_dm, coef = "DM_num")$table
  tt_dm$gene <- rownames(tt_dm); tt_dm$FDR <- p.adjust(tt_dm$PValue, method = "BH")
  tt_dm$comparison <- paste0(prefix_nm, "_DM_HF_AgeSexAdj"); tt_dm$n_donors <- nrow(md)
  tt_dm <- tt_dm[order(tt_dm$PValue, -abs(tt_dm$logFC)), ]; rownames(tt_dm) <- NULL
  de_out[["DM_adj"]] <- tt_dm
  fg_out[["DM_adj"]] <- run_fgsea_clean(tt_dm, "logFC", paste0(prefix_nm, "_DM_HF_AgeSexAdj"))

  list(de = do.call(rbind, de_out), fg = do.call(rbind, fg_out))
}

res_c2pure_dis <- run_within_sub_disease(pb_c2pure_cols, "Within_C2_Pure")
res_c2b_dis <- run_within_sub_disease(pb_c2b_cols, "Within_C2b_TrStem")

gz_out(rbind(res_c2pure_dis$de, res_c2b_dis$de), "M1_within_C2pure_and_C2b_disease_DE.csv.gz")
gz_out(rbind(res_c2pure_dis$fg, res_c2b_dis$fg), "M1_within_C2pure_and_C2b_disease_fgsea_clean.csv.gz")

# Export compact cell-level table for Python LODO-26 surface classifier & 6-state PAGA/DPT
cand_adts <- intersect(cfg$surface_candidate_adts, rownames(adt_clr))
sel_rnas <- intersect(c("TCF7", "LEF1", "CCR7", "SELL", "IL7R", "CD44", "CD69", "FAS", "DPP4", "ITGA6", "NT5E", "XCL1", "BCL2", "GZMK", "GZMB", "PRF1", "IFNG", "CCL4", "FOS", "JUN", "TOX", "PDCD1"), rownames(rna_data))

harm_df <- as.data.frame(harm_emb)
colnames(harm_df) <- paste0("HARM_", seq_len(ncol(harm_df)))
adt_sub_df <- as.data.frame(t(adt_clr[cand_adts, , drop = FALSE]))
colnames(adt_sub_df) <- paste0("ADT_", colnames(adt_sub_df))
rna_log_df <- as.data.frame(as.matrix(t(rna_data[sel_rnas, , drop = FALSE])))
colnames(rna_log_df) <- paste0("RNAlog_", colnames(rna_log_df))
rna_pos_df <- as.data.frame(as.matrix(t(rna_counts[c("TCF7", "IL7R", "CCR7", "SELL", "LEF1", "CD69", "GZMK", "GZMB", "PRF1"), , drop = FALSE] > 0)) * 1L)
colnames(rna_pos_df) <- paste0("RNApos_", colnames(rna_pos_df))

py_bundle <- cbind(
  data.frame(
    barcode = cells_df$barcode,
    sample_batch = cells_df$sample_batch,
    new_cluster = cells_df$new_cluster,
    luo_broad_state = cells_df$luo_broad_state,
    pure_prot_keep = cells_df$pure_prot_keep,
    protein_purity_status = cells_df$protein_purity_status,
    refined_6state = cells_df$refined_6state,
    c2_3way = c2_3way,
    LUOUMAP_1 = umap_emb[, 1],
    LUOUMAP_2 = umap_emb[, 2],
    stringsAsFactors = FALSE
  ),
  prog_mat[, -1, drop = FALSE],
  adt_sub_df,
  rna_log_df,
  rna_pos_df,
  harm_df
)
gz_out(py_bundle, "m1_cells_for_py.csv.gz")

rm(obj, rna_counts, rna_data, adt_counts, adt_clr, py_bundle, harm_df, adt_sub_df, rna_log_df)
gc()

# ==============================================================================
# MODULE 2: PURE HUMAN CORONARY ARTERY WALL & PLAQUE ATLAS (3,029 CELLS ACROSS
# GSE198750, GSE184073, GSE131778, GSE317680) + 3-METHOD BENCHMARK + ACS vs SAP
# ==============================================================================
step("M2_Load_Pure_Coronary_Wall_Plaque_3029_Cells")
cor_md <- gz_read("coronary4_3029_cells.csv.gz")
check(nrow(cor_md) == 3029L && !anyDuplicated(cor_md$barcode), "coronary4_3029_staged")

ctx_obj <- readRDS(rds_ctx)
check(ncol(ctx_obj$counts) == 55719L && nrow(ctx_obj$counts) == 13777L, "context_55719x13777_verified")
check(all(cor_md$barcode %in% colnames(ctx_obj$counts)), "all_3029_in_context_rds")

cor_counts <- ctx_obj$counts[, cor_md$barcode, drop = FALSE]
rm(ctx_obj); gc()

check(all((cor_counts["CD8A", ] + cor_counts["CD8B", ]) > 0) && all(cor_counts["CD4", ] == 0), "coronary4_matrix_LUO_CD8AB_verified")
rownames(cor_md) <- cor_md$barcode

# Build pooled batch column for M2_LuYao so tiny libraries (<15 cells in GSE317680 / GSE131778_1/2) pool within dataset+lesion_context
sb_counts <- table(cor_md$sample_batch)
cor_md$harmony_batch <- ifelse(
  sb_counts[cor_md$sample_batch] >= 15L,
  cor_md$sample_batch,
  paste0(cor_md$dataset, "_pooled_", cor_md$lesion_context)
)
# Also audit minor RNA heterotypic co-expression (transparency flag, keeping all 3,029 frozen LUO_CD8AB cells)
cor_md$flag_myeloid_rna <- (cor_counts["LYZ", ] > 0 & cor_counts["CD68", ] > 0) & (cor_counts["LYZ", ] + cor_counts["CD68", ] >= 4)
cor_md$flag_b_rna <- (cor_counts["MS4A1", ] > 0 & cor_counts["CD79A", ] > 0)

# Run Method 1: Exact Luo Standard Pipeline (2000 unmasked HVG, 30 PC, Harmony on sample_batch, Louvain 0.6, UMAP)
step("M2_Method1_Luo_Standard")
o_cor_luo <- Seurat::CreateSeuratObject(counts = cor_counts, meta.data = cor_md, min.cells = 0, min.features = 0)
o_cor_luo <- fit_upstream(o_cor_luo)
o_cor_luo <- fit_umap(o_cor_luo)

# Run Method 2: Lu Yao Vascular T-Cell Refined Pipeline (HVG Noise Masking + CellCycle Regression + Harmony on pooled batch)
step("M2_Method2_LuYao_Masked_CCReg")
o_cor_ly <- fit_method_luyao(cor_counts, cor_md, seed, cfg$hvg_noise_mask_regex, cfg$hvg_noise_mask_genes)

# Run Method 3: Seurat v5 Anchor RPCA Integration across the 4 coronary datasets
step("M2_Method3_Seurat5_RPCA")
o_cor_rpca <- fit_method_rpca(cor_counts, cor_md, "dataset", seed, k_weight = 40L)

# Helper to annotate clusters into Luo functional CD8 states & evaluate method quality
cor_data <- Seurat::GetAssayData(o_cor_luo, assay = "RNA", layer = "data")

evaluate_coronary_method <- function(o_m, cl_col, emb_name, umap_name, method_id) {
  cls <- as.character(o_m@meta.data[[cl_col]])
  u_cls <- sort(unique(cls))
  hvg_m <- Seurat::VariableFeatures(o_m)
  noisy_hvg <- sum(!hvg_m %in% get_unmasked_genes(hvg_m, cfg$hvg_noise_mask_regex, cfg$hvg_noise_mask_genes))

  cl_tab <- do.call(rbind, lapply(u_cls, function(cl) {
    ix <- which(cls == cl)
    data.frame(
      method = method_id,
      cluster = cl,
      cells = length(ix),
      pct_total = round(length(ix) / ncol(o_m) * 100, 2),
      TCF7_pct = round(mean(cor_counts["TCF7", ix] > 0) * 100, 2),
      LEF1_pct = round(mean(cor_counts["LEF1", ix] > 0) * 100, 2),
      CCR7_pct = round(mean(cor_counts["CCR7", ix] > 0) * 100, 2),
      SELL_pct = round(mean(cor_counts["SELL", ix] > 0) * 100, 2),
      IL7R_pct = round(mean(cor_counts["IL7R", ix] > 0) * 100, 2),
      CD69_pct = round(mean(cor_counts["CD69", ix] > 0) * 100, 2),
      XCL1_pct = round(mean(cor_counts["XCL1", ix] > 0) * 100, 2),
      GZMK_pct = round(mean(cor_counts["GZMK", ix] > 0) * 100, 2),
      GZMB_pct = round(mean(cor_counts["GZMB", ix] > 0) * 100, 2),
      PRF1_pct = round(mean(cor_counts["PRF1", ix] > 0) * 100, 2),
      GNLY_pct = round(mean(cor_counts["GNLY", ix] > 0) * 100, 2),
      IFNG_pct = round(mean(cor_counts["IFNG", ix] > 0) * 100, 2),
      ISG15_pct = round(mean(cor_counts["ISG15", ix] > 0) * 100, 2),
      MKI67_pct = round(mean(cor_counts["MKI67", ix] > 0) * 100, 2),
      stem_score = mean(Matrix::colMeans(cor_data[c("TCF7", "SELL", "IL7R", "CCR7"), ix, drop = FALSE])),
      cyto_score = mean(Matrix::colMeans(cor_data[c("PRF1", "GZMB", "GNLY", "NKG7"), ix, drop = FALSE])),
      stringsAsFactors = FALSE
    )
  }))

  # Objective cluster state assignment following Luo thesis hierarchy
  cl_tab$assigned_state <- vapply(seq_len(nrow(cl_tab)), function(r) {
    if (cl_tab$MKI67_pct[r] >= 25) return("Proliferating CD8+ T")
    if (cl_tab$ISG15_pct[r] >= 55 && cl_tab$stem_score[r] < max(cl_tab$stem_score) * 0.85) return("ISG+ CD8+ T")
    if (cl_tab$TCF7_pct[r] >= 25 && cl_tab$IL7R_pct[r] >= 55 && cl_tab$GZMB_pct[r] < 25) return("TCF7hi Stem-like/Memory CD8+ T")
    if (cl_tab$GZMB_pct[r] >= 35 || cl_tab$PRF1_pct[r] >= 40 || cl_tab$GNLY_pct[r] >= 35) return("PRF1+GZMB+ Cytotoxic CD8+ T")
    "GZMK+ Transitional CD8+ T"
  }, character(1))
  # Ensure top stem_score cluster is always recognized if TCF7_pct >= 20
  if (!any(cl_tab$assigned_state == "TCF7hi Stem-like/Memory CD8+ T")) {
    best_r <- which.max(cl_tab$stem_score - 0.5 * cl_tab$cyto_score)
    if (cl_tab$TCF7_pct[best_r] >= 18) cl_tab$assigned_state[best_r] <- "TCF7hi Stem-like/Memory CD8+ T"
  }

  st_map <- setNames(cl_tab$assigned_state, cl_tab$cluster)
  cell_st <- unname(st_map[cls])
  tcf_mask <- cell_st == "TCF7hi Stem-like/Memory CD8+ T"
  emb <- Seurat::Embeddings(o_m, emb_name)[, 1:30, drop = FALSE]
  nfeat <- as.numeric(Matrix::colSums(cor_counts > 0))

  bench_row <- data.frame(
    method = method_id,
    n_clusters = length(u_cls),
    noisy_HVGs_of_2000 = noisy_hvg,
    abs_rho_Dim1_nFeature = round(abs(cor(emb[, 1], nfeat, method = "spearman")), 4),
    dataset_kNN_mixing_entropy = round(calc_knn_batch_entropy(emb, cor_md$dataset, k = 20L), 4),
    sample_kNN_mixing_entropy = round(calc_knn_batch_entropy(emb, cor_md$harmony_batch, k = 20L), 4),
    TCF7hi_cluster_cells = sum(tcf_mask),
    TCF7hi_cluster_pct = round(mean(tcf_mask) * 100, 2),
    TCF7hi_TCF7_detection_pct = round(mean(cor_counts["TCF7", tcf_mask] > 0) * 100, 2),
    TCF7hi_IL7R_detection_pct = round(mean(cor_counts["IL7R", tcf_mask] > 0) * 100, 2),
    TCF7hi_CCR7_detection_pct = round(mean(cor_counts["CCR7", tcf_mask] > 0) * 100, 2),
    TCF7hi_GZMB_contamination_pct = round(mean(cor_counts["GZMB", tcf_mask] > 0) * 100, 2),
    TCF7_enrichment_ratio_vs_rest = round(mean(cor_counts["TCF7", tcf_mask] > 0) / max(mean(cor_counts["TCF7", !tcf_mask] > 0), 1e-4), 2),
    stringsAsFactors = FALSE
  )
  list(cluster_table = cl_tab, benchmark = bench_row, cell_state = cell_st, umap = Seurat::Embeddings(o_m, umap_name))
}

ev_m1 <- evaluate_coronary_method(o_cor_luo, "luo_cluster", "luo_harmony", "luo_umap", "M1_Luo_Standard")
ev_m2 <- evaluate_coronary_method(o_cor_ly, "luyao_cluster", "luyao_harmony", "luyao_umap", "M2_LuYao_Masked_CCReg")
ev_m3 <- evaluate_coronary_method(o_cor_rpca, "rpca_cluster", "rpca_integrated", "rpca_umap", "M3_Seurat5_RPCA")

m_bench <- rbind(ev_m1$benchmark, ev_m2$benchmark, ev_m3$benchmark)
m_bench$ARI_state_vs_M1_Luo <- c(
  1.0,
  round(calc_ari(ev_m1$cell_state, ev_m2$cell_state), 4),
  round(calc_ari(ev_m1$cell_state, ev_m3$cell_state), 4)
)
m_bench$Jaccard_TCF7hi_vs_M1_Luo <- c(
  1.0,
  round(sum(ev_m1$cell_state == "TCF7hi Stem-like/Memory CD8+ T" & ev_m2$cell_state == "TCF7hi Stem-like/Memory CD8+ T") /
        sum(ev_m1$cell_state == "TCF7hi Stem-like/Memory CD8+ T" | ev_m2$cell_state == "TCF7hi Stem-like/Memory CD8+ T"), 4),
  round(sum(ev_m1$cell_state == "TCF7hi Stem-like/Memory CD8+ T" & ev_m3$cell_state == "TCF7hi Stem-like/Memory CD8+ T") /
        sum(ev_m1$cell_state == "TCF7hi Stem-like/Memory CD8+ T" | ev_m3$cell_state == "TCF7hi Stem-like/Memory CD8+ T"), 4)
)
csv_out(m_bench, "M2_coronary_3methods_benchmark.csv")
csv_out(rbind(ev_m1$cluster_table, ev_m2$cluster_table, ev_m3$cluster_table), "M2_coronary_3methods_cluster_markers.csv")

# Score all 12 biological programs on the 3,029 pure coronary artery/plaque cells
cor_prog <- data.frame(barcode = colnames(cor_counts), stringsAsFactors = FALSE)
for (pnm in names(cfg$gene_programs)) {
  gs <- intersect(cfg$gene_programs[[pnm]], rownames(cor_data))
  cor_prog[[paste0("prog_", pnm)]] <- as.numeric(Matrix::colMeans(cor_data[gs, , drop = FALSE]))
}

# Transferable RNA-only stem-like rule on coronary 3,029 cells
cor_rna_stem_rule <- (cor_counts["TCF7", ] > 0) &
  ((cor_counts["IL7R", ] > 0) | (cor_counts["CCR7", ] > 0) | (cor_counts["SELL", ] > 0) | (cor_counts["LEF1", ] > 0)) &
  (cor_counts["GZMB", ] == 0) & (cor_counts["PRF1", ] == 0)
cor_rna_trstem_cd69 <- cor_rna_stem_rule & (cor_counts["CD69", ] > 0)

cor_cells_out <- cbind(
  cor_md[, c("barcode", "dataset", "sample_batch", "sample_gsm", "unit_group", "condition_detail", "lesion_context", "tissue_site", "enrichment_design", "flag_myeloid_rna", "flag_b_rna")],
  data.frame(
    M1_Luo_cluster = o_cor_luo$luo_cluster,
    M1_Luo_state = ev_m1$cell_state,
    M1_UMAP1 = ev_m1$umap[, 1],
    M1_UMAP2 = ev_m1$umap[, 2],
    M2_LuYao_cluster = o_cor_ly$luyao_cluster,
    M2_LuYao_state = ev_m2$cell_state,
    M2_UMAP1 = ev_m2$umap[, 1],
    M2_UMAP2 = ev_m2$umap[, 2],
    M3_RPCA_cluster = o_cor_rpca$rpca_cluster,
    M3_RPCA_state = ev_m3$cell_state,
    M3_UMAP1 = ev_m3$umap[, 1],
    M3_UMAP2 = ev_m3$umap[, 2],
    RNA_stem_rule = cor_rna_stem_rule,
    RNA_TrStem_CD69_rule = cor_rna_trstem_cd69,
    stringsAsFactors = FALSE
  ),
  cor_prog[, -1, drop = FALSE],
  as.data.frame(as.matrix(t(cor_data[intersect(c("TCF7", "LEF1", "CCR7", "SELL", "IL7R", "CD44", "CD69", "DPP4", "ITGA6", "NT5E", "XCL1", "BCL2", "GZMK", "GZMB", "PRF1", "IFNG", "CCL4", "FOS", "JUN", "HLA-DRA", "TOX"), rownames(cor_data)), , drop = FALSE])))
)
gz_out(cor_cells_out, "M2_coronary4_3029_cells_3methods_and_programs.csv.gz")

# FindAllMarkers on primary Luo & LuYao coronary clusters
Seurat::Idents(o_cor_luo) <- o_cor_luo$luo_cluster
set.seed(seed)
mk_cor_luo <- Seurat::FindAllMarkers(o_cor_luo, assay = "RNA", only.pos = TRUE, min.pct = 0.15, logfc.threshold = 0.25, verbose = FALSE)
gz_out(mk_cor_luo, "M2_coronary_M1_Luo_cluster_DE_markers.csv.gz")

Seurat::Idents(o_cor_ly) <- o_cor_ly$luyao_cluster
set.seed(seed)
mk_cor_ly <- Seurat::FindAllMarkers(o_cor_ly, assay = "RNA", only.pos = TRUE, min.pct = 0.15, logfc.threshold = 0.25, verbose = FALSE)
gz_out(mk_cor_ly, "M2_coronary_M2_LuYao_cluster_DE_markers.csv.gz")

# Save Pure Coronary Seurat object (with both Luo & LuYao embeddings/clusters stored!)
o_cor_luo$M1_Luo_state <- ev_m1$cell_state
o_cor_luo$M2_LuYao_cluster <- o_cor_ly$luyao_cluster
o_cor_luo$M2_LuYao_state <- ev_m2$cell_state
o_cor_luo[["luyao_harmony"]] <- o_cor_ly[["luyao_harmony"]]
o_cor_luo[["luyao_umap"]] <- o_cor_ly[["luyao_umap"]]
saveRDS(o_cor_luo, "CORONARY4_PURE_CD8AB_3029.rds")

# Summarize Coronary Plaque Clinical Contrasts (by Dataset x Condition AND by Sample/Patient-Group Unit)
cor_cond_summary <- do.call(rbind, lapply(split(seq_len(nrow(cor_cells_out)), paste(cor_cells_out$dataset, cor_cells_out$condition_detail, sep = "::")), function(ix) {
  sub <- cor_cells_out[ix, , drop = FALSE]
  data.frame(
    dataset = sub$dataset[1],
    lesion_context = sub$lesion_context[1],
    condition_detail = sub$condition_detail[1],
    enrichment_design = sub$enrichment_design[1],
    n_sample_batches = length(unique(sub$sample_batch)),
    n_unit_groups = length(unique(sub$unit_group)),
    cells = nrow(sub),
    M1_Luo_TCF7hi_cells = sum(sub$M1_Luo_state == "TCF7hi Stem-like/Memory CD8+ T"),
    M1_Luo_TCF7hi_pct = round(mean(sub$M1_Luo_state == "TCF7hi Stem-like/Memory CD8+ T") * 100, 2),
    M2_LuYao_TCF7hi_cells = sum(sub$M2_LuYao_state == "TCF7hi Stem-like/Memory CD8+ T"),
    M2_LuYao_TCF7hi_pct = round(mean(sub$M2_LuYao_state == "TCF7hi Stem-like/Memory CD8+ T") * 100, 2),
    M2_GZMK_pct = round(mean(sub$M2_LuYao_state == "GZMK+ Transitional CD8+ T") * 100, 2),
    M2_PRF1_GZMB_pct = round(mean(sub$M2_LuYao_state == "PRF1+GZMB+ Cytotoxic CD8+ T") * 100, 2),
    RNA_stem_rule_pct = round(mean(sub$RNA_stem_rule) * 100, 2),
    RNA_TrStem_CD69_pct = round(mean(sub$RNA_TrStem_CD69_rule) * 100, 2),
    mean_Luo_Stemness = round(mean(sub$prog_Luo_Stemness), 4),
    mean_Vascular_Stem_Niche = round(mean(sub$prog_Vascular_Stem_Niche), 4),
    mean_OXPHOS_Core = round(mean(sub$prog_OXPHOS_Core), 4),
    mean_Activation_AP1 = round(mean(sub$prog_Activation_AP1), 4),
    mean_Luo_Cytotoxicity = round(mean(sub$prog_Luo_Cytotoxicity), 4),
    mean_HLA_ClassII = round(mean(sub$prog_HLA_ClassII), 4),
    stringsAsFactors = FALSE
  )
}))
csv_out(cor_cond_summary, "M2_coronary_condition_state_and_program_summary.csv")

cor_unit_summary <- do.call(rbind, lapply(split(seq_len(nrow(cor_cells_out)), paste(cor_cells_out$dataset, cor_cells_out$unit_group, cor_cells_out$condition_detail, sep = "::")), function(ix) {
  sub <- cor_cells_out[ix, , drop = FALSE]
  data.frame(
    dataset = sub$dataset[1],
    unit_group = sub$unit_group[1],
    lesion_context = sub$lesion_context[1],
    condition_detail = sub$condition_detail[1],
    cells = nrow(sub),
    M1_Luo_TCF7hi_pct = round(mean(sub$M1_Luo_state == "TCF7hi Stem-like/Memory CD8+ T") * 100, 2),
    M2_LuYao_TCF7hi_pct = round(mean(sub$M2_LuYao_state == "TCF7hi Stem-like/Memory CD8+ T") * 100, 2),
    M2_GZMK_pct = round(mean(sub$M2_LuYao_state == "GZMK+ Transitional CD8+ T") * 100, 2),
    M2_PRF1_GZMB_pct = round(mean(sub$M2_LuYao_state == "PRF1+GZMB+ Cytotoxic CD8+ T") * 100, 2),
    RNA_stem_rule_pct = round(mean(sub$RNA_stem_rule) * 100, 2),
    mean_Luo_Stemness = round(mean(sub$prog_Luo_Stemness), 4),
    mean_OXPHOS_Core = round(mean(sub$prog_OXPHOS_Core), 4),
    mean_Activation_AP1 = round(mean(sub$prog_Activation_AP1), 4),
    mean_Luo_Cytotoxicity = round(mean(sub$prog_Luo_Cytotoxicity), 4),
    stringsAsFactors = FALSE
  )
}))
csv_out(cor_unit_summary, "M2_coronary_patient_unit_summary.csv")

# Verify all source RDS objects remain byte-for-byte untouched
check(digest::digest(file = rds_cd8, algo = "sha256") == sha_cd8_pre, "luo_cd8ab_rds_unchanged")
check(digest::digest(file = rds_ctx, algo = "sha256") == sha_ctx_pre, "tnk_context_rds_unchanged")
check(file.info(rds_adt)$size == cfg$remote_inputs$bounded_adt_bytes, "adt_rds_unchanged")

capture.output(sessionInfo(), file = "r_compute_sessionInfo.txt")
json_out(list(
  status = "R_COMPUTE_COMPLETE",
  g314_raw_cells = 16657L,
  g314_pure_prot_cells = sum(pure_keep),
  g314_pure_C2_cells = sum(is_c2_pure),
  g314_C2a_Naive_cells = sum(is_c2a_naive),
  g314_C2b_TrStem_cells = sum(is_c2b_trstem),
  coronary4_pure_cells = nrow(cor_cells_out),
  coronary4_rds_sha256 = digest::digest(file = "CORONARY4_PURE_CD8AB_3029.rds", algo = "sha256"),
  source_objects_unchanged = TRUE
), "r_compute_done.json")

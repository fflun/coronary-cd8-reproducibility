args <- commandArgs(TRUE)
phase <- args[1]
out <- normalizePath(args[2])
setwd(out)
options(warn = 1, timeout = 120, mc.cores = 1)

cfg <- jsonlite::fromJSON('config.json', simplifyVector = FALSE)
.libPaths(c(file.path(cfg$parent, 'task_library'), '/home/data/t130627/R_libs', .libPaths()))

suppressPackageStartupMessages({
  library(Seurat)
  library(SeuratObject)
  library(harmony)
  library(Matrix)
  library(data.table)
  library(jsonlite)
  library(digest)
  library(reticulate)
  library(uwot)
})

future::plan('sequential')
data.table::setDTthreads(4)
seed <- as.integer(cfg$seed)
set.seed(seed)

check <- function(x, label) {
  if (!isTRUE(x)) stop(paste('CHECK_FAIL:', label))
  cat('PASS', label, '\n')
  flush.console()
}
step <- function(label) {
  cat('STAGE', label, format(Sys.time(), '%Y-%m-%d %H:%M:%S %Z'), '\n')
  flush.console()
}
write_gz <- function(df, path) {
  fwrite(df, path, na = 'NA')
}

check(as.character(packageVersion('Seurat')) == cfg$versions$Seurat, 'Seurat_version')
check(as.character(packageVersion('harmony')) == cfg$versions$harmony, 'harmony_version')
check(as.character(packageVersion('uwot')) == cfg$versions$uwot, 'uwot_version')

python_path <- Sys.getenv('RETICULATE_PYTHON')
if (!nzchar(python_path)) python_path <- cfg$python
check(nzchar(python_path) && file.exists(python_path), 'explicit_python_exists')
use_python(python_path, required = TRUE)
py_run_string("
import json, sys, importlib.metadata as md, umap, numpy, scipy, numba, sklearn
assert md.version('umap-learn') == '0.5.12'
python_env_info = {
    'python': sys.version,
    'executable': sys.executable,
    'numba_threads': numba.get_num_threads(),
    'versions': {p: md.version(p) for p in ['umap-learn', 'numpy', 'pandas', 'scipy', 'scikit-learn', 'numba']}
}
")
check(py$python_env_info$numba_threads == 1, 'numba_single_thread')

record_env <- function(prefix) {
  pk <- loadedNamespaces()
  vers <- data.frame(
    package = pk,
    version = vapply(pk, function(p) as.character(packageVersion(p)), character(1)),
    path = vapply(pk, find.package, character(1)),
    stringsAsFactors = FALSE
  )
  fwrite(vers, paste0(prefix, '_R_versions.csv'))
  capture.output(sessionInfo(), file = paste0(prefix, '_sessionInfo.txt'))
  write_json(py$python_env_info, paste0(prefix, '_python_environment.json'), pretty = TRUE, auto_unbox = TRUE)
}

get_masked_genes <- function(all_genes, mask_cfg) {
  hit <- all_genes %in% unlist(mask_cfg$genes)
  for (rx in unlist(mask_cfg$regex)) {
    hit <- hit | grepl(rx, all_genes)
  }
  all_genes[hit]
}

select_hvgs <- function(counts_mat, dataset_vec, mode, n_hvg, allowed_genes, xds_min_cells) {
  n_hvg <- as.integer(n_hvg)
  use_genes <- if (grepl('masked$', mode) && !grepl('unmasked', mode)) allowed_genes else rownames(counts_mat)
  sub_cnt <- counts_mat[use_genes, , drop = FALSE]
  if (mode %in% c('pooled_unmasked', 'pooled_masked')) {
    tmp <- CreateSeuratObject(counts = sub_cnt, min.cells = 0, min.features = 0)
    tmp <- NormalizeData(tmp, normalization.method = 'LogNormalize', scale.factor = 10000, verbose = FALSE)
    tmp <- FindVariableFeatures(tmp, selection.method = 'vst', nfeatures = n_hvg, loess.span = 0.3, clip.max = 'auto', verbose = FALSE)
    hv <- VariableFeatures(tmp)
    rm(tmp); gc()
    check(length(hv) == n_hvg, paste('HVG_len', mode, n_hvg))
    if (mode == 'pooled_masked') check(all(hv %in% allowed_genes), 'pooled_masked_clean')
    return(hv)
  }
  check(mode == 'dataset_masked', paste('known_hvg_mode', mode))
  ds_tab <- table(dataset_vec)
  elig_ds <- names(ds_tab)[ds_tab >= as.integer(xds_min_cells)]
  check(length(elig_ds) >= 2, 'at_least_2_eligible_datasets_for_SelectIntegrationFeatures')
  fvf_n <- min(nrow(sub_cnt), max(4000L, n_hvg + 500L))
  obj_list <- lapply(elig_ds, function(ds) {
    ix <- which(dataset_vec == ds)
    so <- CreateSeuratObject(counts = sub_cnt[, ix, drop = FALSE], min.cells = 0, min.features = 0)
    so <- NormalizeData(so, normalization.method = 'LogNormalize', scale.factor = 10000, verbose = FALSE)
    so <- FindVariableFeatures(so, selection.method = 'vst', nfeatures = fvf_n, loess.span = 0.3, clip.max = 'auto', verbose = FALSE)
    so
  })
  names(obj_list) <- elig_ds
  hv <- SelectIntegrationFeatures(object.list = obj_list, nfeatures = n_hvg, fvf.nfeatures = fvf_n, verbose = FALSE)
  rm(obj_list); gc()
  check(length(hv) == n_hvg && all(hv %in% allowed_genes), paste('xds_HVG_clean', n_hvg))
  hv
}

run_harmony_arm <- function(counts_mat, norm_mat, meta_df, hvgs, batch_col, arm_name, up_cfg, seed_val) {
  step(paste('ARM_START', arm_name))
  o <- CreateSeuratObject(counts = counts_mat, meta.data = meta_df, min.cells = 0, min.features = 0)
  o <- SetAssayData(o, assay = 'RNA', layer = 'data', new.data = norm_mat)
  VariableFeatures(o) <- hvgs
  npcs <- as.integer(up_cfg$pcs)
  o <- ScaleData(o, assay = 'RNA', features = hvgs, do.center = TRUE, do.scale = TRUE,
                 scale.max = as.numeric(up_cfg$scale_max), vars.to.regress = NULL, verbose = FALSE)
  o <- RunPCA(o, assay = 'RNA', features = hvgs, npcs = npcs, approx = TRUE, weight.by.var = TRUE,
              seed.use = seed_val, reduction.name = 'arm_pca', reduction.key = 'ARMPC_', verbose = FALSE)
  set.seed(seed_val)
  opt <- harmony::harmony_options(alpha = 0.2, tau = 0, block.size = 0.05, max.iter.cluster = 4,
                                  epsilon.cluster = 0.001, epsilon.harmony = 0.01, batch.prop.cutoff = 1e-5)
  o <- harmony::RunHarmony(
    o, group.by.vars = batch_col, reduction.use = 'arm_pca', dims.use = 1:npcs,
    reduction.save = 'arm_harmony', project.dim = FALSE,
    theta = as.numeric(up_cfg$theta), sigma = as.numeric(up_cfg$sigma), lambda = as.numeric(up_cfg$lambda_),
    nclust = min(round(ncol(o) / 30), 100), max_iter = as.integer(up_cfg$max_iter),
    early_stop = TRUE, ncores = as.integer(cfg$resources$harmony_cores), plot_convergence = FALSE,
    verbose = FALSE, .options = opt
  )
  check(all(is.finite(Embeddings(o, 'arm_harmony'))), paste(arm_name, 'harmony_finite'))
  set.seed(seed_val)
  o <- FindNeighbors(
    o, reduction = 'arm_harmony', dims = 1:npcs, k.param = as.integer(up_cfg$k),
    compute.SNN = TRUE, prune.SNN = as.numeric(up_cfg$prune),
    nn.method = 'annoy', n.trees = 50, annoy.metric = 'euclidean', nn.eps = 0, l2.norm = FALSE,
    graph.name = c('arm_nn', 'arm_snn'), verbose = FALSE
  )
  check(isTRUE(isSymmetric(o[['arm_snn']])) && Matrix::nnzero(o[['arm_nn']] - o[['arm_snn']]) > 0, paste(arm_name, 'SNN_valid'))
  for (res in unlist(up_cfg$resolutions)) {
    set.seed(seed_val)
    rtag <- gsub('\\.', 'p', sprintf('%.1f', as.numeric(res)))
    o <- FindClusters(o, graph.name = 'arm_snn', resolution = as.numeric(res), algorithm = 1,
                      modularity.fxn = 1, n.start = 10, n.iter = 10, random.seed = seed_val,
                      group.singletons = TRUE, verbose = FALSE)
    o@meta.data[[paste0('cluster_r', rtag)]] <- paste0(arm_name, '_C', as.character(Idents(o)))
  }
  o
}

run_wnn <- function(rna_counts, rna_harm_emb, adt_bio_counts, adt_bio_clr, meta_df, wnn_cfg, seed_val) {
  step('WNN_MULTIMODAL_START')
  w <- CreateSeuratObject(counts = rna_counts, meta.data = meta_df, min.cells = 0, min.features = 0)
  w[['rna_harmony']] <- CreateDimReducObject(embeddings = rna_harm_emb, key = 'RNAH_', assay = 'RNA')
  adt_assay <- CreateAssay5Object(counts = adt_bio_counts)
  LayerData(adt_assay, layer = 'data') <- adt_bio_clr
  w[['ADT']] <- adt_assay
  DefaultAssay(w) <- 'ADT'
  adt_feats <- rownames(adt_bio_clr)
  VariableFeatures(w, assay = 'ADT') <- adt_feats
  adt_npcs <- min(as.integer(wnn_cfg$adt_pcs), nrow(adt_bio_clr) - 1L)
  w <- ScaleData(w, assay = 'ADT', features = adt_feats, do.center = TRUE, do.scale = TRUE, scale.max = 10, verbose = FALSE)
  w <- RunPCA(w, assay = 'ADT', features = adt_feats, npcs = adt_npcs, approx = FALSE,
              seed.use = seed_val, reduction.name = 'adt_pca', reduction.key = 'ADTPC_', verbose = FALSE)
  set.seed(seed_val)
  opt <- harmony::harmony_options(alpha = 0.2, tau = 0, block.size = 0.05, max.iter.cluster = 4,
                                  epsilon.cluster = 0.001, epsilon.harmony = 0.01, batch.prop.cutoff = 1e-5)
  w <- harmony::RunHarmony(
    w, group.by.vars = wnn_cfg$adt_harmony_batch, reduction.use = 'adt_pca', dims.use = 1:adt_npcs,
    reduction.save = 'adt_harmony', project.dim = FALSE, theta = 2, sigma = 0.1, lambda = 1,
    nclust = min(round(ncol(w) / 30), 100), max_iter = 20, early_stop = TRUE,
    ncores = as.integer(cfg$resources$harmony_cores), plot_convergence = FALSE, verbose = FALSE, .options = opt
  )
  DefaultAssay(w) <- 'RNA'
  set.seed(seed_val)
  w <- FindMultiModalNeighbors(
    w, reduction.list = list('rna_harmony', 'adt_harmony'),
    dims.list = list(1:ncol(rna_harm_emb), 1:adt_npcs),
    k.nn = as.integer(wnn_cfg$k_nn),
    knn.graph.name = 'wknn', snn.graph.name = 'wsnn', weighted.nn.name = 'weighted.nn',
    modality.weight.name = c('RNA.weight', 'ADT.weight'), verbose = FALSE
  )
  set.seed(seed_val)
  w <- FindClusters(w, graph.name = 'wsnn', algorithm = 1, resolution = as.numeric(wnn_cfg$resolution),
                    random.seed = seed_val, group.singletons = TRUE, verbose = FALSE)
  w$wnn_cluster <- paste0('WNN_C', as.character(Idents(w)))
  for (md in unlist(wnn_cfg$umap_min_dist)) {
    set.seed(seed_val)
    dtag <- gsub('\\.', '', sprintf('%.1f', as.numeric(md)))
    rname <- paste0('wnn_umap_d', dtag)
    w <- RunUMAP(w, nn.name = 'weighted.nn', n.epochs = 500L, min.dist = as.numeric(md), spread = 1.0,
                 seed.use = seed_val, reduction.name = rname, reduction.key = paste0('WNNU', dtag, '_'), verbose = FALSE)
    check(all(is.finite(Embeddings(w, rname))), paste('WNN_UMAP_finite', rname))
  }
  w
}

eval_qc_rules <- function(counts_mat, cells_df, adt_clr_df, qc_cfg) {
  mt_genes <- grep('^MT-', rownames(counts_mat), value = TRUE)
  tot_umi <- Matrix::colSums(counts_mat)
  mt_pct <- if (length(mt_genes) > 0) as.numeric(Matrix::colSums(counts_mat[mt_genes, , drop = FALSE]) / tot_umi * 100) else rep(0, ncol(counts_mat))
  mt_lim <- ifelse(cells_df$dataset == 'GSE314596', as.numeric(qc_cfg$percent_mt_max$GSE314596), as.numeric(qc_cfg$percent_mt_max$default))
  f_mt <- mt_pct >= mt_lim
  f_scrub <- tolower(as.character(cells_df[[qc_cfg$scrublet_flag_field]])) %in% c('true', '1', 't')

  het_flags <- list()
  for (nm in names(qc_cfg$heterotypic_rna)) {
    rule <- qc_cfg$heterotypic_rna[[nm]]
    gs <- intersect(unlist(rule$genes), rownames(counts_mat))
    req <- intersect(unlist(rule$required_any), rownames(counts_mat))
    if (length(gs) == 0) {
      het_flags[[paste0('het_rna_', nm)]] <- rep(FALSE, ncol(counts_mat))
    } else {
      subm <- counts_mat[gs, , drop = FALSE]
      ng <- Matrix::colSums(subm > 0)
      su <- Matrix::colSums(subm)
      has_req <- if (length(req) > 0) Matrix::colSums(counts_mat[req, , drop = FALSE] > 0) >= 1 else rep(TRUE, ncol(counts_mat))
      het_flags[[paste0('het_rna_', nm)]] <- as.logical(has_req & (ng >= as.integer(rule$min_genes)) & (su >= as.integer(rule$min_umi)))
    }
  }

  f_adt_cd4 <- rep(FALSE, ncol(counts_mat))
  f_adt_b <- rep(FALSE, ncol(counts_mat))
  f_adt_mye <- rep(FALSE, ncol(counts_mat))
  if (!is.null(adt_clr_df)) {
    ix <- match(cells_df$barcode, adt_clr_df$barcode)
    ok <- !is.na(ix) & (adt_clr_df$ADT_UMI[ix] >= as.numeric(qc_cfg$adt_gse314596$min_adt_umi))
    if (all(c('CLR_CD4.1', 'CLR_CD8A.1') %in% colnames(adt_clr_df))) {
      f_adt_cd4[ok] <- (adt_clr_df[['CLR_CD4.1']][ix[ok]] >= as.numeric(qc_cfg$adt_gse314596$cd4_dominant$cd4_min_clr)) &
                       (adt_clr_df[['CLR_CD8A.1']][ix[ok]] < as.numeric(qc_cfg$adt_gse314596$cd4_dominant$cd8a_max_clr))
    }
    if (all(c('CLR_CD19.1', 'CLR_MS4A1.1') %in% colnames(adt_clr_df))) {
      f_adt_b[ok] <- (adt_clr_df[['CLR_CD19.1']][ix[ok]] >= as.numeric(qc_cfg$adt_gse314596$b_doublet$cd19_min_clr)) &
                     (adt_clr_df[['CLR_MS4A1.1']][ix[ok]] >= as.numeric(qc_cfg$adt_gse314596$b_doublet$ms4a1_min_clr))
    }
    if (all(c('CLR_CD14.1', 'CLR_ITGAM.1') %in% colnames(adt_clr_df))) {
      f_adt_mye[ok] <- (adt_clr_df[['CLR_CD14.1']][ix[ok]] >= as.numeric(qc_cfg$adt_gse314596$myeloid_doublet$cd14_min_clr)) &
                       (adt_clr_df[['CLR_ITGAM.1']][ix[ok]] >= as.numeric(qc_cfg$adt_gse314596$myeloid_doublet$itgam_min_clr))
    }
  }

  out_df <- data.frame(
    barcode = cells_df$barcode,
    dataset = cells_df$dataset,
    sample_batch = cells_df$sample_batch,
    old_cluster = cells_df$new_cluster,
    recomputed_percent_mt = mt_pct,
    rule_mt_exceed = f_mt,
    rule_scrublet_high = f_scrub,
    stringsAsFactors = FALSE
  )
  for (nm in names(het_flags)) out_df[[paste0('rule_', nm)]] <- het_flags[[nm]]
  out_df$rule_adt_cd4_dominant <- f_adt_cd4
  out_df$rule_adt_b_doublet <- f_adt_b
  out_df$rule_adt_myeloid_doublet <- f_adt_mye
  rule_cols <- grep('^rule_', colnames(out_df), value = TRUE)
  out_df$any_exclude <- rowSums(out_df[, rule_cols, drop = FALSE]) > 0
  list(flags = out_df, rule_cols = rule_cols, n_mt_genes = length(mt_genes))
}

if (phase == 'preflight') {
  check(!file.exists('R_preflight.json'), 'no_duplicate_R_preflight')
  step('SYNTHETIC_PREFLIGHT_ONLY')
  set.seed(seed)
  n_cells <- 420L
  n_genes <- 3600L
  gnames <- c('MT-ND1', 'MT-CO1', 'RPS12', 'RPL13', 'HBB', 'HBA1', 'IGHG1', 'MS4A1', 'CD79A',
              'LYZ', 'S100A8', 'HSPA1A', 'FOS', 'XIST', 'MALAT1', 'CD44', 'TCF7', 'GZMK', 'PRF1',
              paste0('SYNG', seq_len(n_genes - 19L)))
  cnames <- paste0('SYNC_', seq_len(n_cells))
  m <- matrix(rpois(n_genes * n_cells, lambda = 1.2), nrow = n_genes, dimnames = list(gnames, cnames))
  for (k in 1:3) {
    rows_k <- (20L + (k - 1L) * 120L):(20L + k * 120L - 1L)
    cols_k <- ((k - 1L) * 140L + 1L):(k * 140L)
    m[rows_k, cols_k] <- m[rows_k, cols_k] + 6L
  }
  m['CD44', 1:280] <- m['CD44', 1:280] + 5L
  m <- Matrix(m, sparse = TRUE)
  ds <- c(rep('GSE314596', 210L), rep('GSE198750', 210L))
  sb <- c(rep('GSE314596_S1', 100L), rep('GSE314596_S2', 100L), rep('GSE314596_TINY', 10L),
          rep('GSE198750_S1', 105L), rep('GSE198750_S2', 105L))
  bc_n <- ave(seq_along(sb), sb, FUN = length)
  hb <- ifelse(bc_n >= 20L, sb, paste0(ds, '_lt20_pooled'))
  syn_cells <- data.frame(
    barcode = cnames, dataset = ds, sample_batch = sb, harmony_batch_pooled20 = hb,
    new_cluster = rep(c('LUO_V1_C7', 'LUO_V1_C1', 'LUO_V1_C8'), each = 140L),
    scrublet_high_gt_0_2 = FALSE, stringsAsFactors = FALSE, row.names = cnames
  )
  adt_names <- c('CD45RA', 'CD45RO', 'CCR7.1', 'CD4.1', 'CD8A.1', 'CD19.1', 'MS4A1.1', 'CD14.1', 'ITGAM.1',
                 'Mouse.IgG1', paste0('SYNP', 1:25))
  adt_m <- Matrix(matrix(rpois(length(adt_names) * 210L, lambda = 8), nrow = length(adt_names),
                         dimnames = list(adt_names, cnames[1:210])), sparse = TRUE)
  bio_p <- setdiff(adt_names, 'Mouse.IgG1')
  den <- exp(Matrix::colSums(log1p(adt_m[bio_p, , drop = FALSE])) / length(bio_p))
  adt_clr <- Matrix(log1p(sweep(as.matrix(adt_m[bio_p, , drop = FALSE]), 2, den, '/')), sparse = TRUE)
  adt_df <- data.frame(barcode = cnames[1:210], ADT_UMI = Matrix::colSums(adt_m),
                       t(as.matrix(adt_clr[c('CD4.1', 'CD8A.1', 'CD19.1', 'MS4A1.1', 'CD14.1', 'ITGAM.1'), ])),
                       check.names = FALSE)
  colnames(adt_df)[-(1:2)] <- paste0('CLR_', colnames(adt_df)[-(1:2)])

  qres <- eval_qc_rules(m, syn_cells, adt_df, cfg$qc)
  masked <- get_masked_genes(rownames(m), cfg$mask)
  allowed <- setdiff(rownames(m), masked)
  check(all(c('MT-ND1', 'HBB', 'IGHG1', 'HSPA1A', 'FOS', 'XIST', 'MALAT1') %in% masked), 'synthetic_mask_hits')
  check('CD44' %in% allowed, 'CD44_not_masked')
  hv_xds3000 <- select_hvgs(m, ds, 'dataset_masked', 3000L, allowed, 200L)
  hv_xds2000 <- select_hvgs(m, ds, 'dataset_masked', 2000L, allowed, 200L)

  tmp_so <- CreateSeuratObject(counts = m, meta.data = syn_cells, min.cells = 0, min.features = 0)
  tmp_so <- NormalizeData(tmp_so, normalization.method = 'LogNormalize', scale.factor = 10000, verbose = FALSE)
  norm_m <- GetAssayData(tmp_so, assay = 'RNA', layer = 'data')
  check(abs(norm_m[1, 1] - log1p(m[1, 1] / sum(m[, 1]) * 10000)) < 1e-8, 'synthetic_LogNormalize_exact')

  arm_so <- run_harmony_arm(m, norm_m, syn_cells, hv_xds2000, 'harmony_batch_pooled20', 'SYN_A3', cfg$upstream, seed)
  fwrite(data.frame(barcode = colnames(arm_so), Embeddings(arm_so, 'arm_harmony')), 'synthetic_harmony.csv')

  wnn_so <- run_wnn(
    m[, 1:210, drop = FALSE],
    Embeddings(arm_so, 'arm_harmony')[1:210, , drop = FALSE],
    adt_m[bio_p, , drop = FALSE],
    adt_clr,
    syn_cells[1:210, , drop = FALSE],
    cfg$wnn, seed
  )
  check(all(c('RNA.weight', 'ADT.weight', 'wnn_cluster') %in% colnames(wnn_so@meta.data)), 'synthetic_WNN_weights_present')
  record_env('preflight')
  write_json(list(
    status = 'PASS',
    synthetic_only = TRUE,
    real_rds_read = FALSE,
    n_synthetic_cells = n_cells,
    n_masked_in_synthetic = length(masked),
    wnn_clusters = length(unique(wnn_so$wnn_cluster)),
    python = py$python_env_info
  ), 'R_preflight.json', pretty = TRUE, auto_unbox = TRUE)
  quit(status = 0)
}

check(phase == 'compute', 'compute_phase')
pre <- fromJSON('preflight.json')
check(pre$status == 'PREFLIGHT_PASS', 'preflight_passed')
for (nm in names(pre$hashes)) {
  check(digest(file = nm, algo = 'sha256') == pre$hashes[[nm]], paste('hash_match', nm))
}
check(!file.exists('science_started.json'), 'no_duplicate_science_start')

src_sha_pre <- digest(file = cfg$source, algo = 'sha256')
adt_sha_pre <- digest(file = cfg$adt_cache, algo = 'sha256')
tcell_md5_pre <- digest(file = cfg$tcell_parent, algo = 'md5')
tcsv_md5_pre <- digest(file = cfg$tcell_reviewed_csv, algo = 'md5')
check(src_sha_pre == cfg$source_sha256, 'luo_upstream_rds_sha_pre')
check(adt_sha_pre == cfg$adt_cache_sha256, 'adt_cache_rds_sha_pre')
check(tcell_md5_pre == cfg$tcell_parent_md5, 'tcell_parent_rds_md5_pre')
check(tcsv_md5_pre == cfg$tcell_reviewed_md5, 'tcell_reviewed_csv_md5_pre')

write_json(list(time = as.character(Sys.time()), source_sha_pre = src_sha_pre, adt_sha_pre = adt_sha_pre, tcell_md5_pre = tcell_md5_pre),
           'science_started.json', pretty = TRUE, auto_unbox = TRUE)

# ==============================================================================
# STAGE 1: Read CD8 parent + GSE314596 ADT cache -> Route C protein export + B1/B2 QC
# ==============================================================================
step('READ_CD8_AND_ADT_ONCE')
cd8_parent <- readRDS(cfg$source)
cells <- fread('inputs/cells.csv', data.table = FALSE)
check(ncol(cd8_parent) == 16323L && nrow(cd8_parent[['RNA']]) == 13777L, 'cd8_parent_dims')
check(identical(colnames(cd8_parent), cells$barcode), 'cd8_barcode_order')
rownames(cells) <- cells$barcode

counts <- GetAssayData(cd8_parent, assay = 'RNA', layer = 'counts')
norm_data <- GetAssayData(cd8_parent, assay = 'RNA', layer = 'data')
counts_sha <- digest(counts, algo = 'sha256')

# Export A0_BASE coordinates & key RNA markers across all 16,323 cells
a0_pca <- Embeddings(cd8_parent, 'luo_pca')[, 1:30, drop = FALSE]
a0_harm <- Embeddings(cd8_parent, 'luo_harmony')[, 1:30, drop = FALSE]
a0_umap <- Embeddings(cd8_parent, 'luo_umap')
write_gz(data.frame(barcode = rownames(a0_pca), a0_pca, check.names = FALSE), 'A0_BASE_pca.csv.gz')
write_gz(data.frame(barcode = rownames(a0_harm), a0_harm, check.names = FALSE), 'A0_BASE_harmony.csv.gz')
write_gz(data.frame(barcode = rownames(a0_umap), UMAP_1 = a0_umap[, 1], UMAP_2 = a0_umap[, 2]), 'A0_BASE_existing_umap_d03.csv.gz')

key_rna <- intersect(unlist(cfg$key_rna), rownames(norm_data))
fwrite(data.frame(gene = unlist(cfg$key_rna), present_in_13777 = unlist(cfg$key_rna) %in% rownames(norm_data),
                  in_A0_HVG = unlist(cfg$key_rna) %in% VariableFeatures(cd8_parent)), 'key_rna_coverage.csv')
write_gz(data.frame(barcode = colnames(norm_data), t(as.matrix(norm_data[key_rna, , drop = FALSE])), check.names = FALSE),
         'cd8_key_rna_lognorm.csv.gz')
rm(cd8_parent); gc()

step('EXTRACT_GSE314596_ADT_270')
adt_raw_obj <- readRDS(cfg$adt_cache)
check(adt_raw_obj$source_sha256 == cfg$adt_source_sha256, 'adt_cache_internal_source_sha')
adt_counts_all <- adt_raw_obj$assays$ADT$counts
adt_data_all <- adt_raw_obj$assays$ADT$data
gse_ix <- which(cells$dataset == 'GSE314596')
gse_barcodes <- cells$barcode[gse_ix]
gse_src_keys <- sub('^atlas_GSE314596_', '', gse_barcodes)
m_adt <- match(gse_src_keys, colnames(adt_counts_all))
check(!anyNA(m_adt) && length(m_adt) == 13330L, 'all_13330_GSE314596_CD8_matched_in_ADT')

adt_panel <- rownames(adt_counts_all)
iso_feats <- unlist(cfg$isotypes)
bio_feats <- setdiff(adt_panel, iso_feats)
check(length(bio_feats) == 270L, '270_nonisotype_ADT_features')

adt_sub_counts <- adt_counts_all[, m_adt, drop = FALSE]
colnames(adt_sub_counts) <- gse_barcodes
adt_umi <- Matrix::colSums(adt_sub_counts)
denom_270 <- exp(Matrix::colSums(log1p(adt_sub_counts[bio_feats, , drop = FALSE])) / length(bio_feats))
denom_279 <- exp(Matrix::colSums(log1p(adt_sub_counts)) / nrow(adt_sub_counts))
adt_bio_clr_mat <- log1p(sweep(as.matrix(adt_sub_counts[bio_feats, , drop = FALSE]), 2, denom_270, '/'))
orig_279_check <- log1p(sweep(as.matrix(adt_sub_counts[bio_feats[1:10], , drop = FALSE]), 2, denom_279, '/'))
orig_err <- max(abs(orig_279_check - as.matrix(adt_data_all[bio_feats[1:10], m_adt, drop = FALSE])))
check(orig_err < 1e-10, 'ADT_CLR_reconstruction_verified')
rm(adt_raw_obj, adt_counts_all, adt_data_all); gc()

sel_prots <- intersect(unlist(cfg$proteins), bio_feats)
fwrite(data.frame(protein = unlist(cfg$proteins), present = unlist(cfg$proteins) %in% bio_feats), 'adt_protein_coverage.csv')
adt_export_df <- data.frame(barcode = gse_barcodes, ADT_UMI = as.numeric(adt_umi), check.names = FALSE, stringsAsFactors = FALSE)
for (p in sel_prots) {
  adt_export_df[[paste0('CLR_', p)]] <- as.numeric(adt_bio_clr_mat[p, ])
}
write_gz(adt_export_df, 'gse314596_cd8_adt_clr.csv.gz')

step('EVALUATE_B1_B2_FROZEN_QC')
qc_res <- eval_qc_rules(counts, cells, adt_export_df, cfg$qc)
qc_flags <- qc_res$flags
rule_cols <- qc_res$rule_cols
write_gz(qc_flags, 'cd8_qc_flags.csv.gz')

rule_summary <- rbindlist(lapply(c(rule_cols, 'any_exclude'), function(rc) {
  v <- qc_flags[[rc]]
  data.table(rule = rc, n_flagged = sum(v), fraction_total = mean(v),
             n_gse314596 = sum(v & qc_flags$dataset == 'GSE314596'),
             n_other = sum(v & qc_flags$dataset != 'GSE314596'))
}))
fwrite(rule_summary, 'qc_rule_summary.csv')
fwrite(as.data.table(qc_flags)[, .(n_total = .N, n_excluded = sum(any_exclude), frac_excluded = mean(any_exclude)), by = .(old_cluster, dataset)],
       'qc_exclusion_by_old_cluster_dataset.csv')

max_single_rule <- max(rule_summary[rule != 'any_exclude', fraction_total])
total_excl_frac <- rule_summary[rule == 'any_exclude', fraction_total]
cat('QC_MAX_SINGLE_RULE:', max_single_rule, 'QC_TOTAL_EXCL:', total_excl_frac, '\n')
check(max_single_rule <= as.numeric(cfg$qc$single_rule_pause), 'QC_single_rule_within_5pct_cap')
check(total_excl_frac <= as.numeric(cfg$qc$total_removal_cap), 'QC_total_within_10pct_cap')

clean_ix <- which(!qc_flags$any_exclude)
clean_cells <- cells[clean_ix, , drop = FALSE]
# Re-verify <20-cell batch pooling after QC removal so no <20 batch remains in pooled20 arms
bc_after <- ave(seq_len(nrow(clean_cells)), clean_cells$sample_batch, FUN = length)
clean_cells$harmony_batch_pooled20 <- ifelse(bc_after >= 20L, clean_cells$sample_batch, paste0(clean_cells$dataset, '_lt20_pooled'))
rownames(clean_cells) <- clean_cells$barcode
clean_counts <- counts[, clean_ix, drop = FALSE]
clean_norm <- norm_data[, clean_ix, drop = FALSE]
fwrite(clean_cells, 'clean_cd8_cells.csv')

# ==============================================================================
# STAGE 2: Route B Controlled CD8 Upstream Arms (A1, A2, A3, A4)
# ==============================================================================
masked_genes <- get_masked_genes(rownames(clean_counts), cfg$mask)
allowed_genes <- setdiff(rownames(clean_counts), masked_genes)
fwrite(data.frame(gene = masked_genes), 'masked_genes_in_13777.csv')

rna_harm_for_wnn <- NULL
arm_labels_df <- data.frame(barcode = clean_cells$barcode, old_cluster = clean_cells$new_cluster, stringsAsFactors = FALSE)
micro_qc_rows <- list()

for (arm_name in names(cfg$arms)) {
  acfg <- cfg$arms[[arm_name]]
  hv <- select_hvgs(clean_counts, clean_cells$dataset, acfg$hvg, acfg$n, allowed_genes, cfg$xds_min_cells)
  fwrite(data.frame(rank = seq_along(hv), gene = hv, in_key_rna = hv %in% key_rna), paste0(arm_name, '_HVGs.csv'))
  arm_obj <- run_harmony_arm(clean_counts, clean_norm, clean_cells, hv, acfg$batch_col, arm_name, cfg$upstream, seed)
  pc_emb <- Embeddings(arm_obj, 'arm_pca')
  hm_emb <- Embeddings(arm_obj, 'arm_harmony')
  write_gz(data.frame(barcode = rownames(pc_emb), pc_emb, check.names = FALSE), paste0(arm_name, '_pca.csv.gz'))
  write_gz(data.frame(barcode = rownames(hm_emb), hm_emb, check.names = FALSE), paste0(arm_name, '_harmony.csv.gz'))

  load <- Loadings(arm_obj, 'arm_pca')
  tops <- rbindlist(lapply(1:10, function(k) {
    ii <- order(abs(load[, k]), decreasing = TRUE)[1:20]
    data.table(arm = arm_name, PC = k, gene = rownames(load)[ii], loading = as.numeric(load[ii, k]))
  }))
  fwrite(tops, paste0(arm_name, '_PC_top20_loadings.csv'))

  arm_labels_df[[paste0(arm_name, '_r0p6')]] <- arm_obj$cluster_r0p6
  arm_labels_df[[paste0(arm_name, '_r2p0')]] <- arm_obj$cluster_r2p0

  # B6 micro-cluster residual QC check (descriptive audit at r=2.0)
  mc_vec <- arm_obj$cluster_r2p0
  mt_clean <- qc_flags$recomputed_percent_mt[clean_ix]
  for (mc in sort(unique(mc_vec))) {
    idx_m <- which(mc_vec == mc)
    micro_qc_rows[[paste(arm_name, mc)]] <- data.table(
      arm = arm_name, micro_cluster = mc, n = length(idx_m),
      median_nFeature = median(clean_cells$nFeature_RNA[idx_m]),
      median_percent_mt = median(mt_clean[idx_m]),
      top_old_cluster = names(sort(table(clean_cells$new_cluster[idx_m]), decreasing = TRUE))[1]
    )
  }

  if (arm_name == cfg$wnn$rna_arm) {
    gse_clean_barcodes <- clean_cells$barcode[clean_cells$dataset == 'GSE314596']
    rna_harm_for_wnn <- hm_emb[gse_clean_barcodes, , drop = FALSE]
  }
  rm(arm_obj, pc_emb, hm_emb); gc()
}
write_gz(arm_labels_df, 'clean_cd8_arm_clusters.csv.gz')
fwrite(rbindlist(micro_qc_rows), 'micro_cluster_r2p0_audit.csv')

# ==============================================================================
# STAGE 3: Route C Multi-modal RNA + 270-ADT Seurat WNN on clean GSE314596 CD8
# ==============================================================================
check(!is.null(rna_harm_for_wnn), 'rna_harm_for_wnn_ready')
gse_clean_ix <- which(clean_cells$dataset == 'GSE314596')
gse_clean_bc <- clean_cells$barcode[gse_clean_ix]
adt_clean_cnt <- adt_sub_counts[bio_feats, gse_clean_bc, drop = FALSE]
adt_clean_clr <- Matrix(adt_bio_clr_mat[bio_feats, gse_clean_bc, drop = FALSE], sparse = TRUE)
wnn_meta <- clean_cells[gse_clean_ix, , drop = FALSE]

wnn_obj <- run_wnn(
  clean_counts[, gse_clean_ix, drop = FALSE],
  rna_harm_for_wnn,
  adt_clean_cnt,
  adt_clean_clr,
  wnn_meta,
  cfg$wnn,
  seed
)
adt_harm_emb <- Embeddings(wnn_obj, 'adt_harmony')
write_gz(data.frame(barcode = rownames(adt_harm_emb), adt_harm_emb, check.names = FALSE), 'WNN_adt_harmony.csv.gz')
u01 <- Embeddings(wnn_obj, 'wnn_umap_d01')
u03 <- Embeddings(wnn_obj, 'wnn_umap_d03')
wnn_out <- data.frame(
  barcode = colnames(wnn_obj),
  sample_batch = wnn_obj$sample_batch,
  old_cluster = wnn_obj$new_cluster,
  wnn_cluster = wnn_obj$wnn_cluster,
  RNA_weight = as.numeric(wnn_obj$RNA.weight),
  ADT_weight = as.numeric(wnn_obj$ADT.weight),
  WNN_UMAP_d01_1 = as.numeric(u01[, 1]),
  WNN_UMAP_d01_2 = as.numeric(u01[, 2]),
  WNN_UMAP_d03_1 = as.numeric(u03[, 1]),
  WNN_UMAP_d03_2 = as.numeric(u03[, 2]),
  stringsAsFactors = FALSE
)
write_gz(wnn_out, 'gse314596_wnn_results.csv.gz')
rm(wnn_obj, adt_sub_counts, adt_bio_clr_mat, adt_clean_cnt, adt_clean_clr, counts, norm_data, clean_counts, clean_norm); gc()

# ==============================================================================
# STAGE 4: Route A Parent Unified T-cell Map + Inherited CD8 Coordinates
# ==============================================================================
step('ROUTE_A_PARENT_TCELL_MAP')
t_obj <- readRDS(cfg$tcell_parent)
DefaultAssay(t_obj) <- 'RNA'
if (inherits(t_obj[['RNA']], 'Assay5') && length(Layers(t_obj, assay = 'RNA')) > 1) {
  t_obj <- JoinLayers(t_obj, assay = 'RNA')
}
t_rev <- fread(cfg$tcell_reviewed_csv, data.table = FALSE)
bc_candidates <- unique(c('barcode', 'cell_id', 'cell', 'V1', colnames(t_rev)))
bc_col <- NULL
for (cc in bc_candidates) {
  if (cc %in% colnames(t_rev) && setequal(colnames(t_obj), as.character(t_rev[[cc]]))) {
    bc_col <- cc
    break
  }
}
check(!is.null(bc_col) && ncol(t_obj) == nrow(t_rev), 'tcell_reviewed_alignment')
t_rev <- t_rev[match(colnames(t_obj), as.character(t_rev[[bc_col]])), , drop = FALSE]

# Export original frozen parent T UMAP + full context for direct reference
u_reds <- grep('umap', Reductions(t_obj), ignore.case = TRUE, value = TRUE)
if (length(u_reds) > 0) {
  ur <- if ('umap' %in% u_reds) 'umap' else u_reds[1]
  tu_orig <- Embeddings(t_obj, ur)
  write_gz(data.frame(
    barcode = rownames(tu_orig),
    UMAP_1 = as.numeric(tu_orig[, 1]),
    UMAP_2 = as.numeric(tu_orig[, 2]),
    reduction_name = ur,
    dataset = as.character(t_obj$dataset),
    t_lineage_reviewed = if ('t_lineage_reviewed' %in% colnames(t_rev)) as.character(t_rev$t_lineage_reviewed) else NA_character_,
    t_subtype_reviewed = if ('t_subtype_reviewed' %in% colnames(t_rev)) as.character(t_rev$t_subtype_reviewed) else NA_character_,
    keep_for_subtype_analysis = if ('keep_for_subtype_analysis' %in% colnames(t_rev)) as.logical(t_rev$keep_for_subtype_analysis) else TRUE,
    is_all_cd8 = rownames(tu_orig) %in% cells$barcode,
    is_clean_cd8 = rownames(tu_orig) %in% clean_cells$barcode,
    stringsAsFactors = FALSE
  ), 'TMAP_original_frozen_umap.csv.gz')
}

t_cnt <- GetAssayData(t_obj, assay = 'RNA', layer = 'counts')
t_mt_genes <- grep('^MT-', rownames(t_cnt), value = TRUE)
t_mt_pct <- if (length(t_mt_genes) > 0) as.numeric(Matrix::colSums(t_cnt[t_mt_genes, , drop = FALSE]) / Matrix::colSums(t_cnt) * 100) else rep(0, ncol(t_cnt))
t_ds <- as.character(t_obj$dataset)
t_sb <- as.character(t_obj$sample_batch)
t_mt_lim <- ifelse(t_ds == 'GSE314596', as.numeric(cfg$qc$percent_mt_max$GSE314596), as.numeric(cfg$qc$percent_mt_max$default))

keep_rev_col <- if ('keep_for_subtype_analysis' %in% colnames(t_rev)) as.logical(t_rev$keep_for_subtype_analysis) else rep(TRUE, nrow(t_rev))
keep_rev_col[is.na(keep_rev_col)] <- FALSE
cd8_excl_bc <- qc_flags$barcode[qc_flags$any_exclude]
t_keep <- ((keep_rev_col & (t_mt_pct < t_mt_lim)) | (colnames(t_obj) %in% clean_cells$barcode)) & !(colnames(t_obj) %in% cd8_excl_bc)

t_sub_cnt <- t_cnt[, t_keep, drop = FALSE]
t_sub_meta <- data.frame(
  barcode = colnames(t_sub_cnt),
  dataset = t_ds[t_keep],
  sample_batch = t_sb[t_keep],
  t_lineage_reviewed = if ('t_lineage_reviewed' %in% colnames(t_rev)) as.character(t_rev$t_lineage_reviewed[t_keep]) else as.character(t_obj$final_major_lineage[t_keep]),
  t_subtype_reviewed = if ('t_subtype_reviewed' %in% colnames(t_rev)) as.character(t_rev$t_subtype_reviewed[t_keep]) else as.character(t_obj$subtype_auto[t_keep]),
  is_clean_cd8 = colnames(t_sub_cnt) %in% clean_cells$barcode,
  stringsAsFactors = FALSE,
  row.names = colnames(t_sub_cnt)
)
t_bc_n <- ave(seq_len(nrow(t_sub_meta)), t_sub_meta$sample_batch, FUN = length)
t_sub_meta$harmony_batch_pooled20 <- ifelse(t_bc_n >= 20L, t_sub_meta$sample_batch, paste0(t_sub_meta$dataset, '_lt20_pooled'))
check(all(clean_cells$barcode %in% t_sub_meta$barcode), 'all_clean_cd8_present_in_parent_T_map')
rm(t_obj, t_cnt); gc()

t_allowed <- setdiff(rownames(t_sub_cnt), get_masked_genes(rownames(t_sub_cnt), cfg$mask))
t_hvgs <- select_hvgs(t_sub_cnt, t_sub_meta$dataset, cfg$tmap$hvg, cfg$tmap$n, t_allowed, cfg$xds_min_cells)
fwrite(data.frame(rank = seq_along(t_hvgs), gene = t_hvgs), 'TMAP_HVGs.csv')

t_tmp <- CreateSeuratObject(counts = t_sub_cnt, meta.data = t_sub_meta, min.cells = 0, min.features = 0)
t_tmp <- NormalizeData(t_tmp, normalization.method = 'LogNormalize', scale.factor = 10000, verbose = FALSE)
t_norm <- GetAssayData(t_tmp, assay = 'RNA', layer = 'data')
rm(t_tmp); gc()

tmap_up_cfg <- cfg$upstream
tmap_up_cfg$resolutions <- list(cfg$tmap$resolution)
tmap_obj <- run_harmony_arm(t_sub_cnt, t_norm, t_sub_meta, t_hvgs, cfg$tmap$batch_col, 'TMAP', tmap_up_cfg, seed)
tmap_hm <- Embeddings(tmap_obj, 'arm_harmony')
t_sub_meta$tmap_cluster <- tmap_obj$cluster_r0p8
write_gz(t_sub_meta, 'TMAP_context.csv.gz')
write_gz(data.frame(barcode = rownames(tmap_hm), tmap_hm, check.names = FALSE), 'TMAP_harmony.csv.gz')
rm(tmap_obj, t_sub_cnt, t_norm, tmap_hm); gc()

# ==============================================================================
# Integrity check on all source files after run
# ==============================================================================
check(digest(file = cfg$source, algo = 'sha256') == src_sha_pre, 'luo_upstream_rds_unchanged_post')
check(digest(file = cfg$adt_cache, algo = 'sha256') == adt_sha_pre, 'adt_cache_rds_unchanged_post')
check(digest(file = cfg$tcell_parent, algo = 'md5') == tcell_md5_pre, 'tcell_parent_rds_unchanged_post')
check(digest(file = cfg$tcell_reviewed_csv, algo = 'md5') == tcsv_md5_pre, 'tcell_reviewed_csv_unchanged_post')

record_env('compute')
write_json(list(
  status = 'R_UPSTREAM_COMPLETE',
  total_input_cd8 = nrow(cells),
  clean_cd8 = nrow(clean_cells),
  excluded_cd8 = nrow(cells) - nrow(clean_cells),
  excluded_fraction = total_excl_frac,
  max_single_qc_rule_fraction = max_single_rule,
  gse314596_wnn_cells = length(gse_clean_bc),
  parent_tmap_cells = nrow(t_sub_meta),
  cd8_counts_sha256 = counts_sha,
  source_files_unchanged = TRUE,
  time = as.character(Sys.time())
), 'r_upstream_complete.json', pretty = TRUE, auto_unbox = TRUE)
step('R_UPSTREAM_COMPLETE')

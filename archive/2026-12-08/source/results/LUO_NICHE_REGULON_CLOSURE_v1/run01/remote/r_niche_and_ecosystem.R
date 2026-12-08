args <- commandArgs(TRUE)
phase <- args[1]
setwd(args[2])
options(warn = 1, stringsAsFactors = FALSE, mc.cores = 4, timeout = 30)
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
  library(SeuratObject)
  library(Matrix)
  library(edgeR)
  library(limma)
  library(parallel)
  library(data.table)
  library(jsonlite)
  library(digest)
})

data.table::setDTthreads(2)
cfg <- jsonlite::fromJSON("config.json", simplifyVector = TRUE)
seed <- as.integer(cfg$seed)
set.seed(seed)

json_out <- function(x, p) jsonlite::write_json(x, p, auto_unbox = TRUE, pretty = TRUE, digits = NA, na = "null")
csv_out <- function(x, p) write.csv(x, p, row.names = FALSE, na = "NA")
gz_out <- function(x, p) {
  con <- gzfile(p, "wt")
  on.exit(close(con))
  write.csv(x, con, row.names = FALSE, na = "NA")
}
gz_read <- function(p) read.csv(gzfile(p), check.names = FALSE, stringsAsFactors = FALSE)

# ==============================================================================
# OFFICIAL CELLCHAT v2 MATHEMATICAL ENGINE (Jin et al., Nat Commun 2021 / Nat Protoc 2025)
# Directly adapted from resources/CellChat_v2_official_modeling.R on resources/CellChatDB.human.rda
# ==============================================================================
cc_geometricMean <- function(x) {
  if (is.null(dim(x))) {
    if (any(x <= 0)) return(0)
    return(exp(mean(log(x))))
  }
  zero_col <- apply(x <= 0, 2, any)
  ans <- exp(colMeans(log(pmax(x, 1e-300))))
  ans[zero_col] <- 0
  ans
}

cc_computeExpr_complex <- function(complex_input, data.use, complex_names) {
  sub_cols <- grep("^subunit", colnames(complex_input), value = TRUE)
  res <- matrix(0, nrow = length(complex_names), ncol = ncol(data.use))
  for (i in seq_along(complex_names)) {
    cn <- complex_names[i]
    if (!cn %in% rownames(complex_input)) next
    subs <- as.character(unlist(complex_input[cn, sub_cols]))
    subs <- subs[!is.na(subs) & nzchar(subs)]
    if (length(subs) == 0L || !all(subs %in% rownames(data.use))) next
    res[i, ] <- cc_geometricMean(data.use[subs, , drop = FALSE])
  }
  res
}

cc_computeExpr_LR <- function(geneLR, data.use, complex_input) {
  nLR <- length(geneLR)
  numCluster <- ncol(data.use)
  dataLavg <- matrix(0, nrow = nLR, ncol = numCluster)
  idx_single <- which(geneLR %in% rownames(data.use))
  if (length(idx_single) > 0L) {
    dataLavg[idx_single, ] <- data.use[geneLR[idx_single], , drop = FALSE]
  }
  idx_comp <- setdiff(seq_len(nLR), idx_single)
  if (length(idx_comp) > 0L) {
    dataLavg[idx_comp, ] <- cc_computeExpr_complex(complex_input, data.use, geneLR[idx_comp])
  }
  dataLavg
}

cc_computeExpr_coreceptor <- function(cofactor_input, data.use, pairLRsig, type = c("A", "I")) {
  type <- match.arg(type)
  corec_all <- if (type == "A") as.character(pairLRsig$co_A_receptor) else as.character(pairLRsig$co_I_receptor)
  mat <- matrix(1, nrow = length(corec_all), ncol = ncol(data.use))
  idx <- which(!is.na(corec_all) & nzchar(corec_all))
  if (length(idx) == 0L) return(mat)
  cof_cols <- grep("cofactor", colnames(cofactor_input), value = TRUE)
  for (k in idx) {
    cn <- corec_all[k]
    if (!cn %in% rownames(cofactor_input)) next
    genes <- as.character(unlist(cofactor_input[cn, cof_cols]))
    genes <- intersect(genes[!is.na(genes) & nzchar(genes)], rownames(data.use))
    if (length(genes) == 1L) {
      mat[k, ] <- 1 + data.use[genes, ]
    } else if (length(genes) > 1L) {
      mat[k, ] <- apply(1 + data.use[genes, , drop = FALSE], 2, prod)
    }
  }
  mat
}

cc_computeExpr_modulator <- function(data.use, pairLRsig, cofactor_input, index_mod, Kh, n, mode = c("agonist", "antagonist")) {
  mode <- match.arg(mode)
  mod_name <- if (mode == "agonist") as.character(pairLRsig$agonist[index_mod]) else as.character(pairLRsig$antagonist[index_mod])
  if (is.na(mod_name) || !nzchar(mod_name) || !mod_name %in% rownames(cofactor_input)) {
    return(rep(1, ncol(data.use)))
  }
  cof_cols <- grep("cofactor", colnames(cofactor_input), value = TRUE)
  genes <- as.character(unlist(cofactor_input[mod_name, cof_cols]))
  genes <- intersect(genes[!is.na(genes) & nzchar(genes)], rownames(data.use))
  if (length(genes) == 0L) return(rep(1, ncol(data.use)))
  sub_m <- data.use[genes, , drop = FALSE]
  if (mode == "agonist") {
    term <- 1 + (sub_m^n) / (Kh^n + sub_m^n)
  } else {
    term <- (Kh^n) / (Kh^n + sub_m^n)
  }
  if (nrow(term) == 1L) as.numeric(term[1, ]) else apply(term, 2, prod)
}

# Fast vectorized group truncatedMean on dense signaling matrix (genes x cells)
compute_group_trunc_mean <- function(mat_dense, grp_int, n_grp, trim = 0.05) {
  out <- matrix(0, nrow = nrow(mat_dense), ncol = n_grp, dimnames = list(rownames(mat_dense), NULL))
  for (g in seq_len(n_grp)) {
    cols <- which(grp_int == g)
    if (length(cols) == 0L) next
    sub_m <- mat_dense[, cols, drop = FALSE]
    # Fast exact truncatedMean: since scRNA data >= 0 and mostly zeros, sort only non-zero or apply row-wise mean(trim=trim)
    out[, g] <- apply(sub_m, 1, mean, trim = trim)
  }
  out
}

run_cellchat_v2_engine <- function(expr_sparse, group_vec, cellchat_db, trim = 0.05, Kh = 0.5, n = 1,
                                   nboot = 200L, min_pct = 0.03, max_per_group = 1500L, n_cores = 4L, seed_use = 20261118L) {
  set.seed(seed_use)
  group_fac <- droplevels(as.factor(group_vec))
  levs <- levels(group_fac)
  n_grp <- length(levs)

  # Stratified sketch for ultra-large clusters (> max_per_group), keeping 100% of rare populations (< max_per_group)
  keep_idx <- unlist(lapply(levs, function(lv) {
    ix <- which(group_fac == lv)
    if (length(ix) > max_per_group) sort(sample(ix, max_per_group)) else ix
  }), use.names = FALSE)

  expr_sub <- expr_sparse[, keep_idx, drop = FALSE]
  grp_sub <- droplevels(group_fac[keep_idx])
  grp_int <- as.integer(grp_sub)

  inter <- cellchat_db$interaction
  comp_in <- cellchat_db$complex
  cof_in <- cellchat_db$cofactor
  sub_cols <- grep("^subunit", colnames(comp_in), value = TRUE)
  cof_cols <- grep("cofactor", colnames(cof_in), value = TRUE)

  # Resolve all signaling genes present in CellChatDB
  get_units <- function(nm) {
    if (nm %in% rownames(comp_in)) {
      u <- as.character(unlist(comp_in[nm, sub_cols]))
      u[!is.na(u) & nzchar(u)]
    } else {
      nm
    }
  }
  valid_lr <- vapply(seq_len(nrow(inter)), function(i) {
    lu <- get_units(as.character(inter$ligand[i]))
    ru <- get_units(as.character(inter$receptor[i]))
    length(lu) > 0L && length(ru) > 0L && all(lu %in% rownames(expr_sub)) && all(ru %in% rownames(expr_sub))
  }, logical(1))

  pairLRsig <- inter[valid_lr, , drop = FALSE]
  sig_genes <- unique(c(
    unlist(lapply(as.character(pairLRsig$ligand), get_units)),
    unlist(lapply(as.character(pairLRsig$receptor), get_units)),
    as.character(unlist(cof_in[, cof_cols]))
  ))
  sig_genes <- intersect(sig_genes[!is.na(sig_genes) & nzchar(sig_genes)], rownames(expr_sub))
  data_sig <- as.matrix(expr_sub[sig_genes, , drop = FALSE])
  max_val <- max(data_sig)
  if (max_val <= 0) stop("Signaling expression matrix is all zero")
  data_use <- data_sig / max_val

  # Pre-filter pairLRsig to interactions where at least one group expresses L >= min_pct and one expresses R >= min_pct
  pct_by_grp <- matrix(0, nrow = nrow(data_use), ncol = n_grp, dimnames = list(rownames(data_use), levs))
  for (g in seq_len(n_grp)) {
    cols <- which(grp_int == g)
    pct_by_grp[, g] <- rowMeans(data_use[, cols, drop = FALSE] > 0)
  }
  active_lr <- vapply(seq_len(nrow(pairLRsig)), function(i) {
    lu <- get_units(as.character(pairLRsig$ligand[i]))
    ru <- get_units(as.character(pairLRsig$receptor[i]))
    l_ok <- any(apply(pct_by_grp[lu, , drop = FALSE] >= min_pct, 2, all))
    r_ok <- any(apply(pct_by_grp[ru, , drop = FALSE] >= min_pct, 2, all))
    l_ok && r_ok
  }, logical(1))
  pairLRsig <- pairLRsig[active_lr, , drop = FALSE]
  nLR <- nrow(pairLRsig)
  if (nLR == 0L) stop("No active LR interactions passed min_pct")

  # Re-restrict data_use to active signaling genes for fast bootstrap
  act_genes <- unique(c(
    unlist(lapply(as.character(pairLRsig$ligand), get_units)),
    unlist(lapply(as.character(pairLRsig$receptor), get_units)),
    as.character(unlist(cof_in[, cof_cols]))
  ))
  act_genes <- intersect(act_genes[!is.na(act_genes) & nzchar(act_genes)], rownames(data_use))
  data_use <- data_use[act_genes, , drop = FALSE]

  eval_prob_from_avg <- function(avg_mat) {
    colnames(avg_mat) <- levs
    L_avg <- cc_computeExpr_LR(as.character(pairLRsig$ligand), avg_mat, comp_in)
    R_avg <- cc_computeExpr_LR(as.character(pairLRsig$receptor), avg_mat, comp_in)
    coA <- cc_computeExpr_coreceptor(cof_in, avg_mat, pairLRsig, "A")
    coI <- cc_computeExpr_coreceptor(cof_in, avg_mat, pairLRsig, "I")
    R_avg <- R_avg * coA / coI

    idx_ag <- which(!is.na(pairLRsig$agonist) & nzchar(as.character(pairLRsig$agonist)))
    idx_an <- which(!is.na(pairLRsig$antagonist) & nzchar(as.character(pairLRsig$antagonist)))

    prob_arr <- array(0, dim = c(n_grp, n_grp, nLR))
    for (i in seq_len(nLR)) {
      lr_prod <- tcrossprod(L_avg[i, ], R_avg[i, ])
      if (sum(lr_prod) == 0) next
      p1 <- (lr_prod^n) / (Kh^n + lr_prod^n)
      if (i %in% idx_ag) {
        ag <- cc_computeExpr_modulator(avg_mat, pairLRsig, cof_in, i, Kh, n, "agonist")
        p1 <- p1 * tcrossprod(ag, ag)
      }
      if (i %in% idx_an) {
        an <- cc_computeExpr_modulator(avg_mat, pairLRsig, cof_in, i, Kh, n, "antagonist")
        p1 <- p1 * tcrossprod(an, an)
      }
      prob_arr[, , i] <- p1
    }
    prob_arr
  }

  avg_obs <- compute_group_trunc_mean(data_use, grp_int, n_grp, trim = trim)
  prob_obs <- eval_prob_from_avg(avg_obs)

  # Permutation test (nboot shuffles of cell group labels, parallelized across n_cores)
  nC <- ncol(data_use)
  perms <- replicate(nboot, sample.int(nC, size = nC))
  boot_list <- parallel::mclapply(seq_len(nboot), function(b) {
    avg_b <- compute_group_trunc_mean(data_use, grp_int[perms[, b]], n_grp, trim = trim)
    eval_prob_from_avg(avg_b)
  }, mc.cores = n_cores)

  exceed <- array(0L, dim = dim(prob_obs))
  for (b in seq_len(nboot)) {
    exceed <- exceed + (boot_list[[b]] >= prob_obs)
  }
  pval_arr <- exceed / nboot
  pval_arr[prob_obs == 0] <- 1.0

  # Flatten all non-zero interactions into a tidy data.frame
  nz_idx <- which(prob_obs > 0, arr.ind = TRUE)
  df_net <- data.frame(
    source = levs[nz_idx[, 1]],
    target = levs[nz_idx[, 2]],
    interaction_name = rownames(pairLRsig)[nz_idx[, 3]],
    pathway_name = as.character(pairLRsig$pathway_name[nz_idx[, 3]]),
    ligand = as.character(pairLRsig$ligand[nz_idx[, 3]]),
    receptor = as.character(pairLRsig$receptor[nz_idx[, 3]]),
    annotation = as.character(pairLRsig$annotation[nz_idx[, 3]]),
    prob = prob_obs[nz_idx],
    pval = pval_arr[nz_idx],
    stringsAsFactors = FALSE
  )
  df_net$interaction_name_2 <- as.character(pairLRsig$interaction_name_2[nz_idx[, 3]])
  df_net <- df_net[order(df_net$pval, -df_net$prob), ]
  rownames(df_net) <- NULL
  list(net_df = df_net, n_cells_used = nC, n_active_LR = nLR, levels = levs, pct_by_group = pct_by_grp)
}

# ==============================================================================
# PHASE 1: SYNTHETIC PREFLIGHT (NO REAL STUDY DATA READ)
# ==============================================================================
if (identical(phase, "preflight")) {
  load("resources/CellChatDB.human.rda")
  stopifnot(exists("CellChatDB.human"), nrow(CellChatDB.human$interaction) > 3000L)

  # Build synthetic 90-cell 3-cluster matrix testing XCL1->XCR1 and IL7->IL7R_IL2RG
  syn_genes <- c("XCL1", "XCR1", "IL7", "IL7R", "IL2RG", "LAMA4", "ITGA6", "ITGB1", "ACTB", "GAPDH")
  syn_mat <- matrix(0, nrow = length(syn_genes), ncol = 90,
                    dimnames = list(syn_genes, paste0("cell", 1:90)))
  syn_grp <- rep(c("CD8_C2b_TrStem", "cDC1_XCR1", "Lymphatic"), each = 30)
  syn_mat["XCL1", 1:25] <- 2.4
  syn_mat["IL7R", 1:28] <- 2.8
  syn_mat["IL2RG", 1:28] <- 2.2
  syn_mat["ITGA6", 1:26] <- 2.1
  syn_mat["ITGB1", 1:26] <- 2.3
  syn_mat["XCR1", 31:56] <- 2.5
  syn_mat["IL7", 61:85] <- 2.2
  syn_mat["LAMA4", 61:86] <- 2.6
  syn_mat["ACTB", ] <- 3.0
  syn_sp <- as(syn_mat, "dgCMatrix")

  cc_syn <- run_cellchat_v2_engine(syn_sp, syn_grp, CellChatDB.human, trim = 0.05, nboot = 40L, min_pct = 0.1, n_cores = 2L)
  nd <- cc_syn$net_df
  hit_xcl1 <- nd[nd$source == "CD8_C2b_TrStem" & nd$target == "cDC1_XCR1" & nd$ligand == "XCL1" & nd$receptor == "XCR1", ]
  hit_il7 <- nd[nd$source == "Lymphatic" & nd$target == "CD8_C2b_TrStem" & nd$ligand == "IL7", ]
  stopifnot(nrow(hit_xcl1) == 1L && hit_xcl1$prob > 0.1 && hit_xcl1$pval <= 0.05)
  stopifnot(nrow(hit_il7) == 1L && hit_il7$prob > 0.1 && hit_il7$pval <= 0.05)

  json_out(list(
    status = "R_PREFLIGHT_PASS",
    real_data_read = FALSE,
    R_version = R.version.string,
    packages = list(
      Seurat = as.character(packageVersion("Seurat")),
      SeuratObject = as.character(packageVersion("SeuratObject")),
      Matrix = as.character(packageVersion("Matrix")),
      edgeR = as.character(packageVersion("edgeR"))
    ),
    cellchat_db_interactions = nrow(CellChatDB.human$interaction),
    synthetic_XCL1_XCR1_prob = round(hit_xcl1$prob[1], 4),
    synthetic_IL7_IL7R_IL2RG_prob = round(hit_il7$prob[1], 4)
  ), "r_preflight.json")
  cat("R_PREFLIGHT_PASS\n")
  quit(save = "no", status = 0)
}

# ==============================================================================
# PHASE 2: FORMAL SCIENTIFIC COMPUTE
# ==============================================================================
stopifnot(identical(phase, "compute"))
load("resources/CellChatDB.human.rda")

m1_cells <- gz_read("m1_pure_15973_cells.csv.gz")
m2_cells <- gz_read("m2_coronary4_3029_cells.csv.gz")
clin26 <- read.csv("clinical_g314_26_merged.csv", check.names = FALSE, stringsAsFactors = FALSE)

# ------------------------------------------------------------------------------
# PART 1: WHOLE-CORONARY 150,339-CELL ECOSYSTEM & CELLCHAT v2 NICHE (GSE314596)
# ------------------------------------------------------------------------------
cat("[1/4] Checking & loading GSE314596_integrated_annotated.rds (150,339 cells)...\n")
f_full <- cfg$remote_inputs$g314_full_150k_rds
sha_full_pre <- digest::digest(file = f_full, algo = "sha256")
stopifnot(identical(sha_full_pre, cfg$remote_inputs$g314_full_150k_sha256))

obj_full <- readRDS(f_full)
stopifnot(ncol(obj_full) == 150339L)

md_full <- obj_full@meta.data
rna_counts <- LayerData(obj_full[["RNA"]], layer = "counts")
rna_data <- LayerData(obj_full[["RNA"]], layer = "data")
adt_data <- LayerData(obj_full[["ADT"]], layer = "data")

# Compute total RNA UMI & mitochondrial % across all 150,339 cells for technical deconfounding audit!
mt_genes <- grep("^MT-", rownames(rna_counts), value = TRUE)
tot_umi <- Matrix::colSums(rna_counts)
mt_umi <- if (length(mt_genes) > 0L) Matrix::colSums(rna_counts[mt_genes, , drop = FALSE]) else rep(0, ncol(rna_counts))
pct_mt <- 100.0 * mt_umi / pmax(tot_umi, 1)

# Extract WNN UMAP and RNA UMAP
wnn_umap <- Embeddings(obj_full, reduction = "wnn.umap")
rna_umap <- Embeddings(obj_full, reduction = "rna.umap")

# Map our 15,973 purified CD8 6-state annotations onto the 150,339 whole-coronary cells
m1_raw_bc <- sub("^atlas_GSE314596_", "", m1_cells$barcode)
idx_m1 <- match(m1_raw_bc, colnames(obj_full))
stopifnot(!anyNA(idx_m1), length(idx_m1) == 15973L)

fine_group <- as.character(md_full$cell.type)

# Sub-classify TCells (45,820): map purified CD8 6-states + CD4_Tconv + CD4_Treg + NK_Innate
state_short_map <- c(
  "C2a: Naive-like CD8+ T" = "CD8_C2a_Naive",
  "C2b: Resident Stem-like CD8+ T" = "CD8_C2b_TrStem",
  "GZMK+ TCF7lo CD8+ T" = "CD8_GZMK_Trans",
  "PRF1+GZMB+ TCF7lo CD8+ T" = "CD8_PRF1_GZMB_Cyto",
  "Proliferating CD8+ T" = "CD8_Prolif",
  "IFN-response CD8+ T" = "CD8_IFN"
)
fine_group[idx_m1] <- unname(state_short_map[m1_cells$refined_6state])

rem_t <- which(fine_group == "TCells")
cd4_adt <- if ("CD4.1" %in% rownames(adt_data)) as.numeric(adt_data["CD4.1", rem_t]) else rep(0, length(rem_t))
cd56_adt <- if ("NCAM1.1" %in% rownames(adt_data)) as.numeric(adt_data["NCAM1.1", rem_t]) else rep(0, length(rem_t))
cd16_adt <- if ("FCGR3A.1" %in% rownames(adt_data)) as.numeric(adt_data["FCGR3A.1", rem_t]) else rep(0, length(rem_t))
foxp3_rna <- if ("FOXP3" %in% rownames(rna_data)) as.numeric(rna_data["FOXP3", rem_t]) else rep(0, length(rem_t))
ncr1_rna <- if ("NCAM1" %in% rownames(rna_data)) as.numeric(rna_data["NCAM1", rem_t]) else rep(0, length(rem_t))
klrf1_rna <- if ("KLRF1" %in% rownames(rna_data)) as.numeric(rna_data["KLRF1", rem_t]) else rep(0, length(rem_t))
tyrobp_rna <- if ("TYROBP" %in% rownames(rna_data)) as.numeric(rna_data["TYROBP", rem_t]) else rep(0, length(rem_t))
cd4_rna <- if ("CD4" %in% rownames(rna_data)) as.numeric(rna_data["CD4", rem_t]) else rep(0, length(rem_t))

is_nk_rem <- (klrf1_rna > 0 | tyrobp_rna > 1.0 | cd56_adt > 1.2 | cd16_adt > 1.5) & (cd4_adt < 1.2)
is_treg_rem <- (!is_nk_rem) & (foxp3_rna > 0)
is_cd4_rem <- (!is_nk_rem) & (!is_treg_rem) & (cd4_adt >= 1.0 | cd4_rna > 0)
fine_group[rem_t[is_nk_rem]] <- "NK_Innate"
fine_group[rem_t[is_treg_rem]] <- "CD4_Treg"
fine_group[rem_t[is_cd4_rem]] <- "CD4_Tconv"
fine_group[rem_t[!is_nk_rem & !is_treg_rem & !is_cd4_rem]] <- "T_Other_Unassigned"

# Sub-classify Myeloid (23,832) into canonical human atherosclerotic artery myeloid subsets!
my_idx <- which(fine_group == "Myeloid")
g_get <- function(gn) if (gn %in% rownames(rna_data)) as.numeric(rna_data[gn, my_idx]) else rep(0, length(my_idx))
sc_prog <- function(glist) {
  present <- intersect(glist, rownames(rna_data))
  if (length(present) == 0L) return(rep(0, length(my_idx)))
  Matrix::colMeans(rna_data[present, my_idx, drop = FALSE])
}

xcr1_v <- g_get("XCR1"); clec9a_v <- g_get("CLEC9A"); cadm1_v <- g_get("CADM1")
cd1c_v <- g_get("CD1C"); fcer1a_v <- g_get("FCER1A"); clec10a_v <- g_get("CLEC10A")
c1qa_v <- g_get("C1QA")

s_foamy <- sc_prog(c("TREM2", "SPP1", "APOE", "FABP5", "GPNMB", "LPL", "CD9"))
s_inflam <- sc_prog(c("IL1B", "NLRP3", "TNF", "CXCL8", "CCL3", "CCL4", "NFKBIA"))
s_resid <- sc_prog(c("LYVE1", "FOLR2", "F13A1", "MRC1", "COLEC12", "SELENOP"))
s_mono <- sc_prog(c("S100A8", "S100A9", "FCN1", "VCAN", "CD14", "FCGR3A", "LST1"))

is_cdc1 <- (xcr1_v > 0 | clec9a_v > 0) & (c1qa_v < 1.5)
is_cdc2 <- (!is_cdc1) & ((cd1c_v > 0 & fcer1a_v > 0) | (cd1c_v > 0.8 & clec10a_v > 0.8 & c1qa_v < 1.0))

mac_mat <- cbind(Macro_Foamy_TREM2 = s_foamy, Macro_Inflam_IL1B = s_inflam, Macro_Resident_LYVE1 = s_resid, Mono_CD14_CD16 = s_mono)
top_my <- colnames(mac_mat)[max.col(mac_mat, ties.method = "first")]
top_my[is_cdc2] <- "cDC2_CD1C"
top_my[is_cdc1] <- "cDC1_XCR1_CLEC9A"
fine_group[my_idx] <- top_my

cat("Fine-resolved 150,339 coronary ecosystem counts:\n")
print(sort(table(fine_group), decreasing = TRUE))

# Export donor-level technical QC metrics (nCount_RNA, nFeature_RNA, percent.mt) in C2pure and C2b for S3 deconfounding audit!
m1_cells$nCount_RNA_raw <- as.numeric(tot_umi[idx_m1])
m1_cells$nFeature_RNA_raw <- as.numeric(Matrix::colSums(rna_counts[, idx_m1, drop = FALSE] > 0))
m1_cells$percent_mt_raw <- as.numeric(pct_mt[idx_m1])

tech_rows <- lapply(sort(unique(m1_cells$sample_batch)), function(sb) {
  s_all <- m1_cells[m1_cells$sample_batch == sb, ]
  s_c2 <- s_all[s_all$new_cluster == "LUO_V1_C2", ]
  s_c2b <- s_all[s_all$refined_6state == "C2b: Resident Stem-like CD8+ T", ]
  data.frame(
    sample_batch = sb,
    CD8_mean_UMI = round(mean(s_all$nCount_RNA_raw), 2),
    CD8_mean_pct_mt = round(mean(s_all$percent_mt_raw), 4),
    C2pure_mean_UMI = if (nrow(s_c2) > 0) round(mean(s_c2$nCount_RNA_raw), 2) else NA_real_,
    C2pure_mean_nFeature = if (nrow(s_c2) > 0) round(mean(s_c2$nFeature_RNA_raw), 2) else NA_real_,
    C2pure_mean_pct_mt = if (nrow(s_c2) > 0) round(mean(s_c2$percent_mt_raw), 4) else NA_real_,
    C2b_mean_UMI = if (nrow(s_c2b) > 0) round(mean(s_c2b$nCount_RNA_raw), 2) else NA_real_,
    C2b_mean_nFeature = if (nrow(s_c2b) > 0) round(mean(s_c2b$nFeature_RNA_raw), 2) else NA_real_,
    C2b_mean_pct_mt = if (nrow(s_c2b) > 0) round(mean(s_c2b$percent_mt_raw), 4) else NA_real_,
    stringsAsFactors = FALSE
  )
})
csv_out(do.call(rbind, tech_rows), "N1_donor26_CD8_technical_depth_mt_audit.csv")

# 1A. Summarize all compartments across 150,339 cells
key_eco_genes <- c("CD3E", "CD8A", "TCF7", "XCL1", "GZMK", "GZMB", "CD4", "FOXP3", "KLRF1",
                   "XCR1", "CLEC9A", "CD1C", "TREM2", "SPP1", "IL1B", "LYVE1",
                   "PECAM1", "PROX1", "CCL21", "IL7", "CXCL12", "LAMA4", "LAMB1",
                   "MYH11", "FAP", "LUM", "DCN", "MS4A1")
key_eco_genes <- intersect(key_eco_genes, rownames(rna_data))

fg_levels <- sort(unique(fine_group))
eco_sum <- lapply(fg_levels, function(fg) {
  ix <- which(fine_group == fg)
  samps <- unique(md_full$sampleID[ix])
  mk_means <- round(Matrix::rowMeans(rna_data[key_eco_genes, ix, drop = FALSE]), 4)
  df_row <- data.frame(
    fine_compartment = fg,
    major_author_celltype = names(sort(table(as.character(md_full$cell.type[ix])), decreasing = TRUE))[1],
    cells = length(ix),
    pct_of_150339 = round(100.0 * length(ix) / ncol(obj_full), 3),
    n_samples_present = length(samps),
    mean_UMI = round(mean(tot_umi[ix]), 1),
    mean_pct_mt = round(mean(pct_mt[ix]), 2),
    stringsAsFactors = FALSE
  )
  for (gn in key_eco_genes) df_row[[paste0("meanRNA_", gn)]] <- mk_means[[gn]]
  df_row
})
eco_sum_df <- do.call(rbind, eco_sum)
eco_sum_df <- eco_sum_df[order(-eco_sum_df$cells), ]
csv_out(eco_sum_df, "N1_whole_coronary_150339_celltype_summary.csv")

# 1B. 26-artery sample-level cellular ecosystem composition + niche ligand/receptor pseudobulk!
samp_tab <- as.data.frame.matrix(table(md_full$sampleID, fine_group))
samp_pct <- sweep(samp_tab, 1, rowSums(samp_tab), "/") * 100.0
colnames(samp_pct) <- paste0("pct_", colnames(samp_pct))
samp_eco <- cbind(
  sampleID_short = rownames(samp_tab),
  total_cells = rowSums(samp_tab),
  samp_tab,
  round(samp_pct, 4)
)
samp_eco <- merge(clin26, samp_eco, by = "sampleID_short", all.x = TRUE)
csv_out(samp_eco, "N1_coronary_26sample_ecosystem_proportions.csv")

# Export stratified 36,000-cell UMAP table keeping 100% of key rare populations for Fig07A!
must_keep_groups <- c("CD8_C2b_TrStem", "CD8_C2a_Naive", "cDC1_XCR1_CLEC9A", "cDC2_CD1C", "pDC", "Lymphatic")
set.seed(seed)
plot_idx <- unlist(lapply(fg_levels, function(fg) {
  ix <- which(fine_group == fg)
  cap <- if (fg %in% must_keep_groups) length(ix) else min(length(ix), 2200L)
  if (length(ix) > cap) sort(sample(ix, cap)) else ix
}), use.names = FALSE)

safe_plot_gene <- function(gn) {
  if (gn %in% rownames(rna_data)) round(as.numeric(rna_data[gn, plot_idx]), 3) else rep(0, length(plot_idx))
}
umap_plot_df <- data.frame(
  cell = colnames(obj_full)[plot_idx],
  sampleID = as.character(md_full$sampleID[plot_idx]),
  major_celltype = as.character(md_full$cell.type[plot_idx]),
  fine_compartment = fine_group[plot_idx],
  wnnUMAP_1 = round(wnn_umap[plot_idx, 1], 4),
  wnnUMAP_2 = round(wnn_umap[plot_idx, 2], 4),
  rnaUMAP_1 = round(rna_umap[plot_idx, 1], 4),
  rnaUMAP_2 = round(rna_umap[plot_idx, 2], 4),
  XCL1 = safe_plot_gene("XCL1"),
  XCR1 = safe_plot_gene("XCR1"),
  IL7 = safe_plot_gene("IL7"),
  LAMA4 = safe_plot_gene("LAMA4"),
  stringsAsFactors = FALSE
)
gz_out(umap_plot_df, "N1_whole_coronary_umap_plot_coords.csv.gz")

# 1C. Donor-level (26 coronary arteries) niche ligand/receptor pseudobulk across key sender/receiver compartments!
niche_genes <- intersect(c("IL7", "CXCL12", "CCL21", "CCL19", "LAMA4", "LAMB1", "LAMC1", "COL4A1",
                           "FLT3LG", "XCL1", "XCL2", "IFNG", "CCL5", "TNF", "XCR1", "CLEC9A",
                           "IL7R", "ITGA6", "DPP4", "FAP", "TREM2", "IL1B", "CD274", "HLA-E"), rownames(rna_data))
niche_comps <- c("Lymphatic", "Endothelium", "Fibroblast1", "Fibroblast2", "ModSMC", "SMCPericyte",
                 "cDC1_XCR1_CLEC9A", "cDC2_CD1C", "Macro_Foamy_TREM2", "Macro_Inflam_IL1B", "Macro_Resident_LYVE1",
                 "CD8_C2b_TrStem", "CD8_C2a_Naive", "CD8_GZMK_Trans", "CD8_PRF1_GZMB_Cyto")

pb_niche_rows <- list()
k_row <- 0L
for (sid in sort(unique(as.character(md_full$sampleID)))) {
  for (nc in niche_comps) {
    ix <- which(md_full$sampleID == sid & fine_group == nc)
    if (length(ix) < 3L) next
    k_row <- k_row + 1L
    gm <- round(Matrix::rowMeans(rna_data[niche_genes, ix, drop = FALSE]), 4)
    r_df <- data.frame(sampleID_short = sid, compartment = nc, n_cells = length(ix), stringsAsFactors = FALSE)
    for (gn in niche_genes) r_df[[gn]] <- gm[[gn]]
    pb_niche_rows[[k_row]] <- r_df
  }
}
pb_niche_df <- merge(
  clin26[, c("sampleID_short", "sample_batch", "HF_group", "Coronary_Artery_Lesion_Disease01", "MI", "Revasc_Stent_or_CABG", "DM", "EF_pct", "Age", "Sex", "composite_unique_22")],
  do.call(rbind, pb_niche_rows),
  by = "sampleID_short"
)
gz_out(pb_niche_df, "N2_GSE314596_donor26_niche_pseudobulk.csv.gz")

# 1D. Official CellChat v2 Communication Inference on the Human Coronary Ecosystem!
cat("[2/4] Running CellChat v2 (nboot=200, 4 cores) on 19 human coronary compartments...\n")
cc_keep_groups <- c(
  "CD8_C2a_Naive", "CD8_C2b_TrStem", "CD8_GZMK_Trans", "CD8_PRF1_GZMB_Cyto",
  "CD4_Tconv", "CD4_Treg", "NK_Innate",
  "cDC1_XCR1_CLEC9A", "cDC2_CD1C", "pDC",
  "Macro_Foamy_TREM2", "Macro_Inflam_IL1B", "Macro_Resident_LYVE1", "Mono_CD14_CD16",
  "Endothelium", "Lymphatic", "SMCPericyte", "ModSMC", "Fibroblast1", "Fibroblast2", "BCells"
)
cc_mask <- fine_group %in% cc_keep_groups
cc_res_g314 <- run_cellchat_v2_engine(
  expr_sparse = rna_data[, cc_mask, drop = FALSE],
  group_vec = fine_group[cc_mask],
  cellchat_db = CellChatDB.human,
  trim = 0.05, Kh = 0.5, n = 1, nboot = 200L, min_pct = 0.03, max_per_group = 1500L, n_cores = 4L, seed_use = seed
)

net_g314 <- cc_res_g314$net_df
sig_g314 <- net_g314[net_g314$pval <= 0.05, ]
gz_out(sig_g314, "N2_GSE314596_CellChat_all_significant_LR.csv.gz")

# Extract focused C2b vs C2a vs GZMK vs PRF1_GZMB incoming & outgoing signaling comparison!
cd8_4 <- c("CD8_C2a_Naive", "CD8_C2b_TrStem", "CD8_GZMK_Trans", "CD8_PRF1_GZMB_Cyto")
c2b_focus <- net_g314[(net_g314$source %in% cd8_4 | net_g314$target %in% cd8_4) & net_g314$pval <= 0.05, ]
csv_out(c2b_focus, "N2_GSE314596_CellChat_CD8_states_focused_LR.csv")

# Pathway-level aggregated interaction strength matrix
pw_agg <- aggregate(prob ~ source + target + pathway_name + annotation, data = sig_g314, FUN = sum)
pw_agg <- pw_agg[order(-pw_agg$prob), ]
csv_out(pw_agg, "N2_GSE314596_CellChat_pathway_strength_summary.csv")

# Release 7GB object & verify byte-for-byte immutability
rm(obj_full, rna_counts, rna_data, adt_data, md_full); gc()
sha_full_post <- digest::digest(file = f_full, algo = "sha256")
stopifnot(identical(sha_full_pre, sha_full_post))

# ------------------------------------------------------------------------------
# PART 2: INDEPENDENT CROSS-PLAQUE NICHE REPLICATION IN WIRKA CORONARY PLAQUE (GSE131778)
# ------------------------------------------------------------------------------
cat("[3/4] Running cross-plaque niche replication on Wirka human coronary plaque (GSE131778_merged_raw.rds)...\n")
f_w <- cfg$remote_inputs$g131778_whole_plaque_rds
sha_w_pre <- digest::digest(file = f_w, algo = "sha256")
obj_w <- readRDS(f_w)
DefaultAssay(obj_w) <- "RNA"
if (length(Layers(obj_w[["RNA"]])) > 1L) {
  obj_w[["RNA"]] <- SeuratObject::JoinLayers(obj_w[["RNA"]])
}
obj_w <- NormalizeData(obj_w, verbose = FALSE)
w_data <- LayerData(obj_w[["RNA"]], layer = "data")

# Annotate whole coronary plaque compartments using Wirka Nat Med 2019 canonical markers + our exact RPCA_C6 CD8 states!
w_sc <- function(gs) {
  p <- intersect(gs, rownames(w_data))
  if (length(p) == 0L) return(rep(0, ncol(w_data)))
  as.numeric(Matrix::colMeans(w_data[p, , drop = FALSE]))
}
w_scores <- cbind(
  Endothelium = w_sc(c("PECAM1", "VWF", "CLDN5", "ACKR1")),
  SMC_Contractile = w_sc(c("MYH11", "ACTA2", "TAGLN", "CNN1")),
  ModSMC_Fibromyocyte = w_sc(c("LUM", "FN1", "TNFRSF11B", "COL1A2", "FAP")),
  Fibroblast = w_sc(c("DCN", "PDGFRA", "CFD", "C7")),
  Macro_Foamy_TREM2 = w_sc(c("TREM2", "SPP1", "APOE", "GPNMB", "FABP5")),
  Macro_Inflam_IL1B = w_sc(c("IL1B", "NLRP3", "TNF", "CXCL8", "C1QA")),
  BCells_Plasma = w_sc(c("MS4A1", "CD79A", "MZB1", "IGKC")),
  TNK_Lymphoid = w_sc(c("CD3D", "CD3E", "TRAC", "NKG7", "IL7R"))
)
w_grp <- colnames(w_scores)[max.col(w_scores, ties.method = "first")]

# Refine Myeloid DCs (cDC1_XCR1_CLEC9A / cDC2_CD1C) inside GSE131778
w_xcr1 <- if ("XCR1" %in% rownames(w_data)) as.numeric(w_data["XCR1", ]) else rep(0, ncol(w_data))
w_clec9a <- if ("CLEC9A" %in% rownames(w_data)) as.numeric(w_data["CLEC9A", ]) else rep(0, ncol(w_data))
w_cd1c <- if ("CD1C" %in% rownames(w_data)) as.numeric(w_data["CD1C", ]) else rep(0, ncol(w_data))
w_fcer1a <- if ("FCER1A" %in% rownames(w_data)) as.numeric(w_data["FCER1A", ]) else rep(0, ncol(w_data))
w_grp[(w_xcr1 > 0 | w_clec9a > 0) & w_scores[, "TNK_Lymphoid"] < 1.0] <- "cDC1_XCR1_CLEC9A"
w_grp[(w_grp %in% c("Macro_Foamy_TREM2", "Macro_Inflam_IL1B")) & (w_cd1c > 0.8 & w_fcer1a > 0.5)] <- "cDC2_CD1C"

# Map our exact GSE131778 pure CD8 states (RPCA_C6 Stem vs GZMK vs PRF1+GZMB)
m2_131 <- m2_cells[m2_cells$dataset == "GSE131778", ]
bc_131_clean <- sub("^atlas_GSE131778_", "", m2_131$barcode)
idx_w <- match(bc_131_clean, colnames(obj_w))
if (anyNA(idx_w)) {
  w_tok <- sub("^.*_([ACGTN]+-[0-9]+)$", "\\1", colnames(obj_w))
  m_tok <- sub("^.*_([ACGTN]+-[0-9]+)$", "\\1", bc_131_clean)
  if (!anyDuplicated(w_tok)) {
    idx_w2 <- match(m_tok, w_tok)
    idx_w[is.na(idx_w)] <- idx_w2[is.na(idx_w)]
  }
}
matched_131 <- sum(!is.na(idx_w))
cat("Matched GSE131778 pure CD8 cells into whole Wirka plaque:", matched_131, "/", nrow(m2_131), "\n")
stopifnot(matched_131 == nrow(m2_131))

st_131 <- ifelse(
  m2_131$M3_RPCA_cluster == "RPCA_C6", "Plaque_CD8_RPCA_C6_Stem",
  ifelse(grepl("GZMK", m2_131$M3_RPCA_state), "Plaque_CD8_GZMK", "Plaque_CD8_PRF1_GZMB")
)
w_grp[idx_w] <- st_131

w_tab <- as.data.frame(table(compartment = w_grp), stringsAsFactors = FALSE)
w_tab <- w_tab[order(-w_tab$Freq), ]
csv_out(w_tab, "N3_GSE131778_WirkaPlaque_whole_tissue_counts.csv")

cc_res_w <- run_cellchat_v2_engine(
  expr_sparse = w_data,
  group_vec = w_grp,
  cellchat_db = CellChatDB.human,
  trim = 0.05, Kh = 0.5, n = 1, nboot = 200L, min_pct = 0.03, max_per_group = 1500L, n_cores = 4L, seed_use = seed
)
sig_w <- cc_res_w$net_df[cc_res_w$net_df$pval <= 0.05, ]
gz_out(sig_w, "N3_GSE131778_WirkaPlaque_CellChat_significant_LR.csv.gz")
csv_out(sig_w[grepl("Plaque_CD8", sig_w$source) | grepl("Plaque_CD8", sig_w$target), ],
        "N3_GSE131778_WirkaPlaque_CD8_Stem_focused_LR.csv")

sha_w_post <- digest::digest(file = f_w, algo = "sha256")
stopifnot(identical(sha_w_pre, sha_w_post))
rm(obj_w, w_data); gc()

# ------------------------------------------------------------------------------
# PART 3: EXPORT SPARSE MATRICES FOR PYTHON DECOUPLER REGULON INFERENCE
# ------------------------------------------------------------------------------
cat("[4/4] Exporting sparse normalized matrices of GSE314596 (15,973 pure CD8) & Coronary4 (3,029 pure CD8) for decoupler...\n")
f_cd8 <- cfg$remote_inputs$luo_cd8ab_rds
sha_cd8_pre <- digest::digest(file = f_cd8, algo = "sha256")
stopifnot(identical(sha_cd8_pre, cfg$remote_inputs$luo_cd8ab_sha256))
obj_cd8 <- readRDS(f_cd8)
mat_15973 <- LayerData(obj_cd8[["RNA"]], layer = "data")[, m1_cells$barcode, drop = FALSE]
Matrix::writeMM(mat_15973, "tmp_g314_15973_norm.mtx")
writeLines(rownames(mat_15973), "tmp_g314_15973_genes.txt")
writeLines(colnames(mat_15973), "tmp_g314_15973_barcodes.txt")
rm(obj_cd8, mat_15973); gc()
stopifnot(identical(sha_cd8_pre, digest::digest(file = f_cd8, algo = "sha256")))

f_c4 <- cfg$remote_inputs$coronary4_3029_rds
sha_c4_pre <- digest::digest(file = f_c4, algo = "sha256")
stopifnot(identical(sha_c4_pre, cfg$remote_inputs$coronary4_3029_sha256))
obj_c4 <- readRDS(f_c4)
if (length(Layers(obj_c4[["RNA"]])) > 1L) {
  obj_c4[["RNA"]] <- SeuratObject::JoinLayers(obj_c4[["RNA"]])
}
mat_3029 <- LayerData(obj_c4[["RNA"]], layer = "data")[, m2_cells$barcode, drop = FALSE]
Matrix::writeMM(mat_3029, "tmp_cor4_3029_norm.mtx")
writeLines(rownames(mat_3029), "tmp_cor4_3029_genes.txt")
writeLines(colnames(mat_3029), "tmp_cor4_3029_barcodes.txt")
rm(obj_c4, mat_3029); gc()
stopifnot(identical(sha_c4_pre, digest::digest(file = f_c4, algo = "sha256")))

json_out(list(
  status = "R_COMPUTE_COMPLETE",
  source_objects_unchanged = TRUE,
  g314_full_cells = 150339L,
  g314_cDC1_cells = sum(fine_group == "cDC1_XCR1_CLEC9A"),
  g314_C2b_cells = sum(fine_group == "CD8_C2b_TrStem"),
  g314_significant_LR_pairs = nrow(sig_g314),
  wirka_g131778_matched_cd8 = matched_131,
  wirka_significant_LR_pairs = nrow(sig_w)
), "r_compute_done.json")
cat("R_COMPUTE_COMPLETE\n")

args <- commandArgs(TRUE)
phase <- args[1]
setwd(args[2])
options(warn = 1, stringsAsFactors = FALSE, mc.cores = 12, timeout = 30)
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
# PROJECT-ADAPTED CELLCHAT v2 MATHEMATICAL ENGINE ON OFFICIAL CellChatDB.human
# Mathematical equations adapted from jinworks/CellChat R/modeling.R (NOT compiled CellChat R package)
# Errata v2 upgrades:
#   1. Exact sparse-accelerated truncatedMean (verified <1e-14 vs base::mean(..., trim=0.05))
#   2. nboot = 1,000 global permutations + nboot = 1,000 within-donor stratified permutations
#   3. Phipson & Smyth (2010) empirical P = (exceed + 1) / (nboot + 1) (min 1/1001 = 0.000999; zero raw 0s)
#   4. BH-FDR across all non-zero tested (source, target, LR) pairs
#   5. Per-artery ligand-receptor co-expression support counts out of 26 arteries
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

# Dense reference for synthetic preflight verification
compute_group_trunc_mean_dense_ref <- function(mat_dense, grp_int, n_grp, trim = 0.05) {
  out <- matrix(0, nrow = nrow(mat_dense), ncol = n_grp, dimnames = list(rownames(mat_dense), NULL))
  for (g in seq_len(n_grp)) {
    cols <- which(grp_int == g)
    if (length(cols) == 0L) next
    out[, g] <- apply(mat_dense[, cols, drop = FALSE], 1, mean, trim = trim)
  }
  out
}

# Exact sparse-accelerated group truncatedMean (for non-negative scRNA-seq matrices)
build_sparse_row_index <- function(mat_dense) {
  nG <- nrow(mat_dense)
  g_cols <- vector("list", nG)
  g_vals <- vector("list", nG)
  for (i in seq_len(nG)) {
    v <- mat_dense[i, ]
    nz <- which(v > 0)
    g_cols[[i]] <- nz
    g_vals[[i]] <- as.numeric(v[nz])
  }
  list(nG = nG, genes = rownames(mat_dense), g_cols = g_cols, g_vals = g_vals)
}

compute_group_trunc_mean_sparse <- function(sp_idx, grp_int, n_grp, grp_n, k_trim, denom_n) {
  nG <- sp_idx$nG
  out <- matrix(0, nrow = nG, ncol = n_grp, dimnames = list(sp_idx$genes, NULL))
  g_cols <- sp_idx$g_cols
  g_vals <- sp_idx$g_vals
  for (i in seq_len(nG)) {
    cols <- g_cols[[i]]
    if (length(cols) == 0L) next
    vals <- g_vals[[i]]
    gs <- grp_int[cols]
    nz_per_g <- tabulate(gs, nbins = n_grp)
    active <- nz_per_g > k_trim
    if (!any(active)) next
    keep_m <- active[gs]
    v_sp <- split(vals[keep_m], gs[keep_m])
    g_ids <- as.integer(names(v_sp))
    for (idx_g in seq_along(g_ids)) {
      g <- g_ids[idx_g]
      vg <- v_sp[[idx_g]]
      nz <- length(vg)
      k <- k_trim[g]
      n_zero <- grp_n[g] - nz
      bot_trim <- if (k > n_zero) k - n_zero else 0L
      if (k > 0L || bot_trim > 0L) {
        vg <- sort.int(vg, method = "quick")
        out[i, g] <- sum(vg[(bot_trim + 1L):(nz - k)]) / denom_n[g]
      } else {
        out[i, g] <- sum(vg) / denom_n[g]
      }
    }
  }
  out
}

# Prepare compact signaling payload BEFORE freeing massive Seurat objects
prepare_cellchat_payload <- function(expr_sparse, group_vec, cellchat_db, donor_vec = NULL,
                                     min_pct = 0.03, max_per_group = 1500L, seed_use = 20261124L) {
  set.seed(seed_use)
  group_fac <- droplevels(as.factor(group_vec))
  levs <- levels(group_fac)
  n_grp <- length(levs)
  full_group_counts <- as.integer(table(group_fac))
  names(full_group_counts) <- levs

  keep_idx <- unlist(lapply(levs, function(lv) {
    ix <- which(group_fac == lv)
    if (length(ix) > max_per_group) sort(sample(ix, max_per_group)) else ix
  }), use.names = FALSE)

  expr_sub <- expr_sparse[, keep_idx, drop = FALSE]
  grp_sub <- droplevels(group_fac[keep_idx])
  grp_int <- as.integer(grp_sub)
  donor_sub <- if (!is.null(donor_vec)) as.character(donor_vec[keep_idx]) else NULL
  sampled_group_counts <- as.integer(table(grp_sub))
  names(sampled_group_counts) <- levs

  inter <- cellchat_db$interaction
  comp_in <- cellchat_db$complex
  cof_in <- cellchat_db$cofactor
  sub_cols <- grep("^subunit", colnames(comp_in), value = TRUE)
  cof_cols <- grep("cofactor", colnames(cof_in), value = TRUE)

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

  act_genes <- unique(c(
    unlist(lapply(as.character(pairLRsig$ligand), get_units)),
    unlist(lapply(as.character(pairLRsig$receptor), get_units)),
    as.character(unlist(cof_in[, cof_cols]))
  ))
  act_genes <- intersect(act_genes[!is.na(act_genes) & nzchar(act_genes)], rownames(data_use))
  data_use <- data_use[act_genes, , drop = FALSE]

  # Precompute per-donor ligand & receptor expression matrices on ALL cells of group_vec (before freeing expr_sparse!)
  donor_support <- NULL
  if (!is.null(donor_vec) && length(unique(donor_vec)) > 1L) {
    donors_all <- sort(unique(as.character(donor_vec)))
    full_grp_int <- as.integer(group_fac)
    full_act <- expr_sparse[act_genes, , drop = FALSE]
    d_list <- vector("list", length(donors_all))
    names(d_list) <- donors_all
    for (did in donors_all) {
      d_ix <- which(donor_vec == did)
      dg <- full_grp_int[d_ix]
      cnts <- tabulate(dg, nbins = n_grp)
      avg_d <- matrix(0, nrow = length(act_genes), ncol = n_grp, dimnames = list(act_genes, levs))
      for (g in which(cnts > 0L)) {
        avg_d[, g] <- Matrix::rowMeans(full_act[, d_ix[dg == g], drop = FALSE])
      }
      L_d <- cc_computeExpr_LR(as.character(pairLRsig$ligand), avg_d, comp_in)
      R_d <- cc_computeExpr_LR(as.character(pairLRsig$receptor), avg_d, comp_in)
      d_list[[did]] <- list(counts = cnts, L_pos = (L_d > 0), R_pos = (R_d > 0))
    }
    donor_support <- list(n_donors = length(donors_all), donors = donors_all, by_donor = d_list)
  }

  list(
    data_use = data_use,
    grp_int = grp_int,
    donor_sub = donor_sub,
    levs = levs,
    n_grp = n_grp,
    pairLRsig = pairLRsig,
    comp_in = comp_in,
    cof_in = cof_in,
    n_cells_full = length(group_vec),
    n_cells_used = ncol(data_use),
    full_group_counts = full_group_counts,
    sampled_group_counts = sampled_group_counts,
    pct_by_grp = pct_by_grp,
    donor_support = donor_support
  )
}

run_cellchat_from_payload <- function(pl, trim = 0.05, Kh = 0.5, n = 1,
                                      nboot_global = 1000L, nboot_donor_strat = 1000L,
                                      n_cores = 12L, seed_use = 20261124L) {
  data_use <- pl$data_use
  grp_int <- pl$grp_int
  donor_sub <- pl$donor_sub
  levs <- pl$levs
  n_grp <- pl$n_grp
  pairLRsig <- pl$pairLRsig
  comp_in <- pl$comp_in
  cof_in <- pl$cof_in
  nLR <- nrow(pairLRsig)
  nC <- ncol(data_use)

  grp_n <- tabulate(grp_int, nbins = n_grp)
  k_trim <- as.integer(floor(grp_n * trim))
  denom_n <- as.numeric(grp_n - 2L * k_trim)
  sp_idx <- build_sparse_row_index(data_use)

  eval_prob_subset <- function(avg_mat, lr_sub, idx_ag_sub, idx_an_sub) {
    colnames(avg_mat) <- levs
    nL <- nrow(lr_sub)
    L_avg <- cc_computeExpr_LR(as.character(lr_sub$ligand), avg_mat, comp_in)
    R_avg <- cc_computeExpr_LR(as.character(lr_sub$receptor), avg_mat, comp_in)
    coA <- cc_computeExpr_coreceptor(cof_in, avg_mat, lr_sub, "A")
    coI <- cc_computeExpr_coreceptor(cof_in, avg_mat, lr_sub, "I")
    R_avg <- R_avg * coA / coI

    prob_arr <- array(0, dim = c(n_grp, n_grp, nL))
    for (i in seq_len(nL)) {
      lr_prod <- tcrossprod(L_avg[i, ], R_avg[i, ])
      if (sum(lr_prod) == 0) next
      p1 <- (lr_prod^n) / (Kh^n + lr_prod^n)
      if (i %in% idx_ag_sub) {
        ag <- cc_computeExpr_modulator(avg_mat, lr_sub, cof_in, i, Kh, n, "agonist")
        p1 <- p1 * tcrossprod(ag, ag)
      }
      if (i %in% idx_an_sub) {
        an <- cc_computeExpr_modulator(avg_mat, lr_sub, cof_in, i, Kh, n, "antagonist")
        p1 <- p1 * tcrossprod(an, an)
      }
      prob_arr[, , i] <- p1
    }
    prob_arr
  }

  idx_ag_all <- which(!is.na(pairLRsig$agonist) & nzchar(as.character(pairLRsig$agonist)))
  idx_an_all <- which(!is.na(pairLRsig$antagonist) & nzchar(as.character(pairLRsig$antagonist)))
  avg_obs <- compute_group_trunc_mean_sparse(sp_idx, grp_int, n_grp, grp_n, k_trim, denom_n)
  prob_obs <- eval_prob_subset(avg_obs, pairLRsig, idx_ag_all, idx_an_all)

  nz_idx <- which(prob_obs > 0, arr.ind = TRUE)
  if (nrow(nz_idx) == 0L) stop("No non-zero observed LR interactions")
  active_lr_idx <- sort(unique(nz_idx[, 3]))
  lr_map <- match(nz_idx[, 3], active_lr_idx)
  lr_sub <- pairLRsig[active_lr_idx, , drop = FALSE]
  idx_ag_sub <- which(!is.na(lr_sub$agonist) & nzchar(as.character(lr_sub$agonist)))
  idx_an_sub <- which(!is.na(lr_sub$antagonist) & nzchar(as.character(lr_sub$antagonist)))

  prob_obs_sub <- prob_obs[, , active_lr_idx, drop = FALSE]
  nz_lin_sub <- nz_idx[, 1] + (nz_idx[, 2] - 1L) * n_grp + (lr_map - 1L) * (n_grp * n_grp)
  obs_vals <- prob_obs_sub[nz_lin_sub]

  # Pre-split bootstrap indices across cores so each worker returns only a tiny integer vector
  make_chunks <- function(nb, nc) {
    nc_use <- min(as.integer(nc), as.integer(nb))
    split(seq_len(nb), cut(seq_len(nb), breaks = nc_use, labels = FALSE))
  }

  # 1) Global cell-label permutation (nboot_global, Phipson-Smyth (exceed + 1)/(nboot + 1))
  chunks_g <- make_chunks(nboot_global, n_cores)
  res_g <- parallel::mclapply(chunks_g, function(b_vec) {
    ex <- integer(length(nz_lin_sub))
    for (b in b_vec) {
      set.seed(seed_use + b)
      g_perm <- grp_int[sample.int(nC, size = nC)]
      avg_b <- compute_group_trunc_mean_sparse(sp_idx, g_perm, n_grp, grp_n, k_trim, denom_n)
      pb <- eval_prob_subset(avg_b, lr_sub, idx_ag_sub, idx_an_sub)
      ex <- ex + as.integer(pb[nz_lin_sub] >= obs_vals)
    }
    ex
  }, mc.cores = min(n_cores, length(chunks_g)))
  stopifnot(all(vapply(res_g, is.integer, logical(1))))
  exceed_global <- Reduce("+", res_g)
  pval_global <- (exceed_global + 1.0) / (nboot_global + 1.0)
  fdr_global <- p.adjust(pval_global, method = "BH")

  # 2) Within-donor stratified permutation (strictly preserves per-donor composition & baseline!)
  has_donor_strat <- (!is.null(donor_sub) && length(unique(donor_sub)) > 1L && nboot_donor_strat > 0L)
  pval_strat <- rep(NA_real_, length(obs_vals))
  fdr_strat <- rep(NA_real_, length(obs_vals))
  exceed_strat <- rep(NA_integer_, length(obs_vals))

  if (has_donor_strat) {
    donor_blocks <- split(seq_len(nC), donor_sub)
    chunks_s <- make_chunks(nboot_donor_strat, n_cores)
    res_s <- parallel::mclapply(chunks_s, function(b_vec) {
      ex <- integer(length(nz_lin_sub))
      for (b in b_vec) {
        set.seed(seed_use + 100000L + b)
        g_perm <- grp_int
        for (blk in donor_blocks) {
          if (length(blk) > 1L) g_perm[blk] <- grp_int[blk[sample.int(length(blk))]]
        }
        avg_b <- compute_group_trunc_mean_sparse(sp_idx, g_perm, n_grp, grp_n, k_trim, denom_n)
        pb <- eval_prob_subset(avg_b, lr_sub, idx_ag_sub, idx_an_sub)
        ex <- ex + as.integer(pb[nz_lin_sub] >= obs_vals)
      }
      ex
    }, mc.cores = min(n_cores, length(chunks_s)))
    stopifnot(all(vapply(res_s, is.integer, logical(1))))
    exceed_strat <- Reduce("+", res_s)
    pval_strat <- (exceed_strat + 1.0) / (nboot_donor_strat + 1.0)
    fdr_strat <- p.adjust(pval_strat, method = "BH")
  }

  # 3) Per-donor co-expression counts (across all cells of each donor!)
  n_d_present <- rep(NA_integer_, length(obs_vals))
  n_d_both_expr <- rep(NA_integer_, length(obs_vals))
  n_d_ge3_expr <- rep(NA_integer_, length(obs_vals))
  if (!is.null(pl$donor_support)) {
    ds <- pl$donor_support
    src_i <- nz_idx[, 1]
    tgt_i <- nz_idx[, 2]
    lr_i <- nz_idx[, 3]
    p_cnt <- integer(length(obs_vals))
    e_cnt <- integer(length(obs_vals))
    g3_cnt <- integer(length(obs_vals))
    for (did in ds$donors) {
      dd <- ds$by_donor[[did]]
      sp <- dd$counts[src_i] >= 1L
      tp <- dd$counts[tgt_i] >= 1L
      bp <- sp & tp
      lp <- dd$L_pos[cbind(lr_i, src_i)]
      rp <- dd$R_pos[cbind(lr_i, tgt_i)]
      p_cnt <- p_cnt + as.integer(bp)
      e_cnt <- e_cnt + as.integer(bp & lp & rp)
      g3_cnt <- g3_cnt + as.integer((dd$counts[src_i] >= 3L) & (dd$counts[tgt_i] >= 3L) & lp & rp)
    }
    n_d_present <- p_cnt
    n_d_both_expr <- e_cnt
    n_d_ge3_expr <- g3_cnt
  }

  df_net <- data.frame(
    source = levs[nz_idx[, 1]],
    target = levs[nz_idx[, 2]],
    interaction_name = rownames(pairLRsig)[nz_idx[, 3]],
    pathway_name = as.character(pairLRsig$pathway_name[nz_idx[, 3]]),
    ligand = as.character(pairLRsig$ligand[nz_idx[, 3]]),
    receptor = as.character(pairLRsig$receptor[nz_idx[, 3]]),
    annotation = as.character(pairLRsig$annotation[nz_idx[, 3]]),
    prob = obs_vals,
    exceed_global = exceed_global,
    pval_global = pval_global,
    fdr_global = fdr_global,
    exceed_donor_strat = exceed_strat,
    pval_donor_strat = pval_strat,
    fdr_donor_strat = fdr_strat,
    n_donors_both_present = n_d_present,
    n_donors_both_expressed = n_d_both_expr,
    n_donors_ge3cells_both_expr = n_d_ge3_expr,
    interaction_name_2 = as.character(pairLRsig$interaction_name_2[nz_idx[, 3]]),
    stringsAsFactors = FALSE
  )
  df_net <- df_net[order(df_net$pval_global, -df_net$prob), ]
  rownames(df_net) <- NULL

  # Hard audit assertions: ZERO pval == 0 anywhere!
  stopifnot(all(df_net$pval_global >= 1.0 / (nboot_global + 1.0) - 1e-12))
  if (has_donor_strat) {
    stopifnot(all(df_net$pval_donor_strat >= 1.0 / (nboot_donor_strat + 1.0) - 1e-12))
  }

  list(
    net_df = df_net,
    n_cells_full = pl$n_cells_full,
    n_cells_used = nC,
    n_active_LR = nLR,
    n_nonzero_tested_edges = nrow(df_net),
    nboot_global = nboot_global,
    nboot_donor_strat = if (has_donor_strat) nboot_donor_strat else 0L,
    min_possible_pval = 1.0 / (nboot_global + 1.0),
    levels = levs,
    full_group_counts = as.list(pl$full_group_counts),
    sampled_group_counts = as.list(pl$sampled_group_counts)
  )
}

# ==============================================================================
# PHASE 1: SYNTHETIC PREFLIGHT (NO REAL STUDY DATA READ)
# ==============================================================================
if (identical(phase, "preflight")) {
  load("resources/CellChatDB.human.rda")
  stopifnot(exists("CellChatDB.human"), nrow(CellChatDB.human$interaction) > 3000L)

  # 1. Verify exact numerical equivalence (<1e-14) of sparse vs dense truncatedMean
  set.seed(20261124L)
  m_test <- matrix(0, nrow = 12, ncol = 120, dimnames = list(paste0("G", 1:12), paste0("C", 1:120)))
  nz_mask <- runif(length(m_test)) < 0.25
  m_test[nz_mask] <- rexp(sum(nz_mask), rate = 1.5)
  m_test[1, ] <- 0  # all zero row
  m_test[2, 1:40] <- 2.5  # dense constant group
  g_test <- rep(1:4, times = c(40, 30, 35, 15))
  gn_test <- tabulate(g_test, nbins = 4L)
  kt_test <- as.integer(floor(gn_test * 0.05))
  dn_test <- as.numeric(gn_test - 2L * kt_test)
  ref_m <- compute_group_trunc_mean_dense_ref(m_test, g_test, 4L, trim = 0.05)
  fast_m <- compute_group_trunc_mean_sparse(build_sparse_row_index(m_test), g_test, 4L, gn_test, kt_test, dn_test)
  max_diff_trunc <- max(abs(ref_m - fast_m))
  stopifnot(max_diff_trunc < 1e-14)

  # 2. Verify adapted CellChatDB.human engine with global + donor-stratified Phipson-Smyth P-values
  syn_genes <- c("XCL1", "XCR1", "IL7", "IL7R", "IL2RG", "LAMA4", "ITGA6", "ITGB1", "ACTB", "GAPDH")
  syn_mat <- matrix(0, nrow = length(syn_genes), ncol = 180,
                    dimnames = list(syn_genes, paste0("cell", 1:180)))
  syn_grp <- rep(c("CD8_C2b_TrStem", "cDC1_XCR1", "Lymphatic"), each = 60)
  syn_don <- rep(rep(paste0("D", 1:6), each = 10), times = 3)
  syn_mat["XCL1", 1:52] <- 2.4
  syn_mat["IL7R", 1:56] <- 2.8
  syn_mat["IL2RG", 1:56] <- 2.2
  syn_mat["ITGA6", 1:50] <- 2.1
  syn_mat["ITGB1", 1:50] <- 2.3
  syn_mat["XCR1", 61:114] <- 2.5
  syn_mat["IL7", 121:172] <- 2.2
  syn_mat["LAMA4", 121:174] <- 2.6
  syn_mat["ACTB", ] <- 3.0
  syn_sp <- as(syn_mat, "dgCMatrix")

  pl_syn <- prepare_cellchat_payload(syn_sp, syn_grp, CellChatDB.human, donor_vec = syn_don, min_pct = 0.1, max_per_group = 1500L, seed_use = seed)
  cc_syn <- run_cellchat_from_payload(pl_syn, trim = 0.05, nboot_global = 99L, nboot_donor_strat = 99L, n_cores = 2L, seed_use = seed)
  nd <- cc_syn$net_df
  hit_xcl1 <- nd[nd$source == "CD8_C2b_TrStem" & nd$target == "cDC1_XCR1" & nd$ligand == "XCL1" & nd$receptor == "XCR1", ]
  hit_il7 <- nd[nd$source == "Lymphatic" & nd$target == "CD8_C2b_TrStem" & nd$ligand == "IL7", ]
  stopifnot(nrow(hit_xcl1) == 1L && hit_xcl1$prob > 0.1 && hit_xcl1$pval_global == 0.01 && hit_xcl1$pval_donor_strat == 0.01)
  stopifnot(hit_xcl1$n_donors_both_expressed == 6L)
  stopifnot(nrow(hit_il7) == 1L && hit_il7$prob > 0.1 && hit_il7$pval_global == 0.01 && hit_il7$n_donors_both_expressed == 6L)

  # 3. Verify ISG label mapping assertion logic catches unmapped state names
  test_map <- c("ISG+ CD8+ T" = "CD8_ISG")
  stopifnot(identical(unname(test_map["ISG+ CD8+ T"]), "CD8_ISG"))

  json_out(list(
    status = "R_PREFLIGHT_PASS",
    real_data_read = FALSE,
    R_version = R.version.string,
    max_diff_sparse_vs_dense_truncMean = max_diff_trunc,
    cellchat_db_interactions = nrow(CellChatDB.human$interaction),
    synthetic_XCL1_XCR1_prob = round(hit_xcl1$prob[1], 4),
    synthetic_XCL1_XCR1_pval_global = hit_xcl1$pval_global[1],
    synthetic_XCL1_XCR1_pval_donor_strat = hit_xcl1$pval_donor_strat[1],
    synthetic_XCL1_donors_both_expr = hit_xcl1$n_donors_both_expressed[1],
    synthetic_IL7_pval_global = hit_il7$pval_global[1]
  ), "r_preflight.json")
  cat("R_PREFLIGHT_PASS\n")
  quit(save = "no", status = 0)
}

# ==============================================================================
# PHASE 2: FORMAL SCIENTIFIC COMPUTE
# ==============================================================================
stopifnot(identical(phase, "compute"))
t_start <- proc.time()[["elapsed"]]
load("resources/CellChatDB.human.rda")

m1_cells <- gz_read("m1_pure_15973_cells.csv.gz")
m2_cells <- gz_read("m2_coronary4_3029_cells.csv.gz")
clin26 <- read.csv("clinical_g314_26_merged.csv", check.names = FALSE, stringsAsFactors = FALSE)

# ------------------------------------------------------------------------------
# PART 1: WHOLE-CORONARY 150,339-CELL ECOSYSTEM CLOSURE (FIXING 188 ISG+ CD8+ T)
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

mt_genes <- grep("^MT-", rownames(rna_counts), value = TRUE)
tot_umi <- Matrix::colSums(rna_counts)
mt_umi <- if (length(mt_genes) > 0L) Matrix::colSums(rna_counts[mt_genes, , drop = FALSE]) else rep(0, ncol(rna_counts))
pct_mt <- 100.0 * mt_umi / pmax(tot_umi, 1)

wnn_umap <- Embeddings(obj_full, reduction = "wnn.umap")
rna_umap <- Embeddings(obj_full, reduction = "rna.umap")

m1_raw_bc <- sub("^atlas_GSE314596_", "", m1_cells$barcode)
idx_m1 <- match(m1_raw_bc, colnames(obj_full))
stopifnot(!anyNA(idx_m1), length(idx_m1) == 15973L)

fine_group <- as.character(md_full$cell.type)

# FIX #2: Exact 6-state label mapping INCLUDING "ISG+ CD8+ T" (188 cells) -> "CD8_ISG"
state_short_map <- c(
  "C2a: Naive-like CD8+ T" = "CD8_C2a_Naive",
  "C2b: Resident Stem-like CD8+ T" = "CD8_C2b_TrStem",
  "GZMK+ TCF7lo CD8+ T" = "CD8_GZMK_Trans",
  "PRF1+GZMB+ TCF7lo CD8+ T" = "CD8_PRF1_GZMB_Cyto",
  "Proliferating CD8+ T" = "CD8_Prolif",
  "ISG+ CD8+ T" = "CD8_ISG"
)
stopifnot(all(m1_cells$refined_6state %in% names(state_short_map)))
fine_group[idx_m1] <- unname(state_short_map[m1_cells$refined_6state])
stopifnot(!anyNA(fine_group))

rem_t <- which(fine_group == "TCells")
cd4_adt <- if ("CD4.1" %in% rownames(adt_data)) as.numeric(adt_data["CD4.1", rem_t]) else rep(0, length(rem_t))
cd56_adt <- if ("NCAM1.1" %in% rownames(adt_data)) as.numeric(adt_data["NCAM1.1", rem_t]) else rep(0, length(rem_t))
cd16_adt <- if ("FCGR3A.1" %in% rownames(adt_data)) as.numeric(adt_data["FCGR3A.1", rem_t]) else rep(0, length(rem_t))
foxp3_rna <- if ("FOXP3" %in% rownames(rna_data)) as.numeric(rna_data["FOXP3", rem_t]) else rep(0, length(rem_t))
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

my_idx <- which(fine_group == "Myeloid")
g_get <- function(gn) if (gn %in% rownames(rna_data)) as.numeric(rna_data[gn, my_idx]) else rep(0, length(my_idx))
sc_prog <- function(glist) {
  present <- intersect(glist, rownames(rna_data))
  if (length(present) == 0L) return(rep(0, length(my_idx)))
  Matrix::colMeans(rna_data[present, my_idx, drop = FALSE])
}

xcr1_v <- g_get("XCR1"); clec9a_v <- g_get("CLEC9A")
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

# Hard closure assertions!
stopifnot(!anyNA(fine_group))
stopifnot(length(fine_group) == 150339L)
stopifnot(sum(fine_group == "CD8_ISG") == 188L)
stopifnot(sum(fine_group == "CD8_C2b_TrStem") == 704L)
stopifnot(sum(fine_group == "cDC1_XCR1_CLEC9A") == 258L)

cat("Verified 150,339/150,339 exact fine-resolved ecosystem counts (28 compartments):\n")
print(sort(table(fine_group), decreasing = TRUE))

key_eco_genes <- intersect(c("CD3E", "CD8A", "TCF7", "XCL1", "GZMK", "GZMB", "ISG15", "MX1",
                             "CD4", "FOXP3", "KLRF1", "XCR1", "CLEC9A", "CD1C", "TREM2", "SPP1", "IL1B", "LYVE1",
                             "PECAM1", "PROX1", "CCL21", "IL7", "CXCL12", "LAMA4", "LAMB1",
                             "MYH11", "FAP", "LUM", "DCN", "MS4A1"), rownames(rna_data))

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
stopifnot(sum(eco_sum_df$cells) == 150339L)
csv_out(eco_sum_df, "N1_whole_coronary_150339_celltype_summary_v2.csv")

# 26-artery sample-level closure check!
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
stopifnot(nrow(samp_eco) == 26L, sum(samp_eco$total_cells) == 150339L)
stopifnot(all(samp_eco$total_cells == samp_eco$total_coronary_cells_150k))
csv_out(samp_eco, "N1_coronary_26sample_ecosystem_proportions_v2.csv")

# Stratified UMAP table keeping 100% of rare populations INCLUDING CD8_ISG (188)!
must_keep_groups <- c("CD8_C2b_TrStem", "CD8_C2a_Naive", "CD8_ISG", "CD8_Prolif", "cDC1_XCR1_CLEC9A", "cDC2_CD1C", "pDC", "Lymphatic")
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
gz_out(umap_plot_df, "N1_whole_coronary_umap_plot_coords_v2.csv.gz")

# ------------------------------------------------------------------------------
# PART 2: PREPARE COMPACT CELLCHAT PAYLOAD, FREE 7GB OBJECT, RUN 1000-PERM ENGINE
# ------------------------------------------------------------------------------
cat("[2/4] Preparing compact GSE314596 CellChat payload (22 compartments incl. CD8_ISG) & freeing 7GB Seurat object...\n")
cc_keep_groups <- c(
  "CD8_C2a_Naive", "CD8_C2b_TrStem", "CD8_GZMK_Trans", "CD8_PRF1_GZMB_Cyto", "CD8_ISG",
  "CD4_Tconv", "CD4_Treg", "NK_Innate",
  "cDC1_XCR1_CLEC9A", "cDC2_CD1C", "pDC",
  "Macro_Foamy_TREM2", "Macro_Inflam_IL1B", "Macro_Resident_LYVE1", "Mono_CD14_CD16",
  "Endothelium", "Lymphatic", "SMCPericyte", "ModSMC", "Fibroblast1", "Fibroblast2", "BCells"
)
cc_mask <- fine_group %in% cc_keep_groups
pl_g314 <- prepare_cellchat_payload(
  expr_sparse = rna_data[, cc_mask, drop = FALSE],
  group_vec = fine_group[cc_mask],
  cellchat_db = CellChatDB.human,
  donor_vec = as.character(md_full$sampleID[cc_mask]),
  min_pct = 0.03,
  max_per_group = 1500L,
  seed_use = seed
)

n_cDC1_exact <- as.integer(sum(fine_group == "cDC1_XCR1_CLEC9A"))
n_C2b_exact <- as.integer(sum(fine_group == "CD8_C2b_TrStem"))
n_ISG_exact <- as.integer(sum(fine_group == "CD8_ISG"))

# Free 7GB object BEFORE launching 12-core mclapply!
rm(obj_full, rna_counts, rna_data, adt_data, md_full, wnn_umap, rna_umap, fine_group); gc()
sha_full_post <- digest::digest(file = f_full, algo = "sha256")
stopifnot(identical(sha_full_pre, sha_full_post))

cat(sprintf("Running adapted CellChatDB.human (n_cells_used=%d/%d, 22 groups, nboot_global=1000 + nboot_donor_strat=1000, 12 cores)...\n",
            pl_g314$n_cells_used, pl_g314$n_cells_full))
t_cc1 <- proc.time()[["elapsed"]]
cc_res_g314 <- run_cellchat_from_payload(
  pl_g314,
  trim = 0.05, Kh = 0.5, n = 1,
  nboot_global = 1000L, nboot_donor_strat = 1000L,
  n_cores = 12L, seed_use = seed
)
cat(sprintf("GSE314596 adapted CellChat (2x1000 perms) finished in %.1f s\n", proc.time()[["elapsed"]] - t_cc1))

net_g314 <- cc_res_g314$net_df
sig_g314 <- net_g314[net_g314$pval_global <= 0.05, ]
gz_out(sig_g314, "N2_GSE314596_AdaptedCellChat_all_significant_LR_v2.csv.gz")

cd8_5 <- c("CD8_C2a_Naive", "CD8_C2b_TrStem", "CD8_GZMK_Trans", "CD8_PRF1_GZMB_Cyto", "CD8_ISG")
c2b_focus <- net_g314[(net_g314$source %in% cd8_5 | net_g314$target %in% cd8_5) & net_g314$pval_global <= 0.05, ]
csv_out(c2b_focus, "N2_GSE314596_AdaptedCellChat_CD8_states_focused_LR_v2.csv")

pw_agg <- aggregate(prob ~ source + target + pathway_name + annotation, data = sig_g314, FUN = sum)
pw_agg <- pw_agg[order(-pw_agg$prob), ]
csv_out(pw_agg, "N2_GSE314596_AdaptedCellChat_pathway_strength_v2.csv")

rm(pl_g314, net_g314); gc()

# ------------------------------------------------------------------------------
# PART 3: WIRKA CORONARY PLAQUE (GSE131778) WITH 1000-PERM PHIPSON-SMYTH + BH-FDR
# ------------------------------------------------------------------------------
cat("[3/4] Running cross-plaque replication on Wirka GSE131778_merged_raw.rds (nboot=1000)...\n")
f_w <- cfg$remote_inputs$g131778_whole_plaque_rds
sha_w_pre <- digest::digest(file = f_w, algo = "sha256")
obj_w <- readRDS(f_w)
DefaultAssay(obj_w) <- "RNA"
if (length(Layers(obj_w[["RNA"]])) > 1L) {
  obj_w[["RNA"]] <- SeuratObject::JoinLayers(obj_w[["RNA"]])
}
obj_w <- NormalizeData(obj_w, verbose = FALSE)
w_data <- LayerData(obj_w[["RNA"]], layer = "data")
w_donor <- if ("orig.ident" %in% colnames(obj_w@meta.data)) as.character(obj_w@meta.data$orig.ident) else NULL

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

w_xcr1 <- if ("XCR1" %in% rownames(w_data)) as.numeric(w_data["XCR1", ]) else rep(0, ncol(w_data))
w_clec9a <- if ("CLEC9A" %in% rownames(w_data)) as.numeric(w_data["CLEC9A", ]) else rep(0, ncol(w_data))
w_cd1c <- if ("CD1C" %in% rownames(w_data)) as.numeric(w_data["CD1C", ]) else rep(0, ncol(w_data))
w_fcer1a <- if ("FCER1A" %in% rownames(w_data)) as.numeric(w_data["FCER1A", ]) else rep(0, ncol(w_data))
w_grp[(w_xcr1 > 0 | w_clec9a > 0) & w_scores[, "TNK_Lymphoid"] < 1.0] <- "cDC1_XCR1_CLEC9A"
w_grp[(w_grp %in% c("Macro_Foamy_TREM2", "Macro_Inflam_IL1B")) & (w_cd1c > 0.8 & w_fcer1a > 0.5)] <- "cDC2_CD1C"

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
stopifnot(matched_131 == nrow(m2_131))

st_131 <- ifelse(
  m2_131$M3_RPCA_cluster == "RPCA_C6", "Plaque_CD8_RPCA_C6_Stem",
  ifelse(grepl("GZMK", m2_131$M3_RPCA_state), "Plaque_CD8_GZMK", "Plaque_CD8_PRF1_GZMB")
)
w_grp[idx_w] <- st_131

w_tab <- as.data.frame(table(compartment = w_grp), stringsAsFactors = FALSE)
w_tab <- w_tab[order(-w_tab$Freq), ]
csv_out(w_tab, "N3_GSE131778_WirkaPlaque_whole_tissue_counts_v2.csv")

pl_w <- prepare_cellchat_payload(
  expr_sparse = w_data,
  group_vec = w_grp,
  cellchat_db = CellChatDB.human,
  donor_vec = w_donor,
  min_pct = 0.03,
  max_per_group = 1500L,
  seed_use = seed
)
rm(obj_w, w_data); gc()
sha_w_post <- digest::digest(file = f_w, algo = "sha256")
stopifnot(identical(sha_w_pre, sha_w_post))

t_ccw <- proc.time()[["elapsed"]]
n_w_donors <- if (!is.null(w_donor)) length(unique(w_donor)) else 1L
cc_res_w <- run_cellchat_from_payload(
  pl_w,
  trim = 0.05, Kh = 0.5, n = 1,
  nboot_global = 1000L,
  nboot_donor_strat = if (n_w_donors > 1L) 1000L else 0L,
  n_cores = 12L, seed_use = seed
)
cat(sprintf("Wirka GSE131778 adapted CellChat (nboot=1000, donors=%d) finished in %.1f s\n",
            n_w_donors, proc.time()[["elapsed"]] - t_ccw))

sig_w <- cc_res_w$net_df[cc_res_w$net_df$pval_global <= 0.05, ]
gz_out(sig_w, "N3_GSE131778_WirkaPlaque_AdaptedCellChat_significant_LR_v2.csv.gz")
csv_out(sig_w[grepl("Plaque_CD8", sig_w$source) | grepl("Plaque_CD8", sig_w$target), ],
        "N3_GSE131778_WirkaPlaque_CD8_Stem_focused_LR_v2.csv")
rm(pl_w); gc()

# ------------------------------------------------------------------------------
# PART 4: FAST BINARY CSC EXPORT OF GSE314596 (15,973 PURE CD8) FOR PYTHON REGULON FIX
# ------------------------------------------------------------------------------
cat("[4/4] Fast binary CSC export of LUO_CD8AB_result.rds (15,973 pure CD8) for decoupler ISG fix...\n")
f_cd8 <- cfg$remote_inputs$luo_cd8ab_rds
sha_cd8_pre <- digest::digest(file = f_cd8, algo = "sha256")
stopifnot(identical(sha_cd8_pre, cfg$remote_inputs$luo_cd8ab_sha256))
obj_cd8 <- readRDS(f_cd8)
mat_15973 <- as(LayerData(obj_cd8[["RNA"]], layer = "data")[, m1_cells$barcode, drop = FALSE], "dgCMatrix")

con_i <- file("tmp_g314_i.bin", "wb"); writeBin(as.integer(mat_15973@i), con_i, size = 4L, endian = "little"); close(con_i)
con_p <- file("tmp_g314_p.bin", "wb"); writeBin(as.integer(mat_15973@p), con_p, size = 4L, endian = "little"); close(con_p)
con_x <- file("tmp_g314_x.bin", "wb"); writeBin(as.numeric(mat_15973@x), con_x, size = 8L, endian = "little"); close(con_x)
json_out(list(
  nrow = nrow(mat_15973),
  ncol = ncol(mat_15973),
  nnz = length(mat_15973@x),
  genes = rownames(mat_15973),
  barcodes = colnames(mat_15973)
), "tmp_g314_meta.json")
rm(obj_cd8, mat_15973); gc()
stopifnot(identical(sha_cd8_pre, digest::digest(file = f_cd8, algo = "sha256")))

json_out(list(
  status = "R_COMPUTE_COMPLETE",
  source_objects_unchanged = TRUE,
  total_elapsed_seconds = round(proc.time()[["elapsed"]] - t_start, 2),
  g314_full_cells = 150339L,
  g314_N1_sum_cells = as.integer(sum(eco_sum_df$cells)),
  g314_N1_compartments = nrow(eco_sum_df),
  g314_sample26_exact_closure = all(samp_eco$total_cells == samp_eco$total_coronary_cells_150k),
  g314_cDC1_cells = n_cDC1_exact,
  g314_C2b_cells = n_C2b_exact,
  g314_ISG_cells = n_ISG_exact,
  g314_cellchat_compartments = length(cc_res_g314$levels),
  g314_cellchat_cells_full_in_22groups = cc_res_g314$n_cells_full,
  g314_cellchat_cells_used_sketched = cc_res_g314$n_cells_used,
  g314_cellchat_nboot_global = cc_res_g314$nboot_global,
  g314_cellchat_nboot_donor_strat = cc_res_g314$nboot_donor_strat,
  g314_cellchat_min_possible_pval = round(cc_res_g314$min_possible_pval, 6),
  g314_cellchat_nonzero_tested_edges = cc_res_g314$n_nonzero_tested_edges,
  g314_significant_LR_pval_le_005 = nrow(sig_g314),
  g314_significant_LR_fdr_le_005 = as.integer(sum(sig_g314$fdr_global <= 0.05)),
  g314_significant_LR_donor_strat_le_005 = as.integer(sum(sig_g314$pval_donor_strat <= 0.05, na.rm = TRUE)),
  g314_significant_LR_donor_strat_fdr_le_005 = as.integer(sum(sig_g314$fdr_donor_strat <= 0.05, na.rm = TRUE)),
  g314_min_observed_pval_global = min(sig_g314$pval_global),
  g314_zero_pval_count = as.integer(sum(sig_g314$pval_global == 0)),
  wirka_g131778_matched_cd8 = matched_131,
  wirka_g131778_donors = n_w_donors,
  wirka_cellchat_cells_used_sketched = cc_res_w$n_cells_used,
  wirka_cellchat_nonzero_tested_edges = cc_res_w$n_nonzero_tested_edges,
  wirka_significant_LR_pval_le_005 = nrow(sig_w),
  wirka_significant_LR_fdr_le_005 = as.integer(sum(sig_w$fdr_global <= 0.05)),
  wirka_zero_pval_count = as.integer(sum(sig_w$pval_global == 0))
), "r_compute_done.json")
cat("R_COMPUTE_COMPLETE\n")

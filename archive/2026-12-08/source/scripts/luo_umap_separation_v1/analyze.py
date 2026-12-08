"""Remote preflight + parallel Python UMAP + protein GMM adjudication + arm evaluation."""
from pathlib import Path
import os, sys, json, hashlib, subprocess, concurrent.futures, multiprocessing

os.environ.update(OMP_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1', MKL_NUM_THREADS='1', NUMBA_NUM_THREADS='1')
import numpy as np
import pandas as pd
from sklearn.neighbors import NearestNeighbors
from sklearn.metrics import silhouette_score, adjusted_rand_score, normalized_mutual_info_score
from sklearn.mixture import GaussianMixture
from scipy.stats import spearmanr, wilcoxon


def sha(p: Path) -> str:
    with p.open('rb') as f:
        return hashlib.file_digest(f, 'sha256').hexdigest()


def dump(p: Path, obj):
    p.write_text(json.dumps(obj, indent=2, ensure_ascii=False), encoding='utf-8')


def run_umap_job(job):
    import umap, numba
    name, x, umap_cfg, min_dist, seed = job
    assert numba.get_num_threads() == 1
    params = dict(
        n_neighbors=int(umap_cfg['n_neighbors']),
        min_dist=float(min_dist),
        spread=float(umap_cfg['spread']),
        metric=str(umap_cfg['metric']),
        n_epochs=int(umap_cfg['n_epochs']),
        learning_rate=float(umap_cfg['learning_rate']),
        repulsion_strength=float(umap_cfg['repulsion_strength']),
        negative_sample_rate=int(umap_cfg['negative_sample_rate']),
        set_op_mix_ratio=float(umap_cfg['set_op_mix_ratio']),
        local_connectivity=float(umap_cfg['local_connectivity']),
        init=str(umap_cfg['init']),
        n_components=2,
        random_state=int(seed),
        n_jobs=1,
        verbose=False,
    )
    z = umap.UMAP(**params).fit_transform(x)
    assert z.shape == (len(x), 2) and np.isfinite(z).all()
    return name, z


def run_umap_pool(jobs, max_workers=2):
    ctx = multiprocessing.get_context('spawn')
    with concurrent.futures.ProcessPoolExecutor(max_workers=max_workers, mp_context=ctx) as pool:
        for res in pool.map(run_umap_job, jobs):
            yield res


def knn20(x: np.ndarray, metric='euclidean') -> np.ndarray:
    nn = NearestNeighbors(n_neighbors=21, metric=metric, n_jobs=1).fit(x).kneighbors(x, return_distance=False)
    out = np.empty((len(x), 20), dtype=np.int64)
    for i in range(len(x)):
        row = nn[i]
        row = row[row != i][:20]
        out[i] = row
    return out


def gini_mean_abs_diff(v: np.ndarray) -> float:
    v = np.asarray(v, dtype=np.float64)
    n = len(v)
    if n < 2:
        return 0.0
    s = np.sort(v)
    coef = 2.0 * np.arange(n, dtype=np.float64) - n + 1.0
    return float(2.0 * np.dot(coef, s) / (n * (n - 1)))


def subsampled_silhouette(x: np.ndarray, labels: np.ndarray, seed: int = 20260827, max_n: int = 5000, min_each: int = 10):
    y = np.asarray(labels)
    u, c = np.unique(y, return_counts=True)
    keep_u = u[c >= min_each]
    if len(keep_u) < 2:
        return None
    m = np.isin(y, keep_u)
    x2, y2 = x[m], y[m]
    if len(x2) > max_n:
        rng = np.random.default_rng(seed)
        idx = rng.choice(len(x2), size=max_n, replace=False)
        x2, y2 = x2[idx], y2[idx]
    if len(np.unique(y2)) < 2:
        return None
    return float(silhouette_score(x2, y2, metric='euclidean'))


def fit_bimodal_threshold(vals: np.ndarray, seed: int, min_sep_sd: float = 1.0):
    v = np.asarray(vals, dtype=np.float64)
    v = v[np.isfinite(v)]
    if len(v) < 30 or np.std(v) < 1e-6:
        return float(np.median(v)) if len(v) else 0.5, False, 0.0
    # Fit on positive/expressed or full distribution if enough spread
    gmm = GaussianMixture(n_components=2, covariance_type='full', random_state=seed, n_init=3)
    gmm.fit(v.reshape(-1, 1))
    means = gmm.means_.ravel()
    stds = np.sqrt(gmm.covariances_.ravel())
    order = np.argsort(means)
    m0, m1 = float(means[order[0]]), float(means[order[1]])
    s0, s1 = float(stds[order[0]]), float(stds[order[1]])
    sep = (m1 - m0) / max(np.sqrt(0.5 * (s0 ** 2 + s1 ** 2)), 1e-6)
    grid = np.linspace(m0, m1, 400).reshape(-1, 1)
    post = gmm.predict_proba(grid)[:, order[1]]
    thr = float(grid[np.argmin(np.abs(post - 0.5)), 0])
    return thr, bool(sep >= min_sep_sd), float(sep)


def preflight(r: Path, cfg: dict):
    subprocess.run(['/usr/local/bin/Rscript', 'pipeline.R', 'preflight', str(r)], cwd=r, check=True)
    syn_h = pd.read_csv(r / 'synthetic_harmony.csv').iloc[:, 1:].to_numpy(np.float64)
    jobs = [
        ('SYN_d03', syn_h, cfg['umap'], 0.3, cfg['seed']),
        ('SYN_d01', syn_h, cfg['umap'], 0.1, cfg['seed']),
    ]
    res = dict(run_umap_pool(jobs, max_workers=int(cfg['resources']['umap_workers'])))
    assert set(res) == {'SYN_d03', 'SYN_d01'}
    nn = knn20(syn_h)
    assert nn.shape == (len(syn_h), 20)
    rng = np.random.default_rng(cfg['seed'])
    bimod = np.concatenate([rng.normal(0.2, 0.15, 150), rng.normal(2.2, 0.3, 150)])
    thr, ok, sep = fit_bimodal_threshold(bimod, cfg['seed'], 1.0)
    assert ok and 0.5 < thr < 1.8
    d_exact = np.mean(np.abs(bimod[:, None] - bimod[None, :])[~np.eye(len(bimod), dtype=bool)])
    assert abs(gini_mean_abs_diff(bimod) - d_exact) < 1e-12

    import importlib.metadata as md
    staged = ['pipeline.R', 'analyze.py', 'config.json', 'inputs/cells.csv', 'inputs/patients.csv']
    dump(r / 'preflight.json', dict(
        status='PREFLIGHT_PASS',
        synthetic_only=True,
        real_rds_read=False,
        umap_workers=int(cfg['resources']['umap_workers']),
        python=sys.version,
        executable=sys.executable,
        versions={p: md.version(p) for p in ['umap-learn', 'numpy', 'pandas', 'scipy', 'scikit-learn', 'numba']},
        hashes={n: sha(r / n) for n in staged},
    ))
    print('PREFLIGHT_PASS', flush=True)


def run_protein_adjudication(r: Path, cfg: dict):
    adt = pd.read_csv(r / 'gse314596_cd8_adt_clr.csv.gz')
    pat = pd.read_csv(r / 'inputs/patients.csv')
    cells = pd.read_csv(r / 'inputs/cells.csv')
    qc = pd.read_csv(r / 'cd8_qc_flags.csv.gz', usecols=['barcode', 'any_exclude'])
    wnn = pd.read_csv(r / 'gse314596_wnn_results.csv.gz', usecols=['barcode', 'wnn_cluster', 'RNA_weight', 'ADT_weight'])

    df = adt.merge(pat, left_on='barcode', right_on='cell_key', validate='one_to_one')
    df = df.merge(cells[['barcode', 'sample_batch', 'new_cluster', 'nCount_RNA', 'nFeature_RNA']], on='barcode', validate='one_to_one')
    df = df.merge(qc, on='barcode', validate='one_to_one')
    df = df.merge(wnn, on='barcode', how='left', validate='one_to_one')
    assert len(df) == 13330

    # Per-patient cluster-blind 2-component GMM gating on core memory/differentiation proteins
    gate_markers = [m for m in cfg['gating']['markers'] if f'CLR_{m}' in df.columns]
    pooled_thr = {}
    for m in gate_markers:
        thr_p, ok_p, sep_p = fit_bimodal_threshold(df[f'CLR_{m}'].to_numpy(), cfg['seed'], cfg['gating']['min_separation_sd'])
        pooled_thr[m] = thr_p

    gate_rows = []
    for m in gate_markers:
        df[f'pos_{m}'] = False
    for pt, g in df.groupby('patient', sort=True):
        idx = g.index
        for m in gate_markers:
            vals = g[f'CLR_{m}'].to_numpy()
            if len(vals) >= int(cfg['gating']['min_patient_cells']):
                thr, ok, sep = fit_bimodal_threshold(vals, cfg['seed'], float(cfg['gating']['min_separation_sd']))
                used_thr = thr if ok else pooled_thr[m]
                rule_used = 'patient_GMM_2comp' if ok else 'pooled_GMM_fallback_low_sep'
            else:
                used_thr = pooled_thr[m]
                ok, sep = False, 0.0
                rule_used = 'pooled_GMM_fallback_small_n'
            # Guard against extreme degenerate thresholds
            used_thr = float(np.clip(used_thr, 0.35, 2.80))
            df.loc[idx, f'pos_{m}'] = df.loc[idx, f'CLR_{m}'] >= used_thr
            gate_rows.append(dict(patient=pt, n_cells=len(vals), marker=m, threshold_clr=used_thr,
                                  patient_bimodal_ok=ok, separation_sd=sep, rule_used=rule_used,
                                  pct_positive=float((vals >= used_thr).mean())))
    pd.DataFrame(gate_rows).to_csv(r / 'adt_patient_gmm_thresholds.csv', index=False)

    # Canonical operational T-cell surface phenotype (CD45RA x CCR7 x CD95/FAS)
    ra = df['pos_CD45RA'].to_numpy()
    ccr7 = df['pos_CCR7.1'].to_numpy()
    fas = df['pos_FAS.1'].to_numpy()
    pheno = np.where(
        ra & ccr7 & (~fas), 'Naive_true_CD45RAp_CCR7p_CD95n',
        np.where(
            ra & ccr7 & fas, 'TSCM_like_CD45RAp_CCR7p_CD95p',
            np.where(
                (~ra) & ccr7, 'Tcm_CD45RAn_CCR7p',
                np.where((~ra) & (~ccr7), 'Tem_CD45RAn_CCR7n', 'Temra_CD45RAp_CCR7n')
            )
        )
    )
    df['adt_memory_subset'] = pheno
    keep_cols = ['barcode', 'patient', 'sample_batch', 'new_cluster', 'wnn_cluster', 'any_exclude',
                 'ADT_UMI', 'adt_memory_subset'] + [f'pos_{m}' for m in gate_markers]
    df[keep_cols].to_csv(r / 'gse314596_adt_cell_phenotypes.csv.gz', index=False)

    # Cluster x protein summary (both H30 new_cluster and WNN wnn_cluster on clean cells)
    prot_cols = [c for c in df.columns if c.startswith('CLR_')]
    summ_rows = []
    for scheme, sub_df in [('H30_all_13330', df), ('H30_clean', df[~df.any_exclude]), ('WNN_clean', df[df.wnn_cluster.notna()])]:
        gcol = 'wnn_cluster' if scheme == 'WNN_clean' else 'new_cluster'
        for cl, grp in sub_df.groupby(gcol, sort=True):
            row = dict(scheme=scheme, cluster=cl, n_cells=len(grp), n_patients=grp['patient'].nunique(),
                       median_ADT_UMI=float(grp['ADT_UMI'].median()))
            for pc in prot_cols:
                row[f'median_{pc}'] = float(grp[pc].median())
                row[f'mean_{pc}'] = float(grp[pc].mean())
            for m in gate_markers:
                row[f'pct_pos_{m}'] = float(grp[f'pos_{m}'].mean())
            summ_rows.append(row)
    pd.DataFrame(summ_rows).to_csv(r / 'adt_cluster_protein_summary.csv', index=False)

    # Subset composition per cluster
    comp_rows = []
    for scheme, sub_df in [('H30_all_13330', df), ('H30_clean', df[~df.any_exclude]), ('WNN_clean', df[df.wnn_cluster.notna()])]:
        gcol = 'wnn_cluster' if scheme == 'WNN_clean' else 'new_cluster'
        ct = pd.crosstab(sub_df[gcol], sub_df['adt_memory_subset'])
        pct = ct.div(ct.sum(axis=1), axis=0)
        for cl in ct.index:
            for ph in ct.columns:
                comp_rows.append(dict(scheme=scheme, cluster=cl, adt_memory_subset=ph,
                                      n_cells=int(ct.loc[cl, ph]), fraction=float(pct.loc[cl, ph])))
    pd.DataFrame(comp_rows).to_csv(r / 'adt_cluster_subset_composition.csv', index=False)

    # Paired within-patient contrasts for key cluster comparisons (C7 vs REST, C9 vs C1/C0/C7, C3 vs C1, C8 vs REST, C2 vs C5)
    key_prots = ['CD45RA', 'CD45RO', 'CCR7.1', 'SELL.1', 'IL7R.1', 'CD27.1', 'CD28.1', 'FAS.1', 'CD44.1',
                 'PDCD1.1', 'TIGIT.1', 'KLRG1.1', 'B3GAT1.1', 'CX3CR1.1', 'FCGR3A.1', 'HLA-DR', 'CD38.1',
                 'CD19.1', 'MS4A1.1', 'CD4.1', 'CD8A.1']
    key_prots = [p for p in key_prots if f'CLR_{p}' in df.columns]
    min_c = int(cfg['contrast_min_cells'])
    contrast_rows = []
    for ca, cb in cfg['contrasts']:
        for p in key_prots:
            col = f'CLR_{p}'
            diffs = []
            for pt, grp in df.groupby('patient'):
                ga = grp.loc[grp.new_cluster == ca, col]
                gb = grp.loc[grp.new_cluster != ca, col] if cb == 'REST' else grp.loc[grp.new_cluster == cb, col]
                if len(ga) >= min_c and len(gb) >= min_c:
                    diffs.append(float(ga.median() - gb.median()))
            if len(diffs) >= 3:
                arr = np.asarray(diffs)
                nz = arr[arr != 0]
                pval = float(wilcoxon(nz).pvalue) if len(nz) >= 5 else None
                contrast_rows.append(dict(
                    cluster_a=ca, cluster_b=cb, protein=p, n_paired_patients=len(arr),
                    median_diff_CLR=float(np.median(arr)), mean_diff_CLR=float(np.mean(arr)),
                    same_sign_fraction=float(max((arr > 0).mean(), (arr < 0).mean())),
                    wilcoxon_p_descriptive=pval
                ))
    pd.DataFrame(contrast_rows).to_csv(r / 'adt_paired_donor_contrasts.csv', index=False)
    return df


def assign_arm_states(clean_df: pd.DataFrame, rna_expr: pd.DataFrame, cluster_vec: np.ndarray, state_map_7: dict, maj_thr: float):
    old_s7 = clean_df['new_cluster'].map(state_map_7).to_numpy()
    mapped = {}
    rows = []
    for cl in sorted(np.unique(cluster_vec)):
        m = cluster_vec == cl
        n = int(m.sum())
        vc = pd.Series(old_s7[m]).value_counts()
        top_state = str(vc.index[0])
        top_frac = float(vc.iloc[0] / n)
        top_old_cl = str(clean_df.loc[m, 'new_cluster'].value_counts().index[0])
        ds_vc = clean_df.loc[m, 'dataset'].value_counts()
        top_ds = str(ds_vc.index[0])
        top_ds_frac = float(ds_vc.iloc[0] / n)

        # Marker means for fallback & verification
        def gmean(g):
            return float(rna_expr.loc[m, g].mean()) if g in rna_expr.columns else 0.0
        def gpct(g):
            return float((rna_expr.loc[m, g] > 0).mean()) if g in rna_expr.columns else 0.0

        if top_frac >= maj_thr:
            chosen = top_state
            rule = 'majority_overlap_clean_H30_state'
        else:
            if gpct('MKI67') >= 0.30 or gpct('TOP2A') >= 0.30:
                chosen, rule = 'Cycling', 'marker_fallback_MKI67_TOP2A'
            elif gpct('IFIT1') >= 0.35 and gpct('ISG15') >= 0.50:
                chosen, rule = 'IFN_Response', 'marker_fallback_IFIT1_ISG15'
            elif gpct('TCF7') >= 0.45 and gpct('CCR7') >= 0.45:
                chosen, rule = 'TCF7hi_Naive_like', 'marker_fallback_TCF7_CCR7'
            elif gpct('FGFBP2') >= 0.35 or (gpct('FCGR3A') >= 0.30 and gpct('GZMB') >= 0.60):
                chosen, rule = 'Terminal_Cytotoxic', 'marker_fallback_FGFBP2_FCGR3A_GZMB'
            elif gpct('HLA-DRA') >= 0.50 and gpct('HLA-DRB1') >= 0.50:
                chosen, rule = 'HLAII_Activated', 'marker_fallback_HLAII'
            elif gpct('IL7R') >= 0.55 and gpct('GZMB') >= 0.35 and gpct('GZMK') < 0.35:
                chosen, rule = 'IL7R_Cytotoxic', 'marker_fallback_IL7R_GZMB'
            elif gpct('GZMK') >= 0.40:
                chosen, rule = 'GZMK_Tem', 'marker_fallback_GZMK'
            else:
                chosen, rule = 'Source_Undetermined', 'marker_fallback_undetermined'

        # Check if cluster is an unaligned GSE198750 block with weak canonical T state markers
        canonical_pos = sum([
            gpct('TCF7') >= 0.35 and gpct('CCR7') >= 0.35,
            gpct('GZMK') >= 0.40,
            gpct('GZMB') >= 0.45 and gpct('PRF1') >= 0.35,
            gpct('HLA-DRA') >= 0.45,
            gpct('MKI67') >= 0.30,
            gpct('IFIT1') >= 0.35,
        ])
        is_gse198750_block = (top_ds == 'GSE198750' and top_ds_frac >= 0.65 and canonical_pos == 0)

        mapped[cl] = chosen
        rows.append(dict(
            cluster=cl, n_cells=n, assigned_state7=chosen, assignment_rule=rule,
            top_H30_state=top_state, top_H30_state_fraction=top_frac, top_H30_cluster=top_old_cl,
            top_dataset=top_ds, top_dataset_fraction=top_ds_frac, is_gse198750_weak_block=is_gse198750_block,
            pct_TCF7=gpct('TCF7'), pct_CCR7=gpct('CCR7'), pct_CD44=gpct('CD44'),
            pct_GZMK=gpct('GZMK'), pct_IL7R=gpct('IL7R'), pct_GZMB=gpct('GZMB'),
            pct_PRF1=gpct('PRF1'), pct_FGFBP2=gpct('FGFBP2'), pct_HLADRA=gpct('HLA-DRA'),
            pct_MKI67=gpct('MKI67'), pct_IFIT1=gpct('IFIT1'), mean_TCF7=gmean('TCF7')
        ))
    return np.array([mapped[c] for c in cluster_vec]), rows


def batch_state_marker_corr(clean_df: pd.DataFrame, rna_expr: pd.DataFrame, state_vec: np.ndarray, panel_genes: list) -> float:
    df_tmp = clean_df[['sample_batch']].copy()
    df_tmp['state'] = state_vec
    genes = [g for g in panel_genes if g in rna_expr.columns]
    mat = rna_expr[genes].to_numpy(np.float64)
    # Global state x gene sum and count
    states = [s for s in sorted(np.unique(state_vec)) if s != 'Source_Undetermined']
    s_to_i = {s: i for i, s in enumerate(states)}
    tot_sum = np.zeros((len(states), len(genes)), dtype=np.float64)
    tot_cnt = np.zeros(len(states), dtype=np.int64)
    for s, idx in df_tmp.groupby('state').groups.items():
        if s in s_to_i:
            ii = np.asarray(list(idx))
            tot_sum[s_to_i[s]] = mat[ii].sum(axis=0)
            tot_cnt[s_to_i[s]] = len(ii)

    corrs = []
    for sb, grp in df_tmp.groupby('sample_batch'):
        if len(grp) < 40:
            continue
        loc_vecs, ref_vecs = [], []
        for s, sub in grp.groupby('state'):
            if s not in s_to_i or len(sub) < 5:
                continue
            si = s_to_i[s]
            rem_cnt = tot_cnt[si] - len(sub)
            if rem_cnt < 10:
                continue
            ii = sub.index.to_numpy()
            loc_mean = mat[ii].mean(axis=0)
            ref_mean = (tot_sum[si] - mat[ii].sum(axis=0)) / rem_cnt
            loc_vecs.append(loc_mean)
            ref_vecs.append(ref_mean)
        if len(loc_vecs) >= 2:
            lv = np.concatenate(loc_vecs)
            rv = np.concatenate(ref_vecs)
            if np.std(lv) > 1e-8 and np.std(rv) > 1e-8:
                corrs.append(float(spearmanr(lv, rv).statistic))
    return float(np.median(corrs)) if corrs else float('nan')


def analyze(r: Path, cfg: dict):
    up = json.loads((r / 'r_upstream_complete.json').read_text())
    assert up['status'] == 'R_UPSTREAM_COMPLETE'

    cells_all = pd.read_csv(r / 'inputs/cells.csv')
    clean_cells = pd.read_csv(r / 'clean_cd8_cells.csv')
    arm_clusters = pd.read_csv(r / 'clean_cd8_arm_clusters.csv.gz')
    rna_all = pd.read_csv(r / 'cd8_key_rna_lognorm.csv.gz')
    assert rna_all['barcode'].equals(cells_all['barcode'])
    clean_mask_in_all = cells_all['barcode'].isin(set(clean_cells['barcode'])).to_numpy()
    rna_clean = rna_all.set_index('barcode').loc[clean_cells['barcode']].reset_index()
    assert clean_cells['barcode'].equals(arm_clusters['barcode'])

    # Step 1: Route C protein adjudication & per-patient GMM gating
    adt_df = run_protein_adjudication(r, cfg)

    # Step 2: Prepare all UMAP embedding jobs (parallel 2 workers, single-thread Numba, fixed seed)
    a0_harm_all = pd.read_csv(r / 'A0_BASE_harmony.csv.gz')
    assert a0_harm_all['barcode'].equals(cells_all['barcode'])
    a0_x_all = a0_harm_all.iloc[:, 1:].to_numpy(np.float64)

    arm_spaces = {}
    umap_jobs = [
        ('A0_BASE_ALL__d03', a0_x_all, cfg['umap'], 0.3, cfg['seed']),
        ('A0_BASE_ALL__d01', a0_x_all, cfg['umap'], 0.1, cfg['seed']),
    ]
    for arm_name in cfg['arms']:
        hm_df = pd.read_csv(r / f'{arm_name}_harmony.csv.gz')
        assert hm_df['barcode'].equals(clean_cells['barcode'])
        xm = hm_df.iloc[:, 1:].to_numpy(np.float64)
        arm_spaces[arm_name] = xm
        for md in cfg['umap_min_dist']:
            dtag = f"d{str(md).replace('.', '')}"
            umap_jobs.append((f'{arm_name}__{dtag}', xm, cfg['umap'], md, cfg['seed']))

    adt_hm_df = pd.read_csv(r / 'WNN_adt_harmony.csv.gz')
    adt_hm_x = adt_hm_df.iloc[:, 1:].to_numpy(np.float64)
    umap_jobs.append(('WNN_ADT_ONLY__d01', adt_hm_x, cfg['umap'], 0.1, cfg['seed']))

    tmap_ctx = pd.read_csv(r / 'TMAP_context.csv.gz')
    tmap_hm_df = pd.read_csv(r / 'TMAP_harmony.csv.gz')
    assert tmap_ctx['barcode'].equals(tmap_hm_df['barcode'])
    tmap_x = tmap_hm_df.iloc[:, 1:].to_numpy(np.float64)
    for md in cfg['tmap']['min_dist']:
        dtag = f"d{str(md).replace('.', '')}"
        umap_jobs.append((f'TMAP_PARENT__{dtag}', tmap_x, cfg['umap'], md, cfg['seed']))

    print(f'LAUNCHING {len(umap_jobs)} UMAP JOBS ON {cfg["resources"]["umap_workers"]} WORKERS', flush=True)
    umap_results = {}
    for name, coords in run_umap_pool(umap_jobs, max_workers=int(cfg['resources']['umap_workers'])):
        umap_results[name] = coords
        print('UMAP_DONE', name, flush=True)

    # Save UMAP coordinates
    for dtag in ['d03', 'd01']:
        z = umap_results[f'A0_BASE_ALL__{dtag}']
        pd.DataFrame(dict(barcode=cells_all['barcode'], UMAP_1=z[:, 0], UMAP_2=z[:, 1])).to_csv(
            r / f'A0_BASE_ALL_umap_{dtag}.csv.gz', index=False)

    for arm_name in cfg['arms']:
        for dtag in ['d03', 'd01']:
            z = umap_results[f'{arm_name}__{dtag}']
            pd.DataFrame(dict(barcode=clean_cells['barcode'], UMAP_1=z[:, 0], UMAP_2=z[:, 1])).to_csv(
                r / f'{arm_name}_umap_{dtag}.csv.gz', index=False)

    z_adt = umap_results['WNN_ADT_ONLY__d01']
    pd.DataFrame(dict(barcode=adt_hm_df['barcode'], UMAP_1=z_adt[:, 0], UMAP_2=z_adt[:, 1])).to_csv(
        r / 'WNN_ADT_ONLY_umap_d01.csv.gz', index=False)

    for dtag in ['d03', 'd01']:
        zt = umap_results[f'TMAP_PARENT__{dtag}']
        tdf = pd.DataFrame(dict(barcode=tmap_ctx['barcode'], UMAP_1=zt[:, 0], UMAP_2=zt[:, 1]))
        tdf.to_csv(r / f'TMAP_PARENT_umap_{dtag}.csv.gz', index=False)
        # Literal 干CD8.R coordinate inheritance for clean CD8 cells
        tdf_cd8 = tdf.set_index('barcode').loc[clean_cells['barcode']].reset_index()
        tdf_cd8.to_csv(r / f'TMAP_CD8_inherited_umap_{dtag}.csv.gz', index=False)

    # Step 3: Evaluate A0_BASE (on exact same clean_cells subset for fair apples-to-apples comparison!) vs A1..A4
    a0_pca_all = pd.read_csv(r / 'A0_BASE_pca.csv.gz').set_index('barcode').loc[clean_cells['barcode']].to_numpy(np.float64)
    a0_harm_clean = a0_harm_all.set_index('barcode').loc[clean_cells['barcode']].to_numpy(np.float64)
    a0_u03_clean = pd.DataFrame(umap_results['A0_BASE_ALL__d03'], index=cells_all['barcode']).loc[clean_cells['barcode']].to_numpy(np.float64)
    a0_u01_clean = pd.DataFrame(umap_results['A0_BASE_ALL__d01'], index=cells_all['barcode']).loc[clean_cells['barcode']].to_numpy(np.float64)

    gse_clean_mask = (clean_cells['dataset'] == 'GSE314596').to_numpy()
    gse_clean_bc = clean_cells.loc[gse_clean_mask, 'barcode'].tolist()
    adt_clean_indexed = adt_df.set_index('barcode').loc[gse_clean_bc]
    disp_prots = [p for p in cfg['dispersion_proteins'] if f'CLR_{p}' in adt_clean_indexed.columns]
    prot_rand_denom = {p: gini_mean_abs_diff(adt_clean_indexed[f'CLR_{p}'].to_numpy()) for p in disp_prots}

    panel_corr_genes = ['TCF7', 'LEF1', 'SELL', 'CCR7', 'IL7R', 'CD44', 'GZMK', 'NKG7', 'CCL5',
                        'GZMB', 'PRF1', 'GNLY', 'FGFBP2', 'FCGR3A', 'HLA-DRA', 'HLA-DRB1',
                        'PDCD1', 'HAVCR2', 'TIGIT', 'MKI67', 'TOP2A', 'IFIT1', 'ISG15']

    old_state7_clean = clean_cells['new_cluster'].map(cfg['state_map_7']).to_numpy()
    old_state8_clean = clean_cells['new_cluster'].map(cfg['state_map_8_c9sep']).to_numpy()

    eval_rows = []
    mapping_rows = []
    state_assign_df = pd.DataFrame(dict(
        barcode=clean_cells['barcode'],
        dataset=clean_cells['dataset'],
        sample_batch=clean_cells['sample_batch'],
        H30_cluster=clean_cells['new_cluster'],
        H30_state7=old_state7_clean,
        H30_state8_c9sep=old_state8_clean,
    ))

    all_eval_arms = ['A0_BASE'] + list(cfg['arms'].keys())
    for arm_name in all_eval_arms:
        if arm_name == 'A0_BASE':
            xpca = a0_pca_all
            xharm = a0_harm_clean
            u03 = a0_u03_clean
            u01 = a0_u01_clean
            cl_vec = clean_cells['new_cluster'].to_numpy()
            own_s7 = old_state7_clean.copy()
            hvg_set = set(pd.read_csv(r / 'key_rna_coverage.csv').query('in_A0_HVG == True')['gene'])
            gse198_weak_frac = float((clean_cells.loc[clean_cells.dataset == 'GSE198750', 'new_cluster'] == 'LUO_V1_C4').mean())
        else:
            xpca = pd.read_csv(r / f'{arm_name}_pca.csv.gz').iloc[:, 1:].to_numpy(np.float64)
            xharm = arm_spaces[arm_name]
            u03 = umap_results[f'{arm_name}__d03']
            u01 = umap_results[f'{arm_name}__d01']
            cl_vec = arm_clusters[f'{arm_name}_r0p6'].to_numpy()
            own_s7, mrows = assign_arm_states(clean_cells, rna_clean, cl_vec, cfg['state_map_7'], float(cfg['state_majority']))
            for mr in mrows:
                mr['arm'] = arm_name
                mapping_rows.append(mr)
            state_assign_df[f'{arm_name}_cluster'] = cl_vec
            state_assign_df[f'{arm_name}_state7'] = own_s7
            hvg_list = pd.read_csv(r / f'{arm_name}_HVGs.csv')['gene'].tolist()
            hvg_set = set(hvg_list)
            weak_cls = {mr['cluster'] for mr in mrows if mr['is_gse198750_weak_block'] or mr['assigned_state7'] == 'Source_Undetermined'}
            g198_m = (clean_cells['dataset'] == 'GSE198750').to_numpy()
            gse198_weak_frac = float(np.isin(cl_vec[g198_m], list(weak_cls)).mean()) if g198_m.sum() > 0 else 0.0

        nfeat = clean_cells['nFeature_RNA'].to_numpy(np.float64)
        rho_pc1 = abs(float(spearmanr(nfeat, xpca[:, 0]).statistic))
        rho_h1 = abs(float(spearmanr(nfeat, xharm[:, 0]).statistic))
        rho_h12 = max(abs(float(spearmanr(nfeat, xharm[:, 0]).statistic)),
                      abs(float(spearmanr(nfeat, xharm[:, 1]).statistic)))

        nn_all = knn20(xharm)
        same_old_s7 = float((old_state7_clean[nn_all] == old_state7_clean[:, None]).mean())
        same_own_s7 = float((own_s7[nn_all] == own_s7[:, None]).mean())
        same_ds = float((clean_cells['dataset'].to_numpy()[nn_all] == clean_cells['dataset'].to_numpy()[:, None]).mean())

        # Cluster-free external surface protein dispersion in 30D Harmony space on GSE314596 clean cells
        nn_gse = knn20(xharm[gse_clean_mask])
        p_disps = []
        for p in disp_prots:
            vals = adt_clean_indexed[f'CLR_{p}'].to_numpy(np.float64)
            num = float(np.abs(vals[nn_gse] - vals[:, None]).mean())
            den = prot_rand_denom[p]
            if den > 0:
                p_disps.append(num / den)
        med_prot_disp = float(np.median(p_disps))

        corr_fixed = batch_state_marker_corr(clean_cells, rna_clean, old_state7_clean, panel_corr_genes)
        corr_own = batch_state_marker_corr(clean_cells, rna_clean, own_s7, panel_corr_genes)

        eval_rows.append(dict(
            arm=arm_name,
            n_clean_cells=len(clean_cells),
            n_clusters_r0p6=int(len(np.unique(cl_vec))),
            CD44_in_HVG=('CD44' in hvg_set),
            SLC4A10_in_HVG=('SLC4A10' in hvg_set),
            abs_rho_PC1_nFeature=rho_pc1,
            abs_rho_Harmony1_nFeature=rho_h1,
            max_abs_rho_Harmony1_2_nFeature=rho_h12,
            median_protein_rel_dispersion_30D=med_prot_disp,
            batch_marker_corr_fixed_state7=corr_fixed,
            batch_marker_corr_own_state7=corr_own,
            sil30D_fixed_state7=subsampled_silhouette(xharm, old_state7_clean, cfg['seed']),
            sil30D_own_state7=subsampled_silhouette(xharm, own_s7, cfg['seed']),
            k20_same_fixed_state7=same_old_s7,
            k20_same_own_state7=same_own_s7,
            k20_same_dataset=same_ds,
            umap_d03_sil_own_state7=subsampled_silhouette(u03, own_s7, cfg['seed']),
            umap_d01_sil_own_state7=subsampled_silhouette(u01, own_s7, cfg['seed']),
            umap_d01_sil_fixed_state7=subsampled_silhouette(u01, old_state7_clean, cfg['seed']),
            gse198750_undetermined_fraction=gse198_weak_frac,
            ARI_vs_H30_clusters=float(adjusted_rand_score(clean_cells['new_cluster'], cl_vec)),
            ARI_vs_H30_state7=float(adjusted_rand_score(old_state7_clean, own_s7)),
            NMI_vs_H30_state7=float(normalized_mutual_info_score(old_state7_clean, own_s7)),
        ))

    eval_df = pd.DataFrame(eval_rows)
    eval_df.to_csv(r / 'arm_evaluation_summary.csv', index=False)
    pd.DataFrame(mapping_rows).to_csv(r / 'arm_cluster_to_state_mapping.csv', index=False)
    state_assign_df.to_csv(r / 'clean_cd8_state_assignments.csv.gz', index=False)

    # Apply pre-frozen selection rule (strictly high-D + protein + cross-batch, never 2D UMAP silhouette!)
    base_row = eval_df.loc[eval_df.arm == 'A0_BASE'].iloc[0]
    cand = eval_df.loc[eval_df.arm != 'A0_BASE'].copy()
    cand['eligible'] = (
        (cand['median_protein_rel_dispersion_30D'] <= base_row['median_protein_rel_dispersion_30D'] + 1e-4) &
        (cand['abs_rho_PC1_nFeature'] < base_row['abs_rho_PC1_nFeature']) &
        (cand['batch_marker_corr_own_state7'] >= base_row['batch_marker_corr_own_state7'] - 0.02)
    )
    elig = cand[cand['eligible']].sort_values(
        ['median_protein_rel_dispersion_30D', 'sil30D_own_state7'], ascending=[True, False]
    )
    selected_arm = str(elig.iloc[0]['arm']) if len(elig) > 0 else 'A0_BASE'
    cand[['arm', 'eligible']].to_csv(r / 'arm_eligibility.csv', index=False)

    # Also compute WNN vs RNA-only protein dispersion & 2D silhouette on GSE314596 clean cells
    wnn_res = pd.read_csv(r / 'gse314596_wnn_results.csv.gz').set_index('barcode').loc[gse_clean_bc].reset_index()
    wnn_u01 = wnn_res[['WNN_UMAP_d01_1', 'WNN_UMAP_d01_2']].to_numpy(np.float64)
    adt_sub_vec = adt_df.set_index('barcode').loc[gse_clean_bc, 'adt_memory_subset'].to_numpy()
    sel_u01_gse = (umap_results[f'{selected_arm}__d01'][gse_clean_mask]
                   if selected_arm != 'A0_BASE' else a0_u01_clean[gse_clean_mask])
    wnn_comp = dict(
        n_gse314596_clean=len(gse_clean_bc),
        mean_RNA_weight=float(wnn_res['RNA_weight'].mean()),
        mean_ADT_weight=float(wnn_res['ADT_weight'].mean()),
        median_ADT_weight=float(wnn_res['ADT_weight'].median()),
        umap_d01_sil_adt_subset_RNA_only=subsampled_silhouette(sel_u01_gse, adt_sub_vec, cfg['seed']),
        umap_d01_sil_adt_subset_WNN=subsampled_silhouette(wnn_u01, adt_sub_vec, cfg['seed']),
        umap_d01_sil_H30_state7_RNA_only=subsampled_silhouette(sel_u01_gse, old_state7_clean[gse_clean_mask], cfg['seed']),
        umap_d01_sil_H30_state7_WNN=subsampled_silhouette(wnn_u01, old_state7_clean[gse_clean_mask], cfg['seed']),
    )
    dump(r / 'wnn_vs_rna_summary.json', wnn_comp)

    decision = dict(
        status='ANALYSIS_COMPLETE',
        selected_main_arm=selected_arm,
        any_candidate_eligible=bool(len(elig) > 0),
        rule=cfg['main_arm_rule'],
        baseline_PC1_rho=float(base_row['abs_rho_PC1_nFeature']),
        selected_PC1_rho=float(eval_df.loc[eval_df.arm == selected_arm, 'abs_rho_PC1_nFeature'].iloc[0]),
        baseline_prot_disp=float(base_row['median_protein_rel_dispersion_30D']),
        selected_prot_disp=float(eval_df.loc[eval_df.arm == selected_arm, 'median_protein_rel_dispersion_30D'].iloc[0]),
        wnn_summary=wnn_comp,
    )
    dump(r / 'selection_decision.json', decision)
    dump(r / 'analysis_complete.json', dict(status='ANALYSIS_COMPLETE', selected_main_arm=selected_arm, umap_count=len(umap_results)))
    print('ANALYSIS_COMPLETE selected_main_arm =', selected_arm, flush=True)


if __name__ == '__main__':
    phase = sys.argv[1]
    r = Path(sys.argv[2])
    cfg = json.loads((r / 'config.json').read_text(encoding='utf-8'))
    if phase == 'preflight':
        preflight(r, cfg)
    elif phase == 'compute':
        pre = json.loads((r / 'preflight.json').read_text(encoding='utf-8'))
        assert pre['status'] == 'PREFLIGHT_PASS'
        for nm, h in pre['hashes'].items():
            assert sha(r / nm) == h, f'Hash mismatch before compute: {nm}'
        subprocess.run(['/usr/local/bin/Rscript', 'pipeline.R', 'compute', str(r)], cwd=r, check=True)
        analyze(r, cfg)
    else:
        raise ValueError(f'Unknown phase: {phase}')

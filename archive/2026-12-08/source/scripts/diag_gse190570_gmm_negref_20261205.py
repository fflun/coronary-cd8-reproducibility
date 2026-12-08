# -*- coding: utf-8 -*-
"""Quick diagnostic of official Seurat v4 default CLR (margin=1, per feature across cells) + 2-component EM GMM + biological negative controls across all 5 plates of GSE190570."""
import os
import numpy as np
import pandas as pd

print("luo_discovery_refinement_v1:", os.listdir(r"C:\Users\CYZ20\Documents\单细胞测序\scripts\luo_discovery_refinement_v1"))

d = r"C:\Users\CYZ20\Documents\单细胞测序\data\raw\GSE190570_CAD_PBMC_CITEseq"
meta = pd.read_csv(os.path.join(d, "GSE190570_Metadata.csv.gz"))
adt = pd.read_csv(os.path.join(d, "GSE190570_Antibodies_Raw.csv.gz"))

valid = meta["Group"].notna() & meta["Pat_ID"].notna()
m = meta[valid].copy().set_index("Cell_Index")
A = adt.set_index("Cell_Index").loc[m.index]
A = A.rename(columns={c: c.split("|")[0] for c in A.columns})
ab_cols = [c for c in A.columns if not c.startswith("Streptavidin")]


def seurat_clr_m1(df_ab):
    """Official Seurat v4 default CLR (margin=1, per feature across cells, natural log1p): log1p(x / exp(sum(log1p(x[x>0])) / length(x)))."""
    mat = df_ab.values.astype(np.float64)
    gm = np.exp(np.log1p(mat).sum(axis=0, keepdims=True) / mat.shape[0])
    return pd.DataFrame(np.log1p(mat / gm), columns=df_ab.columns, index=df_ab.index)


def fit_2gmm_1d(vals, max_iter=150, tol=1e-7):
    x = np.asarray(vals, dtype=np.float64)
    x = x[np.isfinite(x)]
    mu1, mu2 = np.quantile(x, [0.25, 0.85])
    s1 = s2 = max(0.15, np.std(x) * 0.5)
    w1, w2 = 0.6, 0.4
    for _ in range(max_iter):
        p1 = w1 * np.exp(-0.5 * ((x - mu1) / s1) ** 2) / (s1 * np.sqrt(2 * np.pi))
        p2 = w2 * np.exp(-0.5 * ((x - mu2) / s2) ** 2) / (s2 * np.sqrt(2 * np.pi))
        denom = np.maximum(1e-300, p1 + p2)
        r1, r2 = p1 / denom, p2 / denom
        n1, n2 = r1.sum(), r2.sum()
        if n1 < 10 or n2 < 10:
            break
        nmu1 = (r1 * x).sum() / n1
        nmu2 = (r2 * x).sum() / n2
        ns1 = max(0.05, np.sqrt((r1 * (x - nmu1) ** 2).sum() / n1))
        ns2 = max(0.05, np.sqrt((r2 * (x - nmu2) ** 2).sum() / n2))
        nw1, nw2 = n1 / len(x), n2 / len(x)
        if abs(nmu1 - mu1) + abs(nmu2 - mu2) < tol:
            mu1, mu2, s1, s2, w1, w2 = nmu1, nmu2, ns1, ns2, nw1, nw2
            break
        mu1, mu2, s1, s2, w1, w2 = nmu1, nmu2, ns1, ns2, nw1, nw2
    if mu1 > mu2:
        mu1, mu2, s1, s2, w1, w2 = mu2, mu1, s2, s1, w2, w1
    grid = np.linspace(mu1, mu2, 600)
    g1 = w1 * np.exp(-0.5 * ((grid - mu1) / s1) ** 2) / s1
    g2 = w2 * np.exp(-0.5 * ((grid - mu2) / s2) ** 2) / s2
    cut = float(grid[int(np.argmin(np.abs(g1 - g2)))])
    ashman_d = np.sqrt(2.0) * abs(mu2 - mu1) / np.sqrt(s1 ** 2 + s2 ** 2)
    return dict(mu1=round(mu1, 3), s1=round(s1, 3), w1=round(w1, 3),
                mu2=round(mu2, 3), s2=round(s2, 3), w2=round(w2, 3),
                cut=round(cut, 3), D=round(ashman_d, 2))


for pl, idx in m.groupby("Plate_ID").groups.items():
    clr_pl = seurat_clr_m1(A.loc[idx, ab_cols])
    g_cd3 = fit_2gmm_1d(clr_pl["CD3"].values)
    g_cd8 = fit_2gmm_1d(clr_pl["CD8"].values)
    g_cd4 = fit_2gmm_1d(clr_pl["CD4"].values)
    g_cd14 = fit_2gmm_1d(clr_pl["CD14"].values)
    g_cd19 = fit_2gmm_1d(clr_pl["CD19"].values)
    g_cd16 = fit_2gmm_1d(clr_pl["CD16"].values)
    cd8_m = (
        (clr_pl["CD3"] >= g_cd3["cut"]) & (clr_pl["CD8"] >= g_cd8["cut"])
        & (clr_pl["CD4"] < g_cd4["cut"]) & (clr_pl["CD14"] < g_cd14["cut"])
        & (clr_pl["CD19"] < g_cd19["cut"]) & (clr_pl["CD16"] < g_cd16["cut"])
    )
    b_m = (clr_pl["CD19"] >= g_cd19["cut"]) & (clr_pl["CD3"] < g_cd3["cut"])
    nk_m = (clr_pl["CD16"] >= g_cd16["cut"]) & (clr_pl["CD3"] < g_cd3["cut"]) & (clr_pl["CD14"] < g_cd14["cut"])
    mono_m = (clr_pl["CD14"] >= g_cd14["cut"]) & (clr_pl["CD3"] < g_cd3["cut"])
    print(f"\n=== {pl} (n={len(idx)}, CD8_CD16neg={cd8_m.sum()}, B={b_m.sum()}, NK={nk_m.sum()}, Mono={mono_m.sum()}) ===")
    print(f"  Lineage D/cut: CD3={g_cd3['D']}/{g_cd3['cut']} CD8={g_cd8['D']}/{g_cd8['cut']} CD4={g_cd4['D']}/{g_cd4['cut']} CD14={g_cd14['D']}/{g_cd14['cut']} CD19={g_cd19['D']}/{g_cd19['cut']} CD16={g_cd16['D']}/{g_cd16['cut']}")
    sub8 = clr_pl.loc[cd8_m]
    for mk, ref_name, ref_m in [
        ("CD45RA", "Mono", mono_m),
        ("CD45RO", "Bcell", b_m),
        ("CD197", "NK", nk_m),
        ("CD95", "Bcell", b_m),
        ("CD69", "Bcell", b_m),
        ("CD127", "Bcell", b_m),
        ("CD27", "NK", nk_m),
    ]:
        g = fit_2gmm_1d(sub8[mk].values)
        ref95 = round(float(np.quantile(clr_pl.loc[ref_m, mk].values, 0.95)), 3)
        ref98 = round(float(np.quantile(clr_pl.loc[ref_m, mk].values, 0.98)), 3)
        pct_gmm = round(100.0 * (sub8[mk] >= g["cut"]).mean(), 1)
        pct_r95 = round(100.0 * (sub8[mk] >= ref95).mean(), 1)
        pct_r98 = round(100.0 * (sub8[mk] >= ref98).mean(), 1)
        print(f"  {mk:6s} | GMM: mu1={g['mu1']:.2f}, mu2={g['mu2']:.2f}, D={g['D']:.2f}, cut={g['cut']:.2f} ({pct_gmm:4.1f}%) | {ref_name:5s} q95={ref95:.2f} ({pct_r95:4.1f}%), q98={ref98:.2f} ({pct_r98:4.1f}%)")

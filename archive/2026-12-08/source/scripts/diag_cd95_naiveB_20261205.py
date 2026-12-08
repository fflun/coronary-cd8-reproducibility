# -*- coding: utf-8 -*-
"""Verify CD95 distribution in IgD+ Naive B cells (true biological CD95- control) and inside CCR7+CD45RA+CD45RO- CD8 across all 5 plates."""
import os
import numpy as np
import pandas as pd
import sys
sys.path.insert(0, r"C:\Users\CYZ20\Documents\单细胞测序\scripts")
from diag_gse190570_gmm_negref_20261205 import seurat_clr_m1, fit_2gmm_1d

d = r"C:\Users\CYZ20\Documents\单细胞测序\data\raw\GSE190570_CAD_PBMC_CITEseq"
meta = pd.read_csv(os.path.join(d, "GSE190570_Metadata.csv.gz"))
adt = pd.read_csv(os.path.join(d, "GSE190570_Antibodies_Raw.csv.gz"))
valid = meta["Group"].notna() & meta["Pat_ID"].notna()
m = meta[valid].copy().set_index("Cell_Index")
A = adt.set_index("Cell_Index").loc[m.index].rename(columns=lambda c: c.split("|")[0])
ab_cols = [c for c in A.columns if not c.startswith("Streptavidin")]

for pl, idx in m.groupby("Plate_ID").groups.items():
    clr_pl = seurat_clr_m1(A.loc[idx, ab_cols])
    g = {k: fit_2gmm_1d(clr_pl[k].values)["cut"] for k in ["CD3", "CD8", "CD4", "CD14", "CD19", "CD16"]}
    cd8_m = (clr_pl["CD3"]>=g["CD3"]) & (clr_pl["CD8"]>=g["CD8"]) & (clr_pl["CD4"]<g["CD4"]) & (clr_pl["CD14"]<g["CD14"]) & (clr_pl["CD19"]<g["CD19"]) & (clr_pl["CD16"]<g["CD16"])
    b_m = (clr_pl["CD19"]>=g["CD19"]) & (clr_pl["CD3"]<g["CD3"])
    igd_cut = fit_2gmm_1d(clr_pl.loc[b_m, "IgD"].values)["cut"]
    naive_b = b_m & (clr_pl["IgD"] >= igd_cut)

    sub8 = clr_pl.loc[cd8_m]
    c_ra = fit_2gmm_1d(sub8["CD45RA"].values)["cut"]
    c_ro = fit_2gmm_1d(sub8["CD45RO"].values)["cut"]
    c_ccr7 = fit_2gmm_1d(sub8["CD197"].values)["cut"]
    early_ra = cd8_m & (clr_pl["CD197"] >= c_ccr7) & (clr_pl["CD45RA"] >= c_ra) & (clr_pl["CD45RO"] < c_ro)
    g_cd95_early = fit_2gmm_1d(clr_pl.loc[early_ra, "CD95"].values)
    nb_q = np.quantile(clr_pl.loc[naive_b, "CD95"].values, [0.5, 0.75, 0.90, 0.95, 0.98])
    er_q = np.quantile(clr_pl.loc[early_ra, "CD95"].values, [0.1, 0.25, 0.5, 0.75, 0.90])
    pct_by_nb95 = 100.0 * (clr_pl.loc[early_ra, "CD95"] >= nb_q[3]).mean()
    pct_by_gmm = 100.0 * (clr_pl.loc[early_ra, "CD95"] >= g_cd95_early["cut"]).mean()
    print(f"{pl:11s} | NaiveB(n={naive_b.sum():4d}) CD95 q50/90/95/98={np.round(nb_q[[0,2,3,4]],2)} | EarlyRA(n={early_ra.sum():3d}) q25/50/75/90={np.round(er_q[1:],2)} | GMM_in_EarlyRA: mu1={g_cd95_early['mu1']:.2f}, mu2={g_cd95_early['mu2']:.2f}, D={g_cd95_early['D']:.2f}, cut={g_cd95_early['cut']:.2f} ({pct_by_gmm:4.1f}%) | by NaiveB_q95: {pct_by_nb95:4.1f}%")

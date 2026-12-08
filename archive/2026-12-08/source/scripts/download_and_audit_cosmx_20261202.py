# -*- coding: utf-8 -*-
"""Download lightweight single-cell expression, metadata, and FOV positions for
GSE277441 (Campos et al., EMBO Mol Med 2025: Human Coronary Artery CosMx SMI,
3 donors: Mild S496622, Moderate S496624, Severe S496626; 9 cross-sections, 235 FOVs).

Also fetches the official BioStudies Figure 4B/5E reference scan thumbnails? No — keeps strictly
to NCBI GEO numeric single-cell tables so all compartment definitions are 100% reproducible from data.
"""

import re
import urllib.request
from pathlib import Path
import pandas as pd
import numpy as np

OUT = Path(r"C:\Users\CYZ20\Documents\单细胞测序\results\CORONARY_COSMX_SPATIAL_CD8_20261202_v1")
DL = OUT / "downloads"
DL.mkdir(parents=True, exist_ok=True)

SAMPLES = [
    ("GSM8522533", "Mild_S496622", "https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM8522nnn/GSM8522533/suppl/"),
    ("GSM8522534", "Moderate_S496624", "https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM8522nnn/GSM8522534/suppl/"),
    ("GSM8522535", "Severe_S496626", "https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM8522nnn/GSM8522535/suppl/"),
]

for gsm, label, base_url in SAMPLES:
    sdir = DL / label
    sdir.mkdir(parents=True, exist_ok=True)
    html = urllib.request.urlopen(base_url, timeout=30).read().decode("utf-8", errors="replace")
    files = re.findall(r'href="([^"]+\.csv\.gz)"', html)
    print(f"\n=== {gsm} ({label}) available csv.gz: {files} ===")
    for fn in files:
        if any(k in fn for k in ["exprMat_file", "metadata_file", "fov_positions_file"]):
            dst = sdir / fn
            if not dst.exists() or dst.stat().st_size == 0:
                print(f"  Downloading {fn} ...")
                urllib.request.urlretrieve(base_url + fn, dst)
            print(f"  Ready: {dst.name} ({dst.stat().st_size:,} bytes)")

# Quick structural & QC audit across all 3 arteries
print("\n" + "=" * 90)
print("INITIAL COSMX STRUCTURAL & DETECTION AUDIT (ALL 3 HUMAN CORONARY ARTERIES)")
print("=" * 90)
for gsm, label, _ in SAMPLES:
    sdir = DL / label
    meta_p = next(sdir.glob("*metadata_file.csv.gz"))
    expr_p = next(sdir.glob("*exprMat_file.csv.gz"))
    fov_p = next(sdir.glob("*fov_positions_file.csv.gz"))

    meta = pd.read_csv(meta_p)
    fov = pd.read_csv(fov_p)
    # Read only key columns from exprMat first
    hdr = pd.read_csv(expr_p, nrows=0).columns.tolist()
    watch = ["fov", "cell_ID", "CD3D", "CD3E", "CD3G", "CD8A", "CD8B", "CD4",
             "TCF7", "CCR7", "SELL", "IL7R", "CD27", "CD28", "CD69", "FAS", "CD44",
             "GZMB", "GZMK", "GZMA", "GZMH", "PRF1", "GNLY", "NKG7", "CCL5", "IFNG",
             "MS4A1", "CD79A", "CD19", "LTB", "CCL21", "CCL19", "IL7", "CXCL12",
             "SPP1", "CD68", "C1QA", "APOE", "DCN", "LUM", "COL1A1", "ACTA2", "MYH11", "PECAM1"]
    usecols = [c for c in watch if c in hdr]
    expr = pd.read_csv(expr_p, usecols=usecols)

    print(f"\n[{label} / {gsm}] cells={len(meta):,}, expr_rows={len(expr):,}, n_fov={len(fov)}, expr_cols={len(hdr)}")
    print("  meta cols:", list(meta.columns))
    print("  fov cols:", list(fov.columns), "| fov range:", fov["fov"].min() if "fov" in fov.columns else "?", "to", fov["fov"].max() if "fov" in fov.columns else "?")
    print(f"  nCount_RNA med={meta['nCount_RNA'].median():.1f}, nFeature_RNA med={meta['nFeature_RNA'].median():.1f}, nCount_negprobes mean={meta['nCount_negprobes'].mean():.3f} (p95={meta['nCount_negprobes'].quantile(0.95):.1f})")

    # Check raw positive counts for key T/CD8/B/Macro/Struct markers
    cd3 = (expr["CD3D"] > 0) | (expr["CD3E"] > 0) | (expr["CD3G"] > 0)
    cd8 = (expr["CD8A"] > 0) | (expr["CD8B"] > 0)
    cd4 = expr["CD4"] > 0
    bcell = (expr["MS4A1"] > 0) | (expr["CD79A"] > 0) | (expr["CD19"] > 0)
    bcell_hi = (expr["MS4A1"] + expr["CD79A"] + expr["CD19"]) >= 2
    t_cd8_strict = cd3 & cd8 & (~cd4)
    t_cd8_any = cd8 & (~cd4)
    t_cd4_strict = cd3 & cd4 & (~cd8)
    t_dp = cd8 & cd4
    print(f"  CD3+={cd3.sum():,}, CD8A|B+={cd8.sum():,}, CD4+={cd4.sum():,}, CD8+CD4+={t_dp.sum():,}")
    print(f"  CD3+CD8+CD4-={t_cd8_strict.sum():,}, CD8+CD4-={t_cd8_any.sum():,}, CD3+CD4+CD8-={t_cd4_strict.sum():,}, Bcell(>=2)={bcell_hi.sum():,}")
    for g in ["TCF7", "CCR7", "SELL", "IL7R", "CD69", "FAS", "GZMK", "GZMB", "PRF1", "GNLY", "MS4A1", "CD79A", "CCL21", "CCL19", "SPP1", "DCN", "ACTA2"]:
        if g in expr.columns:
            p_all = int((expr[g] > 0).sum())
            p_cd8 = int((expr.loc[t_cd8_strict, g] > 0).sum())
            print(f"    {g:7s}: all>0={p_all:6d} | in CD3+CD8+CD4-={p_cd8:4d} ({100*p_cd8/max(t_cd8_strict.sum(),1):5.1f}%)")

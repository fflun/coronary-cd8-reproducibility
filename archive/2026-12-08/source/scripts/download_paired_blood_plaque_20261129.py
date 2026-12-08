# -*- coding: utf-8 -*-
"""Download human paired Plaque + Blood single-cell cohorts:
  1. GSE196943 (Chowdhury et al., Circ Res 2022): 12 human coronary plaques + 3 paired blood (F, J, K)
  2. GSE330825 (Public Nov 2, 2026): 6 human carotid patients (A-F) with paired Blood + Stable + Unstable Plaque + paired TRA/TRB TCR
Strictly isolated under results/PAIRED_BLOOD_PLAQUE_TCR_VALIDATION_20261129_v1/downloads/.
"""
import urllib.request
from pathlib import Path
import time

OUT = Path(r"C:\Users\CYZ20\Documents\单细胞测序\results\PAIRED_BLOOD_PLAQUE_TCR_VALIDATION_20261129_v1\downloads")
(OUT / "gse196943").mkdir(parents=True, exist_ok=True)
(OUT / "gse330825").mkdir(parents=True, exist_ok=True)

def download_file(url: str, dst: Path):
    if dst.exists() and dst.stat().st_size > 100:
        print(f"  [CACHED] {dst.name} ({dst.stat().st_size/1e6:.2f} MB)")
        return
    t0 = time.time()
    for attempt in range(3):
        try:
            urllib.request.urlretrieve(url, str(dst))
            dt = time.time() - t0
            print(f"  [OK] {dst.name} ({dst.stat().st_size/1e6:.2f} MB in {dt:.1f}s)")
            return
        except Exception as e:
            print(f"  [RETRY {attempt+1}] {dst.name}: {e}")
            time.sleep(2)
    raise RuntimeError(f"Failed to download {url}")

print("=== Downloading GSE196943 (Human Coronary Plaques + 3 Paired Blood) ===")
b196 = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE196nnn/GSE196943/suppl/"
download_file(b196 + "GSE196943_counts_matrix.txt.gz", OUT / "gse196943" / "GSE196943_counts_matrix.txt.gz")

print("\n=== Downloading GSE330825 (6 Human Carotid Paired Blood + Stable + Unstable Plaque + TCR) ===")
b330 = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE330nnn/GSE330825/suppl/"
download_file(b330 + "GSE330825_feature_reference_human.csv.gz", OUT / "gse330825" / "GSE330825_feature_reference_human.csv.gz")
for pref in ["AB", "AP", "BB", "BP", "C", "D", "E", "F"]:
    for suf in ["barcodes.tsv.gz", "features.tsv.gz", "cell_metadata.tsv.gz", "matrix.mtx.gz"]:
        fn = f"GSE330825_{pref}_{suf}"
        download_file(b330 + fn, OUT / "gse330825" / fn)

print("\n[ALL DOWNLOADS COMPLETE]")

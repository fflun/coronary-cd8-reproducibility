# -*- coding: utf-8 -*-
import urllib.request, time
from pathlib import Path

OUT_DIR = Path(r"C:\Users\CYZ20\Documents\单细胞测序\results\DIRECTION3_CLONE_AND_SYMPTOM_IL7R_20261202_v1\downloads")
OUT_DIR.mkdir(parents=True, exist_ok=True)

# Check filelist of GSE309462 first
url_list = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE309nnn/GSE309462/suppl/filelist.txt"
req = urllib.request.Request(url_list, headers={"User-Agent": "Mozilla/5.0"})
txt = urllib.request.urlopen(req, timeout=20).read().decode("utf-8", errors="ignore")
print("=== GSE309462 filelist.txt ===")
print(txt)

# Download GSE309462_RAW.tar with progress timing
tar_path = OUT_DIR / "GSE309462_RAW.tar"
url_tar = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE309nnn/GSE309462/suppl/GSE309462_RAW.tar"
if tar_path.exists() and tar_path.stat().st_size > 600_000_000:
    print(f"Already exists: {tar_path} ({tar_path.stat().st_size:,} bytes)")
else:
    print(f"Downloading {url_tar} -> {tar_path} ...")
    t0 = time.time()
    req2 = urllib.request.Request(url_tar, headers={"User-Agent": "Mozilla/5.0"})
    with urllib.request.urlopen(req2, timeout=120) as resp, open(tar_path, "wb") as f:
        total = int(resp.headers.get("Content-Length", 0))
        done = 0
        last_print = t0
        while True:
            chunk = resp.read(1024 * 1024)
            if not chunk:
                break
            f.write(chunk)
            done += len(chunk)
            now = time.time()
            if now - last_print >= 5.0:
                mbps = (done / 1e6) / max(now - t0, 0.01)
                pct = 100.0 * done / total if total else 0.0
                print(f"  {done/1e6:6.1f} / {total/1e6:6.1f} MB ({pct:4.1f}%) | {mbps:.1f} MB/s", flush=True)
                last_print = now
    dt = time.time() - t0
    print(f"DONE: {done/1e6:.1f} MB in {dt:.1f}s ({(done/1e6)/max(dt,0.01):.1f} MB/s)")

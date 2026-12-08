#!/usr/bin/env python3
import os, time, tarfile, gzip, subprocess, csv
base = "/home/data/t130627/coronary_Tcell/tmp/scout01_returnfix"
files = {
    "GSE251907_G3_2_filtered_feature_bc_matrix.tar.gz": 39000000,
    "GSE251907_G4_2_filtered_feature_bc_matrix.tar.gz": 23000000,
    "GSM5543540_F7_2_filtered_feature_bc_matrix.tar.gz": 42000000,
}
out_dir = os.path.join(base, "extracted")
os.makedirs(out_dir, exist_ok=True)

def sizes():
    d = {}
    for fn in files:
        p = os.path.join(base, fn)
        d[fn] = os.path.getsize(p) if os.path.exists(p) else 0
    return d

def wget_running():
    r = subprocess.run(["pgrep", "-x", "wget"], stdout=subprocess.DEVNULL)
    return r.returncode == 0

for i in range(40):
    s = sizes()
    print("poll", i, s, "wget", wget_running(), flush=True)
    if all(s[fn] >= mn for fn, mn in files.items()):
        print("COMPLETE", flush=True)
        break
    if i > 2 and not wget_running():
        print("WGET_STOPPED", flush=True)
        break
    time.sleep(30)

s = sizes()
print("FINAL_SIZES", s, flush=True)

def extract_one(fn):
    p = os.path.join(base, fn)
    sub = os.path.join(out_dir, fn.replace(".tar.gz", ""))
    os.makedirs(sub, exist_ok=True)
    with tarfile.open(p, "r:gz") as tf:
        names = tf.getnames()
        print("MEMBERS", fn, names, flush=True)
        for m in tf.getmembers():
            if m.name.endswith("features.tsv.gz") or m.name.endswith("barcodes.tsv.gz"):
                tf.extract(m, path=sub)
                print("EXTRACTED", m.name, m.size, flush=True)

for fn, mn in files.items():
    p = os.path.join(base, fn)
    if os.path.exists(p) and os.path.getsize(p) >= mn:
        try:
            extract_one(fn)
        except Exception as e:
            print("EXTRACT_FAIL", fn, type(e).__name__, e, flush=True)
    else:
        print("SKIP_EXTRACT", fn, sizes().get(fn, 0), flush=True)

# summarize features
key_needles = [
    "CD3", "Cd3", "CD8", "Cd8", "CD4", "Cd4", "CD45", "Cd45", "CD19", "Cd19",
    "NK1.1", "NK1-1", "Ly6G", "PD-1", "PD1", "Pdcd1", "TIM-3", "TIM3", "Havcr2",
    "Ly108", "SLAMF6", "Slamf6", "Hashtag", "HTO", "isotype", "IgG"
]

rows = []
for root, dirs, fs in os.walk(out_dir):
    for f in fs:
        if f.endswith("features.tsv.gz") or f == "features.tsv.gz":
            path = os.path.join(root, f)
            types = {}
            hits = []
            hto = []
            n = 0
            with gzip.open(path, "rt") as fh:
                for line in fh:
                    n += 1
                    parts = line.rstrip("\n").split("\t")
                    ftype = parts[-1] if len(parts) >= 3 else ""
                    types[ftype] = types.get(ftype, 0) + 1
                    blob = " ".join(parts)
                    if any(k.lower() in blob.lower() for k in ["hashtag", "hto-"]):
                        hto.append(blob)
                    if any(k.lower() in blob.lower() for k in [x.lower() for x in key_needles]):
                        hits.append(blob)
            print("FEATURES", path, "n", n, "types", types, "n_hto", len(hto), flush=True)
            for h in hto:
                print("HTO_FEATURE", h, flush=True)
            for h in hits:
                print("KEY_FEATURE", h, flush=True)
            bc = None
            for f2 in fs:
                if f2.endswith("barcodes.tsv.gz"):
                    bp = os.path.join(root, f2)
                    with gzip.open(bp, "rt") as bh:
                        nbc = sum(1 for _ in bh)
                    print("N_BARCODES", bp, nbc, flush=True)
                    bc = nbc
            rows.append((path, n, str(types), bc, len(hto)))

print("DONE", flush=True)

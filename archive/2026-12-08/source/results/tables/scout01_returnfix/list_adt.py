#!/usr/bin/env python3
import os, gzip, glob, tarfile
base = "/home/data/t130627/coronary_Tcell/tmp/scout01_returnfix"
g3 = os.path.join(base, "GSE251907_G3_2_filtered_feature_bc_matrix.tar.gz")
sub = os.path.join(base, "extracted", "GSE251907_G3_2_filtered_feature_bc_matrix")
os.makedirs(sub, exist_ok=True)
print("G3_SIZE", os.path.getsize(g3), flush=True)
with tarfile.open(g3, "r:gz") as tf:
    print("G3_MEMBERS", tf.getnames(), flush=True)
    for m in tf.getmembers():
        if m.name.endswith("features.tsv.gz") or m.name.endswith("barcodes.tsv.gz"):
            tf.extract(m, path=sub)
            print("EXTRACTED", m.name, m.size, flush=True)

for p in sorted(glob.glob(base + "/extracted/**/features.tsv.gz", recursive=True)):
    print("FILE", p, flush=True)
    n_gex = n_adt = 0
    adt = []
    with gzip.open(p, "rt") as f:
        for line in f:
            parts = line.rstrip("\n").split("\t")
            if len(parts) >= 3 and parts[-1] == "Antibody Capture":
                n_adt += 1
                adt.append("\t".join(parts))
            else:
                n_gex += 1
    print("COUNTS_GEX", n_gex, "ADT", n_adt, flush=True)
    for row in adt:
        print("ADT", row, flush=True)
    bcglob = os.path.join(os.path.dirname(p), "barcodes.tsv.gz")
    if os.path.exists(bcglob):
        with gzip.open(bcglob, "rt") as bh:
            nbc = sum(1 for _ in bh)
        print("N_BARCODES", nbc, flush=True)
print("DONE", flush=True)

"""Descriptive within-clonotype stable/unstable comparison on the archived GSE330825 data."""
from pathlib import Path
from tempfile import TemporaryDirectory
import gzip
import json
import platform
import sys

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
INPUT = ROOT / "results/PAIRED_BLOOD_PLAQUE_TCR_VALIDATION_20261129_v1/downloads/gse330825"
OUT = ROOT / "results/tables/配对斑块同克隆预览_20261202_v1"
EARLY = ["TCF7", "LEF1", "CCR7", "SELL"]
EFFECTOR = ["GZMB", "GZMH", "PRF1", "GNLY", "NKG7", "GZMK"]
GENES = EARLY + EFFECTOR + ["CD8A", "CD8B", "CD4"]


def read_matrix(matrix, features, barcodes):
    genes = pd.read_csv(features, sep="\t", header=None, compression="gzip")[1]
    cells = pd.read_csv(barcodes, sep="\t", header=None, compression="gzip")[0]
    assert cells.is_unique and set(GENES) <= set(genes)
    fields = {i + 1: GENES.index(g) for i, g in genes.items() if g in GENES}
    total = np.zeros(len(cells))
    counts = np.zeros((len(cells), len(GENES)))
    with gzip.open(matrix, "rt") as handle:
        shape = next(line for line in handle if not line.startswith("%")).split()
        assert list(map(int, shape[:2])) == [len(genes), len(cells)]
        seen = 0
        for chunk in pd.read_csv(handle, sep=r"\s+", names=["gene", "cell", "value"], chunksize=300000):
            seen += len(chunk)
            total += np.bincount(chunk.cell.to_numpy()-1, weights=chunk.value, minlength=len(cells))
            selected = chunk[chunk.gene.isin(fields)]
            np.add.at(counts, (selected.cell.to_numpy()-1, selected.gene.map(fields).to_numpy(dtype=int)),
                      selected.value.to_numpy())
        assert seen == int(shape[2])
    assert (total > 0).all()
    raw = pd.DataFrame(counts, index=cells, columns=GENES)
    norm = np.log1p(raw.div(total, axis=0) * 10000)
    return pd.DataFrame({"early": norm[EARLY].mean(axis=1), "effector": norm[EFFECTOR].mean(axis=1),
                         "depth": total, "strict": (raw.CD8A.gt(0) | raw.CD8B.gt(0)) & raw.CD4.eq(0)})


def matched_summary(cells):
    rows = []
    for patient, sub in cells.groupby("PID"):
        if set(sub.Tissue) != {"Stable", "Unstable"}:
            continue
        per_clone = sub.groupby(["CTaa", "Tissue"])[["early", "effector", "depth"]].mean().unstack()
        paired = per_clone.dropna()
        chosen = sub[sub.CTaa.isin(paired.index)]
        row = {"patient": patient, "paired_clones": len(paired)}
        for side in ["Stable", "Unstable"]:
            row["all_" + side] = int(sub.Tissue.eq(side).sum())
            row["matched_" + side] = int(chosen.Tissue.eq(side).sum())
        for metric in ["early", "effector", "depth"]:
            row[metric + "_difference"] = (paired[metric].Unstable - paired[metric].Stable).mean()
        rows.append(row)
    return pd.DataFrame(rows)


def preflight():
    with TemporaryDirectory() as tmp:
        path = Path(tmp)
        def emit(name, content):
            with gzip.open(path / name, "wt") as handle:
                handle.write(content)
            return path / name
        scores = read_matrix(emit("matrix", f"%%MatrixMarket matrix coordinate real general\n{len(GENES)} 2 3\n1 1 1\n2 1 1\n5 2 2\n"),
                             emit("features", "".join(f"{g}\t{g}\n" for g in GENES)),
                             emit("cells", "a\nb\n"))
        scores["PID"] = "donor"
        scores["Tissue"] = ["Stable", "Unstable"]
        scores["CTaa"] = "paired"
        extra = scores.iloc[[0]].assign(CTaa="unique")
        result = matched_summary(pd.concat([scores, extra])).iloc[0]
        assert result.paired_clones == 1 and result.matched_Stable == 1 and result.all_Stable == 2
        assert np.isclose(result.early_difference, -np.log1p(5000)/2)
        assert np.isclose(result.effector_difference, np.log1p(10000)/6)
    return {"python": platform.python_version(), "numpy": np.__version__, "pandas": pd.__version__,
            "synthetic_chain": "PASS", "workers": 1, "matrix_chunk_rows": 300000}


if __name__ == "__main__":
    check = preflight()
    OUT.mkdir(parents=True, exist_ok=True)
    receipt = OUT / "环境预检.json"
    if not receipt.exists():
        receipt.write_text(json.dumps(check, indent=2), encoding="utf8")
    else:
        assert json.loads(receipt.read_text(encoding="utf8")) == check
    if "--preflight" in sys.argv:
        print(check)
        sys.exit(0)
    frames = []
    for fn in sorted(INPUT.glob("*_cell_metadata.tsv.gz")):
        prefix = fn.name.removesuffix("_cell_metadata.tsv.gz")
        meta = pd.read_csv(fn, sep="\t").set_index("barcode")
        if not meta.Tissue.isin(["Stable", "Unstable"]).any():
            continue
        scores = read_matrix(INPUT / (prefix + "_matrix.mtx.gz"), INPUT / (prefix + "_features.tsv.gz"),
                             INPUT / (prefix + "_barcodes.tsv.gz"))
        tag = prefix.split("_")[-1]
        scores.index = [b if b in meta.index else f"{tag}_{b}" for b in scores.index]
        assert meta.index.is_unique and scores.index.is_unique and meta.index.difference(scores.index).empty
        frame = meta.join(scores, validate="one_to_one")
        valid = frame.CTaa.fillna("").map(lambda s: "_" in s and "NA" not in s.split("_") and len(s)>5)
        frames.append(frame[frame.Tissue.isin(["Stable", "Unstable"]) & frame.celltype.str.startswith("CD8", na=False) & valid])
    combined = pd.concat(frames, verify_integrity=True)
    output = []
    for name, frame in [("author_CD8", combined), ("strict_RNA_CD8", combined[combined.strict])]:
        result = matched_summary(frame)
        assert set(result.patient) == set("BCDEF")
        output.append(result.assign(entry=name))
    pd.concat(output).to_csv(OUT / "逐患者同克隆两区差值.csv", index=False, encoding="utf-8-sig", mode="x")

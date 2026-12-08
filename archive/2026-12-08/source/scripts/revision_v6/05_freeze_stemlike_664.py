# Freeze the official GSE314596 stem-like candidate: 664 cells.
# Definition: old cluster-9 691 that also sit in unified CD8 clusters 0 or 10.
# Descriptive donor tables only. No inference. No RDS writes.

from __future__ import annotations

import csv
from collections import defaultdict
from pathlib import Path
from statistics import median

ROOT = Path(__file__).resolve().parents[2]
TAB = ROOT / "results" / "tables"


def read_csv(path: Path) -> list[dict]:
    with path.open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f))


def write_csv(path: Path, rows: list[dict], fields: list[str]) -> None:
    with path.open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fields, extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)
    print(f"WROTE {path} nrow {len(rows)}")


def q25(xs: list[float]) -> float:
    if not xs:
        return float("nan")
    ys = sorted(xs)
    i = max(0, int(round(0.25 * (len(ys) - 1))))
    return ys[i]


def q75(xs: list[float]) -> float:
    if not xs:
        return float("nan")
    ys = sorted(xs)
    i = min(len(ys) - 1, int(round(0.75 * (len(ys) - 1))))
    return ys[i]


def main() -> None:
    old691_path = TAB / "GSE314596_old691_barcodes.csv"
    if not old691_path.exists():
        old691_path = TAB / "archive" / "revision_v5" / "revision_v5_old691_barcodes.csv"
    old691 = {r["barcode"] for r in read_csv(old691_path)}
    cd8 = [
        r
        for r in read_csv(TAB / "revision_v5_CD8_annotation_final.csv")
        if r["dataset"] == "GSE314596" and str(r["keep_for_type_analysis"]).upper() == "TRUE"
    ]
    meta = {r["sampleID"]: r for r in read_csv(TAB / "GSE314596_donor_level_stem_mapping.csv")}

    for r in cd8:
        r["in_old691"] = r["barcode"] in old691
        r["stem_wide"] = str(r["stemlike_v5"]).upper() == "TRUE"
        r["stem_strict664"] = r["stem_wide"] and r["in_old691"]

    n_old_in_u = sum(1 for r in cd8 if r["in_old691"])
    n_wide = sum(1 for r in cd8 if r["stem_wide"])
    n_664 = sum(1 for r in cd8 if r["stem_strict664"])
    n_old_not_wide = sum(1 for r in cd8 if r["in_old691"] and not r["stem_wide"])

    write_csv(
        TAB / "revision_v6_stemlike664_barcodes.csv",
        [{"barcode": r["barcode"], "sampleID": r["sampleID"], "cluster": r["cluster"]}
         for r in cd8 if r["stem_strict664"]],
        ["barcode", "sampleID", "cluster"],
    )

    by = defaultdict(lambda: {"n_cd8": 0, "n_wide1904": 0, "n_old691_in_u": 0, "n_strict664": 0})
    for r in cd8:
        d = by[r["sampleID"]]
        d["n_cd8"] += 1
        d["n_wide1904"] += int(r["stem_wide"])
        d["n_old691_in_u"] += int(r["in_old691"])
        d["n_strict664"] += int(r["stem_strict664"])

    donor_rows = []
    for sid, d in by.items():
        m = meta.get(sid, {})
        n = d["n_cd8"] or 1
        donor_rows.append({
            "sampleID": sid,
            "Age": m.get("Age", ""),
            "Sex": m.get("Sex", ""),
            "Race": m.get("Race", ""),
            "HF": m.get("HF", ""),
            "Disease": m.get("Disease", ""),
            "Stent": m.get("Stent", ""),
            "n_cd8": d["n_cd8"],
            "n_wide1904": d["n_wide1904"],
            "pct_wide1904": round(100 * d["n_wide1904"] / n, 3),
            "n_old691_in_unified": d["n_old691_in_u"],
            "pct_old691_in_unified": round(100 * d["n_old691_in_u"] / n, 3),
            "n_strict664": d["n_strict664"],
            "pct_strict664": round(100 * d["n_strict664"] / n, 3),
        })
    donor_rows.sort(key=lambda r: (-r["pct_strict664"], -r["n_strict664"], r["sampleID"]))
    write_csv(
        TAB / "revision_v6_GSE314596_donor_stemlike_three_calipers.csv",
        donor_rows,
        [
            "sampleID", "Age", "Sex", "Race", "HF", "Disease", "Stent", "n_cd8",
            "n_wide1904", "pct_wide1904",
            "n_old691_in_unified", "pct_old691_in_unified",
            "n_strict664", "pct_strict664",
        ],
    )

    def hf_block(metric_col: str, label: str, min_cd8: int = 20) -> list[dict]:
        out = []
        for hf in ["Donor", "ICM", "NICM"]:
            xs = [r[metric_col] for r in donor_rows if r["HF"] == hf and r["n_cd8"] >= min_cd8]
            zeros = sum(1 for r in donor_rows if r["HF"] == hf and r["n_cd8"] >= min_cd8 and r[metric_col] == 0)
            nd = sum(1 for r in donor_rows if r["HF"] == hf and r["n_cd8"] >= min_cd8)
            out.append({
                "HF": hf,
                "n_donors": nd,
                "n_donors_zero": zeros,
                "median_pct": round(median(xs), 3) if xs else "",
                "q25_pct": round(q25(xs), 3) if xs else "",
                "q75_pct": round(q75(xs), 3) if xs else "",
                "min_pct": round(min(xs), 3) if xs else "",
                "max_pct": round(max(xs), 3) if xs else "",
                "metric": label,
                "n_cd8_min": min_cd8,
            })
        return out

    hf_rows = []
    hf_rows += hf_block("pct_wide1904", "pct_wide1904")
    hf_rows += hf_block("pct_old691_in_unified", "pct_old691_in_unified")
    hf_rows += hf_block("pct_strict664", "pct_strict664")
    write_csv(
        TAB / "revision_v6_GSE314596_donor_stemlike_HF_descriptive.csv",
        hf_rows,
        ["HF", "n_donors", "n_donors_zero", "median_pct", "q25_pct", "q75_pct",
         "min_pct", "max_pct", "metric", "n_cd8_min"],
    )

    # sensitivity on 664: drop the most concentrated donors
    def med_by_hf(rows):
        out = {}
        for hf in ["Donor", "ICM", "NICM"]:
            xs = [r["pct_strict664"] for r in rows if r["HF"] == hf and r["n_cd8"] >= 20]
            out[hf] = round(median(xs), 3) if xs else ""
        return out

    sens = []
    drop_sets = [
        ("all_26", []),
        ("drop_sample25", ["sample25"]),
        ("drop_sample25_sample36", ["sample25", "sample36"]),
        ("drop_sample25_WashU1_sample36", ["sample25", "WashU1", "sample36"]),
    ]
    for name, drop in drop_sets:
        sub = [r for r in donor_rows if r["sampleID"] not in drop]
        m = med_by_hf(sub)
        sens.append({
            "scenario": name,
            "n_donors": sum(1 for r in sub if r["n_cd8"] >= 20),
            "median_Donor": m["Donor"],
            "median_ICM": m["ICM"],
            "median_NICM": m["NICM"],
            "n_strict664_remaining": sum(r["n_strict664"] for r in sub),
        })
    write_csv(
        TAB / "revision_v6_GSE314596_donor_stemlike664_sensitivity.csv",
        sens,
        ["scenario", "n_donors", "median_Donor", "median_ICM", "median_NICM", "n_strict664_remaining"],
    )

    overlap = [
        {"item": "old691", "n": len(old691)},
        {"item": "unified_CD8_GSE314596_kept", "n": len(cd8)},
        {"item": "wide_0_10_1904", "n": n_wide},
        {"item": "old691_in_unified_CD8", "n": n_old_in_u},
        {"item": "strict664_old691_and_cluster0_10", "n": n_664},
        {"item": "old691_in_unified_but_not_0_10", "n": n_old_not_wide},
        {"item": "old691_absent_from_kept_unified_CD8", "n": len(old691) - n_old_in_u},
    ]
    write_csv(TAB / "revision_v6_stemlike664_overlap.csv", overlap, ["item", "n"])
    print("FREEZE_664_DONE", "n664", n_664, "old_in_u", n_old_in_u, "wide", n_wide)


if __name__ == "__main__":
    main()

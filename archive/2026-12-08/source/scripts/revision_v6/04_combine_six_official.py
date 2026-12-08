# SUPERSEDED. Current official combiner output was patched by 07_fix_annotation_tables.py.
# Do not run this file to overwrite revision_v6_six_dataset_*.csv.
# Official six-dataset annotation after standalone re-annotation.
# GSE314596 keeps unified v5 (ADT-supported). The other five use standalone tables.

from __future__ import annotations

import csv
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
TAB = ROOT / "results" / "tables"
SIX = ["GSE314596", "GSE218166", "GSE131778", "GSE184073", "GSE198750", "GSE317680"]


def read_csv(path: Path) -> list[dict]:
    with path.open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f))


def write_csv(path: Path, rows: list[dict], fields: list[str]) -> None:
    with path.open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fields, extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)
    print(f"WROTE {path} nrow {len(rows)}")


def tf(x) -> bool:
    return str(x).upper() in {"TRUE", "T", "1"}


def counts(rows, col):
    c = Counter((r[col], r["dataset"]) for r in rows)
    return [{"label": a, "dataset": b, "n": n} for (a, b), n in sorted(c.items(), key=lambda x: (x[0][1], x[0][0]))]


def wide(rows, col):
    labs = sorted({r[col] for r in rows})
    c = Counter((r[col], r["dataset"]) for r in rows)
    fields = ["label"] + SIX
    out = []
    for lab in labs:
        rec = {"label": lab}
        for ds in SIX:
            rec[ds] = c.get((lab, ds), 0)
        out.append(rec)
    return fields, out


def main() -> None:
    t_rows = []
    u = read_csv(TAB / "revision_v5_Tcell_annotation_final.csv")
    for r in u:
        if r["dataset"] != "GSE314596":
            continue
        t_rows.append({
            "barcode": r["barcode"], "dataset": "GSE314596",
            "source_object": "unified_v5", "cluster": r["cluster"],
            "final_major_lineage": r["final_major_lineage"],
            "final_subtype": r["final_subtype"], "final_state": r["final_state"],
            "qc_flag": r["qc_flag"], "confidence": r["confidence"],
            "annotation_status": r["annotation_status"],
            "keep_for_type_analysis": r["keep_for_type_analysis"],
            "include_in_conventional_T": r.get("include_in_conventional_T", ""),
        })
    for ds in ["GSE218166", "GSE131778", "GSE184073", "GSE198750", "GSE317680"]:
        for r in read_csv(TAB / f"{ds}_standalone_Tcell_annotation.csv"):
            t_rows.append({
                "barcode": r["barcode"], "dataset": ds,
                "source_object": r.get("source_object", f"{ds}_standalone"),
                "cluster": r.get("cluster", ""),
                "final_major_lineage": r["final_major_lineage"],
                "final_subtype": r["final_subtype"], "final_state": r["final_state"],
                "qc_flag": r["qc_flag"], "confidence": r["confidence"],
                "annotation_status": r["annotation_status"],
                "keep_for_type_analysis": str(r["keep_for_type_analysis"]).upper(),
                "include_in_conventional_T": str(r.get("include_in_conventional_T", "")).upper(),
            })

    t_fields = [
        "barcode", "dataset", "source_object", "cluster", "final_major_lineage",
        "final_subtype", "final_state", "qc_flag", "confidence",
        "annotation_status", "keep_for_type_analysis", "include_in_conventional_T",
    ]
    write_csv(TAB / "revision_v6_six_dataset_Tcell_annotation.csv", t_rows, t_fields)
    t_keep = [r for r in t_rows if tf(r["keep_for_type_analysis"])]
    write_csv(TAB / "revision_v6_six_dataset_Tcell_subtype_x_dataset.csv", counts(t_keep, "final_subtype"), ["label", "dataset", "n"])
    wf, wr = wide(t_keep, "final_subtype")
    write_csv(TAB / "revision_v6_six_dataset_Tcell_subtype_wide.csv", wr, wf)

    c_rows = []
    uc = read_csv(TAB / "revision_v5_CD8_annotation_final.csv")
    for r in uc:
        if r["dataset"] != "GSE314596":
            continue
        c_rows.append({
            "barcode": r["barcode"], "dataset": "GSE314596",
            "source_object": "unified_v5", "cluster": r["cluster"],
            "final_subtype": r["final_subtype"], "cd8_state_v5": r.get("cd8_state_v5", r["final_subtype"]),
            "stemlike_v5": r.get("stemlike_v5", "FALSE"),
            "confidence": r["confidence"], "keep_for_type_analysis": r["keep_for_type_analysis"],
        })
    for ds in ["GSE218166", "GSE131778", "GSE184073", "GSE198750", "GSE317680"]:
        p = TAB / f"{ds}_standalone_CD8_annotation.csv"
        if not p.exists():
            continue
        for r in read_csv(p):
            if not tf(r.get("keep_for_type_analysis", "TRUE")):
                continue
            if r.get("final_major_lineage", "CD8_T") != "CD8_T":
                continue
            c_rows.append({
                "barcode": r["barcode"], "dataset": ds,
                "source_object": r.get("source_object", f"{ds}_standalone"),
                "cluster": r.get("cluster", ""),
                "final_subtype": r["final_subtype"],
                "cd8_state_v5": r.get("final_state", r["final_subtype"]),
                "stemlike_v5": "FALSE",
                "confidence": r["confidence"],
                "keep_for_type_analysis": "TRUE",
            })
    write_csv(
        TAB / "revision_v6_six_dataset_CD8_annotation.csv",
        c_rows,
        ["barcode", "dataset", "source_object", "cluster", "final_subtype",
         "cd8_state_v5", "stemlike_v5", "confidence", "keep_for_type_analysis"],
    )

    summary = []
    old = {r["dataset"]: r for r in read_csv(TAB / "revision_v5_six_dataset_summary.csv")}
    for ds in SIX:
        t = [r for r in t_rows if r["dataset"] == ds]
        tk = [r for r in t if tf(r["keep_for_type_analysis"])]
        c = [r for r in c_rows if r["dataset"] == ds]
        summary.append({
            "dataset": ds,
            "T_n": len(t),
            "T_EXCLUDE": sum(1 for r in t if r["annotation_status"] == "EXCLUDE"),
            "T_kept": len(tk),
            "T_low_confidence_kept": sum(1 for r in tk if r["confidence"] == "Low"),
            "CD8_locked": len(c),
            "CD8_stemlike": sum(1 for r in c if tf(r["stemlike_v5"])),
            "old_T_kept": old.get(ds, {}).get("T_kept", ""),
            "old_CD8": old.get(ds, {}).get("CD8_kept", ""),
            "source": "unified_v5" if ds == "GSE314596" else "standalone_v6",
        })
    write_csv(
        TAB / "revision_v6_six_dataset_summary.csv",
        summary,
        ["dataset", "T_n", "T_EXCLUDE", "T_kept", "T_low_confidence_kept",
         "CD8_locked", "CD8_stemlike", "old_T_kept", "old_CD8", "source"],
    )
    print("V6_COMBINE_DONE")
    for r in summary:
        print(r["dataset"], "T", r["T_kept"], "CD8", r["CD8_locked"], "low", r["T_low_confidence_kept"],
              "was", r["old_T_kept"], "/", r["old_CD8"])


if __name__ == "__main__":
    main()

# Combine official six-dataset annotation tables locally.
# Sources:
#   GSE314596, GSE184073: unified v5 final tables
#   GSE131778, GSE198750, GSE317680: four_ds v5 table (drop four_ds GSE184073)
#   GSE218166: independent v5 table
# Does not read RDS. Does not touch other server projects.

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
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fields, extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)
    print(f"WROTE {path} nrow {len(rows)}")


def counts(rows: list[dict], label_col: str) -> list[dict]:
    c = Counter((r[label_col], r["dataset"]) for r in rows)
    return [{"label": a, "dataset": b, "n": n} for (a, b), n in sorted(c.items(), key=lambda x: (x[0][1], x[0][0]))]


def wide(rows: list[dict], label_col: str) -> tuple[list[str], list[dict]]:
    labs = sorted({r[label_col] for r in rows})
    c = Counter((r[label_col], r["dataset"]) for r in rows)
    fields = ["label"] + SIX
    out = []
    for lab in labs:
        rec = {"label": lab}
        for ds in SIX:
            rec[ds] = c.get((lab, ds), 0)
        out.append(rec)
    return fields, out


def main() -> None:
    unified = read_csv(TAB / "revision_v5_Tcell_annotation_final.csv")
    u314 = [r for r in unified if r["dataset"] == "GSE314596"]
    u073 = [r for r in unified if r["dataset"] == "GSE184073"]
    four = read_csv(TAB / "revision_v5_four_ds_Tcell_annotation.csv")
    four_rest = [r for r in four if r["dataset"] in {"GSE131778", "GSE198750", "GSE317680"}]
    g218 = read_csv(TAB / "revision_v5_GSE218166_Tcell_annotation.csv")

    t_rows = []
    for r in u314 + u073:
        t_rows.append(
            {
                "barcode": r["barcode"],
                "dataset": r["dataset"],
                "source_object": "unified_v5",
                "cluster": r["cluster"],
                "old_annotation": r.get("current_annotation", r.get("subtype8_unified_v4", "")),
                "final_major_lineage": r["final_major_lineage"],
                "final_subtype": r["final_subtype"],
                "final_state": r["final_state"],
                "qc_flag": r["qc_flag"],
                "confidence": r["confidence"],
                "annotation_status": r["annotation_status"],
                "keep_for_type_analysis": r["keep_for_type_analysis"],
                "include_in_conventional_T": r.get("include_in_conventional_T", ""),
                "sample_id": r.get("sampleID", ""),
            }
        )
    for r in four_rest + g218:
        t_rows.append(
            {
                "barcode": r["barcode"],
                "dataset": r["dataset"],
                "source_object": r.get("source_object", ""),
                "cluster": r["cluster"],
                "old_annotation": r.get("old_subtype8", ""),
                "final_major_lineage": r["final_major_lineage"],
                "final_subtype": r["final_subtype"],
                "final_state": r["final_state"],
                "qc_flag": r["qc_flag"],
                "confidence": r["confidence"],
                "annotation_status": r["annotation_status"],
                "keep_for_type_analysis": str(r["keep_for_type_analysis"]).upper(),
                "include_in_conventional_T": str(r.get("include_in_conventional_T", "")).upper(),
                "sample_id": r.get("sample_gsm") or r.get("Individual") or r.get("Pt") or "",
            }
        )

    t_fields = [
        "barcode", "dataset", "source_object", "cluster", "old_annotation",
        "final_major_lineage", "final_subtype", "final_state", "qc_flag",
        "confidence", "annotation_status", "keep_for_type_analysis",
        "include_in_conventional_T", "sample_id",
    ]
    write_csv(TAB / "revision_v5_six_dataset_Tcell_annotation.csv", t_rows, t_fields)

    t_keep = [r for r in t_rows if r["keep_for_type_analysis"] in {"TRUE", "True", "true"}]
    write_csv(TAB / "revision_v5_six_dataset_Tcell_subtype_x_dataset.csv", counts(t_keep, "final_subtype"), ["label", "dataset", "n"])
    write_csv(TAB / "revision_v5_six_dataset_Tcell_lineage_x_dataset.csv", counts(t_keep, "final_major_lineage"), ["label", "dataset", "n"])
    write_csv(TAB / "revision_v5_six_dataset_Tcell_action_x_dataset.csv", counts(t_rows, "annotation_status"), ["label", "dataset", "n"])
    wf, wr = wide(t_keep, "final_subtype")
    write_csv(TAB / "revision_v5_six_dataset_Tcell_subtype_x_dataset_wide.csv", wr, wf)

    # CD8: unified v5 for 314596/184073 + four_ds CD8 for the other three
    ucd8 = read_csv(TAB / "revision_v5_CD8_annotation_final.csv")
    four_cd8 = read_csv(TAB / "revision_v5_four_ds_CD8_annotation.csv")
    c_rows = []
    for r in ucd8:
        if r["dataset"] not in {"GSE314596", "GSE184073"}:
            continue
        c_rows.append(
            {
                "barcode": r["barcode"],
                "dataset": r["dataset"],
                "source_object": "unified_v5",
                "cluster": r["cluster"],
                "final_subtype": r["final_subtype"],
                "final_state": r["final_state"],
                "cd8_state_v5": r.get("cd8_state_v5", r["final_subtype"]),
                "stemlike_v5": r.get("stemlike_v5", "FALSE"),
                "qc_flag": r["qc_flag"],
                "confidence": r["confidence"],
                "annotation_status": r["annotation_status"],
                "keep_for_type_analysis": r["keep_for_type_analysis"],
            }
        )
    for r in four_cd8:
        if r["dataset"] not in {"GSE131778", "GSE198750", "GSE317680"}:
            continue
        c_rows.append(
            {
                "barcode": r["barcode"],
                "dataset": r["dataset"],
                "source_object": "four_ds",
                "cluster": r["cluster"],
                "final_subtype": r["final_subtype"],
                "final_state": r["final_state"],
                "cd8_state_v5": r.get("cd8_state_v5", r["final_subtype"]),
                "stemlike_v5": r.get("stemlike_v5", "FALSE"),
                "qc_flag": r["qc_flag"],
                "confidence": r["confidence"],
                "annotation_status": r["annotation_status"],
                "keep_for_type_analysis": str(r["keep_for_type_analysis"]).upper(),
            }
        )
    c_fields = [
        "barcode", "dataset", "source_object", "cluster", "final_subtype",
        "final_state", "cd8_state_v5", "stemlike_v5", "qc_flag",
        "confidence", "annotation_status", "keep_for_type_analysis",
    ]
    write_csv(TAB / "revision_v5_six_dataset_CD8_annotation.csv", c_rows, c_fields)
    c_keep = [r for r in c_rows if r["keep_for_type_analysis"] in {"TRUE", "True", "true"}]
    write_csv(TAB / "revision_v5_six_dataset_CD8_state_x_dataset.csv", counts(c_keep, "cd8_state_v5"), ["label", "dataset", "n"])
    cf, cr = wide(c_keep, "cd8_state_v5")
    write_csv(TAB / "revision_v5_six_dataset_CD8_state_x_dataset_wide.csv", cr, cf)

    summary = []
    for ds in SIX:
        t = [r for r in t_rows if r["dataset"] == ds]
        tk = [r for r in t if r["keep_for_type_analysis"] in {"TRUE", "True", "true"}]
        c = [r for r in c_rows if r["dataset"] == ds]
        ck = [r for r in c if r["keep_for_type_analysis"] in {"TRUE", "True", "true"}]
        summary.append(
            {
                "dataset": ds,
                "T_n": len(t),
                "T_EXCLUDE": sum(1 for r in t if r["annotation_status"] == "EXCLUDE"),
                "T_kept": len(tk),
                "T_low_confidence_kept": sum(1 for r in tk if r["confidence"] == "Low"),
                "CD8_n": len(c),
                "CD8_kept": len(ck),
                "CD8_stemlike_v5": sum(1 for r in ck if r["stemlike_v5"] in {"TRUE", "True", "true"}),
                "REVIEW_left": sum(1 for r in t + c if r["annotation_status"] == "REVIEW"),
                "annotation_complete": "TRUE",
            }
        )
    write_csv(
        TAB / "revision_v5_six_dataset_summary.csv",
        summary,
        [
            "dataset", "T_n", "T_EXCLUDE", "T_kept", "T_low_confidence_kept",
            "CD8_n", "CD8_kept", "CD8_stemlike_v5", "REVIEW_left", "annotation_complete",
        ],
    )
    print("SIX_DATASET_COMBINE_DONE")
    for r in summary:
        print(r["dataset"], "T", r["T_n"], "kept", r["T_kept"], "CD8", r["CD8_kept"], "low", r["T_low_confidence_kept"])


if __name__ == "__main__":
    main()

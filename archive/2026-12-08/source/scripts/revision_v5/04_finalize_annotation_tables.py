# revision_v5: close remaining REVIEW clusters and write FINAL annotation
# tables only. Does not read or write any RDS. Does not overwrite official
# unified_* CSVs or the original proposal / reannotation tables.
#
# Marker scheme (GitHub first, then project rules):
#   IanevskiAleksandr/sc-type ScTypeDB_full.xlsx, tissue = Immune system
#   + this project's 8-subtype panel (Treg / MAIT / Temra / GZMK / stem-naive)
# scType has no Treg, MAIT, Temra, ILC or stem-like class. Those stay on the
# project panel. IFN (scType "ISG expressing immune cells") is a state.

from __future__ import annotations

import csv
from collections import Counter, defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
PROPOSAL = ROOT / "reports" / "revision_v5_reannotation_proposal.tsv"
T_IN = ROOT / "results" / "tables" / "revision_v5_Tcell_reannotation.csv"
CD8_IN = ROOT / "results" / "tables" / "revision_v5_CD8_reannotation.csv"
OUT = ROOT / "results" / "tables"
REP = ROOT / "reports"

# Close REVIEW only. Non-REVIEW rows are copied from the proposal.
# Conservative rules: no new cell type; IFN/stress/cycling/cytotoxic = state;
# no ILC type from KIT/IL1R1/RORC alone; no gdT from TRGC2 alone.
T_CLOSE = {
    "11": {
        "final_major_lineage": "mixed_T",
        "final_subtype": "mixed_conventional_T",
        "final_state": "GZMK_em",
        "qc_flag": "GSE196943_metadata_unresolved",
        "confidence": "Low",
        "annotation_status": "RELABEL",
        "sctype_ref": "scType Memory/Effector CD8 need CD8A/CD8B; cluster has GZMK/GZMA but CD8A 14% / CD4 16%",
        "review_resolution": "Close REVIEW as mixed conventional T with a GZMK_em state. No CD4/CD8 lock.",
    },
    "14": {
        "final_major_lineage": "mixed_T",
        "final_subtype": "mixed_conventional_T",
        "final_state": "memory",
        "qc_flag": "cross_dataset_conflict",
        "confidence": "Low",
        "annotation_status": "RELABEL",
        "sctype_ref": "scType Naive/Memory CD4 vs CD8 conflict; GSE314596 ADT slice is CD4 not CD8",
        "review_resolution": "Close REVIEW as mixed conventional T. Cross-dataset identity conflict kept as a flag.",
    },
    "19": {
        "final_major_lineage": "mixed_T",
        "final_subtype": "mixed_conventional_T",
        "final_state": "memory",
        "qc_flag": "none",
        "confidence": "Moderate",
        "annotation_status": "RELABEL",
        "sctype_ref": "scType CD4 and CD8 memory both possible; ADT mixed CD4 57% / CD8 51%",
        "review_resolution": "Close REVIEW as mixed conventional T. Do not invent a type.",
    },
    "26": {
        "final_major_lineage": "mixed_T",
        "final_subtype": "mixed_conventional_T",
        "final_state": "memory",
        "qc_flag": "GSE196943_metadata_unresolved",
        "confidence": "Low",
        "annotation_status": "RELABEL",
        "sctype_ref": "scType Memory CD4 lean (IL7R/LTB; n314 ADT CD4+) but RNA CD4/CD8 unlocked",
        "review_resolution": "Close REVIEW as mixed conventional T memory. Catch-all, no distinctive DE.",
    },
    "30": {
        "final_major_lineage": "mixed_T",
        "final_subtype": "mixed_conventional_T",
        "final_state": "naive_Tcm",
        "qc_flag": "GSE196943_metadata_unresolved",
        "confidence": "Low",
        "annotation_status": "RELABEL",
        "sctype_ref": "scType Naive CD4 (CCR7/SELL weak); FOXP3 4% is not Treg; HBB 13% leak not erythroid type",
        "review_resolution": "Close REVIEW as mixed conventional T with a weak naive/Tcm state. Not Treg.",
    },
    "31": {
        "final_major_lineage": "CD8_T",
        "final_subtype": "CD8_cytotoxic",
        "final_state": "cytotoxic",
        "qc_flag": "low_complexity",
        "confidence": "Low",
        "annotation_status": "RELABEL",
        "sctype_ref": "scType Effector CD8 (GZMH/NKG7/GZMK; CD4 2%; n314 ADT CD8+). nFeature 647 is QC not type.",
        "review_resolution": "Close REVIEW as low-complexity cytotoxic CD8. Keep cells, low confidence.",
    },
    "37": {
        "final_major_lineage": "CD8_T",
        "final_subtype": "CD8_cytotoxic",
        "final_state": "cytotoxic",
        "qc_flag": "TRGC2_high",
        "confidence": "Moderate",
        "annotation_status": "KEEP",
        "sctype_ref": "scType Effector CD8 (CD8A 65% NKG7 97%). scType gdT wants TRDV2/TRGV9/TRGC1 + CD3, not TRGC2 alone.",
        "review_resolution": "Close REVIEW as CD8 cytotoxic. Do not create gdT from TRGC2.",
    },
    "46": {
        "final_major_lineage": "innate_lymphocyte",
        "final_subtype": "ILC_like_pending",
        "final_state": "none",
        "qc_flag": "not_low_quality",
        "confidence": "Low",
        "annotation_status": "RELABEL",
        "sctype_ref": "scType has no ILC class; KIT is also Mast but TPSAB1/HPGDS absent. CD3D collapse + KIT/IL1R1/RORC/GATA3/AREG",
        "review_resolution": "Close REVIEW as ILC-like pending. Not a new formal type. Not low quality. Not Mast.",
    },
    "60": {
        "final_major_lineage": "mixed_T",
        "final_subtype": "mixed_conventional_T",
        "final_state": "memory",
        "qc_flag": "GSE196943_metadata_unresolved",
        "confidence": "Low",
        "annotation_status": "RELABEL",
        "sctype_ref": "scType Memory CD4/CD8 mixed (IL7R 100% TCF7 50% CD8A 43%); cytotoxic genes absent",
        "review_resolution": "Close REVIEW as mixed conventional T memory. Name Cytotoxic_CD8_mixed unsupported. n=58.",
    },
}

CD8_CLOSE = {
    "5": {
        "final_major_lineage": "CD8_T",
        "final_subtype": "CD8_cytotoxic",
        "final_state": "cytotoxic",
        "qc_flag": "low_complexity",
        "confidence": "Low",
        "annotation_status": "KEEP",
        "sctype_ref": "scType Effector CD8 (CD8A 81% GZMH 78% NKG7 95%). nFeature 841 is QC.",
        "review_resolution": "Close REVIEW as bona fide cytotoxic CD8 with low-complexity flag.",
    },
    "14": {
        "final_major_lineage": "CD8_T",
        "final_subtype": "CD8_GZMK_em",
        "final_state": "GZMK_em",
        "qc_flag": "dataset_specific",
        "confidence": "Moderate",
        "annotation_status": "KEEP",
        "sctype_ref": "scType Memory/Effector CD8 (CD8A 95% GZMK 75% NKG7 92%). Entire GSE184073 CD8 is this cluster.",
        "review_resolution": "Close REVIEW as GZMK_em. Dataset-specific parking is a clustering flag, not a new type.",
    },
    "30": {
        "final_major_lineage": "CD8_T",
        "final_subtype": "CD8_GZMK_em",
        "final_state": "GZMK_em",
        "qc_flag": "high_MT",
        "confidence": "Low",
        "annotation_status": "KEEP",
        "sctype_ref": "scType Memory CD8 (CD8A 85% GZMK 69%). MT 10.3 / nFeature 833 is QC.",
        "review_resolution": "Close REVIEW as GZMK_em with high-MT low-complexity flag. n=80.",
    },
}

SCTYPE_DEFAULT = {
    "CD4_naive_Tcm": "scType Naive CD4+ T (CCR7/SELL/CD3 + ADT CD4/CD45RA)",
    "CD4_memory": "scType Memory CD4+ T (IL7R/CD45RO/CD3 + ADT CD4)",
    "Treg": "project panel FOXP3+IL2RA/CTLA4; scType Immune system has no Treg class",
    "CD8_GZMK_em": "scType Memory/Effector CD8 (CD8A + GZMK); GZMK split is project panel",
    "CD8_cytotoxic": "scType Effector CD8 (CD8A + GZMB/GZMH/NKG7/GNLY; SELL/CCR7 low)",
    "CD8_Temra_like": "project Temra (FGFBP2+GZMH); nearest scType Effector CD8",
    "CD8_mixed": "scType Effector CD8 without a single clean program",
    "CD8_naive_stemlike": "scType Naive CD8+ T (CCR7/SELL/LEF1/MAL + ADT CD45RA>CD45RO); not a final stem definition",
    "CD8_cytotoxic_memory": "scType Memory/Effector CD8; stem/naive markers not enriched",
    "CD8_T": "scType CD8 lineage lock only; state is cycling",
    "NK_like_gdT_mixed": "scType NK (TYROBP/NCR1/NCAM1/KLRF1; CD3 collapse) > scType gdT (no TRDV2/TRGV9)",
    "ILC_like_pending": "scType has no ILC class; not Mast (no TPSAB1/HPGDS)",
    "MAIT_like_pending": "project SLC4A10+KLRB1+ZBTB16; scType has no MAIT class; TRAV1-2 absent",
    "mixed_conventional_T": "scType T (CD3+) without CD4 vs CD8 lock",
    "mixed_T": "scType T; lineage mixed; state (cycling/IFN) is not a type",
    "low_complexity": "QC exclude; not a scType class",
    "low_quality": "QC exclude; not a scType class",
    "RBC_contamination": "scType Erythroid-like (HBB/HBD)",
    "B_T_doublet": "scType B (MS4A1/CD79A/PAX5) plus residual CD3",
}


def read_tsv(path: Path) -> list[dict]:
    with path.open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def read_csv(path: Path) -> list[dict]:
    with path.open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f))


def write_csv(path: Path, rows: list[dict], fieldnames: list[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fieldnames, extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)
    print(f"WROTE {path} nrow {len(rows)}")


def write_tsv(path: Path, rows: list[dict], fieldnames: list[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fieldnames, delimiter="\t", extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)
    print(f"WROTE {path} nrow {len(rows)}")


def include_conventional(lineage: str, status: str) -> str:
    if status == "EXCLUDE":
        return "FALSE"
    if lineage in {"CD4_T", "CD8_T", "mixed_T", "MAIT_like"}:
        return "TRUE"
    return "FALSE"


def build_dictionary(proposal: list[dict]) -> list[dict]:
    out = []
    for row in proposal:
        obj = row["object"]
        cl = str(row["cluster"])
        ov = None
        if obj == "T":
            ov = T_CLOSE.get(cl)
        elif obj == "CD8":
            ov = CD8_CLOSE.get(cl)

        lineage = row["proposed_major_lineage"]
        subtype = row["proposed_subtype"]
        state = row["proposed_state"]
        qc = row["qc_flag"]
        conf = row["confidence"]
        status = row["recommended_action"]
        sctype = ""
        resolution = "Copied from revision_v5 proposal (already closed)."
        if ov:
            lineage = ov["final_major_lineage"]
            subtype = ov["final_subtype"]
            state = ov["final_state"]
            qc = ov["qc_flag"]
            conf = ov["confidence"]
            status = ov["annotation_status"]
            sctype = ov["sctype_ref"]
            resolution = ov["review_resolution"]
        else:
            sctype = SCTYPE_DEFAULT.get(subtype, "project panel + scType Immune system lineage lock")

        if status == "REVIEW":
            raise SystemExit(f"REVIEW left open: {obj} {cl}")

        out.append(
            {
                "object": obj,
                "cluster": cl,
                "current_annotation": row["current_annotation"],
                "final_major_lineage": lineage,
                "final_subtype": subtype,
                "final_state": state,
                "qc_flag": qc,
                "key_positive_markers": row["key_positive_markers"],
                "key_negative_markers": row["key_negative_markers"],
                "dataset_support": row["dataset_support"],
                "confidence": conf,
                "annotation_status": status,
                "include_in_conventional_T": include_conventional(lineage, status),
                "sctype_ref": sctype,
                "review_resolution": resolution,
                "rationale": row["rationale"],
            }
        )
    return out


def count_table(rows: list[dict], label_col: str) -> list[dict]:
    c = Counter((r[label_col], r["dataset"]) for r in rows)
    out = []
    for (lab, ds), n in sorted(c.items(), key=lambda x: (x[0][1], x[0][0])):
        out.append({"label": lab, "dataset": ds, "n": n})
    return out


def wide_table(rows: list[dict], label_col: str, datasets: list[str]) -> tuple[list[str], list[dict]]:
    labs = sorted({r[label_col] for r in rows})
    c = Counter((r[label_col], r["dataset"]) for r in rows)
    fields = ["label"] + datasets
    out = []
    for lab in labs:
        rec = {"label": lab}
        for ds in datasets:
            rec[ds] = c.get((lab, ds), 0)
        out.append(rec)
    return fields, out


def dataset_summary(t_rows: list[dict], c_rows: list[dict], datasets: list[str]) -> list[dict]:
    out = []
    for ds in datasets:
        t = [r for r in t_rows if r["dataset"] == ds]
        c = [r for r in c_rows if r["dataset"] == ds]
        t_keep = [r for r in t if r["keep_for_type_analysis"] == "TRUE"]
        c_keep = [r for r in c if r["keep_for_type_analysis"] == "TRUE"]
        t_low = sum(1 for r in t_keep if r["confidence"] == "Low")
        c_low = sum(1 for r in c_keep if r["confidence"] == "Low")
        t_unres = sum(1 for r in t_keep if r["final_subtype"] in {"unresolved", "unresolved_ILC_like_pending"})
        review_left = sum(1 for r in t + c if r["annotation_status"] == "REVIEW")
        stem = sum(1 for r in c if r["stemlike_v5"] == "TRUE")
        out.append(
            {
                "dataset": ds,
                "T_n": len(t),
                "T_EXCLUDE": sum(1 for r in t if r["annotation_status"] == "EXCLUDE"),
                "T_kept": len(t_keep),
                "T_low_confidence_kept": t_low,
                "T_unresolved_kept": t_unres,
                "CD8_n": len(c),
                "CD8_EXCLUDE": sum(1 for r in c if r["annotation_status"] == "EXCLUDE"),
                "CD8_kept": len(c_keep),
                "CD8_low_confidence_kept": c_low,
                "CD8_stemlike_v5": stem,
                "REVIEW_left": review_left,
                "annotation_complete": "TRUE" if review_left == 0 and t_unres == 0 else "FALSE",
            }
        )
    return out


def apply_to_cells(cells: list[dict], dmap: dict[str, dict], obj: str) -> list[dict]:
    out = []
    for r in cells:
        key = f"{obj}|{r['cluster']}"
        d = dmap[key]
        rec = dict(r)
        rec["final_major_lineage"] = d["final_major_lineage"]
        rec["final_subtype"] = d["final_subtype"]
        rec["final_state"] = d["final_state"]
        rec["qc_flag"] = d["qc_flag"]
        rec["confidence"] = d["confidence"]
        rec["annotation_status"] = d["annotation_status"]
        rec["include_in_conventional_T"] = d["include_in_conventional_T"]
        rec["keep_for_type_analysis"] = "FALSE" if d["annotation_status"] == "EXCLUDE" else "TRUE"
        rec["review_resolution"] = d["review_resolution"]
        if obj == "CD8":
            rec["cd8_state_v5"] = "excluded" if d["annotation_status"] == "EXCLUDE" else d["final_subtype"]
            rec["stemlike_v5"] = "TRUE" if r["cluster"] in {"0", "10"} and d["annotation_status"] != "EXCLUDE" else "FALSE"
        out.append(rec)
    return out


def main() -> None:
    proposal = read_tsv(PROPOSAL)
    dictionary = build_dictionary(proposal)
    dmap = {f"{r['object']}|{r['cluster']}": r for r in dictionary}

    t_in = read_csv(T_IN)
    c_in = read_csv(CD8_IN)
    t_out = apply_to_cells(t_in, dmap, "T")
    c_out = apply_to_cells(c_in, dmap, "CD8")

    review_left = [r for r in dictionary if r["annotation_status"] == "REVIEW"]
    if review_left:
        raise SystemExit(f"REVIEW still open: {review_left}")

    datasets = ["GSE184073", "GSE196943", "GSE314596"]
    t_keep = [r for r in t_out if r["keep_for_type_analysis"] == "TRUE"]
    c_keep = [r for r in c_out if r["keep_for_type_analysis"] == "TRUE"]

    dict_fields = [
        "object",
        "cluster",
        "current_annotation",
        "final_major_lineage",
        "final_subtype",
        "final_state",
        "qc_flag",
        "key_positive_markers",
        "key_negative_markers",
        "dataset_support",
        "confidence",
        "annotation_status",
        "include_in_conventional_T",
        "sctype_ref",
        "review_resolution",
        "rationale",
    ]
    write_tsv(REP / "revision_v5_annotation_dictionary.tsv", dictionary, dict_fields)

    t_fields = [
        "barcode",
        "cluster",
        "dataset",
        "sampleID",
        "current_annotation",
        "subtype8_unified_v4",
        "final_major_lineage",
        "final_subtype",
        "final_state",
        "qc_flag",
        "confidence",
        "annotation_status",
        "keep_for_type_analysis",
        "include_in_conventional_T",
    ]
    c_fields = [
        "barcode",
        "cluster",
        "dataset",
        "sampleID",
        "current_annotation",
        "cd8_state_v4",
        "final_major_lineage",
        "final_subtype",
        "final_state",
        "cd8_state_v5",
        "stemlike_v5",
        "qc_flag",
        "confidence",
        "annotation_status",
        "keep_for_type_analysis",
    ]
    write_csv(OUT / "revision_v5_Tcell_annotation_final.csv", t_out, t_fields)
    write_csv(OUT / "revision_v5_CD8_annotation_final.csv", c_out, c_fields)

    write_csv(OUT / "revision_v5_Tcell_final_action_x_dataset.csv", count_table(t_out, "annotation_status"), ["label", "dataset", "n"])
    write_csv(OUT / "revision_v5_CD8_final_action_x_dataset.csv", count_table(c_out, "annotation_status"), ["label", "dataset", "n"])
    write_csv(OUT / "revision_v5_Tcell_final_subtype_x_dataset.csv", count_table(t_keep, "final_subtype"), ["label", "dataset", "n"])
    write_csv(OUT / "revision_v5_Tcell_final_lineage_x_dataset.csv", count_table(t_keep, "final_major_lineage"), ["label", "dataset", "n"])
    write_csv(OUT / "revision_v5_CD8_final_state_x_dataset.csv", count_table(c_keep, "cd8_state_v5"), ["label", "dataset", "n"])

    tf, tw = wide_table(t_keep, "final_subtype", datasets)
    write_csv(OUT / "revision_v5_Tcell_final_subtype_x_dataset_wide.csv", tw, tf)
    cf, cw = wide_table(c_keep, "cd8_state_v5", datasets)
    write_csv(OUT / "revision_v5_CD8_final_state_x_dataset_wide.csv", cw, cf)

    summary = dataset_summary(t_out, c_out, datasets)
    write_csv(
        OUT / "revision_v5_annotation_by_dataset_summary.csv",
        summary,
        [
            "dataset",
            "T_n",
            "T_EXCLUDE",
            "T_kept",
            "T_low_confidence_kept",
            "T_unresolved_kept",
            "CD8_n",
            "CD8_EXCLUDE",
            "CD8_kept",
            "CD8_low_confidence_kept",
            "CD8_stemlike_v5",
            "REVIEW_left",
            "annotation_complete",
        ],
    )

    n_sum = [
        {"scope": "T_input_v4", "n": len(t_out)},
        {"scope": "T_EXCLUDE", "n": sum(1 for r in t_out if r["annotation_status"] == "EXCLUDE")},
        {"scope": "T_kept_for_type_analysis", "n": len(t_keep)},
        {"scope": "T_REVIEW_left", "n": sum(1 for r in t_out if r["annotation_status"] == "REVIEW")},
        {"scope": "T_unresolved_kept", "n": sum(1 for r in t_keep if r["final_subtype"] in {"unresolved", "unresolved_ILC_like_pending"})},
        {"scope": "CD8_input_v4", "n": len(c_out)},
        {"scope": "CD8_EXCLUDE", "n": sum(1 for r in c_out if r["annotation_status"] == "EXCLUDE")},
        {"scope": "CD8_kept_for_type_analysis", "n": len(c_keep)},
        {"scope": "CD8_REVIEW_left", "n": sum(1 for r in c_out if r["annotation_status"] == "REVIEW")},
        {"scope": "CD8_stemlike_v5_cluster0_10", "n": sum(1 for r in c_out if r["stemlike_v5"] == "TRUE")},
    ]
    write_csv(OUT / "revision_v5_annotation_final_n_summary.csv", n_sum, ["scope", "n"])

    # per-dataset compact cluster maps (not barcode tables)
    for ds in datasets:
        t_ds = [r for r in t_keep if r["dataset"] == ds]
        c_ds = [r for r in c_keep if r["dataset"] == ds]
        t_cl = Counter((r["cluster"], r["final_subtype"], r["final_state"], r["confidence"]) for r in t_ds)
        c_cl = Counter((r["cluster"], r["final_subtype"], r["final_state"], r["confidence"]) for r in c_ds)
        t_rows = [
            {
                "dataset": ds,
                "object": "T",
                "cluster": k[0],
                "final_subtype": k[1],
                "final_state": k[2],
                "confidence": k[3],
                "n": n,
            }
            for k, n in sorted(t_cl.items(), key=lambda x: -x[1])
        ]
        c_rows = [
            {
                "dataset": ds,
                "object": "CD8",
                "cluster": k[0],
                "final_subtype": k[1],
                "final_state": k[2],
                "confidence": k[3],
                "n": n,
            }
            for k, n in sorted(c_cl.items(), key=lambda x: -x[1])
        ]
        write_csv(
            OUT / f"revision_v5_{ds}_cluster_annotation.csv",
            t_rows + c_rows,
            ["dataset", "object", "cluster", "final_subtype", "final_state", "confidence", "n"],
        )

    print("REVIEW_T_closed", sorted(T_CLOSE))
    print("REVIEW_CD8_closed", sorted(CD8_CLOSE, key=int))
    print("T_kept", len(t_keep), "T_excl", len(t_out) - len(t_keep))
    print("CD8_kept", len(c_keep), "CD8_excl", len(c_out) - len(c_keep))
    print("unresolved_kept", sum(1 for r in t_keep if r["final_subtype"] in {"unresolved", "unresolved_ILC_like_pending"}))
    print("annotation_complete", all(r["annotation_complete"] == "TRUE" for r in summary))
    print("V5_ANNOTATION_FINAL_DONE")


if __name__ == "__main__":
    main()

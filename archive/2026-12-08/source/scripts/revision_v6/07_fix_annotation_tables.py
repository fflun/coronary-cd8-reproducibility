"""Already applied. Current official tables are revision_v6_six_dataset_*.

This script produced the audit-fix patches (NK held out, 664 stem, 218166
doublet/HBB gates). Do not re-run against the current standalone files.
Inputs it originally used now live under results/tables/archive/.
"""

from __future__ import annotations

import csv
import sys
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
TAB = ROOT / "results" / "tables"
REP = ROOT / "reports"
SIX = ["GSE314596", "GSE218166", "GSE131778", "GSE184073", "GSE198750", "GSE317680"]
INNATE = {"NK_like", "NK_like_gdT_mixed", "gdT_like", "ILC_like_pending"}
LOCKED_CONF = {"High", "Moderate"}

QC_LOG = {
    "GSE314596": {"n_input_tissue": 150339, "n_after_qc": 45820, "note": "author T object; v4 DF then unified"},
    "GSE218166": {"n_input_tissue": 2341, "n_after_qc": 2341, "note": "T object; v4 singlet hard filter in v7"},
    "GSE131778": {"n_input_tissue": 11756, "n_after_qc": 11756, "note": "merged raw already passed nFeature/MT gates"},
    "GSE184073": {"n_input_tissue": 2550, "n_after_qc": 2351, "note": "from 02 log; CD45+ sorted"},
    "GSE198750": {"n_input_tissue": 71645, "n_after_qc": 68915, "note": "from 02 log"},
    "GSE317680": {
        "n_input_tissue": 31825,
        "n_after_qc": 31825,
        "note": "author percent.mt was 0; T-level MT recomputed, max 8.97%, none excluded",
    },
}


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


def tf(x) -> bool:
    return str(x).strip().upper() in {"TRUE", "T", "1"}


def yn(x: bool) -> str:
    return "TRUE" if x else "FALSE"


def flag_join(*parts: str) -> str:
    out = []
    for p in parts:
        p = str(p).strip()
        if p and p.lower() not in {"none", "nan", ""}:
            for bit in p.split(";"):
                bit = bit.strip()
                if bit and bit not in out:
                    out.append(bit)
    return ";".join(out) if out else "none"


def apply_keep(r: dict) -> None:
    innate = r.get("final_subtype") in INNATE or r.get("final_major_lineage") == "innate_lymphocyte"
    excl = r.get("annotation_status") == "EXCLUDE"
    include = (not innate) and (not excl)
    r["include_in_conventional_T"] = yn(include)
    r["keep_for_type_analysis"] = yn(include)
    r["annotation_version"] = "revision_v6"


def patch_131778(rows: list[dict]) -> list[dict]:
    for r in rows:
        cl = str(r.get("cluster", ""))
        if cl == "3":
            r["final_major_lineage"] = "CD8_T"
            r["final_subtype"] = "CD8_cytotoxic_pending"
            r["final_state"] = "cytotoxic"
            r["qc_flag"] = flag_join(r.get("qc_flag"), "CD8_dropout_or_innate_mix")
            r["confidence"] = "Low"
            r["annotation_status"] = "RELABEL"
        elif cl == "5":
            r["final_major_lineage"] = "CD8_T"
            r["final_subtype"] = "CD8_cytotoxic_pending"
            r["final_state"] = "cytotoxic"
            r["qc_flag"] = flag_join(r.get("qc_flag"), "CD8_dropout_or_innate_mix")
            r["confidence"] = "Low"
            r["annotation_status"] = "RELABEL"
        apply_keep(r)
    return rows


def patch_198750(rows: list[dict]) -> list[dict]:
    for r in rows:
        cl = str(r.get("cluster", ""))
        if cl == "7":
            r["final_major_lineage"] = "innate_lymphocyte"
            r["final_subtype"] = "NK_like"
            r["final_state"] = "cytotoxic"
            r["confidence"] = "Moderate"
            r["annotation_status"] = "RELABEL"
            r["qc_flag"] = flag_join(r.get("qc_flag"), "NK_not_conventional_T")
        elif cl == "9":
            r["final_major_lineage"] = "CD8_T"
            r["final_subtype"] = "CD8_cytotoxic_pending"
            r["final_state"] = "cytotoxic"
            r["qc_flag"] = flag_join(r.get("qc_flag"), "CD8_dropout_or_innate_mix")
            r["confidence"] = "Low"
            r["annotation_status"] = "RELABEL"
        apply_keep(r)
    return rows


def patch_184073(rows: list[dict]) -> list[dict]:
    for r in rows:
        cl = str(r.get("cluster", ""))
        if cl == "2":
            r["final_subtype"] = "CD8_Temra_like"
            r["final_state"] = "Temra_like"
            r["qc_flag"] = flag_join(r.get("qc_flag"), "TRGC2_high")
            r["confidence"] = "Moderate"
            r["annotation_status"] = "RELABEL"
        if cl == "5":
            r["qc_flag"] = flag_join(r.get("qc_flag"), "TRGC2_high")
            if r.get("confidence") == "High":
                r["confidence"] = "Moderate"
        apply_keep(r)
    return rows


def patch_317680(rows: list[dict], mt_rows: list[dict]) -> list[dict]:
    mt = {r["barcode"]: r for r in mt_rows}
    missing = 0
    for r in rows:
        m = mt.get(r["barcode"])
        if m is None:
            missing += 1
            r["percent.mt_recalc"] = ""
        else:
            r["percent.mt_recalc"] = m["percent.mt_recalc"]
        r["qc_flag"] = flag_join(r.get("qc_flag"), "percent.mt_recomputed")
        cl = str(r.get("cluster", ""))
        if cl == "1":
            r["qc_flag"] = flag_join(r.get("qc_flag"), "TRGC2_high")
            if r.get("confidence") == "High":
                r["confidence"] = "Moderate"
        apply_keep(r)
    if missing:
        raise SystemExit(f"GSE317680 MT barcodes missing: {missing}")
    return rows


def patch_218166(rows: list[dict]) -> list[dict]:
    for r in rows:
        in_clean = tf(r.get("in_v4_clean_singlets"))
        hbb = tf(r.get("rna_HBB"))
        cd8 = tf(r.get("rna_CD8"))
        cd4 = tf(r.get("rna_CD4"))
        if not in_clean:
            r["annotation_status"] = "EXCLUDE"
            r["final_major_lineage"] = "unresolved"
            r["final_subtype"] = "v4_doublet"
            r["final_state"] = "none"
            r["qc_flag"] = "v4_doublet"
            r["confidence"] = "Low"
        elif r.get("annotation_status") == "EXCLUDE":
            pass
        elif r.get("final_major_lineage") == "CD8_T" and hbb:
            r["final_major_lineage"] = "mixed_T"
            r["final_subtype"] = "mixed_conventional_T"
            r["final_state"] = "memory"
            r["qc_flag"] = flag_join("HBB_leak", "plate_seq")
            r["confidence"] = "Low"
            r["annotation_status"] = "RELABEL"
        elif r.get("final_major_lineage") == "CD4_T" and hbb:
            r["qc_flag"] = flag_join(r.get("qc_flag"), "HBB_leak")
            r["confidence"] = "Low"
        elif r.get("final_major_lineage") == "CD8_T":
            r["qc_flag"] = flag_join(r.get("qc_flag"), "plate_seq")
            r["confidence"] = "Low"
        elif cd8 and cd4 and r.get("annotation_status") != "EXCLUDE":
            r["final_major_lineage"] = "mixed_T"
            r["final_subtype"] = "mixed_conventional_T"
            r["qc_flag"] = flag_join(r.get("qc_flag"), "rbc_ambient" if hbb else "plate_seq")
            r["confidence"] = "Low"
        apply_keep(r)
        if r.get("annotation_status") == "EXCLUDE":
            r["keep_for_type_analysis"] = "FALSE"
            r["include_in_conventional_T"] = "FALSE"
    return rows


def patch_314596_t(rows: list[dict]) -> list[dict]:
    out = []
    for r in rows:
        if r.get("dataset") != "GSE314596":
            continue
        rec = dict(r)
        cl = str(rec.get("cluster", ""))
        if cl == "13" and rec.get("final_subtype") == "CD8_Temra_like":
            rec["final_subtype"] = "CD8_Temra_NK_mixed"
            rec["qc_flag"] = flag_join(rec.get("qc_flag"), "Temra_NK_mix")
            rec["confidence"] = "Moderate"
            rec["annotation_status"] = "RELABEL"
        apply_keep(rec)
        rec["source_object"] = "unified_v5_patched_v7"
        out.append(rec)
    return out


def patch_314596_cd8(rows: list[dict], b664: set[str]) -> list[dict]:
    out = []
    for r in rows:
        if r.get("dataset") != "GSE314596":
            continue
        rec = dict(r)
        wide = tf(rec.get("stemlike_v5"))
        official = rec["barcode"] in b664
        rec["stemlike_wide"] = yn(wide)
        rec["stemlike_official"] = yn(official)
        if official:
            rec["final_subtype"] = "CD8_stemlike_candidate"
            rec["cd8_state_v5"] = "stemlike_candidate"
            rec["final_state"] = rec.get("final_state") or "naive_stemlike"
            rec["confidence"] = "High"
        elif wide:
            rec["final_subtype"] = "CD8_naive_Tcm"
            rec["cd8_state_v5"] = "CD8_naive_Tcm"
            rec["final_state"] = "naive_Tcm"
        rec["source_object"] = "unified_CD8_v5_patched_v7"
        rec["keep_for_type_analysis"] = yn(tf(rec.get("keep_for_type_analysis", "TRUE")))
        rec["annotation_version"] = "revision_v6"
        out.append(rec)
    return out


def t_fields() -> list[str]:
    return [
        "barcode", "dataset", "source_object", "cluster",
        "final_major_lineage", "final_subtype", "final_state",
        "qc_flag", "confidence", "annotation_status",
        "keep_for_type_analysis", "include_in_conventional_T",
        "annotation_version",
    ]


def cd8_fields() -> list[str]:
    return [
        "barcode", "dataset", "source_object", "cluster",
        "final_subtype", "cd8_state_v5", "stemlike_wide", "stemlike_official",
        "confidence", "keep_for_type_analysis", "annotation_version",
    ]


def slim_t(rows: list[dict], dataset: str, source: str) -> list[dict]:
    out = []
    for r in rows:
        out.append({
            "barcode": r["barcode"],
            "dataset": dataset,
            "source_object": r.get("source_object") or source,
            "cluster": r.get("cluster", ""),
            "final_major_lineage": r["final_major_lineage"],
            "final_subtype": r["final_subtype"],
            "final_state": r.get("final_state", "none"),
            "qc_flag": r.get("qc_flag") or "none",
            "confidence": r["confidence"],
            "annotation_status": r["annotation_status"],
            "keep_for_type_analysis": r["keep_for_type_analysis"],
            "include_in_conventional_T": r["include_in_conventional_T"],
            "annotation_version": "revision_v6",
        })
    return out


def cd8_from_t(rows: list[dict], dataset: str) -> list[dict]:
    out = []
    for r in rows:
        if r["final_major_lineage"] != "CD8_T":
            continue
        if not tf(r["keep_for_type_analysis"]):
            continue
        if r["confidence"] not in LOCKED_CONF:
            continue
        if r["annotation_status"] == "EXCLUDE":
            continue
        out.append({
            "barcode": r["barcode"],
            "dataset": dataset,
            "source_object": r.get("source_object", f"{dataset}_standalone"),
            "cluster": r.get("cluster", ""),
            "final_subtype": r["final_subtype"],
            "cd8_state_v5": r.get("final_state", r["final_subtype"]),
            "stemlike_wide": "FALSE",
            "stemlike_official": "FALSE",
            "confidence": r["confidence"],
            "keep_for_type_analysis": "TRUE",
            "annotation_version": "revision_v6",
        })
    return out


def counts(rows, col):
    c = Counter((r[col], r["dataset"]) for r in rows)
    return [{"label": a, "dataset": b, "n": n} for (a, b), n in sorted(c.items(), key=lambda x: (x[1], x[0]))]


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


def patch_cluster_file(name: str, mapping: dict[str, dict]) -> None:
    src = TAB / name
    if not src.exists():
        return
    rows = read_csv(src)
    for r in rows:
        cl = str(r.get("cluster", ""))
        if cl in mapping:
            r.update(mapping[cl])
    fields = list(rows[0].keys()) if rows else []
    write_csv(TAB / name.replace("standalone", "v7_standalone"), rows, fields)


def accept(t_rows, c_rows, b664, checks_path: Path, extra=None) -> None:
    fails = []

    def chk(name: str, ok: bool, detail: str = "") -> None:
        fails.append((name, ok, detail))

    t_keep = [r for r in t_rows if tf(r["keep_for_type_analysis"])]
    by_ds = {ds: [r for r in t_rows if r["dataset"] == ds] for ds in SIX}
    keep_ds = {ds: [r for r in t_keep if r["dataset"] == ds] for ds in SIX}
    cd8_ds = {ds: [r for r in c_rows if r["dataset"] == ds] for ds in SIX}

    chk("no_REVIEW", all(r["annotation_status"] != "REVIEW" for r in t_rows))
    chk("stem_664", sum(tf(r["stemlike_official"]) for r in c_rows) == 664)
    chk("stem_only_314596", all(r["dataset"] == "GSE314596" for r in c_rows if tf(r["stemlike_official"])))
    chk("664_barcodes_match", {r["barcode"] for r in c_rows if tf(r["stemlike_official"])} == b664)
    chk("wide_not_official", sum(tf(r["stemlike_wide"]) and not tf(r["stemlike_official"]) for r in cd8_ds["GSE314596"]) == 1240)

    nk_kept = [r for r in t_keep if r["final_subtype"] in INNATE]
    chk("no_innate_in_T_kept", len(nk_kept) == 0, str(Counter(r["dataset"] for r in nk_kept)))

    r198 = keep_ds["GSE198750"]
    chk("198750_no_NK_kept", all(r["final_subtype"] != "NK_like" for r in r198))
    chk("198750_c9_not_mixed", all(r["final_subtype"] != "mixed_conventional_T" or r["cluster"] != "9" for r in by_ds["GSE198750"]))

    r131 = by_ds["GSE131778"]
    chk("131778_c3_pending", all(r["final_subtype"] == "CD8_cytotoxic_pending" for r in r131 if r["cluster"] == "3"))
    chk("131778_c5_pending", all(r["final_subtype"] == "CD8_cytotoxic_pending" for r in r131 if r["cluster"] == "5"))
    chk("131778_CD8_locked_is_GZMK", all(r["final_subtype"] == "CD8_GZMK_em" for r in cd8_ds["GSE131778"]))

    r184 = by_ds["GSE184073"]
    chk("184073_c2_TRGC2", all("TRGC2_high" in (r.get("qc_flag") or "") for r in r184 if r["cluster"] == "2"))
    chk("184073_c2_not_High", all(r["confidence"] != "High" for r in r184 if r["cluster"] == "2"))

    kept218 = keep_ds["GSE218166"]
    chk("218166_no_v4_doublet_kept", all(r["final_subtype"] != "v4_doublet" for r in kept218))
    chk("218166_kept_not_doublet_status", all(r["annotation_status"] != "EXCLUDE" for r in kept218))
    chk("218166_no_HBB_CD8_lock", all(not (r["final_major_lineage"] == "CD8_T" and "HBB_leak" in (r.get("qc_flag") or "")) for r in kept218))
    chk("218166_CD8_locked_zero", len(cd8_ds["GSE218166"]) == 0)
    chk("218166_all_kept_Low", all(r["confidence"] == "Low" for r in kept218))
    extra = extra or {}
    if extra.get("218166_raw"):
        rawk = [r for r in extra["218166_raw"] if tf(r["keep_for_type_analysis"])]
        chk("218166_kept_are_v4_singlets", all(tf(r.get("in_v4_clean_singlets")) for r in rawk))
        chk("218166_kept_CD8_no_HBB_rna",
            all(not (r["final_major_lineage"] == "CD8_T" and tf(r.get("rna_HBB"))) for r in rawk))

    chk("314596_c13_not_clean_Temra",
        all(r["final_subtype"] != "CD8_Temra_like" or r["cluster"] != "13" for r in by_ds["GSE314596"]))
    chk("314596_CD8_n", len(cd8_ds["GSE314596"]) == 13720)
    chk("314596_no_innate_kept", all(r["final_subtype"] not in INNATE for r in keep_ds["GSE314596"]))

    r317 = extra.get("317680_raw") or by_ds["GSE317680"]
    chk("317680_mt_not_all_zero", any(float(r.get("percent.mt_recalc") or 0) > 0 for r in r317))
    chk("317680_no_mt_exclude", all(r["annotation_status"] != "EXCLUDE" for r in r317))

    chk("T_n_six", len(t_rows) > 0)
    for ds in SIX:
        chk(f"{ds}_present", len(by_ds[ds]) > 0)

    # CD8 locked for standalone should be High/Moderate only
    for ds in ["GSE131778", "GSE184073", "GSE198750", "GSE317680", "GSE218166"]:
        chk(f"{ds}_CD8_conf", all(r["confidence"] in LOCKED_CONF for r in cd8_ds[ds]))

    lines = ["# revision_v6 annotation acceptance", "", "| check | result | detail |", "|---|---|---|"]
    n_fail = 0
    for name, ok, detail in fails:
        if not ok:
            n_fail += 1
        lines.append(f"| {name} | {'PASS' if ok else 'FAIL'} | {detail} |")
    lines.append("")
    lines.append(f"Failed: {n_fail} / {len(fails)}")
    checks_path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    print(f"WROTE {checks_path}")
    if n_fail:
        for name, ok, detail in fails:
            if not ok:
                print("FAIL", name, detail)
        raise SystemExit(f"ACCEPTANCE_FAILED {n_fail}")
    print("ACCEPTANCE_PASSED", len(fails), "checks")


def main() -> None:
    raise SystemExit(
        "07_fix_annotation_tables.py already applied. "
        "Official tables are results/tables/revision_v6_six_dataset_*.csv"
    )
    b664 = {r["barcode"] for r in read_csv(TAB / "revision_v6_stemlike664_barcodes.csv")}
    if len(b664) != 664:
        raise SystemExit(f"expected 664 barcodes, got {len(b664)}")

    t131 = patch_131778(read_csv(TAB / "GSE131778_standalone_Tcell_annotation.csv"))
    t198 = patch_198750(read_csv(TAB / "GSE198750_standalone_Tcell_annotation.csv"))
    t184 = patch_184073(read_csv(TAB / "GSE184073_standalone_Tcell_annotation.csv"))
    t317 = patch_317680(
        read_csv(TAB / "GSE317680_standalone_Tcell_annotation.csv"),
        read_csv(TAB / "GSE317680_percent_mt_recalc.csv"),
    )
    t218_raw = patch_218166(read_csv(TAB / "GSE218166_standalone_Tcell_annotation.csv"))
    t314 = patch_314596_t(read_csv(TAB / "revision_v5_Tcell_annotation_final.csv"))
    c314 = patch_314596_cd8(read_csv(TAB / "revision_v5_CD8_annotation_final.csv"), b664)

    write_csv(TAB / "GSE131778_v7_Tcell_annotation.csv", t131, list(t131[0].keys()))
    write_csv(TAB / "GSE198750_v7_Tcell_annotation.csv", t198, list(t198[0].keys()))
    write_csv(TAB / "GSE184073_v7_Tcell_annotation.csv", t184, list(t184[0].keys()))
    write_csv(TAB / "GSE317680_v7_Tcell_annotation.csv", t317, list(t317[0].keys()))
    write_csv(TAB / "GSE218166_v7_Tcell_annotation.csv", t218_raw, list(t218_raw[0].keys()))

    t_rows = []
    t_rows += slim_t(t314, "GSE314596", "unified_v5_patched_v7")
    t_rows += slim_t(t218_raw, "GSE218166", "GSE218166_cell_level")
    t_rows += slim_t(t131, "GSE131778", "GSE131778_standalone")
    t_rows += slim_t(t184, "GSE184073", "GSE184073_standalone")
    t_rows += slim_t(t198, "GSE198750", "GSE198750_standalone")
    t_rows += slim_t(t317, "GSE317680", "GSE317680_standalone")
    write_csv(TAB / "revision_v6_six_dataset_Tcell_annotation.csv", t_rows, t_fields())

    t_keep = [r for r in t_rows if tf(r["keep_for_type_analysis"])]
    write_csv(TAB / "revision_v6_six_dataset_Tcell_subtype_x_dataset.csv", counts(t_keep, "final_subtype"), ["label", "dataset", "n"])
    wf, wr = wide(t_keep, "final_subtype")
    write_csv(TAB / "revision_v6_six_dataset_Tcell_subtype_wide.csv", wr, wf)
    lf, lr = wide(t_keep, "final_major_lineage")
    write_csv(TAB / "revision_v6_six_dataset_Tcell_lineage_wide.csv", lr, lf)

    c_rows = []
    c_rows += [{
        "barcode": r["barcode"],
        "dataset": "GSE314596",
        "source_object": r.get("source_object", "unified_CD8_v5_patched_v7"),
        "cluster": r.get("cluster", ""),
        "final_subtype": r["final_subtype"],
        "cd8_state_v5": r.get("cd8_state_v5", r["final_subtype"]),
        "stemlike_wide": r["stemlike_wide"],
        "stemlike_official": r["stemlike_official"],
        "confidence": r["confidence"],
        "keep_for_type_analysis": r["keep_for_type_analysis"],
        "annotation_version": "revision_v6",
    } for r in c314]
    c_rows += cd8_from_t(t218_raw, "GSE218166")
    c_rows += cd8_from_t(t131, "GSE131778")
    c_rows += cd8_from_t(t184, "GSE184073")
    c_rows += cd8_from_t(t198, "GSE198750")
    c_rows += cd8_from_t(t317, "GSE317680")
    write_csv(TAB / "revision_v6_six_dataset_CD8_annotation.csv", c_rows, cd8_fields())

    old = {r["dataset"]: r for r in read_csv(TAB / "revision_v6_six_dataset_summary.csv")}
    summary = []
    for ds in SIX:
        t = [r for r in t_rows if r["dataset"] == ds]
        tk = [r for r in t if tf(r["keep_for_type_analysis"])]
        excl = [r for r in t if r["annotation_status"] == "EXCLUDE"]
        innate = [r for r in t if r["final_subtype"] in INNATE and r["annotation_status"] != "EXCLUDE"]
        c = [r for r in c_rows if r["dataset"] == ds]
        summary.append({
            "dataset": ds,
            "T_n": len(t),
            "T_EXCLUDE": len(excl),
            "T_innate_held_out": len(innate),
            "T_kept": len(tk),
            "T_low_confidence_kept": sum(1 for r in tk if r["confidence"] == "Low"),
            "CD8_locked": len(c),
            "CD8_stemlike_official": sum(1 for r in c if tf(r["stemlike_official"])),
            "CD8_stemlike_wide": sum(1 for r in c if tf(r["stemlike_wide"])),
            "n_input_tissue": QC_LOG[ds]["n_input_tissue"],
            "n_after_qc": QC_LOG[ds]["n_after_qc"],
            "old_T_kept_v6": old.get(ds, {}).get("T_kept", ""),
            "old_CD8_v6": old.get(ds, {}).get("CD8_locked", ""),
            "source": "unified_v5_patched_v7" if ds == "GSE314596" else "standalone_v6_patched_v7",
            "qc_note": QC_LOG[ds]["note"],
            "annotation_complete": "TRUE",
            "REVIEW_left": 0,
        })
    write_csv(
        TAB / "revision_v6_six_dataset_summary.csv",
        summary,
        [
            "dataset", "T_n", "T_EXCLUDE", "T_innate_held_out", "T_kept",
            "T_low_confidence_kept", "CD8_locked", "CD8_stemlike_official",
            "CD8_stemlike_wide", "n_input_tissue", "n_after_qc",
            "old_T_kept_v6", "old_CD8_v6", "source", "qc_note",
            "annotation_complete", "REVIEW_left",
        ],
    )

    dict_rows = [
        {"label": "CD8_stemlike_candidate", "use": "official stem-like, GSE314596 664 only", "confidence": "High", "notes": "old 691 intersect unified CD8 cluster 0/10"},
        {"label": "CD8_naive_Tcm", "use": "wide 0+10 minus 664", "confidence": "High", "notes": "not stem-like; GZMK-high ADT RO program"},
        {"label": "CD8_Temra_NK_mixed", "use": "GSE314596 T cluster 13", "confidence": "Moderate", "notes": "Temra genes plus NK mix; do not quote as clean Temra"},
        {"label": "CD8_cytotoxic_pending", "use": "CD8A dropout cytotoxic/NK-like", "confidence": "Low", "notes": "not CD8_locked"},
        {"label": "NK_like", "use": "innate, held out of T_kept", "confidence": "Moderate", "notes": "not conventional T"},
        {"label": "CD8_Temra_like", "use": "Temra program", "confidence": "High or Moderate", "notes": "TRGC2_high lowers to Moderate"},
        {"label": "v4_doublet", "use": "EXCLUDE", "confidence": "Low", "notes": "GSE218166 cells not in clean singlets"},
    ]
    write_csv(REP / "revision_v6_annotation_dictionary.tsv", dict_rows,
              ["label", "use", "confidence", "notes"])

    # cluster annotation copies with key patches
    patch_cluster_file("GSE131778_standalone_cluster_annotation.csv", {
        "3": {"final_major_lineage": "CD8_T", "final_subtype": "CD8_cytotoxic_pending", "confidence": "Low", "qc_flag": "CD8_dropout_or_innate_mix", "keep_for_type_analysis": "TRUE", "include_in_conventional_T": "TRUE"},
        "5": {"final_major_lineage": "CD8_T", "final_subtype": "CD8_cytotoxic_pending", "confidence": "Low", "qc_flag": "CD8_dropout_or_innate_mix", "keep_for_type_analysis": "TRUE", "include_in_conventional_T": "TRUE"},
    })
    patch_cluster_file("GSE198750_standalone_cluster_annotation.csv", {
        "7": {"include_in_conventional_T": "FALSE", "keep_for_type_analysis": "FALSE", "qc_flag": "NK_not_conventional_T"},
        "9": {"final_major_lineage": "CD8_T", "final_subtype": "CD8_cytotoxic_pending", "confidence": "Low", "qc_flag": "CD8_dropout_or_innate_mix", "keep_for_type_analysis": "TRUE", "include_in_conventional_T": "TRUE"},
    })
    patch_cluster_file("GSE184073_standalone_cluster_annotation.csv", {
        "2": {"confidence": "Moderate", "qc_flag": "TRGC2_high"},
    })
    patch_cluster_file("GSE317680_standalone_cluster_annotation.csv", {
        "1": {"confidence": "Moderate", "qc_flag": "TRGC2_high;percent.mt_recomputed"},
    })

    accept(
        t_rows, c_rows, b664, REP / "revision_v6_acceptance.md",
        extra={"218166_raw": t218_raw, "317680_raw": t317},
    )
    print("V7_FIX_DONE")
    for r in summary:
        print(r["dataset"], "T_kept", r["T_kept"], "CD8", r["CD8_locked"], "stem", r["CD8_stemlike_official"],
              "innate", r["T_innate_held_out"], "excl", r["T_EXCLUDE"])


if __name__ == "__main__":
    main()

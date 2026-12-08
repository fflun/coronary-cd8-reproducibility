"""Promote current v7 tables to official v6 and reorganize folders.

Old (pre-fix) v6 six-dataset tables go to archive. v7 files are renamed to v6.
Does not touch RDS or GEO/raw objects.
"""

from __future__ import annotations

import csv
import shutil
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
TAB = ROOT / "results" / "tables"
REP = ROOT / "reports"
SCR = ROOT / "scripts"


def replace_text(s: str) -> str:
    return (
        s.replace("revision_v7", "revision_v6")
        .replace("unified_v5_patched_v7", "unified_v5_patched")
        .replace("standalone_v6_patched_v7", "standalone_patched")
        .replace("annotation_version,revision_v6", "annotation_version,revision_v6")
    )


def copy_csv_rewritten(src: Path, dst: Path) -> None:
    text = src.read_text(encoding="utf-8")
    dst.parent.mkdir(parents=True, exist_ok=True)
    dst.write_text(replace_text(text), encoding="utf-8")
    print(f"PROMOTE {src.name} -> {dst.relative_to(ROOT)}")


def move(src: Path, dst: Path) -> None:
    if not src.exists():
        return
    dst.parent.mkdir(parents=True, exist_ok=True)
    if dst.exists():
        dst.unlink()
    shutil.move(str(src), str(dst))
    print(f"MOVE {src.name} -> {dst.relative_to(ROOT)}")


def write_csv(path: Path, rows: list[dict], fields: list[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fields, extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)


def read_csv(path: Path) -> list[dict]:
    with path.open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f))


def main() -> None:
    arch_pre = TAB / "archive" / "revision_v6_pre_fix"
    arch_v5 = TAB / "archive" / "revision_v5"
    arch_v4 = TAB / "archive" / "revision_v4"
    arch_old = TAB / "archive" / "legacy_subtype8_unified"
    arch_dep = TAB / "archive" / "deprecated"
    rep_arch = REP / "archive"
    for d in (arch_pre, arch_v5, arch_v4, arch_old, arch_dep, rep_arch):
        d.mkdir(parents=True, exist_ok=True)

    # 1) archive old official v6 six-dataset tables (pre-fix)
    for name in [
        "revision_v6_six_dataset_CD8_annotation.csv",
        "revision_v6_six_dataset_summary.csv",
        "revision_v6_six_dataset_Tcell_annotation.csv",
        "revision_v6_six_dataset_Tcell_subtype_wide.csv",
        "revision_v6_six_dataset_Tcell_subtype_x_dataset.csv",
    ]:
        p = TAB / name
        if p.exists():
            move(p, arch_pre / name)

    for p in TAB.glob("GSE*_standalone_*.csv"):
        move(p, arch_pre / p.name)

    # 2) promote v7 six-dataset -> v6 names
    mapping = {
        "revision_v7_six_dataset_CD8_annotation.csv": "revision_v6_six_dataset_CD8_annotation.csv",
        "revision_v7_six_dataset_summary.csv": "revision_v6_six_dataset_summary.csv",
        "revision_v7_six_dataset_Tcell_annotation.csv": "revision_v6_six_dataset_Tcell_annotation.csv",
        "revision_v7_six_dataset_Tcell_subtype_wide.csv": "revision_v6_six_dataset_Tcell_subtype_wide.csv",
        "revision_v7_six_dataset_Tcell_subtype_x_dataset.csv": "revision_v6_six_dataset_Tcell_subtype_x_dataset.csv",
        "revision_v7_six_dataset_Tcell_lineage_wide.csv": "revision_v6_six_dataset_Tcell_lineage_wide.csv",
    }
    for old, new in mapping.items():
        src = TAB / old
        if src.exists():
            copy_csv_rewritten(src, TAB / new)
            src.unlink()
            print(f"DEL {old}")

    v7_664 = TAB / "revision_v7_stemlike664_barcodes.csv"
    if v7_664.exists():
        v7_664.unlink()
        print("DEL duplicate revision_v7_stemlike664_barcodes.csv")

    # 3) promote per-dataset v7 cell tables to standalone names
    ds_map = {
        "GSE131778_v7_Tcell_annotation.csv": "GSE131778_standalone_Tcell_annotation.csv",
        "GSE184073_v7_Tcell_annotation.csv": "GSE184073_standalone_Tcell_annotation.csv",
        "GSE198750_v7_Tcell_annotation.csv": "GSE198750_standalone_Tcell_annotation.csv",
        "GSE218166_v7_Tcell_annotation.csv": "GSE218166_standalone_Tcell_annotation.csv",
        "GSE317680_v7_Tcell_annotation.csv": "GSE317680_standalone_Tcell_annotation.csv",
        "GSE131778_v7_standalone_cluster_annotation.csv": "GSE131778_standalone_cluster_annotation.csv",
        "GSE184073_v7_standalone_cluster_annotation.csv": "GSE184073_standalone_cluster_annotation.csv",
        "GSE198750_v7_standalone_cluster_annotation.csv": "GSE198750_standalone_cluster_annotation.csv",
        "GSE317680_v7_standalone_cluster_annotation.csv": "GSE317680_standalone_cluster_annotation.csv",
    }
    for old, new in ds_map.items():
        src = TAB / old
        if src.exists():
            copy_csv_rewritten(src, TAB / new)
            src.unlink()
            print(f"DEL {old}")

    # CD8 standalone from official CD8 table
    cd8 = read_csv(TAB / "revision_v6_six_dataset_CD8_annotation.csv")
    fields = list(cd8[0].keys()) if cd8 else [
        "barcode", "dataset", "source_object", "cluster", "final_subtype",
        "cd8_state_v5", "stemlike_wide", "stemlike_official", "confidence",
        "keep_for_type_analysis", "annotation_version",
    ]
    for ds in ["GSE131778", "GSE184073", "GSE198750", "GSE218166", "GSE317680"]:
        rows = [r for r in cd8 if r["dataset"] == ds]
        write_csv(TAB / f"{ds}_standalone_CD8_annotation.csv", rows, fields)
        print(f"WROTE {ds}_standalone_CD8_annotation.csv nrow {len(rows)}")

    # 4) archive v5 / v4 / unified / legacy / deprecated
    for p in list(TAB.glob("revision_v5_*")):
        move(p, arch_v5 / p.name)
    for p in list(TAB.glob("revision_v4_*")):
        move(p, arch_v4 / p.name)
    for p in list(TAB.glob("unified_*")):
        move(p, arch_old / p.name)
    for p in list(TAB.glob("sixds_*")):
        move(p, arch_old / p.name)
    for name in [
        "six_dataset_audit_status.csv",
        "integrated_cluster_markers.csv",
        "four_ds_Tcell_cluster_markers.csv",
        "GSE218166_Tcell_cluster_markers.csv",
        "GSE218166_Tcell_subtype8_counts.csv",
        "GSE218166_Level_x_subtype8.csv",
        "GSE314596_Tcell_subtype8_counts.csv",
        "GSE314596_Tcell_sample_x_subtype8.csv",
        "GSE314596_Tcell_cluster_CD8CD4.csv",
        "GSE314596_Tcell_cluster_detail_markers.csv",
        "GSE314596_Tcell_cluster_marker_scores.csv",
        "GSE314596_subtype8_x_sample.csv",
        "GSE314596_subtype8_donor_concentration.csv",
        "GSE314596_HF_x_subtype8_corrected.csv",
        "GSE314596_CD8_cluster_stem_cyto.csv",
        "GSE314596_cd8_cluster_x_state_v2.csv",
        "GSE314596_donor_level_subtype8_pct.csv",
    ]:
        p = TAB / name
        if p.exists():
            move(p, arch_old / name)
    for p in list(TAB.glob("GSE314596_postfix_*")):
        move(p, arch_old / p.name)
    for p in list(TAB.glob("*.deprecated")):
        move(p, arch_dep / p.name)

    # keep old691 barcodes accessible
    old691 = arch_v5 / "revision_v5_old691_barcodes.csv"
    if old691.exists() and not (TAB / "GSE314596_old691_barcodes.csv").exists():
        shutil.copyfile(old691, TAB / "GSE314596_old691_barcodes.csv")
        print("COPY old691 barcodes to results/tables/GSE314596_old691_barcodes.csv")

    # 5) reports: keep current v6 docs; archive historical
    keep_reports = {
        "GSE314596样本供体映射与编码核实报告.md",
        "本地服务器分工.md",
        "项目目录治理与路径映射.md",
        "服务器免密登录配置.md",
        "revision_v6_stemlike664_freeze.md",
        "revision_v6_stemlike664_qc.md",
    }
    # promote v7 reports
    if (REP / "revision_v7_acceptance.md").exists():
        copy_csv_rewritten(REP / "revision_v7_acceptance.md", REP / "revision_v6_acceptance.md")
        (REP / "revision_v7_acceptance.md").unlink()
    if (REP / "revision_v7_annotation_dictionary.tsv").exists():
        copy_csv_rewritten(REP / "revision_v7_annotation_dictionary.tsv", REP / "revision_v6_annotation_dictionary.tsv")
        (REP / "revision_v7_annotation_dictionary.tsv").unlink()
    if (REP / "revision_v7_annotation_fix.md").exists():
        (REP / "revision_v7_annotation_fix.md").unlink()
    if (REP / "revision_v6_six_dataset_standalone.md").exists():
        move(REP / "revision_v6_six_dataset_standalone.md", rep_arch / "revision_v6_pre_fix_six_dataset_standalone.md")
    for p in list(REP.iterdir()):
        if not p.is_file():
            continue
        if p.name in keep_reports:
            continue
        if p.name.startswith("revision_v6_"):
            continue
        move(p, rep_arch / p.name)

    # 6) scripts: fold v7 into v6
    src7 = SCR / "revision_v7" / "01_fix_annotation_tables.py"
    dst7 = SCR / "revision_v6" / "07_fix_annotation_tables.py"
    if src7.exists():
        text = src7.read_text(encoding="utf-8")
        text = text.replace("revision_v7", "revision_v6")
        dst7.write_text(text, encoding="utf-8")
        print("WROTE scripts/revision_v6/07_fix_annotation_tables.py")
        shutil.rmtree(SCR / "revision_v7", ignore_errors=True)
        print("DEL scripts/revision_v7")

    print("ORGANIZE_DONE")


if __name__ == "__main__":
    main()

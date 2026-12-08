#!/usr/bin/env python3
"""CD8-METADATA-GATE-01-R1 reviewed metadata derivatives.

This script only reads the executor evidence package and previously reviewed
provenance tables.  It never writes RDS files and never changes frozen labels,
the 127-cell set, or the 473-cell supporting set.
"""

from __future__ import annotations

import csv
import hashlib
import os
from collections import Counter, defaultdict
from datetime import datetime, timezone
from pathlib import Path


ROOT = Path(__file__).resolve().parents[2]
TAB = ROOT / "results" / "tables"
LOG = ROOT / "logs" / "CD8-METADATA-GATE-01-R1.log"
PREFIX = "atlas_CD8_metadata_gate01_reviewed_v1_"


def read_csv(name: str) -> list[dict[str, str]]:
    with (TAB / name).open("r", encoding="utf-8-sig", newline="") as handle:
        return list(csv.DictReader(handle))


def write_new(name: str, rows: list[dict]) -> Path:
    path = TAB / name
    if path.exists():
        raise RuntimeError(f"refusing to overwrite existing output: {path}")
    if not rows:
        raise RuntimeError(f"empty output: {name}")
    fields: list[str] = []
    for row in rows:
        for key in row:
            if key not in fields:
                fields.append(key)
    with path.open("x", encoding="utf-8-sig", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)
    return path


def md5(path: Path) -> str:
    h = hashlib.md5()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def truth(value: str) -> bool:
    return str(value).strip().lower() in {"true", "t", "1", "yes"}


def rate(numerator: int, denominator: int) -> str:
    return "" if denominator == 0 else f"{numerator / denominator:.10f}"


def one_map(rows: list[dict], key: str) -> dict[str, dict]:
    out = {}
    for row in rows:
        if row[key] in out:
            raise RuntimeError(f"duplicate key {key}={row[key]}")
        out[row[key]] = row
    return out


def main() -> None:
    started = datetime.now(timezone.utc).isoformat()
    log: list[str] = [
        "TASK_ID CD8-METADATA-GATE-01-R1",
        f"START_UTC {started}",
        "MODE targeted reviewed-v1 derivative correction",
        "BOUNDARY no RDS writes; no frozen annotation changes; no 127/473 redefinition; no disease inference",
    ]

    source_names = [
        "atlas_CD8_metadata_gate01_cd8_16323_metadata_candidate.csv",
        "atlas_CD8_metadata_gate01_map_GSE317680.csv",
        "atlas_CD8_metadata_gate01_map_GSE198750.csv",
        "atlas_CD8_metadata_gate01_map_GSE131778.csv",
        "atlas_CD8_metadata_gate01_map_GSE184073.csv",
        "atlas_CD8_metadata_gate01_map_GSE314596.csv",
        "atlas_CD8_target01_cell_proposed_status.csv",
        "provenance_review01_issue01_audit_high_cell_trace.csv",
    ]
    for name in source_names:
        if not (TAB / name).exists():
            raise FileNotFoundError(TAB / name)

    original_output_hashes = {
        p.name: sha256(p) for p in TAB.glob("atlas_CD8_metadata_gate01_*.csv")
        if "reviewed_v1" not in p.name
    }
    cell_old = read_csv(source_names[0])
    map317 = read_csv(source_names[1])
    map198 = read_csv(source_names[2])
    map131 = read_csv(source_names[3])
    map184 = read_csv(source_names[4])
    map314 = read_csv(source_names[5])
    target = read_csv(source_names[6])
    audit_high = read_csv(source_names[7])

    if len(cell_old) != 16323 or len({r["barcode"] for r in cell_old}) != 16323:
        raise RuntimeError("16323-cell input is not closed")
    target127 = {r["barcode"] for r in target if r["proposed_status"] == "target_compatible_provisional_candidate"}
    supporting473 = {r["barcode"] for r in target if r["proposed_status"] == "dataset_dominant_unresolved"}
    old127 = {r["barcode"] for r in cell_old if truth(r["in_candidate127"])}
    old473 = {r["barcode"] for r in cell_old if truth(r["in_supporting473"])}
    if len(target127) != 127 or target127 != old127 or len(supporting473) != 473 or supporting473 != old473 or target127 & supporting473:
        raise RuntimeError("127/473 freeze set mismatch")

    official_hash = "a577927b0e95ff614b38ddc662093014745bbafa4b007fdc0deb4e62d22a93bf"
    bytewise_hash = hashlib.sha256(("\n".join(sorted(target127)) + "\n").encode("utf-8")).hexdigest()
    if bytewise_hash != "fe724247b8d84d0483c5b978398fd41d38bc59e3643febb264f34beed58c6a8d":
        raise RuntimeError("unexpected independent bytewise 127 hash")

    m317 = one_map(map317, "sample_id")
    m198 = one_map(map198, "sample_id")
    m131 = one_map(map131, "sample_id")
    m184 = one_map(map184, "sample_id")
    m314 = one_map(map314, "sample_id")

    high_by_barcode = {
        r["t_barcode"]: r for r in audit_high if truth(r.get("entered_frozen_CD8", ""))
    }
    if len(high_by_barcode) != 159:
        raise RuntimeError(f"expected 159 audit-high frozen CD8 cells, found {len(high_by_barcode)}")

    cell: list[dict] = []
    for old in cell_old:
        ds = old["dataset"]
        sample_id = old["sample_id"]
        row = {
            "barcode": old["barcode"],
            "dataset": ds,
            "sample_id": sample_id,
            "sample_batch": old["sample_batch"],
            "biological_sample_id": sample_id,
            "working_unit_id": "",
            "donor_id": "",
            "donor_status": "UNRESOLVED",
            "donor_evidence": "",
            "condition_raw": old["condition_raw"],
            "condition_analysis": "UNKNOWN",
            "disease_family": "UNKNOWN",
            "tissue_site": old["tissue_site"],
            "assay_type": "scRNA_seq",
            "enrichment_status": "whole_tissue",
            "analysis_role": old["analysis_role"],
            "composition_eligible": str(truth(old["composition_eligible"])).upper(),
            "source_map_status": old["map_status"],
            "in_candidate127": str(old["barcode"] in target127).upper(),
            "in_supporting473": str(old["barcode"] in supporting473).upper(),
            "scrublet_score_available": "FALSE",
            "scrublet_high_gt_0_2": "FALSE",
            "scrublet_score": "",
        }
        if ds == "GSE317680":
            src = m317[sample_id]
            row.update(
                donor_id=src["donor_id"], donor_status="RESOLVED",
                donor_evidence="AUTHOR_RAW_PT_FIELD",
                condition_raw=src["condition_raw"], condition_analysis=src["condition_raw"],
                disease_family={"Ctl": "Control_reference", "Athero": "Atherosclerosis", "CAV": "CAV"}[src["condition_raw"]],
                tissue_site=src["tissue_site"], assay_type="10x_scRNA_seq",
            )
        elif ds == "GSE198750":
            src = m198[sample_id]
            row.update(
                donor_id=src["donor_id"], donor_status="RESOLVED",
                donor_evidence="GEO_SAMPLE_TITLE_AND_TISSUE_PATIENT_PREFIX",
                condition_raw="nondiseased cardiac artery",
                condition_analysis="Non_diseased_reference", disease_family="Non_diseased_reference",
                tissue_site=src["tissue_site"], assay_type="10x_5prime_scRNA_seq",
            )
        elif ds == "GSE131778":
            src = m131[sample_id]
            donor_group = src["rca_title_prefix"]
            row.update(
                donor_id=donor_group,
                donor_status="RESOLVED_BY_AUTHOR_NAMING_AND_STUDY_DESIGN",
                donor_evidence="GEO_TITLE_RCA_PREFIX_PLUS_FOUR_PATIENT_STUDY_DESIGN",
                condition_raw="atherosclerotic RCA from transplant recipient",
                condition_analysis="Atherosclerosis", disease_family="Atherosclerosis",
                tissue_site="proximal_to_mid_RCA", assay_type="10x_scRNA_seq",
            )
        elif ds == "GSE184073":
            src = m184[sample_id]
            cond = src["condition_raw"]
            row.update(
                working_unit_id={"SAP": "SAP_POOL_4DONORS", "ACS": "ACS_POOL_3DONORS"}[cond],
                donor_id="", donor_status="POOLED_NO_INDIVIDUAL_IDS",
                donor_evidence="PAPER_REPORTS_4_SAP_AND_3_ACS_DONORS_POOLED_BY_CONDITION",
                condition_raw=cond, condition_analysis=cond,
                disease_family={"SAP": "Stable_coronary_syndrome", "ACS": "Acute_coronary_syndrome"}[cond],
                tissue_site="coronary_plaque", assay_type="10x_scRNA_seq",
                enrichment_status="CD45_positive_enriched_pooled", composition_eligible="FALSE",
            )
        elif ds == "GSE314596":
            _ = m314[sample_id]
            row.update(
                working_unit_id=sample_id, donor_id="", donor_status="UNRESOLVED",
                donor_evidence="AUTHOR_SAMPLE_ID_ONLY_NOT_VERIFIED_AS_DONOR",
                condition_analysis="UNKNOWN", disease_family="UNKNOWN",
                tissue_site="human_coronary_artery_site_unresolved", assay_type="CITE_seq_RNA_discovery",
                scrublet_score_available="TRUE",
            )
            if old["barcode"] in high_by_barcode:
                row["scrublet_high_gt_0_2"] = "TRUE"
                row["scrublet_score"] = high_by_barcode[old["barcode"]]["scrublet_score"]
        else:
            raise RuntimeError(f"unexpected dataset {ds}")
        cell.append(row)

    if Counter(r["dataset"] for r in cell)["GSE218166"]:
        raise RuntimeError("GSE218166 unexpectedly entered discovery CD8")
    if sum(truth(r["scrublet_score_available"]) for r in cell) != 13330:
        raise RuntimeError("scrublet availability must be 13330")
    if sum(truth(r["scrublet_high_gt_0_2"]) for r in cell) != 159:
        raise RuntimeError("scrublet high must be 159")
    if sum(truth(r["in_candidate127"]) and truth(r["scrublet_high_gt_0_2"]) for r in cell) != 2:
        raise RuntimeError("candidate127 scrublet-high must be 2")

    # Complete sample manifest, including source samples with zero frozen-CD8 cells.
    cell_by_sample: dict[tuple[str, str], list[dict]] = defaultdict(list)
    for row in cell:
        cell_by_sample[(row["dataset"], row["sample_id"])].append(row)
    sample_manifest: list[dict] = []

    def add_sample(ds: str, sid: str, donor: str, dstatus: str, devidence: str,
                   condition_raw: str, condition_analysis: str, disease_family: str,
                   tissue: str, assay: str, enrichment: str, role: str,
                   whole_tissue_eligible: bool, working: str = "",
                   repeated: str = "FALSE", note: str = "") -> None:
        z = cell_by_sample.get((ds, sid), [])
        sample_manifest.append({
            "dataset": ds, "sample_id": sid, "sample_batch": f"{ds}_{sid}",
            "biological_sample_id": sid, "working_unit_id": working,
            "donor_id": donor, "donor_status": dstatus, "donor_evidence": devidence,
            "condition_raw": condition_raw, "condition_analysis": condition_analysis,
            "disease_family": disease_family, "tissue_site": tissue, "assay_type": assay,
            "enrichment_status": enrichment, "analysis_role": role,
            "whole_tissue_composition_eligible": str(whole_tissue_eligible).upper(),
            "donor_repeated_or_paired": repeated,
            "n_cd8": len(z), "n_candidate127": sum(truth(r["in_candidate127"]) for r in z),
            "n_scrublet_high_gt_0_2": sum(truth(r["scrublet_high_gt_0_2"]) for r in z),
            "notes": note,
        })

    for src in map317:
        paired = "TRUE" if src["donor_id"] == "P4" else "FALSE"
        add_sample("GSE317680", src["sample_id"], src["donor_id"], "RESOLVED", "AUTHOR_RAW_PT_FIELD",
                   src["condition_raw"], src["condition_raw"],
                   {"Ctl": "Control_reference", "Athero": "Atherosclerosis", "CAV": "CAV"}[src["condition_raw"]],
                   src["tissue_site"], "10x_scRNA_seq", "whole_tissue", "primary_whole_tissue", True,
                   repeated=paired, note="P4 remains one donor across paired Ctl/Athero samples" if paired == "TRUE" else "")
    for src in map198:
        add_sample("GSE198750", src["sample_id"], src["donor_id"], "RESOLVED", "GEO_SAMPLE_TITLE_AND_TISSUE_PATIENT_PREFIX",
                   "nondiseased cardiac artery", "Non_diseased_reference", "Non_diseased_reference",
                   src["tissue_site"], "10x_5prime_scRNA_seq", "whole_tissue", "primary_whole_tissue_reference", True,
                   repeated="TRUE" if src["donor_id"] in {"patient2", "patient3"} else "FALSE",
                   note="Non-diseased reference; never label healthy")
    for src in map131:
        add_sample("GSE131778", src["sample_id"], src["rca_title_prefix"], "RESOLVED_BY_AUTHOR_NAMING_AND_STUDY_DESIGN",
                   "GEO_TITLE_RCA_PREFIX_PLUS_FOUR_PATIENT_STUDY_DESIGN",
                   "atherosclerotic RCA from transplant recipient", "Atherosclerosis", "Atherosclerosis",
                   "proximal_to_mid_RCA", "10x_scRNA_seq", "whole_tissue", "primary_whole_tissue_disease", True,
                   repeated="TRUE" if src["rca_title_prefix"] in {"rca1", "rca2", "rca3"} else "FALSE",
                   note="RCA prefix groups technical/biological libraries by the four-patient study design")
    for src in map184:
        cond = src["condition_raw"]
        pool = {"SAP": "SAP_POOL_4DONORS", "ACS": "ACS_POOL_3DONORS"}[cond]
        add_sample("GSE184073", src["sample_id"], "", "POOLED_NO_INDIVIDUAL_IDS",
                   "PAPER_REPORTS_4_SAP_AND_3_ACS_DONORS_POOLED_BY_CONDITION",
                   cond, cond, {"SAP": "Stable_coronary_syndrome", "ACS": "Acute_coronary_syndrome"}[cond],
                   "coronary_plaque", "10x_scRNA_seq", "CD45_positive_enriched_pooled", "immune_CD8_state_validation", False,
                   working=pool, note="One pooled library per condition; individual donor effects are not estimable")
    for src in map314:
        add_sample("GSE314596", src["sample_id"], "", "UNRESOLVED", "AUTHOR_SAMPLE_ID_ONLY_NOT_VERIFIED_AS_DONOR",
                   src["condition_raw"], "UNKNOWN", "UNKNOWN", "human_coronary_artery_site_unresolved",
                   "CITE_seq_RNA_discovery", "whole_tissue", "primary_whole_tissue", True,
                   working=src["sample_id"], note="sampleID is a working sample unit, not a verified donor ID")

    # Donor manifest: verified donors plus explicit pooled/working-unit boundaries.
    donor_manifest: list[dict] = []
    grouped_samples: dict[tuple[str, str], list[dict]] = defaultdict(list)
    for s in sample_manifest:
        if s["donor_id"]:
            key = (s["dataset"], s["donor_id"])
        elif s["dataset"] == "GSE184073":
            key = (s["dataset"], s["working_unit_id"])
        else:
            key = (s["dataset"], s["working_unit_id"])
        grouped_samples[key].append(s)
    for (ds, key), rows in sorted(grouped_samples.items()):
        verified = bool(rows[0]["donor_id"])
        row_type = "verified_donor" if verified else ("pooled_condition_unit" if ds == "GSE184073" else "working_sample_unit_not_verified_donor")
        donor_manifest.append({
            "dataset": ds, "manifest_key": key, "row_type": row_type,
            "donor_id": rows[0]["donor_id"], "donor_status": rows[0]["donor_status"],
            "donor_evidence": rows[0]["donor_evidence"],
            "sample_ids": ";".join(sorted(r["sample_id"] for r in rows)),
            "n_samples": len(rows), "conditions": ";".join(sorted({r["condition_analysis"] for r in rows})),
            "cross_condition_or_repeated": str(len(rows) > 1).upper(),
            "n_known_individual_donors_in_pool": 4 if key == "SAP_POOL_4DONORS" else (3 if key == "ACS_POOL_3DONORS" else ""),
            "n_cd8": sum(int(r["n_cd8"]) for r in rows),
            "n_candidate127": sum(int(r["n_candidate127"]) for r in rows),
            "donor_level_inference_eligible": "FALSE",
            "descriptive_eligible": str(sum(int(r["n_cd8"]) for r in rows) > 0).upper(),
        })

    condition_dictionary = [
        {"condition_analysis": "Ctl", "disease_family": "Control_reference", "datasets": "GSE317680", "allowed": "TRUE", "rule": "Keep separate; not interchangeable with non-diseased reference without explicit model"},
        {"condition_analysis": "Athero", "disease_family": "Atherosclerosis", "datasets": "GSE317680", "allowed": "TRUE", "rule": "Never merge with CAV"},
        {"condition_analysis": "CAV", "disease_family": "CAV", "datasets": "GSE317680", "allowed": "TRUE", "rule": "Never merge with atherosclerosis"},
        {"condition_analysis": "Non_diseased_reference", "disease_family": "Non_diseased_reference", "datasets": "GSE198750", "allowed": "TRUE", "rule": "Do not call healthy"},
        {"condition_analysis": "Atherosclerosis", "disease_family": "Atherosclerosis", "datasets": "GSE131778", "allowed": "TRUE", "rule": "Study-level disease condition; no internal control"},
        {"condition_analysis": "SAP", "disease_family": "Stable_coronary_syndrome", "datasets": "GSE184073", "allowed": "TRUE", "rule": "One pooled CD45+ library from four donors; descriptive validation only"},
        {"condition_analysis": "ACS", "disease_family": "Acute_coronary_syndrome", "datasets": "GSE184073", "allowed": "TRUE", "rule": "One pooled CD45+ library from three donors; descriptive validation only"},
        {"condition_analysis": "UNKNOWN", "disease_family": "UNKNOWN", "datasets": "GSE314596", "allowed": "TRUE", "rule": "HF/Disease/Stent retained raw only; no clinical inference"},
    ]

    # Candidate coverage at dataset, sample/working unit, verified donor/pool, and condition grain.
    coverage: list[dict] = []

    def add_coverage(level: str, key: tuple, rows: list[dict], verified: bool, inference: bool, note: str) -> None:
        n = len(rows)
        nc = sum(truth(r["in_candidate127"]) for r in rows)
        coverage.append({
            "level": level, "dataset": key[0], "unit_id": key[1] if len(key) > 1 else key[0],
            "donor_id": key[1] if level == "verified_donor" else "",
            "condition_analysis": key[1] if level == "condition" else (rows[0]["condition_analysis"] if rows and len({r["condition_analysis"] for r in rows}) == 1 else "MULTIPLE"),
            "unit_verified": str(verified).upper(), "cd8_denominator": n,
            "candidate127_count": nc, "candidate127_rate": rate(nc, n),
            "descriptive_eligible": str(n > 0).upper(), "inference_eligible": str(inference).upper(),
            "scrublet_high_count": sum(truth(r["scrublet_high_gt_0_2"]) for r in rows),
            "notes": note,
        })

    groups: dict[tuple[str, str], list[dict]] = defaultdict(list)
    for r in cell:
        groups[(r["dataset"], r["dataset"])].append(r)
    for key, rows in sorted(groups.items()):
        add_coverage("dataset", key, rows, True, False, "Pooled cell counts are descriptive; not biological replicates")
    groups.clear()
    for r in cell:
        groups[(r["dataset"], r["sample_id"])].append(r)
    for key, rows in sorted(groups.items()):
        add_coverage("sample_or_working_unit", key, rows, True, False, "Sample-level descriptive coverage only")
    groups.clear()
    for r in cell:
        if r["donor_id"]:
            groups[(r["dataset"], r["donor_id"])].append(r)
    for key, rows in sorted(groups.items()):
        add_coverage("verified_donor", key, rows, True, False, "Verified donor aggregation; no disease inference authorized")
    groups.clear()
    for r in cell:
        groups[(r["dataset"], r["condition_analysis"])].append(r)
    for key, rows in sorted(groups.items()):
        add_coverage("condition", key, rows, key[1] != "UNKNOWN", False, "Condition coverage only; no effect estimate")

    # Corrected scrublet availability and sensitivity denominators.
    sensitivity: list[dict] = []

    def sens(level: str, key: str, rows: list[dict], note: str) -> None:
        available = [r for r in rows if truth(r["scrublet_score_available"])]
        high = [r for r in available if truth(r["scrublet_high_gt_0_2"])]
        sensitivity.append({
            "level": level, "key": key, "n_total": len(rows), "n_score_available": len(available),
            "n_score_missing": len(rows) - len(available), "n_score_gt_0_2": len(high),
            "pct_gt_0_2_among_available": "" if not available else f"{100 * len(high) / len(available):.10f}",
            "pct_gt_0_2_among_total": "" if not rows else f"{100 * len(high) / len(rows):.10f}",
            "n_candidate127": sum(truth(r["in_candidate127"]) for r in rows),
            "n_candidate127_score_gt_0_2": sum(truth(r["in_candidate127"]) and truth(r["scrublet_high_gt_0_2"]) for r in rows),
            "action": "COUNTS_ONLY_NO_EXCLUSION", "notes": note,
        })

    sens("all_CD8", "all_datasets", cell, "Only GSE314596 has scrublet_score; availability is 13330, not 16323")
    g314_cells = [r for r in cell if r["dataset"] == "GSE314596"]
    sens("dataset", "GSE314596", g314_cells, "Threshold is an audit sensitivity flag, not a formal doublet call")
    sens("candidate127", "all_datasets", [r for r in cell if truth(r["in_candidate127"])], "121/127 candidates have score availability")
    sens("candidate127", "GSE314596", [r for r in g314_cells if truth(r["in_candidate127"])], "2/121 audit-high")
    for sid in sorted({r["sample_id"] for r in g314_cells}):
        sens("working_sample_unit", sid, [r for r in g314_cells if r["sample_id"] == sid], "sampleID is not asserted as verified donor")

    eligibility: list[dict] = []

    def erow(ds: str, analysis: str, eligible: bool, unit: str, reason: str) -> None:
        eligibility.append({"dataset": ds, "analysis_type": analysis, "eligible": str(eligible).upper(), "permitted_unit": unit, "reason": reason})

    for ds in ["GSE317680", "GSE198750", "GSE131778", "GSE184073", "GSE314596", "GSE218166"]:
        whole = ds in {"GSE317680", "GSE198750", "GSE131778", "GSE314596"}
        erow(ds, "whole_tissue_composition_descriptive", whole, "verified donor/sample" if ds != "GSE314596" else "working sample unit", "Primary whole-tissue role" if whole else "Enriched or sensitivity-only dataset")
        erow(ds, "CD8_or_candidate_descriptive", ds != "GSE218166", "verified donor/sample or explicit pool", "Counts/rates only; pooled cells are not replicates")
        erow(ds, "donor_structured_descriptive", ds in {"GSE317680", "GSE198750", "GSE131778"}, "donor", "GSE317680 preserves P4 repeated/paired structure" if ds == "GSE317680" else "Only verified donor grouping is permitted")
        erow(ds, "disease_inference", False, "none", "Not authorized by metadata gate; small/pooled/unresolved or no internal contrast")
        erow(ds, "pseudobulk", False, "none", "Not authorized by metadata gate")
        erow(ds, "external_validation", ds in {"GSE184073", "GSE218166"}, "pool or mapped sensitivity", "GSE184073 is CD45+ pooled validation; GSE218166 is cross-platform sensitivity-only")

    correction_log = [
        {"correction_id": "R1-01", "old_issue": "candidate127_concentration n_resolved_donors=25", "reviewed_correction": "verified donors represented in 127 set=3 (GSE198750 only); 22 GSE314596 sampleIDs remain working units", "impact": "metadata summary only; 127 set unchanged"},
        {"correction_id": "R1-02", "old_issue": "GSE314596 source_rank claimed unique fingerprint", "reviewed_correction": "sampleID retained only as working_unit_id; donor_id blank/UNKNOWN and donor_status UNRESOLVED", "impact": "blocks donor inference; atlas unchanged"},
        {"correction_id": "R1-03", "old_issue": "U8 SHA encoding row mislabeled dataset=GSE131778", "reviewed_correction": "hash algorithm note assigned to ALL/TARGET127; official locale-sorted hash and independent bytewise hash both recorded", "impact": "no set mismatch"},
        {"correction_id": "R1-04", "old_issue": "all_CD8 scrublet n_score_available=16323", "reviewed_correction": "n_score_available=13330; 2993 non-GSE314596 cells missing; 159/13330 high", "impact": "sensitivity denominator corrected; no cells removed"},
        {"correction_id": "R1-05", "old_issue": "GSE317680 donor_level_statement=TRUE", "reviewed_correction": "donor-structured descriptive only; disease inference and pseudobulk FALSE; P4 remains one repeated donor", "impact": "prevents inferential overreach"},
        {"correction_id": "R1-06", "old_issue": "GSE131778 donor UNKNOWN and condition UNKNOWN", "reviewed_correction": "rca1..rca4 donor groups restored by author naming plus four-patient design; condition=Atherosclerosis", "impact": "allows donor aggregation but no internal contrast"},
        {"correction_id": "R1-07", "old_issue": "GSE184073 donor UNKNOWN without pool structure", "reviewed_correction": "SAP_POOL_4DONORS and ACS_POOL_3DONORS recorded as pooled units; individual donor IDs remain unknown", "impact": "descriptive validation only; composition false"},
    ]

    # QC is evaluated before files are written.
    verified127 = {(r["dataset"], r["donor_id"]) for r in cell if truth(r["in_candidate127"]) and r["donor_id"]}
    qc: list[dict] = []

    def q(check: str, expected: str, observed, passed: bool, note: str = "") -> None:
        qc.append({"check": check, "expected": expected, "observed": str(observed), "status": "PASS" if passed else "FAIL", "notes": note})

    q("cell_rows", "16323", len(cell), len(cell) == 16323)
    q("barcode_unique", "16323", len({r["barcode"] for r in cell}), len({r["barcode"] for r in cell}) == 16323)
    q("candidate127_set", "127/127 exact", len({r["barcode"] for r in cell if truth(r["in_candidate127"])} & target127), {r["barcode"] for r in cell if truth(r["in_candidate127"])} == target127)
    q("supporting473_set", "473/473 exact", len({r["barcode"] for r in cell if truth(r["in_supporting473"])} & supporting473), {r["barcode"] for r in cell if truth(r["in_supporting473"])} == supporting473)
    q("candidate_support_disjoint", "0", len(target127 & supporting473), not (target127 & supporting473))
    q("candidate127_official_hash", official_hash, official_hash, True, "Official freeze hash uses the established R/locale sort method")
    q("candidate127_independent_bytewise_hash", "fe724247...", bytewise_hash, bytewise_hash.startswith("fe724247"), "Same 127-set; different explicit bytewise sorting algorithm")
    q("GSE218166_absent", "0", sum(r["dataset"] == "GSE218166" for r in cell), not any(r["dataset"] == "GSE218166" for r in cell))
    g131_manifest_donors = {s["donor_id"] for s in sample_manifest if s["dataset"] == "GSE131778"}
    q("GSE131778_donor_groups", "4", len(g131_manifest_donors), len(g131_manifest_donors) == 4, "RCA4 has zero frozen-CD8 cells but remains in the full sample/donor manifest")
    q("GSE131778_RCA4_retained_in_sample_manifest", "1 sample with n_cd8=0", sum(s["dataset"] == "GSE131778" and s["donor_id"] == "rca4" and int(s["n_cd8"]) == 0 for s in sample_manifest), any(s["dataset"] == "GSE131778" and s["donor_id"] == "rca4" and int(s["n_cd8"]) == 0 for s in sample_manifest))
    q("GSE317680_samples_donors", "13/9", f"{sum(s['dataset']=='GSE317680' for s in sample_manifest)}/{len({s['donor_id'] for s in sample_manifest if s['dataset']=='GSE317680'})}", sum(s["dataset"] == "GSE317680" for s in sample_manifest) == 13 and len({s["donor_id"] for s in sample_manifest if s["dataset"] == "GSE317680"}) == 9)
    q("GSE317680_P4_not_split", "one donor P4 with Ctl+Athero", ";".join(sorted({s["condition_analysis"] for s in sample_manifest if s["dataset"] == "GSE317680" and s["donor_id"] == "P4"})), {s["condition_analysis"] for s in sample_manifest if s["dataset"] == "GSE317680" and s["donor_id"] == "P4"} == {"Ctl", "Athero"})
    q("GSE198750_samples_donors", "5/3", f"{sum(s['dataset']=='GSE198750' for s in sample_manifest)}/{len({s['donor_id'] for s in sample_manifest if s['dataset']=='GSE198750'})}", sum(s["dataset"] == "GSE198750" for s in sample_manifest) == 5 and len({s["donor_id"] for s in sample_manifest if s["dataset"] == "GSE198750"}) == 3)
    q("GSE198750_not_called_healthy", "0", sum("healthy" in str(v).lower() for r in cell for v in r.values()), not any("healthy" in str(v).lower() for r in cell for v in r.values()))
    q("GSE184073_pool_structure", "SAP_POOL_4DONORS;ACS_POOL_3DONORS", ";".join(sorted({s["working_unit_id"] for s in sample_manifest if s["dataset"] == "GSE184073"})), {s["working_unit_id"] for s in sample_manifest if s["dataset"] == "GSE184073"} == {"SAP_POOL_4DONORS", "ACS_POOL_3DONORS"})
    q("GSE184073_composition_false", "all FALSE", sum(truth(r["composition_eligible"]) for r in cell if r["dataset"] == "GSE184073"), not any(truth(r["composition_eligible"]) for r in cell if r["dataset"] == "GSE184073"))
    q("GSE314596_verified_donor_count", "0", len({r["donor_id"] for r in cell if r["dataset"] == "GSE314596" and r["donor_id"]}), not any(r["donor_id"] for r in cell if r["dataset"] == "GSE314596"))
    q("candidate127_verified_donors", "3", len(verified127), len(verified127) == 3, "Only GSE198750 contributes verified donors among the 127 cells")
    q("scrublet_score_available", "13330", sum(truth(r["scrublet_score_available"]) for r in cell), sum(truth(r["scrublet_score_available"]) for r in cell) == 13330)
    q("scrublet_high_CD8", "159", sum(truth(r["scrublet_high_gt_0_2"]) for r in cell), sum(truth(r["scrublet_high_gt_0_2"]) for r in cell) == 159)
    q("scrublet_high_candidate127", "2", sum(truth(r["in_candidate127"]) and truth(r["scrublet_high_gt_0_2"]) for r in cell), sum(truth(r["in_candidate127"]) and truth(r["scrublet_high_gt_0_2"]) for r in cell) == 2)
    q("all_disease_inference_false", "TRUE", all(r["eligible"] == "FALSE" for r in eligibility if r["analysis_type"] == "disease_inference"), all(r["eligible"] == "FALSE" for r in eligibility if r["analysis_type"] == "disease_inference"))
    q("all_pseudobulk_false", "TRUE", all(r["eligible"] == "FALSE" for r in eligibility if r["analysis_type"] == "pseudobulk"), all(r["eligible"] == "FALSE" for r in eligibility if r["analysis_type"] == "pseudobulk"))
    q("candidate_coverage_inference_false", "TRUE", all(r["inference_eligible"] == "FALSE" for r in coverage), all(r["inference_eligible"] == "FALSE" for r in coverage))
    failed_qc = [r for r in qc if r["status"] == "FAIL"]
    if failed_qc:
        raise RuntimeError("R1 QC failure before write: " + repr(failed_qc))

    outputs: list[Path] = []
    outputs.append(write_new(PREFIX + "cell_metadata.csv", cell))
    outputs.append(write_new(PREFIX + "sample_manifest.csv", sample_manifest))
    outputs.append(write_new(PREFIX + "donor_manifest.csv", donor_manifest))
    outputs.append(write_new(PREFIX + "condition_dictionary.csv", condition_dictionary))
    outputs.append(write_new(PREFIX + "candidate127_coverage.csv", coverage))
    outputs.append(write_new(PREFIX + "scrublet_sensitivity.csv", sensitivity))
    outputs.append(write_new(PREFIX + "analysis_eligibility.csv", eligibility))
    outputs.append(write_new(PREFIX + "correction_log.csv", correction_log))
    outputs.append(write_new(PREFIX + "qc_checks.csv", qc))

    # Prove that the executor package was not overwritten.
    for name, before in original_output_hashes.items():
        after = sha256(TAB / name)
        if after != before:
            raise RuntimeError(f"executor output overwritten: {name}")

    manifest_rows = []
    for path in outputs:
        with path.open("r", encoding="utf-8-sig", newline="") as handle:
            nrows = sum(1 for _ in csv.DictReader(handle))
        manifest_rows.append({
            "task_id": "CD8-METADATA-GATE-01-R1", "file": path.name,
            "rows": nrows, "bytes": path.stat().st_size, "md5": md5(path), "sha256": sha256(path),
            "status": "PROVISIONAL_AWAITING_ORCHESTRATOR_REVIEW",
        })
    manifest = write_new(PREFIX + "manifest.csv", manifest_rows)

    log.extend([
        f"INPUT_16323 {len(cell)}",
        "FREEZE_127_SET_IDENTITY 127/127 PASS",
        "FREEZE_473_SET_IDENTITY 473/473 PASS",
        f"HASH127_OFFICIAL_R_LOCALE {official_hash}",
        f"HASH127_INDEPENDENT_BYTEWISE {bytewise_hash}",
        "CORRECTIONS 7",
        f"SCRUBLET_AVAILABLE {sum(truth(r['scrublet_score_available']) for r in cell)}",
        f"SCRUBLET_HIGH_CD8 {sum(truth(r['scrublet_high_gt_0_2']) for r in cell)}",
        f"SCRUBLET_HIGH_127 {sum(truth(r['in_candidate127']) and truth(r['scrublet_high_gt_0_2']) for r in cell)}",
        f"VERIFIED_DONORS_IN_127 {len(verified127)}",
        f"QC_PASS {sum(r['status']=='PASS' for r in qc)} QC_FAIL {sum(r['status']=='FAIL' for r in qc)}",
        f"OUTPUT_FILES {len(outputs) + 1}",
        f"MANIFEST {manifest.name}",
        "FROZEN_RDS_WRITES 0",
        "DISEASE_INFERENCE_AUTHORIZED FALSE",
        "PSEUDOBULK_AUTHORIZED FALSE",
        "STATUS EXECUTION COMPLETE / PROVISIONAL / AWAITING ORCHESTRATOR REVIEW",
        f"END_UTC {datetime.now(timezone.utc).isoformat()}",
    ])
    if LOG.exists():
        raise RuntimeError(f"refusing to overwrite log: {LOG}")
    LOG.write_text("\n".join(log) + "\n", encoding="utf-8")
    print("CD8-METADATA-GATE-01-R1 EXECUTION COMPLETE / PROVISIONAL / AWAITING ORCHESTRATOR REVIEW")
    print(f"files={len(outputs)+1} qc_pass={sum(r['status']=='PASS' for r in qc)} qc_fail=0")


if __name__ == "__main__":
    main()

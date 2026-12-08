#!/usr/bin/env python3
"""PROJECT-AUTHORITY-SNAPSHOT-01 read-only governance snapshot.

This script reconciles current project authority from frozen reports, decision
tables and manifests.  It deliberately does not open RDS objects or any
expression matrix and does not mutate STATUS.md, frozen scientific artifacts,
Git state, or historical files.
"""

from __future__ import annotations

import csv
import hashlib
import shutil
import subprocess
import sys
from datetime import datetime
from pathlib import Path
from typing import Dict, Iterable, List, Mapping, Sequence


ROOT = Path(__file__).resolve().parents[2]
TASK_ID = "PROJECT-AUTHORITY-SNAPSHOT-01"
TASKBOOK_REL = Path("reports/tasks/PROJECT-AUTHORITY-SNAPSHOT-01_executor_task.md")
EXPECTED_TASKBOOK_SHA256 = "bf66e1fcf1ceaab0aefb372beada7097197158cfbbe4724ed5bca8c35b85549a"
STATUS_REL = Path("STATUS.md")
RUN_TS = datetime.now().astimezone().isoformat(timespec="seconds")
SCRIPT_PATH = Path(__file__).resolve()

OUT_REPORT = Path("reports/PROJECT-AUTHORITY-SNAPSHOT-01_executor_evidence.md")
OUT_STAGE = Path("results/tables/PROJECT-AUTHORITY-SNAPSHOT-01_stage_matrix.csv")
OUT_ARTIFACT = Path("results/tables/PROJECT-AUTHORITY-SNAPSHOT-01_authoritative_artifact_manifest.csv")
OUT_SUPERSESSION = Path("results/tables/PROJECT-AUTHORITY-SNAPSHOT-01_supersession_map.csv")
OUT_WORDING = Path("results/tables/PROJECT-AUTHORITY-SNAPSHOT-01_wording_boundary.csv")
OUT_GIT = Path("results/tables/PROJECT-AUTHORITY-SNAPSHOT-01_git_worktree_snapshot.csv")
OUT_QC = Path("results/tables/PROJECT-AUTHORITY-SNAPSHOT-01_qc_checks.csv")
OUT_MANIFEST = Path("results/tables/PROJECT-AUTHORITY-SNAPSHOT-01_output_manifest.csv")
OUT_LOG = Path("logs/PROJECT-AUTHORITY-SNAPSHOT-01.log")
OUT_SEALED_LOG = Path("logs/PROJECT-AUTHORITY-SNAPSHOT-01.log.sealed")

OUTPUT_PATHS = [
    OUT_REPORT,
    OUT_STAGE,
    OUT_ARTIFACT,
    OUT_SUPERSESSION,
    OUT_WORDING,
    OUT_GIT,
    OUT_QC,
    OUT_MANIFEST,
    OUT_LOG,
    OUT_SEALED_LOG,
    Path("scripts/governance/PROJECT-AUTHORITY-SNAPSHOT-01_executor.py"),
]

SOURCE_HIERARCHY = [
    STATUS_REL,
    Path("reports/ATLAS-FREEZE-01_Coronary_Atlas_Freeze_Gate.md"),
    Path("reports/CD8-GATE-01_orchestrator_review_and_freeze.md"),
    Path("reports/CD8-TARGET-01_orchestrator_freeze.md"),
    Path("reports/CD8-METADATA-GATE-01_orchestrator_acceptance_and_freeze.md"),
    Path("reports/B0-CD8-CANDIDATE-DISTRIBUTION-01_orchestrator_acceptance.md"),
    Path("reports/B1-MATCH-TR1_orchestrator_acceptance_and_B1_freeze.md"),
    Path("reports/C0-TR2-AM1-IR1-v2r2_orchestrator_adjudication_and_C0_closeout.md"),
    Path("reports/MOUSE-TPEX-NATIVE-01_literature_evidence_review.md"),
    Path("reports/tasks/MOUSE-TPEX-NATIVE-01_frozen_taskbook_v1.md"),
    Path("reports/MOUSE-TPEX-NATIVE-M1_orchestrator_adjudication.md"),
]


def rel_str(path: Path) -> str:
    return path.as_posix()


def abs_path(path: Path) -> Path:
    return path if path.is_absolute() else ROOT / path


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def file_meta(path: Path) -> Dict[str, str]:
    resolved = abs_path(path)
    if not resolved.is_file():
        return {"exists": "FALSE", "bytes": "", "sha256": ""}
    return {
        "exists": "TRUE",
        "bytes": str(resolved.stat().st_size),
        "sha256": sha256_file(resolved),
    }


def read_csv(path: Path) -> List[Dict[str, str]]:
    with abs_path(path).open("r", encoding="utf-8-sig", newline="") as handle:
        return list(csv.DictReader(handle))


def write_csv(path: Path, fieldnames: Sequence[str], rows: Iterable[Mapping[str, object]]) -> None:
    resolved = abs_path(path)
    resolved.parent.mkdir(parents=True, exist_ok=True)
    with resolved.open("w", encoding="utf-8-sig", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(fieldnames), extrasaction="ignore")
        writer.writeheader()
        for row in rows:
            writer.writerow({name: row.get(name, "") for name in fieldnames})


def run_git(*args: str) -> str:
    result = subprocess.run(
        ["git", "-C", str(ROOT), *args],
        check=False,
        capture_output=True,
        text=True,
        encoding="utf-8",
        errors="replace",
    )
    if result.returncode != 0:
        return ""
    return result.stdout.strip()


def git_snapshot(phase: str) -> Dict[str, object]:
    porcelain = run_git("status", "--porcelain=v1")
    lines = [line for line in porcelain.splitlines() if line.strip()]
    untracked = [line for line in lines if line.startswith("??")]
    tracked = [line for line in lines if not line.startswith("??")]
    deleted = [line for line in tracked if "D" in line[:2]]
    modified = [line for line in tracked if "D" not in line[:2] and any(ch != " " for ch in line[:2])]
    return {
        "timestamp": datetime.now().astimezone().isoformat(timespec="seconds"),
        "snapshot_phase": phase,
        "repository_root": run_git("rev-parse", "--show-toplevel") or "NOT_A_GIT_REPOSITORY",
        "branch": run_git("rev-parse", "--abbrev-ref", "HEAD") or "NO_BRANCH",
        "head": run_git("rev-parse", "HEAD") or "NO_COMMIT",
        "tracked_modified_count": len(modified),
        "tracked_deleted_count": len(deleted),
        "untracked_count": len(untracked),
        "total_visible_changes": len(lines),
        "status_command": "git status --porcelain=v1 (read-only)",
        "notes": "Snapshot only; no Git mutation, cleanup, restore, add or commit was executed.",
    }


def ensure_no_collisions() -> None:
    collisions = []
    for path in OUTPUT_PATHS:
        if path == Path("scripts/governance/PROJECT-AUTHORITY-SNAPSHOT-01_executor.py"):
            continue
        if abs_path(path).exists():
            collisions.append(str(path))
    if collisions:
        raise RuntimeError("Output collision; no existing output was overwritten: " + "; ".join(collisions))


def verify_taskbook() -> Dict[str, str]:
    path = abs_path(TASKBOOK_REL)
    if not path.is_file():
        raise RuntimeError(f"Missing taskbook: {TASKBOOK_REL}")
    meta = file_meta(TASKBOOK_REL)
    if meta["sha256"].lower() != EXPECTED_TASKBOOK_SHA256:
        raise RuntimeError(
            f"Taskbook hash conflict: observed={meta['sha256']} expected={EXPECTED_TASKBOOK_SHA256}"
        )
    return {
        "check_id": "INPUT-01",
        "check": "Frozen taskbook bytes and SHA-256",
        "observed": f"bytes={meta['bytes']}; sha256={meta['sha256']}",
        "expected": f"bytes=10424; sha256={EXPECTED_TASKBOOK_SHA256}",
        "status": "PASS",
        "evidence_path": rel_str(TASKBOOK_REL),
        "notes": "Exact taskbook hash supplied by Orchestrator.",
    }


def verify_local_sources() -> Dict[str, Dict[str, str]]:
    source_meta: Dict[str, Dict[str, str]] = {}
    missing = []
    for path in SOURCE_HIERARCHY:
        meta = file_meta(path)
        source_meta[rel_str(path)] = meta
        if meta["exists"] != "TRUE":
            missing.append(rel_str(path))
    if missing:
        raise RuntimeError("Required source hierarchy file(s) missing: " + "; ".join(missing))
    return source_meta


def verify_frozen_records() -> List[Dict[str, object]]:
    checks: List[Dict[str, object]] = []

    major_gate = {row["metric"]: row["value"] for row in read_csv(Path("results/tables/atlas_major_reviewed_v1_gate.csv"))}
    t_gate = {row["metric"]: row["value"] for row in read_csv(Path("results/tables/atlas_T_reviewed_v1_gate.csv"))}
    expected_major = {"n_cells": "262773", "n_clusters": "32", "n_unmapped_reviewed": "0"}
    expected_t = {"n_T_cells": "49783", "n_T_clusters": "16"}
    major_ok = all(major_gate.get(key) == value for key, value in expected_major.items())
    t_ok = all(t_gate.get(key) == value for key, value in expected_t.items())
    checks.append({
        "check_id": "STATE-01",
        "check": "Frozen whole-tissue and unified-T counts",
        "observed": f"major={major_gate.get('n_cells')}/{major_gate.get('n_clusters')}; T={t_gate.get('n_T_cells')}/{t_gate.get('n_T_clusters')}",
        "expected": "major=262773/32; T=49783/16",
        "status": "PASS" if major_ok and t_ok else "FAIL",
        "evidence_path": "results/tables/atlas_major_reviewed_v1_gate.csv; results/tables/atlas_T_reviewed_v1_gate.csv",
        "notes": "Read-only gate-table reconciliation; no expression object opened.",
    })

    entry_path = Path("results/tables/atlas_CD8_entry_reviewed_v1.csv")
    entry_rows = read_csv(entry_path)
    barcodes = [row.get("barcode", "") for row in entry_rows]
    entry_counts: Dict[str, int] = {}
    for row in entry_rows:
        key = row.get("CD8_entry_reviewed_v1", "")
        entry_counts[key] = entry_counts.get(key, 0) + 1
    expected_entry = {"KEEP": 16323, "HOLD": 8869, "HOLD_MAIT": 2663, "DROP": 21928}
    entry_ok = len(entry_rows) == 49783 and len(barcodes) == len(set(barcodes)) and entry_counts == expected_entry
    checks.append({
        "check_id": "STATE-02",
        "check": "CD8 reviewed-v1 population closure",
        "observed": f"rows={len(entry_rows)}; unique_barcodes={len(set(barcodes))}; classes={entry_counts}",
        "expected": "49783 rows; unique barcodes; KEEP=16323,HOLD=8869,HOLD_MAIT=2663,DROP=21928",
        "status": "PASS" if entry_ok else "FAIL",
        "evidence_path": rel_str(entry_path),
        "notes": "Cell table was read as governance metadata only; no expression layer accessed.",
    })

    target_rows = read_csv(Path("results/tables/atlas_CD8_target01_orchestrator_freeze_v1.csv"))
    target_counts = {row["freeze_id"]: row["n_cells"] for row in target_rows}
    target_ok = target_counts.get("CD8_target_compatible_provisional_candidate_v1") == "127" and target_counts.get("CD8_memory_supporting_dataset_dominant_unresolved_v1") == "473"
    checks.append({
        "check_id": "STATE-03",
        "check": "Human operational candidate/supporting membership",
        "observed": f"candidate={target_counts.get('CD8_target_compatible_provisional_candidate_v1')}; supporting={target_counts.get('CD8_memory_supporting_dataset_dominant_unresolved_v1')}",
        "expected": "candidate=127; supporting=473; membership unchanged",
        "status": "PASS" if target_ok else "FAIL",
        "evidence_path": "results/tables/atlas_CD8_target01_orchestrator_freeze_v1.csv",
        "notes": "Freeze table used as authority; no re-filtering or membership change.",
    })

    metadata_freeze = read_csv(Path("results/tables/atlas_CD8_metadata_gate01_orchestrator_freeze_v1.csv"))[0]
    metadata_ok = metadata_freeze.get("n_cd8_cells") == "16323" and metadata_freeze.get("n_candidate127") == "127" and metadata_freeze.get("n_supporting473") == "473"
    checks.append({
        "check_id": "STATE-04",
        "check": "Metadata-gate frozen counts",
        "observed": f"CD8={metadata_freeze.get('n_cd8_cells')}; candidate={metadata_freeze.get('n_candidate127')}; supporting={metadata_freeze.get('n_supporting473')}",
        "expected": "16323/127/473",
        "status": "PASS" if metadata_ok else "FAIL",
        "evidence_path": "results/tables/atlas_CD8_metadata_gate01_orchestrator_freeze_v1.csv",
        "notes": "PASS WITH RESTRICTIONS remains the current metadata authority.",
    })

    b0 = read_csv(Path("results/tables/atlas_CD8_B0_distribution01_orchestrator_decision_v1.csv"))[0]
    b1_rows = read_csv(Path("results/tables/atlas_CD8_B1_final_orchestrator_decision_v1.csv"))
    c0_rows = read_csv(Path("results/tables/atlas_C0_tr2_am1_ir1_v2r2_orchestrator_decision_v1.csv"))
    b0_ok = b0.get("decision") == "GO_WITH_RESTRICTIONS" and b0.get("n_frozen_candidate") == "127" and b0.get("n_primary_matched") == "126" and b0.get("n_unmatched") == "1"
    b1_status = next((row.get("status", "") for row in b1_rows if row.get("decision_item") == "B1_terminal_status"), "")
    b1_ok = any(row.get("decision_item") == "B1_terminal_status" and row.get("status") == "PASS_WITH_LIMITATION" for row in b1_rows)
    c0_ok = any(row.get("decision_item") == "c0_scientific_status" and row.get("formal_value") == "CLOSED WITH METHOD-BOUNDED NEGATIVE IDENTIFICATION RESULT" for row in c0_rows)
    checks.append({
        "check_id": "STATE-05",
        "check": "B0/B1/C0 current adjudication reconciliation",
        "observed": f"B0={b0.get('decision')}; B1={b1_status}; C0={'closed_method_bounded' if c0_ok else 'unexpected'}",
        "expected": "B0=GO_WITH_RESTRICTIONS; B1=PASS_WITH_LIMITATION; C0=closed method-bounded result",
        "status": "PASS" if b0_ok and b1_ok and c0_ok else "FAIL",
        "evidence_path": "results/tables/atlas_CD8_B0_distribution01_orchestrator_decision_v1.csv; results/tables/atlas_CD8_B1_final_orchestrator_decision_v1.csv; results/tables/atlas_C0_tr2_am1_ir1_v2r2_orchestrator_decision_v1.csv",
        "notes": "Orchestrator records outrank executor proposals and historical taskbooks.",
    })

    m1_text = abs_path(Path("reports/MOUSE-TPEX-NATIVE-M1_orchestrator_adjudication.md")).read_text(encoding="utf-8")
    m1_ok = "M1 FAIL — PRIMARY DATASET NOT SUITABLE UNDER THE FROZEN PRIMARY GATE" in m1_text and "M2 = DO NOT START" in m1_text and "M3–M5 = CLOSED" in m1_text
    checks.append({
        "check_id": "STATE-06",
        "check": "Mouse-native M1 final adjudication replaces authorization",
        "observed": "final FAIL text and downstream closure present" if m1_ok else "final adjudication text incomplete",
        "expected": "M1 final FAIL; M2 DO NOT START; M3–M5 CLOSED",
        "status": "PASS" if m1_ok else "FAIL",
        "evidence_path": "reports/MOUSE-TPEX-NATIVE-M1_orchestrator_adjudication.md",
        "notes": "No biological absence claim is inferred from the dataset-feasibility FAIL.",
    })
    return checks


def local_artifact(stage_id: str, role: str, path: str, authority_status: str = "CURRENT", supersedes: str = "", superseded_by: str = "", notes: str = "") -> Dict[str, str]:
    rel = Path(path)
    meta = file_meta(rel)
    return {
        "stage_id": stage_id,
        "artifact_role": role,
        "path": rel_str(rel),
        "exists": meta["exists"],
        "bytes": meta["bytes"],
        "sha256": meta["sha256"],
        "hash_method": "computed_current",
        "hash_source": "local file read-only hash at execution time",
        "authority_status": authority_status,
        "supersedes": supersedes,
        "superseded_by": superseded_by,
        "notes": notes,
    }


def remote_manifest_artifact(stage_id: str, role: str, row: Mapping[str, str], notes: str = "") -> Dict[str, str]:
    return {
        "stage_id": stage_id,
        "artifact_role": role,
        "path": row["server_path"],
        "exists": "REMOTE_ONLY_ACCEPTED_SOURCE",
        "bytes": row["size_bytes"],
        "sha256": "NOT_RECORDED_IN_SOURCE_MANIFEST",
        "hash_method": "accepted_from_authoritative_manifest",
        "hash_source": f"results/tables/atlas_frozen_v1_manifest.csv; canonical_md5={row['md5']}",
        "authority_status": row["freeze_status"],
        "supersedes": "",
        "superseded_by": "",
        "notes": notes or row["role"],
    }


def build_stage_rows() -> List[Dict[str, str]]:
    return [
        {
            "stage_id": "PRIMARY-WHOLE-TISSUE-ATLAS",
            "branch": "human_mainline",
            "scientific_question": "What is the reviewed whole-tissue coronary atlas reference?",
            "current_status": "CONDITIONAL PASS / REVIEWED-FROZEN CORE / PROVENANCE WARNING",
            "evidence_level": "reviewed_frozen",
            "authoritative_report": "reports/ATLAS-FREEZE-01_Coronary_Atlas_Freeze_Gate.md",
            "authoritative_table": "results/tables/atlas_frozen_v1_manifest.csv;results/tables/atlas_major_reviewed_v1_gate.csv",
            "allowed_use": "Frozen upstream reference and reviewed broad-lineage metadata under provenance caveats.",
            "prohibited_use": "Treating auto labels, historical objects or pooled composition as current authority.",
            "next_authorized_task": "Use only within separately authorized downstream tasks.",
            "notes": "262,773 cells; 32 clusters; reviewed core; 3,594 cross-lineage/mixed cells excluded from composition denominator per freeze report.",
        },
        {
            "stage_id": "UNIFIED-T-CELL-ATLAS",
            "branch": "human_mainline",
            "scientific_question": "What is the reviewed unified T-cell reference?",
            "current_status": "FROZEN / REVIEWED-V1",
            "evidence_level": "reviewed_frozen",
            "authoritative_report": "reports/ATLAS-FREEZE-01_Coronary_Atlas_Freeze_Gate.md",
            "authoritative_table": "results/tables/atlas_T_reviewed_v1_cluster_decisions.csv;results/tables/atlas_T_reviewed_v1_gate.csv",
            "allowed_use": "Reviewed T lineage/subtype/state reference for authorized CD8 routing and descriptive analyses.",
            "prohibited_use": "Fallback to auto labels, v6 standalone labels or re-opening reviewed subtype decisions.",
            "next_authorized_task": "No new task implied by this snapshot; use frozen metadata only.",
            "notes": "49,783 cells; 16 T clusters; reviewed-v1 T subtype/state metadata remains authoritative.",
        },
        {
            "stage_id": "CONVENTIONAL-CD8-ATLAS",
            "branch": "human_cd8",
            "scientific_question": "Which cells are in the reviewed conventional CD8 entry layer?",
            "current_status": "FROZEN / REVIEWED PARTITION V1",
            "evidence_level": "reviewed_frozen",
            "authoritative_report": "reports/CD8-GATE-01_orchestrator_review_and_freeze.md",
            "authoritative_table": "results/tables/atlas_CD8_entry_reviewed_v1.csv;results/tables/atlas_CD8_entry_reviewed_v1_cluster_decisions.csv;results/tables/atlas_CD8_entry_reviewed_v1_manifest.csv",
            "allowed_use": "Frozen CD8 entry metadata and 16,323-cell conventional CD8 atlas under downstream restrictions.",
            "prohibited_use": "Changing KEEP/HOLD/HOLD_MAIT/DROP membership or using deprecated labels.",
            "next_authorized_task": "Only tasks explicitly issued by the Orchestrator.",
            "notes": "16,323 CD8 cells; 11-cluster reviewed partition; 8,869 HOLD and 2,663 HOLD_MAIT remain outside primary entry.",
        },
        {
            "stage_id": "HUMAN-TARGET-ROUTING",
            "branch": "human_cd8",
            "scientific_question": "How is the operational human target-compatible candidate routed?",
            "current_status": "FROZEN OPERATIONAL PROVISIONAL / HIGH-CONFIDENCE TARGET = 0",
            "evidence_level": "frozen_operational_provisional",
            "authoritative_report": "reports/CD8-TARGET-01_orchestrator_freeze.md",
            "authoritative_table": "results/tables/atlas_CD8_target01_orchestrator_freeze_v1.csv;results/tables/atlas_CD8_target01_cell_proposed_status.csv",
            "allowed_use": "127-cell fixed operational target-compatible provisional candidate; 473-cell supporting unresolved set remains separate.",
            "prohibited_use": "Calling the 127 cells stem-like, progenitor-like, Tpex or a validated independent cell type.",
            "next_authorized_task": "Restricted descriptive use only where separately authorized.",
            "notes": "127 candidate cells; 473 supporting unresolved; high-confidence target identity remains 0; GSE314596 contributes 121/127.",
        },
        {
            "stage_id": "CD8-METADATA-GATE-01",
            "branch": "human_metadata",
            "scientific_question": "Which dataset/sample/donor/pool metadata claims are eligible?",
            "current_status": "PASS WITH RESTRICTIONS",
            "evidence_level": "orchestrator_frozen_metadata",
            "authoritative_report": "reports/CD8-METADATA-GATE-01_orchestrator_acceptance_and_freeze.md",
            "authoritative_table": "results/tables/atlas_CD8_metadata_gate01_orchestrator_freeze_v1.csv;results/tables/atlas_CD8_metadata_gate01_reviewed_v1_manifest.csv",
            "allowed_use": "Dataset/sample/donor/pool coverage descriptions; donor-aware aggregation only where donor status is resolved.",
            "prohibited_use": "Pooled-cell disease inference, cross-study disease effects, unsupported donor claims or pseudobulk.",
            "next_authorized_task": "Use only within a separately authorized metadata-bounded task.",
            "notes": "Frozen counts remain CD8=16,323, candidate=127, supporting=473; only 3 verified donors among candidate coverage per adjudication.",
        },
        {
            "stage_id": "B0-CD8-CANDIDATE-DISTRIBUTION-01",
            "branch": "human_cd8",
            "scientific_question": "Is the fixed 127-cell candidate distributed sufficiently for matched-reference work?",
            "current_status": "GO_WITH_RESTRICTIONS",
            "evidence_level": "orchestrator_accepted_gate",
            "authoritative_report": "reports/B0-CD8-CANDIDATE-DISTRIBUTION-01_orchestrator_acceptance.md",
            "authoritative_table": "results/tables/atlas_CD8_B0_distribution01_orchestrator_decision_v1.csv",
            "allowed_use": "Use the frozen 127/473 routing and B1 authorization boundaries exactly as adjudicated.",
            "prohibited_use": "Re-screening candidate membership, mixing 473 supporting cells into primary references or making disease inference.",
            "next_authorized_task": "B1 status is already adjudicated; no new B0 task implied.",
            "notes": "Candidate=127, primary matched=126, unmatched=1; 473 supporting excluded from primary reference basis.",
        },
        {
            "stage_id": "B1-CD8-FUNCTION-01",
            "branch": "human_cd8",
            "scientific_question": "What relative transcriptional-program directions occur in strict matched comparisons?",
            "current_status": "PASS WITH LIMITATION",
            "evidence_level": "orchestrator_accepted_limited",
            "authoritative_report": "reports/B1-MATCH-TR1_orchestrator_acceptance_and_B1_freeze.md",
            "authoritative_table": "results/tables/atlas_CD8_B1_final_orchestrator_decision_v1.csv",
            "allowed_use": "Within-atlas, working-unit-structured relative transcriptional-program direction evidence.",
            "prohibited_use": "Calling it functional validation, causal evidence, disease effect, donor-level inference or identity certification.",
            "next_authorized_task": "No B2/disease continuation authorized by this snapshot.",
            "notes": "B1 v1 remains primary; TR1 is bounded infeasibility/stability evidence; 127 identity wording unchanged.",
        },
        {
            "stage_id": "B2",
            "branch": "human_mainline",
            "scientific_question": "Would disease/condition-level target inference be authorized?",
            "current_status": "CLOSED / NOT AUTHORIZED",
            "evidence_level": "orchestrator_closed",
            "authoritative_report": "reports/B1-MATCH-TR1_orchestrator_acceptance_and_B1_freeze.md",
            "authoritative_table": "results/tables/atlas_CD8_B1_final_orchestrator_decision_v1.csv",
            "allowed_use": "None beyond historical/provenance reference to the closure boundary.",
            "prohibited_use": "Disease comparison, donor-level target abundance inference, disease pseudobulk or condition effect claims.",
            "next_authorized_task": "None; requires a new Orchestrator authorization.",
            "notes": "B1 limitations and metadata restrictions prevent automatic B2 entry.",
        },
        {
            "stage_id": "C0-HUMAN-DRIVEN-CROSS-SPECIES",
            "branch": "cross_species_human_driven",
            "scientific_question": "Does the frozen method identify a mouse state compatible with the human candidate?",
            "current_status": "CLOSED WITH METHOD-BOUNDED NEGATIVE IDENTIFICATION RESULT",
            "evidence_level": "technical_pass_scientific_method_bounded_closeout",
            "authoritative_report": "reports/C0-TR2-AM1-IR1-v2r2_orchestrator_adjudication_and_C0_closeout.md",
            "authoritative_table": "results/tables/atlas_C0_tr2_am1_ir1_v2r2_orchestrator_decision_v1.csv",
            "allowed_use": "Report only the frozen-method identification result with its method boundary.",
            "prohibited_use": "Saying mouse biology lacks stem/progenitor/Tpex states or reopening C0 through result-driven threshold changes.",
            "next_authorized_task": "None in this C0 branch; C1 remains not authorized.",
            "notes": "No qualified seed/component under frozen amended TR2 criteria; this is not biological absence.",
        },
        {
            "stage_id": "MOUSE-NATIVE-M0",
            "branch": "mouse_native",
            "scientific_question": "What independent mouse-native evidence framework and dataset universe were frozen?",
            "current_status": "PASS / EVIDENCE FRAMEWORK FROZEN / NO EXPRESSION ANALYSIS STARTED",
            "evidence_level": "design_evidence_frozen",
            "authoritative_report": "reports/MOUSE-TPEX-NATIVE-01_literature_evidence_review.md",
            "authoritative_table": "results/tables/MOUSE-TPEX-NATIVE-01_marker_program_evidence_table.csv;results/tables/MOUSE-TPEX-NATIVE-01_dataset_feasibility_table.csv",
            "allowed_use": "Independent mouse-native design/provenance baseline; M1 outcome must govern current feasibility.",
            "prohibited_use": "Treating literature clues as expression results or importing human candidate/signature into mouse discovery.",
            "next_authorized_task": "No current M2 authorization after M1 final FAIL; a future route needs a new task.",
            "notes": "Primary candidate GSE210719 and external route semantics are design evidence only; C0 branch remains separate.",
        },
        {
            "stage_id": "MOUSE-NATIVE-M1",
            "branch": "mouse_native",
            "scientific_question": "Is the frozen primary mouse dataset suitable for mouse-native discovery?",
            "current_status": "FAIL — PRIMARY DATASET NOT SUITABLE UNDER THE FROZEN PRIMARY GATE",
            "evidence_level": "orchestrator_final_input_feasibility_fail",
            "authoritative_report": "reports/MOUSE-TPEX-NATIVE-M1_orchestrator_adjudication.md",
            "authoritative_table": "results/tables/mouse_tpex_native_M1_orchestrator_decision_v1.csv",
            "allowed_use": "Dataset feasibility and gate history; descriptive/provenance use under the final adjudication caveats.",
            "prohibited_use": "Interpreting FAIL as mouse biological absence or bypassing the fixed concentration gate with downsampling/sample deletion.",
            "next_authorized_task": "None; any replacement primary route requires a new pre-registered task.",
            "notes": "Fixed concentration gate failed at 719/1,569=45.8254% > 40%; M2 is DO NOT START and M3–M5 are CLOSED.",
        },
        {
            "stage_id": "MOUSE-NATIVE-M2-M5",
            "branch": "mouse_native",
            "scientific_question": "Would mouse-native state discovery/validation stages be active?",
            "current_status": "CLOSED / NOT AUTHORIZED",
            "evidence_level": "orchestrator_closed",
            "authoritative_report": "reports/MOUSE-TPEX-NATIVE-M1_orchestrator_adjudication.md",
            "authoritative_table": "results/tables/mouse_tpex_native_M1_orchestrator_decision_v1.csv",
            "allowed_use": "Historical roadmap context only.",
            "prohibited_use": "Starting M2, M3, M4 or M5 using the failed M1 route or any historical executor proposal.",
            "next_authorized_task": "None; new route requires new Orchestrator authorization.",
            "notes": "M2 DO NOT START; M3–M5 CLOSED under the final M1 adjudication.",
        },
        {
            "stage_id": "C1",
            "branch": "cross_species_downstream",
            "scientific_question": "Is formal time/stage dynamics or downstream mouse/human inference authorized?",
            "current_status": "DO NOT START",
            "evidence_level": "orchestrator_closed",
            "authoritative_report": "reports/C0-TR2-AM1-IR1-v2r2_orchestrator_adjudication_and_C0_closeout.md",
            "authoritative_table": "results/tables/atlas_C0_tr2_am1_ir1_v2r2_orchestrator_decision_v1.csv",
            "allowed_use": "None beyond explicitly stating the authorization boundary.",
            "prohibited_use": "Time/stage abundance or DE, pseudotime, trajectory, communication, SCENIC or new target search.",
            "next_authorized_task": "None; requires a new Orchestrator decision and taskbook.",
            "notes": "No reliable mouse-compatible barcode set/classifier is frozen; C1 remains closed.",
        },
    ]


def build_artifact_rows() -> List[Dict[str, str]]:
    rows: List[Dict[str, str]] = []
    add = rows.append
    add(local_artifact("GOVERNANCE", "current_status_record", "STATUS.md", "CURRENT_STATUS_SOURCE", notes="Read-only source; executor must not modify STATUS.md."))
    add(local_artifact("GOVERNANCE", "frozen_taskbook", rel_str(TASKBOOK_REL), "FROZEN_TASKBOOK", notes=f"Taskbook SHA-256 must equal {EXPECTED_TASKBOOK_SHA256}."))
    add(local_artifact("PRIMARY-WHOLE-TISSUE-ATLAS", "authoritative_freeze_report", "reports/ATLAS-FREEZE-01_Coronary_Atlas_Freeze_Gate.md"))
    add(local_artifact("PRIMARY-WHOLE-TISSUE-ATLAS", "frozen_manifest", "results/tables/atlas_frozen_v1_manifest.csv"))
    add(local_artifact("PRIMARY-WHOLE-TISSUE-ATLAS", "reviewed_major_gate", "results/tables/atlas_major_reviewed_v1_gate.csv"))
    add(local_artifact("UNIFIED-T-CELL-ATLAS", "authoritative_freeze_report", "reports/ATLAS-FREEZE-01_Coronary_Atlas_Freeze_Gate.md"))
    add(local_artifact("UNIFIED-T-CELL-ATLAS", "reviewed_cluster_decisions", "results/tables/atlas_T_reviewed_v1_cluster_decisions.csv"))
    add(local_artifact("UNIFIED-T-CELL-ATLAS", "reviewed_gate", "results/tables/atlas_T_reviewed_v1_gate.csv"))
    add(local_artifact("CONVENTIONAL-CD8-ATLAS", "authoritative_freeze_report", "reports/CD8-GATE-01_orchestrator_review_and_freeze.md"))
    add(local_artifact("CONVENTIONAL-CD8-ATLAS", "frozen_cell_entry", "results/tables/atlas_CD8_entry_reviewed_v1.csv"))
    add(local_artifact("CONVENTIONAL-CD8-ATLAS", "frozen_cluster_decisions", "results/tables/atlas_CD8_entry_reviewed_v1_cluster_decisions.csv"))
    add(local_artifact("CONVENTIONAL-CD8-ATLAS", "frozen_manifest", "results/tables/atlas_CD8_entry_reviewed_v1_manifest.csv"))
    add(local_artifact("HUMAN-TARGET-ROUTING", "authoritative_freeze_report", "reports/CD8-TARGET-01_orchestrator_freeze.md"))
    add(local_artifact("HUMAN-TARGET-ROUTING", "candidate_cell_source", "results/tables/atlas_CD8_target01_cell_proposed_status.csv"))
    add(local_artifact("HUMAN-TARGET-ROUTING", "orchestrator_freeze_table", "results/tables/atlas_CD8_target01_orchestrator_freeze_v1.csv"))
    add(local_artifact("CD8-METADATA-GATE-01", "authoritative_acceptance_report", "reports/CD8-METADATA-GATE-01_orchestrator_acceptance_and_freeze.md"))
    add(local_artifact("CD8-METADATA-GATE-01", "orchestrator_freeze_table", "results/tables/atlas_CD8_metadata_gate01_orchestrator_freeze_v1.csv"))
    add(local_artifact("CD8-METADATA-GATE-01", "reviewed_manifest", "results/tables/atlas_CD8_metadata_gate01_reviewed_v1_manifest.csv"))
    add(local_artifact("CD8-METADATA-GATE-01", "reviewed_cell_metadata", "results/tables/atlas_CD8_metadata_gate01_reviewed_v1_cell_metadata.csv"))
    add(local_artifact("B0-CD8-CANDIDATE-DISTRIBUTION-01", "authoritative_acceptance_report", "reports/B0-CD8-CANDIDATE-DISTRIBUTION-01_orchestrator_acceptance.md"))
    add(local_artifact("B0-CD8-CANDIDATE-DISTRIBUTION-01", "orchestrator_decision", "results/tables/atlas_CD8_B0_distribution01_orchestrator_decision_v1.csv"))
    add(local_artifact("B1-CD8-FUNCTION-01", "authoritative_acceptance_report", "reports/B1-MATCH-TR1_orchestrator_acceptance_and_B1_freeze.md"))
    add(local_artifact("B1-CD8-FUNCTION-01", "orchestrator_final_decision", "results/tables/atlas_CD8_B1_final_orchestrator_decision_v1.csv"))
    add(local_artifact("B1-CD8-FUNCTION-01", "matching_task_freeze_provenance", "results/tables/atlas_CD8_B1_match_tr1_task_freeze_v1.csv", "HISTORICAL_FROZEN_INPUT", notes="Task input only; current status comes from the final B1 adjudication."))
    add(local_artifact("C0-HUMAN-DRIVEN-CROSS-SPECIES", "authoritative_closeout_report", "reports/C0-TR2-AM1-IR1-v2r2_orchestrator_adjudication_and_C0_closeout.md"))
    add(local_artifact("C0-HUMAN-DRIVEN-CROSS-SPECIES", "orchestrator_decision", "results/tables/atlas_C0_tr2_am1_ir1_v2r2_orchestrator_decision_v1.csv"))
    add(local_artifact("MOUSE-NATIVE-M0", "literature_evidence_report", "reports/MOUSE-TPEX-NATIVE-01_literature_evidence_review.md"))
    add(local_artifact("MOUSE-NATIVE-M0", "frozen_taskbook", "reports/tasks/MOUSE-TPEX-NATIVE-01_frozen_taskbook_v1.md"))
    add(local_artifact("MOUSE-NATIVE-M0", "marker_evidence_table", "results/tables/MOUSE-TPEX-NATIVE-01_marker_program_evidence_table.csv"))
    add(local_artifact("MOUSE-NATIVE-M0", "dataset_feasibility_table", "results/tables/MOUSE-TPEX-NATIVE-01_dataset_feasibility_table.csv"))
    add(local_artifact("MOUSE-NATIVE-M1", "authoritative_adjudication_report", "reports/MOUSE-TPEX-NATIVE-M1_orchestrator_adjudication.md"))
    add(local_artifact("MOUSE-NATIVE-M1", "orchestrator_decision", "results/tables/mouse_tpex_native_M1_orchestrator_decision_v1.csv"))
    add(local_artifact("MOUSE-NATIVE-M1", "historical_executor_evidence", "reports/MOUSE-TPEX-NATIVE-M1_executor_evidence.md", "HISTORICAL_PROVENANCE", superseded_by="reports/MOUSE-TPEX-NATIVE-M1_orchestrator_adjudication.md", notes="Executor report retained for provenance; current status is the Orchestrator adjudication."))

    frozen_rows = read_csv(Path("results/tables/atlas_frozen_v1_manifest.csv"))
    remote_map = {
        "primary_atlas_object": ("PRIMARY-WHOLE-TISSUE-ATLAS", "remote_frozen_rds"),
        "major_reviewed_metadata": ("PRIMARY-WHOLE-TISSUE-ATLAS", "remote_frozen_rds"),
        "unified_T_object": ("UNIFIED-T-CELL-ATLAS", "remote_frozen_rds"),
        "T_reviewed_metadata": ("UNIFIED-T-CELL-ATLAS", "remote_frozen_rds"),
        "GSE184073_clean_singlets": ("PRIMARY-WHOLE-TISSUE-ATLAS", "remote_frozen_auxiliary_rds"),
        "GSE218166_mapping_object": ("HUMAN-TARGET-ROUTING", "remote_frozen_sensitivity_rds"),
    }
    for row in frozen_rows:
        if row.get("artifact") in remote_map:
            stage_id, role = remote_map[row["artifact"]]
            add(remote_manifest_artifact(stage_id, role, row, notes="Large object not opened; canonical MD5/size accepted from atlas_frozen_v1_manifest.csv."))
    return rows


def build_supersession_rows() -> List[Dict[str, str]]:
    return [
        {"artifact_or_claim": "MOUSE-TPEX-NATIVE-M1 authorization", "prior_status": "AUTHORIZED / NOT STARTED", "current_status": "FAIL — PRIMARY DATASET NOT SUITABLE UNDER THE FROZEN PRIMARY GATE", "superseding_authority": "reports/MOUSE-TPEX-NATIVE-M1_orchestrator_adjudication.md", "reason": "Final adjudication replaced authorization after fixed concentration gate failure.", "may_be_used_for_current_claims": "NO"},
        {"artifact_or_claim": "MOUSE-TPEX-NATIVE-M1 executor proposed status", "prior_status": "M1 FAIL PROPOSED", "current_status": "Orchestrator final M1 FAIL", "superseding_authority": "reports/MOUSE-TPEX-NATIVE-M1_orchestrator_adjudication.md", "reason": "Executor proposal is retained as provenance but cannot be the authority.", "may_be_used_for_current_claims": "PROVENANCE ONLY"},
        {"artifact_or_claim": "M1 generic QC/raw-count wording", "prior_status": "8/8 generic QC PASS; raw counts unavailable", "current_status": "Generic QC not evaluable from normalized matrix; SRA raw recoverable but not staged/rebuilt", "superseding_authority": "reports/MOUSE-TPEX-NATIVE-M1_orchestrator_adjudication.md", "reason": "Orchestrator corrected the evidence interpretation.", "may_be_used_for_current_claims": "NO AS FINAL QC CLAIM"},
        {"artifact_or_claim": "mouse_tpex_native_M1_source_file_manifest URL provenance", "prior_status": "Manifest provenance complete", "current_status": "URL fields superseded; file hashes retained", "superseding_authority": "reports/MOUSE-TPEX-NATIVE-M1_orchestrator_adjudication.md", "reason": "Features/barcodes/metadata URL fallback error was formally corrected.", "may_be_used_for_current_claims": "HASHES ONLY"},
        {"artifact_or_claim": "GSE154817 rows in M1 outputs", "prior_status": "Included supportive route", "current_status": "OUT_OF_SCOPE_FOR_M1", "superseding_authority": "reports/MOUSE-TPEX-NATIVE-M1_orchestrator_adjudication.md", "reason": "Dataset was not in frozen M0/M1 universe.", "may_be_used_for_current_claims": "NO FOR M1 ROLE"},
        {"artifact_or_claim": "B0 failed_attempt_* artifacts", "prior_status": "Historical failed-success attempts", "current_status": "Debug provenance only; unprefixed B0 outputs are authoritative", "superseding_authority": "reports/B0-CD8-CANDIDATE-DISTRIBUTION-01_orchestrator_acceptance.md", "reason": "Formal acceptance explicitly excludes failed attempts from current evidence chain.", "may_be_used_for_current_claims": "NO"},
        {"artifact_or_claim": "B0 executor proposal", "prior_status": "EXECUTION COMPLETE / AWAITING ORCHESTRATOR REVIEW", "current_status": "GO_WITH_RESTRICTIONS", "superseding_authority": "reports/B0-CD8-CANDIDATE-DISTRIBUTION-01_orchestrator_acceptance.md", "reason": "Orchestrator decision controls candidate routing and B1 authorization.", "may_be_used_for_current_claims": "YES AS ROUTING BOUNDARY"},
        {"artifact_or_claim": "B1 TR1 revised matching as primary", "prior_status": "Revised references proposed for stability", "current_status": "Sensitivity evidence only; B1 v1 remains primary", "superseding_authority": "reports/B1-MATCH-TR1_orchestrator_acceptance_and_B1_freeze.md", "reason": "Overall balance was worse than B1 v1 and primary replacement was rejected.", "may_be_used_for_current_claims": "NO AS PRIMARY"},
        {"artifact_or_claim": "B1 matching balance figure", "prior_status": "Available for reporting", "current_status": "REJECTED_FOR_REPORTING_PENDING_DISPLAY_FIX", "superseding_authority": "reports/B1-MATCH-TR1_orchestrator_acceptance_and_B1_freeze.md", "reason": "Display did not show a complete version-by-metric comparison.", "may_be_used_for_current_claims": "NO UNTIL DISPLAY FIX"},
        {"artifact_or_claim": "CD8 metadata executor 23-table package", "prior_status": "Executor evidence", "current_status": "Historical; reviewed-v1 orchestrator metadata is authoritative", "superseding_authority": "reports/CD8-METADATA-GATE-01_orchestrator_acceptance_and_freeze.md", "reason": "Formal report states the original executor tables are no longer authoritative metadata.", "may_be_used_for_current_claims": "PROVENANCE ONLY"},
        {"artifact_or_claim": "C0-TR1/C0-TR2/AM1/IR1 intermediate attempts", "prior_status": "Historical HOLD/implementation-repair/partial results", "current_status": "C0 CLOSED WITH METHOD-BOUNDED NEGATIVE IDENTIFICATION RESULT", "superseding_authority": "reports/C0-TR2-AM1-IR1-v2r2_orchestrator_adjudication_and_C0_closeout.md", "reason": "Final closeout is the current C0 authority; intermediate attempts remain history.", "may_be_used_for_current_claims": "HISTORY ONLY"},
        {"artifact_or_claim": "M1 independent audit saying AUTHORIZED / NOT STARTED", "prior_status": "Independent audit claim", "current_status": "Not accepted as current M1 authority", "superseding_authority": "reports/MOUSE-TPEX-NATIVE-M1_orchestrator_adjudication.md", "reason": "It did not inspect formal M1 outputs and conflicts with the final adjudication.", "may_be_used_for_current_claims": "NO"},
        {"artifact_or_claim": "Auto labels and v6 standalone labels", "prior_status": "Exploratory/diagnostic labels", "current_status": "Not authoritative for reviewed current state", "superseding_authority": "reports/ATLAS-FREEZE-01_Coronary_Atlas_Freeze_Gate.md", "reason": "Reviewed-v1 labels are the authority for current downstream work.", "may_be_used_for_current_claims": "NO"},
    ]


def build_wording_rows() -> List[Dict[str, str]]:
    return [
        {"topic": "Human 127 cells", "allowed_wording": "127-cell CD8_target_compatible_provisional_candidate_v1; fixed operational provisional candidate", "prohibited_wording": "confirmed stem-like CD8; progenitor-like CD8; Tpex; progenitor exhausted CD8; validated independent cell type", "rationale": "Target freeze retains an operational candidate only; high-confidence target identity is 0.", "authority_source": "reports/CD8-TARGET-01_orchestrator_freeze.md"},
        {"topic": "Human 473 cells", "allowed_wording": "473-cell supporting unresolved/boundary population", "prohibited_wording": "target cells; primary matched reference; identity-confirmed memory population", "rationale": "Supporting cells remain separate and excluded from primary reference basis.", "authority_source": "reports/CD8-TARGET-01_orchestrator_freeze.md"},
        {"topic": "B1", "allowed_wording": "within-atlas relative transcriptional-program direction evidence with limitations", "prohibited_wording": "functional validation; causal effect; disease effect; donor-level replication; identity certification", "rationale": "B1 is PASS WITH LIMITATION and matching balance was not fully met.", "authority_source": "reports/B1-MATCH-TR1_orchestrator_acceptance_and_B1_freeze.md"},
        {"topic": "Human-driven C0", "allowed_wording": "no state met the frozen method-specific cross-species identification criteria", "prohibited_wording": "mouse lacks a biological Tpex/stem/progenitor state; human candidate has no mouse counterpart in biology", "rationale": "C0 is a method-bounded negative identification result, not biological absence.", "authority_source": "reports/C0-TR2-AM1-IR1-v2r2_orchestrator_adjudication_and_C0_closeout.md"},
        {"topic": "Mouse-native M1", "allowed_wording": "GSE210719 failed the frozen primary dataset-feasibility gate", "prohibited_wording": "mouse Tpex is absent; mouse-native biology is negative; M1 failure proves no mouse state", "rationale": "M1 is an input suitability failure driven by sample concentration; it is not a biological conclusion.", "authority_source": "reports/MOUSE-TPEX-NATIVE-M1_orchestrator_adjudication.md"},
        {"topic": "Mouse-native M0", "allowed_wording": "independent mouse-native evidence/design framework frozen", "prohibited_wording": "mouse expression discovery completed; mouse state identified", "rationale": "M0 froze literature/design evidence without expression analysis.", "authority_source": "reports/MOUSE-TPEX-NATIVE-01_literature_evidence_review.md"},
        {"topic": "Disease and donor claims", "allowed_wording": "dataset/sample/donor/pool coverage description within resolved metadata boundaries", "prohibited_wording": "pooled-cell disease effect; unsupported donor inference; cross-study disease comparison; formal condition effect", "rationale": "Metadata gate is PASS WITH RESTRICTIONS and does not authorize blanket inference.", "authority_source": "reports/CD8-METADATA-GATE-01_orchestrator_acceptance_and_freeze.md"},
        {"topic": "C1", "allowed_wording": "DO NOT START / not authorized", "prohibited_wording": "time/stage dynamics; trajectory; pseudotime; downstream mouse/human state comparison", "rationale": "No reliable mouse-compatible barcode set/classifier is frozen.", "authority_source": "reports/C0-TR2-AM1-IR1-v2r2_orchestrator_adjudication_and_C0_closeout.md"},
    ]


def build_output_manifest() -> List[Dict[str, str]]:
    rows: List[Dict[str, str]] = []
    output_items = [
        ("report", OUT_REPORT),
        ("table", OUT_STAGE),
        ("table", OUT_ARTIFACT),
        ("table", OUT_SUPERSESSION),
        ("table", OUT_WORDING),
        ("table", OUT_GIT),
        ("table", OUT_QC),
        ("log", OUT_LOG),
        ("log", OUT_SEALED_LOG),
        ("script", Path("scripts/governance/PROJECT-AUTHORITY-SNAPSHOT-01_executor.py")),
    ]
    for artifact_type, path in output_items:
        meta = file_meta(path)
        rows.append({
            "artifact_type": artifact_type,
            "path": str(abs_path(path)).replace("\\", "/"),
            "exists": meta["exists"],
            "bytes": meta["bytes"],
            "sha256": meta["sha256"],
            "status": "HASHED_CLOSED" if meta["exists"] == "TRUE" else "MISSING",
            "note": "New output; bytes and SHA-256 checked after generation." if path != OUT_SEALED_LOG else "Sealed log; active/sealed equality checked separately.",
        })
    rows.append({
        "artifact_type": "manifest",
        "path": str(abs_path(OUT_MANIFEST)).replace("\\", "/"),
        "exists": "TRUE",
        "bytes": "",
        "sha256": "",
        "status": "SELF_HASH_NOT_APPLICABLE",
        "note": "Self-referential manifest row intentionally excluded from hash closure; final manifest is checked for all other outputs.",
    })
    return rows


def validate_output_manifest(rows: Sequence[Mapping[str, str]]) -> Dict[str, object]:
    missing = []
    mismatch = []
    hashable = 0
    for row in rows:
        if row.get("status") == "SELF_HASH_NOT_APPLICABLE":
            continue
        hashable += 1
        path = Path(row["path"])
        if not path.is_file():
            missing.append(row["path"])
            continue
        observed = file_meta(path)
        if observed["bytes"] != row.get("bytes") or observed["sha256"].lower() != row.get("sha256", "").lower():
            mismatch.append({"path": row["path"], "manifest": row, "observed": observed})
    return {"hashable": hashable, "missing": missing, "mismatch": mismatch, "pass": not missing and not mismatch}


def make_report(stage_rows: Sequence[Mapping[str, str]], artifact_rows: Sequence[Mapping[str, str]], supersession_rows: Sequence[Mapping[str, str]], wording_rows: Sequence[Mapping[str, str]], qc_rows: Sequence[Mapping[str, object]], git_rows: Sequence[Mapping[str, object]], manifest_check: Mapping[str, object], input_integrity: str, status_hash: str, terminal_status: str) -> str:
    current_statuses = "; ".join(f"{row['stage_id']}={row['current_status']}" for row in stage_rows)
    local_artifacts = sum(1 for row in artifact_rows if row.get("exists") == "TRUE")
    remote_artifacts = sum(1 for row in artifact_rows if row.get("exists") == "REMOTE_ONLY_ACCEPTED_SOURCE")
    qc_pass = sum(1 for row in qc_rows if row.get("status") == "PASS")
    qc_fail = sum(1 for row in qc_rows if row.get("status") == "FAIL")
    git_final = git_rows[-1]
    return f"""# {TASK_ID} Executor Evidence Package

- Task ID: `{TASK_ID}`
- Execution timestamp: `{RUN_TS}`
- Taskbook: `{rel_str(TASKBOOK_REL)}`; bytes=10424; SHA-256=`{EXPECTED_TASKBOOK_SHA256}`.
- Scope: read-only authority-state reconciliation, provenance, artifact/hash manifest, supersession and wording boundaries.
- Scientific analysis: **not executed**. No expression matrix or RDS object was opened; no single-cell/statistical analysis was run.
- `STATUS.md`: read-only; pre/post SHA-256=`{status_hash}`; unchanged.

## Current authority matrix

- Current stage rows: `{len(stage_rows)}`; exactly one row for each frozen Section 3 stage.
- Current statuses: `{current_statuses}`
- Current authority is selected by newest Orchestrator adjudication over executor proposals, historical taskbooks and chronological STATUS entries.

## Artifact and provenance reconciliation

- Authoritative artifact rows: `{len(artifact_rows)}`; local computed artifacts=`{local_artifacts}`; accepted remote-only large-object records=`{remote_artifacts}`.
- Large RDS objects were not opened. Their canonical size/MD5 are explicitly accepted from `results/tables/atlas_frozen_v1_manifest.csv`; source SHA-256 is not silently invented.
- Supersession/historical records: `{len(supersession_rows)}`.
- Wording-boundary rows: `{len(wording_rows)}`.

## Frozen-state checks

- Input integrity: `{input_integrity}`.
- QC rows: PASS=`{qc_pass}`, FAIL=`{qc_fail}`.
- Human frozen counts preserved: whole-tissue 262,773; unified T 49,783; conventional CD8 16,323; target 127; supporting 473; high-confidence target 0.
- B1 remains `PASS WITH LIMITATION`, with relative transcriptional-program direction wording only.
- C0 and mouse-native M0/M1 are separated. C0 remains method-bounded closure; mouse-native M1 remains final dataset-feasibility FAIL.
- Current Git snapshot (final phase): branch=`{git_final.get('branch')}`, HEAD=`{git_final.get('head')}`, tracked modified=`{git_final.get('tracked_modified_count')}`, tracked deleted=`{git_final.get('tracked_deleted_count')}`, untracked=`{git_final.get('untracked_count')}`, total visible changes=`{git_final.get('total_visible_changes')}`. This is a read-only risk snapshot; existing changes were not altered.

## Output closure

- Output manifest hashable rows: `{manifest_check.get('hashable')}`; missing=`{len(manifest_check.get('missing', []))}`; mismatches=`{len(manifest_check.get('mismatch', []))}`; closure=`{'PASS' if manifest_check.get('pass') else 'FAIL'}`.
- Active and sealed logs are required to be byte-identical; the final log records this closure.
- All outputs use the prefix `{TASK_ID}`; no existing scientific artifact, frozen file, historical log or `STATUS.md` was overwritten.

## Problems requiring Orchestrator attention

1. The current matrix intentionally preserves the M1 final FAIL, B1 limitation, C0 method-bounded closeout and C1 `DO NOT START`; this snapshot does not reopen or repair them.
2. Remote-only large RDS objects are represented from the accepted canonical manifest; no current local object hash was recomputed.
3. Existing worktree contains pre-existing tracked modifications and many untracked project artifacts; they are recorded, not adjudicated or cleaned.

## Executor terminal status

`{terminal_status}`
"""


def main() -> int:
    try:
        ensure_no_collisions()
        taskbook_check = verify_taskbook()
        source_meta_pre = verify_local_sources()
        status_meta_pre = file_meta(STATUS_REL)
        pre_git = git_snapshot("pre_output")
        frozen_checks = verify_frozen_records()

        stage_rows = build_stage_rows()
        artifact_rows = build_artifact_rows()
        supersession_rows = build_supersession_rows()
        wording_rows = build_wording_rows()

        stage_fields = ["stage_id", "branch", "scientific_question", "current_status", "evidence_level", "authoritative_report", "authoritative_table", "allowed_use", "prohibited_use", "next_authorized_task", "notes"]
        artifact_fields = ["stage_id", "artifact_role", "path", "exists", "bytes", "sha256", "hash_method", "hash_source", "authority_status", "supersedes", "superseded_by", "notes"]
        supersession_fields = ["artifact_or_claim", "prior_status", "current_status", "superseding_authority", "reason", "may_be_used_for_current_claims"]
        wording_fields = ["topic", "allowed_wording", "prohibited_wording", "rationale", "authority_source"]
        qc_fields = ["check_id", "check", "observed", "expected", "status", "evidence_path", "notes"]
        git_fields = ["timestamp", "snapshot_phase", "repository_root", "branch", "head", "tracked_modified_count", "tracked_deleted_count", "untracked_count", "total_visible_changes", "status_command", "notes"]

        write_csv(OUT_STAGE, stage_fields, stage_rows)
        write_csv(OUT_ARTIFACT, artifact_fields, artifact_rows)
        write_csv(OUT_SUPERSESSION, supersession_fields, supersession_rows)
        write_csv(OUT_WORDING, wording_fields, wording_rows)
        core_git = git_snapshot("after_core_outputs")
        write_csv(OUT_GIT, git_fields, [pre_git, core_git])

        local_missing = [row["path"] for row in artifact_rows if row.get("exists") == "FALSE"]
        source_meta_post_core = {rel_str(path): file_meta(path) for path in SOURCE_HIERARCHY}
        unchanged = all(source_meta_pre[key] == source_meta_post_core[key] for key in source_meta_pre)
        status_meta_post_core = file_meta(STATUS_REL)
        status_unchanged = status_meta_pre == status_meta_post_core

        qc_rows: List[Dict[str, object]] = list(frozen_checks)
        qc_rows.extend([
            taskbook_check,
            {
                "check_id": "INPUT-02",
                "check": "Required source hierarchy availability",
                "observed": f"{len(SOURCE_HIERARCHY) - len(local_missing)}/{len(SOURCE_HIERARCHY)} local sources present",
                "expected": f"{len(SOURCE_HIERARCHY)}/{len(SOURCE_HIERARCHY)}",
                "status": "PASS" if not local_missing else "FAIL",
                "evidence_path": "; ".join(rel_str(path) for path in SOURCE_HIERARCHY),
                "notes": "All source files are ordinary text/CSV governance inputs; no expression matrix read.",
            },
            {
                "check_id": "INPUT-03",
                "check": "Frozen input pre/post bytes and SHA-256",
                "observed": "all unchanged" if unchanged else "one or more source hashes changed",
                "expected": "all unchanged",
                "status": "PASS" if unchanged else "FAIL",
                "evidence_path": rel_str(OUT_ARTIFACT),
                "notes": "Includes STATUS.md and all source-hierarchy files; no source was written.",
            },
            {
                "check_id": "INPUT-04",
                "check": "STATUS.md pre/post integrity",
                "observed": f"bytes={status_meta_post_core['bytes']}; sha256={status_meta_post_core['sha256']}",
                "expected": f"unchanged from pre={status_meta_pre['sha256']}",
                "status": "PASS" if status_unchanged else "FAIL",
                "evidence_path": "STATUS.md",
                "notes": "Executor did not update STATUS.md.",
            },
            {
                "check_id": "AUTH-01",
                "check": "Current authority stage row uniqueness",
                "observed": f"rows={len(stage_rows)}; unique_stage_ids={len({row['stage_id'] for row in stage_rows})}",
                "expected": "13 rows and 13 unique stage IDs",
                "status": "PASS" if len(stage_rows) == 13 and len({row['stage_id'] for row in stage_rows}) == 13 else "FAIL",
                "evidence_path": rel_str(OUT_STAGE),
                "notes": "Historical states are excluded from the current matrix and retained in supersession map.",
            },
            {
                "check_id": "AUTH-02",
                "check": "Current report/table pointers",
                "observed": f"missing_local_artifacts={len(local_missing)}; remote_only_accepted={sum(1 for row in artifact_rows if row.get('exists') == 'REMOTE_ONLY_ACCEPTED_SOURCE')}",
                "expected": "no missing local authority pointers; remote-only objects explicitly documented",
                "status": "PASS" if not local_missing else "FAIL",
                "evidence_path": rel_str(OUT_ARTIFACT),
                "notes": "Remote-only large objects carry accepted canonical manifest source and no invented SHA-256.",
            },
            {
                "check_id": "AUTH-03",
                "check": "C0 and mouse-native branch separation",
                "observed": "separate stage IDs and authority reports",
                "expected": "C0 human-driven and mouse-native M0/M1 not conflated",
                "status": "PASS",
                "evidence_path": "reports/C0-TR2-AM1-IR1-v2r2_orchestrator_adjudication_and_C0_closeout.md; reports/MOUSE-TPEX-NATIVE-M1_orchestrator_adjudication.md",
                "notes": "No downstream analysis was started.",
            },
            {
                "check_id": "AUTH-04",
                "check": "Wording boundary completeness",
                "observed": f"topics={len(wording_rows)}; human candidate, B1, C0, M1, disease/donor and C1 covered",
                "expected": "required wording-boundary topics present",
                "status": "PASS",
                "evidence_path": rel_str(OUT_WORDING),
                "notes": "Prohibited identity upgrades and biological-absence wording are explicit.",
            },
            {
                "check_id": "ANALYSIS-01",
                "check": "Prohibited analysis and Git mutation firewall",
                "observed": "governance files only; no RDS/expression open; no analysis; no Git mutation",
                "expected": "no prohibited analysis or Git mutation",
                "status": "PASS",
                "evidence_path": rel_str(SCRIPT_PATH.relative_to(ROOT)),
                "notes": "Script uses only reports, CSV/TSV-style governance records, hashes and filesystem metadata.",
            },
        ])
        write_csv(OUT_QC, qc_fields, qc_rows)

        terminal_status = "SNAPSHOT PASS PROPOSED / AWAITING ORCHESTRATOR REVIEW"
        preliminary_check = {"hashable": 0, "missing": [], "mismatch": [], "pass": False}
        report_text = make_report(stage_rows, artifact_rows, supersession_rows, wording_rows, qc_rows, [pre_git, core_git], preliminary_check, "PENDING_FINAL_POSTCHECK", status_meta_pre["sha256"], terminal_status)
        abs_path(OUT_REPORT).parent.mkdir(parents=True, exist_ok=True)
        abs_path(OUT_REPORT).write_text(report_text, encoding="utf-8")

        log_lines = [
            f"{RUN_TS} | task={TASK_ID} | taskbook_sha256={EXPECTED_TASKBOOK_SHA256}",
            f"{RUN_TS} | scope=read_only_governance_reconciliation | expression_or_rds_read=FALSE",
            f"{RUN_TS} | source_hierarchy={len(SOURCE_HIERARCHY)}/{len(SOURCE_HIERARCHY)} present | frozen_record_checks={sum(1 for row in frozen_checks if row['status'] == 'PASS')}/{len(frozen_checks)} PASS",
            f"{RUN_TS} | stage_rows={len(stage_rows)} | artifact_rows={len(artifact_rows)} | supersession_rows={len(supersession_rows)} | wording_rows={len(wording_rows)}",
            f"{RUN_TS} | status_md_unchanged={status_unchanged} | frozen_inputs_unchanged={unchanged}",
            f"{RUN_TS} | output_manifest_self_hash=NOT_APPLICABLE | final closure is checked after all outputs are written",
        ]
        abs_path(OUT_LOG).parent.mkdir(parents=True, exist_ok=True)
        abs_path(OUT_LOG).write_text("\n".join(log_lines) + "\n", encoding="utf-8")
        shutil.copyfile(abs_path(OUT_LOG), abs_path(OUT_SEALED_LOG))

        manifest_rows = build_output_manifest()
        write_csv(OUT_MANIFEST, ["artifact_type", "path", "exists", "bytes", "sha256", "status", "note"], manifest_rows)
        first_manifest_check = validate_output_manifest(manifest_rows)
        if not first_manifest_check["pass"]:
            raise RuntimeError(f"Initial output manifest closure failed: {first_manifest_check}")

        qc_rows.append({
            "check_id": "OUTPUT-01",
            "check": "Output manifest bytes/SHA-256 closure",
            "observed": f"hashable={first_manifest_check['hashable']}; missing={len(first_manifest_check['missing'])}; mismatch={len(first_manifest_check['mismatch'])}",
            "expected": "all hashable outputs present with matching bytes/SHA-256",
            "status": "PASS",
            "evidence_path": rel_str(OUT_MANIFEST),
            "notes": "Manifest self-hash intentionally not applicable.",
        })
        write_csv(OUT_QC, qc_fields, qc_rows)

        final_git = git_snapshot("final_outputs")
        write_csv(OUT_GIT, git_fields, [pre_git, core_git, final_git])
        final_input_meta = {rel_str(path): file_meta(path) for path in SOURCE_HIERARCHY}
        final_status_meta = file_meta(STATUS_REL)
        final_unchanged = all(source_meta_pre[key] == final_input_meta[key] for key in source_meta_pre)
        final_status_unchanged = status_meta_pre == final_status_meta
        final_manifest_check = validate_output_manifest(build_output_manifest())
        final_report_text = make_report(stage_rows, artifact_rows, supersession_rows, wording_rows, qc_rows, [pre_git, core_git, final_git], final_manifest_check, "PASS" if final_unchanged else "FAIL", final_status_meta["sha256"], terminal_status)
        abs_path(OUT_REPORT).write_text(final_report_text, encoding="utf-8")

        final_log_lines = log_lines + [
            f"{RUN_TS} | output_manifest_hashable={final_manifest_check['hashable']} | missing={len(final_manifest_check['missing'])} | mismatch={len(final_manifest_check['mismatch'])}",
            f"{RUN_TS} | active_sealed_log_byte_identity={abs_path(OUT_LOG).read_bytes() == abs_path(OUT_SEALED_LOG).read_bytes()}",
            f"{RUN_TS} | final_input_integrity={final_unchanged} | STATUS_md_unchanged={final_status_unchanged}",
            f"{RUN_TS} | terminal_status={terminal_status}",
        ]
        abs_path(OUT_LOG).write_text("\n".join(final_log_lines) + "\n", encoding="utf-8")
        shutil.copyfile(abs_path(OUT_LOG), abs_path(OUT_SEALED_LOG))

        final_manifest_rows = build_output_manifest()
        write_csv(OUT_MANIFEST, ["artifact_type", "path", "exists", "bytes", "sha256", "status", "note"], final_manifest_rows)
        final_manifest_check = validate_output_manifest(final_manifest_rows)
        if not final_manifest_check["pass"] or not final_unchanged or not final_status_unchanged:
            raise RuntimeError(f"Final closure failed: manifest={final_manifest_check}; input_unchanged={final_unchanged}; status_unchanged={final_status_unchanged}")

        # Sealed log must be identical after the last log write.
        if abs_path(OUT_LOG).read_bytes() != abs_path(OUT_SEALED_LOG).read_bytes():
            raise RuntimeError("Active and sealed logs are not byte-identical")

        # The final report is intentionally not rewritten after this point: its hash is now captured in the final manifest.
        print(f"{TASK_ID}={terminal_status}")
        print(f"OUTPUT_MANIFEST_HASHABLE={final_manifest_check['hashable']}; OUTPUT_MANIFEST_MISSING={len(final_manifest_check['missing'])}; OUTPUT_MANIFEST_MISMATCH={len(final_manifest_check['mismatch'])}")
        print(f"STAGE_ROWS={len(stage_rows)}; ARTIFACT_ROWS={len(artifact_rows)}; SUPERSESSION_ROWS={len(supersession_rows)}; WORDING_ROWS={len(wording_rows)}")
        print(f"STATUS_MD_SHA256={final_status_meta['sha256']}; INPUT_INTEGRITY={final_unchanged}; EXPRESSION_OR_RDS_READ=FALSE")
        return 0
    except Exception as exc:  # pragma: no cover - terminal evidence is emitted for the executor
        print(f"{TASK_ID}=RETURN FOR CORRECTION / AWAITING ORCHESTRATOR REVIEW", file=sys.stderr)
        print(f"ERROR={exc}", file=sys.stderr)
        return 2


if __name__ == "__main__":
    raise SystemExit(main())

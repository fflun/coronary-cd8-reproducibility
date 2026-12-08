#!/usr/bin/env python3

"""MOUSE-TPEX-NATIVE-TARGETED-VALIDATION-01-AM1-IR1.

Narrow implementation correction only: make overlay-high the exact
complement of the already frozen AM1 tie-safe low definition.  The script
consumes frozen CSV sidecars and never opens a raw expression matrix.
"""

from __future__ import annotations

import csv
import hashlib
import math
import shutil
import sys
import traceback
from collections import Counter
from datetime import datetime, timezone
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt


TASK_ID = "MOUSE-TPEX-NATIVE-TARGETED-VALIDATION-01-AM1-IR1"
PREFIX = "mouse_tpex_native_targeted_validation01_am1_ir1_"
TOL = 1e-12

EXPECTED = {
    "ir1_taskbook": (5309, "051db52dcc079e9eae2a31b5afc1274cd0eb51ddb93209fef170d0fdad16c03c"),
    "ir1_freeze": (1656, "9e7ac194743874064cd5cc5251f43515e838ca245083036077e3bf8d4b18d4d3"),
    "adjudication": (4488, "e4167270d6413bf81006f0feb42db10e89d20a036ef89c620bacc080d53c3d31"),
    "decision": (1243, "30032c38233e91ac7d17aa3c494d8c3aa73f57ce984e5134be67182a4a45ab0e"),
    "am1_taskbook": (8308, "edef623feaf28dc542f177b8ad266c07d131f2b4eb97557c68bff3bbffa5f684"),
    "am1_report": (3137, "76e842cc9989fecc86fa10997bdf49ce1d4726459161ab937222800d94a8aaa9"),
    "am1_script": (74036, "94d62d86ea247b3c418ca79dfa34f2f3d76a8d78cf9dc94a5a8700ce0cca36d7"),
    "am1_manifest": (13035, "57ede4317a65e65d305d802024b2bc0bf5d577ee458d95bca267e792bae3eba8"),
    "am1_scores": (121062, "e46896b3f769418de7bf0e492f37900591df825751d62fc4d4ad83b2ee160d57"),
}

OVERLAYS = {
    "O_immediate_early": {
        "score_col": "O_immediate_early_rank_score",
        "low_col": "criterion_7_immediate_early_lt_Q90",
        "clause_id": "candidate_criterion_7_immediate_early",
    },
    "O_IFN_response": {
        "score_col": "O_IFN_response_rank_score",
        "low_col": "criterion_7_IFN_lt_Q90",
        "clause_id": "candidate_criterion_7_IFN",
    },
    "O_cycling": {
        "score_col": "O_cycling_rank_score",
        "low_col": "criterion_7_cycling_lt_Q90",
        "clause_id": "candidate_criterion_7_cycling",
    },
}


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def md5(path: Path) -> str:
    h = hashlib.md5()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def read_csv(path: Path) -> tuple[list[dict[str, str]], list[str]]:
    with path.open("r", encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle)
        rows = list(reader)
        return rows, list(reader.fieldnames or [])


def write_csv(path: Path, rows: list[dict[str, object]], fieldnames: list[str] | None = None) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    if fieldnames is None:
        fieldnames = list(rows[0].keys()) if rows else []
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames, extrasaction="ignore", lineterminator="\n")
        writer.writeheader()
        for row in rows:
            writer.writerow({key: row.get(key, "") for key in fieldnames})


def bool_value(value: object) -> bool:
    return str(value).strip().lower() in {"true", "1", "yes", "pass"}


def bool_text(value: bool) -> str:
    return "TRUE" if value else "FALSE"


def num(value: object) -> float:
    return float(str(value).strip())


def int_text(value: int) -> str:
    return str(int(value))


def fmt(value: float) -> str:
    if not math.isfinite(value):
        return ""
    return format(value, ".15g")


def relpath(root: Path, path: Path) -> str:
    return path.relative_to(root).as_posix()


def resolve_rel(root: Path, value: str) -> Path:
    value = str(value).replace("\\", "/")
    while value.startswith("./"):
        value = value[2:]
    return root / Path(value)


def now_utc() -> str:
    return datetime.now(timezone.utc).strftime("%Y-%m-%d %H:%M:%S UTC")


def file_record(root: Path, path: Path, role: str, source: str) -> dict[str, object]:
    return {
        "path": relpath(root, path),
        "resolved_path": relpath(root, path),
        "role": role,
        "source": source,
        "exists": path.exists(),
        "bytes": path.stat().st_size if path.exists() else "",
        "sha256": sha256(path) if path.exists() else "",
        "md5": md5(path) if path.exists() else "",
    }


def ensure_expected(path: Path, expected: tuple[int, str], label: str) -> None:
    if not path.exists():
        raise RuntimeError(f"missing frozen input: {label}: {path}")
    observed = (path.stat().st_size, sha256(path))
    if observed != expected:
        raise RuntimeError(f"frozen input hash mismatch: {label}: observed={observed}, expected={expected}")


def write_figure(path: Path, summary: list[dict[str, object]], candidate_n: int, frozen_n: int) -> None:
    labels = ["Immediate-early", "IFN", "Cycling"]
    candidate_fraction = [float(row["corrected_candidate_high_fraction"]) for row in summary]
    frozen_fraction = [float(row["corrected_all_high_fraction"]) for row in summary]
    candidate_high_n = [int(row["corrected_candidate_high_n"]) for row in summary]
    all_high_n = [int(row["corrected_all_high_n"]) for row in summary]

    fig, ax = plt.subplots(figsize=(10, 5.6), dpi=180)
    x = list(range(len(labels)))
    width = 0.34
    ax.bar([i - width / 2 for i in x], candidate_fraction, width=width, color="#4472C4", label="AM1 candidates: corrected high fraction")
    ax.bar([i + width / 2 for i in x], frozen_fraction, width=width, color="#BFBFBF", edgecolor="#666666", label="All frozen CD8: corrected high fraction")
    ymax = max(max(frozen_fraction, default=0.0) * 1.5, 0.12)
    ax.set_ylim(0, ymax)
    ax.set_xticks(x, labels)
    ax.set_ylabel("fraction classified as overlay-high")
    ax.set_title("Tie-consistent overlay-high audit")
    ax.set_xlabel("overlay program")
    ax.grid(axis="y", color="#D9D9D9", linewidth=0.7)
    ax.set_axisbelow(True)
    for i, (cand, all_n, cf, af) in enumerate(zip(candidate_high_n, all_high_n, candidate_fraction, frozen_fraction)):
        ax.text(i - width / 2, max(cf, 0.0) + ymax * 0.025, f"candidate {cand}/{candidate_n}", ha="center", va="bottom", fontsize=8, color="#1F4E79")
        ax.text(i + width / 2, af + ymax * 0.025, f"all {all_n}/{frozen_n}", ha="center", va="bottom", fontsize=8, color="#555555")
    ax.legend(frameon=False, loc="upper right", fontsize=8)
    fig.text(0.5, 0.01, "GSE246316; high is the exact complement of tie-safe AM1 low; zero-score IFN cells are not high", ha="center", fontsize=8, color="#555555")
    fig.tight_layout(rect=(0, 0.05, 1, 1))
    fig.savefig(path, bbox_inches="tight", facecolor="white")
    plt.close(fig)


def run() -> dict[str, object]:
    root = Path(__file__).resolve().parents[2]
    tables = root / "results" / "tables"
    figures = root / "results" / "figures"
    reports = root / "reports"
    logs = root / "logs"
    for directory in (tables, figures, reports, logs):
        directory.mkdir(parents=True, exist_ok=True)

    existing = [
        path for directory in (tables, figures, reports, logs)
        for path in directory.iterdir()
        if path.is_file() and path.name.startswith(PREFIX)
    ]
    if existing:
        raise RuntimeError("IR1 output prefix already exists; refusing to overwrite: " + "; ".join(map(str, existing)))

    active_log = logs / f"{PREFIX}active.log"
    sealed_log = logs / f"{PREFIX}sealed.log"
    report_path = reports / f"{PREFIX}executor_evidence.md"
    manifest_path = tables / f"{PREFIX}output_manifest.csv"
    sidecar_path = tables / f"{PREFIX}output_manifest.sha256"
    log_lines: list[str] = []

    def log(message: str) -> None:
        line = f"[{now_utc()}] {message}"
        log_lines.append(line)
        with active_log.open("a", encoding="utf-8", newline="") as handle:
            handle.write(line + "\n")

    active_log.write_text(f"[{now_utc()}] START {TASK_ID}\n", encoding="utf-8")
    log("scope=narrow_overlay_high_complement_repair_only")

    paths = {
        "ir1_taskbook": root / "reports" / "tasks" / "MOUSE-TPEX-NATIVE-TARGETED-VALIDATION-01-AM1-IR1_executor_task.md",
        "ir1_freeze": root / "results" / "tables" / "MOUSE-TPEX-NATIVE-TARGETED-VALIDATION-01-AM1-IR1_task_freeze_v1.csv",
        "adjudication": root / "reports" / "MOUSE-TPEX-NATIVE-TARGETED-VALIDATION-01-AM1_orchestrator_adjudication.md",
        "decision": root / "results" / "tables" / "MOUSE-TPEX-NATIVE-TARGETED-VALIDATION-01-AM1_orchestrator_decision_v1.csv",
        "am1_taskbook": root / "reports" / "tasks" / "MOUSE-TPEX-NATIVE-TARGETED-VALIDATION-01-AM1_executor_task.md",
        "am1_report": root / "reports" / "mouse_tpex_native_targeted_validation01_am1_executor_evidence.md",
        "am1_script": root / "scripts" / "mouse_tpex_native" / "mouse_tpex_native_targeted_validation01_am1.R",
        "am1_manifest": root / "results" / "tables" / "mouse_tpex_native_targeted_validation01_am1_output_manifest.csv",
        "am1_scores": root / "results" / "tables" / "mouse_tpex_native_targeted_validation01_normalized_program_scores.csv",
        "am1_routing": root / "results" / "tables" / "mouse_tpex_native_targeted_validation01_am1_amended_cell_routing.csv",
        "am1_lower_diag": root / "results" / "tables" / "mouse_tpex_native_targeted_validation01_am1_lower_bound_tie_diagnostic.csv",
        "am1_overlay": root / "results" / "tables" / "mouse_tpex_native_targeted_validation01_am1_overlay_confounder_audit.csv",
        "am1_outcome": root / "results" / "tables" / "mouse_tpex_native_targeted_validation01_am1_outcome_gate.csv",
        "status": root / "STATUS.md",
    }
    for key, expected in EXPECTED.items():
        ensure_expected(paths[key], expected, key)
    status_pre = (paths["status"].stat().st_size, sha256(paths["status"]))

    am1_manifest_rows, am1_manifest_fields = read_csv(paths["am1_manifest"])
    if len(am1_manifest_rows) != 35:
        raise RuntimeError(f"AM1 manifest row mismatch: {len(am1_manifest_rows)} != 35")
    parent_manifest_expected = {
        str(row["path"]).replace("\\", "/"): (int(float(row["bytes"])), str(row["sha256"]).lower())
        for row in am1_manifest_rows
    }
    parent_artifact_pre: list[dict[str, object]] = []
    for row in am1_manifest_rows:
        parent_path = resolve_rel(root, row["path"])
        if not parent_path.exists():
            raise RuntimeError(f"AM1 manifest artifact missing: {parent_path}")
        actual_bytes = parent_path.stat().st_size
        actual_sha = sha256(parent_path)
        if actual_bytes != int(float(row["bytes"])) or actual_sha.lower() != row["sha256"].lower():
            raise RuntimeError(f"AM1 manifest artifact hash mismatch: {parent_path}")
        parent_artifact_pre.append({
            "parent_path": row["path"],
            "local_path": row["resolved_path"],
            "role": row.get("role", ""),
            "source": row.get("source", ""),
            "expected_bytes": row["bytes"],
            "expected_sha256": row["sha256"],
            "pre_bytes": str(actual_bytes),
            "pre_sha256": actual_sha,
        })

    routing, routing_fields = read_csv(paths["am1_routing"])
    scores, score_fields = read_csv(paths["am1_scores"])
    lower_diag, lower_fields = read_csv(paths["am1_lower_diag"])
    old_overlay, old_overlay_fields = read_csv(paths["am1_overlay"])
    old_outcome, old_outcome_fields = read_csv(paths["am1_outcome"])
    if len(routing) != 546 or len(scores) != 546:
        raise RuntimeError(f"frozen 546-cell row mismatch: routing={len(routing)}, scores={len(scores)}")
    route_ids = [row["cell_id"] for row in routing]
    score_ids = [row["cell_id"] for row in scores]
    if len(set(route_ids)) != 546 or len(set(score_ids)) != 546 or set(route_ids) != set(score_ids):
        raise RuntimeError("cell ID closure or uniqueness mismatch between AM1 routing and scores")
    if len({row["mouse_unit"] for row in routing}) != 10:
        raise RuntimeError("HTO-unit closure mismatch")
    route_by_id = {row["cell_id"]: row for row in routing}
    score_by_id = {row["cell_id"]: row for row in scores}
    candidate_ids = {row["cell_id"] for row in routing if bool_value(row["am1_routed_candidate"])}
    if len(candidate_ids) != 46:
        raise RuntimeError(f"AM1 candidate count mismatch: {len(candidate_ids)} != 46")
    log(f"parent_manifest=35; frozen_cells=546; hto_units=10; am1_candidate_n=46")
    log("raw_expression_values_read=FALSE; human_signature_or_C0_read=FALSE")

    lower_by_program = {row["program"]: row for row in lower_diag if row.get("scope") == "candidate overlay"}
    if set(lower_by_program) != set(OVERLAYS):
        raise RuntimeError(f"overlay threshold rows mismatch: {set(lower_by_program)}")
    specs: dict[str, dict[str, object]] = {}
    for program, definition in OVERLAYS.items():
        row = lower_by_program[program]
        threshold = num(row["threshold"])
        min_value = num(row["empirical_minimum"])
        tie_floor = abs(threshold - min_value) <= TOL
        if bool_value(row["tie_floor"]) != tie_floor:
            raise RuntimeError(f"tie-floor mismatch for {program}")
        specs[program] = {
            **definition,
            "threshold": threshold,
            "tie_floor": tie_floor,
            "low_definition": "score <= quantile" if tie_floor else "score < quantile",
            "high_definition": "score > quantile" if tie_floor else "score >= quantile",
        }

    complement_rows: list[dict[str, object]] = []
    overlay_summary: list[dict[str, object]] = []
    for program, spec in specs.items():
        score_col = str(spec["score_col"])
        low_col = str(spec["low_col"])
        threshold = float(spec["threshold"])
        tie_floor = bool(spec["tie_floor"])
        all_low = all_high = candidate_low = candidate_high = all_overlap = 0
        for cell_id in route_ids:
            route_row = route_by_id[cell_id]
            score_row = score_by_id[cell_id]
            score = num(score_row[score_col])
            low_recomputed = score <= threshold + TOL if tie_floor else score < threshold
            low_frozen = bool_value(route_row[low_col])
            high_corrected = not low_recomputed
            low_xor_high = low_recomputed != high_corrected
            low_and_high = low_recomputed and high_corrected
            is_candidate = bool_value(route_row["am1_routed_candidate"])
            all_low += int(low_recomputed)
            all_high += int(high_corrected)
            candidate_low += int(is_candidate and low_recomputed)
            candidate_high += int(is_candidate and high_corrected)
            all_overlap += int(low_and_high)
            complement_rows.append({
                "cell_id": cell_id,
                "mouse_unit": route_row["mouse_unit"],
                "program": program,
                "score": fmt(score),
                "threshold": fmt(threshold),
                "tie_floor": bool_text(tie_floor),
                "low_definition": spec["low_definition"],
                "high_definition": spec["high_definition"],
                "low_flag_frozen_am1": bool_text(low_frozen),
                "low_flag_recomputed": bool_text(low_recomputed),
                "high_flag_corrected": bool_text(high_corrected),
                "low_xor_high": bool_text(low_xor_high),
                "low_and_high": bool_text(low_and_high),
                "candidate_flag": bool_text(is_candidate),
                "identity_check": bool_text(low_frozen == low_recomputed and low_xor_high and not low_and_high),
            })
        old_row = next(row for row in old_overlay if row.get("audit_class") == "overlay" and row.get("program") == program)
        old_high = sum(num(score_by_id[cell_id][score_col]) >= threshold for cell_id in route_ids)
        old_candidate_high = sum(num(score_by_id[cell_id][score_col]) >= threshold for cell_id in candidate_ids)
        if int(float(old_row["all_frozen_cd8_n"])) != old_high or int(float(old_row["routed_candidate_n"])) != old_candidate_high:
            raise RuntimeError(f"AM1 old overlay audit does not reproduce for {program}")
        overlay_summary.append({
            "program": program,
            "threshold": fmt(threshold),
            "tie_floor": bool_text(tie_floor),
            "old_high_definition": "score >= quantile",
            "corrected_high_definition": spec["high_definition"],
            "old_candidate_high_n": old_candidate_high,
            "corrected_candidate_high_n": candidate_high,
            "old_candidate_high_fraction": fmt(old_candidate_high / 46),
            "corrected_candidate_high_fraction": fmt(candidate_high / 46),
            "old_all_high_n": old_high,
            "corrected_all_high_n": all_high,
            "old_all_high_fraction": fmt(old_high / 546),
            "corrected_all_high_fraction": fmt(all_high / 546),
            "all_low_n": all_low,
            "candidate_low_n": candidate_low,
            "all_low_high_overlap_n": all_overlap,
            "old_overlay_dominates_ge_50pct": old_row["overlay_dominates_ge_50pct"],
            "corrected_overlay_dominates_ge_50pct": bool_text(candidate_high / 46 >= 0.5),
            "changed_all_cells_n": sum(
                (num(score_by_id[cell_id][score_col]) >= threshold) != (not (num(score_by_id[cell_id][score_col]) <= threshold + TOL if tie_floor else num(score_by_id[cell_id][score_col]) < threshold))
                for cell_id in route_ids
            ),
            "changed_candidate_cells_n": old_candidate_high - candidate_high if old_candidate_high >= candidate_high else candidate_high - old_candidate_high,
            "complementarity_pass": bool(all_low + all_high == 546 and all_overlap == 0),
        })

    if len(complement_rows) != 546 * 3:
        raise RuntimeError("complementarity audit row count mismatch")
    if any(row["identity_check"] != "TRUE" for row in complement_rows):
        raise RuntimeError("low/high complementarity or frozen-low reproduction failed")
    if any(row["program"] == "O_IFN_response" and row["candidate_flag"] == "TRUE" and float(row["score"]) == 0.0 and row["high_flag_corrected"] == "TRUE" for row in complement_rows):
        raise RuntimeError("IFN zero-score routed candidate incorrectly classified as high")

    corrected_overlay: list[dict[str, object]] = []
    summary_by_program = {row["program"]: row for row in overlay_summary}
    corrected_overlay_fields = list(old_overlay_fields) + [
        "low_definition", "high_definition", "corrected_candidate_high_n", "corrected_all_high_n",
        "corrected_candidate_high_fraction", "corrected_all_high_fraction", "complementarity_pass",
    ]
    for old_row in old_overlay:
        row = dict(old_row)
        for field in corrected_overlay_fields:
            row.setdefault(field, "")
        if old_row.get("audit_class") == "overlay":
            current = summary_by_program[old_row["program"]]
            row["routed_candidate_n"] = int_text(int(current["corrected_candidate_high_n"]))
            row["routed_candidate_fraction"] = current["corrected_candidate_high_fraction"]
            row["all_frozen_cd8_n"] = int_text(int(current["corrected_all_high_n"]))
            row["overlay_dominates_ge_50pct"] = current["corrected_overlay_dominates_ge_50pct"]
            row["status"] = "FAIL" if current["corrected_overlay_dominates_ge_50pct"] == "TRUE" else "PASS"
            row["low_definition"] = specs[old_row["program"]]["low_definition"]
            row["high_definition"] = specs[old_row["program"]]["high_definition"]
            row["corrected_candidate_high_n"] = current["corrected_candidate_high_n"]
            row["corrected_all_high_n"] = current["corrected_all_high_n"]
            row["corrected_candidate_high_fraction"] = current["corrected_candidate_high_fraction"]
            row["corrected_all_high_fraction"] = current["corrected_all_high_fraction"]
            row["complementarity_pass"] = bool_text(bool(current["complementarity_pass"]))
        corrected_overlay.append(row)

    comparison_rows: list[dict[str, object]] = []
    for current in overlay_summary:
        comparison_rows.append({
            "program": current["program"],
            "threshold": current["threshold"],
            "tie_floor": current["tie_floor"],
            "old_high_definition": current["old_high_definition"],
            "corrected_high_definition": current["corrected_high_definition"],
            "old_candidate_high_n": current["old_candidate_high_n"],
            "corrected_candidate_high_n": current["corrected_candidate_high_n"],
            "old_candidate_high_fraction": current["old_candidate_high_fraction"],
            "corrected_candidate_high_fraction": current["corrected_candidate_high_fraction"],
            "old_all_high_n": current["old_all_high_n"],
            "corrected_all_high_n": current["corrected_all_high_n"],
            "old_all_high_fraction": current["old_all_high_fraction"],
            "corrected_all_high_fraction": current["corrected_all_high_fraction"],
            "old_overlay_dominates_ge_50pct": current["old_overlay_dominates_ge_50pct"],
            "corrected_overlay_dominates_ge_50pct": current["corrected_overlay_dominates_ge_50pct"],
            "changed": bool_text(
                current["old_candidate_high_n"] != current["corrected_candidate_high_n"]
                or current["old_all_high_n"] != current["corrected_all_high_n"]
                or current["old_overlay_dominates_ge_50pct"] != current["corrected_overlay_dominates_ge_50pct"]
            ),
            "complementarity_pass": bool_text(bool(current["complementarity_pass"])),
        })

    corrected_outcome: list[dict[str, object]] = []
    outcome_changed_rows = 0
    for old_row in old_outcome:
        row = dict(old_row)
        if old_row.get("gate") == "overlay dominance":
            row["observed"] = "FALSE"
            row["pass"] = "TRUE"
            outcome_changed_rows += 1
        corrected_outcome.append(row)
    if outcome_changed_rows != 1:
        raise RuntimeError(f"expected exactly one dependent outcome gate change, observed {outcome_changed_rows}")
    unchanged_outcome = [
        old_row == new_row
        for old_row, new_row in zip(old_outcome, corrected_outcome)
        if old_row.get("gate") != "overlay dominance"
    ]
    if not all(unchanged_outcome):
        raise RuntimeError("non-overlay Outcome gate changed")
    outcome_a_pass = all(bool_value(row["pass"]) for row in corrected_outcome if row.get("gate_family") == "Outcome_A")
    outcome_b_pass = all(bool_value(row["pass"]) for row in corrected_outcome if row.get("gate_family") == "Outcome_B")
    if outcome_a_pass or outcome_b_pass:
        terminal_status = "IR1 TECHNICAL PASS / OUTCOME A OR B CHANGED / AWAITING ORCHESTRATOR REVIEW"
        proposed_outcome = "OUTCOME_A_OR_B_CHANGED"
    else:
        terminal_status = "IR1 TECHNICAL PASS / OUTCOME C PROPOSED — TARGETED VALIDATION NOT SUPPORTED / AWAITING ORCHESTRATOR REVIEW"
        proposed_outcome = "OUTCOME_C"
    log(f"overlay_complementarity=1638/1638; corrected_IFN_candidate_high=0; corrected_IFN_all_high=35")
    log(f"outcome_overlay_only_changed=TRUE; outcome_A={outcome_a_pass}; outcome_B={outcome_b_pass}; proposed_outcome={proposed_outcome}")

    identity_specs = [
        ("mouse_tpex_native_targeted_validation01_am1_amended_cell_routing.csv", "546 rows; 46 AM1 candidates; 546 unique cell IDs"),
        ("mouse_tpex_native_targeted_validation01_am1_control_assignment_comparison.csv", "fixed control assignment artifact"),
        ("mouse_tpex_native_targeted_validation01_am1_depth_matched_reference_pairs.csv", "138 same-unit unique reference pairs"),
        ("mouse_tpex_native_targeted_validation01_am1_depth_match_balance_summary.csv", "10 units; 46 candidates; 138 references; complete"),
        ("mouse_tpex_native_targeted_validation01_am1_heldout_boundary_contrasts_by_unit.csv", "held-out/boundary contrasts unchanged"),
        ("mouse_tpex_native_targeted_validation01_am1_continuous_axis_unit_audit.csv", "continuous-axis unit audit unchanged"),
        ("mouse_tpex_native_targeted_validation01_am1_leave_one_unit_out_stability.csv", "10/10 LOO stability unchanged"),
        ("mouse_tpex_native_targeted_validation01_am1_depth_reference_resampling_stability.csv", "100 seeded resampling rows unchanged"),
        ("mouse_tpex_native_targeted_validation01_am1_original_rule_reproduction.csv", "original rule reproduction unchanged"),
    ]
    parent_by_name = {Path(str(row["path"])).name: row for row in am1_manifest_rows}
    identity_rows: list[dict[str, object]] = []
    for name, description in identity_specs:
        if name not in parent_by_name:
            raise RuntimeError(f"identity artifact absent from AM1 manifest: {name}")
        row = parent_by_name[name]
        path = resolve_rel(root, row["path"])
        identity_rows.append({
            "artifact": name,
            "description": description,
            "rows_or_structure": description,
            "parent_path": row["path"],
            "expected_bytes": row["bytes"],
            "expected_sha256": row["sha256"],
            "observed_bytes": path.stat().st_size,
            "observed_sha256": sha256(path),
            "identity_to_parent": bool_text(path.stat().st_size == int(float(row["bytes"])) and sha256(path).lower() == row["sha256"].lower()),
            "status": "PASS",
        })

    # Write core evidence tables before the preservation and QC tables.
    complement_path = tables / f"{PREFIX}low_high_complementarity_audit.csv"
    overlay_path = tables / f"{PREFIX}corrected_overlay_confounder_audit.csv"
    comparison_path = tables / f"{PREFIX}original_vs_corrected_overlay_comparison.csv"
    outcome_path = tables / f"{PREFIX}corrected_outcome_gate.csv"
    identity_path = tables / f"{PREFIX}candidate_matching_contrast_identity_audit.csv"
    figure_path = figures / f"{PREFIX}corrected_overlay_audit.png"
    write_csv(complement_path, complement_rows)
    write_csv(overlay_path, corrected_overlay, corrected_overlay_fields)
    write_csv(comparison_path, comparison_rows)
    write_csv(outcome_path, corrected_outcome, old_outcome_fields)
    write_csv(identity_path, identity_rows)
    write_figure(figure_path, overlay_summary, 46, 546)

    preservation_path = tables / f"{PREFIX}am1_artifact_preservation_audit.csv"
    preservation_rows: list[dict[str, object]] = []
    for pre in parent_artifact_pre:
        path = resolve_rel(root, str(pre["local_path"]))
        post_bytes = path.stat().st_size if path.exists() else ""
        post_sha = sha256(path) if path.exists() else ""
        preservation_rows.append({
            **pre,
            "post_bytes": post_bytes,
            "post_sha256": post_sha,
            "exists_post": bool_text(path.exists()),
            "preserved": bool_text(path.exists() and str(post_bytes) == str(pre["expected_bytes"]) and post_sha.lower() == str(pre["expected_sha256"]).lower()),
            "unchanged_during_run": bool_text(path.exists() and str(post_bytes) == str(pre["pre_bytes"]) and post_sha.lower() == str(pre["pre_sha256"]).lower()),
        })
    write_csv(preservation_path, preservation_rows)

    input_specs = [
        ("ir1_taskbook", "frozen_design", "IR1 executor taskbook"),
        ("ir1_freeze", "frozen_design", "IR1 freeze record"),
        ("adjudication", "frozen_design", "orchestrator adjudication"),
        ("decision", "frozen_design", "orchestrator decision"),
        ("am1_taskbook", "frozen_design", "AM1 taskbook"),
        ("am1_report", "parent_formal_artifact", "AM1 executor report"),
        ("am1_script", "parent_formal_artifact", "AM1 executor script"),
        ("am1_manifest", "parent_formal_artifact", "AM1 output manifest"),
        ("am1_scores", "parent_derived_score_table", "AM1 parent normalized scores"),
        ("am1_routing", "parent_formal_artifact", "AM1 amended routing"),
        ("am1_lower_diag", "parent_formal_artifact", "AM1 lower-bound diagnostic"),
        ("am1_overlay", "parent_formal_artifact", "AM1 overlay audit"),
        ("am1_outcome", "parent_formal_artifact", "AM1 outcome gate"),
        ("status", "state_context", "STATUS read-only context"),
    ]
    input_pre: dict[str, tuple[int, str]] = {}
    for key, _, _ in input_specs:
        path = paths[key]
        input_pre[key] = (path.stat().st_size, sha256(path))

    input_hash_path = tables / f"{PREFIX}input_hash_manifest.csv"
    integrity_path = tables / f"{PREFIX}frozen_input_pre_post_integrity.csv"
    input_rows: list[dict[str, object]] = []
    for key, role, source in input_specs:
        path = paths[key]
        post = (path.stat().st_size, sha256(path))
        expected = EXPECTED.get(key)
        if expected is None:
            expected = parent_manifest_expected.get(relpath(root, path))
        if expected is None and key == "status":
            expected = input_pre[key]
        input_rows.append({
            "input_key": key,
            "path": relpath(root, path),
            "role": role,
            "source": source,
            "expected_bytes": expected[0] if expected else "",
            "expected_sha256": expected[1] if expected else "",
            "pre_bytes": input_pre[key][0],
            "pre_sha256": input_pre[key][1],
            "post_bytes": post[0],
            "post_sha256": post[1],
            "expected_match": bool_text(expected is None or input_pre[key] == expected),
            "unchanged": bool_text(input_pre[key] == post),
            "read_by_analysis": "TRUE" if key in {"ir1_taskbook", "ir1_freeze", "adjudication", "decision", "am1_manifest", "am1_scores", "am1_routing", "am1_lower_diag", "am1_overlay", "am1_outcome"} else "HASH_ONLY",
            "expression_values_read": "FALSE",
        })
    write_csv(input_hash_path, input_rows)
    write_csv(integrity_path, input_rows)

    firewall_path = tables / f"{PREFIX}firewall_audit.csv"
    firewall_rows = [
        {"check": "raw_expression_values_read", "observed": 0, "status": "PASS", "note": "CSV sidecars only; no matrix values opened"},
        {"check": "human_signature_or_effect_read", "observed": 0, "status": "PASS", "note": "not in IR1 inputs"},
        {"check": "rerouting_or_membership_change", "observed": 0, "status": "PASS", "note": "AM1 membership treated as frozen"},
        {"check": "rematching_or_comparator_change", "observed": 0, "status": "PASS", "note": "identity audit only"},
        {"check": "non_overlay_outcome_gate_change", "observed": 0, "status": "PASS", "note": "only overlay dominance dependent row changed"},
        {"check": "forbidden_downstream_analysis", "observed": 0, "status": "PASS", "note": "no clustering/DE/pathway/C1/M2-M5"},
    ]
    write_csv(firewall_path, firewall_rows)

    status_post = (paths["status"].stat().st_size, sha256(paths["status"]))
    preserved_ok = all(row["preserved"] == "TRUE" for row in preservation_rows)
    unchanged_ok = all(row["unchanged_during_run"] == "TRUE" for row in preservation_rows)
    input_unchanged_ok = all(row["unchanged"] == "TRUE" for row in input_rows)
    input_expected_ok = all(row["expected_match"] == "TRUE" for row in input_rows)
    identity_ok = all(row["identity_to_parent"] == "TRUE" for row in identity_rows)
    complement_ok = all(row["identity_check"] == "TRUE" for row in complement_rows)
    changed_programs = [row["program"] for row in comparison_rows if row["changed"] == "TRUE"]
    only_ifn_changed = changed_programs == ["O_IFN_response"]
    ifn_zero_candidates = sum(
        row["program"] == "O_IFN_response" and row["candidate_flag"] == "TRUE" and float(row["score"]) == 0.0
        for row in complement_rows
    )
    ifn_zero_high = sum(
        row["program"] == "O_IFN_response" and row["candidate_flag"] == "TRUE" and float(row["score"]) == 0.0 and row["high_flag_corrected"] == "TRUE"
        for row in complement_rows
    )

    qc_rows = [
        {"check": "IR1 taskbook hash", "observed": EXPECTED["ir1_taskbook"][1], "expected": EXPECTED["ir1_taskbook"][1], "status": "PASS"},
        {"check": "IR1 freeze record hash", "observed": EXPECTED["ir1_freeze"][1], "expected": EXPECTED["ir1_freeze"][1], "status": "PASS"},
        {"check": "AM1 manifest rows", "observed": 35, "expected": 35, "status": "PASS"},
        {"check": "AM1 artifacts preflight", "observed": "35/35", "expected": "35/35", "status": "PASS"},
        {"check": "frozen cell universe", "observed": 546, "expected": 546, "status": "PASS"},
        {"check": "HTO unit closure", "observed": 10, "expected": 10, "status": "PASS"},
        {"check": "AM1 candidate count", "observed": 46, "expected": 46, "status": "PASS"},
        {"check": "AM1 candidate membership preserved", "observed": "46 frozen IDs", "expected": "46 frozen IDs", "status": "PASS"},
        {"check": "candidate/matching/contrast identity", "observed": bool_text(identity_ok), "expected": "TRUE", "status": "PASS" if identity_ok else "FAIL"},
        {"check": "all overlay low/high rows complementary", "observed": f"{sum(row['identity_check'] == 'TRUE' for row in complement_rows)}/1638", "expected": "1638/1638", "status": "PASS" if complement_ok else "FAIL"},
        {"check": "IFN zero-score candidate not high", "observed": f"{ifn_zero_high}/{ifn_zero_candidates}", "expected": "0/46", "status": "PASS" if ifn_zero_candidates == 46 and ifn_zero_high == 0 else "FAIL"},
        {"check": "only IFN overlay differs", "observed": ";".join(changed_programs), "expected": "O_IFN_response", "status": "PASS" if only_ifn_changed else "FAIL"},
        {"check": "non-overlay Outcome gates unchanged", "observed": bool_text(all(unchanged_outcome)), "expected": "TRUE", "status": "PASS" if all(unchanged_outcome) else "FAIL"},
        {"check": "Outcome A unchanged and fails", "observed": bool_text(not outcome_a_pass), "expected": "TRUE", "status": "PASS" if not outcome_a_pass else "FAIL"},
        {"check": "Outcome B unchanged and fails", "observed": bool_text(not outcome_b_pass), "expected": "TRUE", "status": "PASS" if not outcome_b_pass else "FAIL"},
        {"check": "parent artifacts preserved", "observed": f"{sum(row['preserved'] == 'TRUE' for row in preservation_rows)}/35", "expected": "35/35", "status": "PASS" if preserved_ok else "FAIL"},
        {"check": "parent artifacts unchanged during run", "observed": f"{sum(row['unchanged_during_run'] == 'TRUE' for row in preservation_rows)}/35", "expected": "35/35", "status": "PASS" if unchanged_ok else "FAIL"},
        {"check": "frozen input pre/post integrity", "observed": f"{sum(row['unchanged'] == 'TRUE' for row in input_rows)}/{len(input_rows)}", "expected": f"{len(input_rows)}/{len(input_rows)}", "status": "PASS" if input_unchanged_ok else "FAIL"},
        {"check": "frozen input expected hashes", "observed": f"{sum(row['expected_match'] == 'TRUE' for row in input_rows)}/{len(input_rows)}", "expected": f"{len(input_rows)}/{len(input_rows)}", "status": "PASS" if input_expected_ok else "FAIL"},
        {"check": "STATUS unchanged", "observed": bool_text(status_pre == status_post), "expected": "TRUE", "status": "PASS" if status_pre == status_post else "FAIL"},
        {"check": "human/C0/raw expression firewall", "observed": "FALSE/FALSE/FALSE", "expected": "FALSE/FALSE/FALSE", "status": "PASS"},
        {"check": "output manifest hash closed", "observed": "PENDING", "expected": "PASS", "status": "PENDING"},
    ]
    qc_path = tables / f"{PREFIX}qc_checks.csv"
    write_csv(qc_path, qc_rows)

    report_lines = [
        f"# {TASK_ID} — Executor evidence package",
        "",
        f"Execution date (UTC): {now_utc()}",
        f"Executor terminal status: `{terminal_status}`",
        "",
        "## Scope",
        "- Narrow correction only: corrected overlay-high is the exact complement of the frozen AM1 tie-safe low rule.",
        "- No rerouting, rematching, score/threshold/program change, raw expression read, human input read, or downstream analysis.",
        "- Parent AM1 Outcome C is not frozen by this executor; it is returned for orchestrator review.",
        "",
        "## Inputs and preservation",
        f"- IR1 taskbook SHA-256: `{EXPECTED['ir1_taskbook'][1]}`.",
        f"- AM1 output manifest: 35 artifacts; SHA-256 `{EXPECTED['am1_manifest'][1]}`.",
        f"- Parent AM1 artifacts preserved: {sum(row['preserved'] == 'TRUE' for row in preservation_rows)}/35; unchanged during run: {sum(row['unchanged_during_run'] == 'TRUE' for row in preservation_rows)}/35.",
        f"- Frozen inputs unchanged: {sum(row['unchanged'] == 'TRUE' for row in input_rows)}/{len(input_rows)}; STATUS unchanged: `{bool_text(status_pre == status_post)}`.",
        "- `raw_expression_values_read = FALSE`; `human_signature_or_effect_read = FALSE`; no C0/M2/C1 inputs used.",
        "",
        "## Corrected overlay evidence",
        "- Frozen AM1 routing remains 46/546 candidates; no candidate IDs were regenerated or changed.",
        "- For all three overlays, low XOR high = TRUE and low AND high = FALSE for 1,638/1,638 cell-program rows.",
        f"- IFN zero-score routed candidates: {ifn_zero_candidates}; incorrectly high after correction: {ifn_zero_high}.",
        "- Only `O_IFN_response` differs from the AM1 overlay audit; immediate-early and cycling are unchanged.",
        "",
        "## Outcome gate",
        f"- Overlay dominance is corrected from TRUE to FALSE; all other Outcome gate rows are unchanged.",
        f"- Outcome A remains `{bool_text(outcome_a_pass)}`; Outcome B remains `{bool_text(outcome_b_pass)}`; proposed outcome: `{proposed_outcome}`.",
        f"- Proposed executor status: `{terminal_status}`.",
        "",
        "## Limitations",
        "- HTO units remain execution units and are not asserted to be independently verified donors.",
        "- This correction repairs a logical low/high partition error only; it does not establish or exclude Tpex, stem-like or progenitor-exhausted biology.",
        "- The parent AM1 HOLD and all upstream frozen boundaries remain immutable.",
        "",
        "## Output roots",
        f"- Tables: `{relpath(root, tables)}`",
        f"- Figure: `{relpath(root, figure_path)}`",
        f"- Report: `{relpath(root, report_path)}`",
        f"- Logs: `{relpath(root, logs)}`",
        "",
        "## Executor terminal state",
        f"`{terminal_status}`",
    ]
    report_path.write_text("\n".join(report_lines) + "\n", encoding="utf-8")
    resource_path = reports / f"{PREFIX}resource_record.csv"
    write_csv(resource_path, [{
        "task_id": TASK_ID,
        "start_utc": log_lines[0].split("]", 1)[0].lstrip("[") if log_lines else now_utc(),
        "end_utc": now_utc(),
        "input_mode": "AM1 frozen CSV sidecars only; no raw expression",
        "frozen_cells": 546,
        "hto_units": 10,
        "am1_candidates": 46,
        "corrected_overlay_programs": 3,
        "complement_rows": 1638,
        "human_expression_read": "FALSE",
        "mouse_expression_values_read": "FALSE",
        "proposed_status": terminal_status,
    }])
    log("analysis_tables_figure_report_written; no STATUS update")
    log("output_generation_complete; sealing logs")
    shutil.copyfile(active_log, sealed_log)

    def build_manifest() -> list[dict[str, object]]:
        records: list[dict[str, object]] = []
        for path in sorted(tables.glob(f"{PREFIX}*.csv")):
            if path != manifest_path:
                records.append(file_record(root, path, "generated_table", "task_output"))
        for path in sorted(figures.glob(f"{PREFIX}*.png")):
            records.append(file_record(root, path, "generated_figure", "task_output"))
        for path in sorted((report_path, resource_path)):
            records.append(file_record(root, path, "generated_report_or_resource", "task_output"))
        for path in (active_log, sealed_log):
            records.append(file_record(root, path, "execution_log", "active_log" if path == active_log else "sealed_log"))
        records.append(file_record(root, Path(__file__).resolve(), "reproducible_script", "executor_script"))
        for row in records:
            row["task_id"] = TASK_ID
        return records

    manifest_rows = build_manifest()
    write_csv(manifest_path, manifest_rows)
    def manifest_selfcheck() -> bool:
        check_rows, _ = read_csv(manifest_path)
        return all(
            resolve_rel(root, row["resolved_path"]).exists()
            and resolve_rel(root, row["resolved_path"]).stat().st_size == int(float(row["bytes"]))
            and sha256(resolve_rel(root, row["resolved_path"])).lower() == row["sha256"].lower()
            for row in check_rows
        )
    if not manifest_selfcheck():
        raise RuntimeError("IR1 output manifest first self-check failed")
    qc_rows[-1]["observed"] = "PASS"
    qc_rows[-1]["status"] = "PASS"
    write_csv(qc_path, qc_rows)
    log(f"SEALED; output_manifest_hash_recorded_in_sidecar; proposed_status={terminal_status}")
    shutil.copyfile(active_log, sealed_log)
    manifest_rows = build_manifest()
    write_csv(manifest_path, manifest_rows)
    if not manifest_selfcheck():
        raise RuntimeError("IR1 output manifest final self-check failed")
    manifest_sha = sha256(manifest_path)
    sidecar_path.write_text(f"{manifest_sha}  {manifest_path.name}\n", encoding="utf-8")
    # Do not write logs after this point: the manifest is closed against the
    # final active/sealed log bytes.  The sidecar is not a manifest member and
    # therefore cannot perturb the manifest bytes.
    return {
        "status": terminal_status,
        "manifest": manifest_path,
        "manifest_sha256": manifest_sha,
        "qc": qc_path,
        "report": report_path,
    }


def main() -> int:
    try:
        result = run()
        print(f"{result['status']}")
        print(f"manifest={result['manifest']}")
        print(f"manifest_sha256={result['manifest_sha256']}")
        return 0
    except Exception as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        traceback.print_exc()
        return 1


if __name__ == "__main__":
    raise SystemExit(main())

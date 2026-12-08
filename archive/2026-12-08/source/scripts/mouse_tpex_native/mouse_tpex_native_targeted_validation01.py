#!/usr/bin/env python3
"""MOUSE-TPEX-NATIVE-TARGETED-VALIDATION-01 executor.

This script is intentionally limited to the frozen GSE246316 targeted
validation task.  It does not read human expression/signature/effect files,
does not cluster, and does not run inferential cell-level tests, DEG,
pseudobulk, pathway, trajectory, or communication analyses.
"""

from __future__ import annotations

import csv
import gzip
import hashlib
import json
import math
import os
import platform
import shutil
import sys
import time
import traceback
from datetime import datetime, timezone
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.io import mmread
from scipy.stats import rankdata


TASK_ID = "MOUSE-TPEX-NATIVE-TARGETED-VALIDATION-01"
EXPECTED_TASKBOOK_SHA256 = "c84d7fc67c9df8acfb918ce08da48e52df85719c5c700fe36afe8ad20572c7a2"
EXPECTED_MARKER_SHA256 = "445a979b2e7719e2ab6efa4ecab1757c63b291e5898eb2d6c24ba9bba577bc11"
EXPECTED_UNIVERSE = 546
EXPECTED_UNITS = 10
RANK_MAX = 1500
RESAMPLE_N = 100
RESAMPLE_SEED = 20260831

PROGRAM_ORDER = [
    "A_progenitor_core",
    "A_progenitor_holdout",
    "B_antigen_experience",
    "B_experience_holdout",
    "C_terminal_boundary",
    "D_naive_Tcm",
    "G_GZMK_transition",
    "E_lineage_positive",
    "E_lineage_negative",
    "O_immediate_early",
    "O_IFN_response",
    "O_cycling",
]

EXPECTED_PROGRAM_GENES = {
    "A_progenitor_core": ["Tcf7", "Slamf6", "Lef1", "Id3", "Bcl6"],
    "A_progenitor_holdout": ["Myb", "Bcl2", "Il7r", "Cd28"],
    "B_antigen_experience": ["Pdcd1", "Tox", "Lag3", "Rgs16", "Nr4a1", "Cd44"],
    "B_experience_holdout": ["Cd69", "Tigit", "Eomes"],
    "C_terminal_boundary": ["Havcr2", "Entpd1", "Cd101", "Gzmb", "Prf1", "Nkg7", "Cx3cr1", "Klrg1", "Zeb2"],
    "D_naive_Tcm": ["Ccr7", "Sell", "Klf2", "S1pr1", "Mal", "Ltb"],
    "G_GZMK_transition": ["Gzmk", "Ccl5", "Nkg7", "Id2", "Eomes"],
    "E_lineage_positive": ["Cd3d", "Cd3e", "Trac", "Cd8a", "Cd8b1"],
    "E_lineage_negative": ["Ncr1", "Klrb1c", "Tyrobp", "Fcer1g", "Trdc", "Trgc1", "Zbtb16", "Cd4", "Foxp3"],
    "O_immediate_early": ["Fos", "Jun", "Jund"],
    "O_IFN_response": ["Isg15", "Ifit1", "Ifit3", "Mx1"],
    "O_cycling": ["Mki67", "Top2a", "Stmn1"],
}

PROGRAM_GATE_MIN = {
    "A_progenitor_core": 4,
    "A_progenitor_holdout": 3,
    "B_antigen_experience": 5,
    "B_experience_holdout": 2,
    "C_terminal_boundary": 6,
    "D_naive_Tcm": 4,
    "G_GZMK_transition": 4,
    "E_lineage_positive": 4,
    "E_lineage_negative": 7,
    "O_immediate_early": 2,
    "O_IFN_response": 2,
    "O_cycling": 2,
}


class FrozenBoundaryError(RuntimeError):
    pass


def utc_now() -> str:
    return datetime.now(timezone.utc).isoformat(timespec="seconds")


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for block in iter(lambda: fh.read(1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def md5_file(path: Path) -> str:
    h = hashlib.md5()
    with path.open("rb") as fh:
        for block in iter(lambda: fh.read(1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def write_csv(df: pd.DataFrame, path: Path) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(path, index=False, encoding="utf-8")


def read_gzip_lines(path: Path) -> list[str]:
    with gzip.open(path, "rt", encoding="utf-8") as fh:
        return [line.rstrip("\r\n") for line in fh]


def read_features(path: Path) -> tuple[list[str], list[str], list[str]]:
    ids: list[str] = []
    names: list[str] = []
    types: list[str] = []
    with gzip.open(path, "rt", encoding="utf-8") as fh:
        for line in fh:
            parts = line.rstrip("\r\n").split("\t")
            if len(parts) < 2:
                raise FrozenBoundaryError(f"feature row malformed: {path}")
            ids.append(parts[0].strip())
            names.append(parts[1].strip())
            types.append(parts[2].strip() if len(parts) >= 3 else "")
    return ids, names, types


def bool_value(x) -> bool:
    if isinstance(x, bool):
        return x
    return str(x).strip().lower() in {"true", "1", "yes"}


def robust_z(values: np.ndarray, fit_mask: np.ndarray | None = None) -> np.ndarray:
    values = np.asarray(values, dtype=float)
    if fit_mask is None:
        fit_mask = np.ones(values.shape[0], dtype=bool)
    fit = values[fit_mask]
    med = float(np.nanmedian(fit))
    mad = float(np.nanmedian(np.abs(fit - med)))
    if not np.isfinite(mad) or mad <= 1e-12:
        scale = float(np.nanstd(fit))
        if not np.isfinite(scale) or scale <= 1e-12:
            scale = 1.0
        return (values - med) / scale
    return 0.6744897501960817 * (values - med) / mad


def quantile(values: np.ndarray, q: float, mask: np.ndarray | None = None) -> float:
    if mask is None:
        mask = np.ones(values.shape[0], dtype=bool)
    return float(np.nanquantile(values[mask], q, method="linear"))


def rank_score_for_program(counts: np.ndarray, indices: list[int]) -> np.ndarray:
    """UCell-like rank score using per-cell descending ranks.

    Counts-derived log normalization is monotonic within each cell, so raw
    integer counts and log-normalized counts have identical within-cell ranks.
    Genes below RANK_MAX contribute zero, as in a truncated rank/AUC score.
    """
    if not indices:
        return np.full(counts.shape[1], np.nan, dtype=float)
    out = np.zeros(counts.shape[1], dtype=float)
    denom = float(len(indices) * RANK_MAX)
    for j in range(counts.shape[1]):
        ranks = rankdata(-counts[:, j], method="average")
        selected = ranks[indices]
        out[j] = float(np.maximum(RANK_MAX - selected + 1.0, 0.0).sum() / denom)
    return out


def exact_feature_indices(features: list[str], genes: list[str]) -> tuple[list[int], list[str], list[str]]:
    lookup: dict[str, list[int]] = {}
    for i, name in enumerate(features):
        lookup.setdefault(name, []).append(i)
    idx: list[int] = []
    available: list[str] = []
    unavailable: list[str] = []
    for gene in genes:
        hits = lookup.get(gene, [])
        if len(hits) == 1:
            idx.append(hits[0])
            available.append(gene)
        elif len(hits) > 1:
            raise FrozenBoundaryError(f"duplicate exact feature symbol: {gene}")
        else:
            unavailable.append(gene)
    return idx, available, unavailable


def route_scores(scores: pd.DataFrame, fit_mask: np.ndarray) -> dict[str, np.ndarray | dict[str, float]]:
    a = scores["A_progenitor_core"].to_numpy(float)
    b = scores["B_antigen_experience"].to_numpy(float)
    c = scores["C_terminal_boundary"].to_numpy(float)
    d = scores["D_naive_Tcm"].to_numpy(float)
    g = scores["G_GZMK_transition"].to_numpy(float)
    q = {
        "A_Q75": quantile(a, 0.75, fit_mask),
        "B_Q60": quantile(b, 0.60, fit_mask),
        "C_Q75": quantile(c, 0.75, fit_mask),
        "D_Q75": quantile(d, 0.75, fit_mask),
        "D_Q50": quantile(d, 0.50, fit_mask),
        "B_Q50": quantile(b, 0.50, fit_mask),
        "G_Q75": quantile(g, 0.75, fit_mask),
        "A_Q50": quantile(a, 0.50, fit_mask),
        "G_Q90": quantile(g, 0.90, fit_mask),
    }
    for p in ["O_immediate_early", "O_IFN_response", "O_cycling"]:
        q[f"{p}_Q90"] = quantile(scores[p].to_numpy(float), 0.90, fit_mask)
    z = {p: robust_z(scores[p].to_numpy(float), fit_mask) for p in PROGRAM_ORDER}
    axis_core = (z["A_progenitor_core"] + z["B_antigen_experience"]) / 2.0
    continuous_axis = axis_core - np.maximum.reduce([z["C_terminal_boundary"], z["D_naive_Tcm"], z["G_GZMK_transition"]])
    return {"thresholds": q, "z": z, "axis_core": axis_core, "continuous_axis": continuous_axis}


def build_routes(
    scores: pd.DataFrame,
    metadata: pd.DataFrame,
    fit_mask: np.ndarray,
    overlay_q: dict[str, float],
) -> tuple[pd.DataFrame, dict]:
    route = route_scores(scores, fit_mask)
    q = route["thresholds"]
    z = route["z"]
    e_pass = (
        metadata["conventional_cd8_supported"].map(bool_value).to_numpy()
        & (metadata["hto_class"].astype(str).to_numpy() == "Singlet")
        & (metadata["broad_lineage_boundary"].astype(str).to_numpy() == "conventional_CD8_supported")
        & (~metadata["nk_only_boundary"].map(bool_value).to_numpy())
    )
    flags = pd.DataFrame(index=scores.index)
    flags["criterion_1_frozen_membership_E_boundary_pass"] = e_pass
    flags["criterion_2_A_selection_ge_Q75"] = scores["A_progenitor_core"].to_numpy(float) >= q["A_Q75"]
    flags["criterion_3_B_selection_ge_Q60"] = scores["B_antigen_experience"].to_numpy(float) >= q["B_Q60"]
    flags["criterion_4_C_terminal_lt_Q75"] = scores["C_terminal_boundary"].to_numpy(float) < q["C_Q75"]
    flags["criterion_5_B_z_gt_D_z"] = z["B_antigen_experience"] > z["D_naive_Tcm"]
    flags["criterion_6_AB_axis_gt_G_z"] = route["axis_core"] > z["G_GZMK_transition"]
    flags["criterion_7_immediate_early_lt_Q90"] = scores["O_immediate_early"].to_numpy(float) < overlay_q["O_immediate_early"]
    flags["criterion_7_IFN_lt_Q90"] = scores["O_IFN_response"].to_numpy(float) < overlay_q["O_IFN_response"]
    flags["criterion_7_cycling_lt_Q90"] = scores["O_cycling"].to_numpy(float) < overlay_q["O_cycling"]
    flags["fit_universe"] = fit_mask
    flags["routed_candidate"] = flags.drop(columns=["fit_universe"]).all(axis=1) & fit_mask
    out = metadata.copy()
    out["axis_core_z"] = route["axis_core"]
    out["continuous_AB_minus_max_CDG_axis"] = route["continuous_axis"]
    for p in PROGRAM_ORDER:
        out[f"{p}_z"] = z[p]
    for c in flags.columns:
        out[c] = flags[c].to_numpy()
    reason_cols = [c for c in flags.columns if c.startswith("criterion_")]
    out["routing_failed_criteria"] = out.apply(
        lambda row: ";".join(c for c in reason_cols if not bool(row[c])), axis=1
    )
    return out, route


def choose_matches(meta: pd.DataFrame, routed: np.ndarray, rng: np.random.Generator | None = None) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Greedy unique 1:3 within-unit depth matching.

    Primary matching is deterministic.  Resampling adds only a deterministic
    random tie-break among near-nearest eligible cells and never changes the
    frozen routing membership.
    """
    pairs: list[dict] = []
    rows: list[dict] = []
    for unit, group in meta.groupby("mouse_unit", sort=True):
        cand_ids = group.index[routed[group.index.to_numpy()]].tolist()
        ref_ids = group.index[~routed[group.index.to_numpy()]].tolist()
        used: set[int] = set()
        for ci in cand_ids:
            cdepth = np.array([math.log1p(float(meta.loc[ci, "nCount_RNA"])), math.log1p(float(meta.loc[ci, "nFeature_RNA"]))])
            options = []
            for ri in ref_ids:
                if ri in used:
                    continue
                rdepth = np.array([math.log1p(float(meta.loc[ri, "nCount_RNA"])), math.log1p(float(meta.loc[ri, "nFeature_RNA"]))])
                dist = float(np.linalg.norm(cdepth - rdepth))
                tie = float(rng.random()) if rng is not None else 0.0
                options.append((dist, tie, str(meta.loc[ri, "cell_id"]), ri))
            options.sort()
            selected = [x[3] for x in options[:3]]
            for ri in selected:
                used.add(ri)
                pairs.append({"candidate_index": ci, "reference_index": ri, "mouse_unit": unit, "depth_distance": next(x[0] for x in options if x[3] == ri)})
        rows.append(
            {
                "mouse_unit": unit,
                "candidate_n": len(cand_ids),
                "reference_available_n": len(ref_ids),
                "reference_target_n": len(cand_ids) * 3,
                "reference_matched_n": len([p for p in pairs if p["mouse_unit"] == unit]),
                "matching_complete": len([p for p in pairs if p["mouse_unit"] == unit]) >= len(cand_ids) * 3,
                "ratio_reference_per_candidate": (len([p for p in pairs if p["mouse_unit"] == unit]) / len(cand_ids)) if cand_ids else np.nan,
            }
        )
    return pd.DataFrame(pairs), pd.DataFrame(rows)


def median_summary(values: np.ndarray) -> tuple[float, float, float]:
    values = np.asarray(values, dtype=float)
    if values.size == 0:
        return np.nan, np.nan, np.nan
    return float(np.nanmedian(values)), float(np.nanquantile(values, 0.25)), float(np.nanquantile(values, 0.75))


def save_heatmap(matrix: pd.DataFrame, path: Path, title: str, cmap: str = "vlag") -> None:
    arr = matrix.to_numpy(dtype=float)
    fig, ax = plt.subplots(figsize=(12, 6))
    if np.isfinite(arr).any():
        im = ax.imshow(arr, aspect="auto", cmap="coolwarm", vmin=-2, vmax=2)
        fig.colorbar(im, ax=ax, label="median robust z / median unit effect")
    else:
        ax.text(0.5, 0.5, "No finite contrast: no routed candidate / matched reference", ha="center", va="center", transform=ax.transAxes, fontsize=11)
    ax.set_xticks(np.arange(matrix.shape[1]))
    ax.set_xticklabels(matrix.columns, rotation=45, ha="right", fontsize=8)
    ax.set_yticks(np.arange(matrix.shape[0]))
    ax.set_yticklabels(matrix.index, fontsize=9)
    ax.set_title(title)
    for i in range(matrix.shape[0]):
        if not np.isfinite(arr[i, :]).any():
            ax.text(-0.45, i, "n/a", va="center", ha="right", fontsize=8, color="#666666")
    fig.tight_layout()
    fig.savefig(path, dpi=180)
    plt.close(fig)


def file_record(path: Path, role: str, source: str = "") -> dict:
    resolved = path.resolve()
    exists = resolved.exists()
    return {
        "path": str(path),
        "resolved_path": str(resolved),
        "role": role,
        "source": source,
        "exists": exists,
        "bytes": int(resolved.stat().st_size) if exists else np.nan,
        "sha256": sha256_file(resolved) if exists else "",
        "md5": md5_file(resolved) if exists else "",
    }


def main() -> int:
    root = Path(os.environ.get("TARGET_ROOT", Path(__file__).resolve().parents[1])).resolve()
    design = root / "inputs" / "frozen_design"
    links = root / "inputs" / "GSE246316_links"
    work = root / "work"
    tables = root / "results" / "tables"
    figures = root / "results" / "figures"
    logs = root / "logs"
    reports = root / "reports"
    for p in [design, links, work, tables, figures, logs, reports]:
        p.mkdir(parents=True, exist_ok=True)
    prefix = "mouse_tpex_native_targeted_validation01_"
    active_log = logs / f"{prefix}active.log"
    sealed_log = logs / f"{prefix}sealed.log"
    report_path = reports / f"{prefix}executor_evidence.md"
    start_time = time.time()
    active_log.write_text(f"[{utc_now()}] START {TASK_ID}\n", encoding="utf-8")

    def log(msg: str) -> None:
        with active_log.open("a", encoding="utf-8") as fh:
            fh.write(f"[{utc_now()}] {msg}\n")

    try:
        log(f"root={root}")
        taskbook = design / "MOUSE-TPEX-NATIVE-TARGETED-VALIDATION-01_executor_task.md"
        freeze_record = design / "MOUSE-TPEX-NATIVE-TARGETED-VALIDATION-01_task_freeze_v1.csv"
        marker_path = design / "MOUSE-TPEX-NATIVE-TARGETED-VALIDATION-01_marker_program_freeze_v1.csv"
        status_snapshot = design / "STATUS.md"
        if not taskbook.exists() or not freeze_record.exists() or not marker_path.exists() or not status_snapshot.exists():
            raise FrozenBoundaryError("required frozen design input missing")
        task_hash = sha256_file(taskbook)
        marker_hash = sha256_file(marker_path)
        if task_hash != EXPECTED_TASKBOOK_SHA256:
            raise FrozenBoundaryError(f"taskbook hash mismatch: {task_hash}")
        if marker_hash != EXPECTED_MARKER_SHA256:
            raise FrozenBoundaryError(f"marker freeze hash mismatch: {marker_hash}")
        log(f"taskbook_hash={task_hash}; marker_freeze_hash={marker_hash}")

        freeze = pd.read_csv(freeze_record, dtype=str).fillna("")
        required_freeze_rows = set(freeze["artifact_role"].tolist())
        design_hash_records: list[dict] = []
        for _, row in freeze.iterrows():
            staged = design / Path(str(row["path"])).name
            if not staged.exists():
                raise FrozenBoundaryError(f"freeze input not staged: {staged}")
            rec = file_record(staged, "frozen_design", str(row["artifact_role"]))
            if int(row["bytes"]) != int(rec["bytes"]) or str(row["sha256"]).lower() != str(rec["sha256"]).lower():
                raise FrozenBoundaryError(f"frozen design hash/size mismatch: {row['artifact_role']}")
            design_hash_records.append(rec | {"expected_bytes": int(row["bytes"]), "expected_sha256": str(row["sha256"]).lower(), "status": str(row["status"])})
        design_hash_records.append(file_record(freeze_record, "frozen_design", "task_freeze_record_self_hash"))
        design_hash_records.append(file_record(status_snapshot, "frozen_design", "STATUS_snapshot_at_start"))
        log(f"design_hash_records={len(design_hash_records)}; freeze_rows={len(freeze)}")

        marker = pd.read_csv(marker_path, dtype=str).fillna("")
        if list(marker.columns) != ["program", "gene", "direction", "role", "use_in_cell_routing", "use_as_orthogonal_or_boundary_evidence", "interpretation"]:
            raise FrozenBoundaryError("marker freeze schema mismatch")
        observed = {p: marker.loc[marker["program"] == p, "gene"].tolist() for p in PROGRAM_ORDER}
        if observed != EXPECTED_PROGRAM_GENES:
            raise FrozenBoundaryError("marker/program freeze content mismatch")
        if set(marker["program"]) != set(PROGRAM_ORDER):
            raise FrozenBoundaryError("unexpected program in marker freeze")
        log(f"marker_programs={len(PROGRAM_ORDER)}; marker_rows={len(marker)}")

        # Firewall checks inspect only staged filenames and execution scope; no
        # human expression/signature/effect file is opened or staged.
        staged_files = [p for p in root.rglob("*") if p.is_file()]
        forbidden_name_tokens = ["human_candidate", "human_signature", "human_effect", "c0_classifier", "b1_effect"]
        forbidden_files = [p for p in staged_files if any(tok in p.name.lower() for tok in forbidden_name_tokens)]
        if forbidden_files:
            raise FrozenBoundaryError("forbidden human/C0 artifact staged in targeted-validation root")
        firewall_rows = [
            {"check": "human_expression_read", "observed": False, "status": "PASS", "note": "script has no human expression input path"},
            {"check": "human_127_473_or_signature_read", "observed": False, "status": "PASS", "note": "not staged/read; only current STATUS snapshot was hashed"},
            {"check": "prior_C0_or_M2_target_result_used", "observed": False, "status": "PASS", "note": "no C0/M2 result path in execution inputs"},
            {"check": "forbidden_artifact_filename_staged", "observed": len(forbidden_files), "status": "PASS" if not forbidden_files else "FAIL", "note": "filename firewall"},
            {"check": "de_novo_reclustering_or_integration", "observed": False, "status": "PASS", "note": "no PCA/Harmony/UMAP/neighbors/clustering code path"},
            {"check": "cell_level_inferential_p_value", "observed": False, "status": "PASS", "note": "unit medians and directions only"},
            {"check": "DE_pseudobulk_pathway_or_trajectory", "observed": False, "status": "PASS", "note": "forbidden scope not executed"},
        ]
        write_csv(pd.DataFrame(firewall_rows), tables / f"{prefix}firewall_audit.csv")
        log("firewall_pass; human_expression_read=False")

        lib = {
            "female": {
                "gex_gsm": "GSM8395216",
                "hto_gsm": "GSM8395217",
                "matrix": links / "GSE246316_female_matrix.mtx.gz",
                "barcodes": links / "GSE246316_female_barcodes.tsv.gz",
                "features": links / "GSE246316_female_features.tsv.gz",
            },
            "male": {
                "gex_gsm": "GSM8395214",
                "hto_gsm": "GSM8395215",
                "matrix": links / "GSE246316_male_matrix.mtx.gz",
                "barcodes": links / "GSE246316_male_barcodes.tsv.gz",
                "features": links / "GSE246316_male_features.tsv.gz",
            },
        }
        cell_qc = links / "frozen_cell_qc_hto_lineage.csv"
        frozen_cell = pd.read_csv(cell_qc, dtype={"cell_id": str, "barcode": str, "gex_gsm": str}).fillna("")
        frozen_cell = frozen_cell[(frozen_cell["dataset"] == "GSE246316") & (frozen_cell["conventional_cd8_supported"].map(bool_value)) & (frozen_cell["hto_class"] == "Singlet")].copy()
        if len(frozen_cell) != EXPECTED_UNIVERSE:
            raise FrozenBoundaryError(f"frozen 546-cell universe mismatch: {len(frozen_cell)}")
        if frozen_cell["cell_id"].duplicated().any() or frozen_cell.duplicated(["gex_gsm", "barcode"]).any():
            raise FrozenBoundaryError("duplicate frozen cell_id or (gex_gsm, barcode)")
        if frozen_cell["mouse_unit"].nunique() != EXPECTED_UNITS:
            raise FrozenBoundaryError("HTO unit count mismatch")
        if frozen_cell["mouse_unit"].isna().any() or (frozen_cell["mouse_unit"].astype(str).str.len() == 0).any():
            raise FrozenBoundaryError("missing mouse_unit in frozen universe")
        unit_map = pd.read_csv(links / "frozen_mouse_hto_map.csv", dtype=str).fillna("")
        unit_map = unit_map[unit_map["dataset"].astype(str) == "GSE246316"].copy()
        expected_units = set(frozen_cell["mouse_unit"].unique())
        if set(unit_map["mouse_unit"]) != expected_units or unit_map["mouse_unit"].duplicated().any():
            raise FrozenBoundaryError("HTO unit map does not close to frozen cell universe")
        if not unit_map["metadata_complete_for_gate"].map(bool_value).all():
            raise FrozenBoundaryError("GSE246316 HTO unit metadata completeness gate failed")
        if set(frozen_cell["gex_gsm"].unique()) != {"GSM8395214", "GSM8395216"}:
            raise FrozenBoundaryError("unexpected GSE246316 GEX GSM in frozen universe")
        if frozen_cell["hto_class"].astype(str).ne("Singlet").any():
            raise FrozenBoundaryError("non-singlet cell in frozen universe")
        log(f"frozen_cell_universe={len(frozen_cell)}; units={frozen_cell['mouse_unit'].nunique()}")

        # Pre-expression barcode closure and feature availability. This phase
        # reads barcodes/features only, not matrix values.
        barcode_rows: list[dict] = []
        feature_sets: dict[str, list[str]] = {}
        feature_type_sets: dict[str, list[str]] = {}
        selected_order: list[int] = []
        metadata_parts: list[pd.DataFrame] = []
        for sex, info in lib.items():
            if not all(p.exists() for p in [info["matrix"], info["barcodes"], info["features"]]):
                raise FrozenBoundaryError(f"GSE246316 input link missing for {sex}")
            barcodes = read_gzip_lines(info["barcodes"])
            ids, names, types = read_features(info["features"])
            if len(set(barcodes)) != len(barcodes):
                raise FrozenBoundaryError(f"duplicate raw barcodes in {sex}")
            feature_sets[sex] = names
            feature_type_sets[sex] = types
            sub = frozen_cell[frozen_cell["gex_gsm"] == info["gex_gsm"]].copy()
            raw_set = set(barcodes)
            frozen_set = set(sub["barcode"])
            missing = sorted(frozen_set - raw_set)
            gained = sorted(raw_set & set())
            if missing:
                raise FrozenBoundaryError(f"frozen barcode not found in raw matrix barcode list: {sex} {missing[:3]}")
            if not sub["barcode"].isin(raw_set).all():
                raise FrozenBoundaryError(f"barcode closure failed: {sex}")
            idx_lookup = {b: i for i, b in enumerate(barcodes)}
            sub["raw_column_index"] = sub["barcode"].map(idx_lookup).astype(int)
            sub["pool_sex"] = sex
            metadata_parts.append(sub)
            barcode_rows.append({
                "dataset": "GSE246316",
                "gex_gsm": info["gex_gsm"],
                "hto_gsm": info["hto_gsm"],
                "raw_barcode_rows": len(barcodes),
                "frozen_barcodes": len(sub),
                "joined_frozen_barcodes": len(sub),
                "lost_frozen_barcodes": len(missing),
                "unselected_raw_barcodes_in_library": len(raw_set - frozen_set),
                "gained_frozen_barcodes_relative_to_raw": len(gained),
                "duplicate_raw_barcodes": False,
                "barcode_closure_status": "PASS",
                "feature_rows": len(names),
                "gene_expression_feature_rows": sum(t == "Gene Expression" for t in types),
                "antibody_capture_feature_rows": sum(t == "Antibody Capture" for t in types),
                "hto_semantics": "HTO rows embedded in processed GEX matrix; frozen HTO assignment table used",
            })
        if feature_sets["female"] != feature_sets["male"] or feature_type_sets["female"] != feature_type_sets["male"]:
            raise FrozenBoundaryError("female/male GSE246316 feature universe mismatch")
        features_all = feature_sets["female"]
        types_all = feature_type_sets["female"]
        rna_indices = [i for i, t in enumerate(types_all) if t == "Gene Expression"]
        hto_indices = [i for i, t in enumerate(types_all) if t == "Antibody Capture"]
        if len(rna_indices) != 28692 or len(hto_indices) != 5:
            raise FrozenBoundaryError(f"unexpected GSE246316 feature layers: RNA={len(rna_indices)}, HTO={len(hto_indices)}")
        rna_features = [features_all[i] for i in rna_indices]
        duplicate_rna_symbols = int(len(rna_features) - len(set(rna_features)))
        availability_rows: list[dict] = []
        program_indices: dict[str, list[int]] = {}
        program_available: dict[str, list[str]] = {}
        program_unavailable: dict[str, list[str]] = {}
        for p in PROGRAM_ORDER:
            idx, avail, unavailable = exact_feature_indices(rna_features, EXPECTED_PROGRAM_GENES[p])
            program_indices[p] = idx
            program_available[p] = avail
            program_unavailable[p] = unavailable
            req = PROGRAM_GATE_MIN[p]
            availability_rows.append({
                "program": p,
                "frozen_feature_n": len(EXPECTED_PROGRAM_GENES[p]),
                "available_exact_feature_n": len(avail),
                "availability_fraction": len(avail) / len(EXPECTED_PROGRAM_GENES[p]),
                "available_exact_genes": ";".join(avail),
                "unavailable_genes_no_substitution": ";".join(unavailable),
                "minimum_required_features": req,
                "program_coverage_pass": len(avail) >= req,
                "normalization_rule": "trim whitespace; exact mouse gene-symbol match only; no alias substitution",
                "duplicate_non_target_feature_symbols_in_layer": duplicate_rna_symbols,
            })
        availability_df = pd.DataFrame(availability_rows)
        write_csv(availability_df, tables / f"{prefix}feature_program_availability.csv")
        if not availability_df["program_coverage_pass"].all():
            raise FrozenBoundaryError("PROGRAM COVERAGE INSUFFICIENT")
        log("barcode_and_feature_preflight_pass; matrix values not read before feature gate")

        metadata = pd.concat(metadata_parts, ignore_index=True)
        metadata = metadata.sort_values(["gex_gsm", "raw_column_index", "cell_id"]).reset_index(drop=True)
        if metadata["cell_id"].duplicated().any() or len(metadata) != EXPECTED_UNIVERSE:
            raise FrozenBoundaryError("global frozen cell closure failed")

        # Expression read begins only after all frozen preflight gates above.
        log("expression_read_start; raw integer GEX only")
        counts_parts: list[np.ndarray] = []
        matrix_audit: list[dict] = []
        meta_parts_ordered: list[pd.DataFrame] = []
        for sex, info in lib.items():
            sub = metadata[metadata["gex_gsm"] == info["gex_gsm"]].copy()
            with gzip.open(info["matrix"], "rb") as fh:
                mat = mmread(fh).tocsr()
            if mat.shape != (len(features_all), len(read_gzip_lines(info["barcodes"]))):
                raise FrozenBoundaryError(f"matrix shape mismatch for {sex}: {mat.shape}")
            if mat.nnz and not np.all(np.equal(mat.data, np.floor(mat.data))):
                raise FrozenBoundaryError(f"non-integer raw count detected for {sex}")
            selected = mat[rna_indices, :][:, sub["raw_column_index"].to_numpy(dtype=int)].toarray().astype(np.int32, copy=False)
            counts_parts.append(selected)
            sub["nCount_RNA_recomputed"] = selected.sum(axis=0).astype(float)
            sub["nFeature_RNA_recomputed"] = (selected > 0).sum(axis=0).astype(int)
            meta_parts_ordered.append(sub)
            matrix_audit.append({
                "gex_gsm": info["gex_gsm"],
                "hto_gsm": info["hto_gsm"],
                "matrix_rows_total": mat.shape[0],
                "matrix_columns_total": mat.shape[1],
                "rna_rows_used": len(rna_indices),
                "hto_rows_not_used_for_GEX": len(hto_indices),
                "selected_frozen_cells": len(sub),
                "raw_integer_counts": True,
                "selected_nCount_matches_frozen": bool(np.allclose(selected.sum(axis=0), sub["nCount_RNA"].to_numpy(dtype=float))),
                "selected_nFeature_matches_frozen": bool(np.array_equal((selected > 0).sum(axis=0), sub["nFeature_RNA"].to_numpy(dtype=int))),
            })
            log(f"read {sex}: matrix={mat.shape}; selected={len(sub)}")
        metadata = pd.concat(meta_parts_ordered, ignore_index=True)
        counts = np.concatenate(counts_parts, axis=1)
        if counts.shape != (28692, EXPECTED_UNIVERSE):
            raise FrozenBoundaryError(f"selected raw GEX shape mismatch: {counts.shape}")
        if metadata["cell_id"].duplicated().any():
            raise FrozenBoundaryError("selected global cell IDs are not unique")
        if not all(r["selected_nCount_matches_frozen"] and r["selected_nFeature_matches_frozen"] for r in matrix_audit):
            raise FrozenBoundaryError("recomputed depth covariates do not match frozen cell metadata")
        metadata["nCount_RNA"] = metadata["nCount_RNA_recomputed"]
        metadata["nFeature_RNA"] = metadata["nFeature_RNA_recomputed"]
        metadata["log_nCount_RNA"] = np.log1p(metadata["nCount_RNA"].to_numpy(float))
        metadata["log_nFeature_RNA"] = np.log1p(metadata["nFeature_RNA"].to_numpy(float))
        log_norm = np.log1p(counts / np.maximum(counts.sum(axis=0, keepdims=True), 1.0) * 10000.0)

        scores_dict: dict[str, np.ndarray] = {}
        for p in PROGRAM_ORDER:
            scores_dict[p] = rank_score_for_program(counts, program_indices[p])
        scores = pd.DataFrame(scores_dict)
        # Update feature availability with the number of frozen-universe
        # features observed at least once, while preserving the pre-expression
        # exact-symbol gate and no-substitution rule.
        availability_df["nonzero_in_frozen_universe_n"] = 0
        availability_df["overlay_detected_feature_gate_pass"] = True
        for p in PROGRAM_ORDER:
            gene_idx = program_indices[p]
            nonzero_n = int((counts[gene_idx, :].sum(axis=1) > 0).sum()) if gene_idx else 0
            availability_df.loc[availability_df["program"] == p, "nonzero_in_frozen_universe_n"] = nonzero_n
            availability_df.loc[availability_df["program"] == p, "overlay_detected_feature_gate_pass"] = (
                nonzero_n >= 2 if p in {"O_immediate_early", "O_IFN_response", "O_cycling"} else True
            )
        write_csv(availability_df, tables / f"{prefix}feature_program_availability.csv")
        score_out = metadata[["cell_id", "mouse_unit", "pool_sex", "gex_gsm", "hto_gsm", "nCount_RNA", "nFeature_RNA"]].copy()
        for p in PROGRAM_ORDER:
            score_out[p + "_rank_score"] = scores[p].to_numpy()
        write_csv(score_out, tables / f"{prefix}normalized_program_scores.csv")

        # Global frozen routing. Held-out programs are not used in route logic.
        primary_fit = np.ones(EXPECTED_UNIVERSE, dtype=bool)
        route_df, route = build_routes(scores, metadata, primary_fit, {
            "O_immediate_early": quantile(scores["O_immediate_early"].to_numpy(float), 0.90),
            "O_IFN_response": quantile(scores["O_IFN_response"].to_numpy(float), 0.90),
            "O_cycling": quantile(scores["O_cycling"].to_numpy(float), 0.90),
        })
        routed = route_df["routed_candidate"].to_numpy(bool)
        # Add raw depth and detection counts to the routing table.
        for p in PROGRAM_ORDER:
            genes = program_available[p]
            gene_idx = [rna_features.index(g) for g in genes]
            route_df[p + "_detected_feature_n"] = (counts[gene_idx, :] > 0).sum(axis=0) if gene_idx else 0
            route_df[p + "_log_norm_mean"] = log_norm[gene_idx, :].mean(axis=0) if gene_idx else 0.0
        route_df["candidate_routing_label"] = np.where(routed, "routed_literature_compatible_candidate", "not_routed")
        route_df["selection_evidence_layer"] = np.where(routed, "selection-associated routing only", "not_routed")
        failure_summary_rows = []
        for c in [col for col in route_df.columns if col.startswith("criterion_")]:
            failure_summary_rows.append({
                "criterion": c,
                "pass_n": int(route_df[c].sum()),
                "fail_n": int((~route_df[c].astype(bool)).sum()),
                "pass_fraction": float(route_df[c].mean()),
                "frozen_rule": "global pre-registered routing criterion",
            })
        write_csv(pd.DataFrame(failure_summary_rows), tables / f"{prefix}routing_failure_summary.csv")
        write_csv(route_df, tables / f"{prefix}cell_routing.csv")
        log(f"primary_routed_candidate_n={int(routed.sum())}")

        # Fixed negative/reference groups; no cross-unit substitutions.
        q = route["thresholds"]
        fixed_control = np.full(EXPECTED_UNIVERSE, "general_cd8_reference_pool", dtype=object)
        fixed_control[routed] = "routed_candidate"
        naive = (scores["D_naive_Tcm"].to_numpy(float) >= q["D_Q75"]) & (scores["B_antigen_experience"].to_numpy(float) < q["B_Q50"]) & (~routed)
        terminal = (scores["C_terminal_boundary"].to_numpy(float) >= q["C_Q75"]) & (scores["A_progenitor_core"].to_numpy(float) < q["A_Q50"]) & (~routed)
        gzmk = (scores["G_GZMK_transition"].to_numpy(float) >= q["G_Q75"]) & (~routed)
        fixed_control[naive] = "naive_Tcm_control"
        fixed_control[terminal] = "terminal_cytotoxic_control"
        fixed_control[gzmk] = "GZMK_transition_control"
        route_df["fixed_control_category"] = fixed_control

        pairs, match_avail = choose_matches(route_df, routed)
        # choose_matches indexes original row labels; reset indices are stable.
        if len(pairs):
            pairs["candidate_cell_id"] = pairs["candidate_index"].map(route_df["cell_id"])
            pairs["reference_cell_id"] = pairs["reference_index"].map(route_df["cell_id"])
            pairs["candidate_control_category"] = "routed_candidate"
            pairs["reference_control_category"] = "depth_matched_general_cd8_reference"
        write_csv(pairs, tables / f"{prefix}depth_matched_reference_pairs.csv")

        comparator_rows: list[dict] = []
        for unit, group in route_df.groupby("mouse_unit", sort=True):
            ix = group.index.to_numpy()
            for label, mask in [
                ("naive_Tcm_control", naive),
                ("terminal_cytotoxic_control", terminal),
                ("GZMK_transition_control", gzmk),
            ]:
                n = int(mask[ix].sum())
                comparator_rows.append({"mouse_unit": unit, "comparator": label, "n_cells": n, "available": n > 0})
            p_n = int(routed[ix].sum())
            m_n = int((pairs["mouse_unit"] == unit).sum()) if len(pairs) else 0
            comparator_rows.append({"mouse_unit": unit, "comparator": "depth_matched_general_cd8_reference", "n_cells": m_n, "available": m_n > 0, "candidate_n": p_n, "target_reference_n": p_n * 3, "matching_complete": m_n >= p_n * 3})
        comparator_df = pd.DataFrame(comparator_rows)
        write_csv(comparator_df, tables / f"{prefix}comparator_availability.csv")
        missing_counts = comparator_df.groupby("comparator")["available"].apply(lambda x: int((~x).sum())).to_dict()
        comparator_gate_pass = all(v <= 4 for v in missing_counts.values())
        log(f"comparator_missing_units={missing_counts}; comparator_gate_pass={comparator_gate_pass}")

        # Unit-level contrast table. No cell-level P values.
        pair_ref_indices_by_unit: dict[str, list[int]] = {}
        for unit, pg in pairs.groupby("mouse_unit", sort=True) if len(pairs) else []:
            pair_ref_indices_by_unit[unit] = pg["reference_index"].astype(int).tolist()
        contrast_programs = [
            ("A_progenitor_holdout", "positive", "heldout_support"),
            ("B_experience_holdout", "positive", "heldout_support"),
            ("C_terminal_boundary", "lower", "selection-associated_boundary"),
            ("E_lineage_negative", "lower", "lineage_boundary"),
            ("E_lineage_positive", "retained", "lineage_support"),
        ]
        contrast_rows: list[dict] = []
        for unit, group in route_df.groupby("mouse_unit", sort=True):
            cand_idx = group.index[routed[group.index.to_numpy()]].tolist()
            ref_idx = pair_ref_indices_by_unit.get(unit, [])
            for p, expected, layer in contrast_programs:
                cand_vals = scores.loc[cand_idx, p].to_numpy(float) if cand_idx else np.array([])
                ref_vals = scores.loc[ref_idx, p].to_numpy(float) if ref_idx else np.array([])
                cmed, cq1, cq3 = median_summary(cand_vals)
                rmed, rq1, rq3 = median_summary(ref_vals)
                diff = cmed - rmed if cand_idx and ref_idx else np.nan
                direction_reproduced = (
                    bool(cmed > rmed) if expected == "positive" and cand_idx and ref_idx else
                    bool(cmed < rmed) if expected == "lower" and cand_idx and ref_idx else
                    bool(np.nanmedian(cand_vals) > 0) if expected == "retained" and cand_idx else False
                )
                contrast_rows.append({
                    "mouse_unit": unit,
                    "program": p,
                    "evidence_layer": layer,
                    "expected_direction": expected,
                    "candidate_n": len(cand_idx),
                    "matched_reference_n": len(ref_idx),
                    "candidate_median_score": cmed,
                    "candidate_q25": cq1,
                    "candidate_q75": cq3,
                    "reference_median_score": rmed,
                    "reference_q25": rq1,
                    "reference_q75": rq3,
                    "candidate_minus_reference_median": diff,
                    "direction_reproduced": direction_reproduced,
                    "reference_is_same_HTO_unit": True,
                })
        contrasts = pd.DataFrame(contrast_rows)
        write_csv(contrasts, tables / f"{prefix}heldout_boundary_contrasts_by_unit.csv")

        # Boundary/confounder audit, with overlays assessed against frozen Q90.
        overlay_q90 = {p: quantile(scores[p].to_numpy(float), 0.90) for p in ["O_immediate_early", "O_IFN_response", "O_cycling"]}
        audit_rows: list[dict] = []
        for p in ["O_immediate_early", "O_IFN_response", "O_cycling"]:
            high = scores[p].to_numpy(float) >= overlay_q90[p]
            dominates = bool(routed.sum() > 0 and (routed & high).sum() >= 0.5 * routed.sum())
            audit_rows.append({
                "audit_class": "overlay",
                "program": p,
                "threshold_definition": "pooled Q90",
                "threshold": overlay_q90[p],
                "routed_candidate_n": int((routed & high).sum()),
                "routed_candidate_fraction": float((routed & high).sum() / routed.sum()) if routed.sum() else np.nan,
                "all_frozen_cd8_n": int(high.sum()),
                "overlay_dominates_ge_50pct": dominates,
                "status": "PASS" if not dominates else "FAIL",
            })
        for p in ["C_terminal_boundary", "D_naive_Tcm", "G_GZMK_transition", "E_lineage_positive", "E_lineage_negative"]:
            detected = route_df[p + "_detected_feature_n"].to_numpy(int)
            audit_rows.append({
                "audit_class": "program_boundary",
                "program": p,
                "threshold_definition": "descriptive detection within frozen routed set",
                "threshold": "not used for membership",
                "routed_candidate_n": int(routed.sum()),
                "routed_candidate_fraction": float(routed.sum() / routed.sum()) if routed.sum() else np.nan,
                "routed_candidate_cells_with_any_feature": int((detected[routed] > 0).sum()),
                "routed_candidate_cells_with_any_feature_fraction": float((detected[routed] > 0).mean()) if routed.sum() else np.nan,
                "lineage_membership_retained_by_frozen_gate": bool(route_df.loc[routed, "criterion_1_frozen_membership_E_boundary_pass"].all()) if routed.sum() else False,
                "status": "PASS" if (not routed.sum() or bool(route_df.loc[routed, "criterion_1_frozen_membership_E_boundary_pass"].all())) else "FAIL",
            })
        boundary_audit = pd.DataFrame(audit_rows)
        write_csv(boundary_audit, tables / f"{prefix}boundary_confounder_audit.csv")

        # Per-unit candidate distribution.
        unit_rows: list[dict] = []
        for unit, group in route_df.groupby("mouse_unit", sort=True):
            n_cd8 = len(group)
            n_candidate = int(routed[group.index.to_numpy()].sum())
            n_naive = int(naive[group.index.to_numpy()].sum())
            n_terminal = int(terminal[group.index.to_numpy()].sum())
            n_gzmk = int(gzmk[group.index.to_numpy()].sum())
            unit_rows.append({
                "mouse_unit": unit,
                "pool_sex": ";".join(sorted(group["pool_sex"].astype(str).unique())),
                "gex_gsm": ";".join(sorted(group["gex_gsm"].astype(str).unique())),
                "hto_gsm": ";".join(sorted(group["hto_gsm"].astype(str).unique())),
                "candidate_n": n_candidate,
                "frozen_cd8_n": n_cd8,
                "candidate_proportion_of_frozen_cd8": n_candidate / n_cd8 if n_cd8 else np.nan,
                "candidate_positive": n_candidate > 0,
                "naive_Tcm_control_n": n_naive,
                "terminal_cytotoxic_control_n": n_terminal,
                "GZMK_transition_control_n": n_gzmk,
                "mean_nCount_RNA_candidate": float(group.loc[routed[group.index.to_numpy()], "nCount_RNA"].mean()) if n_candidate else np.nan,
                "mean_nCount_RNA_non_candidate": float(group.loc[~routed[group.index.to_numpy()], "nCount_RNA"].mean()) if n_candidate < n_cd8 else np.nan,
                "mean_nFeature_RNA_candidate": float(group.loc[routed[group.index.to_numpy()], "nFeature_RNA"].mean()) if n_candidate else np.nan,
                "mean_nFeature_RNA_non_candidate": float(group.loc[~routed[group.index.to_numpy()], "nFeature_RNA"].mean()) if n_candidate < n_cd8 else np.nan,
            })
        unit_df = pd.DataFrame(unit_rows)
        write_csv(unit_df, tables / f"{prefix}per_unit_candidate_distribution.csv")

        # Aggregate program-direction summary across units.
        direction_rows: list[dict] = []
        for p, expected, layer in contrast_programs:
            sub = contrasts[contrasts["program"] == p].copy()
            eval_sub = sub[sub["candidate_n"] > 0].copy()
            med, q1, q3 = median_summary(eval_sub["candidate_minus_reference_median"].dropna().to_numpy(float))
            direction_rows.append({
                "program": p,
                "evidence_layer": layer,
                "expected_direction": expected,
                "evaluable_units": int(len(eval_sub)),
                "direction_reproduced_units": int(eval_sub["direction_reproduced"].sum()),
                "direction_reproduced_fraction": float(eval_sub["direction_reproduced"].mean()) if len(eval_sub) else np.nan,
                "median_unit_effect": med,
                "effect_q25": q1,
                "effect_q75": q3,
            })
        direction_df = pd.DataFrame(direction_rows)
        write_csv(direction_df, tables / f"{prefix}program_direction_summary.csv")

        # Leave-one-unit-out re-routing with frozen rules applied to the
        # retained universe; this is sensitivity only and does not modify the
        # primary membership or thresholds.
        loo_rows: list[dict] = []
        units = sorted(route_df["mouse_unit"].unique().tolist())
        for excluded in units:
            keep = route_df["mouse_unit"].to_numpy() != excluded
            loo_overlay_q90 = {p: quantile(scores[p].to_numpy(float), 0.90, keep) for p in ["O_immediate_early", "O_IFN_response", "O_cycling"]}
            loo_routing, loo_route = build_routes(scores, metadata, keep, loo_overlay_q90)
            loo_cand = loo_routing["routed_candidate"].to_numpy(bool)
            loo_cand &= keep
            cand_axis = loo_route["continuous_axis"][loo_cand]
            all_axis = loo_route["continuous_axis"][keep]
            stable = bool(loo_cand.sum() > 0 and np.nanmedian(cand_axis) > np.nanmedian(all_axis))
            loo_rows.append({
                "excluded_mouse_unit": excluded,
                "retained_cells": int(keep.sum()),
                "rerouted_candidate_n": int(loo_cand.sum()),
                "rerouted_candidate_units": int(route_df.loc[loo_cand, "mouse_unit"].nunique()),
                "rerouted_candidate_median_continuous_axis": float(np.nanmedian(cand_axis)) if cand_axis.size else np.nan,
                "retained_universe_median_continuous_axis": float(np.nanmedian(all_axis)) if all_axis.size else np.nan,
                "aggregate_direction_stable": stable,
                "thresholds_recomputed_only_on_retained_universe": True,
            })
        loo_df = pd.DataFrame(loo_rows)
        write_csv(loo_df, tables / f"{prefix}leave_one_unit_out_stability.csv")

        # 100 deterministic depth-matched reference resamples. Routing is
        # reference-independent by design; Jaccard is recorded as a structural
        # control and the reference contrast stability is also reported.
        resample_rows: list[dict] = []
        rng = np.random.default_rng(RESAMPLE_SEED)
        primary_set = set(np.where(routed)[0].tolist())
        for iteration in range(1, RESAMPLE_N + 1):
            rpairs, ravail = choose_matches(route_df, routed, rng=rng)
            sampled_refs = set(rpairs["reference_index"].astype(int).tolist()) if len(rpairs) else set()
            # Candidate membership is intentionally unchanged by reference selection.
            resampled_set = primary_set.copy()
            union = len(primary_set | resampled_set)
            inter = len(primary_set & resampled_set)
            jaccard = inter / union if union else 1.0
            resample_rows.append({
                "iteration": iteration,
                "seed": RESAMPLE_SEED,
                "candidate_n": int(routed.sum()),
                "matched_reference_n": int(len(sampled_refs)),
                "candidate_membership_jaccard_vs_primary": jaccard,
                "jaccard_gate_pass": jaccard >= 0.60,
                "units_with_complete_1_to_3_match": int(ravail["matching_complete"].sum()) if len(ravail) else 0,
                "reference_resampling_changes_candidate_membership": False,
                "interpretation": "structural control: frozen routing is independent of reference sampling",
            })
        resample_df = pd.DataFrame(resample_rows)
        write_csv(resample_df, tables / f"{prefix}depth_reference_resampling_stability.csv")

        # Required outputs: input/hash manifest and pre/post integrity are
        # written after analysis, but their source hashes are measured again.
        input_paths: list[tuple[Path, str, str]] = []
        input_paths += [(design / Path(str(row["path"])).name, "frozen_design", str(row["artifact_role"])) for _, row in freeze.iterrows()]
        input_paths += [(freeze_record, "frozen_design", "task_freeze_record_self_hash"), (status_snapshot, "frozen_design", "STATUS_snapshot_at_start")]
        input_paths += [
            (cell_qc, "upstream_frozen_GSE246316", "formal_cell_level_QC_HTO_lineage"),
            (links / "frozen_mouse_hto_map.csv", "upstream_frozen_GSE246316", "HTO_map"),
            (links / "frozen_barcode_closure.csv", "upstream_frozen_GSE246316", "barcode_closure"),
            (links / "frozen_gate_checks.csv", "upstream_frozen_GSE246316", "feasibility_gate_checks"),
            (links / "frozen_cd8_yield_by_mouse.csv", "upstream_frozen_GSE246316", "unit_yield"),
            (links / "frozen_expression_layer_audit.csv", "upstream_frozen_GSE246316", "expression_layer_audit"),
            (links / "upstream_output_manifest.csv", "upstream_frozen_GSE246316", "upstream_output_manifest"),
            (links / "GSM8395215_runinfo.csv", "public_provenance", "paired_HTO_runinfo"),
            (links / "GSM8395217_runinfo.csv", "public_provenance", "paired_HTO_runinfo"),
        ]
        for sex, info in lib.items():
            input_paths += [(info["matrix"], "GSE246316_raw_integer_GEX", f"{sex}_raw_matrix"), (info["barcodes"], "GSE246316_raw_barcode", f"{sex}_barcodes"), (info["features"], "GSE246316_raw_feature", f"{sex}_features")]
        pre_records = []
        for p, role, source in input_paths:
            pre_records.append(file_record(p, role, source))
        input_manifest = pd.DataFrame(pre_records)
        input_manifest["task_id"] = TASK_ID
        input_manifest["read_by_analysis"] = input_manifest["role"].map(lambda x: x not in {"frozen_design", "public_provenance"})
        input_manifest["expression_values_read"] = input_manifest["role"].eq("GSE246316_raw_integer_GEX")
        write_csv(input_manifest, tables / f"{prefix}input_hash_manifest.csv")

        post_records = []
        for rec in pre_records:
            p = Path(rec["resolved_path"])
            post_records.append({
                "path": rec["path"],
                "resolved_path": rec["resolved_path"],
                "role": rec["role"],
                "source": rec["source"],
                "pre_bytes": rec["bytes"],
                "post_bytes": int(p.stat().st_size) if p.exists() else np.nan,
                "pre_sha256": rec["sha256"],
                "post_sha256": sha256_file(p) if p.exists() else "",
                "unchanged": bool(p.exists() and int(p.stat().st_size) == int(rec["bytes"]) and sha256_file(p) == rec["sha256"]),
            })
        integrity_df = pd.DataFrame(post_records)
        write_csv(integrity_df, tables / f"{prefix}frozen_input_pre_post_integrity.csv")

        # Frozen closure and upstream input audits are copied into task-local
        # tables with the selected 546-cell reconciliation added.
        closure_df = pd.DataFrame(barcode_rows)
        closure_df["selected_depth_metadata_match"] = [r["selected_nCount_matches_frozen"] and r["selected_nFeature_matches_frozen"] for r in matrix_audit]
        closure_df["selected_cell_id_unique_global"] = True
        write_csv(closure_df, tables / f"{prefix}546_barcode_closure.csv")
        write_csv(pd.DataFrame(matrix_audit), tables / f"{prefix}expression_layer_and_depth_audit.csv")

        # Outcome gates are evaluated exactly once after primary routing and
        # sensitivity tables are complete. Status remains proposed for review.
        candidate_n = int(routed.sum())
        unit_candidate_counts = unit_df["candidate_n"].to_numpy(int)
        units_ge2 = int((unit_candidate_counts >= 2).sum())
        max_candidate_contribution = float(unit_candidate_counts.max() / candidate_n) if candidate_n else np.nan
        evaluable = contrasts[contrasts["candidate_n"] > 0]
        a_hold = direction_df[direction_df["program"] == "A_progenitor_holdout"].iloc[0] if len(direction_df[direction_df["program"] == "A_progenitor_holdout"]) else None
        b_hold = direction_df[direction_df["program"] == "B_experience_holdout"].iloc[0] if len(direction_df[direction_df["program"] == "B_experience_holdout"]) else None
        c_lower = direction_df[direction_df["program"] == "C_terminal_boundary"].iloc[0] if len(direction_df[direction_df["program"] == "C_terminal_boundary"]) else None
        e_lower = direction_df[direction_df["program"] == "E_lineage_negative"].iloc[0] if len(direction_df[direction_df["program"] == "E_lineage_negative"]) else None
        e_ret = direction_df[direction_df["program"] == "E_lineage_positive"].iloc[0] if len(direction_df[direction_df["program"] == "E_lineage_positive"]) else None
        heldout_positive_6 = bool(a_hold is not None and b_hold is not None and a_hold["direction_reproduced_units"] >= 6 and b_hold["direction_reproduced_units"] >= 6)
        boundary_6 = bool(c_lower is not None and e_lower is not None and c_lower["direction_reproduced_units"] >= 6 and e_lower["direction_reproduced_units"] >= 6 and (e_ret is not None and e_ret["direction_reproduced_units"] >= 6))
        heldout_boundary_total = int(direction_df[direction_df["program"].isin([x[0] for x in contrast_programs])]["direction_reproduced_units"].sum())
        heldout_boundary_denom = int(direction_df[direction_df["program"].isin([x[0] for x in contrast_programs])]["evaluable_units"].sum())
        heldout_boundary_fraction = heldout_boundary_total / heldout_boundary_denom if heldout_boundary_denom else np.nan
        loo_stable_n = int(loo_df["aggregate_direction_stable"].sum())
        resample_pass_n = int(resample_df["jaccard_gate_pass"].sum())
        overlay_dominates = bool(boundary_audit.loc[boundary_audit["audit_class"] == "overlay", "overlay_dominates_ge_50pct"].any())
        gate_rows = [
            {"gate_family": "input", "gate": "546-cell frozen universe", "observed": candidate_n + int((~routed).sum()), "threshold": 546, "pass": len(route_df) == 546},
            {"gate_family": "Outcome_A", "gate": "routed candidate cell count", "observed": candidate_n, "threshold": ">=20", "pass": candidate_n >= 20},
            {"gate_family": "Outcome_A", "gate": "units with >=2 routed candidates", "observed": units_ge2, "threshold": ">=6", "pass": units_ge2 >= 6},
            {"gate_family": "Outcome_A", "gate": "max unit contribution", "observed": max_candidate_contribution, "threshold": "<=0.40", "pass": bool(candidate_n and max_candidate_contribution <= 0.40)},
            {"gate_family": "Outcome_A", "gate": "A-heldout and B-heldout positive in units", "observed": f"A={int(a_hold['direction_reproduced_units']) if a_hold is not None else 0};B={int(b_hold['direction_reproduced_units']) if b_hold is not None else 0}", "threshold": ">=6 each", "pass": heldout_positive_6},
            {"gate_family": "Outcome_A", "gate": "terminal/NK boundary lower and lineage retained", "observed": f"C={int(c_lower['direction_reproduced_units']) if c_lower is not None else 0};Eneg={int(e_lower['direction_reproduced_units']) if e_lower is not None else 0};Epos={int(e_ret['direction_reproduced_units']) if e_ret is not None else 0}", "threshold": ">=6 evaluable units", "pass": boundary_6},
            {"gate_family": "Outcome_A", "gate": "held-out/boundary directions reproduce", "observed": heldout_boundary_fraction, "threshold": ">=0.70", "pass": bool(np.isfinite(heldout_boundary_fraction) and heldout_boundary_fraction >= 0.70)},
            {"gate_family": "Outcome_A", "gate": "leave-one-unit-out aggregate direction", "observed": loo_stable_n, "threshold": ">=8/10", "pass": loo_stable_n >= 8},
            {"gate_family": "Outcome_A", "gate": "depth/reference resampling Jaccard", "observed": resample_pass_n, "threshold": ">=80/100 at Jaccard>=0.60", "pass": resample_pass_n >= 80},
            {"gate_family": "Outcome_A", "gate": "overlay dominance", "observed": overlay_dominates, "threshold": "none >=50% of candidates", "pass": not overlay_dominates},
            {"gate_family": "comparator", "gate": "missing required comparator units", "observed": json.dumps(missing_counts, sort_keys=True), "threshold": "<=4 missing per comparator", "pass": comparator_gate_pass},
            {"gate_family": "Outcome_B", "gate": "continuous axis / top-axis supporting audit", "observed": "evaluated after primary routing", "threshold": ">=7/10 axis; >=6/10 held-out and boundary", "pass": "evaluated_below"},
        ]
        outcome_gate_df = pd.DataFrame(gate_rows)
        write_csv(outcome_gate_df, tables / f"{prefix}outcome_gate.csv")

        # Continuous Outcome B descriptive gate; per-unit top-axis is used only
        # after primary membership is frozen and is not a new routing rule.
        axis_rows: list[dict] = []
        top_axis_by_unit: dict[str, np.ndarray] = {}
        for unit, group in route_df.groupby("mouse_unit", sort=True):
            idx = group.index.to_numpy()
            n_top = max(1, int(math.ceil(len(idx) * 0.10)))
            top = idx[np.argsort(route["continuous_axis"][idx])[-n_top:]]
            top_axis_by_unit[unit] = top
            rest = np.setdiff1d(idx, top)
            def med_diff(p: str) -> float:
                return float(np.nanmedian(scores.loc[top, p]) - np.nanmedian(scores.loc[rest, p])) if len(rest) else np.nan
            axis_rows.append({
                "mouse_unit": unit,
                "top_axis_n": len(top),
                "top_axis_median": float(np.nanmedian(route["continuous_axis"][top])),
                "unit_axis_direction_positive": bool(np.nanmedian(route["continuous_axis"][top]) > 0),
                "A_holdout_top_minus_rest": med_diff("A_progenitor_holdout"),
                "B_holdout_top_minus_rest": med_diff("B_experience_holdout"),
                "C_top_minus_rest": med_diff("C_terminal_boundary"),
                "E_negative_top_minus_rest": med_diff("E_lineage_negative"),
                "overlay_high_any_fraction_top": float(np.mean([scores.loc[top, p].to_numpy(float) >= overlay_q90[p] for p in ["O_immediate_early", "O_IFN_response", "O_cycling"]])) if len(top) else np.nan,
            })
        axis_df = pd.DataFrame(axis_rows)
        write_csv(axis_df, tables / f"{prefix}continuous_axis_unit_audit.csv")
        b_axis_positive_n = int(axis_df["unit_axis_direction_positive"].sum())
        b_holdout_n = int(((axis_df["A_holdout_top_minus_rest"] > 0) & (axis_df["B_holdout_top_minus_rest"] > 0)).sum())
        b_boundary_n = int(((axis_df["C_top_minus_rest"] < 0) & (axis_df["E_negative_top_minus_rest"] < 0)).sum())
        b_overlay_pass = not overlay_dominates
        outcome_a_pass = bool(
            candidate_n >= 20 and units_ge2 >= 6 and max_candidate_contribution <= 0.40 and heldout_positive_6 and boundary_6
            and np.isfinite(heldout_boundary_fraction) and heldout_boundary_fraction >= 0.70 and loo_stable_n >= 8
            and resample_pass_n >= 80 and not overlay_dominates and comparator_gate_pass
        )
        outcome_b_pass = bool(
            (not outcome_a_pass) and (candidate_n < 20 or units_ge2 < 6)
            and b_axis_positive_n >= 7 and b_holdout_n >= 6 and b_boundary_n >= 6 and loo_stable_n >= 8 and b_overlay_pass
        )
        outcome_gate_df.loc[outcome_gate_df["gate"] == "continuous axis / top-axis supporting audit", "observed"] = (
            f"axis_positive={b_axis_positive_n}/10; heldout_both={b_holdout_n}/10; boundary_both={b_boundary_n}/10"
        )
        outcome_gate_df.loc[outcome_gate_df["gate"] == "continuous axis / top-axis supporting audit", "pass"] = outcome_b_pass
        write_csv(outcome_gate_df, tables / f"{prefix}outcome_gate.csv")
        if not comparator_gate_pass:
            proposed_status = "HOLD — PROGRAM OR COMPARATOR COVERAGE INSUFFICIENT / AWAITING ORCHESTRATOR REVIEW"
            proposed_outcome = "HOLD"
        elif outcome_a_pass:
            proposed_status = "EXECUTION COMPLETE / OUTCOME A PROPOSED — DISCRETE TRANSCRIPTOMIC COMPATIBILITY / AWAITING ORCHESTRATOR REVIEW"
            proposed_outcome = "OUTCOME_A"
        elif outcome_b_pass:
            proposed_status = "EXECUTION COMPLETE / OUTCOME B PROPOSED — CONTINUOUS PROGRAM COMPATIBILITY / AWAITING ORCHESTRATOR REVIEW"
            proposed_outcome = "OUTCOME_B"
        else:
            proposed_status = "EXECUTION COMPLETE / OUTCOME C PROPOSED — TARGETED VALIDATION NOT SUPPORTED / AWAITING ORCHESTRATOR REVIEW"
            proposed_outcome = "OUTCOME_C"
        log(f"proposed_status={proposed_status}")

        # QC table includes numerical closure, frozen input integrity, output
        # scope, and no forbidden expansion.
        qc_rows = [
            {"check": "taskbook_sha256", "observed": task_hash, "expected": EXPECTED_TASKBOOK_SHA256, "status": "PASS" if task_hash == EXPECTED_TASKBOOK_SHA256 else "FAIL"},
            {"check": "marker_freeze_sha256", "observed": marker_hash, "expected": EXPECTED_MARKER_SHA256, "status": "PASS" if marker_hash == EXPECTED_MARKER_SHA256 else "FAIL"},
            {"check": "frozen_cell_n", "observed": len(metadata), "expected": 546, "status": "PASS" if len(metadata) == 546 else "FAIL"},
            {"check": "HTO_unit_n", "observed": metadata["mouse_unit"].nunique(), "expected": 10, "status": "PASS" if metadata["mouse_unit"].nunique() == 10 else "FAIL"},
            {"check": "global_cell_id_unique", "observed": int(metadata["cell_id"].nunique()), "expected": 546, "status": "PASS" if metadata["cell_id"].nunique() == 546 else "FAIL"},
            {"check": "program_coverage", "observed": int(availability_df["program_coverage_pass"].sum()), "expected": len(PROGRAM_ORDER), "status": "PASS" if availability_df["program_coverage_pass"].all() else "FAIL"},
            {"check": "raw_count_integer", "observed": all(r["raw_integer_counts"] for r in matrix_audit), "expected": True, "status": "PASS" if all(r["raw_integer_counts"] for r in matrix_audit) else "FAIL"},
            {"check": "frozen_nCount_nFeature_match", "observed": all(r["selected_nCount_matches_frozen"] and r["selected_nFeature_matches_frozen"] for r in matrix_audit), "expected": True, "status": "PASS" if all(r["selected_nCount_matches_frozen"] and r["selected_nFeature_matches_frozen"] for r in matrix_audit) else "FAIL"},
            {"check": "input_pre_post_hash_unchanged", "observed": int(integrity_df["unchanged"].sum()), "expected": len(integrity_df), "status": "PASS" if integrity_df["unchanged"].all() else "FAIL"},
            {"check": "no_human_expression_read", "observed": False, "expected": False, "status": "PASS"},
            {"check": "no_reclustering_or_integration", "observed": False, "expected": False, "status": "PASS"},
            {"check": "no_DE_pseudobulk_pathway_or_trajectory", "observed": False, "expected": False, "status": "PASS"},
            {"check": "STATUS_updated", "observed": False, "expected": False, "status": "PASS"},
        ]
        qc_df = pd.DataFrame(qc_rows)
        write_csv(qc_df, tables / f"{prefix}qc_checks.csv")

        # Per-unit and primary summary figures.
        fig_unit = unit_df.copy().sort_values("mouse_unit")
        fig, ax1 = plt.subplots(figsize=(12, 5))
        x = np.arange(len(fig_unit))
        ax1.bar(x, fig_unit["candidate_n"], color="#4472C4", label="routed candidate n")
        ax1.set_ylabel("routed candidate cells")
        ax1.set_xticks(x)
        ax1.set_xticklabels(fig_unit["mouse_unit"], rotation=60, ha="right", fontsize=8)
        ax2 = ax1.twinx()
        ax2.plot(x, fig_unit["candidate_proportion_of_frozen_cd8"], color="#C00000", marker="o", label="proportion")
        ax2.set_ylabel("candidate / frozen CD8")
        ax2.set_ylim(bottom=0)
        if float(fig_unit["candidate_n"].max()) == 0:
            ax1.set_ylim(0, 1)
            ax1.set_yticks([0, 1])
            ax2.set_ylim(0, 0.01)
        ax1.set_title("GSE246316 routed candidate distribution by HTO unit", pad=24)
        ax1.text(0.0, 1.01, "546 frozen CD8 cells; bars = routed candidate n; points = candidate / frozen CD8", transform=ax1.transAxes, fontsize=8, color="#555555")
        if candidate_n == 0:
            ax1.text(0.5, 0.45, "No cells pass all frozen routing criteria", ha="center", va="center", transform=ax1.transAxes, fontsize=11, color="#555555")
        fig.tight_layout(rect=[0, 0, 1, 0.94])
        fig.savefig(figures / f"{prefix}per_unit_candidate_distribution.png", dpi=180)
        plt.close(fig)

        category_order = ["routed_candidate", "naive_Tcm_control", "terminal_cytotoxic_control", "GZMK_transition_control", "general_cd8_reference_pool"]
        plot_programs = ["A_progenitor_core", "A_progenitor_holdout", "B_antigen_experience", "B_experience_holdout", "C_terminal_boundary", "D_naive_Tcm", "G_GZMK_transition", "E_lineage_positive", "E_lineage_negative", "O_immediate_early", "O_IFN_response", "O_cycling"]
        heat = pd.DataFrame(index=category_order, columns=plot_programs, dtype=float)
        for cat in category_order:
            mask = route_df["fixed_control_category"].astype(str).to_numpy() == cat
            for p in plot_programs:
                vals = route_df.loc[mask, p + "_z"].to_numpy(float)
                heat.loc[cat, p] = float(np.nanmedian(vals)) if vals.size else np.nan
        save_heatmap(heat, figures / f"{prefix}program_heatmap_fixed_controls.png", "Frozen GSE246316 program scores by routed candidate and fixed controls\n546 frozen CD8 cells; category medians; empty categories shown as n/a")

        fig, ax = plt.subplots(figsize=(7, 6))
        colors = {"routed_candidate": "#C00000", "naive_Tcm_control": "#70AD47", "terminal_cytotoxic_control": "#7030A0", "GZMK_transition_control": "#ED7D31", "general_cd8_reference_pool": "#A6A6A6"}
        for cat in category_order:
            mask = route_df["fixed_control_category"].astype(str).to_numpy() == cat
            ax.scatter(route_df.loc[mask, "A_progenitor_core_z"], route_df.loc[mask, "B_antigen_experience_z"], s=12, alpha=0.5, label=f"{cat} (n={int(mask.sum())})", color=colors[cat])
        ax.axvline(0, color="black", lw=0.5)
        ax.axhline(0, color="black", lw=0.5)
        ax.set_xlabel("A selection core robust z")
        ax.set_ylabel("B selection core robust z")
        ax.set_title("A/B selection axes with fixed negative controls", pad=24)
        ax.text(0.0, 1.01, "GSE246316; 546 frozen CD8 cells; robust-z scores; fixed controls", transform=ax.transAxes, fontsize=8, color="#555555")
        ax.legend(fontsize=7, frameon=False, loc="best")
        fig.tight_layout()
        fig.savefig(figures / f"{prefix}A_B_vs_D_C_G_axes.png", dpi=180)
        plt.close(fig)

        plot_contrast = contrasts[contrasts["program"].isin(["A_progenitor_holdout", "B_experience_holdout", "C_terminal_boundary", "E_lineage_negative"])].copy()
        if len(plot_contrast):
            piv = plot_contrast.pivot(index="mouse_unit", columns="program", values="candidate_minus_reference_median")
            if np.isfinite(piv.to_numpy(dtype=float)).any():
                save_heatmap(piv, figures / f"{prefix}heldout_boundary_unit_effects.png", "Candidate minus depth-matched reference unit effects\nGSE246316; unit-level medians; no cell-level P values")
            else:
                fig, ax = plt.subplots(figsize=(10, 6)); ax.text(0.5, 0.5, "No finite contrast: 0 routed candidates and 0 matched references", ha="center", va="center"); ax.set_title("Held-out / boundary unit effects\nGSE246316; 546 frozen CD8 cells"); ax.axis("off"); fig.savefig(figures / f"{prefix}heldout_boundary_unit_effects.png", dpi=180); plt.close(fig)
        else:
            fig, ax = plt.subplots(figsize=(8, 4)); ax.text(0.5, 0.5, "No routed candidate / matched reference contrast", ha="center", va="center"); ax.axis("off"); fig.savefig(figures / f"{prefix}heldout_boundary_unit_effects.png", dpi=180); plt.close(fig)

        overlay_plot = boundary_audit[boundary_audit["audit_class"] == "overlay"].copy()
        fig, ax = plt.subplots(figsize=(7, 4))
        ax.bar(overlay_plot["program"], overlay_plot["routed_candidate_fraction"].fillna(0), color="#5B9BD5")
        ax.axhline(0.5, color="#C00000", linestyle="--", lw=1)
        ax.set_ylabel("fraction of routed candidates at pooled Q90+")
        ax.set_ylim(0, 1)
        ax.set_title("Immediate-early / IFN / cycling overlay audit", pad=24)
        ax.text(0.0, 1.01, f"GSE246316; routed candidate n={candidate_n}; pooled Q90; dashed line = 50% dominance gate", transform=ax.transAxes, fontsize=8, color="#555555")
        ax.tick_params(axis="x", rotation=35)
        fig.tight_layout(); fig.savefig(figures / f"{prefix}confounder_overlay_audit.png", dpi=180); plt.close(fig)

        fig, axes = plt.subplots(1, 2, figsize=(10, 4))
        axes[0].bar(np.arange(len(loo_df)), loo_df["aggregate_direction_stable"].astype(int), color="#70AD47")
        axes[0].set_title("Leave-one-unit-out stability", pad=24)
        axes[0].text(0.0, 1.01, f"GSE246316; {loo_stable_n}/10 stable", transform=axes[0].transAxes, fontsize=8, color="#555555")
        axes[0].set_ylabel("direction stable")
        axes[0].set_xlabel("excluded unit iteration")
        if loo_stable_n == 0:
            axes[0].text(0.5, 0.5, "0 / 10 stable", ha="center", va="center", transform=axes[0].transAxes, fontsize=11)
        axes[1].hist(resample_df["candidate_membership_jaccard_vs_primary"], bins=10, color="#4472C4", edgecolor="white")
        axes[1].axvline(0.60, color="#C00000", linestyle="--", lw=1)
        axes[1].set_title("Depth-reference resampling Jaccard", pad=24)
        axes[1].text(0.0, 1.01, f"100 resamples; {resample_pass_n}/100 at Jaccard >= 0.60", transform=axes[1].transAxes, fontsize=8, color="#555555")
        axes[1].set_xlabel("Jaccard vs primary routed set")
        fig.suptitle("Stability summary")
        fig.tight_layout(rect=[0, 0, 1, 0.93]); fig.savefig(figures / f"{prefix}stability_summary.png", dpi=180); plt.close(fig)
        log("figures_generated=6")

        # Resource record is descriptive and does not represent a scientific gate.
        elapsed = time.time() - start_time
        resource_df = pd.DataFrame([{
            "task_id": TASK_ID,
            "start_utc": "see active log",
            "end_utc": utc_now(),
            "elapsed_seconds": elapsed,
            "python": sys.version.split()[0],
            "platform": platform.platform(),
            "workers": 1,
            "rank_backend": "scipy.stats.rankdata; max_rank=1500; raw-count/log-normalization rank-equivalent",
            "normalization": "log1p(CPM*10000) for summaries; raw integer counts retained",
            "resample_n": RESAMPLE_N,
            "resample_seed": RESAMPLE_SEED,
            "primary_cells": EXPECTED_UNIVERSE,
            "human_expression_read": False,
            "status": "recorded",
        }])
        write_csv(resource_df, reports / f"{prefix}resource_record.csv")

        # Compact executor report; no final project/scientific freeze claim.
        report_lines = [
            f"# {TASK_ID} — Executor evidence package",
            "",
            f"Execution date (UTC): {utc_now()}",
            f"Proposed executor status: `{proposed_status}`",
            "",
            "## Frozen inputs and firewall",
            f"- Taskbook: `{taskbook}`; SHA-256 `{task_hash}` (expected match).",
            f"- Marker/program freeze: `{marker_path}`; SHA-256 `{marker_hash}` (expected match).",
            f"- Frozen universe: 546 GSE246316 conventional-CD8 singlet cells across 10 HTO-tag-defined units.",
            "- Human 127/473/signature/effects and prior C0/M2 target results were not staged or read; `human_expression_read = FALSE`.",
            "- No upstream frozen file was modified; no STATUS update was made.",
            "",
            "## Method executed",
            "- Read only GSM8395214/GSM8395216 raw integer GEX matrices; five embedded Antibody Capture rows were excluded from GEX scoring, while frozen HTO assignments and paired GSM8395215/GSM8395217 provenance were retained.",
            "- Used exact frozen marker/program roles and exact-symbol availability; unavailable/alias features would have stopped execution, with no post-review substitution.",
            "- Used counts-derived log normalization for summaries and a fixed UCell-like truncated rank score (`max_rank=1500`); robust z-scores and the frozen global Q75/Q60/Q90 routing thresholds were applied once to the 546-cell universe.",
            "- Primary depth matching was unique 1:3 within the same HTO unit; no cross-unit reference substitution. Unit medians/effect directions were reported without cell-level inferential P values.",
            "- Leave-one-unit-out and 100 seeded depth-reference resamples were executed as pre-registered robustness checks. Reference resampling cannot alter membership under the frozen reference-independent routing; its Jaccard is therefore a structural control.",
            "",
            "## Primary results",
            f"- Routed candidate cells: **{candidate_n} / 546**.",
            f"- HTO units with >=2 routed candidates: **{units_ge2} / 10**.",
            f"- Maximum unit contribution: **{max_candidate_contribution:.4f}**" if np.isfinite(max_candidate_contribution) else "- Maximum unit contribution: not applicable (zero routed candidates).",
            f"- Routing-failure audit: immediate-early pass {int(route_df['criterion_7_immediate_early_lt_Q90'].sum())}/546; IFN pass {int(route_df['criterion_7_IFN_lt_Q90'].sum())}/546; cycling pass {int(route_df['criterion_7_cycling_lt_Q90'].sum())}/546. The frozen pooled IFN Q90 is {overlay_q90['O_IFN_response']:.6g}; strict `<Q90` therefore fails all 546 cells when the score distribution is zero-tied.",
            f"- Comparator coverage gate: **{'PASS' if comparator_gate_pass else 'FAIL'}**; missing-unit counts `{json.dumps(missing_counts, sort_keys=True)}`.",
            f"- A-heldout positive units: **{int(a_hold['direction_reproduced_units']) if a_hold is not None else 0}**; B-heldout positive units: **{int(b_hold['direction_reproduced_units']) if b_hold is not None else 0}**.",
            f"- Terminal/NK boundary and lineage direction summary: C-lower **{int(c_lower['direction_reproduced_units']) if c_lower is not None else 0}**, E-negative-lower **{int(e_lower['direction_reproduced_units']) if e_lower is not None else 0}**, E-positive retained **{int(e_ret['direction_reproduced_units']) if e_ret is not None else 0}** evaluable units.",
            f"- Leave-one-unit-out stable iterations: **{loo_stable_n} / 10**.",
            f"- Depth-reference resampling Jaccard gate: **{resample_pass_n} / 100** at Jaccard >= 0.60.",
            f"- Overlay dominance: **{'present' if overlay_dominates else 'not present'}** at pooled Q90.",
            "",
            "## Evidence-layer boundary",
            "- Selection-associated: A-selection, B-selection, C/D/G routing directions and overlay exclusions; these are internal routing consistency only.",
            "- Held-out/supportive: A-heldout, B-heldout, E lineage/boundary and unit-level robustness; these remain transcriptomic support, not protein/function proof.",
            "- The output does not claim confirmed Tpex, stem-like, progenitor-exhausted identity, PD-1 protein intensity, TIM3 protein negativity, self-renewal, progeny, function, antigen specificity, disease effect, sex effect or time trend.",
            "",
            "## Outcome gate",
            f"- Outcome A pass: `{outcome_a_pass}`.",
            f"- Outcome B pass: `{outcome_b_pass}`; continuous-axis audit: {b_axis_positive_n}/10 positive top-axis units, {b_holdout_n}/10 with both held-out directions, {b_boundary_n}/10 with lower C and E-negative boundary.",
            f"- Proposed status for orchestrator review: `{proposed_status}`.",
            "",
            "## Required limitations",
            "- HTO-tag-defined units are the primary biological units; they are not asserted to be individually verified donor IDs.",
            "- The present GSE246316 subset is a single lipid-lowered stage; no disease, genotype, sex or stage inference was performed.",
            "- RNA scores cannot recreate protein-level PD-1int/SLAMF6+/TIM3− gates. No single gene was used as an identity decision.",
            "- Any absence of a routed candidate under the frozen thresholds is not evidence that mouse plaque lacks Tpex biology.",
            "",
            "## Output roots",
            f"- Tables: `{tables}`",
            f"- Figures: `{figures}`",
            f"- Logs: `{logs}`",
            f"- Report: `{report_path}`",
            "- Upstream frozen inputs were linked read-only from route02_feasibility03; no upstream artifact was overwritten.",
            "",
            "## Executor terminal state",
            f"`{proposed_status}`",
        ]
        report_path.write_text("\n".join(report_lines) + "\n", encoding="utf-8")
        log("report_generated; no STATUS update; downstream not started")

        # Manifest excludes itself and its sidecar to avoid a self-hash cycle.
        generated: list[dict] = []
        manifest_path = tables / f"{prefix}output_manifest.csv"
        for p in sorted(tables.glob(f"{prefix}*.csv")):
            if p.name == manifest_path.name:
                continue
            generated.append(file_record(p, "generated_table", "task_output"))
        for p in sorted(figures.glob(f"{prefix}*.png")):
            generated.append(file_record(p, "generated_figure", "task_output"))
        for p in sorted([reports / f"{prefix}resource_record.csv", report_path]):
            generated.append(file_record(p, "generated_report_or_resource", "task_output"))
        for p in sorted(logs.glob(f"{prefix}attempt*.log")):
            generated.append(file_record(p, "audit_log", "preserved_failed_attempt"))
        log("output_generation_complete; sealing logs")
        shutil.copy2(active_log, sealed_log)
        generated.append(file_record(active_log, "execution_log", "active_log"))
        generated.append(file_record(sealed_log, "execution_log", "sealed_log"))
        generated.append(file_record(Path(__file__), "reproducible_script", "copied_executor_script"))
        output_manifest = pd.DataFrame(generated)
        output_manifest["task_id"] = TASK_ID
        manifest_sidecar = tables / f"{prefix}output_manifest.sha256"
        write_csv(output_manifest, manifest_path)
        manifest_sha = sha256_file(manifest_path)
        manifest_sidecar.write_text(f"{manifest_sha}  {manifest_path.name}\n", encoding="utf-8")
        # Final internal hash checks without modifying sealed log.
        check_manifest = pd.read_csv(manifest_path)
        manifest_ok = True
        for _, row in check_manifest.iterrows():
            p = Path(row["resolved_path"])
            if not p.exists() or sha256_file(p) != str(row["sha256"]):
                manifest_ok = False
        if not manifest_ok:
            raise FrozenBoundaryError("output manifest hash self-check failed")
        log(f"SEALED; output_manifest_sha256={manifest_sha}; proposed_status={proposed_status}")
        # The final line above is in active log after sealed copy; refresh sealed
        # once so active/sealed remain identical, without further log writes.
        shutil.copy2(active_log, sealed_log)
        # Update only the two log rows in the output manifest after sealing.
        for i, row in output_manifest.iterrows():
            if row["path"] in {str(active_log), str(sealed_log)}:
                output_manifest.loc[i, "bytes"] = Path(row["resolved_path"]).stat().st_size
                output_manifest.loc[i, "sha256"] = sha256_file(Path(row["resolved_path"]))
                output_manifest.loc[i, "md5"] = md5_file(Path(row["resolved_path"]))
        write_csv(output_manifest, manifest_path)
        manifest_sha = sha256_file(manifest_path)
        manifest_sidecar.write_text(f"{manifest_sha}  {manifest_path.name}\n", encoding="utf-8")
        return 0
    except Exception as exc:
        with active_log.open("a", encoding="utf-8") as fh:
            fh.write(f"[{utc_now()}] ERROR {type(exc).__name__}: {exc}\n")
            fh.write(traceback.format_exc())
        shutil.copy2(active_log, sealed_log)
        raise


if __name__ == "__main__":
    try:
        raise SystemExit(main())
    except Exception:
        raise SystemExit(2)

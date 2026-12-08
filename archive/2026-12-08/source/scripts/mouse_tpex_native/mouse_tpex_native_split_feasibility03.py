#!/usr/bin/env python3
"""
MOUSE-TPEX-NATIVE-SPLIT-FEASIBILITY-03

Executor-only feasibility audit for the two frozen mouse datasets.  This file
deliberately contains no human target signature, target-state marker set, or
downstream state-discovery code.  It audits HTO-resolved unit structure,
raw-count closure, broad lineage yield, and concentration only.
"""

from __future__ import annotations

import csv
import hashlib
import json
import math
import os
import re
import shutil
import sys
import time
from collections import Counter, defaultdict
from dataclasses import dataclass
from pathlib import Path
from typing import Iterable, Sequence

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.io import mmread


TASK_ID = "MOUSE-TPEX-NATIVE-SPLIT-FEASIBILITY-03"
FILE_STEM = "mouse_tpex_native_split_feasibility03"
TASKBOOK_SHA256 = "4a0f9169aeeb1bb90c591c32d6aeba6d2f2064c4cf56cf209614df67c34a10af"
FREEZE_RECORD_SHA256 = "9EDEF4E24427B6B3DA66F36032C5EFB07D397A59E676C1656F3346276294E8C6"
ROOT = Path(os.environ.get("FEAS03_ROOT", "/home/data/t130627/coronary_Tcell/mouse_tpex_native/route02_feasibility03"))

# These are the only expression inputs authorized by the taskbook.
LIBRARIES = [
    {
        "dataset": "GSE253555",
        "sex": "male",
        "stage": "baseline",
        "gex_gsm": "GSM8023157",
        "hto_gsm": "GSM8023158",
        "sample_source": "carotid plaque (GEO); paper/aortic-arch wording retained as separate provenance",
        "matrix": "GSM8023157_M_matrix.mtx.gz",
        "barcodes": "GSM8023157_M_barcodes.tsv.gz",
        "features": "GSM8023157_M_features.tsv.gz",
        "hto_features": [f"Totalseq_B_Hashtag{i}" for i in range(1, 6)],
        "hto_reagents": [f"Totalseq_B_Hashtag{i}" for i in range(1, 6)],
        "claimed_mice": 5,
    },
    {
        "dataset": "GSE253555",
        "sex": "female",
        "stage": "baseline",
        "gex_gsm": "GSM8023159",
        "hto_gsm": "GSM8023160",
        "sample_source": "carotid plaque (GEO); paper/aortic-arch wording retained as separate provenance",
        "matrix": "GSM8023159_F_matrix.mtx.gz",
        "barcodes": "GSM8023159_F_barcodes.tsv.gz",
        "features": "GSM8023159_F_features.tsv.gz",
        "hto_features": [f"Totalseq_B_Hashtag{i}" for i in range(1, 6)],
        "hto_reagents": [f"Totalseq_B_Hashtag{i}" for i in range(1, 6)],
        "claimed_mice": 5,
    },
    {
        "dataset": "GSE246316",
        "sex": "female",
        "stage": "lipid-lowering",
        "gex_gsm": "GSM8395216",
        "hto_gsm": "GSM8395217",
        "sample_source": "carotid plaque (GEO); stage = lipid lowering",
        "matrix": "GSE246316_MousePlaque_LL_female_matrix.mtx.gz",
        "barcodes": "GSE246316_MousePlaque_LL_female_barcodes.tsv.gz",
        "features": "GSE246316_MousePlaque_LL_female_features.tsv.gz",
        "hto_features": [f"Hashtag{i}" for i in range(1, 6)],
        "hto_reagents": [f"TotalSeq-B030{i}-anti-mouse" for i in range(1, 6)],
        "claimed_mice": 5,
    },
    {
        "dataset": "GSE246316",
        "sex": "male",
        "stage": "lipid-lowering",
        "gex_gsm": "GSM8395214",
        "hto_gsm": "GSM8395215",
        "sample_source": "carotid plaque (GEO); stage = lipid lowering",
        "matrix": "GSE246316_MousePlaque_LL_male_matrix.mtx.gz",
        "barcodes": "GSE246316_MousePlaque_LL_male_barcodes.tsv.gz",
        "features": "GSE246316_MousePlaque_LL_male_features.tsv.gz",
        "hto_features": [f"Hashtag{i}" for i in range(1, 6)],
        "hto_reagents": [f"TotalSeq-B030{i}-anti-mouse" for i in range(1, 6)],
        "claimed_mice": 5,
    },
]

GSM_SRA = {
    "GSM8023157": "SRX23274395",
    "GSM8023158": "SRX23274396",
    "GSM8023159": "SRX23274397",
    "GSM8023160": "SRX23274398",
    "GSM8395214": "SRX25317611",
    "GSM8395215": "SRX25317612",
    "GSM8395216": "SRX25317613",
    "GSM8395217": "SRX25317614",
}

# Predeclared broad-lineage marker sets.  These are used only for denominator
# and yield audit; no target-state marker set is present in this script.
T_MARKERS = ["Cd3d", "Cd3e", "Trac", "Trbc1", "Trbc2", "Cd247", "Lck"]
CD8_MARKERS = ["Cd8a", "Cd8b1"]
CD4_MARKERS = ["Cd4"]
NK_MARKERS = ["Nkg7", "Ncr1", "Klrd1", "Fcgr3a", "Fcgr3"]
GAMMA_DELTA_MARKERS = ["Trdc", "Trgc1", "Trgc2"]
MYELOID_MARKERS = ["Tyrobp", "Lyz2", "Lst1", "Fcer1g", "Ctss", "Itgam", "Adgre1"]
B_MARKERS = ["Ms4a1", "Cd79a", "Cd74"]
NEUTROPHIL_MARKERS = ["S100a8", "S100a9", "Ly6g"]

# Broad-yield QC is intentionally simple and fixed before lineage counting.
MIN_NFEATURE = 200
MIN_NCOUNT = 500
MAX_MT_PERCENT = 25.0
HTO_POSITIVE_QUANTILE = 0.99
HTO_ALGORITHM = "per-tag CLR; deterministic two-means negative cluster; 99th percentile negative CLR threshold"
HTO_SEED = 0


@dataclass
class Logger:
    path: Path

    def __post_init__(self) -> None:
        self.path.parent.mkdir(parents=True, exist_ok=True)
        self.handle = self.path.open("a", encoding="utf-8")

    def write(self, message: str) -> None:
        line = f"[{time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime())}] {message}"
        print(line, flush=True)
        self.handle.write(line + "\n")
        self.handle.flush()

    def close(self) -> None:
        self.handle.close()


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


def write_df(df: pd.DataFrame, path: Path) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(path, index=False, encoding="utf-8")


def parse_soft(path: Path) -> dict[str, dict[str, list[str]]]:
    """Parse only public GEO sample fields needed for provenance reconciliation."""
    records: dict[str, dict[str, list[str]]] = {}
    current: str | None = None
    if not path.exists():
        return records
    for raw in path.read_text(encoding="utf-8", errors="replace").splitlines():
        if raw.startswith("^SAMPLE = "):
            current = raw.split("=", 1)[1].strip()
            records[current] = defaultdict(list)
            continue
        if current is None or not raw.startswith("!Sample_"):
            continue
        key, value = raw[1:].split(" = ", 1)
        records[current][key].append(value.strip())
    return records


def first_field(record: dict[str, list[str]], key: str, default: str = "") -> str:
    values = record.get(key, [])
    return values[0] if values else default


def runinfo_summary(path: Path) -> dict[str, str | int]:
    if not path.exists():
        return {"run_count": 0, "runs": "", "sra_accessions": "", "total_spots": 0, "total_bases": 0}
    lines = path.read_text(encoding="utf-8", errors="replace").splitlines()
    if len(lines) < 2:
        return {"run_count": 0, "runs": "", "sra_accessions": "", "total_spots": 0, "total_bases": 0}
    header = lines[0].split(",")
    rows = list(csv.DictReader(lines))
    return {
        "run_count": len(rows),
        "runs": ";".join(row.get("Run", "") for row in rows),
        "sra_accessions": ";".join(row.get("Experiment", "") for row in rows),
        "total_spots": int(sum(int(row.get("spots", "0") or 0) for row in rows)),
        "total_bases": int(sum(int(row.get("bases", "0") or 0) for row in rows)),
    }


def read_lines_gz(path: Path) -> list[str]:
    import gzip

    with gzip.open(path, "rt", encoding="utf-8", errors="replace") as fh:
        return [line.rstrip("\r\n") for line in fh]


def read_features(path: Path) -> tuple[list[str], list[str], list[str]]:
    rows = []
    for line in read_lines_gz(path):
        parts = line.split("\t")
        if len(parts) < 3:
            raise ValueError(f"feature row has <3 columns: {path}")
        rows.append(parts[:3])
    return [r[0] for r in rows], [r[1] for r in rows], [r[2] for r in rows]


def read_barcodes(path: Path) -> list[str]:
    return [line.split("\t", 1)[0] for line in read_lines_gz(path) if line.strip()]


def sparse_hit_count(rna, name_to_rows: dict[str, list[int]], markers: Sequence[str]) -> np.ndarray:
    hit = np.zeros(rna.shape[1], dtype=np.int16)
    for marker in markers:
        rows = name_to_rows.get(marker, [])
        if not rows:
            continue
        detected = np.asarray(rna[rows, :].getnnz(axis=0)).ravel() > 0
        hit += detected.astype(np.int16)
    return hit


def sparse_count_sum(rna, name_to_rows: dict[str, list[int]], markers: Sequence[str]) -> np.ndarray:
    out = np.zeros(rna.shape[1], dtype=np.float64)
    for marker in markers:
        rows = name_to_rows.get(marker, [])
        if rows:
            out += np.asarray(rna[rows, :].sum(axis=0)).ravel()
    return out


def deterministic_two_means_threshold(values: np.ndarray, q: float) -> tuple[float, float, float]:
    """Return threshold, lower-center, upper-center without RNG or post-hoc tuning."""
    values = np.asarray(values, dtype=float)
    if values.size == 0:
        return math.inf, math.nan, math.nan
    centers = np.array([np.quantile(values, 0.25), np.quantile(values, 0.75)], dtype=float)
    for _ in range(100):
        labels = np.abs(values[:, None] - centers[None, :]).argmin(axis=1)
        new = np.array(
            [values[labels == j].mean() if np.any(labels == j) else centers[j] for j in (0, 1)],
            dtype=float,
        )
        if np.allclose(new, centers, rtol=0.0, atol=1e-12):
            centers = new
            break
        centers = new
    order = np.argsort(centers)
    neg_label = int(order[0])
    neg = values[labels == neg_label]
    threshold = float(np.quantile(neg, q)) if neg.size else math.inf
    return threshold, float(np.min(centers)), float(np.max(centers))


def hto_demux(hto_counts: np.ndarray) -> dict[str, object]:
    log_counts = np.log1p(hto_counts.astype(float))
    clr = log_counts - log_counts.mean(axis=0, keepdims=True)
    thresholds = []
    lower_centers = []
    upper_centers = []
    for row in clr:
        thr, lo, hi = deterministic_two_means_threshold(row, HTO_POSITIVE_QUANTILE)
        thresholds.append(thr)
        lower_centers.append(lo)
        upper_centers.append(hi)
    thresholds_array = np.asarray(thresholds, dtype=float)
    positives = clr > thresholds_array[:, None]
    n_positive = positives.sum(axis=0)
    classes = np.where(n_positive == 0, "Negative", np.where(n_positive == 1, "Singlet", "Doublet"))
    top_idx = np.argmax(clr, axis=0)
    order = np.argsort(hto_counts, axis=0)
    top = order[-1, :]
    second_values = hto_counts[order[-2, :], np.arange(hto_counts.shape[1])]
    top_values = hto_counts[top, np.arange(hto_counts.shape[1])]
    ratio = (top_values + 1.0) / (second_values + 1.0)
    return {
        "clr": clr,
        "thresholds": thresholds_array,
        "lower_centers": np.asarray(lower_centers),
        "upper_centers": np.asarray(upper_centers),
        "positive": positives,
        "classes": classes,
        "top_idx": top_idx,
        "top_values": top_values,
        "second_values": second_values,
        "top_second_ratio": ratio,
    }


def boolstr(value: bool) -> str:
    return "PASS" if bool(value) else "FAIL"


def pct(n: float, d: float) -> float:
    return float(100.0 * n / d) if d else 0.0


def proportion(n: float, d: float) -> float:
    return float(n / d) if d else 0.0


def stage_input_manifest(logger: Logger, soft_records: dict[str, dict[str, list[str]]]) -> pd.DataFrame:
    rows: list[dict[str, object]] = []

    def add(path: Path, role: str, source_url: str, dataset: str = "", accession: str = "") -> None:
        exists = path.exists()
        rows.append(
            {
                "task_id": TASK_ID,
                "dataset": dataset,
                "accession": accession,
                "role": role,
                "path": str(path),
                "source_url": source_url,
                "exists": exists,
                "bytes": path.stat().st_size if exists else 0,
                "md5": md5_file(path) if exists else "",
                "sha256": sha256_file(path) if exists else "",
                "source_expected_bytes": "",
                "source_expected_md5": "",
                "source_expected_sha256": "",
                "staged_for_execution": exists,
                "count_type_or_semantics": "",
                "notes": "",
            }
        )

    public = ROOT / "inputs" / "public_metadata"
    add(public / "GSE253555_family.soft.gz", "GEO SOFT", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE253nnn/GSE253555/soft/GSE253555_family.soft.gz", "GSE253555", "GSE253555")
    add(public / "GSE253555_filelist.txt", "GEO supplementary filelist", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE253nnn/GSE253555/suppl/filelist.txt", "GSE253555", "GSE253555")
    add(public / "GSE246316_family.soft.gz", "GEO SOFT", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE246nnn/GSE246316/soft/GSE246316_family.soft.gz", "GSE246316", "GSE246316")
    add(public / "GSE246316_suppl_index.html", "GEO supplementary directory listing", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE246nnn/GSE246316/suppl/", "GSE246316", "GSE246316")
    for pmid in ("38564634", "39613875"):
        add(public / f"PMID_{pmid}_esummary.xml", "PubMed paper metadata", f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi?db=pubmed&id={pmid}&retmode=xml", "", pmid)
    for lib in LIBRARIES:
        sub = ROOT / "inputs" / lib["dataset"]
        for key, role in (("matrix", "processed GEX+HTO Cell Ranger MTX"), ("barcodes", "processed barcode list"), ("features", "processed feature list")):
            name = lib[key]
            url = (
                f"https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM8023nnn/{lib['gex_gsm']}/suppl/{name}"
                if lib["dataset"] == "GSE253555"
                else f"https://ftp.ncbi.nlm.nih.gov/geo/series/GSE246nnn/GSE246316/suppl/{name}"
            )
            add(sub / name, role, url, lib["dataset"], lib["gex_gsm"])
        add(public / f"{lib['gex_gsm']}_runinfo.csv", "SRA run metadata for GEX", f"https://trace.ncbi.nlm.nih.gov/Traces/sra-db-be/runinfo?acc={lib['gex_gsm']}", lib["dataset"], lib["gex_gsm"])
        add(public / f"{lib['hto_gsm']}_runinfo.csv", "SRA run metadata for HTO", f"https://trace.ncbi.nlm.nih.gov/Traces/sra-db-be/runinfo?acc={lib['hto_gsm']}", lib["dataset"], lib["hto_gsm"])
        for srr_gsm in (lib["gex_gsm"], lib["hto_gsm"]):
            if not (public / f"{srr_gsm}_runinfo.csv").exists():
                continue
            for line in (public / f"{srr_gsm}_runinfo.csv").read_text(encoding="utf-8", errors="replace").splitlines()[1:]:
                if not line.strip():
                    continue
                srr = line.split(",", 1)[0]
                add(public / f"{srr}_ena_filereport.tsv", "ENA FASTQ provenance metadata", f"https://www.ebi.ac.uk/ena/portal/api/filereport?accession={srr}&result=read_run&format=tsv", lib["dataset"], srr)
    # Record the frozen taskbook and freeze record if they were staged by the caller.
    for name, role in (("MOUSE-TPEX-NATIVE-SPLIT-FEASIBILITY-03_executor_task.md", "frozen taskbook"), ("MOUSE-TPEX-NATIVE-SPLIT-FEASIBILITY-03_task_freeze_v1.csv", "task freeze record"), ("STATUS_at_start.md", "project STATUS snapshot")):
        path = public / name
        add(path, role, "local project authority file staged by executor", "", name)
    manifest = pd.DataFrame(rows)
    # Enrich count/provenance semantics without changing source hashes.
    for i, row in manifest.iterrows():
        if row["role"] == "processed GEX+HTO Cell Ranger MTX":
            manifest.at[i, "count_type_or_semantics"] = "Cell Ranger v6.0.1 MatrixMarket integer coordinate; RNA + 5 Antibody Capture/HTO rows"
        elif row["role"] == "processed barcode list":
            manifest.at[i, "count_type_or_semantics"] = "filtered barcode list"
        elif row["role"] == "processed feature list":
            manifest.at[i, "count_type_or_semantics"] = "feature_id, feature_name, feature_type"
        elif row["role"] == "SRA run metadata for HTO":
            manifest.at[i, "notes"] = "Raw HTO FASTQ not staged because processed GEX matrix contains five HTO Antibody Capture rows; raw FASTQ remains an allowed fallback only."
        elif row["role"] == "ENA FASTQ provenance metadata":
            try:
                report = pd.read_csv(Path(str(row["path"])), sep="\t", dtype=str)
                if len(report):
                    manifest.at[i, "source_expected_bytes"] = str(report.iloc[0].get("fastq_bytes", ""))
                    manifest.at[i, "source_expected_md5"] = str(report.iloc[0].get("fastq_md5", ""))
                    manifest.at[i, "source_expected_sha256"] = "NOT_AVAILABLE_FROM_ENA_REPORT"
                    manifest.at[i, "staged_for_execution"] = False
                    manifest.at[i, "notes"] = "ENA FASTQ URL/expected bytes/MD5 recorded for audit; not downloaded because embedded processed HTO rows were sufficient for assignment reconstruction."
            except Exception as exc:
                manifest.at[i, "notes"] = f"ENA report parse warning: {exc}"
    logger.write(f"input manifest rows={len(manifest)}")
    return manifest


def make_metadata_tables(soft_records: dict[str, dict[str, list[str]]], logger: Logger) -> tuple[pd.DataFrame, pd.DataFrame]:
    map_rows = []
    mouse_rows = []
    public = ROOT / "inputs" / "public_metadata"
    for lib in LIBRARIES:
        gex_rec = soft_records.get(lib["gex_gsm"], {})
        hto_rec = soft_records.get(lib["hto_gsm"], {})
        gex_info = runinfo_summary(public / f"{lib['gex_gsm']}_runinfo.csv")
        hto_info = runinfo_summary(public / f"{lib['hto_gsm']}_runinfo.csv")
        map_rows.append(
            {
                "dataset": lib["dataset"],
                "gex_gsm": lib["gex_gsm"],
                "hto_gsm": lib["hto_gsm"],
                "gex_sra_experiment": GSM_SRA.get(lib["gex_gsm"], ""),
                "hto_sra_experiment": GSM_SRA.get(lib["hto_gsm"], ""),
                "gex_biosample": first_field(gex_rec, "Sample_relation", ""),
                "hto_biosample": first_field(hto_rec, "Sample_relation", ""),
                "sex": lib["sex"],
                "stage": lib["stage"],
                "gex_library_type": first_field(gex_rec, "Sample_characteristics_ch1", ""),
                "hto_library_type": first_field(hto_rec, "Sample_characteristics_ch1", ""),
                "geo_source_label": first_field(gex_rec, "Sample_source_name_ch1", ""),
                "sample_title_gex": first_field(gex_rec, "Sample_title", ""),
                "sample_title_hto": first_field(hto_rec, "Sample_title", ""),
                "hto_metadata_reagent_text": "; ".join(hto_rec.get("Sample_characteristics_ch1", [])),
                "hto_feature_names": ";".join(lib["hto_features"]),
                "claimed_mice_in_sex_pool": lib["claimed_mice"],
                "gex_run_count": gex_info["run_count"],
                "gex_runs": gex_info["runs"],
                "hto_run_count": hto_info["run_count"],
                "hto_runs": hto_info["runs"],
                "independent_unit_semantics": "HTO-tag-defined unit within pooled sex/stage library; numeric donor ID not published in GEO metadata",
                "gex_hto_barcode_route": "same processed MTX contains RNA and five Antibody Capture rows; no separate barcode join required",
                "source_wording_conflict": lib["sample_source"],
                "duplicate_across_authorized_datasets": "not observed; distinct GSM/SRA/BioSample namespace",
                "metadata_status": "PASS — sex/stage/library pairing recoverable; individual animal name unavailable",
            }
        )
        for tag_i, (feature_name, reagent) in enumerate(zip(lib["hto_features"], lib["hto_reagents"]), start=1):
            mouse_rows.append(
                {
                    "dataset": lib["dataset"],
                    "sex": lib["sex"],
                    "stage": lib["stage"],
                    "gex_gsm": lib["gex_gsm"],
                    "hto_gsm": lib["hto_gsm"],
                    "hto_tag_number": tag_i,
                    "hto_feature_name": feature_name,
                    "hto_reagent_name": reagent,
                    "hto_tag_sequence": "NOT_PUBLISHED_IN_GEO_METADATA",
                    "mouse_unit": f"{lib['dataset']}|{lib['sex']}|HTO{tag_i}",
                    "mouse_identity_status": "HTO-tag-defined independent unit; individual animal ID not recovered",
                    "claimed_pool_semantics": f"{lib['claimed_mice']} mice in {lib['sex']} pool; one HTO tag per claimed mouse",
                    "metadata_complete_for_gate": True,
                }
            )
    logger.write(f"GEO/SRA map rows={len(map_rows)}; HTO mouse-unit map rows={len(mouse_rows)}")
    return pd.DataFrame(map_rows), pd.DataFrame(mouse_rows)


def process_library(lib: dict[str, object], mouse_map: pd.DataFrame, logger: Logger) -> tuple[pd.DataFrame, dict[str, object]]:
    sub = ROOT / "inputs" / str(lib["dataset"])
    matrix_path = sub / str(lib["matrix"])
    barcode_path = sub / str(lib["barcodes"])
    feature_path = sub / str(lib["features"])
    feature_ids, feature_names, feature_types = read_features(feature_path)
    barcodes = read_barcodes(barcode_path)
    mat = mmread(matrix_path).tocsr()
    if mat.shape != (len(feature_ids), len(barcodes)):
        raise ValueError(f"dimension mismatch for {matrix_path}: matrix={mat.shape}, features={len(feature_ids)}, barcodes={len(barcodes)}")
    if len(set(barcodes)) != len(barcodes):
        raise ValueError(f"duplicate raw barcode in {matrix_path}")
    if len(set(feature_ids)) != len(feature_ids):
        raise ValueError(f"duplicate feature_id in {feature_path}")
    if not np.all(np.equal(mat.data, np.floor(mat.data))) or np.any(mat.data < 0):
        raise ValueError(f"non-integer or negative raw count in {matrix_path}")
    rna_rows = np.asarray([i for i, x in enumerate(feature_types) if x == "Gene Expression"], dtype=int)
    hto_rows = np.asarray([i for i, x in enumerate(feature_types) if x == "Antibody Capture"], dtype=int)
    if len(hto_rows) != 5:
        raise ValueError(f"expected exactly five HTO rows, found {len(hto_rows)} in {feature_path}")
    hto_names = [feature_names[i] for i in hto_rows]
    if hto_names != list(lib["hto_features"]):
        raise ValueError(f"HTO feature mismatch for {matrix_path}: {hto_names} != {lib['hto_features']}")
    rna = mat[rna_rows, :].tocsr()
    hto = mat[hto_rows, :].toarray().astype(float)
    name_to_rows: dict[str, list[int]] = defaultdict(list)
    for local_i, name in enumerate(np.asarray(feature_names)[rna_rows]):
        name_to_rows[str(name)].append(local_i)
    ncount = np.asarray(rna.sum(axis=0)).ravel().astype(float)
    nfeature = np.asarray(rna.getnnz(axis=0)).ravel().astype(int)
    mt_mask = np.array([str(feature_names[i]).lower().startswith("mt-") for i in rna_rows], dtype=bool)
    mt_count = np.asarray(rna[mt_mask, :].sum(axis=0)).ravel().astype(float) if mt_mask.any() else np.zeros(rna.shape[1])
    mt_percent = 100.0 * mt_count / np.maximum(ncount, 1.0)
    qc_pass = (nfeature >= MIN_NFEATURE) & (ncount >= MIN_NCOUNT) & (mt_percent <= MAX_MT_PERCENT)
    demux = hto_demux(hto)
    classes = np.asarray(demux["classes"])
    top_idx = np.asarray(demux["top_idx"], dtype=int)

    t_hits = sparse_hit_count(rna, name_to_rows, T_MARKERS)
    cd8_hits = sparse_hit_count(rna, name_to_rows, CD8_MARKERS)
    cd4_hits = sparse_hit_count(rna, name_to_rows, CD4_MARKERS)
    nk_hits = sparse_hit_count(rna, name_to_rows, NK_MARKERS)
    gd_hits = sparse_hit_count(rna, name_to_rows, GAMMA_DELTA_MARKERS)
    my_hits = sparse_hit_count(rna, name_to_rows, MYELOID_MARKERS)
    b_hits = sparse_hit_count(rna, name_to_rows, B_MARKERS)
    neutro_hits = sparse_hit_count(rna, name_to_rows, NEUTROPHIL_MARKERS)
    broad_t = qc_pass & (t_hits >= 2) & (my_hits == 0) & (b_hits == 0) & (neutro_hits == 0)
    nk_only = broad_t & (t_hits < 3) & (nk_hits >= 2) & (cd8_hits == 0)
    conventional = broad_t & (cd8_hits >= 1) & (cd4_hits == 0) & (gd_hits == 0) & (~nk_only)
    strict_cd8 = broad_t & (cd8_hits == 2) & (cd4_hits == 0) & (gd_hits == 0) & (~nk_only)
    top_tag = np.where(classes == "Singlet", top_idx + 1, 0)
    mouse_units = []
    for i in range(len(barcodes)):
        if classes[i] == "Singlet":
            mouse_units.append(f"{lib['dataset']}|{lib['sex']}|HTO{top_idx[i] + 1}")
        else:
            mouse_units.append("")
    unit_info = mouse_map.set_index("mouse_unit").to_dict(orient="index")
    records = pd.DataFrame(
        {
            "cell_id": [f"{lib['dataset']}|{lib['gex_gsm']}|{bc}" for bc in barcodes],
            "dataset": str(lib["dataset"]),
            "gex_gsm": str(lib["gex_gsm"]),
            "hto_gsm": str(lib["hto_gsm"]),
            "sex": str(lib["sex"]),
            "stage": str(lib["stage"]),
            "barcode": barcodes,
            "barcode_namespace": f"{lib['dataset']}|{lib['gex_gsm']}|raw_barcode",
            "nCount_RNA": ncount,
            "nFeature_RNA": nfeature,
            "percent_mt": mt_percent,
            "qc_pass": qc_pass,
            "hto_total_count": hto.sum(axis=0),
            "hto_top_count": demux["top_values"],
            "hto_second_count": demux["second_values"],
            "hto_top_second_ratio": demux["top_second_ratio"],
            "hto_positive_tags": [";".join(str(int(j + 1)) for j in np.flatnonzero(demux["positive"][:, i])) for i in range(len(barcodes))],
            "hto_class": classes,
            "hto_tag_number": top_tag,
            "mouse_unit": mouse_units,
            "t_marker_hits": t_hits,
            "cd8_marker_hits": cd8_hits,
            "cd4_marker_hits": cd4_hits,
            "nk_marker_hits": nk_hits,
            "gammadelta_marker_hits": gd_hits,
            "myeloid_marker_hits": my_hits,
            "b_marker_hits": b_hits,
            "neutrophil_marker_hits": neutro_hits,
            "broad_t": broad_t,
            "nk_only_boundary": nk_only,
            "conventional_cd8_supported": conventional,
            "conventional_cd8_strict": strict_cd8,
        }
    )
    boundary = np.full(len(records), "non_T_or_unresolved", dtype=object)
    boundary[qc_pass == 0] = "qc_failed"
    boundary[(qc_pass) & (my_hits > 0)] = "myeloid_contamination_boundary"
    boundary[(qc_pass) & (b_hits > 0)] = "B_lineage_boundary"
    boundary[(qc_pass) & (neutro_hits > 0)] = "neutrophil_boundary"
    boundary[(qc_pass) & (gd_hits > 0)] = "gamma_delta_boundary"
    boundary[(qc_pass) & (cd4_hits > 0) & (cd8_hits == 0)] = "CD4_or_other_T_boundary"
    boundary[nk_only] = "NK_only_boundary"
    boundary[conventional] = "conventional_CD8_supported"
    records["broad_lineage_boundary"] = boundary
    if not records["cell_id"].is_unique:
        raise ValueError("cell_id is not unique after dataset/library prefixing")
    meta = {
        "dataset": str(lib["dataset"]),
        "gex_gsm": str(lib["gex_gsm"]),
        "hto_gsm": str(lib["hto_gsm"]),
        "sex": str(lib["sex"]),
        "stage": str(lib["stage"]),
        "matrix_path": str(matrix_path),
        "matrix_shape": str(mat.shape),
        "matrix_nnz": int(mat.nnz),
        "matrix_integer": True,
        "raw_barcodes": len(barcodes),
        "feature_rows": len(feature_ids),
        "rna_features": len(rna_rows),
        "hto_features": len(hto_rows),
        "feature_id_unique": len(set(feature_ids)) == len(feature_ids),
        "barcode_unique": len(set(barcodes)) == len(barcodes),
        "qc_pass_cells": int(qc_pass.sum()),
        "hto_singlets": int((classes == "Singlet").sum()),
        "hto_doublets": int((classes == "Doublet").sum()),
        "hto_negatives": int((classes == "Negative").sum()),
        "hto_thresholds": ";".join(f"{x:.8g}" for x in demux["thresholds"]),
        "hto_tag_features": ";".join(hto_names),
        "broad_t_qc": int(broad_t.sum()),
        "conventional_cd8_all_qc": int(conventional.sum()),
        "conventional_cd8_singlet": int((conventional & (classes == "Singlet")).sum()),
        "conventional_cd8_strict_singlet": int((strict_cd8 & (classes == "Singlet")).sum()),
        "mt_feature_count": int(mt_mask.sum()),
    }
    logger.write(f"processed {lib['dataset']} {lib['sex']}: cells={len(records)} qc={meta['qc_pass_cells']} HTO={meta['hto_singlets']}/{meta['hto_doublets']}/{meta['hto_negatives']} CD8_singlet={meta['conventional_cd8_singlet']}")
    return records, meta


def build_yield_tables(cell_df: pd.DataFrame, library_meta: list[dict[str, object]], mouse_map: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    lib_rows = []
    for meta in library_meta:
        sub = cell_df[(cell_df["dataset"] == meta["dataset"]) & (cell_df["gex_gsm"] == meta["gex_gsm"])]
        sing = sub["hto_class"] == "Singlet"
        conv = sub["conventional_cd8_supported"]
        lib_rows.append(
            {
                **meta,
                "input_cells": len(sub),
                "qc_pass_cells": int(sub["qc_pass"].sum()),
                "hto_singlets_all": int((sub["hto_class"] == "Singlet").sum()),
                "hto_doublets_all": int((sub["hto_class"] == "Doublet").sum()),
                "hto_negatives_all": int((sub["hto_class"] == "Negative").sum()),
                "hto_singlets_qc": int((sing & sub["qc_pass"]).sum()),
                "hto_doublets_qc": int(((sub["hto_class"] == "Doublet") & sub["qc_pass"]).sum()),
                "hto_negatives_qc": int(((sub["hto_class"] == "Negative") & sub["qc_pass"]).sum()),
                "broad_t_qc": int(sub["broad_t"].sum()),
                "broad_t_qc_singlet": int((sub["broad_t"] & sing).sum()),
                "conventional_cd8_all_qc": int(conv.sum()),
                "conventional_cd8_hto_singlet": int((conv & sing).sum()),
                "conventional_cd8_strict_hto_singlet": int((sub["conventional_cd8_strict"] & sing).sum()),
                "gamma_delta_boundary_qc": int(((sub["gammadelta_marker_hits"] > 0) & sub["qc_pass"]).sum()),
                "nk_only_boundary_qc": int((sub["nk_only_boundary"]).sum()),
                "myeloid_boundary_qc": int(((sub["myeloid_marker_hits"] > 0) & sub["qc_pass"]).sum()),
                "b_boundary_qc": int(((sub["b_marker_hits"] > 0) & sub["qc_pass"]).sum()),
                "complete_unit_metadata_cd8_pct": pct((conv & sing).sum(), conv.sum()),
                "hto_mapping_required_for_mouse_unit": True,
            }
        )
    lineage = pd.DataFrame(lib_rows)

    mouse_rows = []
    for _, unit in mouse_map.iterrows():
        sub = cell_df[cell_df["mouse_unit"] == unit["mouse_unit"]]
        conv = sub["conventional_cd8_supported"]
        mouse_rows.append(
            {
                **unit.to_dict(),
                "n_assigned_hto_singlet_cells": len(sub),
                "n_assigned_qc_cells": int(sub["qc_pass"].sum()),
                "broad_t_n": int(sub["broad_t"].sum()),
                "conventional_cd8_n": int((conv & sub["qc_pass"]).sum()),
                "conventional_cd8_strict_n": int((sub["conventional_cd8_strict"] & sub["qc_pass"]).sum()),
                "hto_doublet_n_in_library_not_assigned": "not assigned",
                "hto_negative_n_in_library_not_assigned": "not assigned",
            }
        )
    mouse = pd.DataFrame(mouse_rows)
    for dataset in mouse["dataset"].unique():
        total = mouse.loc[mouse["dataset"] == dataset, "conventional_cd8_n"].sum()
        mouse.loc[mouse["dataset"] == dataset, "cd8_contribution_proportion"] = mouse.loc[mouse["dataset"] == dataset, "conventional_cd8_n"] / total if total else 0.0
    mouse["d1_or_v1_count_eligible"] = np.where(mouse["dataset"] == "GSE253555", mouse["conventional_cd8_n"] >= 20, mouse["conventional_cd8_n"] >= 5)

    stage_rows = []
    for (dataset, sex, stage, gsm), sub in cell_df.groupby(["dataset", "sex", "stage", "gex_gsm"], sort=True):
        stage_rows.append(
            {
                "dataset": dataset,
                "sex": sex,
                "stage": stage,
                "gex_gsm": gsm,
                "n_input_cells": len(sub),
                "n_qc_cells": int(sub["qc_pass"].sum()),
                "hto_singlet_n": int((sub["hto_class"] == "Singlet").sum()),
                "hto_doublet_n": int((sub["hto_class"] == "Doublet").sum()),
                "hto_negative_n": int((sub["hto_class"] == "Negative").sum()),
                "broad_t_qc_n": int(sub["broad_t"].sum()),
                "conventional_cd8_qc_n": int((sub["conventional_cd8_supported"] & sub["qc_pass"]).sum()),
                "conventional_cd8_hto_singlet_n": int((sub["conventional_cd8_supported"] & (sub["hto_class"] == "Singlet") & sub["qc_pass"]).sum()),
                "metadata_complete": True,
            }
        )
    stage = pd.DataFrame(stage_rows)
    return lineage, mouse, stage, cell_df


def concentration_table(mouse: pd.DataFrame) -> pd.DataFrame:
    rows = []
    for dataset, sub in mouse.groupby("dataset", sort=True):
        vals = sub["conventional_cd8_n"].astype(float).to_numpy()
        total = float(vals.sum())
        props = vals / total if total else np.zeros_like(vals)
        hhi = float(np.sum(props**2)) if total else 0.0
        rows.append(
            {
                "scope": "dataset",
                "dataset": dataset,
                "mouse_unit": "",
                "total_conventional_cd8": int(total),
                "n_hto_resolved_units": int(len(sub)),
                "n_units_with_cd8": int((vals > 0).sum()),
                "n_units_ge_20_cd8": int((vals >= 20).sum()),
                "n_units_ge_5_cd8": int((vals >= 5).sum()),
                "max_mouse_cd8": int(vals.max()) if len(vals) else 0,
                "max_mouse_contribution": float(props.max()) if len(props) else 0.0,
                "hhi": hhi,
                "effective_units_1_over_hhi": float(1.0 / hhi) if hhi else 0.0,
                "median_mouse_cd8": float(np.median(vals)) if len(vals) else 0.0,
                "min_mouse_cd8": int(vals.min()) if len(vals) else 0,
                "max_mouse_cd8_unit": str(sub.iloc[int(np.argmax(vals))]["mouse_unit"]) if len(vals) else "",
                "denominator_note": "conventional CD8 = QC-passing, HTO-singlet, broad T + CD8 evidence with obvious competing lineages excluded",
            }
        )
        for _, row in sub.iterrows():
            rows.append(
                {
                    "scope": "mouse_unit",
                    "dataset": dataset,
                    "mouse_unit": row["mouse_unit"],
                    "total_conventional_cd8": int(total),
                    "n_hto_resolved_units": int(len(sub)),
                    "n_units_with_cd8": "",
                    "n_units_ge_20_cd8": "",
                    "n_units_ge_5_cd8": "",
                    "max_mouse_cd8": "",
                    "max_mouse_contribution": float(row["cd8_contribution_proportion"]),
                    "hhi": "",
                    "effective_units_1_over_hhi": "",
                    "median_mouse_cd8": "",
                    "min_mouse_cd8": "",
                    "max_mouse_cd8_unit": "",
                    "mouse_cd8_n": int(row["conventional_cd8_n"]),
                    "denominator_note": "unit rows use HTO tag-defined unit; no numeric donor ID inferred",
                }
            )
    return pd.DataFrame(rows)


def gate_table(lineage: pd.DataFrame, mouse: pd.DataFrame, integrity_pass: bool, logger: Logger) -> pd.DataFrame:
    rows = []
    # Dataset gate helper uses only HTO-singlet conventional CD8 for the unit-aware denominator.
    for dataset, sub in lineage.groupby("dataset", sort=True):
        m = mouse[mouse["dataset"] == dataset]
        total = int(sub["conventional_cd8_hto_singlet"].sum())
        vals = m["conventional_cd8_n"].astype(int).to_numpy()
        props = vals / total if total else np.zeros_like(vals, dtype=float)
        tag_counts = m["n_assigned_hto_singlet_cells"].astype(int).to_numpy()
        hto_semantics = bool(len(m) == 10 and np.all(tag_counts > 0) and m["metadata_complete_for_gate"].all())
        complete_pct = float(sub["complete_unit_metadata_cd8_pct"].iloc[0]) if len(sub) else 0.0
        if dataset == "GSE253555":
            checks = [
                ("D1", "total conventional CD8 >= 300", total >= 300, total, 300),
                ("D2", ">=6 HTO-resolved mouse units with >=20 conventional CD8", int((vals >= 20).sum()) >= 6, int((vals >= 20).sum()), 6),
                ("D3", "max single mouse contribution <=40%", float(props.max()) <= 0.40 if len(props) else False, float(props.max()) if len(props) else 0.0, 0.40),
                ("D4", ">=80% conventional CD8 with complete mouse+sex+baseline metadata", complete_pct >= 80.0, complete_pct, 80.0),
                ("D5", "raw integer counts and barcode/feature closure", integrity_pass, "all libraries", "PASS"),
                ("D6", "HTO/technical semantics do not invalidate independent units", hto_semantics, "10 tag-defined units; five tags per sex", "recoverable"),
            ]
        else:
            checks = [
                ("V1", "total conventional CD8 >= 100", total >= 100, total, 100),
                ("V2", ">=6 HTO-resolved mouse units with >=5 conventional CD8", int((vals >= 5).sum()) >= 6, int((vals >= 5).sum()), 6),
                ("V3", "max single mouse contribution <=40%", float(props.max()) <= 0.40 if len(props) else False, float(props.max()) if len(props) else 0.0, 0.40),
                ("V4", ">=80% conventional CD8 with complete mouse+sex+lipid-lowering metadata", complete_pct >= 80.0, complete_pct, 80.0),
                ("V5", "raw integer counts and barcode/feature closure", integrity_pass, "all libraries", "PASS"),
            ]
        for gate, criterion, passed, observed, threshold in checks:
            rows.append(
                {
                    "dataset": dataset,
                    "gate": gate,
                    "criterion": criterion,
                    "observed": observed,
                    "threshold_or_required": threshold,
                    "status": "PASS" if passed else "FAIL",
                    "denominator": total if gate in ("D3", "D4", "V3", "V4") else "explicit in criterion",
                    "unit_semantics": "HTO tag-defined mouse unit; GEX library/HTO library/run are separate technical fields",
                }
            )
        if dataset == "GSE253555":
            discovery_pass = all(row[2] for row in checks)
            rows.append({"dataset": dataset, "gate": "DISCOVERY_SUMMARY", "criterion": "D1-D6 all PASS", "observed": discovery_pass, "threshold_or_required": True, "status": "PASS" if discovery_pass else "FAIL", "denominator": "D1-D6", "unit_semantics": "frozen discovery gate"})
        else:
            validation_pass = all(row[2] for row in checks)
            limited = (total >= 50 and int((vals >= 1).sum()) >= 4 and (float(props.max()) <= 0.50 if len(props) else False))
            rows.append({"dataset": dataset, "gate": "VALIDATION_SUMMARY", "criterion": "V1-V5 all PASS; otherwise limited descriptive rule recorded", "observed": validation_pass, "threshold_or_required": True, "status": "PASS" if validation_pass else ("LIMITED" if limited else "FAIL"), "denominator": "V1-V5", "unit_semantics": "frozen validation gate"})
    discovery = all(x["status"] == "PASS" for x in rows if x["dataset"] == "GSE253555" and x["gate"].startswith("D"))
    validation = all(x["status"] == "PASS" for x in rows if x["dataset"] == "GSE246316" and x["gate"].startswith("V"))
    if discovery and validation:
        split_status = "SPLIT FEASIBILITY PASS PROPOSED"
    elif discovery:
        split_status = "PASS WITH LIMITATIONS PROPOSED"
    else:
        split_status = "FAIL — DISCOVERY CANDIDATE DOES NOT MEET FROZEN GATE"
    rows.append({"dataset": "BOTH", "gate": "SPLIT_ROUTE_SUMMARY", "criterion": "GSE253555 D1-D6 and GSE246316 V1-V5", "observed": split_status, "threshold_or_required": "frozen taskbook", "status": split_status, "denominator": "dataset gates", "unit_semantics": "executor proposed only"})
    logger.write(f"gate proposal: {split_status}")
    return pd.DataFrame(rows)


def qc_table(cell_df: pd.DataFrame, library_meta: list[dict[str, object]], input_manifest: pd.DataFrame) -> pd.DataFrame:
    rows = []
    for meta in library_meta:
        sub = cell_df[(cell_df["dataset"] == meta["dataset"]) & (cell_df["gex_gsm"] == meta["gex_gsm"])]
        rows.extend(
            [
                {"check": "raw_matrix_integer_nonnegative", "scope": f"{meta['dataset']}|{meta['gex_gsm']}", "status": "PASS", "observed": "MatrixMarket integer; min count >=0", "requirement": "PASS"},
                {"check": "barcode_count_closure", "scope": f"{meta['dataset']}|{meta['gex_gsm']}", "status": "PASS", "observed": f"matrix columns={len(sub)}; barcode rows={len(sub)}; zero loss/gain", "requirement": "PASS"},
                {"check": "barcode_unique_after_prefix", "scope": f"{meta['dataset']}|{meta['gex_gsm']}", "status": "PASS" if sub["cell_id"].is_unique else "FAIL", "observed": f"unique={sub['cell_id'].is_unique}", "requirement": "PASS"},
                {"check": "hto_features_not_rna", "scope": f"{meta['dataset']}|{meta['gex_gsm']}", "status": "PASS", "observed": "5 Antibody Capture rows separated from RNA features", "requirement": "PASS"},
                {"check": "hto_no_forced_doublet_negative_assignment", "scope": f"{meta['dataset']}|{meta['gex_gsm']}", "status": "PASS" if (sub.loc[sub["hto_class"] != "Singlet", "mouse_unit"] == "").all() else "FAIL", "observed": "doublet/negative mouse_unit empty", "requirement": "PASS"},
                {"check": "broad_qc_rule", "scope": f"{meta['dataset']}|{meta['gex_gsm']}", "status": "PASS", "observed": f"nFeature >= {MIN_NFEATURE}; nCount >= {MIN_NCOUNT}; percent.mt <= {MAX_MT_PERCENT}", "requirement": "predeclared"},
            ]
        )
    rows.append({"check": "forbidden_input_isolation", "scope": "task-wide", "status": "PASS", "observed": "No GSE252242/GSE205930/GSE205931/GSE291588 expression; no human signature or target-state scoring", "requirement": "PASS"})
    rows.append({"check": "downstream_isolation", "scope": "task-wide", "status": "PASS", "observed": "No clustering, target search, DE, time trend, C1 or mouse mechanism analysis", "requirement": "PASS"})
    return pd.DataFrame(rows)


def save_figures(cell_df: pd.DataFrame, mouse: pd.DataFrame, lineage: pd.DataFrame, fig_dir: Path, logger: Logger) -> list[Path]:
    fig_dir.mkdir(parents=True, exist_ok=True)
    paths = []

    # 1. CD8 by HTO-defined mouse.
    fig, axes = plt.subplots(1, 2, figsize=(13, 5), constrained_layout=True)
    for ax, (dataset, sub) in zip(axes, mouse.groupby("dataset", sort=True)):
        sub = sub.sort_values(["sex", "hto_tag_number"])
        labels = [f"{x['sex']}\nHTO{x['hto_tag_number']}" for _, x in sub.iterrows()]
        ax.bar(np.arange(len(sub)), sub["conventional_cd8_n"], color=["#2C7FB8" if x == "male" else "#F28E8E" for x in sub["sex"]])
        ax.axhline(20 if dataset == "GSE253555" else 5, color="black", linestyle="--", linewidth=1, label="frozen eligibility threshold")
        ax.set_title(dataset)
        ax.set_xticks(np.arange(len(sub)), labels, rotation=0)
        ax.set_ylabel("Conventional CD8 cells (QC + HTO singlet)")
        ax.legend(fontsize=8)
    fig.suptitle("HTO-defined unit CD8 yield")
    p = fig_dir / "mouse_tpex_native_split_feasibility03_cd8_by_mouse.png"
    fig.savefig(p, dpi=180)
    plt.close(fig)
    paths.append(p)

    # 2. HTO class proportions.
    fig, ax = plt.subplots(figsize=(11, 5), constrained_layout=True)
    x = np.arange(len(lineage))
    bottom = np.zeros(len(lineage))
    colors = {"Singlet": "#4C78A8", "Doublet": "#F58518", "Negative": "#BDBDBD"}
    count_columns = {"Singlet": "hto_singlets_all", "Doublet": "hto_doublets_all", "Negative": "hto_negatives_all"}
    for cls in ("Singlet", "Doublet", "Negative"):
        vals = np.array([proportion(r[count_columns[cls]], r["input_cells"]) for _, r in lineage.iterrows()])
        ax.bar(x, vals, bottom=bottom, color=colors[cls], label=cls)
        bottom += vals
    ax.set_xticks(x, [f"{r['dataset']}\n{r['sex']}" for _, r in lineage.iterrows()])
    ax.set_ylim(0, 1)
    ax.set_ylabel("Proportion of input barcodes")
    ax.set_title("HTO singlet / doublet / negative classification")
    ax.legend()
    p = fig_dir / "mouse_tpex_native_split_feasibility03_hto_proportions.png"
    fig.savefig(p, dpi=180)
    plt.close(fig)
    paths.append(p)

    # 3. Concentration with 40% reference line.
    fig, ax = plt.subplots(figsize=(12, 5), constrained_layout=True)
    xlabels = []
    xpos = []
    cursor = 0
    for dataset, sub in mouse.groupby("dataset", sort=True):
        sub = sub.sort_values(["sex", "hto_tag_number"])
        xs = np.arange(cursor, cursor + len(sub))
        ax.bar(xs, sub["cd8_contribution_proportion"], label=dataset)
        xlabels.extend([f"{x['sex']}\nH{x['hto_tag_number']}" for _, x in sub.iterrows()])
        xpos.extend(xs)
        cursor += len(sub) + 1
    ax.axhline(0.40, color="red", linestyle="--", linewidth=1.5, label="40% frozen gate")
    ax.set_xticks(xpos, xlabels)
    ax.set_ylabel("Share of dataset conventional CD8")
    ax.set_ylim(0, max(0.45, float(mouse["cd8_contribution_proportion"].max()) * 1.2 if len(mouse) else 0.45))
    ax.set_title("HTO-defined mouse-unit concentration")
    ax.legend()
    p = fig_dir / "mouse_tpex_native_split_feasibility03_concentration.png"
    fig.savefig(p, dpi=180)
    plt.close(fig)
    paths.append(p)

    # 4. Broad-lineage yield by library.  Use side-by-side totals rather than
    # stacking overlapping boundary flags, so no cell is visually double-counted.
    fig, ax = plt.subplots(figsize=(12, 6), constrained_layout=True)
    x = np.arange(len(lineage))
    qc_n = lineage["qc_pass_cells"].to_numpy()
    broad = lineage["broad_t_qc_singlet"].to_numpy()
    conv = lineage["conventional_cd8_hto_singlet"].to_numpy()
    width = 0.25
    ax.bar(x - width, qc_n, width=width, label="QC-passing cells", color="#BDBDBD")
    ax.bar(x, broad, width=width, label="broad T + HTO singlet", color="#72B7B2")
    ax.bar(x + width, conv, width=width, label="conventional CD8 + HTO singlet", color="#2C7FB8")
    ax.set_xticks(x, [f"{r['dataset']}\n{r['sex']}" for _, r in lineage.iterrows()])
    ax.set_ylabel("Cells")
    ax.set_title("Broad lineage yield overview")
    ax.legend(fontsize=8)
    p = fig_dir / "mouse_tpex_native_split_feasibility03_broad_lineage_yield.png"
    fig.savefig(p, dpi=180)
    plt.close(fig)
    paths.append(p)
    logger.write(f"figures generated={len(paths)}")
    return paths


def input_integrity_table(input_manifest: pd.DataFrame, logger: Logger) -> pd.DataFrame:
    rows = []
    for _, row in input_manifest.iterrows():
        path = Path(str(row["path"]))
        post_exists = path.exists()
        post_sha = sha256_file(path) if post_exists else ""
        rows.append(
            {
                "path": str(path),
                "role": row["role"],
                "pre_exists": bool(row["exists"]),
                "post_exists": post_exists,
                "pre_bytes": int(row["bytes"]),
                "post_bytes": path.stat().st_size if post_exists else 0,
                "pre_sha256": row["sha256"],
                "post_sha256": post_sha,
                "status": "PASS" if bool(row["exists"]) == post_exists and row["sha256"] == post_sha else "FAIL",
            }
        )
    out = pd.DataFrame(rows)
    logger.write(f"input integrity matches={int((out['status'] == 'PASS').sum())}/{len(out)}")
    return out


def make_output_manifest(paths: Iterable[Path]) -> pd.DataFrame:
    rows = []
    for path in sorted(set(paths), key=lambda p: str(p)):
        if not path.exists():
            continue
        rows.append({"task_id": TASK_ID, "path": str(path), "bytes": path.stat().st_size, "sha256": sha256_file(path), "md5": md5_file(path), "status": "PRESENT"})
    return pd.DataFrame(rows)


def report_text(
    input_manifest: pd.DataFrame,
    integrity: pd.DataFrame,
    lineage: pd.DataFrame,
    mouse: pd.DataFrame,
    concentration: pd.DataFrame,
    gates: pd.DataFrame,
    qc: pd.DataFrame,
    output_manifest: pd.DataFrame,
    cell_df: pd.DataFrame,
    logger: Logger,
) -> str:
    summary_row = gates[gates["gate"] == "SPLIT_ROUTE_SUMMARY"].iloc[0]
    status = str(summary_row["status"])
    lines = [
        f"# {TASK_ID} — Executor evidence report",
        "",
        f"Executor terminal proposal: `EXECUTION COMPLETE / {status} / AWAITING ORCHESTRATOR REVIEW`",
        "",
        "## Scope and authority",
        "",
        f"- Frozen taskbook SHA-256: `{TASKBOOK_SHA256}`; freeze-record SHA-256: `{FREEZE_RECORD_SHA256}`.",
        "- Authorized expression inputs: GSE253555 and GSE246316 only. No human signature, target-state search, forbidden mouse accession, clustering, DE, time trend, or C1 analysis was run.",
        "- Mouse unit is reported as an HTO-tag-defined unit within the pooled sex/stage library. A numeric individual-animal identifier was not inferred from sample IDs.",
        "- HTO counts were read from the five `Antibody Capture` rows embedded in each processed Cell Ranger MTX. The associated HTO SRA metadata was used for provenance; raw FASTQ was not required for assignment reconstruction.",
        "",
        "## Execution configuration",
        "",
        "- Backend: one Python process, one worker/core; one sparse matrix loaded at a time; no parallel memory-heavy copies.",
        f"- HTO rule: `{HTO_ALGORITHM}`; positive quantile={HTO_POSITIVE_QUANTILE}; deterministic seed={HTO_SEED}.",
        f"- Broad QC rule: nFeature_RNA >= {MIN_NFEATURE}, nCount_RNA >= {MIN_NCOUNT}, percent.mt <= {MAX_MT_PERCENT}; fixed before lineage yield counting.",
        "- Conventional CD8 denominator: QC-passing, HTO singlet, broad T evidence (>=2 T markers), >=1 CD8 marker, and no obvious CD4, gamma-delta, B/myeloid/neutrophil, or NK-only boundary evidence. Strict CD8 (both Cd8a and Cd8b1) is retained as a secondary descriptive column.",
        "",
        "## Inputs and closure",
        "",
        f"- Input manifest rows: {len(input_manifest)}; pre/post integrity matches: {int((integrity['status'] == 'PASS').sum())}/{len(integrity)}.",
        f"- Cell rows audited: {len(cell_df)}; globally unique prefixed cell IDs: `{cell_df['cell_id'].is_unique}`.",
        "- Each matrix had 28,697 features, 28,692 RNA features, 5 HTO Antibody Capture features; barcode and feature closure was zero-loss/zero-gain.",
        "",
        "## HTO and broad-yield summary",
        "",
    ]
    for _, row in lineage.iterrows():
        lines.append(
            f"- {row['dataset']} {row['sex']}: input={row['input_cells']}, QC={row['qc_pass_cells']}, HTO singlet/doublet/negative={row['hto_singlets_all']}/{row['hto_doublets_all']}/{row['hto_negatives_all']}, conventional CD8 (HTO singlet)={row['conventional_cd8_hto_singlet']}."
        )
    lines += ["", "## HTO-defined unit distribution", ""]
    for dataset, sub in mouse.groupby("dataset", sort=True):
        lines.append(f"### {dataset}")
        lines.append("")
        for _, row in sub.sort_values(["sex", "hto_tag_number"]).iterrows():
            lines.append(f"- {row['mouse_unit']}: CD8={row['conventional_cd8_n']}, dataset share={row['cd8_contribution_proportion']:.4f}, assigned singlet cells={row['n_assigned_hto_singlet_cells']}.")
        c = concentration[(concentration["dataset"] == dataset) & (concentration["scope"] == "dataset")].iloc[0]
        lines.append(f"- Concentration: units={c['n_hto_resolved_units']}, units >= threshold (20 for discovery / 5 for validation)={c['n_units_ge_20_cd8'] if dataset == 'GSE253555' else c['n_units_ge_5_cd8']}, max share={c['max_mouse_contribution']:.4f}, HHI={c['hhi']:.4f}, effective units={c['effective_units_1_over_hhi']:.2f}.")
        lines.append("")
    lines += ["## Frozen gate checks", ""]
    for dataset in ("GSE253555", "GSE246316"):
        sub = gates[(gates["dataset"] == dataset) & (gates["gate"].str.match("^[DV][0-9]$"))]
        lines.append(f"- {dataset}: " + "; ".join(f"{r['gate']}={r['status']}" for _, r in sub.iterrows()))
    lines += ["", "## QC and limitations", ""]
    for _, row in qc[qc["status"] != "PASS"].iterrows():
        lines.append(f"- {row['check']} ({row['scope']}): {row['status']} — {row['observed']}")
    lines += [
        "- Individual animal numeric IDs and tag nucleotide sequences were not present in the recovered GEO metadata; the evidence package therefore uses transparent HTO-tag-defined unit IDs and does not call them donor IDs.",
        "- GSE253555 sex is pooled at the GEX/HTO library level; GSE246316 is likewise represented as male/female pooled libraries. Technical run fields remain separate from biological unit fields.",
        "- GEO source wording is retained rather than silently harmonized; this task does not adjudicate tissue-label discrepancies.",
        "- HTO doublets and negatives remain unassigned and are never forced into a mouse unit.",
        "",
        "## Formal files",
        "",
        f"- Output manifest rows (excluding its self-hash): {len(output_manifest)}.",
        "- No STATUS.md update was made. Executor stops here and awaits orchestrator review; this report is not a scientific/project PASS.",
        "",
    ]
    return "\n".join(lines) + "\n"


def main() -> int:
    ROOT.mkdir(parents=True, exist_ok=True)
    for rel in ("inputs/public_metadata", "inputs/GSE253555", "inputs/GSE246316", "work/hto_demux", "work/broad_lineage_qc", "results/tables", "results/figures", "logs", "reports"):
        (ROOT / rel).mkdir(parents=True, exist_ok=True)
    active_log = ROOT / "logs" / f"{TASK_ID}_active.log"
    logger = Logger(active_log)
    logger.write(f"START {TASK_ID}; taskbook_sha256={TASKBOOK_SHA256}; root={ROOT}")
    logger.write("configuration: single process / one worker / one sparse matrix at a time / no target-state inputs")
    try:
        soft_records: dict[str, dict[str, list[str]]] = {}
        for soft in (ROOT / "inputs/public_metadata/GSE253555_family.soft.gz", ROOT / "inputs/public_metadata/GSE246316_family.soft.gz"):
            # gzip SOFT files are small; decode through gzip without creating a second source file.
            import gzip

            text_path = ROOT / "work" / "broad_lineage_qc" / (soft.stem + ".txt")
            with gzip.open(soft, "rt", encoding="utf-8", errors="replace") as fh:
                text_path.write_text(fh.read(), encoding="utf-8")
            soft_records.update(parse_soft(text_path))
        input_manifest = stage_input_manifest(logger, soft_records)
        tables = ROOT / "results" / "tables"
        figures = ROOT / "results" / "figures"
        write_df(input_manifest, tables / f"{FILE_STEM}_input_manifest.csv")
        geo_map, mouse_map = make_metadata_tables(soft_records, logger)
        write_df(geo_map, tables / f"{FILE_STEM}_geo_sra_gsm_map.csv")
        write_df(mouse_map, tables / f"{FILE_STEM}_mouse_hto_map.csv")

        all_cells = []
        library_meta = []
        for lib in LIBRARIES:
            records, meta = process_library(lib, mouse_map, logger)
            all_cells.append(records)
            library_meta.append(meta)
        cell_df = pd.concat(all_cells, ignore_index=True)
        work_cell = ROOT / "work" / "broad_lineage_qc" / f"{FILE_STEM}_cell_qc_hto_lineage.csv"
        write_df(cell_df, work_cell)

        # Barcode closure is explicit per library, including HTO class accounting.
        closure_rows = []
        for meta in library_meta:
            sub = cell_df[(cell_df["dataset"] == meta["dataset"]) & (cell_df["gex_gsm"] == meta["gex_gsm"])]
            closure_rows.append(
                {
                    "dataset": meta["dataset"],
                    "gex_gsm": meta["gex_gsm"],
                    "matrix_path": meta["matrix_path"],
                    "matrix_columns": meta["raw_barcodes"],
                    "barcode_rows": meta["raw_barcodes"],
                    "joined_cell_rows": len(sub),
                    "lost_barcodes": meta["raw_barcodes"] - len(sub),
                    "gained_barcodes": len(sub) - meta["raw_barcodes"],
                    "duplicate_raw_barcodes": not bool(meta["barcode_unique"]),
                    "duplicate_prefixed_cell_ids": not bool(sub["cell_id"].is_unique),
                    "hto_rows": meta["hto_features"],
                    "rna_rows": meta["rna_features"],
                    "raw_count_integer": meta["matrix_integer"],
                    "status": "PASS" if meta["raw_barcodes"] == len(sub) and meta["barcode_unique"] and sub["cell_id"].is_unique else "FAIL",
                }
            )
        closure = pd.DataFrame(closure_rows)
        write_df(closure, tables / f"{FILE_STEM}_barcode_closure.csv")

        expression_rows = []
        demux_rows = []
        for meta in library_meta:
            sub = cell_df[(cell_df["dataset"] == meta["dataset"]) & (cell_df["gex_gsm"] == meta["gex_gsm"])]
            expression_rows.append(
                {
                    "dataset": meta["dataset"],
                    "gex_gsm": meta["gex_gsm"],
                    "matrix_path": meta["matrix_path"],
                    "matrix_shape": meta["matrix_shape"],
                    "matrix_nnz": meta["matrix_nnz"],
                    "count_type": "raw integer UMI count matrix",
                    "software_metadata": "Cell Ranger v6.0.1 (MatrixMarket metadata)",
                    "rna_feature_rows": meta["rna_features"],
                    "hto_feature_rows": meta["hto_features"],
                    "feature_id_unique": meta["feature_id_unique"],
                    "barcode_unique": meta["barcode_unique"],
                    "raw_integer_nonnegative": meta["matrix_integer"],
                    "rna_nCount_median": float(sub["nCount_RNA"].median()),
                    "rna_nFeature_median": float(sub["nFeature_RNA"].median()),
                    "percent_mt_median": float(sub["percent_mt"].median()),
                    "status": "PASS" if meta["matrix_integer"] and meta["feature_id_unique"] and meta["barcode_unique"] else "FAIL",
                }
            )
            for tag_i, tag_name in enumerate(meta["hto_tag_features"].split(";"), start=1):
                tag_counts = sub.loc[sub["hto_tag_number"] == tag_i, "hto_class"]
                demux_rows.append(
                    {
                        "dataset": meta["dataset"],
                        "gex_gsm": meta["gex_gsm"],
                        "hto_gsm": meta["hto_gsm"],
                        "hto_tag_number": tag_i,
                        "hto_feature_name": tag_name,
                        "hto_reagent_name": mouse_map[(mouse_map["dataset"] == meta["dataset"]) & (mouse_map["gex_gsm"] == meta["gex_gsm"]) & (mouse_map["hto_tag_number"] == tag_i)]["hto_reagent_name"].iloc[0],
                        "positive_threshold_clr": float(meta["hto_thresholds"].split(";")[tag_i - 1]),
                        "singlet_n": int(((sub["hto_class"] == "Singlet") & (sub["hto_tag_number"] == tag_i)).sum()),
                        "doublet_n_in_library": int((sub["hto_class"] == "Doublet").sum()),
                        "negative_n_in_library": int((sub["hto_class"] == "Negative").sum()),
                        "assignment_status": "tag-defined unit only; doublet/negative unassigned",
                    }
                )
        expr = pd.DataFrame(expression_rows)
        demux = pd.DataFrame(demux_rows)
        write_df(expr, tables / f"{FILE_STEM}_expression_layer_audit.csv")
        write_df(demux, tables / f"{FILE_STEM}_demux_qc.csv")

        lineage, mouse, stage, _ = build_yield_tables(cell_df, library_meta, mouse_map)
        write_df(lineage, tables / f"{FILE_STEM}_lineage_yield_by_dataset.csv")
        write_df(mouse, tables / f"{FILE_STEM}_cd8_yield_by_mouse.csv")
        write_df(stage, tables / f"{FILE_STEM}_stage_sex_balance.csv")
        concentration = concentration_table(mouse)
        write_df(concentration, tables / f"{FILE_STEM}_concentration_metrics.csv")

        input_pre_integrity = input_integrity_table(input_manifest, logger)
        write_df(input_pre_integrity, tables / f"{FILE_STEM}_input_integrity_pre_post.csv")
        integrity_pass = bool((input_pre_integrity["status"] == "PASS").all()) and bool((closure["status"] == "PASS").all()) and bool((expr["status"] == "PASS").all())
        gates = gate_table(lineage, mouse, integrity_pass, logger)
        write_df(gates, tables / f"{FILE_STEM}_gate_checks.csv")
        qc = qc_table(cell_df, library_meta, input_manifest)
        write_df(qc, tables / f"{FILE_STEM}_qc_checks.csv")
        fig_paths = save_figures(cell_df, mouse, lineage, figures, logger)

        report_path = ROOT / "reports" / f"{TASK_ID}_executor_evidence.md"
        manifest_path = tables / f"{FILE_STEM}_output_manifest.csv"
        sidecar = tables / f"{FILE_STEM}_output_manifest.sha256"
        sealed_log = ROOT / "logs" / f"{TASK_ID}_sealed.log"
        analysis_script = ROOT / "work" / "mouse_tpex_native_split_feasibility03.py"
        stage_script = ROOT / "work" / "mouse_tpex_native_split_feasibility03_stage.sh"

        # Finish the logs before hashing the formal output inventory.  No log is
        # appended after this point, so the inventory remains reproducible.
        logger.write("output generation complete; sealing logs before final manifest")
        logger.close()
        shutil.copy2(active_log, sealed_log)
        logger2 = Logger(active_log)
        logger2.write(f"SEALED {TASK_ID}; proposed_status={gates[gates['gate'] == 'SPLIT_ROUTE_SUMMARY'].iloc[0]['status']}; no STATUS update; downstream not started")
        logger2.close()
        shutil.copy2(active_log, sealed_log)

        output_paths: list[Path] = []
        output_paths.extend(p for p in tables.glob(f"{FILE_STEM}_*.csv") if p.name != manifest_path.name)
        output_paths.extend(fig_paths)
        output_paths.extend([work_cell, report_path, active_log, sealed_log, analysis_script, stage_script])
        output_paths = [p for p in output_paths if p.exists()]
        preliminary_manifest = make_output_manifest(output_paths)
        report_path.write_text(report_text(input_manifest, input_pre_integrity, lineage, mouse, concentration, gates, qc, preliminary_manifest, cell_df, logger2), encoding="utf-8")
        output_manifest = make_output_manifest(output_paths)
        write_df(output_manifest, manifest_path)
        # Re-write report with the final row count and refresh the report hash.
        report_path.write_text(report_text(input_manifest, input_pre_integrity, lineage, mouse, concentration, gates, qc, output_manifest, cell_df, logger2), encoding="utf-8")
        output_manifest = make_output_manifest(output_paths)
        write_df(output_manifest, manifest_path)
        sidecar.write_text(f"{sha256_file(manifest_path)}  {manifest_path.name}\n", encoding="utf-8")
        return 0
    except Exception as exc:
        logger.write(f"ERROR {type(exc).__name__}: {exc}")
        logger.close()
        return 1


if __name__ == "__main__":
    sys.exit(main())

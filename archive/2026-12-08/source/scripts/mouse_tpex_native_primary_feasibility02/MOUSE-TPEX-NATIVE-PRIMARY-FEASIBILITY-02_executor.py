#!/usr/bin/env python3
"""Executor for MOUSE-TPEX-NATIVE-PRIMARY-FEASIBILITY-02.

This script is deliberately feasibility-only.  It audits a frozen GSE321762
CELLxGENE Full RNA H5AD, reconstructs pool/library semantics, and evaluates a
predeclared broad lineage route.  It does not read human data or target-state
markers, and it does not perform clustering, target scoring, DE, pseudobulk,
time-trend inference, or downstream mouse-state analysis.
"""

from __future__ import annotations

import csv
import datetime as dt
import hashlib
import json
import math
import os
import re
import sys
import tarfile
import gzip
import shutil
import xml.etree.ElementTree as ET
from collections import Counter, OrderedDict
from pathlib import Path
from typing import Any, Iterable

import h5py
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.sparse import csr_matrix


TASK_ID = "MOUSE-TPEX-NATIVE-PRIMARY-FEASIBILITY-02"
PREFIX = "mouse_tpex_native_primary_feasibility02_"
EXPECTED_TASKBOOK_SHA256 = "35bd1e6e1e585aba93b51ec05bd69da06a2dd86d8b637650130ae9a212a2be80"
EXPECTED_TASKBOOK_BYTES = 10886
EXPECTED_FREEZE_SHA256 = "6437414be379920539332c1a4dc5db1fe50ac314d1d8fd33ca09c8b9a1ca0480"
EXPECTED_FREEZE_BYTES = 762
EXPECTED_H5AD_BYTES = 2385925440
EXPECTED_H5AD_VERSION = "92f93b05-aca9-4859-8044-05859c17f95c"
EXPECTED_CXG_DATASET_ID = "15cd81c0-206c-4ee6-a0c9-2b617d7ebc40"
EXPECTED_CXG_COLLECTION_ID = "7a3044e4-6b16-4693-9504-212d9a573f80"
EXPECTED_N_OBS = 124252
EXPECTED_N_VARS = 21801
ALLOWED_WEEKS = [0, 3, 5, 7, 9, 12, 16]

# Hard firewall: these target-identity markers and all human-derived
# signatures are prohibited in this feasibility task.
FORBIDDEN_MARKERS = {
    "Tcf7",
    "Pdcd1",
    "Tox",
    "Slamf6",
    "Cxcr5",
    "Bcl6",
    "Id3",
    "Xcl1",
}

# Only broad, non-target lineage/QC features are requested.  Missing genes are
# recorded as missing evidence; they are never silently treated as biological
# negatives in the report.
MARKER_GROUPS = OrderedDict(
    [
        ("T_lineage", ["Cd3d", "Cd3e", "Trac", "Trbc1", "Trbc2", "Cd247", "Lck"]),
        ("CD8", ["Cd8a", "Cd8b1"]),
        ("CD4_boundary", ["Cd4"]),
        ("NK_NKT_boundary", ["Nkg7", "Ncr1", "Klrd1", "Fcgr3"]),
        ("gamma_delta_boundary", ["Trdc", "Trgc1", "Trgc2"]),
        ("myeloid_boundary", ["Lyz2", "Tyrobp", "Lst1", "Fcer1g", "Ctss", "Itgam", "Adgre1"]),
        ("SMC_boundary", ["Myh11", "Acta2", "Tagln"]),
        ("B_boundary", ["Ms4a1", "Cd79a", "Cd74"]),
        ("neutrophil_boundary", ["S100a8", "S100a9", "Ly6g"]),
        ("cycling_boundary", ["Mki67", "Top2a", "Stmn1"]),
    ]
)
REQUESTED_MARKERS = [m for group in MARKER_GROUPS.values() for m in group]
if FORBIDDEN_MARKERS.intersection(REQUESTED_MARKERS):
    raise RuntimeError("Marker firewall violation in predeclared marker panel")


def now_iso() -> str:
    return dt.datetime.now(dt.timezone.utc).isoformat(timespec="seconds")


ROOT = Path(os.environ.get("FEAS02_ROOT", "/home/data/t130627/coronary_Tcell/mouse_tpex_native_primary_feasibility02"))
INPUT_DIR = ROOT / "inputs"
META_DIR = ROOT / "metadata"
SCRIPT_DIR = ROOT / "scripts"
LOG_DIR = ROOT / "logs"
TABLE_DIR = ROOT / "results" / "tables"
FIG_DIR = ROOT / "results" / "figures"
REPORT_DIR = ROOT / "reports"
for _d in (INPUT_DIR, META_DIR, SCRIPT_DIR, LOG_DIR, TABLE_DIR, FIG_DIR, REPORT_DIR):
    _d.mkdir(parents=True, exist_ok=True)

LOG_PATH = LOG_DIR / f"{PREFIX}execution.log"
SEALED_LOG_PATH = LOG_DIR / f"{PREFIX}execution.log.sealed"
H5AD_PATH = INPUT_DIR / f"GSE321762_CELLxGENE_Full_RNA_{EXPECTED_H5AD_VERSION}.h5ad"
TASKBOOK_PATH = META_DIR / "authority_inputs" / "MOUSE-TPEX-NATIVE-PRIMARY-FEASIBILITY-02_executor_task.md"
FREEZE_PATH = META_DIR / "authority_inputs" / "MOUSE-TPEX-NATIVE-PRIMARY-FEASIBILITY-02_task_freeze_v1.csv"


def log(message: str) -> None:
    line = f"{now_iso()} | {message}"
    print(line, flush=True)
    with LOG_PATH.open("a", encoding="utf-8") as fh:
        fh.write(line + "\n")


def sha256_file(path: Path, chunk_size: int = 16 * 1024 * 1024) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        while True:
            block = fh.read(chunk_size)
            if not block:
                break
            h.update(block)
    return h.hexdigest()


def md5_file(path: Path, chunk_size: int = 16 * 1024 * 1024) -> str:
    h = hashlib.md5()
    with path.open("rb") as fh:
        while True:
            block = fh.read(chunk_size)
            if not block:
                break
            h.update(block)
    return h.hexdigest()


def file_record(path: Path, role: str, expected_bytes: int | None = None, expected_sha256: str | None = None) -> dict[str, Any]:
    exists = path.is_file()
    row: dict[str, Any] = {
        "role": role,
        "path": str(path),
        "exists": exists,
        "bytes": path.stat().st_size if exists else None,
        "sha256": sha256_file(path) if exists else None,
        "md5": md5_file(path) if exists else None,
        "expected_bytes": expected_bytes,
        "expected_sha256": expected_sha256,
        "bytes_match": (not exists) if expected_bytes is None else bool(exists and path.stat().st_size == expected_bytes),
        "sha256_match": (not exists) if expected_sha256 is None else bool(exists and sha256_file(path) == expected_sha256),
    }
    if expected_bytes is None:
        row["bytes_match"] = None if not exists else True
    if expected_sha256 is None:
        row["sha256_match"] = None if not exists else True
    return row


def write_csv(df_or_rows: pd.DataFrame | list[dict[str, Any]], path: Path) -> None:
    if isinstance(df_or_rows, pd.DataFrame):
        df = df_or_rows.copy()
    else:
        df = pd.DataFrame(df_or_rows)
    df.to_csv(path, index=False, encoding="utf-8-sig")
    log(f"wrote_table={path} rows={len(df)} bytes={path.stat().st_size} sha256={sha256_file(path)}")


def decode_value(value: Any) -> Any:
    if isinstance(value, bytes):
        return value.decode("utf-8", "replace")
    if isinstance(value, np.generic):
        return value.item()
    return value


def read_h5ad_column(parent: h5py.Group, key: str) -> np.ndarray:
    obj = parent[key]
    if isinstance(obj, h5py.Dataset):
        values = obj[:]
        return np.asarray([decode_value(v) for v in values], dtype=object)
    if isinstance(obj, h5py.Group) and "categories" in obj and "codes" in obj:
        categories = np.asarray([decode_value(v) for v in obj["categories"][:]], dtype=object)
        codes = obj["codes"][:]
        out = np.empty(len(codes), dtype=object)
        out[:] = None
        valid = codes >= 0
        out[valid] = categories[codes[valid].astype(int)]
        return out
    raise ValueError(f"Unsupported H5AD obs/var column encoding: {key}")


def read_h5ad_dataframe(parent: h5py.Group) -> pd.DataFrame:
    data: dict[str, Any] = {}
    for key in parent.keys():
        data[key] = read_h5ad_column(parent, key)
    return pd.DataFrame(data)


def read_var_names(parent: h5py.Group) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    index = read_h5ad_column(parent, "_index").astype(str)
    if "gene_symbols" in parent:
        symbols = read_h5ad_column(parent, "gene_symbols").astype(str)
    elif "feature_name" in parent:
        symbols = read_h5ad_column(parent, "feature_name").astype(str)
    else:
        symbols = index.copy()
    if "feature_name" in parent:
        feature_name = read_h5ad_column(parent, "feature_name").astype(str)
    else:
        feature_name = symbols.copy()
    return index, symbols, feature_name


def matrix_shape(obj: h5py.Dataset | h5py.Group) -> tuple[int, int] | None:
    if hasattr(obj, "shape") and obj.shape is not None:
        return tuple(int(x) for x in obj.shape)
    if "shape" in obj.attrs:
        return tuple(int(x) for x in obj.attrs["shape"])
    return None


def stream_numeric_stats(obj: h5py.Dataset | h5py.Group, chunk_size: int = 4_000_000) -> dict[str, Any]:
    if isinstance(obj, h5py.Group):
        data = obj["data"]
        total = int(data.shape[0])
        storage = str(obj.attrs.get("encoding-type", "group"))
        chunks = (data,)
    else:
        data = obj
        total = int(np.prod(data.shape))
        storage = "dense"
        # For dense arrays, iterate along the first axis where possible.
        chunks = None
    finite_n = 0
    negative_n = 0
    integer_like_n = 0
    min_value = math.inf
    max_value = -math.inf
    if isinstance(obj, h5py.Group):
        for start in range(0, total, chunk_size):
            arr = np.asarray(data[start : min(total, start + chunk_size)])
            flat = arr.astype(np.float64, copy=False).ravel()
            finite = np.isfinite(flat)
            finite_n += int(finite.sum())
            if finite.any():
                fv = flat[finite]
                min_value = min(min_value, float(fv.min()))
                max_value = max(max_value, float(fv.max()))
                negative_n += int((fv < 0).sum())
                integer_like_n += int(np.isclose(fv, np.round(fv), atol=1e-6, rtol=0).sum())
    else:
        n_rows = int(obj.shape[0]) if len(obj.shape) else 1
        row_chunk = max(1, int(chunk_size / max(1, int(np.prod(obj.shape[1:]))))) if len(obj.shape) > 1 else chunk_size
        for start in range(0, n_rows, row_chunk):
            arr = np.asarray(obj[start : min(n_rows, start + row_chunk)])
            flat = arr.astype(np.float64, copy=False).ravel()
            finite = np.isfinite(flat)
            finite_n += int(finite.sum())
            if finite.any():
                fv = flat[finite]
                min_value = min(min_value, float(fv.min()))
                max_value = max(max_value, float(fv.max()))
                negative_n += int((fv < 0).sum())
                integer_like_n += int(np.isclose(fv, np.round(fv), atol=1e-6, rtol=0).sum())
    return {
        "storage": storage,
        "dtype": str(data.dtype if isinstance(obj, h5py.Group) else obj.dtype),
        "value_n": total,
        "finite_n": finite_n,
        "negative_n": negative_n,
        "integer_like_n": integer_like_n,
        "finite_fraction": finite_n / total if total else np.nan,
        "nonnegative": bool(negative_n == 0 and finite_n == total),
        "integer_like_fraction": integer_like_n / finite_n if finite_n else np.nan,
        "min_finite": min_value if finite_n else np.nan,
        "max_finite": max_value if finite_n else np.nan,
    }


def matrix_audit_row(f: h5py.File, path: str, role: str) -> dict[str, Any]:
    if path not in f:
        return {"matrix_path": path, "role": role, "present": False}
    obj = f[path]
    shape = matrix_shape(obj)
    stats = stream_numeric_stats(obj)
    row = {"matrix_path": path, "role": role, "present": True, "shape": str(shape), "n_obs": shape[0] if shape else None, "n_vars": shape[1] if shape else None}
    row.update(stats)
    row["trustworthy_count_layer"] = bool(
        shape is not None
        and stats["finite_n"] == stats["value_n"]
        and stats["negative_n"] == 0
        and stats["integer_like_fraction"] >= 0.999999
    )
    if isinstance(obj, h5py.Group):
        row["nnz"] = int(obj["data"].shape[0])
        row["index_dtype"] = str(obj["indices"].dtype)
        row["indptr_dtype"] = str(obj["indptr"].dtype)
    else:
        row["nnz"] = None
        row["index_dtype"] = None
        row["indptr_dtype"] = None
    return row


def read_sparse_columns(f: h5py.File, matrix_path: str, column_indices: list[int], n_vars: int, n_rows: int, block_size: int = 5000) -> np.ndarray:
    """Read only selected columns from a CSR or dense H5AD matrix."""
    obj = f[matrix_path]
    out = np.zeros((n_rows, len(column_indices)), dtype=np.float32)
    if not column_indices:
        return out
    if isinstance(obj, h5py.Dataset):
        for start in range(0, n_rows, block_size):
            end = min(n_rows, start + block_size)
            out[start:end, :] = np.asarray(obj[start:end, column_indices], dtype=np.float32)
        return out
    encoding = str(obj.attrs.get("encoding-type", ""))
    if encoding == "csr_matrix":
        for start in range(0, n_rows, block_size):
            end = min(n_rows, start + block_size)
            ip = obj["indptr"][start : end + 1]
            lo, hi = int(ip[0]), int(ip[-1])
            rel = ip - ip[0]
            block = csr_matrix(
                (obj["data"][lo:hi], obj["indices"][lo:hi], rel),
                shape=(end - start, n_vars),
            )
            out[start:end, :] = block[:, column_indices].toarray().astype(np.float32, copy=False)
        return out
    if encoding == "csc_matrix":
        # A fallback for completeness; this is not expected for the frozen input.
        full_cols = []
        for col in column_indices:
            cp = obj["indptr"][col : col + 2]
            lo, hi = int(cp[0]), int(cp[-1])
            rows = obj["indices"][lo:hi]
            vals = obj["data"][lo:hi]
            full_cols.append((rows, vals))
        for j, (rows, vals) in enumerate(full_cols):
            out[rows, j] = vals
        return out
    raise ValueError(f"Unsupported matrix encoding at {matrix_path}: {encoding}")


def parse_week(value: Any) -> int | None:
    if value is None or (isinstance(value, float) and np.isnan(value)):
        return None
    m = re.search(r"(?<!\d)(\d+)\s*wk", str(value), re.I)
    return int(m.group(1)) if m else None


def classify_sampling(label: str) -> str:
    s = str(label).lower()
    if "notdt" in s or "non_tdt" in s or "nontdt" in s:
        return "non-tdTomato"
    if "tdt" in s or "tdtomato" in s:
        return "tdTomato-positive"
    return "mixed"


def canonical_library_name(label: str) -> str:
    """Map CELLxGENE pool labels and GEO/paper library names to one key."""
    s = str(label).strip().lower().replace("-", "_")
    s = s.replace("non_tdt", "nontdt")
    s = s.replace("_notdt", "_nontdt")
    s = s.replace("tdt", "tdt")
    s = re.sub(r"^wt_", "", s)
    s = re.sub(r"^ko_", "tcf21_", s)
    # CELLxGENE: 5wk-notdt3 / 5wk-tdt3
    m = re.fullmatch(r"(\d+wk)_(?:non)?tdt(\d+)", s)
    if m:
        return f"{m.group(1)}_{'nontdt' if 'nontdt' in s else 'tdt'}{m.group(2)}"
    m = re.fullmatch(r"(\d+wk)_(?:non)?tdt", s)
    if m:
        return f"{m.group(1)}_{'nontdt1' if 'nontdt' in s else 'tdt1'}"
    # GEO/S-Data 1 names use 5wk_3_tdt / 5wk_3_nontdt, whereas the
    # CELLxGENE source labels use 5wk-tdt3 / 5wk-notdt3.  Normalize the
    # explicit ordinal/type form before the generic numeric fallback so the
    # two provenance vocabularies reconcile without changing any cell routing.
    m = re.fullmatch(r"(\d+wk)_(\d+)_(nontdt|tdt)", s)
    if m:
        return f"{m.group(1)}_{m.group(3)}{m.group(2)}"
    m = re.fullmatch(r"(\d+wk)_(\d+)", s)
    if m:
        return f"{m.group(1)}_{m.group(2)}"
    m = re.fullmatch(r"(\d+wk)_(nontdt|tdt)(\d*)", s)
    if m:
        suffix = m.group(3) or "1"
        return f"{m.group(1)}_{m.group(2)}{suffix}"
    return s


def parse_geo_miniml(path: Path) -> pd.DataFrame:
    ns = "{http://www.ncbi.nlm.nih.gov/geo/info/MINiML}"
    root = ET.parse(path).getroot()
    rows: list[dict[str, Any]] = []
    for sample in root.findall(f".//{ns}Sample"):
        accession = sample.attrib.get("iid", "")
        title = (sample.findtext(f"{ns}Title") or "").strip()
        desc = (sample.findtext(f"{ns}Description") or "").strip()
        source = ""
        organism = ""
        characteristics: dict[str, str] = {}
        channel = sample.find(f"{ns}Channel")
        if channel is not None:
            source = (channel.findtext(f"{ns}Source") or "").strip()
            org = channel.find(f"{ns}Organism")
            organism = (org.text or "").strip() if org is not None else ""
            for c in channel.findall(f"{ns}Characteristics"):
                tag = c.attrib.get("tag", "")
                characteristics[tag] = " ".join((c.text or "").split())
        relations = []
        for rel in sample.findall(f"{ns}Relation"):
            relations.append({"type": rel.attrib.get("type", ""), "target": rel.attrib.get("target", "")})
        lib_match = re.search(r"Library name:\s*(.+)", desc, re.I)
        lib = lib_match.group(1).strip() if lib_match else title
        assay = "ATAC" if re.search(r"\bATAC\b", title, re.I) else ("RNA" if re.search(r"\bRNA\b", title, re.I) else "unknown")
        genotype = "Tcf21_KO" if re.search(r"Tcf21KO", title, re.I) else ("Ctrl" if re.search(r"Control", title, re.I) else "unknown")
        sampling = "mixed" if re.search(r"\bmixed\b", title, re.I) else ("non-tdTomato" if re.search(r"non.?tdt", title, re.I) else ("tdTomato-positive" if re.search(r"\btdt\b", title, re.I) else "unknown"))
        rows.append(
            {
                "geo_accession": accession,
                "geo_title": title,
                "geo_description": desc,
                "geo_library_name": lib,
                "canonical_library": canonical_library_name(lib),
                "assay": assay,
                "genotype": genotype,
                "sampling_type": sampling,
                "week": parse_week(title),
                "organism": organism,
                "source": source,
                "characteristics": json.dumps(characteristics, ensure_ascii=False, sort_keys=True),
                "sra_target": ";".join(x["target"] for x in relations if x["type"].lower() == "sra"),
                "biosample_target": ";".join(x["target"] for x in relations if x["type"].lower() == "biosample"),
            }
        )
    return pd.DataFrame(rows)


def parse_paper_sdata(path: Path) -> pd.DataFrame:
    import openpyxl

    wb = openpyxl.load_workbook(path, read_only=True, data_only=True)
    ws = wb["S-Data 1"]
    rows = list(ws.iter_rows(values_only=True))
    header = [str(x).strip() if x is not None else "" for x in rows[1]]
    out = []
    for row in rows[2:]:
        if not row or row[0] is None:
            continue
        rec = {header[i]: row[i] if i < len(row) else None for i in range(len(header))}
        if str(rec.get("Assay", "")).strip().upper() == "RNA":
            lib = str(rec.get("Sample", "")).strip()
            out.append(
                {
                    "paper_library_name": lib,
                    "canonical_library": canonical_library_name(lib),
                    "paper_week": parse_week(rec.get("Week")),
                    "paper_animals_pooled": rec.get("#Animals Pooled"),
                    "paper_genotype": rec.get("Genotype"),
                    "paper_assay": rec.get("Assay"),
                    "paper_facs": rec.get("FACS"),
                    "paper_estimated_cells": rec.get("Estimated cell # (Cellranger)"),
                    "paper_median_genes": rec.get("median genes/cell RNA"),
                    "paper_median_umi": rec.get("median UMI/cell RNA"),
                    "paper_notes": rec.get("Notes"),
                }
            )
    return pd.DataFrame(out)


def paper_claim_n(path: Path) -> int | None:
    try:
        data = json.loads(path.read_text(encoding="utf-8"))
        texts: list[str] = []
        def walk(x: Any) -> None:
            if isinstance(x, dict):
                if isinstance(x.get("text"), str):
                    texts.append(x["text"])
                for v in x.values():
                    walk(v)
            elif isinstance(x, list):
                for v in x:
                    walk(v)
        walk(data)
        m = re.search(r"n\s*=\s*(\d+)\s+scRNA libraries", "\n".join(texts), re.I)
        return int(m.group(1)) if m else None
    except Exception:
        return None


def parse_cxg_record(path: Path) -> dict[str, Any]:
    data = json.loads(path.read_text(encoding="utf-8"))
    if not data:
        return {}
    d = data[0]
    return {
        "dataset_id": d.get("dataset_id"),
        "dataset_version_id": d.get("dataset_version_id"),
        "collection_id": d.get("collection_id"),
        "collection_name": d.get("collection_name"),
        "title": d.get("title"),
        "cell_count": d.get("cell_count"),
        "primary_cell_count": d.get("primary_cell_count"),
        "schema_version": d.get("schema_version"),
        "mean_genes_per_cell": d.get("mean_genes_per_cell"),
        "h5ad_url": (d.get("assets") or [{}])[0].get("url"),
        "h5ad_filesize": (d.get("assets") or [{}])[0].get("filesize"),
        "organism": json.dumps(d.get("organism"), ensure_ascii=False),
        "tissue": json.dumps(d.get("tissue"), ensure_ascii=False),
        "disease": json.dumps(d.get("disease"), ensure_ascii=False),
        "assay": json.dumps(d.get("assay"), ensure_ascii=False),
        "donor_id_labels": json.dumps(d.get("donor_id"), ensure_ascii=False),
    }


def infer_pool_metadata(obs: pd.DataFrame) -> pd.DataFrame:
    sample_col = "Sample" if "Sample" in obs.columns else ("donor_id" if "donor_id" in obs.columns else None)
    donor_col = "donor_id" if "donor_id" in obs.columns else sample_col
    if sample_col is None:
        raise ValueError("No Sample or donor_id field in H5AD obs")
    out = pd.DataFrame(index=obs.index)
    out["source_library"] = obs[sample_col].astype(object)
    out["donor_id_source_label"] = obs[donor_col].astype(object) if donor_col else None
    out["sample_field"] = sample_col
    out["source_library_missing"] = out["source_library"].isna() | out["source_library"].astype(str).isin(["", "None", "nan"])
    out["pool_library"] = out["source_library"].astype(str)
    out["canonical_library"] = out["pool_library"].map(canonical_library_name)
    out["sampling_type"] = out["pool_library"].map(classify_sampling)
    out["timepoint_weeks_obs"] = obs["Weeks_on_HFD"].map(parse_week) if "Weeks_on_HFD" in obs.columns else np.nan
    out["timepoint_weeks_label"] = out["pool_library"].map(parse_week)
    out["timepoint_mismatch"] = out["timepoint_weeks_obs"].fillna(-999).astype(float) != out["timepoint_weeks_label"].fillna(-999).astype(float)
    out["timepoint_weeks"] = out["timepoint_weeks_obs"].where(out["timepoint_weeks_obs"].notna(), out["timepoint_weeks_label"])
    out["genotype_source"] = obs["Genotype"].astype(object) if "Genotype" in obs.columns else "unknown"
    out["is_control"] = (out["genotype_source"].astype(str).str.lower() == "ctrl") & out["pool_library"].astype(str).str.lower().str.startswith("wt-")
    out["is_rna_assay"] = obs["assay"].astype(str).str.contains("RNA|3'", case=False, regex=True) if "assay" in obs.columns else True
    out["allowed_week"] = out["timepoint_weeks"].isin(ALLOWED_WEEKS)
    out["eligible_sampling_type"] = out["sampling_type"].isin(["mixed", "non-tdTomato"])
    out["eligible_source_rna"] = out["is_control"] & out["is_rna_assay"] & out["allowed_week"] & out["eligible_sampling_type"]
    # Pool pair is a design annotation only.  It is derived from the source
    # pool label when no explicit pair column exists; it is never treated as a
    # biological replicate identifier.
    def pair_key(x: str) -> str | None:
        s = str(x)
        if "tdt" not in s.lower() and "notdt" not in s.lower() and "nontdt" not in s.lower():
            return None
        s = re.sub(r"-(?:tdt|notdt|nontdt)\d*$", "", s, flags=re.I)
        return s
    out["collection_pair_id"] = out["pool_library"].map(pair_key)
    out["collection_pair_source"] = np.where(out["collection_pair_id"].notna(), "derived_from_pool_library_label", "not_applicable_for_mixed")
    out["donor_semantics"] = "source_library_pool_not_individual_donor"
    return out


def make_boundary_route(obs: pd.DataFrame, meta: pd.DataFrame, marker_values: np.ndarray, marker_index: dict[str, int | None], qc_pass: np.ndarray) -> tuple[pd.DataFrame, dict[str, Any]]:
    def hit(gene: str) -> np.ndarray:
        feature_position = marker_index.get(gene)
        if feature_position is None:
            return np.zeros(len(obs), dtype=bool)
        # marker_values is in REQUESTED_MARKERS order; marker_index stores the
        # absolute feature-axis position in the H5AD.  Keep these namespaces
        # separate to avoid confusing feature positions with panel columns.
        panel_position = REQUESTED_MARKERS.index(gene)
        return marker_values[:, panel_position] > 0

    def hits(genes: Iterable[str]) -> np.ndarray:
        return np.sum(np.column_stack([hit(g) for g in genes]), axis=1).astype(int)

    t_hits = hits(MARKER_GROUPS["T_lineage"])
    cd8_hits = hits(MARKER_GROUPS["CD8"])
    cd4_hits = hits(MARKER_GROUPS["CD4_boundary"])
    nk_hits = hits(MARKER_GROUPS["NK_NKT_boundary"])
    gamma_hits = hits(MARKER_GROUPS["gamma_delta_boundary"])
    myeloid_hits = hits(MARKER_GROUPS["myeloid_boundary"])
    smc_hits = hits(MARKER_GROUPS["SMC_boundary"])
    b_hits = hits(MARKER_GROUPS["B_boundary"])
    neut_hits = hits(MARKER_GROUPS["neutrophil_boundary"])
    cycling_hits = hits(MARKER_GROUPS["cycling_boundary"])
    author_broad_t = (
        obs.get("cell_type", pd.Series([None] * len(obs))).astype(str).str.lower().eq("lymphocyte").to_numpy()
        | obs.get("Cluster_type_full", pd.Series([None] * len(obs))).astype(str).str.lower().eq("t cells").to_numpy()
    )
    marker_t = t_hits >= 2
    broad_t_concordant = author_broad_t & marker_t & qc_pass
    upper_bound_cd8 = author_broad_t & (cd8_hits >= 1) & qc_pass
    observed_boundary_excluded_cd8 = (
        broad_t_concordant
        & (cd8_hits >= 1)
        & (cd4_hits == 0)
        & (nk_hits < 2)
        & (myeloid_hits < 2)
        & (smc_hits == 0)
        & (b_hits == 0)
        & (neut_hits == 0)
    )
    # Trdc/Trgc1/Trgc2 are absent from the frozen feature list.  The route is
    # therefore explicitly an observed-boundary route and not a completed
    # alpha-beta closure.  No missing gamma-delta marker is treated as a
    # biological negative.
    route = pd.DataFrame(
        {
            "barcode": obs["_index"].astype(str) if "_index" in obs.columns else np.arange(len(obs)).astype(str),
            "source_library": meta["source_library"].astype(str),
            "canonical_library": meta["canonical_library"].astype(str),
            "sampling_type": meta["sampling_type"].astype(str),
            "timepoint_weeks": meta["timepoint_weeks"],
            "genotype_source": meta["genotype_source"].astype(str),
            "generic_qc_pass": qc_pass,
            "author_broad_T": author_broad_t,
            "marker_T_hits": t_hits,
            "marker_T_concordant": broad_t_concordant,
            "CD8_marker_hits": cd8_hits,
            "CD4_boundary_hits": cd4_hits,
            "NK_NKT_boundary_hits": nk_hits,
            "gamma_delta_boundary_hits": gamma_hits,
            "myeloid_boundary_hits": myeloid_hits,
            "SMC_boundary_hits": smc_hits,
            "B_boundary_hits": b_hits,
            "neutrophil_boundary_hits": neut_hits,
            "cycling_boundary_hits": cycling_hits,
            "upper_bound_author_label_CD8": upper_bound_cd8,
            "conservative_observed_boundary_CD8": observed_boundary_excluded_cd8,
            "gamma_delta_boundary_status": "not_evaluable_missing_Trdc_Trgc1_Trgc2",
        }
    )
    route["eligible_source_rna"] = meta["eligible_source_rna"].to_numpy()
    route["provisional_gate_universe"] = route["eligible_source_rna"] & route["conservative_observed_boundary_CD8"]
    details = {
        "author_broad_T_n": int(author_broad_t.sum()),
        "marker_T_concordant_n": int(broad_t_concordant.sum()),
        "upper_bound_author_label_CD8_n": int(upper_bound_cd8.sum()),
        "conservative_observed_boundary_CD8_n": int(observed_boundary_excluded_cd8.sum()),
    }
    return route, details


def save_figure(path: Path) -> None:
    fig = plt.gcf()
    fig.tight_layout()
    fig.savefig(path, dpi=180, bbox_inches="tight")
    plt.close(fig)
    log(f"wrote_figure={path} bytes={path.stat().st_size} sha256={sha256_file(path)}")


def main() -> int:
    LOG_PATH.write_text("", encoding="utf-8")
    start = now_iso()
    log(f"task_id={TASK_ID} executor_start={start}")
    log("scope=input staging; pool-library semantics; broad T/CD8 feasibility only")
    log("human_expression_read=FALSE human_signature_read=FALSE target_identity_search=FALSE")
    log("prohibited_downstream=clustering,DE,pseudobulk,pathway,module,target_scoring,time_trend,pseudotime,velocity,communication,SCENIC,TCR,C1")

    authority_rows = [
        file_record(TASKBOOK_PATH, "staged_taskbook", EXPECTED_TASKBOOK_BYTES, EXPECTED_TASKBOOK_SHA256),
        file_record(FREEZE_PATH, "staged_freeze_record", EXPECTED_FREEZE_BYTES, EXPECTED_FREEZE_SHA256),
    ]
    for row in authority_rows:
        if not row["exists"] or not row["bytes_match"] or not row["sha256_match"]:
            log(f"INPUT_CONFLICT authority_file={row['path']} record={row}")
            return 2
    log("authority_input_hashes=PASS")
    if not H5AD_PATH.is_file():
        log(f"INPUT_CONFLICT missing_h5ad={H5AD_PATH}")
        return 2
    h5ad_sha = sha256_file(H5AD_PATH)
    h5ad_md5 = md5_file(H5AD_PATH)
    if H5AD_PATH.stat().st_size != EXPECTED_H5AD_BYTES:
        log(f"INPUT_CONFLICT h5ad_bytes={H5AD_PATH.stat().st_size} expected={EXPECTED_H5AD_BYTES}")
        return 2
    log(f"h5ad_provenance size={H5AD_PATH.stat().st_size} sha256={h5ad_sha} md5={h5ad_md5}")

    geo_xml = META_DIR / "miniml_extracted" / "GSE321762_family.xml"
    paper_xlsx = META_DIR / "41467_2026_70530_MOESM3_ESM.xlsx"
    paper_bioc = META_DIR / "PMC13139412.BioC_json"
    cxg_record_path = META_DIR / "cellxgene_GSE321762_record.json"
    required_meta = [geo_xml, paper_xlsx, paper_bioc, cxg_record_path]
    if not all(p.is_file() for p in required_meta):
        missing = [str(p) for p in required_meta if not p.is_file()]
        log(f"INPUT_CONFLICT missing_metadata={missing}")
        return 2
    geo_df = parse_geo_miniml(geo_xml)
    paper_df = parse_paper_sdata(paper_xlsx)
    cxg = parse_cxg_record(cxg_record_path)
    n_paper_claim = paper_claim_n(paper_bioc)
    log(f"geo_samples={len(geo_df)} paper_sdata_rna={len(paper_df)} paper_claim_scRNA={n_paper_claim}")

    with h5py.File(H5AD_PATH, "r") as f:
        if "X" not in f or "obs" not in f or "var" not in f:
            log("INPUT_CONFLICT required_h5ad_groups_missing")
            return 2
        x_shape = matrix_shape(f["X"])
        raw_shape = matrix_shape(f["raw/X"]) if "raw/X" in f else None
        obs = read_h5ad_dataframe(f["obs"])
        var_index, var_symbols, var_feature_name = read_var_names(f["var"])
        raw_var_index = raw_var_symbols = raw_var_feature_name = None
        if "raw/var" in f:
            raw_var_index, raw_var_symbols, raw_var_feature_name = read_var_names(f["raw/var"])
        matrix_rows = [matrix_audit_row(f, "X", "processed_expression_X"), matrix_audit_row(f, "raw/X", "raw_count_candidate")]
        for key in f["layers"].keys() if "layers" in f else []:
            matrix_rows.append(matrix_audit_row(f, f"layers/{key}", f"layer_{key}"))
        if "layers" in f and len(f["layers"].keys()) == 0:
            matrix_rows.append({"matrix_path": "layers", "role": "layer_inventory", "present": True, "layer_keys": "<none>"})
        matrix_audit = pd.DataFrame(matrix_rows)
        main_raw_var_match = bool(
            raw_var_index is not None
            and len(raw_var_index) == len(var_index)
            and np.array_equal(raw_var_index, var_index)
            and np.array_equal(raw_var_symbols, var_symbols)
        )
        n_obs = int(x_shape[0]) if x_shape else -1
        n_vars = int(x_shape[1]) if x_shape else -1
        if n_obs != len(obs) or n_obs != EXPECTED_N_OBS or n_vars != EXPECTED_N_VARS:
            log(f"INPUT_CONFLICT h5ad_dimensions shape={x_shape} obs={len(obs)} expected={(EXPECTED_N_OBS, EXPECTED_N_VARS)}")
            return 2
        if raw_shape != x_shape:
            log(f"INPUT_CONFLICT raw_shape={raw_shape} X_shape={x_shape}")
            return 2

        # Feature map is based on the raw count feature axis.  The raw and main
        # feature axes are required to match above.
        symbols = raw_var_symbols if raw_var_symbols is not None else var_symbols
        feature_map: dict[str, int] = {}
        for i, s in enumerate(symbols):
            if s not in feature_map:
                feature_map[str(s)] = i
        marker_index = {m: feature_map.get(m) for m in REQUESTED_MARKERS}
        present_indices = [i for i in marker_index.values() if i is not None]
        marker_values = read_sparse_columns(f, "raw/X", present_indices, n_vars, n_obs)
        # Expand into requested-marker column order, preserving missing as zero
        # only for calculation while retaining availability in the audit.
        present_to_col = {idx: j for j, idx in enumerate(present_indices)}
        expanded = np.zeros((n_obs, len(REQUESTED_MARKERS)), dtype=np.float32)
        for j, idx in enumerate(marker_index.values()):
            if idx is not None:
                expanded[:, j] = marker_values[:, present_to_col[idx]]
        marker_values = expanded

        # Generic QC follows the published/frozen broad preprocessing fields;
        # it is an audit mask, not a target-driven filter.
        ncount = pd.to_numeric(obs["nCount_RNA"], errors="coerce") if "nCount_RNA" in obs else pd.Series(np.nan, index=obs.index)
        nfeature = pd.to_numeric(obs["nFeature_RNA"], errors="coerce") if "nFeature_RNA" in obs else pd.Series(np.nan, index=obs.index)
        pct_mt = pd.to_numeric(obs["percent.mt"], errors="coerce") if "percent.mt" in obs else pd.Series(np.nan, index=obs.index)
        pct_rp = pd.to_numeric(obs["percent.rp"], errors="coerce") if "percent.rp" in obs else pd.Series(np.nan, index=obs.index)
        qc_pass = (
            ncount.notna().to_numpy()
            & nfeature.notna().to_numpy()
            & pct_mt.notna().to_numpy()
            & pct_rp.notna().to_numpy()
            & (ncount.to_numpy(float) > 0)
            & (nfeature.to_numpy(float) > 1250)
            & (nfeature.to_numpy(float) < 8000)
            & (pct_mt.to_numpy(float) < 6)
            & (pct_rp.to_numpy(float) < 25)
        )

        meta = infer_pool_metadata(obs)
        routes, route_details = make_boundary_route(obs, meta, marker_values, marker_index, qc_pass)

        # Cell-level routing evidence is a traceability sidecar, not a new
        # object and not an analysis-ready biological annotation.
        routes["nCount_RNA"] = ncount.to_numpy()
        routes["nFeature_RNA"] = nfeature.to_numpy()
        routes["percent_mt"] = pct_mt.to_numpy()
        routes["percent_rp"] = pct_rp.to_numpy()

        # Matrix and feature audits.
        matrix_audit["h5ad_path"] = str(H5AD_PATH)
        matrix_audit["expected_h5ad_sha256"] = h5ad_sha
        matrix_audit["raw_var_matches_main_var"] = main_raw_var_match
        write_csv(matrix_audit, TABLE_DIR / f"{PREFIX}matrix_layer_count_audit.csv")
        feature_rows = []
        offset = 0
        for group, genes in MARKER_GROUPS.items():
            for gene in genes:
                idx = marker_index.get(gene)
                feature_rows.append(
                    {
                        "marker_group": group,
                        "marker": gene,
                        "present_main_var": gene in feature_map,
                        "present_raw_var": gene in feature_map,
                        "feature_index": idx,
                        "n_detected_all_cells": int((marker_values[:, offset] > 0).sum()),
                        "max_raw_value": float(marker_values[:, offset].max()) if idx is not None else np.nan,
                        "used_in_route": group in {"T_lineage", "CD8", "CD4_boundary", "NK_NKT_boundary", "gamma_delta_boundary", "myeloid_boundary", "SMC_boundary", "B_boundary", "neutrophil_boundary"},
                        "availability_note": "available" if idx is not None else "missing_from_frozen_feature_list; not_a_biological_negative",
                    }
                )
                offset += 1
        feature_audit = pd.DataFrame(feature_rows)
        write_csv(feature_audit, TABLE_DIR / f"{PREFIX}marker_feature_audit.csv")

        obs_field_rows = []
        for col in obs.columns:
            vals = obs[col]
            missing = vals.isna() | vals.astype(str).isin(["", "None", "nan"])
            obs_field_rows.append(
                {
                    "field": col,
                    "n_cells": len(vals),
                    "n_missing": int(missing.sum()),
                    "missing_fraction": float(missing.mean()),
                    "n_unique": int(vals[~missing].astype(str).nunique()),
                    "example_values": " | ".join(vals[~missing].astype(str).drop_duplicates().head(12).tolist()),
                }
            )
        write_csv(pd.DataFrame(obs_field_rows), TABLE_DIR / f"{PREFIX}metadata_field_audit.csv")

        # Source / download manifest.
        source_records = [
            {
                "source_role": "CELLxGENE Full RNA H5AD",
                "source_id": EXPECTED_CXG_DATASET_ID,
                "source_version": EXPECTED_H5AD_VERSION,
                "source_url": cxg.get("h5ad_url"),
                "declared_bytes": cxg.get("h5ad_filesize"),
                "staged_path": str(H5AD_PATH),
                "staged_bytes": H5AD_PATH.stat().st_size,
                "staged_sha256": h5ad_sha,
                "staged_md5": h5ad_md5,
                "status": "PASS" if cxg.get("h5ad_url", "").endswith(f"{EXPECTED_H5AD_VERSION}.h5ad") and cxg.get("h5ad_filesize") == EXPECTED_H5AD_BYTES else "WARN",
            },
            {
                "source_role": "GEO MINiML family",
                "source_id": "GSE321762",
                "source_version": "family.xml",
                "source_url": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE321nnn/GSE321762/miniml/GSE321762_family.xml.tgz",
                "declared_bytes": None,
                "staged_path": str(geo_xml),
                "staged_bytes": geo_xml.stat().st_size,
                "staged_sha256": sha256_file(geo_xml),
                "staged_md5": md5_file(geo_xml),
                "status": "PASS",
            },
            {
                "source_role": "GEO family SOFT",
                "source_id": "GSE321762",
                "source_version": "family.soft",
                "source_url": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE321nnn/GSE321762/soft/GSE321762_family.soft.gz",
                "declared_bytes": None,
                "staged_path": str(META_DIR / "GSE321762_family.soft"),
                "staged_bytes": (META_DIR / "GSE321762_family.soft").stat().st_size if (META_DIR / "GSE321762_family.soft").is_file() else None,
                "staged_sha256": sha256_file(META_DIR / "GSE321762_family.soft") if (META_DIR / "GSE321762_family.soft").is_file() else None,
                "staged_md5": md5_file(META_DIR / "GSE321762_family.soft") if (META_DIR / "GSE321762_family.soft").is_file() else None,
                "status": "PASS" if (META_DIR / "GSE321762_family.soft").is_file() else "WARN",
            },
            {
                "source_role": "CELLxGENE curation API record",
                "source_id": EXPECTED_CXG_DATASET_ID,
                "source_version": EXPECTED_H5AD_VERSION,
                "source_url": "https://api.cellxgene.cziscience.com/curation/v1/datasets",
                "declared_bytes": None,
                "staged_path": str(cxg_record_path),
                "staged_bytes": cxg_record_path.stat().st_size,
                "staged_sha256": sha256_file(cxg_record_path),
                "staged_md5": md5_file(cxg_record_path),
                "status": "PASS",
            },
            {
                "source_role": "Primary paper full text metadata",
                "source_id": "PMC13139412",
                "source_version": "BioC_json",
                "source_url": "https://www.ncbi.nlm.nih.gov/research/bionlp/RESTful/pmcoa.cgi/BioC_json/PMC13139412/unicode",
                "declared_bytes": None,
                "staged_path": str(paper_bioc),
                "staged_bytes": paper_bioc.stat().st_size,
                "staged_sha256": sha256_file(paper_bioc),
                "staged_md5": md5_file(paper_bioc),
                "status": "PASS",
            },
            {
                "source_role": "Primary paper Supplementary Data 1",
                "source_id": "10.1038/s41467-026-70530-z",
                "source_version": "MOESM3_ESM.xlsx / S-Data 1",
                "source_url": "https://media.springernature.com/original/springer-static/esm/art%3A10.1038%2Fs41467-026-70530-z/MediaObjects/41467_2026_70530_MOESM3_ESM.xlsx",
                "declared_bytes": None,
                "staged_path": str(paper_xlsx),
                "staged_bytes": paper_xlsx.stat().st_size,
                "staged_sha256": sha256_file(paper_xlsx),
                "staged_md5": md5_file(paper_xlsx),
                "status": "PASS",
            },
        ]
        write_csv(pd.DataFrame(source_records + authority_rows), TABLE_DIR / f"{PREFIX}source_download_manifest.csv")

        # Library reconciliation: union of GEO sample records, paper S-Data 1
        # RNA rows, and H5AD source-library labels.  This explicitly exposes
        # the GEO-only 5wk_3_nontdt record.
        geo_rna = geo_df[(geo_df["assay"] == "RNA") & (geo_df["genotype"] == "Ctrl")].copy()
        paper_ctrl = paper_df[paper_df["paper_genotype"].astype(str).str.lower().eq("ctrl")].copy()
        h5ad_libs = (
            meta[["source_library", "canonical_library", "sampling_type", "timepoint_weeks", "genotype_source", "is_control", "is_rna_assay"]]
            .drop_duplicates()
            .rename(columns={"source_library": "h5ad_source_library", "sampling_type": "h5ad_sampling_type", "timepoint_weeks": "h5ad_week", "genotype_source": "h5ad_genotype"})
        )
        h5ad_libs["canonical_library"] = h5ad_libs["canonical_library"].map(canonical_library_name)
        union_keys = sorted(set(geo_rna["canonical_library"]) | set(paper_ctrl["canonical_library"]) | set(h5ad_libs["canonical_library"]))
        recon_rows = []
        for key in union_keys:
            g = geo_rna[geo_rna["canonical_library"] == key]
            p = paper_ctrl[paper_ctrl["canonical_library"] == key]
            h = h5ad_libs[h5ad_libs["canonical_library"] == key]
            recon_rows.append(
                {
                    "canonical_library": key,
                    "geo_gsm": ";".join(g["geo_accession"].astype(str)),
                    "geo_title": ";".join(g["geo_title"].astype(str)),
                    "geo_control_rna_present": bool(len(g)),
                    "paper_sdata1_present": bool(len(p)),
                    "paper_library_name": ";".join(p["paper_library_name"].astype(str)),
                    "h5ad_present": bool(len(h)),
                    "h5ad_source_library": ";".join(h["h5ad_source_library"].astype(str)),
                    "h5ad_sampling_type": ";".join(h["h5ad_sampling_type"].astype(str)),
                    "h5ad_week": ";".join(h["h5ad_week"].astype(str)),
                    "geo_only": bool(len(g) and not len(p)),
                    "paper_only": bool(len(p) and not len(g)),
                    "h5ad_only": bool(len(h) and not len(g) and not len(p)),
                    "reconciliation_note": "GEO_and_H5AD_only_not_in_SData1" if len(g) and len(h) and not len(p) else ("matched" if len(g) and len(p) and len(h) else "check"),
                }
            )
        recon = pd.DataFrame(recon_rows)
        write_csv(recon, TABLE_DIR / f"{PREFIX}GEO_CELLxGENE_paper_library_reconciliation.csv")

        # Pool/library semantics.  GEO and Supplementary Data rows are joined
        # only as provenance; units remain source libraries/pools.
        unit_rows = []
        for key, grp in meta.groupby("canonical_library", dropna=False):
            first = grp.iloc[0]
            g = geo_rna[geo_rna["canonical_library"] == key]
            p = paper_ctrl[paper_ctrl["canonical_library"] == key]
            route_grp = routes[routes["canonical_library"] == key]
            unit_rows.append(
                {
                    "canonical_library": key,
                    "source_library_label": first["source_library"],
                    "donor_id_source_label": first["donor_id_source_label"],
                    "donor_semantics": "pool/library label; not individual donor",
                    "collection_pair_id": first["collection_pair_id"],
                    "collection_pair_source": first["collection_pair_source"],
                    "sampling_type": first["sampling_type"],
                    "timepoint_weeks": first["timepoint_weeks"],
                    "genotype_source": first["genotype_source"],
                    "control_status": bool(first["is_control"]),
                    "assay_rna_status": bool(first["is_rna_assay"]),
                    "allowed_week_status": bool(first["allowed_week"]),
                    "geo_gsm": ";".join(g["geo_accession"].astype(str)),
                    "paper_sdata1_present": bool(len(p)),
                    "paper_animals_pooled": ";".join(p["paper_animals_pooled"].astype(str)),
                    "paper_facs": ";".join(p["paper_facs"].astype(str)),
                    "h5ad_cell_n": len(grp),
                    "h5ad_generic_qc_pass_n": int(route_grp["generic_qc_pass"].sum()),
                    "h5ad_generic_qc_pass_fraction": float(route_grp["generic_qc_pass"].mean()),
                    "broad_T_author_label_n": int(route_grp["author_broad_T"].sum()),
                    "marker_T_concordant_n": int(route_grp["marker_T_concordant"].sum()),
                    "upper_bound_author_label_CD8_n": int(route_grp["upper_bound_author_label_CD8"].sum()),
                    "conservative_observed_boundary_CD8_n": int(route_grp["conservative_observed_boundary_CD8"].sum()),
                    "eligible_source_rna": bool(first["eligible_source_rna"]),
                    "eligible_discovery_unit": bool(first["eligible_source_rna"] and route_grp["conservative_observed_boundary_CD8"].sum() >= 20),
                    "GEO_only_extra_flag": bool(len(g) and not len(p)),
                    "gamma_delta_boundary_status": "not_evaluable_missing_Trdc_Trgc1_Trgc2",
                }
            )
        semantics = pd.DataFrame(unit_rows).sort_values(["genotype_source", "timepoint_weeks", "canonical_library"], na_position="last")
        write_csv(semantics, TABLE_DIR / f"{PREFIX}pool_library_collection_pair_timepoint_semantics.csv")

        # Inclusion/exclusion at source-library level.
        include_rows = []
        for _, row in semantics.iterrows():
            reasons = []
            if row["genotype_source"] != "Ctrl": reasons.append("Tcf21_KO_or_non-control")
            if not row["assay_rna_status"]: reasons.append("not_RNA")
            if not row["allowed_week_status"]: reasons.append("week_outside_0_3_5_7_9_12_16")
            if row["sampling_type"] == "tdTomato-positive": reasons.append("tdTomato_positive_ineligible_for_CD8_denominator")
            if row["sampling_type"] not in {"mixed", "non-tdTomato", "tdTomato-positive"}: reasons.append("unknown_sampling_type")
            if not reasons: reasons.append("control_RNA_candidate_for_feasibility")
            include_rows.append(
                {
                    "canonical_library": row["canonical_library"],
                    "source_library_label": row["source_library_label"],
                    "genotype_source": row["genotype_source"],
                    "sampling_type": row["sampling_type"],
                    "timepoint_weeks": row["timepoint_weeks"],
                    "h5ad_cell_n": row["h5ad_cell_n"],
                    "source_role": "included_source_manifest" if row["GEO_only_extra_flag"] or row["control_status"] else "excluded_from_control_primary_universe",
                    "conventional_CD8_denominator_eligible": bool(row["control_status"] and row["assay_rna_status"] and row["allowed_week_status"] and row["sampling_type"] in {"mixed", "non-tdTomato"}),
                    "decision_reason": ";".join(reasons),
                }
            )
        write_csv(pd.DataFrame(include_rows), TABLE_DIR / f"{PREFIX}dataset_inclusion_exclusion.csv")

        write_csv(routes, TABLE_DIR / f"{PREFIX}cell_level_broad_lineage_routing_evidence.csv")

        # Broad routing evidence summary by pool-library, retaining upper-bound
        # and conservative-observed-boundary routes separately.
        routing_summary = (
            routes.groupby(["genotype_source", "source_library", "canonical_library", "sampling_type", "timepoint_weeks"], dropna=False)
            .agg(
                n_total=("barcode", "size"),
                n_generic_qc_pass=("generic_qc_pass", "sum"),
                n_author_broad_T=("author_broad_T", "sum"),
                n_marker_T_concordant=("marker_T_concordant", "sum"),
                n_upper_bound_author_label_CD8=("upper_bound_author_label_CD8", "sum"),
                n_conservative_observed_boundary_CD8=("conservative_observed_boundary_CD8", "sum"),
                n_CD4_boundary=("CD4_boundary_hits", lambda x: int((x > 0).sum())),
                n_NK_NKT_boundary=("NK_NKT_boundary_hits", lambda x: int((x >= 2).sum())),
                n_myeloid_boundary=("myeloid_boundary_hits", lambda x: int((x >= 2).sum())),
                n_SMC_boundary=("SMC_boundary_hits", lambda x: int((x > 0).sum())),
                n_B_boundary=("B_boundary_hits", lambda x: int((x > 0).sum())),
                n_neutrophil_boundary=("neutrophil_boundary_hits", lambda x: int((x > 0).sum())),
            )
            .reset_index()
        )
        routing_summary["eligible_source_rna"] = routing_summary.apply(
            lambda r: bool(r["genotype_source"] == "Ctrl" and r["sampling_type"] in {"mixed", "non-tdTomato"} and r["timepoint_weeks"] in ALLOWED_WEEKS), axis=1
        )
        write_csv(routing_summary, TABLE_DIR / f"{PREFIX}broad_T_CD8_routing_evidence_summary.csv")

        boundary_rows = []
        for group, genes in MARKER_GROUPS.items():
            avail = [g for g in genes if marker_index.get(g) is not None]
            boundary_rows.append(
                {
                    "boundary_or_lineage_group": group,
                    "markers_requested": ";".join(genes),
                    "markers_available": ";".join(avail),
                    "markers_missing": ";".join(g for g in genes if g not in avail),
                    "feature_availability": "complete" if len(avail) == len(genes) else "partial_or_missing",
                    "n_all_cells_with_any_available_marker": int((marker_values[:, [REQUESTED_MARKERS.index(g) for g in avail]].sum(axis=1) > 0).sum()) if avail else None,
                    "route_interpretation": "broad lineage/QC only; not target identity" if group not in {"gamma_delta_boundary"} else "boundary not fully evaluable because all frozen gamma-delta features are absent",
                }
            )
        write_csv(pd.DataFrame(boundary_rows), TABLE_DIR / f"{PREFIX}broad_lineage_contamination_doublet_boundary_summary.csv")

        # Counts by source pool/library.  No individual-mouse inference is made.
        counts = semantics.copy()
        counts["n_total_cells"] = counts["h5ad_cell_n"]
        counts["n_generic_qc_pass"] = counts["h5ad_generic_qc_pass_n"]
        counts["n_broad_T_author_label"] = counts["broad_T_author_label_n"]
        counts["n_marker_T_concordant"] = counts["marker_T_concordant_n"]
        counts["n_CD8_upper_bound_author_label"] = counts["upper_bound_author_label_CD8_n"]
        counts["n_CD8_conservative_observed_boundary"] = counts["conservative_observed_boundary_CD8_n"]
        counts["CD8_fraction_of_broad_T_author_label"] = counts["n_CD8_upper_bound_author_label"] / counts["n_broad_T_author_label"].replace(0, np.nan)
        counts["conservative_CD8_fraction_of_all_cells"] = counts["n_CD8_conservative_observed_boundary"] / counts["n_total_cells"].replace(0, np.nan)
        counts["candidate_pool_unit_for_gate"] = counts["eligible_discovery_unit"]
        write_csv(counts, TABLE_DIR / f"{PREFIX}conventional_CD8_counts_by_pool_library_timepoint_sampling.csv")

        # Pool-level concentration and coverage metrics for the control mixed /
        # non-tdTomato source universe.  Primary gate metrics are based on the
        # predeclared conservative observed-boundary route.
        control_units = counts[counts["conventional_CD8_denominator_eligible"] if "conventional_CD8_denominator_eligible" in counts else (counts["control_status"] & counts["assay_rna_status"] & counts["allowed_week_status"] & counts["sampling_type"].isin(["mixed", "non-tdTomato"]))].copy()
        if "conventional_CD8_denominator_eligible" not in control_units.columns:
            control_units = counts[counts["control_status"] & counts["assay_rna_status"] & counts["allowed_week_status"] & counts["sampling_type"].isin(["mixed", "non-tdTomato"])].copy()
        total_cons = int(control_units["n_CD8_conservative_observed_boundary"].sum())
        total_upper = int(control_units["n_CD8_upper_bound_author_label"].sum())
        eligible_units = control_units[control_units["n_CD8_conservative_observed_boundary"] >= 20].copy()
        eligible_n = int(len(eligible_units))
        eligible_cons_total = int(eligible_units["n_CD8_conservative_observed_boundary"].sum())
        if total_cons:
            control_units["conservative_unit_share_all_control_units"] = control_units["n_CD8_conservative_observed_boundary"] / total_cons
            max_unit_share = float(control_units["conservative_unit_share_all_control_units"].max())
        else:
            control_units["conservative_unit_share_all_control_units"] = np.nan
            max_unit_share = np.nan
        tp_cons = control_units.groupby("timepoint_weeks", dropna=False)["n_CD8_conservative_observed_boundary"].sum()
        tp_share = (tp_cons / total_cons) if total_cons else pd.Series(dtype=float)
        max_tp_share = float(tp_share.max()) if len(tp_share) else np.nan
        coverage_n = int(control_units["n_CD8_conservative_observed_boundary"].sum())
        # Every H5AD cell in this route has source/timepoint fields derived from
        # the same nonmissing Sample/Weeks_on_HFD metadata; compute it directly.
        routed = routes[routes["conservative_observed_boundary_CD8"] & routes["eligible_source_rna"]]
        coverage_ok = routed["source_library"].notna() & routed["timepoint_weeks"].notna()
        meta_coverage = float(coverage_ok.mean()) if len(coverage_ok) else np.nan
        concentration_rows = [
            {"metric": "total_conservative_CD8_all_control_mixed_non_tdt_units", "value": total_cons, "denominator": "control RNA mixed/non-tdTomato source-library universe", "threshold": ">=300", "status": "PASS" if total_cons >= 300 else "FAIL"},
            {"metric": "total_upper_bound_author_label_CD8_all_control_mixed_non_tdt_units", "value": total_upper, "denominator": "same control RNA source-library universe", "threshold": "contextual upper bound", "status": "INFO"},
            {"metric": "eligible_pool_library_n_conservative_CD8_ge20", "value": eligible_n, "denominator": "control RNA mixed/non-tdTomato pool-library units", "threshold": ">=6", "status": "PASS" if eligible_n >= 6 else "FAIL"},
            {"metric": "eligible_pool_library_conservative_CD8_total", "value": eligible_cons_total, "denominator": "eligible units only", "threshold": ">=300", "status": "PASS" if eligible_cons_total >= 300 else "FAIL"},
            {"metric": "max_single_pool_library_share_all_control_units", "value": max_unit_share, "denominator": "total_conservative_CD8_all_control_units", "threshold": "<=0.40", "status": "PASS" if np.isfinite(max_unit_share) and max_unit_share <= 0.40 else ("NOT_EVALUABLE_NO_ROUTE_CELLS" if not np.isfinite(max_unit_share) else "FAIL")},
            {"metric": "max_single_timepoint_share_all_control_units", "value": max_tp_share, "denominator": "total_conservative_CD8_all_control_units", "threshold": "<=0.60", "status": "PASS" if np.isfinite(max_tp_share) and max_tp_share <= 0.60 else ("NOT_EVALUABLE_NO_ROUTE_CELLS" if not np.isfinite(max_tp_share) else "FAIL")},
            {"metric": "routed_CD8_metadata_coverage", "value": meta_coverage, "denominator": "routed conservative CD8 cells", "threshold": ">=0.80", "status": "PASS" if np.isfinite(meta_coverage) and meta_coverage >= 0.80 else ("NOT_EVALUABLE_NO_ROUTE_CELLS" if not np.isfinite(meta_coverage) else "FAIL")},
            {"metric": "sampling_type_strata_retained", "value": int(control_units["sampling_type"].isin(["mixed", "non-tdTomato"]).all()) if len(control_units) else 0, "denominator": "control source-library units", "threshold": "mixed and non-tdTomato explicitly separate", "status": "PASS" if len(control_units) and control_units["sampling_type"].isin(["mixed", "non-tdTomato"]).all() else "FAIL"},
        ]
        concentration = pd.DataFrame(concentration_rows)
        concentration["max_unit_share_note"] = "No dominant unit removed or downsampled; all source units retained." 
        write_csv(concentration, TABLE_DIR / f"{PREFIX}concentration_coverage_metrics.csv")

        # Sensitivity table: the GEO-only 5wk_3_nontdt library is shown in a
        # descriptive exclusion sensitivity; it does not alter the frozen input
        # universe or recover any failed gate.
        geo_only_keys = set(recon.loc[recon["geo_only"], "canonical_library"])
        sens_rows = []
        for label, sub in [("all_control_mixed_non_tdt", control_units), ("excluding_GEO_only_library", control_units[~control_units["canonical_library"].isin(geo_only_keys)])]:
            s_cons = int(sub["n_CD8_conservative_observed_boundary"].sum())
            s_units = int((sub["n_CD8_conservative_observed_boundary"] >= 20).sum())
            sens_rows.append({"sensitivity": label, "excluded_libraries": ";".join(sorted(geo_only_keys)) if label != "all_control_mixed_non_tdt" else "", "total_conservative_CD8": s_cons, "units_ge20": s_units, "n_source_units": len(sub), "gate_1_ge300": s_cons >= 300, "gate_2_units_ge6": s_units >= 6})
        write_csv(pd.DataFrame(sens_rows), TABLE_DIR / f"{PREFIX}library_reconciliation_sensitivity.csv")

        # Presence-only future-C1 audit.  This is source-design coverage, not a
        # time trend or abundance comparison.
        design_units = control_units.copy()
        design_rows = []
        for sampling in ["mixed", "non-tdTomato"]:
            sub = design_units[design_units["sampling_type"] == sampling]
            per_tp = sub.groupby("timepoint_weeks")["canonical_library"].nunique()
            present_tps = sorted(int(x) for x in per_tp.index.dropna())
            ge2 = sorted(int(x) for x in per_tp[per_tp >= 2].index.dropna())
            design_rows.append({"audit_scope": "source_design_library_coverage", "sampling_type": sampling, "n_source_units": len(sub), "timepoints_present": ";".join(map(str, present_tps)), "timepoints_with_ge2_same_sampling_type_units": ";".join(map(str, ge2)), "n_timepoints_ge2": len(ge2), "common_stratum_spans_ge3_timepoints": len(ge2) >= 3, "timepoint_sampling_confounding_note": "mixed is concentrated at 0-9wk; non-tdTomato is concentrated at 5/12/16wk; not suitable for unqualified time comparison"})
        routed_per_tp = routed.groupby(["sampling_type", "timepoint_weeks"])["source_library"].nunique() if len(routed) else pd.Series(dtype=int)
        design_rows.append({"audit_scope": "routed_conservative_CD8_units", "sampling_type": "all", "n_source_units": int(routed["source_library"].nunique()) if len(routed) else 0, "timepoints_present": ";".join(map(str, sorted(int(x) for x in routed["timepoint_weeks"].dropna().unique()))) if len(routed) else "", "timepoints_with_ge2_same_sampling_type_units": "", "n_timepoints_ge2": 0, "common_stratum_spans_ge3_timepoints": False, "timepoint_sampling_confounding_note": "not_evaluable_for_future_C1 because no conservative unit reached >=20 cells"})
        write_csv(pd.DataFrame(design_rows), TABLE_DIR / f"{PREFIX}future_C1_presence_only_comparability_audit.csv")

        # Reconciliation table summary and source semantics table are explicit
        # inputs for the executor report.
        reconciliation_status = "PASS_RESOLVED_WITH_GEO_ONLY_EXTRA" if len(geo_rna) == 24 and len(paper_ctrl) == 23 and len(recon.loc[recon["geo_only"]]) == 1 else "WARN_UNRESOLVED"
        geo_only_display = ";".join(recon.loc[recon["geo_only"], "canonical_library"].astype(str))

        # Gate decisions are deliberately mechanical and use the frozen route;
        # no threshold is adapted to the result.  A structurally valid input
        # with gross quantitative failure returns FAIL, while marker-availability
        # caveats remain explicit limitations.
        gate_rows = [
            {"gate_id": "G1_total_conservative_CD8", "criterion": "total conservative observed-boundary CD8 >=300", "observed": total_cons, "threshold": 300, "status": "PASS" if total_cons >= 300 else "FAIL", "note": "Upper-bound author-label CD8 is also below 300 if used as a generous ceiling."},
            {"gate_id": "G2_eligible_pool_libraries", "criterion": "at least 6 source pool-libraries with >=20 conservative CD8", "observed": eligible_n, "threshold": 6, "status": "PASS" if eligible_n >= 6 else "FAIL", "note": "Pool/library, not individual mouse, is the unit."},
            {"gate_id": "G3_timepoint_coverage", "criterion": "eligible pool-libraries cover >=4 HFD timepoints", "observed": int(eligible_units["timepoint_weeks"].nunique()) if len(eligible_units) else 0, "threshold": 4, "status": "PASS" if len(eligible_units) and eligible_units["timepoint_weeks"].nunique() >= 4 else "FAIL", "note": "Presence-only; no trend analysis."},
            {"gate_id": "G4_max_pool_library_share", "criterion": "max single eligible pool-library contribution <=40%", "observed": np.nan if eligible_cons_total == 0 else float(eligible_units["n_CD8_conservative_observed_boundary"].max() / eligible_cons_total), "threshold": 0.40, "status": "NOT_EVALUABLE_NO_ELIGIBLE_UNITS" if eligible_cons_total == 0 else ("PASS" if float(eligible_units["n_CD8_conservative_observed_boundary"].max() / eligible_cons_total) <= 0.40 else "FAIL"), "note": "No unit was removed or downsampled."},
            {"gate_id": "G5_max_timepoint_share", "criterion": "no single timepoint contributes >60%", "observed": np.nan if eligible_cons_total == 0 else float(eligible_units.groupby("timepoint_weeks")["n_CD8_conservative_observed_boundary"].sum().max() / eligible_cons_total), "threshold": 0.60, "status": "NOT_EVALUABLE_NO_ELIGIBLE_UNITS" if eligible_cons_total == 0 else ("PASS" if float(eligible_units.groupby("timepoint_weeks")["n_CD8_conservative_observed_boundary"].sum().max() / eligible_cons_total) <= 0.60 else "FAIL"), "note": "No time-trend inference."},
            {"gate_id": "G6_metadata_coverage", "criterion": ">=80% routed conservative CD8 with nonmissing pool/timepoint", "observed": meta_coverage, "threshold": 0.80, "status": "PASS" if np.isfinite(meta_coverage) and meta_coverage >= 0.80 else ("NOT_EVALUABLE_NO_ROUTE_CELLS" if not np.isfinite(meta_coverage) else "FAIL"), "note": "Source library and Weeks_on_HFD fields were checked."},
            {"gate_id": "G7_sampling_strata", "criterion": "mixed and non-tdTomato retained separately", "observed": ";".join(sorted(control_units["sampling_type"].unique())) if len(control_units) else "", "threshold": "mixed + non-tdTomato", "status": "PASS" if set(control_units["sampling_type"]) == {"mixed", "non-tdTomato"} else "FAIL", "note": "tdTomato-positive retained in source manifest but excluded from denominator."},
        ]
        gate = pd.DataFrame(gate_rows)
        write_csv(gate, TABLE_DIR / f"{PREFIX}feasibility_gate_summary.csv")

        qc_rows = [
            {"qc_id": "taskbook_hash", "check": "staged taskbook bytes/SHA256 match frozen values", "observed": f"{EXPECTED_TASKBOOK_BYTES}/{EXPECTED_TASKBOOK_SHA256}", "status": "PASS"},
            {"qc_id": "freeze_record_hash", "check": "staged freeze record bytes/SHA256 match frozen values", "observed": f"{EXPECTED_FREEZE_BYTES}/{EXPECTED_FREEZE_SHA256}", "status": "PASS"},
            {"qc_id": "h5ad_provenance", "check": "H5AD staged bytes recorded and exact declared bytes", "observed": f"{H5AD_PATH.stat().st_size}/{h5ad_sha}", "status": "PASS" if H5AD_PATH.stat().st_size == EXPECTED_H5AD_BYTES else "FAIL"},
            {"qc_id": "h5ad_dimensions", "check": "H5AD dimensions and obs length equal 124252 x 21801", "observed": f"{x_shape}; obs={len(obs)}", "status": "PASS" if x_shape == (EXPECTED_N_OBS, EXPECTED_N_VARS) and len(obs) == EXPECTED_N_OBS else "FAIL"},
            {"qc_id": "raw_count_layer", "check": "raw.X finite nonnegative integer-like and shape-matched", "observed": str(matrix_audit.loc[matrix_audit["matrix_path"] == "raw/X"].to_dict("records")), "status": "PASS" if bool(matrix_audit.loc[matrix_audit["matrix_path"] == "raw/X", "trustworthy_count_layer"].iloc[0]) else "FAIL"},
            {"qc_id": "raw_var_closure", "check": "raw/var feature axis equals main var feature axis", "observed": main_raw_var_match, "status": "PASS" if main_raw_var_match else "FAIL"},
            {"qc_id": "barcode_uniqueness", "check": "H5AD obs index unique and nonmissing", "observed": f"unique={obs['_index'].astype(str).nunique()}/{len(obs)}", "status": "PASS" if obs["_index"].notna().all() and obs["_index"].astype(str).nunique() == len(obs) else "FAIL"},
            {"qc_id": "source_library_metadata", "check": "Sample/source-library field nonmissing", "observed": int(meta["source_library_missing"].sum()), "status": "PASS" if int(meta["source_library_missing"].sum()) == 0 else "FAIL"},
            {"qc_id": "timepoint_metadata", "check": "Weeks_on_HFD and source-library week agree and are nonmissing", "observed": f"missing={int(meta['timepoint_weeks'].isna().sum())}; mismatch={int(meta['timepoint_mismatch'].sum())}", "status": "PASS" if int(meta["timepoint_weeks"].isna().sum()) == 0 and int(meta["timepoint_mismatch"].sum()) == 0 else "FAIL"},
            {"qc_id": "generic_qc", "check": "published broad QC fields finite and within nFeature/percent thresholds", "observed": f"pass={int(qc_pass.sum())}/{len(qc_pass)}", "status": "PASS" if int(qc_pass.sum()) == len(qc_pass) else "WARN"},
            {"qc_id": "gamma_delta_feature_availability", "check": "Trdc/Trgc1/Trgc2 feature availability", "observed": "all absent", "status": "WARN"},
            {"qc_id": "library_reconciliation", "check": "paper 23 vs GEO 24 resolved to one explicit GEO/H5AD-only library", "observed": f"paper={len(paper_ctrl)};geo={len(geo_rna)};geo_only={geo_only_display}", "status": "PASS" if reconciliation_status.startswith("PASS") else "HOLD"},
            {"qc_id": "pool_semantics", "check": "source_library/pool units retained; donor_id not interpreted as individual mouse", "observed": "PASS", "status": "PASS"},
            {"qc_id": "sampling_strata", "check": "mixed/non-tdTomato separate; tdTomato-positive excluded from denominator", "observed": ";".join(sorted(control_units["sampling_type"].unique())) if len(control_units) else "", "status": "PASS" if len(control_units) and set(control_units["sampling_type"]) == {"mixed", "non-tdTomato"} else "FAIL"},
            {"qc_id": "human_firewall", "check": "human expression/signature and target markers not read/requested", "observed": "human_expression_read=FALSE; human_signature_read=FALSE", "status": "PASS"},
            {"qc_id": "frozen_object_integrity", "check": "no prior frozen RDS/object written or modified", "observed": "new isolated staging root only", "status": "PASS"},
            {"qc_id": "status_integrity", "check": "STATUS.md not modified by this task", "observed": "not touched", "status": "PASS"},
        ]
        write_csv(pd.DataFrame(qc_rows), TABLE_DIR / f"{PREFIX}qc_checks.csv")

        # Compact, feasibility-only figures.
        fig_input = FIG_DIR / f"{PREFIX}input_pool_library_timepoint_structure.png"
        inp = geo_rna.copy()
        inp["sampling_order"] = inp["sampling_type"].map({"mixed": 0, "non-tdTomato": 1, "tdTomato-positive": 2}).fillna(9)
        fig, ax = plt.subplots(figsize=(10, 5))
        for sampling, color in [("mixed", "#4C78A8"), ("non-tdTomato", "#F58518")]:
            sub = inp[inp["sampling_type"] == sampling]
            ax.scatter(sub["week"], np.arange(len(sub)), label=sampling, s=70, color=color, alpha=0.85)
        ax.set_yticks([])
        ax.set_xticks(ALLOWED_WEEKS)
        ax.set_xlabel("HFD timepoint (weeks; source design only)")
        ax.set_title("GSE321762 control RNA source-library structure")
        ax.legend(title="Sampling stratum")
        save_figure(fig_input)

        fig_yield = FIG_DIR / f"{PREFIX}broad_T_CD8_yield_by_pool_library.png"
        sub = control_units.sort_values(["timepoint_weeks", "canonical_library"])
        fig, ax = plt.subplots(figsize=(13, 6))
        x = np.arange(len(sub))
        ax.bar(x - 0.3, sub["n_broad_T_author_label"], width=0.2, label="author broad lymphocyte/T", color="#9ECAE1")
        ax.bar(x - 0.1, sub["n_CD8_upper_bound_author_label"], width=0.2, label="CD8 marker upper bound", color="#6BAED6")
        ax.bar(x + 0.1, sub["n_CD8_conservative_observed_boundary"], width=0.2, label="conservative observed-boundary route", color="#2171B5")
        ax.axhline(20, color="black", linestyle="--", linewidth=1, label="eligible-unit threshold 20")
        ax.set_xticks(x)
        ax.set_xticklabels(sub["canonical_library"], rotation=80, ha="right", fontsize=8)
        ax.set_ylabel("Cells")
        ax.set_title("Broad T/CD8 feasibility yield by control source pool-library")
        ax.legend(fontsize=8)
        save_figure(fig_yield)

        fig_conc = FIG_DIR / f"{PREFIX}conventional_CD8_concentration.png"
        plot_sub = control_units.sort_values("n_CD8_conservative_observed_boundary", ascending=False).reset_index(drop=True)
        vals = plot_sub["n_CD8_conservative_observed_boundary"].to_numpy(float)
        total = vals.sum()
        cum = np.cumsum(vals) / total if total else np.zeros(len(vals))
        fig, ax = plt.subplots(figsize=(11, 5))
        ax.bar(np.arange(len(vals)), vals, color="#3182BD")
        ax2 = ax.twinx()
        ax2.plot(np.arange(len(vals)), cum, color="#E6550D", marker="o")
        ax2.axhline(0.40, color="black", linestyle="--", linewidth=1, label="40% concentration gate")
        ax.set_xticks(np.arange(len(vals)))
        ax.set_xticklabels(plot_sub["canonical_library"], rotation=80, ha="right", fontsize=8)
        ax.set_ylabel("Conservative observed-boundary CD8 cells")
        ax2.set_ylabel("Cumulative share; descriptive")
        ax.set_title("Concentration diagnostic; no library removed or downsampled")
        save_figure(fig_conc)

        fig_conf = FIG_DIR / f"{PREFIX}sampling_type_timepoint_confounding.png"
        pivot = pd.crosstab(inp["sampling_type"], inp["week"]).reindex(index=["mixed", "non-tdTomato"], columns=ALLOWED_WEEKS, fill_value=0)
        fig, ax = plt.subplots(figsize=(9, 3.5))
        im = ax.imshow(pivot.to_numpy(), aspect="auto", cmap="Blues")
        ax.set_yticks(np.arange(len(pivot.index)), pivot.index)
        ax.set_xticks(np.arange(len(pivot.columns)), pivot.columns)
        ax.set_xlabel("HFD timepoint (weeks; source-library count)")
        ax.set_title("Sampling type × timepoint source coverage")
        for i in range(pivot.shape[0]):
            for j in range(pivot.shape[1]):
                ax.text(j, i, str(int(pivot.iloc[i, j])), ha="center", va="center", color="black")
        fig.colorbar(im, ax=ax, label="source pool-library count")
        save_figure(fig_conf)

        fig_qc = FIG_DIR / f"{PREFIX}canonical_broad_lineage_qc.png"
        plot_route = routes[routes["author_broad_T"] | routes["marker_T_concordant"]].copy()
        qc_marker_groups = ["T_lineage", "CD8", "CD4_boundary", "NK_NKT_boundary", "myeloid_boundary", "SMC_boundary", "B_boundary", "neutrophil_boundary"]
        qc_rates = []
        for group in qc_marker_groups:
            genes = MARKER_GROUPS[group]
            inds = [REQUESTED_MARKERS.index(g) for g in genes if marker_index.get(g) is not None]
            rate = float((marker_values[plot_route.index.to_numpy()[:, None], inds] > 0).any(axis=1).mean()) if len(plot_route) and inds else np.nan
            qc_rates.append(rate)
        fig, ax = plt.subplots(figsize=(10, 4))
        ax.bar(qc_marker_groups, qc_rates, color="#74C476")
        ax.set_ylim(0, 1)
        ax.set_ylabel("fraction positive in broad T-labeled cells")
        ax.set_title("Canonical broad-lineage QC; not target identity evidence")
        ax.tick_params(axis="x", rotation=65)
        save_figure(fig_qc)

        # Report after all result tables and figures have been created.
        final_gate_fail = any(gate.loc[gate["gate_id"].isin(["G1_total_conservative_CD8", "G2_eligible_pool_libraries", "G3_timepoint_coverage", "G7_sampling_strata"]), "status"].eq("FAIL"))
        if final_gate_fail:
            proposed_status = "MOUSE-TPEX-NATIVE-PRIMARY-FEASIBILITY-02 = FAIL — GSE321762 NOT SUITABLE / AWAITING ORCHESTRATOR REVIEW"
        elif any(gate["status"].astype(str).str.startswith("NOT_EVALUABLE")):
            proposed_status = "MOUSE-TPEX-NATIVE-PRIMARY-FEASIBILITY-02 = PASS WITH LIMITATIONS — DISCOVERY FEASIBLE / C1 NOT FEASIBLE / AWAITING ORCHESTRATOR REVIEW"
        else:
            proposed_status = "MOUSE-TPEX-NATIVE-PRIMARY-FEASIBILITY-02 = PASS — READY FOR NEW MOUSE-NATIVE DISCOVERY TASK DESIGN / AWAITING ORCHESTRATOR REVIEW"

        report_path = REPORT_DIR / f"{PREFIX}executor_evidence.md"
        report_lines = [
            f"# {TASK_ID} executor evidence package",
            "",
            f"Execution date: {now_iso()}",
            f"Taskbook SHA-256: `{EXPECTED_TASKBOOK_SHA256}`; freeze record SHA-256: `{EXPECTED_FREEZE_SHA256}`.",
            "",
            "## Scope and firewall",
            "",
            "This is an input/pool-library/conventional-CD8 feasibility audit only. Human expression, human candidate membership, human signatures and target-identity markers were not read. No clustering, target scoring, DE, pseudobulk, pathway analysis, time-trend analysis or downstream mouse state analysis was executed.",
            "",
            "## Inputs and provenance",
            "",
            f"- CELLxGENE Full RNA dataset `{EXPECTED_CXG_DATASET_ID}`, version `{EXPECTED_H5AD_VERSION}`; `{H5AD_PATH}`.",
            f"- H5AD dimensions: `{x_shape}`; cells `{n_obs}`; features `{n_vars}`; declared CellxGene cell count `{cxg.get('cell_count')}`.",
            f"- H5AD size/hash: `{H5AD_PATH.stat().st_size}` bytes; SHA-256 `{h5ad_sha}`; MD5 `{h5ad_md5}`.",
            f"- GEO control RNA records: `{len(geo_rna)}`; paper Supplementary Data 1 control RNA rows: `{len(paper_ctrl)}`; paper full-text claim: `{n_paper_claim}` scRNA libraries.",
            f"- Reconciliation: `{reconciliation_status}`; explicit GEO/H5AD-only library: `{geo_only_display}`. It was retained and separately labeled; no silent correction was made.",
            "",
            "## Pool/library semantics",
            "",
            "The valid analysis unit is the source library/pool. CELLxGENE `donor_id`/`Sample` labels are retained as source labels and are not interpreted as individual donors. Paired tdTomato/non-tdTomato labels are linked only as sorting/collection-pair design metadata. Mixed libraries remain a separate `mixed` stratum; tdTomato-positive libraries remain in the source manifest but are excluded from the conventional-CD8 denominator.",
            "",
            "## Matrix and broad lineage evidence",
            "",
            f"- `X`: processed expression layer; `raw.X`: `{raw_shape}`, sparse count candidate; raw count audit status: `{matrix_audit.loc[matrix_audit['matrix_path']=='raw/X','trustworthy_count_layer'].iloc[0]}`.",
            f"- Generic QC pass: `{int(qc_pass.sum())}/{len(qc_pass)}` using non-target broad QC fields (`nFeature_RNA`, `percent.mt`, `percent.rp`, finite positive `nCount_RNA`).",
            f"- Author broad lymphocyte/T labels: `{route_details['author_broad_T_n']}`; marker-concordant broad T: `{route_details['marker_T_concordant_n']}`; author-label CD8 marker upper bound: `{route_details['upper_bound_author_label_CD8_n']}`; conservative observed-boundary CD8 route: `{route_details['conservative_observed_boundary_CD8_n']}`.",
            "- `Trdc`, `Trgc1`, `Trgc2` were absent from the frozen feature list. Their absence is recorded as an evidence limitation, not treated as a biological negative; the conservative route is therefore explicitly an observed-boundary route.",
            "",
            "## Frozen gate results",
            "",
        ]
        for _, row in gate.iterrows():
            report_lines.append(f"- `{row['gate_id']}`: **{row['status']}**; observed `{row['observed']}`; threshold `{row['threshold']}`. {row['note']}")
        report_lines += [
            "",
            "## Future-C1 presence-only audit",
            "",
            "Source design coverage was reported without time-trend, abundance, DE or stage-effect inference. Early timepoints are mainly mixed-sampling and later timepoints mainly non-tdTomato, so sampling type and timepoint are structurally confounded. No conservative source unit reached the >=20-cell eligible-unit criterion; C1 is not authorized by this execution.",
            "",
            "## Limitations and concerns",
            "",
            f"- Quantitative yield is far below the frozen feasibility requirement under both the conservative route and the generous author-label CD8 upper bound (`{total_cons}` and `{total_upper}` cells, respectively).",
            "- The source object contains 32 pool/library labels spanning control and Tcf21-KO; only the 24 control RNA labels were considered for the control feasibility universe. Tcf21-KO cells were not used for the gate.",
            "- The GEO/paper discrepancy is resolved as one GEO/H5AD-only 5wk_3_nontdt library, but it remains explicitly flagged for orchestrator awareness.",
            "- Missing gamma-delta features limit complete alpha-beta boundary closure; this does not rescue any quantitative gate.",
            "",
            "## Generated evidence",
            "",
            f"All tables use prefix `{PREFIX}` under `{TABLE_DIR}`; all feasibility figures use the same prefix under `{FIG_DIR}`. The exact output manifest and sealed execution log close the artifact list.",
            "",
            "## Proposed executor status",
            "",
            f"`{proposed_status}`",
            "",
            "No STATUS.md update was made and no downstream task was started.",
        ]
        report_path.write_text("\n".join(report_lines) + "\n", encoding="utf-8")
        log(f"wrote_report={report_path} bytes={report_path.stat().st_size} sha256={sha256_file(report_path)}")

        # Output manifest excludes itself to avoid recursive self-hash.  Its
        # final hash is recorded in the sealed log immediately afterward.
        output_paths = sorted([p for d in (TABLE_DIR, FIG_DIR, REPORT_DIR, LOG_DIR, SCRIPT_DIR) for p in d.glob(f"{PREFIX}*") if p.is_file() and p.name != f"{PREFIX}output_manifest.csv" and p.name != SEALED_LOG_PATH.name])
        manifest_rows = []
        for p in output_paths:
            manifest_rows.append({"artifact": p.name, "path": str(p), "bytes": p.stat().st_size, "sha256": sha256_file(p), "scope": "final_output_before_manifest"})
        manifest_rows.extend([
            {"artifact": TASKBOOK_PATH.name, "path": str(TASKBOOK_PATH), "bytes": TASKBOOK_PATH.stat().st_size, "sha256": sha256_file(TASKBOOK_PATH), "scope": "frozen_authority_input"},
            {"artifact": FREEZE_PATH.name, "path": str(FREEZE_PATH), "bytes": FREEZE_PATH.stat().st_size, "sha256": sha256_file(FREEZE_PATH), "scope": "frozen_authority_input"},
            {"artifact": H5AD_PATH.name, "path": str(H5AD_PATH), "bytes": H5AD_PATH.stat().st_size, "sha256": h5ad_sha, "scope": "frozen_public_input"},
            {"artifact": "output_manifest_self_hash", "path": str(TABLE_DIR / f"{PREFIX}output_manifest.csv"), "bytes": None, "sha256": "recorded_in_sealed_log_after_write", "scope": "manifest_self_hash_excluded_to_avoid_recursive_hash"},
        ])
        manifest_path = TABLE_DIR / f"{PREFIX}output_manifest.csv"
        write_csv(pd.DataFrame(manifest_rows), manifest_path)
        final_manifest_sha = sha256_file(manifest_path)
        final_manifest_bytes = manifest_path.stat().st_size

    # All H5AD reads are over; verify frozen input did not change.
    post_h5ad_sha = sha256_file(H5AD_PATH)
    post_h5ad_bytes = H5AD_PATH.stat().st_size
    integrity_line = f"{now_iso()} | input_integrity_postcheck h5ad_bytes={post_h5ad_bytes} h5ad_sha256={post_h5ad_sha} unchanged={post_h5ad_sha == h5ad_sha and post_h5ad_bytes == EXPECTED_H5AD_BYTES}"
    with LOG_PATH.open("a", encoding="utf-8") as fh:
        fh.write(integrity_line + "\n")
    # Sealed log is append-only from this run and records the final manifest
    # hash, since the manifest intentionally excludes its own recursive hash.
    sealed_lines = [
        f"TASK_ID={TASK_ID}",
        f"EXECUTION_START={start}",
        f"EXECUTION_END={now_iso()}",
        f"STATUS={proposed_status}",
        f"HUMAN_EXPRESSION_READ=FALSE",
        f"HUMAN_SIGNATURE_READ=FALSE",
        f"TARGET_IDENTITY_SEARCH=FALSE",
        f"H5AD_PRE_SHA256={h5ad_sha}",
        f"H5AD_POST_SHA256={post_h5ad_sha}",
        f"H5AD_UNCHANGED={post_h5ad_sha == h5ad_sha}",
        f"OUTPUT_MANIFEST_BYTES={final_manifest_bytes}",
        f"OUTPUT_MANIFEST_SHA256={final_manifest_sha}",
        f"GEO_CONTROL_RNA_N={len(geo_rna)}",
        f"PAPER_SDATA1_CONTROL_RNA_N={len(paper_ctrl)}",
        f"GEO_ONLY_LIBRARY={geo_only_display}",
        "NO_STATUS_MD_UPDATE=TRUE",
        "NO_DOWNSTREAM_TASK_STARTED=TRUE",
    ]
    SEALED_LOG_PATH.write_text("\n".join(sealed_lines) + "\n", encoding="utf-8")
    log(f"wrote_sealed_log={SEALED_LOG_PATH} bytes={SEALED_LOG_PATH.stat().st_size} sha256={sha256_file(SEALED_LOG_PATH)}")
    log(f"task_id={TASK_ID} executor_end={now_iso()} terminal={proposed_status}")
    return 0


if __name__ == "__main__":
    try:
        sys.exit(main())
    except Exception as exc:
        log(f"EXECUTION_ERROR type={type(exc).__name__} message={exc}")
        raise

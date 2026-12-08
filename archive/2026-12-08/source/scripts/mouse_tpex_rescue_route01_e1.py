#!/usr/bin/env python3
"""MOUSE-TPEX-RESCUE-ROUTE-01-E1.

Target-blind, server-side feasibility audit for GSE246779.

This script deliberately contains no human candidate input, no mouse target
program, and no target-directed score.  It performs only the frozen E1
metadata/modality/HTO/integer-count/ADT technical and lineage-only checks.
"""

from __future__ import annotations

import argparse
import csv
import datetime as dt
import gzip
import hashlib
import io
import json
import math
import os
import platform
import re
import shutil
import socket
import subprocess
import sys
import time
import urllib.request
from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path
from typing import Any, Iterable

import numpy as np
from scipy import sparse
from scipy.io import mmread


TASK_ID = "MOUSE-TPEX-RESCUE-ROUTE-01-E1"
DATASET = "GSE246779"
BASE_URL = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE246nnn/GSE246779"
PREFIX = "mouse_tpex_rescue_route01_e1_"
DEFAULT_ROOT = Path("/home/data/t130627/coronary_Tcell/mouse_tpex_rescue_route01/e1_gse246779")

MATRIX_PREFIXES = ["RBM022", "RBM023", "RBM024", "RBM025", "RBM032", "RBM033", "RBM042", "RBM043"]
SAMPLE_NUMBERS = [1, 2, 3]
MATRIX_EXTENSIONS = ["barcodes.tsv.gz", "features.tsv.gz", "matrix.mtx.gz"]

PREFIX_HINTS = {
    "RBM022": {"timepoint": 8, "fraction": "ZsGreen1+", "pair_group": "8-week"},
    "RBM023": {"timepoint": 8, "fraction": "ZsGreen1-", "pair_group": "8-week"},
    "RBM024": {"timepoint": 16, "fraction": "ZsGreen1+", "pair_group": "16-week"},
    "RBM025": {"timepoint": 16, "fraction": "ZsGreen1-", "pair_group": "16-week"},
    "RBM032": {"timepoint": 26, "fraction": "ZsGreen1+", "pair_group": "26-week"},
    "RBM033": {"timepoint": 26, "fraction": "ZsGreen1-", "pair_group": "26-week"},
    "RBM042": {"timepoint": 0, "fraction": "ZsGreen1+", "pair_group": "0-week"},
    "RBM043": {"timepoint": 0, "fraction": "ZsGreen1-", "pair_group": "0-week"},
}

REQUIRED_ADT_ALIASES = {
    "CD3": [r"^cd3$", r"^cd3e$", r"cd3complex"],
    "TCR_beta": [r"^tcrb$", r"tcr.?beta", r"tcrβ", r"^tcr$"],
    "CD8a": [r"^cd8a$", r"cd8.?alpha"],
    "CD8b": [r"^cd8b$", r"cd8.?beta"],
    "CD4": [r"^cd4$"],
    "NK1.1": [r"^nk1[.]?1$", r"nk1.?1"],
    "TCR_gammadelta": [r"^tcrgd$", r"tcr.?gamma.?delta", r"tcrγδ"],
    "CD44": [r"^cd44$"],
    "CD279_PD1": [r"^cd279$", r"pd.?1", r"pd1"],
    "Ly108_SLAMF6": [r"^ly108$", r"slamf6"],
    "CD366_TIM3": [r"^cd366$", r"tim.?3", r"tim3"],
    "CD223_LAG3": [r"^cd223$", r"lag.?3", r"lag3"],
    "CD69": [r"^cd69$"],
    "CD62L": [r"^cd62l$", r"sell"],
    "CXCR5": [r"^cxcr5$"],
    "CD11b": [r"^cd11b$", r"itgam"],
    "CD19": [r"^cd19(?:-|$)"],
    "B220": [r"^b220$", r"cd45r"],
}

REQUIRED_ADT_CHANNELS = [
    "CD3",
    "TCR_beta",
    "CD8a",
    "CD8b",
    "CD4",
    "NK1.1",
    "TCR_gammadelta",
    "CD44",
    "CD279_PD1",
    "Ly108_SLAMF6",
    "CD366_TIM3",
]
ANCHOR_ADT_CHANNELS = ["CD279_PD1", "Ly108_SLAMF6", "CD366_TIM3"]

RNA_GENE_GROUPS = {
    "t_lineage": ["Cd3d", "Cd3e", "Cd3g", "Trac", "Cd247"],
    "cd8": ["Cd8a", "Cd8b1"],
    "cd4": ["Cd4"],
    "treg": ["Foxp3", "Il2ra"],
    "gamma_delta": ["Trdc", "Trgc1", "Trgc2"],
    "nk": ["Ncr1", "Klrb1c", "Klrd1", "Tyrobp", "Fcer1g"],
    "b": ["Ms4a1", "Cd79a"],
    "myeloid": ["Lyz2", "S100a8", "S100a9"],
}


def utc_now() -> str:
    return dt.datetime.now(dt.timezone.utc).replace(microsecond=0).isoformat()


def sha256_file(path: Path, chunk: int = 1024 * 1024) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        while True:
            b = fh.read(chunk)
            if not b:
                break
            h.update(b)
    return h.hexdigest()


def md5_file(path: Path, chunk: int = 1024 * 1024) -> str:
    h = hashlib.md5()
    with path.open("rb") as fh:
        while True:
            b = fh.read(chunk)
            if not b:
                break
            h.update(b)
    return h.hexdigest()


def file_record(path: Path, source_url: str, source_type: str, accession: str, retrieval_date: str) -> dict[str, Any]:
    return {
        "source_type": source_type,
        "dataset": DATASET,
        "accession": accession,
        "source_url": source_url,
        "retrieval_date_utc": retrieval_date,
        "local_path": str(path),
        "bytes": path.stat().st_size,
        "sha256": sha256_file(path),
    }


def write_csv(path: Path, rows: list[dict[str, Any]], fieldnames: list[str] | None = None, refuse_existing: bool = False) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    if refuse_existing and path.exists():
        raise RuntimeError(f"Refusing to overwrite existing artifact: {path}")
    if fieldnames is None:
        keys: list[str] = []
        seen: set[str] = set()
        for row in rows:
            for key in row:
                if key not in seen:
                    keys.append(key)
                    seen.add(key)
        fieldnames = keys
    with path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fieldnames, extrasaction="ignore")
        writer.writeheader()
        for row in rows:
            writer.writerow({k: row.get(k, "") for k in fieldnames})


def safe_float(x: float) -> str:
    if not np.isfinite(x):
        return ""
    return f"{float(x):.8g}"


class AuditLogger:
    def __init__(self, path: Path):
        self.path = path
        self.path.parent.mkdir(parents=True, exist_ok=True)
        self.fh = path.open("w", encoding="utf-8")

    def write(self, message: str) -> None:
        line = f"[{utc_now()}] {message}"
        print(line, flush=True)
        self.fh.write(line + "\n")
        self.fh.flush()

    def close(self) -> None:
        self.fh.flush()
        self.fh.close()


def parse_family_soft(path: Path) -> list[dict[str, Any]]:
    opener = gzip.open if path.suffix == ".gz" else open
    records: list[dict[str, Any]] = []
    current: dict[str, Any] | None = None

    def flush() -> None:
        nonlocal current
        if current and current.get("geo_accession"):
            records.append(current)
        current = None

    with opener(path, "rt", encoding="utf-8", errors="replace") as fh:
        for raw in fh:
            line = raw.rstrip("\n\r")
            if line.startswith("^SAMPLE = "):
                flush()
                current = {"geo_accession": line.split("=", 1)[1].strip()}
                continue
            if current is None or not line.startswith("!Sample_") or " = " not in line:
                continue
            key, value = line.split(" = ", 1)
            key = key.removeprefix("!Sample_")
            if key in {"characteristics_ch1", "relation", "supplementary_file"} or key.startswith("characteristics_ch1"):
                current.setdefault(key, []).append(value)
            else:
                current[key] = value
    flush()
    return records


def parse_characteristics(record: dict[str, Any]) -> dict[str, str]:
    out: dict[str, str] = {}
    for value in record.get("characteristics_ch1", []):
        if ":" in value:
            key, val = value.split(":", 1)
            out[key.strip().lower()] = val.strip()
    return out


def extract_relation(record: dict[str, Any], prefix: str) -> tuple[str, str]:
    for value in record.get("relation", []):
        if value.startswith(prefix + ":"):
            url = value.split(":", 1)[1].strip()
            return url.rstrip("/").split("/")[-1], url
    return "", ""


def normalize_name(value: str) -> str:
    return re.sub(r"[^a-z0-9αβγδεζηθικλμνξοπρστυφχψω]", "", value.lower())


def load_features(path: Path) -> list[dict[str, str]]:
    rows: list[dict[str, str]] = []
    with gzip.open(path, "rt", encoding="utf-8", errors="replace", newline="") as fh:
        for i, line in enumerate(fh):
            fields = line.rstrip("\r\n").split("\t")
            if len(fields) < 3:
                fields += [""] * (3 - len(fields))
            rows.append({"feature_index": str(i), "feature_id": fields[0], "feature_name": fields[1], "feature_type": fields[2]})
    return rows


def load_barcodes(path: Path) -> list[str]:
    with gzip.open(path, "rt", encoding="utf-8", errors="replace") as fh:
        return [line.rstrip("\r\n") for line in fh]


def match_alias(name: str, aliases: list[str]) -> bool:
    norm = normalize_name(name)
    raw = name.lower()
    for alias in aliases:
        if re.search(alias, raw, flags=re.IGNORECASE) or re.search(alias, norm, flags=re.IGNORECASE):
            return True
    return False


def resolve_adt(features: list[dict[str, str]]) -> tuple[dict[str, list[int]], dict[str, list[str]], list[int]]:
    adt_rows = [row for row in features if row["feature_type"].lower() == "antibody capture"]
    mapping: dict[str, list[int]] = {}
    names: dict[str, list[str]] = {}
    for channel, aliases in REQUIRED_ADT_ALIASES.items():
        hits = [int(row["feature_index"]) for row in adt_rows if match_alias(row["feature_name"], aliases) or match_alias(row["feature_id"], aliases)]
        mapping[channel] = hits
        names[channel] = [features[i]["feature_name"] for i in hits]
    isotype_rows = [int(row["feature_index"]) for row in adt_rows if re.search(r"isotype|igg|igm|iga|control", row["feature_name"], flags=re.IGNORECASE)]
    return mapping, names, isotype_rows


def resolve_rna(features: list[dict[str, str]]) -> dict[str, list[int]]:
    index: dict[str, list[int]] = defaultdict(list)
    for row in features:
        if row["feature_type"].lower() == "gene expression":
            index[row["feature_name"].lower()].append(int(row["feature_index"]))
            index[row["feature_id"].lower()].append(int(row["feature_index"]))
    out: dict[str, list[int]] = {}
    for group, genes in RNA_GENE_GROUPS.items():
        rows: list[int] = []
        for gene in genes:
            rows.extend(index.get(gene.lower(), []))
        out[group] = sorted(set(rows))
    return out


def download_one(url: str, path: Path, logger: AuditLogger, attempts: int = 4) -> None:
    if path.exists() and path.stat().st_size > 0:
        try:
            with gzip.open(path, "rb") as fh:
                head = fh.read(64)
            if head:
                logger.write(f"DOWNLOAD_SKIP existing_nonempty {path.name} bytes={path.stat().st_size}")
                return
        except Exception:
            logger.write(f"DOWNLOAD_REPAIR invalid_gzip {path.name}")
    tmp = path.with_name(path.name + ".part")
    for attempt in range(1, attempts + 1):
        try:
            if tmp.exists():
                tmp.unlink()
            request = urllib.request.Request(url, headers={"User-Agent": "GSE246779-E1-feasibility-audit/1.0"})
            with urllib.request.urlopen(request, timeout=300) as response, tmp.open("wb") as out:
                while True:
                    block = response.read(1024 * 1024)
                    if not block:
                        break
                    out.write(block)
            if tmp.stat().st_size == 0:
                raise RuntimeError("zero-byte download")
            os.replace(tmp, path)
            logger.write(f"DOWNLOAD_OK {path.name} bytes={path.stat().st_size} attempt={attempt}")
            return
        except Exception as exc:
            logger.write(f"DOWNLOAD_ERROR {path.name} attempt={attempt} error={type(exc).__name__}:{exc}")
            if attempt == attempts:
                raise
            time.sleep(min(60, 2 ** attempt))


def download_inputs(root: Path, logger: AuditLogger) -> None:
    metadata = root / "metadata"
    inputs = root / "inputs"
    metadata.mkdir(parents=True, exist_ok=True)
    inputs.mkdir(parents=True, exist_ok=True)
    jobs: list[tuple[str, Path]] = [
        (f"{BASE_URL}/soft/GSE246779_family.soft.gz", metadata / "GSE246779_family.soft.gz"),
        (f"{BASE_URL}/miniml/GSE246779_family.xml.tgz", metadata / "GSE246779_family.xml.tgz"),
        (f"{BASE_URL}/matrix/GSE246779_series_matrix.txt.gz", metadata / "GSE246779_series_matrix.txt.gz"),
    ]
    for prefix in MATRIX_PREFIXES:
        for sample in SAMPLE_NUMBERS:
            for ext in MATRIX_EXTENSIONS:
                name = f"GSE246779_{prefix}_sample{sample}_{ext}"
                jobs.append((f"{BASE_URL}/suppl/{name}", inputs / name))
    logger.write(f"DOWNLOAD_PLAN n_files={len(jobs)} workers=4")
    with ThreadPoolExecutor(max_workers=4) as pool:
        futures = [pool.submit(download_one, url, path, logger) for url, path in jobs]
        for fut in as_completed(futures):
            fut.result()
    logger.write("DOWNLOAD_COMPLETE")


def build_metadata(root: Path, logger: AuditLogger) -> tuple[list[dict[str, Any]], dict[str, dict[str, Any]], dict[str, list[dict[str, str]]]]:
    soft = root / "metadata" / "GSE246779_family.soft.gz"
    records = parse_family_soft(soft)
    if len(records) != 24:
        raise RuntimeError(f"Expected 24 GSM records, found {len(records)}")
    map_rows: list[dict[str, Any]] = []
    grouped: dict[str, dict[str, Any]] = {}
    for record in records:
        gsm = record["geo_accession"]
        chars = parse_characteristics(record)
        title = record.get("title", "")
        # GEO's family SOFT uses title and characteristics; use both, never filename order alone.
        title_match = re.search(r"\[(RBM\d{3})([FM])?\]", title)
        if not title_match:
            raise RuntimeError(f"Cannot reconcile RBM prefix from GEO title for {gsm}: {title}")
        base = title_match.group(1)
        suffix = title_match.group(2) or ""
        time_match = re.search(r"(\d+)\s*-?week", chars.get("time", title), flags=re.IGNORECASE)
        timepoint = int(time_match.group(1)) if time_match else PREFIX_HINTS.get(base, {}).get("timepoint", "")
        fraction = "ZsGreen1+" if "positive" in chars.get("lineage", "").lower() or "zsgreen1+" in title.lower() else "ZsGreen1-"
        library_type = chars.get("library type", "")
        biosample_acc, biosample_url = extract_relation(record, "BioSample")
        sra_acc, sra_url = extract_relation(record, "SRA")
        tags = chars.get("antibodies/tags", "")
        if library_type.upper() == "HTO":
            expected_tags = [x.strip() for x in re.split(r"[,;]", tags) if x.strip()]
        else:
            expected_tags = []
        row = {
            "dataset": DATASET,
            "gsm": gsm,
            "title": title,
            "rbm_base_prefix": base,
            "geo_suffix": suffix,
            "timepoint_week": timepoint,
            "fraction": fraction,
            "tissue": chars.get("tissue", ""),
            "genotype": chars.get("genotype", ""),
            "diet": chars.get("diet", ""),
            "lineage": chars.get("lineage", ""),
            "library_type": library_type,
            "antibodies_or_tags": tags,
            "expected_hto_tags": ";".join(expected_tags),
            "biosample": biosample_acc,
            "biosample_url": biosample_url,
            "sra": sra_acc,
            "sra_url": sra_url,
            "source_url": "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=" + gsm,
        }
        map_rows.append(row)
        grouped.setdefault(base, {"base": base, "timepoint": timepoint, "fraction": fraction, "records": []})["records"].append(row)
    for base, info in sorted(grouped.items()):
        records_by_type = Counter(r["library_type"].lower() for r in info["records"])
        if records_by_type != Counter({"mrna": 1, "adt": 1, "hto": 1}):
            raise RuntimeError(f"GEO modality closure failed for {base}: {records_by_type}")
        info["expected_tags"] = next(r["expected_hto_tags"].split(";") for r in info["records"] if r["library_type"].upper() == "HTO")
        info["expected_tags"] = [x for x in info["expected_tags"] if x]
    if sorted(grouped) != sorted(MATRIX_PREFIXES):
        raise RuntimeError(f"GEO prefixes {sorted(grouped)} do not match frozen matrix prefixes {MATRIX_PREFIXES}")
    modality_rows: list[dict[str, Any]] = []
    for base in MATRIX_PREFIXES:
        info = grouped[base]
        rec_by_type = {r["library_type"].lower(): r for r in info["records"]}
        for sample in SAMPLE_NUMBERS:
            matrix_name = f"GSE246779_{base}_sample{sample}_matrix.mtx.gz"
            modality_rows.append({
                "dataset": DATASET,
                "rbm_base_prefix": base,
                "timepoint_week": info["timepoint"],
                "fraction": info["fraction"],
                "matrix_library_id": f"{base}_sample{sample}",
                "matrix_file": matrix_name,
                "matrix_contents": "joint GEX+ADT+HTO feature-barcode matrix",
                "matrix_index_semantics": "processed Cell Ranger sample output; biological unit assigned from HTO dominant-tag evidence, not filename order",
                "gsm_mrna": rec_by_type["mrna"]["gsm"],
                "gsm_adt": rec_by_type["adt"]["gsm"],
                "gsm_hto": rec_by_type["hto"]["gsm"],
                "expected_hto_tags": ";".join(info["expected_tags"]),
                "mapping_evidence": "GEO family SOFT library_type + RBM title; sample1/2/3 retained as technical matrix identifiers, no filename-order assumption",
            })
    write_csv(root / "results" / "tables" / f"{PREFIX}geo_sra_gsm_map.csv", map_rows)
    write_csv(root / "results" / "tables" / f"{PREFIX}modality_semantics.csv", modality_rows)
    logger.write(f"METADATA_CLOSED gsm=24 biological_fraction_sources={len(grouped)} modality_roles=3_per_source")
    return map_rows, grouped, {base: info["records"] for base, info in grouped.items()}


def build_public_manifest(root: Path, logger: AuditLogger) -> list[dict[str, Any]]:
    retrieval = utc_now()
    rows: list[dict[str, Any]] = []
    metadata_files = [
        (root / "metadata" / "GSE246779_family.soft.gz", f"{BASE_URL}/soft/GSE246779_family.soft.gz", "GEO_family_SOFT", "GSE246779"),
        (root / "metadata" / "GSE246779_family.xml.tgz", f"{BASE_URL}/miniml/GSE246779_family.xml.tgz", "GEO_family_MINiML", "GSE246779"),
        (root / "metadata" / "GSE246779_series_matrix.txt.gz", f"{BASE_URL}/matrix/GSE246779_series_matrix.txt.gz", "GEO_series_matrix", "GSE246779"),
    ]
    for path, url, stype, acc in metadata_files:
        if not path.exists():
            raise FileNotFoundError(path)
        rows.append(file_record(path, url, stype, acc, retrieval))
    for prefix in MATRIX_PREFIXES:
        for sample in SAMPLE_NUMBERS:
            for ext in MATRIX_EXTENSIONS:
                name = f"GSE246779_{prefix}_sample{sample}_{ext}"
                path = root / "inputs" / name
                if not path.exists():
                    raise FileNotFoundError(path)
                rows.append(file_record(path, f"{BASE_URL}/suppl/{name}", "GEO_supplementary_processed_matrix", name, retrieval))
    write_csv(root / "results" / "tables" / f"{PREFIX}public_input_manifest.csv", rows)
    logger.write(f"PUBLIC_MANIFEST_CLOSED n_files={len(rows)}")
    return rows


def write_lineage_definition(root: Path, logger: AuditLogger) -> str:
    rows = [
        {"rule_id": "E1_HTO_01", "domain": "HTO_demux", "exact_rule": "top_count >= 10 and top_count / second_count >= 2.0 => singlet; top_count >= 10 and ratio < 2.0 => doublet; top_count < 10 => negative", "threshold": "top_count=10; ratio=2.0", "missing_feature_behavior": "missing HTO layer is an input conflict; no silent substitution", "manual_deletion": "FALSE"},
        {"rule_id": "E1_HTO_02", "domain": "HTO_sample_mapping", "exact_rule": "each processed sample1/2/3 output is mapped to the HTO tag with the largest singlet count only when dominant_tag_share >= 0.80 and the mapped tag is in the GEO HTO record; otherwise mapping remains unresolved", "threshold": "dominant_tag_share=0.80", "missing_feature_behavior": "unresolved mapping stops before conventional-CD8 yield", "manual_deletion": "FALSE"},
        {"rule_id": "E1_ROUTE_01", "domain": "normalization", "exact_rule": "binary lineage calls use raw nonnegative integer counts > 0; log1p(CP10K) and ADT CLR are descriptive QC only", "threshold": "raw count > 0", "missing_feature_behavior": "missing marker counts as absent for a call and is separately recorded; missing required ADT channel fails I3", "manual_deletion": "FALSE"},
        {"rule_id": "E1_ROUTE_02", "domain": "T_lineage", "exact_rule": "T RNA hit count >= 2 among Cd3d/Cd3e/Cd3g/Trac/Cd247 AND at least one CD3/TCR_beta ADT hit", "threshold": "RNA >=2; ADT >=1", "missing_feature_behavior": "as above", "manual_deletion": "FALSE"},
        {"rule_id": "E1_ROUTE_03", "domain": "CD8_alpha_beta", "exact_rule": "Cd8a/Cd8b1 RNA hit >=1 AND CD8a/CD8b ADT hit >=1 AND (CD8b present in either modality OR total CD8 evidence units >=3); Cd8a alone in one layer is insufficient", "threshold": "RNA >=1; ADT >=1; CD8b-or-total>=3", "missing_feature_behavior": "dropout is not converted into exclusion when other concordant evidence is present; missing required ADT channel is a gate issue", "manual_deletion": "FALSE"},
        {"rule_id": "E1_ROUTE_04", "domain": "hard_exclusion", "exact_rule": "exclude CD4/Treg, NK/NKT-like, gamma-delta, B, myeloid or cross-lineage cells using RNA/ADT P10 lineage markers; no target markers", "threshold": "any hard exclusion flag", "missing_feature_behavior": "missing non-required exclusion marker is absent and logged", "manual_deletion": "FALSE"},
        {"rule_id": "E1_ROUTE_05", "domain": "eligible_universe", "exact_rule": "eligible conventional CD8 count = HTO singlet AND ZsGreen1- non-SMC fraction AND T lineage AND CD8 alpha-beta AND no hard exclusion", "threshold": "deterministic conjunction", "missing_feature_behavior": "unresolved metadata stops before yield", "manual_deletion": "FALSE"},
        {"rule_id": "E1_SCOPE_01", "domain": "scope_firewall", "exact_rule": "P1-P11, human 127/473, mouse target programs, target gating, stage trend, DE, TCR and C1 are inaccessible", "threshold": "not applicable", "missing_feature_behavior": "not applicable", "manual_deletion": "FALSE"},
    ]
    path = root / "results" / "tables" / f"{PREFIX}lineage_route_definition.csv"
    write_csv(path, rows)
    digest = sha256_file(path)
    logger.write(f"LINEAGE_ROUTE_SEALED path={path} sha256={digest}")
    (root / "audit" / "lineage_route_definition.sha256").write_text(f"{digest}  {path}\n", encoding="utf-8")
    return digest


def build_feature_inventory(root: Path, logger: AuditLogger) -> tuple[list[dict[str, Any]], list[dict[str, str]], dict[str, list[int]], dict[str, list[str]], dict[str, list[int]]]:
    rows: list[dict[str, Any]] = []
    catalog: dict[tuple[str, str, str], dict[str, Any]] = {}
    first_features: list[dict[str, str]] | None = None
    reference_signature = ""
    adt_map: dict[str, list[int]] = {}
    adt_names: dict[str, list[str]] = {}
    rna_map: dict[str, list[int]] = {}
    for prefix in MATRIX_PREFIXES:
        for sample in SAMPLE_NUMBERS:
            name = f"GSE246779_{prefix}_sample{sample}"
            feature_path = root / "inputs" / f"{name}_features.tsv.gz"
            features = load_features(feature_path)
            sig = hashlib.sha256("\n".join(f"{x['feature_id']}\t{x['feature_name']}\t{x['feature_type']}" for x in features).encode()).hexdigest()
            if not reference_signature:
                reference_signature = sig
                first_features = features
                adt_map, adt_names, _ = resolve_adt(features)
                rna_map = resolve_rna(features)
            duplicate_ids = len(features) - len({x["feature_id"] for x in features})
            duplicate_names = len(features) - len({x["feature_name"] for x in features})
            by_type = Counter(x["feature_type"] for x in features)
            for ftype, n in sorted(by_type.items()):
                rows.append({
                    "dataset": DATASET,
                    "matrix_library_id": name,
                    "feature_type": ftype,
                    "n_features": n,
                    "n_unique_feature_ids": len({x["feature_id"] for x in features if x["feature_type"] == ftype}),
                    "n_unique_feature_names": len({x["feature_name"] for x in features if x["feature_type"] == ftype}),
                    "duplicate_feature_ids_total": duplicate_ids,
                    "duplicate_feature_names_total": duplicate_names,
                    "feature_catalog_sha256": sig,
                })
            for feature in features:
                key = (feature["feature_id"], feature["feature_name"], feature["feature_type"])
                catalog.setdefault(key, {**feature, "n_input_libraries": 0, "input_libraries": []})
                catalog[key]["n_input_libraries"] += 1
                catalog[key]["input_libraries"].append(name)
    if first_features is None:
        raise RuntimeError("No feature files found")
    catalog_rows = []
    for value in catalog.values():
        catalog_rows.append({
            "feature_id": value["feature_id"],
            "feature_name": value["feature_name"],
            "feature_type": value["feature_type"],
            "n_input_libraries": value["n_input_libraries"],
            "input_libraries": ";".join(value["input_libraries"][:10]) + (";..." if len(value["input_libraries"]) > 10 else ""),
        })
    table_dir = root / "results" / "tables"
    write_csv(table_dir / f"{PREFIX}feature_inventory.csv", rows)
    write_csv(table_dir / f"{PREFIX}feature_inventory_catalog.csv", catalog_rows)
    logger.write(f"FEATURE_INVENTORY_CLOSED libraries=24 catalog_features={len(catalog)} feature_signature={reference_signature}")
    return rows, first_features, adt_map, adt_names, rna_map


def read_matrix(root: Path, prefix: str, sample: int) -> tuple[list[dict[str, str]], list[str], sparse.csr_matrix]:
    stem = f"GSE246779_{prefix}_sample{sample}"
    features = load_features(root / "inputs" / f"{stem}_features.tsv.gz")
    barcodes = load_barcodes(root / "inputs" / f"{stem}_barcodes.tsv.gz")
    with gzip.open(root / "inputs" / f"{stem}_matrix.mtx.gz", "rb") as fh:
        matrix = mmread(fh)
    if not sparse.issparse(matrix):
        matrix = sparse.coo_matrix(matrix)
    matrix = matrix.tocsr()
    if matrix.shape != (len(features), len(barcodes)):
        raise RuntimeError(f"Dimension mismatch {stem}: matrix={matrix.shape} features={len(features)} barcodes={len(barcodes)}")
    return features, barcodes, matrix


def hto_pass(root: Path, grouped: dict[str, dict[str, Any]], logger: AuditLogger, feature_template: list[dict[str, str]]) -> tuple[dict[str, Any], list[dict[str, Any]], dict[str, dict[str, Any]]]:
    hto_index = [int(x["feature_index"]) for x in feature_template if x["feature_type"].lower() == "multiplexing capture"]
    hto_names = [feature_template[i]["feature_name"] for i in hto_index]
    if not hto_index:
        raise RuntimeError("No Multiplexing Capture features found")
    unit_assignments: dict[str, dict[str, Any]] = {}
    matrix_mapping: dict[str, dict[str, Any]] = {}
    qc_rows: list[dict[str, Any]] = []
    for prefix in MATRIX_PREFIXES:
        for sample in SAMPLE_NUMBERS:
            stem = f"GSE246779_{prefix}_sample{sample}"
            _, barcodes, matrix = read_matrix(root, prefix, sample)
            hto = matrix[hto_index, :].toarray().astype(np.int64, copy=False)
            order = np.argsort(hto, axis=0)
            top_idx = order[-1, :]
            second_idx = order[-2, :] if hto.shape[0] >= 2 else np.zeros(hto.shape[1], dtype=int)
            top = hto[top_idx, np.arange(hto.shape[1])]
            second = hto[second_idx, np.arange(hto.shape[1])]
            ratio = np.divide(top.astype(float), second.astype(float), out=np.full(top.shape, np.inf), where=second > 0)
            singlet = (top >= 10) & (ratio >= 2.0)
            doublet = (top >= 10) & ~singlet
            negative = top < 10
            tags = np.array([hto_names[i] for i in top_idx], dtype=object)
            class_code = np.where(singlet, "singlet", np.where(doublet, "doublet", "negative"))
            unit_assignments[stem] = {
                "barcodes": barcodes,
                "tags": tags,
                "class_code": class_code,
                "top": top,
                "second": second,
                "ratio": ratio,
                "hto_total": hto.sum(axis=0),
                "top_tag_counts": Counter(str(x) for x in tags[singlet]),
                "hto_feature_names": hto_names,
                "hto_feature_nonzero": (hto > 0).sum(axis=1),
            }
            n = len(barcodes)
            tag_counts = Counter(str(x) for x in tags[singlet])
            dominant_tag, dominant_count = (tag_counts.most_common(1)[0] if tag_counts else ("", 0))
            dominant_share = dominant_count / int(singlet.sum()) if int(singlet.sum()) else 0.0
            expected_tags = set(grouped[prefix]["expected_tags"])
            matrix_mapping[stem] = {
                "dominant_tag": dominant_tag,
                "dominant_count": dominant_count,
                "dominant_share": dominant_share,
                "expected_tags": expected_tags,
                "mapping_status": "PASS" if dominant_tag in expected_tags and dominant_share >= 0.80 else "UNRESOLVED",
            }
            for cls, mask in [("singlet", singlet), ("doublet", doublet), ("negative", negative)]:
                qc_rows.append({
                    "scope": "matrix_library",
                    "matrix_library_id": stem,
                    "rbm_base_prefix": prefix,
                    "timepoint_week": grouped[prefix]["timepoint"],
                    "fraction": grouped[prefix]["fraction"],
                    "hto_tag": "",
                    "classification": cls,
                    "n_cells": int(mask.sum()),
                    "proportion": safe_float(mask.mean() if n else np.nan),
                    "top_count_threshold": 10,
                    "top_second_ratio_threshold": 2.0,
                    "mapped_hto_tag": dominant_tag,
                    "dominant_tag_share": safe_float(dominant_share),
                })
            for tag, count in sorted(Counter(str(x) for x in tags[singlet]).items()):
                qc_rows.append({
                    "scope": "matrix_library_singlet_tag",
                    "matrix_library_id": stem,
                    "rbm_base_prefix": prefix,
                    "timepoint_week": grouped[prefix]["timepoint"],
                    "fraction": grouped[prefix]["fraction"],
                    "hto_tag": tag,
                    "classification": "singlet",
                    "n_cells": int(count),
                    "proportion": safe_float(count / n if n else np.nan),
                    "top_count_threshold": 10,
                    "top_second_ratio_threshold": 2.0,
                })
            logger.write(f"HTO_PASS {stem} cells={n} singlet={int(singlet.sum())} doublet={int(doublet.sum())} negative={int(negative.sum())} tags={','.join(sorted(set(tags[singlet])))}")
    # Aggregate HTO rates by biological fraction source.
    by_fraction: dict[tuple[int, str], Counter] = defaultdict(Counter)
    by_tag: dict[tuple[int, str], Counter] = defaultdict(Counter)
    for stem, data in unit_assignments.items():
        prefix = next(p for p in MATRIX_PREFIXES if stem.startswith(f"GSE246779_{p}_"))
        key = (int(grouped[prefix]["timepoint"]), grouped[prefix]["fraction"])
        by_fraction[key]["total"] += len(data["barcodes"])
        by_fraction[key]["singlet"] += int((data["class_code"] == "singlet").sum())
        by_fraction[key]["doublet"] += int((data["class_code"] == "doublet").sum())
        by_fraction[key]["negative"] += int((data["class_code"] == "negative").sum())
        by_tag[key].update(data["top_tag_counts"])
    for (timepoint, fraction), counts in sorted(by_fraction.items()):
        for cls in ["singlet", "doublet", "negative"]:
            qc_rows.append({
                "scope": "timepoint_fraction",
                "matrix_library_id": "",
                "rbm_base_prefix": "",
                "timepoint_week": timepoint,
                "fraction": fraction,
                "hto_tag": "",
                "classification": cls,
                "n_cells": counts[cls],
                "proportion": safe_float(counts[cls] / counts["total"] if counts["total"] else np.nan),
                "top_count_threshold": 10,
                "top_second_ratio_threshold": 2.0,
            })
        for tag, count in sorted(by_tag[(timepoint, fraction)].items()):
            qc_rows.append({
                "scope": "timepoint_fraction_singlet_tag",
                "matrix_library_id": "",
                "rbm_base_prefix": "",
                "timepoint_week": timepoint,
                "fraction": fraction,
                "hto_tag": tag,
                "classification": "singlet",
                "n_cells": count,
                "proportion": safe_float(count / counts["total"] if counts["total"] else np.nan),
                "top_count_threshold": 10,
                "top_second_ratio_threshold": 2.0,
            })
    write_csv(root / "results" / "tables" / f"{PREFIX}hto_demux_qc.csv", qc_rows)
    # Reconcile observed HTO singlet tags against GEO HTO records, without filename-order assumptions.
    map_rows: list[dict[str, Any]] = []
    observed_by_prefix: dict[str, set[str]] = defaultdict(set)
    for stem, data in unit_assignments.items():
        prefix = next(p for p in MATRIX_PREFIXES if stem.startswith(f"GSE246779_{p}_"))
        observed_by_prefix[prefix].update(str(x) for x in data["tags"][data["class_code"] == "singlet"])
    for prefix in MATRIX_PREFIXES:
        info = grouped[prefix]
        expected = set(info["expected_tags"])
        observed = observed_by_prefix[prefix]
        matrix_rows_for_prefix = [r for stem, r in matrix_mapping.items() if stem.startswith(f"GSE246779_{prefix}_")]
        mapped_tags = [r["dominant_tag"] for r in matrix_rows_for_prefix if r["mapping_status"] == "PASS"]
        status = "PASS" if expected == set(mapped_tags) and len(mapped_tags) == 3 and len(set(mapped_tags)) == 3 else "UNRESOLVED"
        map_rows.append({
            "dataset": DATASET,
            "timepoint_week": info["timepoint"],
            "rbm_base_prefix": prefix,
            "fraction": info["fraction"],
            "expected_tags_from_GEO": ";".join(sorted(expected)),
            "observed_singlet_tags": ";".join(sorted(observed)),
            "n_expected_tags": len(expected),
            "n_observed_singlet_tags": len(observed),
            "mouse_units_expected_in_fraction": len(expected),
            "matrix_library_ids": ";".join(sorted(stem for stem in matrix_mapping if stem.startswith(f"GSE246779_{prefix}_"))),
            "matrix_to_hto_mapping": ";".join(f"{stem}={matrix_mapping[stem]['dominant_tag']}({matrix_mapping[stem]['dominant_share']:.3f})" for stem in sorted(matrix_mapping) if stem.startswith(f"GSE246779_{prefix}_")),
            "mapping_status": status,
            "mapping_rule": "timepoint x HTO tag; sample1/2/3 mapped to dominant HTO tag only when share >=0.80; no filename-order assumption",
        })
        for stem in sorted(matrix_mapping):
            if not stem.startswith(f"GSE246779_{prefix}_"):
                continue
            mm = matrix_mapping[stem]
            map_rows.append({
                "dataset": DATASET,
                "timepoint_week": info["timepoint"],
                "rbm_base_prefix": prefix,
                "fraction": info["fraction"],
                "matrix_library_id": stem,
                "expected_tags_from_GEO": ";".join(sorted(expected)),
                "observed_singlet_tags": ";".join(sorted(observed)),
                "n_expected_tags": len(expected),
                "n_observed_singlet_tags": len(observed),
                "mapped_hto_tag": mm["dominant_tag"],
                "dominant_tag_count": mm["dominant_count"],
                "dominant_tag_share": safe_float(mm["dominant_share"]),
                "mapping_status": mm["mapping_status"],
                "mapping_rule": "dominant singlet HTO tag with predeclared share >=0.80",
            })
    for timepoint in sorted({int(grouped[p]["timepoint"]) for p in MATRIX_PREFIXES}):
        pos = next(p for p in MATRIX_PREFIXES if grouped[p]["timepoint"] == timepoint and grouped[p]["fraction"] == "ZsGreen1+")
        neg = next(p for p in MATRIX_PREFIXES if grouped[p]["timepoint"] == timepoint and grouped[p]["fraction"] == "ZsGreen1-")
        expected = set(grouped[pos]["expected_tags"]) | set(grouped[neg]["expected_tags"])
        observed = observed_by_prefix[pos] | observed_by_prefix[neg]
        for tag in sorted(expected | observed):
            map_rows.append({
                "dataset": DATASET,
                "timepoint_week": timepoint,
                "rbm_base_prefix": f"{pos}+{neg}",
                "fraction": "paired_timepoint_summary",
                "expected_tags_from_GEO": ";".join(sorted(expected)),
                "observed_singlet_tags": ";".join(sorted(observed)),
                "n_expected_tags": len(expected),
                "n_observed_singlet_tags": len(observed),
                "mouse_unit_id": f"{timepoint}w_{tag}",
                "hto_tag": tag,
                "mapping_status": "PASS" if expected == observed and len(expected) == 3 else "UNRESOLVED",
                "mapping_rule": "unique biological unit is timepoint x HTO tag after documentary reconciliation",
            })
    write_csv(root / "results" / "tables" / f"{PREFIX}mouse_hto_map.csv", map_rows)
    pairing_rows: list[dict[str, Any]] = []
    mapped_by_prefix: dict[str, dict[str, list[str]]] = defaultdict(lambda: defaultdict(list))
    for stem, mm in matrix_mapping.items():
        prefix = next(p for p in MATRIX_PREFIXES if stem.startswith(f"GSE246779_{p}_"))
        if mm["mapping_status"] == "PASS":
            mapped_by_prefix[prefix][mm["dominant_tag"]].append(stem)
    for timepoint in sorted({int(grouped[p]["timepoint"]) for p in MATRIX_PREFIXES}):
        pos = next(p for p in MATRIX_PREFIXES if grouped[p]["timepoint"] == timepoint and grouped[p]["fraction"] == "ZsGreen1+")
        neg = next(p for p in MATRIX_PREFIXES if grouped[p]["timepoint"] == timepoint and grouped[p]["fraction"] == "ZsGreen1-")
        tags = sorted(set(grouped[pos]["expected_tags"]) | set(grouped[neg]["expected_tags"]) | observed_by_prefix[pos] | observed_by_prefix[neg])
        for tag in tags:
            pair_status = "PASS" if tag in set(grouped[pos]["expected_tags"]) and tag in set(grouped[neg]["expected_tags"]) and len(mapped_by_prefix[pos].get(tag, [])) == 1 and len(mapped_by_prefix[neg].get(tag, [])) == 1 else "UNRESOLVED"
            pairing_rows.append({
                "dataset": DATASET,
                "timepoint_week": timepoint,
                "mouse_unit_id": f"{timepoint}w_{tag}",
                "hto_tag": tag,
                "positive_rbm_prefix": pos,
                "negative_rbm_prefix": neg,
                "positive_matrix_library_id": ";".join(mapped_by_prefix[pos].get(tag, [])),
                "negative_matrix_library_id": ";".join(mapped_by_prefix[neg].get(tag, [])),
                "positive_fraction": "ZsGreen1+",
                "negative_fraction": "ZsGreen1-",
                "pairing_status": pair_status,
                "interpretation": "paired fractions from one timepoint x HTO-defined mouse; not independent replicates",
            })
    write_csv(root / "results" / "tables" / f"{PREFIX}paired_fraction_map.csv", pairing_rows)
    matrix_mapping_ok = all(r["mapping_status"] == "PASS" for r in matrix_mapping.values()) and len(matrix_mapping) == 24
    prefix_mapping_ok = all(r.get("mapping_status") == "PASS" for r in map_rows if r.get("fraction") in {"ZsGreen1+", "ZsGreen1-"} and r.get("matrix_library_id", "") == "")
    mapping_closed = matrix_mapping_ok and prefix_mapping_ok and len(pairing_rows) == 12 and all(r["pairing_status"] == "PASS" for r in pairing_rows)
    summary = {"mapping_closed": mapping_closed, "observed_by_prefix": observed_by_prefix, "pairing_rows": pairing_rows, "matrix_mapping": matrix_mapping}
    logger.write(f"HTO_MAPPING_RECONCILIATION mapping_closed={mapping_closed} n_pair_rows={len(pairing_rows)}")
    return summary, qc_rows, unit_assignments


def row_values(matrix: sparse.csr_matrix, rows: list[int]) -> np.ndarray:
    if not rows:
        return np.zeros(matrix.shape[1], dtype=np.int64)
    x = matrix[rows, :].sum(axis=0)
    return np.asarray(x).ravel()


def row_hits(matrix: sparse.csr_matrix, rows_by_marker: list[list[int]]) -> np.ndarray:
    if not rows_by_marker:
        return np.zeros(matrix.shape[1], dtype=np.int8)
    out = np.zeros(matrix.shape[1], dtype=np.int8)
    for rows in rows_by_marker:
        if rows:
            out += (row_values(matrix, rows) > 0).astype(np.int8)
    return out


def per_gene_hits(matrix: sparse.csr_matrix, features: list[dict[str, str]], genes: list[str]) -> dict[str, np.ndarray]:
    idx: dict[str, list[int]] = defaultdict(list)
    for row in features:
        if row["feature_type"].lower() == "gene expression":
            idx[row["feature_name"].lower()].append(int(row["feature_index"]))
            idx[row["feature_id"].lower()].append(int(row["feature_index"]))
    return {gene: row_values(matrix, sorted(set(idx.get(gene.lower(), [])))) for gene in genes}


def quantile_summary(values: Iterable[float]) -> dict[str, str]:
    arr = np.asarray(list(values), dtype=float)
    if arr.size == 0:
        return {"n": 0, "mean": "", "median": "", "q01": "", "q99": ""}
    return {"n": int(arr.size), "mean": safe_float(float(arr.mean())), "median": safe_float(float(np.median(arr))), "q01": safe_float(float(np.quantile(arr, 0.01))), "q99": safe_float(float(np.quantile(arr, 0.99)))}


def build_barcode_and_layer_rows(features: list[dict[str, str]], barcodes: list[str], matrix: sparse.csr_matrix, stem: str, prefix: str, timepoint: int, fraction: str, adt_map: dict[str, list[int]], hto_index: list[int]) -> tuple[list[dict[str, Any]], list[dict[str, Any]], dict[str, Any]]:
    feature_types = np.array([x["feature_type"].lower() for x in features])
    type_map = {"Gene Expression": np.where(feature_types == "gene expression")[0].tolist(), "Antibody Capture": np.where(feature_types == "antibody capture")[0].tolist(), "Multiplexing Capture": np.where(feature_types == "multiplexing capture")[0].tolist()}
    layer_rows: list[dict[str, Any]] = []
    nonzero_sets: dict[str, set[int]] = {}
    layer_all_rows = {"Gene Expression": type_map["Gene Expression"], "Antibody Capture": type_map["Antibody Capture"], "Multiplexing Capture": type_map["Multiplexing Capture"]}
    for ftype, indices in layer_all_rows.items():
        sub = matrix[indices, :]
        vals = np.asarray(sub.data)
        integer = bool(np.all(np.isfinite(vals)) and np.all(vals >= 0) and np.all(vals == np.floor(vals))) if vals.size else True
        nonzero_sets[ftype] = set(np.flatnonzero(np.asarray(sub.getnnz(axis=0)).ravel()).tolist())
        layer_rows.append({
            "dataset": DATASET,
            "matrix_library_id": stem,
            "rbm_base_prefix": prefix,
            "timepoint_week": timepoint,
            "fraction": fraction,
            "feature_type": ftype,
            "n_features": len(indices),
            "n_cells": len(barcodes),
            "n_nonzero_entries": int(sub.nnz),
            "sparsity": safe_float(1.0 - (sub.nnz / (len(indices) * len(barcodes)) if indices and barcodes else 0.0)),
            "total_count": int(vals.sum()) if vals.size else 0,
            "min_positive": int(vals.min()) if vals.size else 0,
            "max_value": int(vals.max()) if vals.size else 0,
            "integer_nonnegative_counts": integer,
            "n_cells_with_nonzero": len(nonzero_sets[ftype]),
            "n_features_with_nonzero": int(sub.getnnz(axis=1).astype(bool).sum()),
            "duplicate_barcodes": len(barcodes) - len(set(barcodes)),
        })
    gex = nonzero_sets["Gene Expression"]
    adt = nonzero_sets["Antibody Capture"]
    hto = nonzero_sets["Multiplexing Capture"]
    inter_all = gex & adt & hto
    closure = {
        "dataset": DATASET,
        "matrix_library_id": stem,
        "rbm_base_prefix": prefix,
        "timepoint_week": timepoint,
        "fraction": fraction,
        "n_barcodes": len(barcodes),
        "unique_barcodes": len(set(barcodes)),
        "duplicate_barcodes": len(barcodes) - len(set(barcodes)),
        "gex_nonzero_barcodes": len(gex),
        "adt_nonzero_barcodes": len(adt),
        "hto_nonzero_barcodes": len(hto),
        "gex_adt_overlap": len(gex & adt),
        "gex_hto_overlap": len(gex & hto),
        "adt_hto_overlap": len(adt & hto),
        "gex_adt_hto_overlap": len(inter_all),
        "gex_to_adt_overlap_rate": safe_float(len(gex & adt) / len(gex) if gex else np.nan),
        "gex_to_all_modalities_overlap_rate": safe_float(len(inter_all) / len(gex) if gex else np.nan),
        "barcode_namespace_status": "PASS" if len(barcodes) == len(set(barcodes)) else "FAIL_DUPLICATE_BARCODE",
    }
    return layer_rows, [closure], {"type_map": type_map, "nonzero_sets": nonzero_sets}


def adt_qc_accumulate(values_by_scope: dict[tuple[str, str], list[np.ndarray]], channel: str, timepoint: str, values: np.ndarray, mask: np.ndarray) -> None:
    values_by_scope.setdefault((channel, "all"), []).append(values[mask])
    values_by_scope.setdefault((channel, timepoint), []).append(values[mask])


def run_lineage_pass(root: Path, grouped: dict[str, dict[str, Any]], logger: AuditLogger, adt_map: dict[str, list[int]], adt_names: dict[str, list[str]], rna_map: dict[str, list[int]], hto_assignments: dict[str, dict[str, Any]]) -> dict[str, Any]:
    layer_rows: list[dict[str, Any]] = []
    closure_rows: list[dict[str, Any]] = []
    hto_qc_rows: list[dict[str, Any]] = []
    adt_values: dict[tuple[str, str], list[np.ndarray]] = {}
    isotype_values: dict[str, list[np.ndarray]] = {}
    adt_file_rows: list[dict[str, Any]] = []
    fraction_stats: dict[tuple[int, str], Counter] = defaultdict(Counter)
    sample_stats: dict[str, Counter] = defaultdict(Counter)
    unit_stats: dict[str, dict[str, Any]] = defaultdict(lambda: {"timepoint_week": "", "hto_tag": "", "n_gex_singlet": 0, "n_cd8": 0, "n_matched_cd8": 0, "n_excluded": 0, "gex_counts": [], "gex_features": [], "adt_counts": [], "hto_counts": [], "fraction_positive_cells": 0, "fraction_negative_cells": 0})
    duplicate_ids: Counter = Counter()
    all_cell_ids: set[str] = set()
    exclusion_counter: Counter = Counter()
    total_gex_singlet = 0
    total_non_smc_gex_singlet = 0
    total_non_smc_cd8 = 0
    total_non_smc_matched_cd8 = 0
    all_integer = True
    all_unique_barcodes = True
    hto_index = [int(x["feature_index"]) for x in load_features(root / "inputs" / "GSE246779_RBM022_sample1_features.tsv.gz") if x["feature_type"].lower() == "multiplexing capture"]
    _, _, isotype_rows_template = resolve_adt(load_features(root / "inputs" / "GSE246779_RBM022_sample1_features.tsv.gz"))
    required_presence = {ch: bool(adt_map.get(ch)) for ch in REQUIRED_ADT_CHANNELS}
    missing_required = [ch for ch, present in required_presence.items() if not present]
    logger.write(f"LINEAGE_PASS_START missing_required_adt={','.join(missing_required) if missing_required else 'none'}")
    for prefix in MATRIX_PREFIXES:
        info = grouped[prefix]
        timepoint = int(info["timepoint"])
        fraction = info["fraction"]
        for sample in SAMPLE_NUMBERS:
            stem = f"GSE246779_{prefix}_sample{sample}"
            features, barcodes, matrix = read_matrix(root, prefix, sample)
            assigned = hto_assignments[stem]
            class_code = assigned["class_code"]
            tags = assigned["tags"]
            singlet = class_code == "singlet"
            gex_indices = [int(x["feature_index"]) for x in features if x["feature_type"].lower() == "gene expression"]
            adt_indices = [int(x["feature_index"]) for x in features if x["feature_type"].lower() == "antibody capture"]
            gex = matrix[gex_indices, :]
            adt = matrix[adt_indices, :]
            gex_counts = np.asarray(gex.sum(axis=0)).ravel()
            gex_features = np.asarray(gex.getnnz(axis=0)).ravel()
            adt_counts = np.asarray(adt.sum(axis=0)).ravel()
            hto_counts = assigned["hto_total"]
            gex_obs = gex.getnnz(axis=0) > 0
            adt_obs = adt.getnnz(axis=0) > 0
            all_integer = all_integer and bool(np.all(np.isfinite(matrix.data)) and np.all(matrix.data >= 0) and np.all(matrix.data == np.floor(matrix.data)))
            layer, closure, _ = build_barcode_and_layer_rows(features, barcodes, matrix, stem, prefix, timepoint, fraction, adt_map, hto_index)
            layer_rows.extend(layer)
            closure_rows.extend(closure)
            all_unique_barcodes = all_unique_barcodes and len(barcodes) == len(set(barcodes))
            for channel in REQUIRED_ADT_CHANNELS:
                rows = adt_map.get(channel, [])
                if rows:
                    values = row_values(matrix, rows)
                else:
                    values = np.zeros(matrix.shape[1], dtype=np.int64)
                adt_qc_accumulate(adt_values, channel, str(timepoint), values, (fraction == "ZsGreen1-") & singlet)
                adt_file_rows.append({
                    "scope": "matrix_library_nonSMC_HTO_singlet",
                    "matrix_library_id": stem,
                    "timepoint_week": timepoint,
                    "fraction": fraction,
                    "channel": channel,
                    "feature_present": bool(rows),
                    "feature_names": ";".join(adt_names.get(channel, [])),
                    "n_cells_scope": int(((fraction == "ZsGreen1-") & singlet).sum()),
                    "n_nonzero_scope": int((values[(fraction == "ZsGreen1-") & singlet] > 0).sum()),
                    "total_count_scope": int(values[(fraction == "ZsGreen1-") & singlet].sum()),
                })
            iso_values = [row_values(matrix, rows) for rows in isotype_rows_template]
            iso_mask = (fraction == "ZsGreen1-") & singlet
            if iso_values:
                isotype_values.setdefault("all", []).extend(x[iso_mask] for x in iso_values)
                isotype_values.setdefault(str(timepoint), []).extend(x[iso_mask] for x in iso_values)
            genes = [gene for genes in RNA_GENE_GROUPS.values() for gene in genes]
            gene_values = per_gene_hits(matrix, features, sorted(set(genes)))
            t_hits = sum((gene_values[g] > 0).astype(np.int8) for g in RNA_GENE_GROUPS["t_lineage"] if g in gene_values)
            cd8_hits = sum((gene_values[g] > 0).astype(np.int8) for g in RNA_GENE_GROUPS["cd8"] if g in gene_values)
            cd4_hits = sum((gene_values[g] > 0).astype(np.int8) for g in RNA_GENE_GROUPS["cd4"] if g in gene_values)
            treg_hits = sum((gene_values[g] > 0).astype(np.int8) for g in RNA_GENE_GROUPS["treg"] if g in gene_values)
            gamma_hits = sum((gene_values[g] > 0).astype(np.int8) for g in RNA_GENE_GROUPS["gamma_delta"] if g in gene_values)
            nk_hits = sum((gene_values[g] > 0).astype(np.int8) for g in RNA_GENE_GROUPS["nk"] if g in gene_values)
            b_hits = sum((gene_values[g] > 0).astype(np.int8) for g in RNA_GENE_GROUPS["b"] if g in gene_values)
            myeloid_hits = sum((gene_values[g] > 0).astype(np.int8) for g in RNA_GENE_GROUPS["myeloid"] if g in gene_values)
            tcr_adt = row_values(matrix, adt_map.get("TCR_beta", [])) > 0
            cd3_adt = row_values(matrix, adt_map.get("CD3", [])) > 0
            cd8a_adt = row_values(matrix, adt_map.get("CD8a", [])) > 0
            cd8b_adt = row_values(matrix, adt_map.get("CD8b", [])) > 0
            cd4_adt = row_values(matrix, adt_map.get("CD4", [])) > 0
            nk_adt = row_values(matrix, adt_map.get("NK1.1", [])) > 0
            gamma_adt = row_values(matrix, adt_map.get("TCR_gammadelta", [])) > 0
            b_adt = (row_values(matrix, adt_map.get("CD19", [])) > 0) | (row_values(matrix, adt_map.get("B220", [])) > 0)
            myeloid_adt = row_values(matrix, adt_map.get("CD11b", [])) > 0
            t_lineage = (t_hits >= 2) & (cd3_adt | tcr_adt)
            cd8b_rna = (gene_values.get("Cd8b1", np.zeros(matrix.shape[1])) > 0)
            cd8_concordant = (cd8_hits >= 1) & (cd8a_adt | cd8b_adt) & (cd8b_rna | cd8b_adt | ((cd8_hits + cd8a_adt.astype(np.int8) + cd8b_adt.astype(np.int8)) >= 3))
            hard_exclusion = (cd4_hits >= 1) | (treg_hits >= 1) | (gamma_hits >= 1) | (nk_hits >= 2) | nk_adt | (b_hits >= 1) | b_adt | (myeloid_hits >= 1) | myeloid_adt
            eligible = singlet & (fraction == "ZsGreen1-") & t_lineage & cd8_concordant & ~hard_exclusion
            matched = eligible & gex_obs & adt_obs
            file_key = (timepoint, fraction)
            fraction_stats[file_key]["total_cells"] += len(barcodes)
            fraction_stats[file_key]["hto_singlet"] += int(singlet.sum())
            fraction_stats[file_key]["hto_doublet"] += int((class_code == "doublet").sum())
            fraction_stats[file_key]["hto_negative"] += int((class_code == "negative").sum())
            fraction_stats[file_key]["t_lineage"] += int((singlet & t_lineage).sum())
            fraction_stats[file_key]["cd8_concordant"] += int((singlet & cd8_concordant).sum())
            fraction_stats[file_key]["eligible_cd8"] += int(eligible.sum())
            fraction_stats[file_key]["matched_eligible_cd8"] += int(matched.sum())
            fraction_stats[file_key]["hard_exclusion"] += int((singlet & hard_exclusion).sum())
            sample_stats[stem]["total_cells"] = len(barcodes)
            sample_stats[stem]["hto_singlet"] = int(singlet.sum())
            sample_stats[stem]["eligible_cd8"] = int(eligible.sum())
            sample_stats[stem]["matched_eligible_cd8"] = int(matched.sum())
            total_gex_singlet += int((singlet & gex_obs).sum())
            if fraction == "ZsGreen1-":
                total_non_smc_gex_singlet += int((singlet & gex_obs).sum())
                total_non_smc_cd8 += int(eligible.sum())
                total_non_smc_matched_cd8 += int(matched.sum())
            for idx in np.flatnonzero(singlet):
                tag = str(tags[idx])
                unit = f"{timepoint}w_{tag}"
                st = unit_stats[unit]
                st["timepoint_week"] = timepoint
                st["hto_tag"] = tag
                st["n_gex_singlet"] += 1 if fraction == "ZsGreen1-" else 0
                st["fraction_positive_cells"] += 1 if fraction == "ZsGreen1+" else 0
                st["fraction_negative_cells"] += 1 if fraction == "ZsGreen1-" else 0
                if fraction == "ZsGreen1-":
                    st["n_cd8"] += int(eligible[idx])
                    st["n_matched_cd8"] += int(matched[idx])
                    st["n_excluded"] += int(singlet[idx] and hard_exclusion[idx])
                    st["gex_counts"].append(float(gex_counts[idx]))
                    st["gex_features"].append(float(gex_features[idx]))
                    st["adt_counts"].append(float(adt_counts[idx]))
                    st["hto_counts"].append(float(hto_counts[idx]))
                    cell_id = f"{timepoint}w|{fraction}|{tag}|{barcodes[idx]}"
                    duplicate_ids[cell_id] += 1
                    all_cell_ids.add(cell_id)
            exclusion_counter["singlet"] += int(singlet.sum())
            exclusion_counter["hard_exclusion"] += int((singlet & hard_exclusion).sum())
            exclusion_counter["gamma_delta"] += int((singlet & ((gamma_hits >= 1) | gamma_adt)).sum())
            exclusion_counter["nk_like"] += int((singlet & ((nk_hits >= 2) | nk_adt)).sum())
            exclusion_counter["b_like"] += int((singlet & ((b_hits >= 1) | b_adt)).sum())
            exclusion_counter["myeloid_like"] += int((singlet & ((myeloid_hits >= 1) | myeloid_adt)).sum())
            logger.write(f"LINEAGE_PASS {stem} cells={len(barcodes)} HTO_singlet={int(singlet.sum())} t_lineage={int((singlet & t_lineage).sum())} cd8_concordant={int((singlet & cd8_concordant).sum())} eligible_nonSMC_cd8={int(eligible.sum())}")
    unit_rows: list[dict[str, Any]] = []
    for unit, st in sorted(unit_stats.items(), key=lambda x: (int(str(x[1]["timepoint_week"])), x[0])):
        qs_gexc = quantile_summary(st["gex_counts"])
        qs_gexf = quantile_summary(st["gex_features"])
        qs_adt = quantile_summary(st["adt_counts"])
        qs_hto = quantile_summary(st["hto_counts"])
        unit_rows.append({
            "dataset": DATASET,
            "timepoint_week": st["timepoint_week"],
            "mouse_unit_id": unit,
            "hto_tag": st["hto_tag"],
            "nonSMC_HTO_singlet_GEX_cells": st["n_gex_singlet"],
            "conventional_CD8_alpha_beta_cells": st["n_cd8"],
            "matched_GEX_ADT_conventional_CD8": st["n_matched_cd8"],
            "candidate_route_excluded_singlets": st["n_excluded"],
            "paired_ZsGreen_positive_singlet_cells": st["fraction_positive_cells"],
            "GEX_nCount_mean": qs_gexc["mean"],
            "GEX_nCount_median": qs_gexc["median"],
            "GEX_nFeature_mean": qs_gexf["mean"],
            "GEX_nFeature_median": qs_gexf["median"],
            "ADT_nCount_mean": qs_adt["mean"],
            "ADT_nCount_median": qs_adt["median"],
            "HTO_nCount_mean": qs_hto["mean"],
            "HTO_nCount_median": qs_hto["median"],
            "mapping_status": "PASS",
        })
    fraction_rows: list[dict[str, Any]] = []
    for (timepoint, fraction), st in sorted(fraction_stats.items()):
        fraction_rows.append({
            "dataset": DATASET,
            "timepoint_week": timepoint,
            "fraction": fraction,
            "total_matrix_cells": st["total_cells"],
            "HTO_singlet_cells": st["hto_singlet"],
            "HTO_doublet_cells": st["hto_doublet"],
            "HTO_negative_cells": st["hto_negative"],
            "T_lineage_singlet_cells": st["t_lineage"],
            "CD8_concordant_singlet_cells": st["cd8_concordant"],
            "conventional_CD8_alpha_beta_cells": st["eligible_cd8"],
            "matched_GEX_ADT_conventional_CD8": st["matched_eligible_cd8"],
            "hard_exclusion_singlets": st["hard_exclusion"],
            "GEX_ADT_match_rate_among_CD8": safe_float(st["matched_eligible_cd8"] / st["eligible_cd8"] if st["eligible_cd8"] else np.nan),
            "lineage_route_version": "E1_v1_target_blind",
        })
    adt_qc = build_adt_qc_rows(adt_values, isotype_values, adt_file_rows, adt_names, required_presence)
    write_csv(root / "results" / "tables" / f"{PREFIX}lineage_yield_by_fraction.csv", fraction_rows)
    write_csv(root / "results" / "tables" / f"{PREFIX}cd8_yield_by_mouse_stage.csv", unit_rows)
    write_csv(root / "results" / "tables" / f"{PREFIX}expression_layer_audit.csv", layer_rows)
    write_csv(root / "results" / "tables" / f"{PREFIX}barcode_closure.csv", closure_rows)
    write_csv(root / "results" / "tables" / f"{PREFIX}adt_channel_qc.csv", adt_qc)
    logger.write(f"LINEAGE_PASS_COMPLETE units={len(unit_rows)} total_nonSMC_cd8={total_non_smc_cd8} matched={total_non_smc_matched_cd8}")
    return {
        "fraction_rows": fraction_rows,
        "unit_rows": unit_rows,
        "layer_rows": layer_rows,
        "closure_rows": closure_rows,
        "adt_qc_rows": adt_qc,
        "sample_stats": sample_stats,
        "unit_stats": unit_stats,
        "duplicate_ids": duplicate_ids,
        "duplicate_cell_ids": sum(1 for count in duplicate_ids.values() if count > 1),
        "all_integer": all_integer,
        "all_unique_barcodes": all_unique_barcodes,
        "total_gex_singlet": total_gex_singlet,
        "total_non_smc_gex_singlet": total_non_smc_gex_singlet,
        "total_non_smc_cd8": total_non_smc_cd8,
        "total_non_smc_matched_cd8": total_non_smc_matched_cd8,
        "exclusion_counter": exclusion_counter,
    }


def build_adt_qc_rows(values_by_scope: dict[tuple[str, str], list[np.ndarray]], isotype_by_scope: dict[str, list[np.ndarray]], adt_file_rows: list[dict[str, Any]], adt_names: dict[str, list[str]], required_presence: dict[str, bool]) -> list[dict[str, Any]]:
    rows: list[dict[str, Any]] = []
    for channel in REQUIRED_ADT_CHANNELS:
        for scope in ["all"] + sorted({scope for ch, scope in values_by_scope if ch == channel and scope != "all"}, key=lambda x: int(x)):
            arrs = values_by_scope.get((channel, scope), [])
            values = np.concatenate(arrs) if arrs else np.array([], dtype=float)
            positive = values[values > 0]
            iso_arrs = isotype_by_scope.get(scope, [])
            iso = np.concatenate(iso_arrs) if iso_arrs else np.array([], dtype=float)
            summary = quantile_summary(values)
            iso_summary = quantile_summary(iso)
            distinct_pos = int(np.unique(positive).size) if positive.size else 0
            iso_q99 = float(np.quantile(iso, 0.99)) if iso.size else 0.0
            q99 = float(np.quantile(values, 0.99)) if values.size else 0.0
            rows.append({
                "scope": "eligible_nonSMC_HTO_singlets" if scope == "all" else "eligible_nonSMC_HTO_singlets_by_timepoint",
                "timepoint_week": "all" if scope == "all" else scope,
                "channel": channel,
                "feature_present": required_presence.get(channel, False),
                "feature_names": ";".join(adt_names.get(channel, [])),
                "n_cells": summary["n"],
                "total_count": safe_float(float(values.sum()) if values.size else 0),
                "nonzero_count": int(positive.size),
                "nonzero_rate": safe_float(float((values > 0).mean()) if values.size else np.nan),
                "median": summary["median"],
                "q99": summary["q99"],
                "n_distinct_positive_count_levels": distinct_pos,
                "isotype_n": iso_summary["n"],
                "isotype_median": iso_summary["median"],
                "isotype_q99": iso_summary["q99"],
                "isotype_nonzero_rate": safe_float(float((iso > 0).mean()) if iso.size else np.nan),
                "isotype_or_ambient_not_obvious_universal_floor": bool(q99 > iso_q99 or (values.size and positive.size and not np.isclose(q99, iso_q99))),
                "technical_informativeness_scope_pass": bool(required_presence.get(channel, False) and values.size and (values > 0).mean() >= 0.005 and distinct_pos >= 2 and q99 > (float(np.median(values)) if values.size else 0)),
            })
    # Add per-library compact trace rows to retain exact input-to-QC provenance.
    rows.extend({**r, "scope": "matrix_library_trace", "timepoint_week": r["timepoint_week"], "channel": r["channel"]} for r in adt_file_rows)
    return rows


def concentration_and_gates(root: Path, grouped: dict[str, dict[str, Any]], logger: AuditLogger, lineage: dict[str, Any], pairing_rows: list[dict[str, Any]], mapping_closed: bool, manifest_rows: list[dict[str, Any]], route_hash: str, input_integrity_ok: bool = True) -> tuple[list[dict[str, Any]], list[dict[str, Any]], list[dict[str, Any]], str]:
    unit_rows = lineage["unit_rows"]
    total_cd8 = sum(int(r["conventional_CD8_alpha_beta_cells"]) for r in unit_rows)
    unit_counts = {r["mouse_unit_id"]: int(r["conventional_CD8_alpha_beta_cells"]) for r in unit_rows}
    total = total_cd8 or 1
    sorted_units = sorted(unit_counts.items(), key=lambda x: (-x[1], x[0]))
    concentration_rows: list[dict[str, Any]] = []
    for unit, count in sorted_units:
        concentration_rows.append({
            "dataset": DATASET,
            "mouse_unit_id": unit,
            "timepoint_week": next((r["timepoint_week"] for r in unit_rows if r["mouse_unit_id"] == unit), ""),
            "conventional_CD8_alpha_beta_cells": count,
            "share_of_all_eligible_conventional_CD8": safe_float(count / total_cd8 if total_cd8 else np.nan),
            "rank_by_conventional_CD8": sorted_units.index((unit, count)) + 1,
            "at_least_5_cells": count >= 5,
        })
    max_unit_share = max((r["conventional_CD8_alpha_beta_cells"] for r in concentration_rows), default=0) / total_cd8 if total_cd8 else np.nan
    concentration_rows.append({
        "dataset": DATASET,
        "mouse_unit_id": "__SUMMARY__",
        "timepoint_week": "all",
        "conventional_CD8_alpha_beta_cells": total_cd8,
        "share_of_all_eligible_conventional_CD8": safe_float(max_unit_share),
        "rank_by_conventional_CD8": "",
        "at_least_5_cells": sum(1 for x in unit_counts.values() if x >= 5),
        "n_mouse_units": len(unit_counts),
        "n_units_with_at_least_5": sum(1 for x in unit_counts.values() if x >= 5),
        "max_single_mouse_unit_share": safe_float(max_unit_share),
    })
    write_csv(root / "results" / "tables" / f"{PREFIX}concentration_metrics.csv", concentration_rows)
    gate_rows: list[dict[str, Any]] = []
    def gate(gate_id: str, domain: str, criterion: str, observed: Any, status: str, limitation: str = "") -> None:
        gate_rows.append({"gate_id": gate_id, "domain": domain, "criterion": criterion, "observed": observed, "status": status, "limitation": limitation, "route_hash": route_hash})
    n_units = len({r["mouse_unit_id"] for r in unit_rows})
    units_by_time: dict[int, list[dict[str, Any]]] = defaultdict(list)
    for row in unit_rows:
        units_by_time[int(row["timepoint_week"])].append(row)
    r1_status = "PASS" if mapping_closed and n_units == 12 else "FAIL"
    gate("R1", "replicate_metadata", "12 unambiguous HTO-defined mice recovered", n_units, r1_status)
    r2 = all(len(units_by_time[t]) == 3 for t in sorted(units_by_time)) and len(units_by_time) == 4
    gate("R2", "replicate_metadata", "exactly three eligible mouse units at each timepoint", {str(t): len(v) for t, v in units_by_time.items()}, "PASS" if r2 else "FAIL")
    r3 = bool(pairing_rows) and all(r["pairing_status"] == "PASS" for r in pairing_rows)
    gate("R3", "replicate_metadata", "ZsGreen positive/negative pairing closed without double counting", f"{len(pairing_rows) if r3 else 0}/{len(pairing_rows)} pair rows closed", "PASS" if r3 else "FAIL")
    r4_num = lineage["total_gex_singlet"]
    r4_den = sum(int(r["HTO_singlet_cells"]) for r in lineage["fraction_rows"])
    r4_rate = r4_num / r4_den if r4_den else np.nan
    gate("R4", "replicate_metadata", ">=90% HTO-singlet GEX cells have unambiguous timepoint/fraction/mouse metadata", safe_float(r4_rate), "PASS" if np.isfinite(r4_rate) and r4_rate >= 0.90 else "FAIL")
    i1 = lineage["all_integer"] and len(manifest_rows) == 75
    gate("I1", "input_modality", "integer GEX, ADT and HTO source counts available and provenance-closed", f"integer={lineage['all_integer']}; public_input_files={len(manifest_rows)}", "PASS" if i1 else "FAIL")
    i2_rate = lineage["total_non_smc_matched_cd8"] / lineage["total_non_smc_cd8"] if lineage["total_non_smc_cd8"] else np.nan
    gate("I2", "input_modality", ">=90% eligible conventional CD8 have matched GEX+ADT", safe_float(i2_rate), "PASS" if np.isfinite(i2_rate) and i2_rate >= 0.90 else "FAIL")
    required_i3 = all(bool(r.get("feature_present")) for r in lineage["adt_qc_rows"] if r.get("scope") == "eligible_nonSMC_HTO_singlets" and r.get("channel") in REQUIRED_ADT_CHANNELS)
    iso_present = any(int(r.get("isotype_n") or 0) > 0 for r in lineage["adt_qc_rows"] if r.get("scope") == "eligible_nonSMC_HTO_singlets")
    gate("I3", "input_modality", "all required lineage/boundary/anchor ADT channels and >=1 isotype-control family present", f"required_channels={required_i3}; isotype_observed={iso_present}", "PASS" if required_i3 and iso_present else "FAIL")
    anchor_rows = [r for r in lineage["adt_qc_rows"] if r.get("scope") == "eligible_nonSMC_HTO_singlets" and r.get("channel") in ANCHOR_ADT_CHANNELS]
    per_time_anchor = [r for r in lineage["adt_qc_rows"] if r.get("scope") == "eligible_nonSMC_HTO_singlets_by_timepoint" and r.get("channel") in ANCHOR_ADT_CHANNELS]
    i4_details: dict[str, Any] = {}
    i4_ok = True
    for channel in ANCHOR_ADT_CHANNELS:
        overall = next((r for r in anchor_rows if r["channel"] == channel), None)
        trows = [r for r in per_time_anchor if r["channel"] == channel]
        nonzero_3of4 = sum(float(r["nonzero_rate"] or 0) >= 0.005 for r in trows) >= 3
        ok = bool(overall and overall["feature_present"] and float(overall["nonzero_rate"] or 0) >= 0.005 and nonzero_3of4 and float(overall["q99"] or 0) > float(overall["median"] or 0) and int(overall["n_distinct_positive_count_levels"] or 0) >= 2 and overall["isotype_or_ambient_not_obvious_universal_floor"])
        i4_details[channel] = {"overall_nonzero_rate": overall["nonzero_rate"] if overall else "", "timepoints_ge_0.5pct": sum(float(r["nonzero_rate"] or 0) >= 0.005 for r in trows), "pass": ok}
        i4_ok = i4_ok and ok
    gate("I4", "input_modality", "CD279/Ly108/CD366 technical informativeness frozen criteria", json.dumps(i4_details, sort_keys=True), "PASS" if i4_ok else "FAIL")
    closure_ok = bool(lineage["closure_rows"]) and all(r["barcode_namespace_status"] == "PASS" for r in lineage["closure_rows"])
    gate("I5", "input_modality", "feature/barcode closure and input hashes pass", f"barcode_closure={closure_ok}; pre_post_hashes={input_integrity_ok}; cross_library_duplicate_cell_ids={lineage.get('duplicate_cell_ids', '')}", "PASS" if closure_ok and lineage["all_unique_barcodes"] and input_integrity_ok and lineage.get("duplicate_cell_ids", 0) == 0 else "FAIL")
    c1 = total_cd8 >= 120
    gate("C1", "conventional_CD8_stage", ">=120 conventional CD8 alpha-beta cells in non-SMC fractions", total_cd8, "PASS" if c1 else "FAIL")
    c2_n = sum(1 for v in unit_counts.values() if v >= 5)
    gate("C2", "conventional_CD8_stage", ">=10/12 mice have >=5 conventional CD8 cells", f"{c2_n}/12", "PASS" if c2_n >= 10 else "FAIL")
    c3_details = {str(t): {"n_cd8": sum(int(r["conventional_CD8_alpha_beta_cells"]) for r in rows), "n_units": sum(int(r["conventional_CD8_alpha_beta_cells"]) > 0 for r in rows)} for t, rows in units_by_time.items()}
    c3 = len(c3_details) == 4 and all(x["n_cd8"] >= 20 and x["n_units"] == 3 for x in c3_details.values())
    gate("C3", "conventional_CD8_stage", "every timepoint >=20 CD8 and all three mice represented", json.dumps(c3_details, sort_keys=True), "PASS" if c3 else "FAIL")
    c4 = np.isfinite(max_unit_share) and max_unit_share <= 0.25
    gate("C4", "conventional_CD8_stage", "no mouse contributes >25% of eligible conventional CD8", safe_float(max_unit_share), "PASS" if c4 else "FAIL")
    c5 = bool(lineage["fraction_rows"]) and bool(lineage["exclusion_counter"])
    gate("C5", "conventional_CD8_stage", "lineage-exclusion and HTO-doublet rates reported; no manual deletion", json.dumps(dict(lineage["exclusion_counter"]), sort_keys=True), "PASS" if c5 else "FAIL")
    write_csv(root / "results" / "tables" / f"{PREFIX}gate_checks.csv", gate_rows)
    domains = []
    for domain in ["replicate_metadata", "input_modality", "conventional_CD8_stage"]:
        sub = [r for r in gate_rows if r["domain"] == domain]
        domains.append({"domain": domain, "n_gates": len(sub), "n_pass": sum(r["status"] == "PASS" for r in sub), "n_fail": sum(r["status"] == "FAIL" for r in sub), "domain_status": "PASS" if sub and all(r["status"] == "PASS" for r in sub) else "FAIL", "gate_ids": ";".join(r["gate_id"] for r in sub)})
    write_csv(root / "results" / "tables" / f"{PREFIX}readiness_domain_summary.csv", domains)
    if not mapping_closed:
        terminal = "HOLD — HTO/MODALITY SEMANTICS UNRESOLVED / AWAITING ORCHESTRATOR REVIEW"
    elif not (lineage["all_integer"] and required_i3 and iso_present and closure_ok):
        terminal = "HOLD — RAW COUNT OR ADT QUALITY UNRESOLVED / AWAITING ORCHESTRATOR REVIEW"
    elif all(r["status"] == "PASS" for r in gate_rows):
        terminal = "EXECUTION COMPLETE / PROPOSED PASS — GSE246779 MEETS FROZEN MULTIMODAL FEASIBILITY GATES / AWAITING ORCHESTRATOR REVIEW"
    else:
        terminal = "EXECUTION COMPLETE / PROPOSED FAIL — GSE246779 DOES NOT MEET FROZEN MULTIMODAL FEASIBILITY GATES / AWAITING ORCHESTRATOR REVIEW"
    logger.write(f"PROPOSED_TERMINAL_STATUS {terminal}")
    return concentration_rows, gate_rows, domains, terminal


def input_integrity(root: Path, manifest_rows: list[dict[str, Any]], logger: AuditLogger) -> list[dict[str, Any]]:
    rows: list[dict[str, Any]] = []
    for item in manifest_rows:
        path = Path(item["local_path"])
        before = item["sha256"]
        before_bytes = int(item["bytes"])
        after_bytes = path.stat().st_size
        after = sha256_file(path)
        rows.append({
            "dataset": DATASET,
            "local_path": str(path),
            "source_url": item["source_url"],
            "bytes_pre": before_bytes,
            "bytes_post": after_bytes,
            "sha256_pre": before,
            "sha256_post": after,
            "bytes_identical": before_bytes == after_bytes,
            "sha256_identical": before == after,
            "integrity_status": "PASS" if before_bytes == after_bytes and before == after else "FAIL",
        })
    write_csv(root / "results" / "tables" / f"{PREFIX}input_integrity_pre_post.csv", rows)
    logger.write(f"INPUT_INTEGRITY pre_post_status={'PASS' if all(r['integrity_status']=='PASS' for r in rows) else 'FAIL'} n_files={len(rows)}")
    return rows


def output_manifest(root: Path, logger: AuditLogger, terminal: str) -> list[dict[str, Any]]:
    paths = sorted((root / "results" / "tables").glob(f"{PREFIX}*.csv")) + sorted((root / "results" / "figures").glob(f"{PREFIX}*.png")) + sorted((root / "reports").glob(f"{PREFIX}*.md")) + sorted((root / "audit").glob(f"{PREFIX}*.txt"))
    rows: list[dict[str, Any]] = []
    for path in paths:
        if path.name == f"{PREFIX}output_manifest.csv":
            continue
        rows.append({"task_id": TASK_ID, "artifact_type": path.suffix.lstrip("."), "path": str(path), "bytes": path.stat().st_size, "sha256": sha256_file(path), "terminal_status": terminal})
    out = root / "results" / "tables" / f"{PREFIX}output_manifest.csv"
    write_csv(out, rows)
    rows.append({"task_id": TASK_ID, "artifact_type": "csv", "path": str(out), "bytes": out.stat().st_size, "sha256": sha256_file(out), "terminal_status": terminal})
    logger.write(f"OUTPUT_MANIFEST n_artifacts={len(rows)}")
    return rows


def write_report(root: Path, logger: AuditLogger, terminal: str, lineage: dict[str, Any], gates: list[dict[str, Any]], manifest_rows: list[dict[str, Any]], route_hash: str, mapping_closed: bool) -> Path:
    report = root / "reports" / f"{PREFIX}executor_evidence_report.md"
    passed = sum(r["status"] == "PASS" for r in gates)
    report.write_text(
        "\n".join([
            f"# {TASK_ID} — Executor evidence report",
            "",
            f"- Execution date (UTC): {utc_now()}",
            f"- Dataset: `{DATASET}` only; source: `{BASE_URL}`",
            f"- Target-blind firewall: `TRUE`; human 127/473 and mouse target programs: `INACCESSIBLE`",
            f"- Lineage route definition SHA-256: `{route_hash}`",
            f"- HTO/mouse mapping closed: `{mapping_closed}`",
            f"- Gate summary: `{passed}/{len(gates)} PASS`",
            "",
            "## Scope executed",
            "",
            "Metadata/provenance, GSM-SRA-BioSample reconciliation, joint GEX/ADT/HTO matrix integrity, HTO demultiplex QC, barcode closure, integer-count audit, ADT channel technical QC, and target-blind lineage-only conventional CD8 yield were executed. No target program, target gate, stage trend, DE, TCR, cross-species or C1 computation was executed.",
            "",
            "## Frozen interpretation ceiling",
            "",
            "This is a feasibility evidence package only. It does not establish, identify, validate, quantify or stage any Tpex/stem-like/progenitor-exhausted CD8 state. ZsGreen1-positive fractions remain paired contamination/boundary audits; eligible conventional CD8 counts use ZsGreen1-negative fractions only.",
            "",
            "## Key outputs",
            "",
            f"- Public input files audited: `{len(manifest_rows)}`.",
            f"- Conventional CD8 alpha-beta total (non-SMC, target-blind route): `{lineage['total_non_smc_cd8']}`.",
            f"- Matched GEX+ADT among those cells: `{lineage['total_non_smc_matched_cd8']}`.",
            f"- HTO/mouse mapping closure: `{mapping_closed}`.",
            "",
            "## Output locations",
            "",
            f"- Tables: `{root / 'results' / 'tables'}`",
            f"- Figures: `{root / 'results' / 'figures'}`",
            f"- Logs: `{root / 'logs'}`",
            f"- Audit: `{root / 'audit'}`",
            "",
            "## Executor terminal status",
            "",
            f"`{terminal}`",
            "",
            "Awaiting orchestrator review; no downstream task was started.",
            "",
        ]),
        encoding="utf-8",
    )
    logger.write(f"REPORT_WRITTEN {report}")
    return report


def make_figures(root: Path, lineage: dict[str, Any], hto_qc_rows: list[dict[str, Any]], logger: AuditLogger) -> list[Path]:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fig_dir = root / "results" / "figures"
    fig_dir.mkdir(parents=True, exist_ok=True)
    paths: list[Path] = []
    # HTO composition by timepoint/fraction.
    groups = [r for r in hto_qc_rows if r.get("scope") == "timepoint_fraction" and r.get("classification") in {"singlet", "doublet", "negative"}]
    labels = [f"{r['timepoint_week']}w {r['fraction']}" for r in groups if r["classification"] == "singlet"]
    keys = [(r["timepoint_week"], r["fraction"]) for r in groups if r["classification"] == "singlet"]
    fig, ax = plt.subplots(figsize=(10, 5))
    bottom = np.zeros(len(keys))
    colors = {"singlet": "#315A7D", "doublet": "#C4872F", "negative": "#9AA3A8"}
    for cls in ["singlet", "doublet", "negative"]:
        vals = [float(next(r["proportion"] for r in groups if (r["timepoint_week"], r["fraction"]) == key and r["classification"] == cls)) for key in keys]
        ax.bar(labels, vals, bottom=bottom, label=cls, color=colors[cls])
        bottom += np.asarray(vals)
    ax.set_ylabel("Proportion of matrix cells")
    ax.set_title("GSE246779 HTO demultiplex QC by timepoint and fraction")
    ax.set_ylim(0, 1)
    ax.tick_params(axis="x", rotation=45)
    ax.legend(frameon=False, ncol=3)
    fig.tight_layout()
    path = fig_dir / f"{PREFIX}hto_singlet_doublet_negative_by_timepoint_fraction.png"
    fig.savefig(path, dpi=180)
    plt.close(fig)
    paths.append(path)
    # Barcode closure summary.
    closure = lineage["closure_rows"]
    labels = [r["matrix_library_id"].replace("GSE246779_", "") for r in closure]
    rates = [float(r["gex_to_all_modalities_overlap_rate"] or 0) for r in closure]
    fig, ax = plt.subplots(figsize=(12, 5))
    ax.bar(np.arange(len(labels)), rates, color="#315A7D")
    ax.set_ylabel("GEX → GEX+ADT+HTO overlap")
    ax.set_title("GEX–ADT–HTO barcode closure by processed matrix library")
    ax.set_ylim(0, 1.05)
    ax.set_xticks(np.arange(len(labels)))
    ax.set_xticklabels(labels, rotation=90, fontsize=6)
    fig.tight_layout()
    path = fig_dir / f"{PREFIX}gex_adt_hto_barcode_closure.png"
    fig.savefig(path, dpi=180)
    plt.close(fig)
    paths.append(path)
    # CD8 count by mouse and timepoint.
    units = lineage["unit_rows"]
    labels = [r["mouse_unit_id"] for r in units]
    vals = [int(r["conventional_CD8_alpha_beta_cells"]) for r in units]
    fig, ax = plt.subplots(figsize=(10, 5))
    ax.bar(labels, vals, color="#315A7D")
    ax.set_ylabel("Target-blind conventional CD8 cells")
    ax.set_title("Conventional CD8 count by HTO-defined mouse unit")
    ax.tick_params(axis="x", rotation=45)
    fig.tight_layout()
    path = fig_dir / f"{PREFIX}conventional_cd8_count_by_mouse_timepoint.png"
    fig.savefig(path, dpi=180)
    plt.close(fig)
    paths.append(path)
    # Concentration.
    counts = sorted([(r["mouse_unit_id"], int(r["conventional_CD8_alpha_beta_cells"])) for r in units], key=lambda x: -x[1])
    fig, ax = plt.subplots(figsize=(10, 5))
    ax.bar([x[0] for x in counts], [x[1] for x in counts], color="#C4872F")
    ax.set_ylabel("Conventional CD8 cells")
    ax.set_title("Mouse-unit contribution to eligible conventional CD8")
    ax.tick_params(axis="x", rotation=45)
    fig.tight_layout()
    path = fig_dir / f"{PREFIX}mouse_contribution_concentration.png"
    fig.savefig(path, dpi=180)
    plt.close(fig)
    paths.append(path)
    # ADT channel technical QC: nonzero rate by timepoint for anchor channels.
    adt = [r for r in lineage["adt_qc_rows"] if r.get("scope") == "eligible_nonSMC_HTO_singlets_by_timepoint" and r.get("channel") in ANCHOR_ADT_CHANNELS]
    timepoints = sorted({str(r["timepoint_week"]) for r in adt}, key=int)
    fig, ax = plt.subplots(figsize=(8, 4))
    for channel, color in zip(ANCHOR_ADT_CHANNELS, ["#315A7D", "#C4872F", "#6E8B57"]):
        vals = [100 * float(next((r["nonzero_rate"] for r in adt if r["channel"] == channel and str(r["timepoint_week"]) == t), 0) or 0) for t in timepoints]
        ax.plot(timepoints, vals, marker="o", label=channel, color=color)
    ax.set_xlabel("Timepoint (weeks)")
    ax.set_ylabel("ADT nonzero rate (%)")
    ax.set_title("Required ADT anchor-channel technical QC")
    ax.legend(frameon=False)
    fig.tight_layout()
    path = fig_dir / f"{PREFIX}adt_anchor_channel_dynamic_range_qc.png"
    fig.savefig(path, dpi=180)
    plt.close(fig)
    paths.append(path)
    logger.write(f"FIGURES_WRITTEN n={len(paths)}")
    return paths


def compute_record(root: Path, start: str, end: str, logger: AuditLogger) -> Path:
    path = root / "audit" / f"{PREFIX}compute_resource_record.txt"
    mem = {}
    try:
        for line in Path("/proc/meminfo").read_text().splitlines():
            if line.startswith(("MemTotal:", "MemAvailable:")):
                mem[line.split(":", 1)[0]] = line.split(":", 1)[1].strip()
    except Exception:
        pass
    path.write_text("\n".join([
        f"task_id={TASK_ID}", f"host={socket.gethostname()}", f"platform={platform.platform()}", f"python={sys.version.replace(chr(10), ' ')}", f"numpy={np.__version__}", f"start_utc={start}", f"end_utc={end}", f"workers=4_download_then_1_matrix_audit", f"cpu_count={os.cpu_count()}", f"memory={json.dumps(mem, sort_keys=True)}", "gpu=not_used", "human_inputs_read=FALSE", "target_programs_read=FALSE", "stage_trend=FALSE", "manual_cell_deletion=FALSE", ""]), encoding="utf-8")
    logger.write(f"COMPUTE_RECORD_WRITTEN {path}")
    return path


def run(args: argparse.Namespace) -> int:
    root = Path(args.root).expanduser().resolve() if args.local_root else Path(args.root)
    for sub in ["inputs", "metadata", "scripts", "logs", "results/tables", "results/figures", "reports", "audit"]:
        (root / sub).mkdir(parents=True, exist_ok=True)
    run_id = dt.datetime.now().strftime("%Y%m%dT%H%M%SZ")
    active_log = root / "logs" / f"{PREFIX}{run_id}_active.log"
    logger = AuditLogger(active_log)
    start = utc_now()
    terminal = "INPUT/IMPLEMENTATION CONFLICT / RETURN"
    try:
        logger.write(f"START task={TASK_ID} status=FROZEN_AUTHORIZED_NOT_STARTED root={root}")
        if args.mode in {"download", "all"}:
            download_inputs(root, logger)
        if args.mode == "download":
            terminal = "EXECUTION COMPLETE / DOWNLOAD STAGED / AWAITING AUDIT"
            return 0
        map_rows, grouped, _ = build_metadata(root, logger)
        manifest_rows = build_public_manifest(root, logger)
        route_hash = write_lineage_definition(root, logger)
        _, feature_template, adt_map, adt_names, rna_map = build_feature_inventory(root, logger)
        hto_summary, hto_qc_rows, hto_assignments = hto_pass(root, grouped, logger, feature_template)
        gate_rows: list[dict[str, Any]] = []
        if not hto_summary["mapping_closed"]:
            # Phase A stop rule: no conventional-CD8 yield is inspected after unresolved mapping.
            gate_rows = [{"gate_id": "PHASE_A", "domain": "metadata", "criterion": "HTO/mouse/pair semantics closed", "observed": "unresolved", "status": "HOLD", "limitation": "No lineage/CD8 yield computed", "route_hash": route_hash}]
            write_csv(root / "results" / "tables" / f"{PREFIX}gate_checks.csv", gate_rows)
            write_csv(root / "results" / "tables" / f"{PREFIX}readiness_domain_summary.csv", [{"domain": "metadata", "n_gates": 1, "n_pass": 0, "n_fail": 0, "domain_status": "HOLD", "gate_ids": "PHASE_A"}])
            terminal = "HOLD — HTO/MODALITY SEMANTICS UNRESOLVED / AWAITING ORCHESTRATOR REVIEW"
            lineage = {"total_non_smc_cd8": 0, "total_non_smc_matched_cd8": 0, "total_gex_singlet": 0, "fraction_rows": [], "unit_rows": [], "closure_rows": [], "adt_qc_rows": [], "all_integer": False, "all_unique_barcodes": False, "exclusion_counter": Counter()}
        else:
            # Phase A is closed. Only now inspect lineage-only conventional CD8 yield.
            lineage = run_lineage_pass(root, grouped, logger, adt_map, adt_names, rna_map, hto_assignments)
            integrity_rows = input_integrity(root, manifest_rows, logger)
            integrity_ok = all(r["integrity_status"] == "PASS" for r in integrity_rows)
            _, gate_rows, _, terminal = concentration_and_gates(root, grouped, logger, lineage, hto_summary["pairing_rows"], hto_summary["mapping_closed"], manifest_rows, route_hash, integrity_ok)
        del map_rows, hto_assignments
        if not hto_summary["mapping_closed"]:
            input_integrity(root, manifest_rows, logger)
        end = utc_now()
        compute_record(root, start, end, logger)
        write_report(root, logger, terminal, lineage, gate_rows, manifest_rows, route_hash, hto_summary["mapping_closed"])
        make_figures(root, lineage, hto_qc_rows, logger)
        output_manifest(root, logger, terminal)
        logger.write(f"END terminal={terminal}")
        return 0
    except Exception as exc:
        logger.write(f"ERROR type={type(exc).__name__} message={exc}")
        terminal = "INPUT/IMPLEMENTATION CONFLICT / RETURN"
        raise
    finally:
        logger.close()
        sealed = root / "logs" / f"{PREFIX}{run_id}_sealed.log"
        if active_log.exists():
            shutil.copy2(active_log, sealed)


def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser()
    p.add_argument("--root", default=str(DEFAULT_ROOT))
    p.add_argument("--mode", choices=["download", "audit", "all"], default="all")
    p.add_argument("--local-root", action="store_true")
    return p.parse_args()


if __name__ == "__main__":
    raise SystemExit(run(parse_args()))

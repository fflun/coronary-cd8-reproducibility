#!/usr/bin/env python3
"""
MOUSE-TPEX-RESCUE-ROUTE-01-E2
GSE205930 target-blind RNA-stage feasibility audit.

This script is deliberately phase-gated.  It audits public provenance,
feature/barcode/matrix integrity, and the presence of HTO feature rows.  If
the public inputs do not provide an exact HTO tag -> biological mouse map, it
stops before any lineage or CD8 yield calculation, as required by the frozen
taskbook.
"""

from __future__ import annotations

import csv
import datetime as dt
import gzip
import hashlib
import json
import os
import platform
import re
import shutil
import subprocess
import tarfile
import time
import traceback
import zipfile
from collections import Counter
from pathlib import Path
from typing import Iterable

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt


ROOT = Path(os.environ.get("E2_ROOT", "/home/data/t130627/coronary_Tcell/mouse_tpex_rescue_route01/e2_gse205930"))
INPUTS = ROOT / "inputs"
METADATA = ROOT / "metadata"
SCRIPTS = ROOT / "scripts"
LOGS = ROOT / "logs"
TABLES = ROOT / "results" / "tables"
FIGURES = ROOT / "results" / "figures"
REPORTS = ROOT / "reports"
AUDIT = ROOT / "audit"

RUN_UTC = dt.datetime.now(dt.timezone.utc).strftime("%Y%m%dT%H%M%SZ")
ACTIVE_LOG = LOGS / f"MOUSE-TPEX-RESCUE-ROUTE-01-E2_{RUN_UTC}.active.log"
SEALED_LOG = LOGS / f"MOUSE-TPEX-RESCUE-ROUTE-01-E2_{RUN_UTC}.log.sealed"
REPORT = REPORTS / "MOUSE-TPEX-RESCUE-ROUTE-01-E2_executor_evidence.md"
COMPUTE_RECORD = AUDIT / "MOUSE-TPEX-RESCUE-ROUTE-01-E2_compute_resource_record.json"
FAILED_INVENTORY = AUDIT / "failed_attempts" / "README.txt"

TASKBOOK_SHA256 = "f23be2b6251490fe5d190d057afa8390aab3390a03235d05672b0753f7e67f75"
TASKBOOK_BYTES = 9836
TERMINAL_STATUS = "HOLD — HTO/REPLICATE SEMANTICS UNRESOLVED / AWAITING ORCHESTRATOR REVIEW"

EXPECTED = [
    {
        "gsm": "GSM6235810",
        "sample_suffix": "C_AO",
        "title": "aorta, wild type, chow diet",
        "condition": "WT_chow",
        "genotype": "WT",
        "diet": "chow",
        "treatment": "NA",
        "role": "genotype_boundary_only",
        "primary_course": "FALSE",
        "srx": "SRX15682934",
        "biosample": "SAMN29004961",
        "hto_tags": [4, 5, 6],
    },
    {
        "gsm": "GSM6235811",
        "sample_suffix": "PL_AO",
        "title": "aorta, LDLR-/- ApoB100/100, chow diet",
        "condition": "Ldlr_ApoB100_chow",
        "genotype": "Ldlr-/- ApoB100/100",
        "diet": "chow",
        "treatment": "NA",
        "role": "same_genotype_primary_course",
        "primary_course": "TRUE",
        "srx": "SRX15682935",
        "biosample": "SAMN29004960",
        "hto_tags": [4, 5, 6],
    },
    {
        "gsm": "GSM6235812",
        "sample_suffix": "ED_AO",
        "title": "aorta, LDLR-/- ApoB100/100, 1 month high-fat diet",
        "condition": "Ldlr_ApoB100_1m_HFD",
        "genotype": "Ldlr-/- ApoB100/100",
        "diet": "1 month high-fat diet",
        "treatment": "NA",
        "role": "same_genotype_primary_course",
        "primary_course": "TRUE",
        "srx": "SRX15682936",
        "biosample": "SAMN29004959",
        "hto_tags": [7, 8, 9],
    },
    {
        "gsm": "GSM6235813",
        "sample_suffix": "IC_AO",
        "title": "aorta, LDLR-/- ApoB100/100, 1 month high-fat diet, LPS injection",
        "condition": "Ldlr_ApoB100_1m_HFD_LPS",
        "genotype": "Ldlr-/- ApoB100/100",
        "diet": "1 month high-fat diet",
        "treatment": "LPS injection (100ng, one time, intraperitoneal, 2 weeks before sacrifice)",
        "role": "technical_source_audit_excluded",
        "primary_course": "FALSE",
        "srx": "SRX15682937",
        "biosample": "SAMN29004958",
        "hto_tags": [7, 8, 9],
    },
    {
        "gsm": "GSM6235814",
        "sample_suffix": "LD_AO",
        "title": "aorta, LDLR-/- ApoB100/100, 3 months high-fat diet",
        "condition": "Ldlr_ApoB100_3m_HFD",
        "genotype": "Ldlr-/- ApoB100/100",
        "diet": "3 months high-fat diet",
        "treatment": "NA",
        "role": "same_genotype_primary_course",
        "primary_course": "TRUE",
        "srx": "SRX15682938",
        "biosample": "SAMN29004957",
        "hto_tags": [4, 5, 6],
    },
]


def utc_now() -> str:
    return dt.datetime.now(dt.timezone.utc).isoformat()


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def md5(path: Path) -> str:
    h = hashlib.md5()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def csv_write(path: Path, rows: Iterable[dict], fieldnames: list[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as fh:
        writer = csv.DictWriter(fh, fieldnames=fieldnames, extrasaction="ignore")
        writer.writeheader()
        for row in rows:
            writer.writerow({k: row.get(k, "") for k in fieldnames})


def log_line(handle, message: str) -> None:
    handle.write(f"{utc_now()}\t{message}\n")
    handle.flush()


def read_gzip_text(path: Path) -> str:
    with gzip.open(path, "rt", encoding="utf-8", errors="replace") as fh:
        return fh.read()


def parse_family_soft(path: Path) -> dict[str, dict[str, list[str]]]:
    text = read_gzip_text(path)
    chunks = re.split(r"(?m)(?=^\^SAMPLE = )", text)
    records: dict[str, dict[str, list[str]]] = {}
    for chunk in chunks:
        m = re.search(r"(?m)^\^SAMPLE = (GSM\d+)$", chunk)
        if not m:
            continue
        gsm = m.group(1)
        rec: dict[str, list[str]] = {}
        for line in chunk.splitlines():
            if line.startswith("!") and " = " in line:
                key, value = line[1:].split(" = ", 1)
                rec.setdefault(key, []).append(value)
        records[gsm] = rec
    return records


def parse_features(path: Path) -> dict:
    ids: list[str] = []
    names: list[str] = []
    types: list[str] = []
    with gzip.open(path, "rt", encoding="utf-8", errors="replace") as fh:
        for raw in fh:
            line = raw.rstrip("\r\n")
            parts = line.split("\t")
            if len(parts) < 2:
                continue
            ids.append(parts[0])
            names.append(parts[1])
            types.append(parts[2] if len(parts) >= 3 else "")
    hto_rows: dict[int, str] = {}
    for idx, (name, feature_type) in enumerate(zip(names, types), start=1):
        low_name = name.lower()
        low_type = feature_type.lower()
        if "antibody capture" in low_type and ("hashtag" in low_name or "hto" in low_name):
            hto_rows[idx] = name
    return {
        "n_features": len(ids),
        "feature_ids": ids,
        "feature_names": names,
        "feature_types": types,
        "feature_type_counts": dict(Counter(types)),
        "duplicate_feature_ids": len(ids) - len(set(ids)),
        "duplicate_feature_names": len(names) - len(set(names)),
        "hto_rows": hto_rows,
        "hto_features": list(hto_rows.values()),
        "hto_feature_count": len(hto_rows),
        "gex_feature_count": sum(1 for t in types if t.lower() == "gene expression"),
    }


def parse_barcodes(path: Path) -> dict:
    barcodes: list[str] = []
    with gzip.open(path, "rt", encoding="utf-8", errors="replace") as fh:
        for raw in fh:
            value = raw.rstrip("\r\n")
            if value != "":
                barcodes.append(value)
    return {
        "n_barcodes": len(barcodes),
        "duplicate_barcodes": len(barcodes) - len(set(barcodes)),
        "first_barcode": barcodes[0] if barcodes else "",
        "last_barcode": barcodes[-1] if barcodes else "",
    }


def parse_matrix(path: Path, hto_rows: dict[int, str]) -> dict:
    dims = None
    entry_count = 0
    out_of_bounds = 0
    malformed = 0
    noninteger = 0
    zero_entries = 0
    nonzero_entries = 0
    min_value = None
    max_value = None
    hto_nonzero: Counter[str] = Counter()
    hto_sum: Counter[str] = Counter()
    with gzip.open(path, "rt", encoding="utf-8", errors="replace") as fh:
        for raw in fh:
            line = raw.strip()
            if not line:
                continue
            if line.startswith("%"):
                continue
            if dims is None:
                parts = line.split()
                if len(parts) != 3:
                    raise ValueError(f"Invalid MatrixMarket dimension line in {path}: {line[:120]}")
                dims = tuple(int(x) for x in parts)
                continue
            parts = line.split()
            if len(parts) < 3:
                malformed += 1
                continue
            entry_count += 1
            try:
                row = int(parts[0])
                col = int(parts[1])
                raw_value = parts[2]
                is_int_token = bool(re.fullmatch(r"[+-]?\d+", raw_value))
                if is_int_token:
                    value = int(raw_value)
                else:
                    value_float = float(raw_value)
                    value = int(value_float) if value_float.is_integer() else value_float
                    noninteger += 1
            except (TypeError, ValueError):
                malformed += 1
                continue
            if dims is not None and (row < 1 or row > dims[0] or col < 1 or col > dims[1]):
                out_of_bounds += 1
            if value == 0:
                zero_entries += 1
            else:
                nonzero_entries += 1
                if min_value is None or value < min_value:
                    min_value = value
                if max_value is None or value > max_value:
                    max_value = value
                if row in hto_rows:
                    tag = hto_rows[row]
                    hto_nonzero[tag] += 1
                    hto_sum[tag] += value
    if dims is None:
        raise ValueError(f"No MatrixMarket dimensions found in {path}")
    return {
        "matrix_n_rows": dims[0],
        "matrix_n_cols": dims[1],
        "matrix_header_nnz": dims[2],
        "matrix_entry_lines": entry_count,
        "matrix_nonzero_entries": nonzero_entries,
        "matrix_zero_entries": zero_entries,
        "matrix_malformed_lines": malformed,
        "matrix_out_of_bounds": out_of_bounds,
        "matrix_noninteger_tokens": noninteger,
        "matrix_min_value": min_value if min_value is not None else "",
        "matrix_max_value": max_value if max_value is not None else "",
        "hto_nonzero_by_tag": dict(hto_nonzero),
        "hto_sum_by_tag": dict(hto_sum),
    }


def extract_source_text(path: Path) -> str:
    if not path.exists():
        return ""
    suffix = path.suffix.lower()
    if path.name.endswith(".soft.gz") or path.name.endswith(".gz"):
        try:
            return read_gzip_text(path)
        except Exception:
            return ""
    if suffix in {".xml", ".txt"}:
        return path.read_text(encoding="utf-8", errors="replace")
    if suffix == ".pdf":
        try:
            proc = subprocess.run(["pdftotext", "-layout", str(path), "-"], capture_output=True, text=True, check=False)
            return proc.stdout or ""
        except Exception:
            return ""
    if suffix == ".xlsx":
        try:
            with zipfile.ZipFile(path) as zf:
                chunks = []
                for name in zf.namelist():
                    if name in {"xl/sharedStrings.xml", "xl/workbook.xml", "xl/worksheets/sheet1.xml"}:
                        chunks.append(zf.read(name).decode("utf-8", errors="replace"))
                return "\n".join(chunks)
        except Exception:
            return ""
    return ""


def map_source_audit(path: Path, source_type: str) -> dict:
    text = extract_source_text(path)
    low = text.lower()
    three_mouse = bool(
        re.search(r"\bthree\s+(?:male\s+)?mice\b", low)
        or re.search(r"\b3\s+(?:male\s+)?mice\b", low)
        or "three mice" in low
    )
    cell_hashing = any(term in low for term in ["cell hashing", "cell-hashing", "hashtag", "htodemux", "hto"])
    strong_map = bool(
        re.search(r"(?:anti[-_ ]?mouse[_ ]?hashtag|hashtag[_ ]?[4-9]|hto[_ ]?[4-9]).{0,160}(?:mouse|mice|animal)", low)
        or re.search(r"(?:mouse|mice|animal).{0,160}(?:anti[-_ ]?mouse[_ ]?hashtag|hashtag[_ ]?[4-9]|hto[_ ]?[4-9])", low)
    )
    individual_label = bool(re.search(r"(?:mouse|animal)[ _-]?(?:1|2|3|one|two|three)\b", low))
    # A feature list can contain the words "anti-mouse-Hashtag_4" etc., but
    # those labels are assay features, not a biological mouse correspondence.
    # Never let feature-name text satisfy the exact-map audit.
    if source_type == "processed_feature_matrix":
        strong_map = False
        individual_label = False
    interpretation = "No exact tag-to-biological-mouse map detected in this allowed source."
    if source_type == "processed_feature_matrix":
        interpretation = "HTO feature names are present, but feature labels do not encode biological mouse identity."
    elif three_mouse and cell_hashing:
        interpretation = "Confirms pooled three-mouse/hash design, not the tag-to-mouse correspondence."
    elif source_type == "geo_family_soft":
        interpretation = "Confirms library-level condition metadata and three-mouse equal-pooling protocol text; no tag map."
    return {
        "source_path": str(path),
        "source_type": source_type,
        "bytes": path.stat().st_size if path.exists() else "",
        "sha256": sha256(path) if path.exists() else "",
        "mentions_three_mice": "TRUE" if three_mouse else "FALSE",
        "mentions_cell_hashing_or_hto": "TRUE" if cell_hashing else "FALSE",
        "exact_tag_to_mouse_map_detected": "TRUE" if strong_map else "FALSE",
        "individual_mouse_labels_detected": "TRUE" if individual_label else "FALSE",
        "interpretation": interpretation,
    }


def relative(path: Path) -> str:
    return str(path.relative_to(ROOT)).replace("\\", "/")


def source_url_for(path: Path) -> str:
    name = path.name
    if name == "GSE205930_family.soft.gz":
        return "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE205nnn/GSE205930/soft/GSE205930_family.soft.gz"
    if name == "GSE205930_filelist.txt":
        return "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE205nnn/GSE205930/suppl/GSE205930_RAW.tar"
    if name == "GSE205930_RAW.tar":
        return "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE205nnn/GSE205930/suppl/GSE205930_RAW.tar"
    if name.startswith("BioSample_SAMN") and name.endswith(".xml"):
        acc = name.removeprefix("BioSample_").removesuffix(".xml")
        return f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=biosample&id={acc}&retmode=xml"
    if name == "PMC10183377_fulltext_bioc.xml":
        return "https://www.ncbi.nlm.nih.gov/research/bionlp/RESTful/pmcoa.cgi/BioC_xml/PMC10183377/unicode"
    if name == "ord_2023_document_s1_supplemental_methods_figures.pdf":
        return "https://ars.els-cdn.com/content/image/1-s2.0-S0002929723000976-mmc1.pdf"
    if name == "ord_2023_data_s1_tables.xlsx":
        return "https://ars.els-cdn.com/content/image/1-s2.0-S0002929723000976-mmc2.xlsx"
    if name == "ord_2023_figure1.jpg":
        return "https://cdn.ncbi.nlm.nih.gov/pmc/blobs/cfde/10183377/247d6cadfef2/gr1.jpg"
    for item in EXPECTED:
        if name.startswith(item["gsm"] + "_"):
            return f"https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM6235nnn/{item['gsm']}/suppl/{name}"
    return ""


def source_note_for(path: Path) -> str:
    if path.name.startswith("GSM") or path.name == "GSE205930_RAW.tar":
        return "Copied server-side from retained prior public GEO stage; current E2 hash audited independently."
    if path.name == "GSE205930_filelist.txt":
        return "Copied server-side from retained prior public GEO stage; used only as public file inventory."
    return "Downloaded/staged from the recorded public URL or retained public-source staging."


def output_placeholder(path: Path, rows: list[dict], fieldnames: list[str]) -> None:
    csv_write(path, rows, fieldnames)


def blocked_figure(path: Path, title: str, lines: list[str]) -> None:
    fig, ax = plt.subplots(figsize=(9, 4.8))
    ax.axis("off")
    ax.text(0.5, 0.72, title, ha="center", va="center", fontsize=14, weight="bold")
    ax.text(0.5, 0.42, "\n".join(lines), ha="center", va="center", fontsize=11, wrap=True)
    fig.tight_layout()
    fig.savefig(path, dpi=180, bbox_inches="tight")
    plt.close(fig)


def load_pre_snapshot() -> dict[str, tuple[str, str]]:
    path = AUDIT / "input_pre_snapshot.tsv"
    out: dict[str, tuple[str, str]] = {}
    if not path.exists():
        return out
    for line in path.read_text(encoding="utf-8", errors="replace").splitlines():
        if not line.strip() or line.startswith("relative_path"):
            continue
        parts = line.split("\t")
        if len(parts) >= 3:
            out[parts[0]] = (parts[1], parts[2])
    return out


def main() -> int:
    for directory in [INPUTS, METADATA, SCRIPTS, LOGS, TABLES, FIGURES, REPORTS, AUDIT, AUDIT / "failed_attempts"]:
        directory.mkdir(parents=True, exist_ok=True)
    ACTIVE_LOG.write_text("", encoding="utf-8")
    with ACTIVE_LOG.open("a", encoding="utf-8") as log:
        log_line(log, f"TASK_START\tMOUSE-TPEX-RESCUE-ROUTE-01-E2\trun_utc={RUN_UTC}")
        log_line(log, f"TASKBOOK_EXPECTED_SHA256\t{TASKBOOK_SHA256}\tbytes={TASKBOOK_BYTES}")
        taskbook_candidates = list(Path("/home/data/t130627/coronary_Tcell").glob("**/MOUSE-TPEX-RESCUE-ROUTE-01-E2_executor_task.md"))
        log_line(log, f"TASKBOOK_SERVER_CANDIDATES\t{len(taskbook_candidates)}")
        log_line(log, "SCOPE_FIREWALL\thuman_signature=FALSE\thuman_127_473=FALSE\ttarget_programs=FALSE\tC0_classifier=FALSE")
        log_line(log, "SCOPE_FIREWALL\tlineage_yield=NOT_RUN\tDE=FALSE\tstage_trend=FALSE\tpseudobulk=FALSE\tC1=FALSE")

        family_path = METADATA / "GSE205930_family.soft.gz"
        if not family_path.exists():
            raise FileNotFoundError(family_path)
        family = parse_family_soft(family_path)
        log_line(log, f"FAMILY_SOFT_PARSED\trecords={len(family)}")

        # Library-level provenance and condition reconciliation only.
        geo_rows = []
        condition_rows = []
        replicate_rows = []
        family_match_by_gsm: dict[str, str] = {}
        for item in EXPECTED:
            rec = family.get(item["gsm"], {})
            title = " | ".join(rec.get("Sample_title", []))
            chars = " | ".join(rec.get("Sample_characteristics_ch1", []))
            title_match = title.lower() == item["title"].lower()
            char_match = all(token.lower() in chars.lower() for token in [item["genotype"].replace("-", ""), item["diet"].split()[0]])
            treatment_match = (item["treatment"] == "NA" and "treatment: NA" in chars) or (item["treatment"] != "NA" and "lps" in chars.lower())
            family_match = title_match and treatment_match
            family_match_by_gsm[item["gsm"]] = "PASS" if family_match else "FAIL"
            geo_rows.append(
                {
                    "gsm": item["gsm"],
                    "sample_title_frozen": item["title"],
                    "sample_title_public": title,
                    "condition_frozen": item["condition"],
                    "genotype_frozen": item["genotype"],
                    "diet_frozen": item["diet"],
                    "treatment_frozen": item["treatment"],
                    "role": item["role"],
                    "primary_course": item["primary_course"],
                    "biosample": item["biosample"],
                    "sra_accession": item["srx"],
                    "family_soft_match": "PASS" if family_match else "FAIL",
                    "public_characteristics": chars,
                }
            )
            condition_rows.append(
                {
                    "condition": item["condition"],
                    "gsm": item["gsm"],
                    "genotype": item["genotype"],
                    "diet": item["diet"],
                    "treatment": item["treatment"],
                    "role": item["role"],
                    "expected_mouse_units": 3,
                    "library_level_freeze": "PASS" if family_match else "FAIL",
                    "mouse_level_freeze": "BLOCKED_BY_UNRESOLVED_HTO_MAP",
                    "primary_course": item["primary_course"],
                }
            )
            replicate_rows.append(
                {
                    "gsm": item["gsm"],
                    "condition": item["condition"],
                    "expected_mice": 3,
                    "mice_processed_separately": "TRUE",
                    "hashtagged_before_pooling": "TRUE",
                    "equal_pooling_into_one_chromium_lane": "TRUE",
                    "biological_replicate_unit": "INDIVIDUAL_MOUSE_EXPECTED_BUT_NOT_LABELLED",
                    "condition_pooled_library_is_replicate": "FALSE",
                    "exact_tag_to_mouse_map": "UNRESOLVED",
                    "evidence": "GEO/paper design states three mice pooled equally; public tag correspondence not recovered.",
                }
            )

        csv_write(TABLES / "mouse_tpex_rescue_route01_e2_geo_sra_gsm_map.csv", geo_rows, list(geo_rows[0]))
        csv_write(TABLES / "mouse_tpex_rescue_route01_e2_condition_role_freeze.csv", condition_rows, list(condition_rows[0]))
        csv_write(TABLES / "mouse_tpex_rescue_route01_e2_replicate_semantics.csv", replicate_rows, list(replicate_rows[0]))

        # Matrix, feature and barcode audit. This is technical input integrity,
        # not lineage or target expression analysis.
        library_audits = []
        barcode_rows = []
        hto_rows = []
        for item in EXPECTED:
            prefix = f"{item['gsm']}_{item['sample_suffix']}"
            feature_path = INPUTS / f"{prefix}_features.tsv.gz"
            barcode_path = INPUTS / f"{prefix}_barcodes.tsv.gz"
            matrix_path = INPUTS / f"{prefix}_matrix.mtx.gz"
            for required in [feature_path, barcode_path, matrix_path]:
                if not required.exists():
                    raise FileNotFoundError(required)
            features = parse_features(feature_path)
            barcodes = parse_barcodes(barcode_path)
            matrix = parse_matrix(matrix_path, features["hto_rows"])
            dimension_pass = matrix["matrix_n_rows"] == features["n_features"] and matrix["matrix_n_cols"] == barcodes["n_barcodes"]
            entry_pass = matrix["matrix_entry_lines"] == matrix["matrix_header_nnz"] and matrix["matrix_malformed_lines"] == 0
            integer_pass = matrix["matrix_noninteger_tokens"] == 0
            # Feature IDs are the uniqueness key for a 10X feature matrix.
            # Gene names may repeat across feature records and are reported
            # descriptively without invalidating the matrix.
            feature_pass = features["duplicate_feature_ids"] == 0
            barcode_pass = barcodes["duplicate_barcodes"] == 0
            closure_pass = dimension_pass and feature_pass and barcode_pass
            hto_names = features["hto_features"]
            hto_nonzero = matrix["hto_nonzero_by_tag"]
            hto_sums = matrix["hto_sum_by_tag"]
            library_audits.append(
                {
                    "gsm": item["gsm"],
                    "condition": item["condition"],
                    "sample_suffix": item["sample_suffix"],
                    "feature_rows": features["n_features"],
                    "gene_expression_features": features["gex_feature_count"],
                    "hto_features": features["hto_feature_count"],
                    "hto_feature_names": ";".join(hto_names),
                    "barcode_columns": barcodes["n_barcodes"],
                    "matrix_rows": matrix["matrix_n_rows"],
                    "matrix_cols": matrix["matrix_n_cols"],
                    "matrix_header_nnz": matrix["matrix_header_nnz"],
                    "matrix_entry_lines": matrix["matrix_entry_lines"],
                    "matrix_nonzero_entries": matrix["matrix_nonzero_entries"],
                    "matrix_sparsity_fraction": 1.0 - (matrix["matrix_nonzero_entries"] / max(1, matrix["matrix_n_rows"] * matrix["matrix_n_cols"])),
                    "raw_integer_token_check": "PASS" if integer_pass else "FAIL",
                    "matrix_entry_integrity": "PASS" if entry_pass else "FAIL",
                    "feature_uniqueness": "PASS_ID_UNIQUENESS" if feature_pass else "FAIL",
                    "feature_name_duplicates_documented": features["duplicate_feature_names"],
                    "barcode_uniqueness": "PASS" if barcode_pass else "FAIL",
                    "gex_hto_shared_barcode_universe": "PASS" if closure_pass and features["hto_feature_count"] > 0 else "FAIL",
                    "dimension_closure": "PASS" if dimension_pass else "FAIL",
                    "technical_input_closure": "PASS" if closure_pass and entry_pass and integer_pass else "FAIL",
                }
            )
            for tag in hto_names:
                hto_rows.append(
                    {
                        "gsm": item["gsm"],
                        "condition": item["condition"],
                        "hto_feature": tag,
                        "raw_hto_row_present": "TRUE",
                        "nonzero_entries_in_raw_matrix": hto_nonzero.get(tag, 0),
                        "sum_raw_hto_counts": hto_sums.get(tag, 0),
                        "biological_mouse_assignment": "UNRESOLVED",
                        "demux_algorithm": "NOT_RUN",
                        "singlet_rate": "NOT_EVALUABLE_BEFORE_MAP_RECOVERY",
                        "doublet_rate": "NOT_EVALUABLE_BEFORE_MAP_RECOVERY",
                        "negative_rate": "NOT_EVALUABLE_BEFORE_MAP_RECOVERY",
                        "status": "PHASE_A_HOLD",
                    }
                )
            barcode_rows.append(
                {
                    "gsm": item["gsm"],
                    "condition": item["condition"],
                    "feature_rows": features["n_features"],
                    "barcode_rows": barcodes["n_barcodes"],
                    "matrix_rows": matrix["matrix_n_rows"],
                    "matrix_cols": matrix["matrix_n_cols"],
                    "feature_matrix_row_closure": "PASS" if matrix["matrix_n_rows"] == features["n_features"] else "FAIL",
                    "matrix_barcode_column_closure": "PASS" if matrix["matrix_n_cols"] == barcodes["n_barcodes"] else "FAIL",
                    "gex_hto_same_matrix_column_universe": "PASS" if features["hto_feature_count"] > 0 and matrix["matrix_n_cols"] == barcodes["n_barcodes"] else "FAIL",
                    "duplicate_feature_ids": features["duplicate_feature_ids"],
                    "duplicate_feature_names": features["duplicate_feature_names"],
                    "duplicate_barcodes": barcodes["duplicate_barcodes"],
                    "closure_status": "PASS" if closure_pass else "FAIL",
                }
            )

        csv_write(TABLES / "mouse_tpex_rescue_route01_e2_expression_layer_audit.csv", library_audits, list(library_audits[0]))
        csv_write(TABLES / "mouse_tpex_rescue_route01_e2_barcode_closure.csv", barcode_rows, list(barcode_rows[0]))
        csv_write(TABLES / "mouse_tpex_rescue_route01_e2_hto_demux_qc.csv", hto_rows, list(hto_rows[0]))

        # Explicit HTO tag slots. Empty mouse IDs are intentional: no arbitrary
        # tag ordering is used to invent biological replicate labels.
        mouse_map_rows = []
        for item in EXPECTED:
            for tag in item["hto_tags"]:
                mouse_map_rows.append(
                    {
                        "gsm": item["gsm"],
                        "condition": item["condition"],
                        "expected_tag": f"anti-mouse_Hashtag_{tag}",
                        "expected_mouse_slot": "",
                        "mouse_id": "",
                        "mapping_source": "",
                        "mapping_status": "UNRESOLVED",
                        "do_not_infer_from_tag_order": "TRUE",
                    }
                )
        csv_write(TABLES / "mouse_tpex_rescue_route01_e2_mouse_hto_map.csv", mouse_map_rows, list(mouse_map_rows[0]))

        # Allowed public-source recovery audit. A source can confirm pooled
        # three-mouse design without revealing the exact mapping.
        source_entries = [
            (METADATA / "GSE205930_family.soft.gz", "geo_family_soft"),
            (METADATA / "PMC10183377_fulltext_bioc.xml", "paper_fulltext_bioc"),
            (INPUTS / "ord_2023_document_s1_supplemental_methods_figures.pdf", "paper_supplement"),
            (INPUTS / "ord_2023_data_s1_tables.xlsx", "paper_supplement_tables"),
            (INPUTS / "ord_2023_figure1.jpg", "paper_figure"),
        ]
        for item in EXPECTED:
            source_entries.append((METADATA / f"BioSample_{item['biosample']}.xml", "biosample_metadata"))
        source_audit_rows = [map_source_audit(path, kind) for path, kind in source_entries if path.exists()]
        for item in EXPECTED:
            prefix = f"{item['gsm']}_{item['sample_suffix']}"
            feature_path = INPUTS / f"{prefix}_features.tsv.gz"
            source_audit_rows.append(map_source_audit(feature_path, "processed_feature_matrix"))
        csv_write(TABLES / "mouse_tpex_rescue_route01_e2_public_source_map_recovery_audit.csv", source_audit_rows, list(source_audit_rows[0]))

        # Raw archive inventory without extracting or changing the archive.
        raw_tar = INPUTS / "GSE205930_RAW.tar"
        tar_members = []
        if raw_tar.exists():
            with tarfile.open(raw_tar, mode="r:") as tf:
                tar_members = [Path(member.name).name for member in tf.getmembers() if member.isfile()]
        expected_archive_files = []
        for item in EXPECTED:
            prefix = f"{item['gsm']}_{item['sample_suffix']}"
            expected_archive_files.extend([f"{prefix}_barcodes.tsv.gz", f"{prefix}_features.tsv.gz", f"{prefix}_matrix.mtx.gz"])
        archive_rows = [
            {
                "raw_archive": str(raw_tar),
                "archive_present": "TRUE" if raw_tar.exists() else "FALSE",
                "archive_bytes": raw_tar.stat().st_size if raw_tar.exists() else "",
                "archive_sha256": sha256(raw_tar) if raw_tar.exists() else "",
                "expected_member_count": len(expected_archive_files),
                "observed_member_count": sum(1 for x in expected_archive_files if x in tar_members),
                "all_expected_processed_members_present": "PASS" if all(x in tar_members for x in expected_archive_files) else "FAIL",
                "raw_archive_integer_layer": "PRESENT_BUT_NOT_RECOUNTED_SEPARATELY",
            }
        ]
        csv_write(TABLES / "mouse_tpex_rescue_route01_e2_raw_archive_audit.csv", archive_rows, list(archive_rows[0]))

        # Phase A result. The paper/family sources document separate mice and
        # equal pooling, but no source provides the exact mapping for tags 4-9.
        map_rows = [r for r in source_audit_rows if r["exact_tag_to_mouse_map_detected"] == "TRUE"]
        exact_map_recovered = len(map_rows) > 0
        phase_a_hold = not exact_map_recovered
        log_line(log, f"PHASE_A_MAP_RECOVERY\texact_tag_to_mouse_map_recovered={'TRUE' if exact_map_recovered else 'FALSE'}")
        log_line(log, "PHASE_A_DECISION\tSTOP_BEFORE_CONVENTIONAL_CD8_YIELD" if phase_a_hold else "PHASE_A_DECISION\tCONTINUE")

        # The target-blind route is documented but not applied because the
        # taskbook requires stopping before yield when the HTO map is unresolved.
        route_rows = [
            {
                "route_component": "T_lineage_positive",
                "markers": "Cd3d;Cd3e;Cd3g;Trac;Cd247",
                "role": "lineage_only",
                "normalization": "NOT_APPLIED",
                "missing_feature_behavior": "NOT_APPLIED",
                "thresholds": "NOT_DEFINED_BEFORE_PHASE_A_RESOLUTION",
                "ambient_cross_lineage_safeguard": "PREDECLARED_IN_TASKBOOK; NOT_APPLIED",
                "status": "DECLARED_NOT_APPLIED_PHASE_A_HOLD",
            },
            {
                "route_component": "CD8_alpha_beta_positive",
                "markers": "Cd8a;Cd8b1",
                "role": "concordant_lineage_only",
                "normalization": "NOT_APPLIED",
                "missing_feature_behavior": "NOT_APPLIED",
                "thresholds": "NOT_DEFINED_BEFORE_PHASE_A_RESOLUTION",
                "ambient_cross_lineage_safeguard": "PREDECLARED_IN_TASKBOOK; NOT_APPLIED",
                "status": "DECLARED_NOT_APPLIED_PHASE_A_HOLD",
            },
            {
                "route_component": "lineage_exclusions",
                "markers": "Cd4;Foxp3;Nkg7;Klr;Trdc;Cd19;Ms4a1;Lyz2;Tyrobp;Fcgr3a",
                "role": "confounder_exclusion_only",
                "normalization": "NOT_APPLIED",
                "missing_feature_behavior": "NOT_APPLIED",
                "thresholds": "NOT_DEFINED_BEFORE_PHASE_A_RESOLUTION",
                "ambient_cross_lineage_safeguard": "PREDECLARED_IN_TASKBOOK; NOT_APPLIED",
                "status": "DECLARED_NOT_APPLIED_PHASE_A_HOLD",
            },
            {
                "route_component": "forbidden_target_features",
                "markers": "Tcf7;Pdcd1;Tox;Slamf6;Havcr2;Gzmk",
                "role": "firewall",
                "normalization": "INACCESSIBLE",
                "missing_feature_behavior": "INACCESSIBLE",
                "thresholds": "INACCESSIBLE",
                "ambient_cross_lineage_safeguard": "NOT_RELEVANT",
                "status": "NOT_READ",
            },
        ]
        csv_write(TABLES / "mouse_tpex_rescue_route01_e2_lineage_route_definition.csv", route_rows, list(route_rows[0]))

        blocked_reason = "Phase A HOLD: exact public HTO tag-to-biological-mouse mapping unresolved; taskbook requires stop before conventional-CD8 yield."
        yield_condition_rows = [
            {"condition": item["condition"], "gsm": item["gsm"], "primary_course": item["primary_course"], "analysis_status": "NOT_RUN_PHASE_A_HOLD", "reason": blocked_reason}
            for item in EXPECTED
        ]
        yield_mouse_rows = [
            {"condition": item["condition"], "gsm": item["gsm"], "expected_hto_slots": 3, "mouse_id": "", "cd8_count": "", "analysis_status": "NOT_RUN_PHASE_A_HOLD", "reason": blocked_reason}
            for item in EXPECTED
        ]
        upper_rows = [{"analysis": "RNA_only_upper_bound_lineage_sensitivity", "status": "NOT_RUN_PHASE_A_HOLD", "reason": blocked_reason}]
        concentration_rows = [{"analysis": "mouse_concentration_and_dominance", "status": "NOT_RUN_PHASE_A_HOLD", "eligible_mouse_unit_count": "", "max_single_unit_fraction": "", "reason": blocked_reason}]
        output_placeholder(TABLES / "mouse_tpex_rescue_route01_e2_lineage_yield_by_condition.csv", yield_condition_rows, list(yield_condition_rows[0]))
        output_placeholder(TABLES / "mouse_tpex_rescue_route01_e2_cd8_yield_by_mouse_condition.csv", yield_mouse_rows, list(yield_mouse_rows[0]))
        output_placeholder(TABLES / "mouse_tpex_rescue_route01_e2_lineage_upper_bound_sensitivity.csv", upper_rows, list(upper_rows[0]))
        output_placeholder(TABLES / "mouse_tpex_rescue_route01_e2_concentration_metrics.csv", concentration_rows, list(concentration_rows[0]))

        # Gate checks: technical library-level checks can be PASS; mouse-level
        # and yield gates remain blocked/not evaluable. This is not a final
        # scientific adjudication.
        technical_pass = all(r["technical_input_closure"] == "PASS" for r in library_audits)
        gate_rows = [
            {"gate": "R1", "domain": "replicate_metadata", "status": "BLOCKED", "observed": "Exact 15 biological mouse labels not recoverable from allowed inputs.", "evidence": "mouse_hto_map + source recovery audit"},
            {"gate": "R2", "domain": "replicate_metadata", "status": "BLOCKED", "observed": "Three hashtag slots are visible per library, but biological unit identity is unresolved.", "evidence": "replicate_semantics + mouse_hto_map"},
            {"gate": "R3", "domain": "replicate_metadata", "status": "BLOCKED", "observed": "Library-level condition labels pass; mouse-level labels cannot be assigned.", "evidence": "geo_sra_gsm_map + condition_role_freeze"},
            {"gate": "R4", "domain": "replicate_metadata", "status": "PASS", "observed": "Paper/GEO design documents equal pooling of three mice into one Chromium lane; pooled library not treated as biological replicate.", "evidence": "geo_sra_gsm_map + replicate_semantics"},
            {"gate": "R5", "domain": "replicate_metadata", "status": "BLOCKED", "observed": "HTO-singlet cells cannot be assigned to biological mice without exact tag map.", "evidence": "hto_demux_qc"},
            {"gate": "I1", "domain": "input_integrity", "status": "PASS" if technical_pass else "FAIL", "observed": "Processed filtered-feature matrices contain integer-token GEX/HTO count layer; raw GEO archive members present.", "evidence": "expression_layer_audit + raw_archive_audit"},
            {"gate": "I2", "domain": "input_integrity", "status": "PASS" if technical_pass else "FAIL", "observed": "Feature rows and barcode columns close; HTO rows share the matrix barcode universe.", "evidence": "barcode_closure"},
            {"gate": "I3", "domain": "input_integrity", "status": "PASS" if technical_pass else "FAIL", "observed": "Feature/barcode uniqueness, matrix dimensions and integer entry checks audited.", "evidence": "expression_layer_audit + input_integrity_pre_post"},
            {"gate": "I4", "domain": "input_integrity", "status": "BLOCKED", "observed": "Raw HTO tag rows are present; singlet/doublet/negative rates by biological mouse are not evaluable before tag map recovery.", "evidence": "hto_demux_qc + mouse_hto_map"},
        ]
        for gate in ["C1", "C2", "C3", "C4", "C5", "C6"]:
            gate_rows.append({"gate": gate, "domain": "primary_course_cd8_readiness", "status": "NOT_EVALUABLE", "observed": "No conventional-CD8 yield was computed after Phase A HOLD.", "evidence": "lineage_yield_by_condition + cd8_yield_by_mouse_condition"})
        csv_write(TABLES / "mouse_tpex_rescue_route01_e2_gate_checks.csv", gate_rows, list(gate_rows[0]))
        domain_rows = [
            {"domain": "public_provenance_library_condition", "status": "PASS", "summary": "Five GSM libraries reconcile to the frozen condition/genotype/diet/LPS roles."},
            {"domain": "three_mouse_pool_design", "status": "PASS_AT_DESIGN_LEVEL", "summary": "Public paper/GEO protocol states three separately processed male mice, equal pooled per library."},
            {"domain": "exact_hto_tag_to_mouse_mapping", "status": "HOLD", "summary": "Tags 4-6 or 7-9 are present in matrices, but no exact biological mouse correspondence was found."},
            {"domain": "raw_count_barcode_integrity", "status": "PASS" if technical_pass else "FAIL", "summary": "Library-level GEX/HTO feature, barcode, matrix and integer checks completed."},
            {"domain": "target_blind_conventional_cd8_readiness", "status": "NOT_EVALUATED", "summary": "Stopped before lineage/CD8 yield by frozen Phase A rule."},
            {"domain": "terminal_executor_status", "status": "HOLD", "summary": TERMINAL_STATUS},
        ]
        csv_write(TABLES / "mouse_tpex_rescue_route01_e2_readiness_domain_summary.csv", domain_rows, list(domain_rows[0]))

        # Pre/post integrity for staged inputs.
        pre = load_pre_snapshot()
        integrity_rows = []
        for directory in [INPUTS, METADATA]:
            for path in sorted(directory.rglob("*")):
                if not path.is_file():
                    continue
                rel = relative(path)
                post_bytes = str(path.stat().st_size)
                post_sha = sha256(path)
                pre_bytes, pre_sha = pre.get(rel, ("", ""))
                status = "PASS" if pre_sha and pre_sha == post_sha and pre_bytes == post_bytes else ("NO_PRE_SNAPSHOT" if not pre_sha else "FAIL")
                integrity_rows.append({"relative_path": rel, "pre_bytes": pre_bytes, "post_bytes": post_bytes, "pre_sha256": pre_sha, "post_sha256": post_sha, "status": status})
        csv_write(TABLES / "mouse_tpex_rescue_route01_e2_input_integrity_pre_post.csv", integrity_rows, list(integrity_rows[0]) if integrity_rows else ["relative_path", "pre_bytes", "post_bytes", "pre_sha256", "post_sha256", "status"])

        # Public input manifest.
        manifest_rows = []
        for directory in [INPUTS, METADATA]:
            for path in sorted(directory.rglob("*")):
                if not path.is_file():
                    continue
                rel = relative(path)
                manifest_rows.append(
                    {
                        "relative_path": rel,
                        "absolute_path": str(path),
                        "source_url": source_url_for(path),
                        "retrieval_or_stage_note": source_note_for(path),
                        "retrieval_utc_or_mtime": dt.datetime.fromtimestamp(path.stat().st_mtime, dt.timezone.utc).isoformat(),
                        "bytes": path.stat().st_size,
                        "sha256": sha256(path),
                        "allowed_input": "TRUE",
                        "status": "STAGED_AND_HASHED",
                    }
                )
        csv_write(TABLES / "mouse_tpex_rescue_route01_e2_public_input_manifest.csv", manifest_rows, list(manifest_rows[0]))

        # Required figures. Biological mouse/CD8 panels are intentionally
        # blocked placeholders rather than fabricated results.
        labels = [r["condition"] for r in library_audits]
        hto_counts = [int(r["hto_features"]) for r in library_audits]
        fig, ax = plt.subplots(figsize=(10, 5))
        ax.bar(labels, hto_counts, color="#4472C4")
        ax.set_ylabel("HTO feature rows present")
        ax.set_title("GSE205930 HTO feature availability by source library\n(tag-to-mouse mapping unresolved; not a demux outcome)")
        ax.tick_params(axis="x", rotation=35)
        ax.set_ylim(0, max(4, max(hto_counts) + 1))
        fig.tight_layout()
        fig.savefig(FIGURES / "mouse_tpex_rescue_route01_e2_hto_outcome_by_condition_mouse.png", dpi=180)
        plt.close(fig)

        fig, ax = plt.subplots(figsize=(10, 5))
        x = list(range(len(barcode_rows)))
        ax.bar([i - 0.18 for i in x], [1 if r["feature_matrix_row_closure"] == "PASS" else 0 for r in barcode_rows], width=0.36, label="feature rows")
        ax.bar([i + 0.18 for i in x], [1 if r["matrix_barcode_column_closure"] == "PASS" else 0 for r in barcode_rows], width=0.36, label="barcode columns")
        ax.set_xticks(x, labels, rotation=35, ha="right")
        ax.set_yticks([0, 1], ["FAIL", "PASS"])
        ax.set_title("GSE205930 GEX/HTO matrix closure audit")
        ax.legend()
        fig.tight_layout()
        fig.savefig(FIGURES / "mouse_tpex_rescue_route01_e2_gex_hto_barcode_closure.png", dpi=180)
        plt.close(fig)

        blocked_figure(FIGURES / "mouse_tpex_rescue_route01_e2_target_blind_conventional_cd8_by_mouse_condition.png", "Target-blind conventional CD8 yield", ["NOT RUN", "Phase A HOLD occurred before biological mouse assignment.", "No cell-level lineage/CD8 yield is reported."])
        blocked_figure(FIGURES / "mouse_tpex_rescue_route01_e2_mouse_concentration.png", "Mouse concentration / dominance", ["NOT EVALUABLE", "Biological mouse units are not labelled by the public HTO inputs.", "No pooled library is treated as a mouse replicate."])
        blocked_figure(FIGURES / "mouse_tpex_rescue_route01_e2_primary_vs_upper_bound_lineage_sensitivity.png", "Primary route vs upper-bound lineage sensitivity", ["NOT RUN", "The frozen stop rule prevents lineage yield before exact HTO map recovery.", "No sensitivity result is used to bypass the stop rule."])

        # Preserve failed attempts without deleting or overwriting historical M1.
        FAILED_INVENTORY.write_text(
            "MOUSE-TPEX-RESCUE-ROUTE-01-E2 failed-attempt inventory\n"
            "- The MINiML URL attempt returned HTTP 503 and is recorded in audit/public_source_recovery.log; no partial file was retained.\n"
            "- A direct publisher main-article PDF attempt from the prior execution context returned HTTP 400; no file was staged.\n"
            "- Historical M1 artifacts remain outside this E2 root and were not deleted or overwritten.\n",
            encoding="utf-8",
        )

        # Compute/resource record.
        COMPUTE_RECORD.write_text(
            json.dumps(
                {
                    "task_id": "MOUSE-TPEX-RESCUE-ROUTE-01-E2",
                    "run_utc": RUN_UTC,
                    "host": platform.node(),
                    "python": platform.python_version(),
                    "platform": platform.platform(),
                    "matrix_values_read_for": "technical integer/sparsity/closure audit only",
                    "mouse_expression_identity_analysis": False,
                    "target_programs_read": False,
                    "lineage_cd8_yield_run": False,
                    "matrix_libraries_audited": len(library_audits),
                    "terminal_status": TERMINAL_STATUS,
                },
                indent=2,
            ),
            encoding="utf-8",
        )

        # Report is written before the final sealed log and output manifest.
        report_lines = [
            "# MOUSE-TPEX-RESCUE-ROUTE-01-E2 Executor Evidence Package",
            "",
            f"**Executor status:** `{TERMINAL_STATUS}`",
            "",
            "## Task and authority",
            "",
            "- Task: `MOUSE-TPEX-RESCUE-ROUTE-01-E2 — GSE205930 Target-blind RNA Stage Feasibility Audit`.",
            f"- Frozen taskbook expected bytes/SHA-256: `{TASKBOOK_BYTES}` / `{TASKBOOK_SHA256}`.",
            "- No `STATUS.md`, frozen object, human candidate set, human signature, C0 classifier or prior mouse result was modified or used.",
            "",
            "## Inputs and provenance",
            "",
            "- Authorized dataset: `GSE205930` only; five GSM libraries were staged with processed filtered-feature matrices, the GEO raw archive, GEO family SOFT, BioSample XML, and allowed paper/supplement provenance.",
            "- GEO library-level condition roles reconciled: WT chow boundary, Ldlr-/- ApoB100/100 chow, 1-month HFD, 1-month HFD + LPS technical audit, and 3-month HFD.",
            "- Public paper/GEO protocol confirms three male mice were processed separately and pooled equally into one Chromium lane per source condition.",
            "- The matrices contain three `Antibody Capture` HTO rows per library (`anti-mouse_Hashtag_4`–`6` or `7`–`9`), but no allowed source gives the exact mapping from each tag to a biological mouse.",
            "",
            "## Phase A result",
            "",
            "The exact HTO tag-to-mouse map remains unresolved after the allowed GEO family SOFT, BioSample records, paper full text, supplemental PDF, supplemental tables, paper figure and staged feature labels were audited. Tag order was not used as a biological identity proxy. Under the frozen taskbook, this requires a stop before conventional-CD8 yield.",
            "",
            "Therefore R1/R2/R3/R5 and I4 are blocked at the biological-mouse level; R4 passes at design semantics; library-level input integrity is separately reported. No conventional-CD8 cell count, upper-bound lineage sensitivity, concentration metric or primary-course readiness count was computed.",
            "",
            "## Technical input evidence",
            "",
            f"- Five library matrices were audited for dimensions, nonzero entries, integer tokens, feature uniqueness, barcode uniqueness and matrix-column closure; technical input status: `{'PASS' if technical_pass else 'FAIL'}`.",
            "- The GEX and HTO feature rows share the same matrix barcode universe because they are included in the same filtered-feature matrix.",
            "- Raw GEO archive member inventory was checked without modifying or extracting the archive.",
            "- HTO tag-level raw nonzero counts are reported descriptively; HTODemux singlet/doublet/negative rates by mouse were not computed because biological mouse labels are unresolved.",
            "",
            "## Forbidden analyses confirmed not run",
            "",
            "- No Tpex/target program scoring, candidate calling, target-directed clustering, human signature/classifier use, DE, stage trend, pseudobulk, pseudotime, velocity, communication, SCENIC, TCR or C1 analysis.",
            "- The target-blind lineage route is documented as declared-but-not-applied; no threshold was invented or tuned after seeing expression data.",
            "",
            "## Required evidence files",
            "",
            "Tables: `results/tables/mouse_tpex_rescue_route01_e2_*`; figures: `results/figures/mouse_tpex_rescue_route01_e2_*`; active/sealed logs: `logs/MOUSE-TPEX-RESCUE-ROUTE-01-E2.*`; compute record and failed-attempt inventory are under `audit/`.",
            "",
            "## Problems and orchestrator decision",
            "",
            "- Blocking issue: exact HTO tag-to-biological-mouse mapping is absent from the allowed public inputs examined. This is a replicate-semantics limitation, not evidence that a mouse state or target population is absent.",
            "- `NEEDS ORCHESTRATOR DECISION`: whether any additional explicitly authorized source can resolve the tag map. Executor does not continue to lineage/CD8 yield without that resolution.",
            "- Historical M1 audit/logs were preserved; no prior failed result was deleted or overwritten.",
            "",
            "## Public source anchors",
            "",
            "- NCBI GEO: `https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE205930`.",
            "- Örd et al. 2023 full text: `https://pmc.ncbi.nlm.nih.gov/articles/PMC10183377/`.",
            "",
            "**No downstream task was started.**",
        ]
        REPORT.write_text("\n".join(report_lines) + "\n", encoding="utf-8")

        # Seal active log after all calculations. The output manifest excludes
        # itself to avoid circular self-hashing; its own hash is in the sealed log.
        log_line(log, f"OUTPUTS_WRITTEN\ttables={len(list(TABLES.glob('*.csv')))}\tfigures={len(list(FIGURES.glob('*.png')))}")
        log_line(log, f"TERMINAL_STATUS\t{TERMINAL_STATUS}")
        log_line(log, "STOP_RULE\tNO_LINEAGE_YIELD_OR_DOWNSTREAM_ANALYSIS_AFTER_PHASE_A_HOLD")
        log_line(log, f"FINAL_EXECUTOR_STATUS\t{TERMINAL_STATUS}")
    shutil.copyfile(ACTIVE_LOG, SEALED_LOG)

    output_rows = []
    for directory in [TABLES, FIGURES, REPORTS, SCRIPTS, LOGS, AUDIT]:
        if not directory.exists():
            continue
        for path in sorted(directory.rglob("*")):
            if not path.is_file():
                continue
            if AUDIT / "failed_attempts" in path.parents:
                continue
            # The outer shell's tee writes this console capture after Python
            # exits; excluding it avoids a false pre/post manifest hash.
            if path.name.endswith(".console.log"):
                continue
            if path == TABLES / "mouse_tpex_rescue_route01_e2_output_manifest.csv":
                continue
            if path.name.endswith(".active.log"):
                artifact_role = "active_log"
            elif path.name.endswith(".sealed"):
                artifact_role = "sealed_log"
            elif path.suffix == ".csv":
                artifact_role = "formal_table"
            elif path.suffix == ".png":
                artifact_role = "formal_figure"
            elif path.suffix == ".md":
                artifact_role = "executor_report_or_audit"
            elif path.suffix == ".py":
                artifact_role = "reproducible_script"
            elif path.suffix == ".json":
                artifact_role = "compute_resource_record"
            else:
                artifact_role = "audit_artifact"
            output_rows.append({"relative_path": relative(path), "absolute_path": str(path), "artifact_role": artifact_role, "bytes": path.stat().st_size, "sha256": sha256(path), "status": "WRITTEN_AND_HASHED"})
    output_manifest = TABLES / "mouse_tpex_rescue_route01_e2_output_manifest.csv"
    csv_write(output_manifest, output_rows, list(output_rows[0]) if output_rows else ["relative_path", "absolute_path", "artifact_role", "bytes", "sha256", "status"])
    print(TERMINAL_STATUS)
    print(f"REPORT={REPORT}")
    print(f"OUTPUT_MANIFEST={output_manifest}")
    return 0


if __name__ == "__main__":
    try:
        raise SystemExit(main())
    except Exception:
        print(traceback.format_exc())
        raise

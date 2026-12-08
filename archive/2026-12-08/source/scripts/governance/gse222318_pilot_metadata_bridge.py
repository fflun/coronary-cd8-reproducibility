"""Input preparation only: exact AZ-AT3 keys, with no biological classification.

Source: author GEO metadata and the frozen feasibility audit. This new adapter
only strips the observed terminal '_2'; the 10x '-1' suffix stays intact.
It does not implement Cell Ranger or infer missing TCR/clonotype information.
"""
from pathlib import Path
import csv
import gzip
import hashlib
import json
import re

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/HUMAN_GSE222318_AZ_AT3_RNA_TCR_TECH_PILOT_01_v1"
source = json.loads((OUT / "inputs/METADATA_SOURCE.json").read_text())
path = ROOT / source["path"]
assert hashlib.sha256(path.read_bytes()).hexdigest() == source["sha256"]
rows = []
total = 0
with gzip.open(path, "rt", newline="") as handle:
    for row in csv.DictReader(handle):
        total += 1
        if row["orig.ident"] != "AZ-AT3":
            continue
        key = row[""]
        match = re.fullmatch(r"([ACGT]{16}-1)_2", key)
        assert match, f"Unexpected AZ-AT3 metadata key: {key}"
        barcode = match.group(1)
        rows.append({"sample": "AZ-AT3", "author_cell_key": key,
                     "observed_sample_suffix": "_2", "raw_10x_barcode": barcode,
                     "composite_key": "AZ-AT3|" + barcode,
                     "nCount_RNA": row["nCount_RNA"],
                     "nFeature_RNA": row["nFeature_RNA"],
                     "percent_mt": row["percent.mt"]})
assert len(rows) == 6030
assert len({r["author_cell_key"] for r in rows}) == len(rows)
assert len({r["raw_10x_barcode"] for r in rows}) == len(rows)
assert all(r["raw_10x_barcode"] + "_2" == r["author_cell_key"] for r in rows)
target = OUT / "tables/AZ_AT3_METADATA_BARCODE_BRIDGE.csv"
with target.open("x", encoding="utf-8", newline="") as handle:
    writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
    writer.writeheader()
    writer.writerows(rows)
receipt = {"source": source, "source_rows": total, "sample": "AZ-AT3",
           "selected_metadata_rows": len(rows), "unique_author_keys": len(rows),
           "unique_raw_barcodes": len(rows), "duplicate_author_keys": 0,
           "duplicate_raw_barcodes_within_sample": 0,
           "observed_suffix": "_2", "roundtrip_key_check": "PASS",
           "rna_matrix_cells": None, "tcr_barcodes": None, "rna_tcr_intersection": None,
           "note": "6030 is author metadata denominator, not verified matrix or TCR denominator.",
           "new_qc_filter": False, "AB_labels": False, "biological_inference": False}
with (OUT / "receipts/METADATA_BRIDGE.json").open("x", encoding="utf-8") as handle:
    json.dump(receipt, handle, indent=2)
print(json.dumps(receipt))

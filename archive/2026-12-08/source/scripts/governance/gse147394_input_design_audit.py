"""Bounded public input audit only. No DE, scores, mapping or candidate selection."""
import csv
import gzip
import hashlib
import io
import json
import math
from pathlib import Path
import platform
import sys
import time
from datetime import datetime, timezone
import urllib.request
import urllib.error
import xml.etree.ElementTree as ET

ROOT = Path(__file__).resolve().parents[2]
TASK = "HUMAN-GSE253903-GSE147394-COMPETING-REFERENCE-INPUT-DESIGN-01"
OUT = ROOT / "results" / "HUMAN_GSE253903_GSE147394_COMPETING_REFERENCE_INPUT_DESIGN_01_v1"
SOURCES = OUT / "sources"


def now():
    return datetime.now(timezone.utc).isoformat()


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def write_json(path, obj):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(obj, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")


def log(**kwargs):
    with (OUT / "network_and_execution.jsonl").open("a", encoding="utf-8") as f:
        f.write(json.dumps({"utc": now(), **kwargs}, ensure_ascii=False) + "\n")


def fetch(url, filename, max_bytes, expected_bytes=None):
    dest = SOURCES / filename
    if dest.exists():
        log(event="reuse_existing", path=str(dest.relative_to(ROOT)), bytes=dest.stat().st_size, sha256=sha(dest))
        return dest
    marker = SOURCES / (filename + ".STOP.json")
    if marker.exists():
        raise RuntimeError("Previous download stop exists; new user recovery authorization required")
    for attempt in (1, 2):
        start = now()
        try:
            req = urllib.request.Request(url, headers={"User-Agent": "PublicMetadataAudit/1.0"})
            with urllib.request.urlopen(req, timeout=30) as response:
                content = response.read(max_bytes + 1)
                if len(content) > max_bytes:
                    raise ValueError("Size exceeds bounded source limit")
                headers = dict(response.headers.items())
                status = response.status
            if expected_bytes is not None and len(content) != expected_bytes:
                raise ValueError(f"Source size conflict: {len(content)} != {expected_bytes}")
            # Download acquisition, not a modification of an existing research artifact.
            with dest.open("xb") as f:
                f.write(content)
            log(event="download_complete", started_utc=start, attempt=attempt, url=url,
                http_status=status, bytes=len(content), sha256=sha(dest), headers=headers)
            return dest
        except Exception as exc:
            log(event="download_failed", started_utc=start, attempt=attempt, url=url,
                error_type=type(exc).__name__, error=str(exc))
            hard = isinstance(exc, (ValueError, FileExistsError)) or (
                isinstance(exc, urllib.error.HTTPError) and exc.code in (401, 403, 404))
            if hard or attempt == 2:
                write_json(marker, {"url": url, "attempt": attempt, "error": str(exc), "utc": now()})
                raise
            time.sleep(60)


def main():
    SOURCES.mkdir(parents=True, exist_ok=True)
    # Real local stdlib interface test using synthetic input; no shared environment changes.
    assert list(csv.reader(io.StringIO(gzip.decompress(gzip.compress(b"g,a,b\nx,0,1\n")).decode())))[1] == ["x", "0", "1"]
    ET.fromstring("<root><sample>synthetic</sample></root>")
    write_json(OUT / "environment_receipt.json", {"status": "PASS", "python": sys.version,
        "executable": sys.executable, "platform": platform.platform(), "dependencies": "stdlib only",
        "synthetic_gzip_csv_xml_test": True, "scientific_compute": False, "utc": now()})
    paths = {
        "counts": fetch("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE147nnn/GSE147394/suppl/GSE147394_datamatrix_rawcounts_dataset1.txt.gz",
            "GSE147394_datamatrix_rawcounts_dataset1.txt.gz", 2_000_000, 1_381_823),
        "soft": fetch("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE147nnn/GSE147394/soft/GSE147394_family.soft.gz",
            "GSE147394_family.soft.gz", 100_000),
        "article": fetch("https://www.ebi.ac.uk/europepmc/webservices/rest/PMC7610790/fullTextXML",
            "PMC7610790.xml", 1_000_000),
    }
    with gzip.open(paths["counts"], "rt", encoding="utf-8-sig") as f:
        lines = [next(f).rstrip("\n") for _ in range(3)]
    soft = gzip.decompress(paths["soft"].read_bytes()).decode("utf-8")
    selected = [line for line in soft.splitlines() if line.startswith(("^SAMPLE", "!Sample_title", "!Sample_characteristics", "!Sample_description", "!Sample_data_processing"))]
    article = ET.parse(paths["article"]).getroot()
    sections = []
    for sec in article.findall(".//sec"):
        title = sec.findtext("title", "")
        if title in ("Flow cytometry and cell sorting", "Bulk RNA-seq", "Bulk RNA-seq data analysis", "Data availability"):
            sections.append({"title": title, "text": " ".join(sec.itertext())})
    write_json(OUT / "source_inspection.json", {"matrix_first_lines": lines,
        "sample_metadata_fields": selected, "article_methods": sections})
    write_json(OUT / "source_manifest.json", [{"role": role, "path": str(path.relative_to(ROOT)),
        "bytes": path.stat().st_size, "sha256": sha(path)} for role, path in paths.items()])
    print(json.dumps({"matrix_first_lines": lines, "sample_metadata_fields": selected}, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()

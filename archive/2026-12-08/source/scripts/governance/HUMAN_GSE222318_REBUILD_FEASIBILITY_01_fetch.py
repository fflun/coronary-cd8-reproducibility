"""Bounded metadata-only HTTP acquisition; never reads FASTQ/BAM bodies.

Uses Python standard library. Adapted request/log/hash pattern from project
artery_exploratory01_metadata.py; no scientific algorithms or package installs.
Retry is manual: project requires 60 s, at most one retry for transient failure.
"""
import argparse
import datetime
import hashlib
import json
from pathlib import Path
import urllib.request

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "reports/planning/HUMAN_GSE222318_RNA_TCR_REBUILD_FEASIBILITY_01_v1"
parser = argparse.ArgumentParser()
parser.add_argument("name")
parser.add_argument("url")
parser.add_argument("--head", action="store_true")
args = parser.parse_args()
assert "/" not in args.name and "\\" not in args.name
if not args.head:
    allowed = (
        "https://www.ebi.ac.uk/ena/portal/api/filereport?",
        "https://www.ebi.ac.uk/ena/browser/api/xml/",
        "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=sra&",
        "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE222nnn/GSE222318/suppl/",
    )
    assert args.url.startswith(allowed)
    assert not args.url.lower().endswith((".gz", ".bam", ".sra", ".zip")), "No data bodies"
record = OUT / "receipts" / (args.name + ".json")
assert not record.exists(), "Never overwrite an attempt receipt"
receipt = dict(url=args.url, method="HEAD" if args.head else "GET",
               start=datetime.datetime.now(datetime.timezone.utc).isoformat(),
               body_limit_bytes=4_000_000, retries=0)
try:
    request = urllib.request.Request(args.url, method=receipt["method"],
                                     headers={"User-Agent": "MetadataFeasibilityAudit/1.0"})
    with urllib.request.urlopen(request, timeout=40) as response:
        safe_headers = {k: v for k, v in response.headers.items()
                        if k.lower() in {"content-length", "content-type",
                                         "content-range", "last-modified",
                                         "etag", "date", "content-md5"}}
        receipt.update(http_status=response.status, final_url=response.url,
                       headers=safe_headers)
        body = b"" if args.head else response.read(4_000_001)
        assert len(body) <= 4_000_000, "Metadata size cap exceeded; stop"
    if not args.head:
        path = OUT / "sources" / args.name
        path.write_bytes(body)
        receipt.update(bytes=len(body), sha256=hashlib.sha256(body).hexdigest(),
                       saved=str(path.relative_to(ROOT)))
    receipt["status"] = "SUCCESS"
except Exception as exc:
    receipt.update(status="FAILED_STOP_REVIEW", error_type=type(exc).__name__,
                   error=str(exc))
finally:
    receipt["end"] = datetime.datetime.now(datetime.timezone.utc).isoformat()
    record.write_text(json.dumps(receipt, indent=2), encoding="utf-8")
    print(json.dumps(receipt))

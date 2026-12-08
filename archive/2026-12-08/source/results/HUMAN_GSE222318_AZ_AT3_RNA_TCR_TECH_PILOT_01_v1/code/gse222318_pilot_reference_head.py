"""One HEAD request to the exact official tutorial reference; no archive body."""
from pathlib import Path
import datetime
import json
import urllib.request

root = Path(__file__).resolve().parents[2]
out = root / "results/HUMAN_GSE222318_AZ_AT3_RNA_TCR_TECH_PILOT_01_v1"
url = "https://cf.10xgenomics.com/supp/cell-vdj/refdata-cellranger-vdj-GRCh38-alts-ensembl-5.0.0.tar.gz"
receipt = {"url": url, "method": "HEAD", "body_downloaded": False,
           "start_utc": datetime.datetime.now(datetime.timezone.utc).isoformat()}
try:
    req = urllib.request.Request(url, method="HEAD")
    with urllib.request.urlopen(req, timeout=25) as response:
        receipt.update(status=response.status, final_url=response.url,
                       headers={k: v for k, v in response.headers.items()
                                if k.lower() in ("content-length", "content-type", "etag", "last-modified")})
except Exception as exc:
    receipt.update(error=type(exc).__name__ + ": " + str(exc))
receipt["end_utc"] = datetime.datetime.now(datetime.timezone.utc).isoformat()
target = out / "receipts/OFFICIAL_REFERENCE_HEAD.json"
with target.open("x", encoding="utf-8") as handle:
    json.dump(receipt, handle, indent=2)
print(json.dumps(receipt))

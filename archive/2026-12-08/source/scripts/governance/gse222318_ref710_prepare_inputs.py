"""Download only the three authorized public inputs, preserving failed attempts.

Serial network transfers avoid concurrent host failures and preserve the single
retry budget. No VDJ/GEX analysis, labels, or scientific models are run.
"""
from pathlib import Path
import csv
import datetime
import gzip
import hashlib
import json
import socket
import time
import urllib.error
import urllib.parse
import urllib.request

ROOT = Path(__file__).resolve().parents[2]
PILOT = ROOT / "results/HUMAN_GSE222318_AZ_AT3_RNA_TCR_TECH_PILOT_01_v1"
RUN = PILOT / "run_ref710_01"
CONFIG = json.loads((RUN / "RUN_CONFIG.json").read_text("utf-8"))
START = RUN / "receipts/INPUT_PREP_STARTED.json"

def now():
    return datetime.datetime.now(datetime.timezone.utc).isoformat()

def save(path, value):
    with path.open("x", encoding="utf-8") as handle:
        json.dump(value, handle, ensure_ascii=False, indent=2)

save(START, dict(start=now(), pid=__import__("os").getpid(), files=3, network_workers=1))
blocked_hosts = set()
results = []
# The smaller processed RNA input establishes an independent usable deliverable.
files = sorted(CONFIG["data_files"], key=lambda item: int(item["bytes"]))
for item in files:
    url = item["url"]
    name = url.rsplit("/", 1)[-1]
    host = urllib.parse.urlsplit(url).hostname
    final = RUN / "inputs" / name
    if host in blocked_hosts:
        results.append(dict(file=name, status="NOT_ATTEMPTED_HOST_ACCESS_REFUSAL"))
        continue
    assert not final.exists(), "Inspect completed inputs before any repeated download"
    downloaded = False
    for attempt in (1, 2):
        partial = RUN / "inputs" / (name + ".attempt%d.partial" % attempt)
        record = dict(file=name, url=url, start=now(), attempt=attempt, method="GET")
        md5 = hashlib.md5()
        sha = hashlib.sha256()
        received = 0
        tick = time.monotonic()
        try:
            with urllib.request.urlopen(url, timeout=60) as response, partial.open("xb") as handle:
                record.update(http_status=response.status, final_url=response.url,
                              content_length=response.headers.get("Content-Length"))
                while True:
                    chunk = response.read(4 * 1024 * 1024)
                    if not chunk:
                        break
                    handle.write(chunk)
                    md5.update(chunk)
                    sha.update(chunk)
                    received += len(chunk)
                    assert received <= int(item["bytes"]), "Unexpected payload exceeds frozen size"
                    if time.monotonic() - tick >= 15:
                        print(json.dumps(dict(file=name, received=received, expected=int(item["bytes"]))), flush=True)
                        tick = time.monotonic()
            record.update(bytes=received, md5=md5.hexdigest(), sha256=sha.hexdigest())
            assert received == int(item["bytes"]), "Frozen byte count mismatch"
            if item.get("publisher_md5"):
                assert md5.hexdigest() == item["publisher_md5"], "Publisher MD5 mismatch"
            # Validate the whole gzip CRC, streaming without retaining raw data.
            print(json.dumps(dict(file=name, status="CHECKSUM_MATCH_GZIP_VALIDATION")), flush=True)
            uncompressed = 0
            with gzip.open(partial, "rb") as handle:
                while True:
                    chunk = handle.read(8 * 1024 * 1024)
                    if not chunk:
                        break
                    uncompressed += len(chunk)
            record.update(gzip_crc="PASS", uncompressed_bytes=uncompressed)
            if item["modality"] == "TCR":
                reads = []
                with gzip.open(partial, "rt", encoding="ascii") as handle:
                    for _ in range(100):
                        lines = [handle.readline().rstrip("\r\n") for _ in range(4)]
                        assert lines[0].startswith("@") and lines[2].startswith("+")
                        assert len(lines[1]) == len(lines[3]) > 0
                        reads.append(len(lines[1]))
                record.update(first_100_fastq_records="PASS", first_100_read_lengths=sorted(set(reads)))
            partial.rename(final)
            record.update(end=now(), status="COMPLETE_INTEGRITY_PASS")
            save(RUN / "receipts" / (name + ".attempt%d.json" % attempt), record)
            results.append(record)
            downloaded = True
            print(json.dumps(record), flush=True)
            break
        except Exception as error:
            record.update(end=now(), status="FAILED", bytes_received=received,
                          error=type(error).__name__ + ": " + str(error))
            save(RUN / "receipts" / (name + ".attempt%d.json" % attempt), record)
            print(json.dumps(record), flush=True)
            if isinstance(error, urllib.error.HTTPError):
                if error.code in (401, 403):
                    blocked_hosts.add(host)
                results.append(record)
                break
            transient = isinstance(error, (urllib.error.URLError, socket.timeout, TimeoutError, ConnectionError))
            if not transient or attempt == 2:
                if transient:
                    blocked_hosts.add(host)
                results.append(record)
                break
            print("Transient failure: retain partial; wait 60 seconds for the sole retry.", flush=True)
            time.sleep(60)
    if downloaded and item["modality"] == "RNA_counts_matrix":
        with gzip.open(final, "rt", encoding="utf-8-sig", newline="") as handle:
            header = next(csv.reader(handle))
        save(RUN / "receipts/RNA_HEADER.json",
             dict(first_column=header[0], matrix_column_count=len(header)-1,
                  unique_column_count=len(set(header[1:])), columns=header[1:],
                  scope="Header only; not expression analysis"))
save(RUN / "receipts/INPUT_PREP_COMPLETED.json",
     dict(end=now(), files=results,
          complete_files=sum(r["status"] == "COMPLETE_INTEGRITY_PASS" for r in results),
          complete_bytes=sum(r.get("bytes", 0) for r in results if r["status"] == "COMPLETE_INTEGRITY_PASS"),
          vdj_runs=0, reference_download_attempts=0))

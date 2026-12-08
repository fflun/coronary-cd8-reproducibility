"""Use the sole remaining network attempt to resume timed-out R1 safely."""
from pathlib import Path
import datetime
import gzip
import hashlib
import json
import os
import shutil
import time
import urllib.request

ROOT = Path(__file__).resolve().parents[2]
RUN = ROOT / "results/HUMAN_GSE222318_AZ_AT3_RNA_TCR_TECH_PILOT_01_v1/run_ref710_01"
NAME = "SRR22999300_1.fastq.gz"
URL = "https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR229/000/SRR22999300/SRR22999300_1.fastq.gz"
SIZE = 1973258398
MD5 = "04123b5fb109ad7ce67e9cff147b61b1"
source = RUN / "inputs" / (NAME + ".attempt1.partial")
partial = RUN / "inputs" / (NAME + ".attempt2_resume.partial")
final = RUN / "inputs" / NAME

def now():
    return datetime.datetime.now(datetime.timezone.utc).isoformat()

def save(path, obj):
    with path.open("x", encoding="utf-8") as out:
        json.dump(obj, out, indent=2)

handoff = json.loads((RUN / "receipts/RESUME_HANDOFF.json").read_text("utf-8-sig"))
failure = json.loads((RUN / "receipts" / (NAME + ".attempt1.json")).read_text("utf-8"))
assert handoff["remaining_network_attempts"] == 1 and handoff["second_request_started"] is False
assert failure["error"].startswith("TimeoutError:")
assert not partial.exists() and not final.exists()
assert not (RUN / "receipts" / (NAME + ".attempt2.json")).exists()
offset = source.stat().st_size
assert offset == failure["bytes_received"] == 1761607680
save(RUN / "receipts/R1_RESUME_STARTED.json", dict(start=now(), pid=os.getpid(), network_attempt=2, offset=offset))
record = dict(file=NAME, url=URL, attempt=2, status="PREPARING_RESUME",
              offset=offset, original_partial_preserved=True, start=now())
try:
    shutil.copyfile(source, partial)
    with source.open("rb") as inp:
        prefix_hash = hashlib.file_digest(inp, "sha256").hexdigest()
    with partial.open("rb") as inp:
        assert hashlib.file_digest(inp, "sha256").hexdigest() == prefix_hash
    record["preserved_prefix_sha256"] = prefix_hash
    elapsed = (datetime.datetime.now(datetime.timezone.utc) -
               datetime.datetime.fromisoformat(failure["end"])).total_seconds()
    if elapsed < 60:
        time.sleep(60 - elapsed)
    request = urllib.request.Request(URL, headers={"Range": "bytes=%d-" % offset})
    record["request_start"] = now()
    with urllib.request.urlopen(request, timeout=60) as response:
        record.update(http_status=response.status,
                      content_range=response.headers.get("Content-Range"),
                      content_length=response.headers.get("Content-Length"),
                      etag=response.headers.get("ETag"),
                      last_modified=response.headers.get("Last-Modified"))
        assert response.status == 206, "Range not honored; stop without full redownload"
        assert response.headers.get("Content-Range") == "bytes %d-%d/%d" % (offset, SIZE - 1, SIZE)
        if response.headers.get("Content-Length"):
            assert int(response.headers["Content-Length"]) == SIZE - offset
        with partial.open("ab") as out:
            tick = time.monotonic()
            while True:
                chunk = response.read(4 * 1024 * 1024)
                if not chunk:
                    break
                out.write(chunk)
                assert out.tell() <= SIZE
                if time.monotonic() - tick > 15:
                    print(json.dumps(dict(file=NAME, bytes=out.tell(), expected_bytes=SIZE)), flush=True)
                    tick = time.monotonic()
    assert partial.stat().st_size == SIZE
    with partial.open("rb") as inp:
        actual_md5 = hashlib.file_digest(inp, "md5").hexdigest()
    assert actual_md5 == MD5, "Publisher MD5 mismatch"
    with partial.open("rb") as inp:
        sha = hashlib.file_digest(inp, "sha256").hexdigest()
    uncompressed = 0
    with gzip.open(partial, "rb") as inp:
        while True:
            chunk = inp.read(8 * 1024 * 1024)
            if not chunk:
                break
            uncompressed += len(chunk)
    partial.rename(final)
    record.update(status="COMPLETE_INTEGRITY_PASS", bytes=SIZE, md5=actual_md5,
                  publisher_md5=MD5, sha256=sha, gzip_crc="PASS",
                  uncompressed_bytes=uncompressed, received_on_attempt2=SIZE-offset)
except Exception as error:
    record.update(status="FAILED_RETRY_BUDGET_EXHAUSTED", error=type(error).__name__ + ": " + str(error),
                  partial_bytes=partial.stat().st_size if partial.exists() else 0)
finally:
    record["end"] = now()
    save(RUN / "receipts" / (NAME + ".attempt2.json"), record)
    records = []
    for name in ["GSE222318_Raw_gene_counts_matrix.csv.gz", "SRR22999300_2.fastq.gz"]:
        records.append(json.loads((RUN / "receipts" / (name + ".attempt1.json")).read_text("utf-8")))
    records.append(record)
    completed = [r for r in records if r["status"] == "COMPLETE_INTEGRITY_PASS"]
    save(RUN / "receipts/INPUT_PREP_COMPLETED.json",
         dict(end=now(), files=records, complete_files=len(completed),
              complete_bytes=sum(r["bytes"] for r in completed), vdj_runs=0,
              reference_download_attempts=0, remaining_R1_network_retries=0))
    print(json.dumps(record), flush=True)

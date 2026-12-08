"""Full streaming R1/R2 technical validation, no biological inference."""
from pathlib import Path
import collections
import datetime
import gzip
import hashlib
import json
import os
import time

ROOT = Path(__file__).resolve().parents[2]
RUN = ROOT / "results/HUMAN_GSE222318_AZ_AT3_RNA_TCR_TECH_PILOT_01_v1/run_ref710_01"
EXPECTED = {
    "SRR22999300_1.fastq.gz": (1973258398, "04123b5fb109ad7ce67e9cff147b61b1"),
    "SRR22999300_2.fastq.gz": (1897639299, "da7b8bbf50c1b29b4fa0755a6971d1f2"),
}

def now():
    return datetime.datetime.now(datetime.timezone.utc).isoformat()

receipt_path = RUN / "receipts/FULL_FASTQ_PAIR_CHECK.json"
assert not receipt_path.exists(), "Reuse the completed receipt; do not repeat validation"
started_path = RUN / "receipts/FULL_FASTQ_PAIR_CHECK_STARTED.json"
with started_path.open("x", encoding="utf-8") as out:
    json.dump(dict(start=now(), pid=os.getpid()), out)
result = dict(start=now(), files={}, real_vdj_runs=0, biological_inference=False)
try:
    for name, (size, expected_md5) in EXPECTED.items():
        path = RUN / "inputs" / name
        assert path.is_file() and path.stat().st_size == size, "Incomplete input: " + name
        with path.open("rb") as handle:
            actual = hashlib.file_digest(handle, "md5").hexdigest()
        assert actual == expected_md5, "MD5 mismatch: " + name
        result["files"][name] = dict(bytes=size, md5=actual, publisher_md5=expected_md5, match=True)
    a = RUN / "inputs/SRR22999300_1.fastq.gz"
    b = RUN / "inputs/SRR22999300_2.fastq.gz"
    counts = [collections.Counter(), collections.Counter()]
    n = 0
    tick = time.monotonic()
    first_key = last_key = None
    with gzip.open(a, "rb") as r1, gzip.open(b, "rb") as r2:
        while True:
            h1, h2 = r1.readline(), r2.readline()
            assert bool(h1) == bool(h2), "Unequal record counts after pair %d" % n
            if not h1:
                break
            headers = [h1, h2]
            keys = []
            for side, (handle, header) in enumerate(zip((r1, r2), headers)):
                seq, plus, qual = handle.readline().rstrip(b"\r\n"), handle.readline(), handle.readline().rstrip(b"\r\n")
                assert header.startswith(b"@") and plus.startswith(b"+"), "FASTQ structure at pair %d" % (n + 1)
                assert seq and len(seq) == len(qual), "Sequence/quality length at pair %d" % (n + 1)
                key = header.split()[0][1:]
                if key.endswith((b"/1", b"/2")):
                    key = key[:-2]
                keys.append(key)
                counts[side][len(seq)] += 1
            assert keys[0] == keys[1], "Read identifier mismatch at pair %d" % (n + 1)
            n += 1
            if first_key is None:
                first_key = keys[0].decode("ascii")
            last_key = keys[0].decode("ascii")
            if time.monotonic() - tick > 20:
                print(json.dumps(dict(pairs_checked=n)), flush=True)
                tick = time.monotonic()
    result.update(status="PASS", paired_records=n, identifier_mismatches=0,
                  structural_errors=0, gzip_crc="PASS_BOTH_FULL_STREAMS",
                  first_read_identifier=first_key, last_read_identifier=last_key,
                  R1_read_lengths=dict(counts[0]), R2_read_lengths=dict(counts[1]))
except Exception as error:
    result.update(status="FAIL", error=type(error).__name__ + ": " + str(error))
    raise
finally:
    result["end"] = now()
    with receipt_path.open("x", encoding="utf-8") as out:
        json.dump(result, out, indent=2)
    print(json.dumps(result), flush=True)

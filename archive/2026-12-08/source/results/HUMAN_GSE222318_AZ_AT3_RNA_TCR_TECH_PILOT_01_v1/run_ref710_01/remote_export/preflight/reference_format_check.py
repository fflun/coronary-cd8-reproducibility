"""Prepared, not executed: run with the installed Cell Ranger 5.0.1 Python.

Reads only the explicitly supplied candidate reference. This checks Python
reference parsing and primer preflight, not Rust assembly or output equivalence.
Usage: python gse222318_reference_format_check.py REFERENCE_DIR NEW_RECEIPT_JSON
"""
from __future__ import print_function
import collections
import hashlib
import json
import os
import sys
import cellranger.vdj.reference as reference
import cellranger.vdj.preflight as preflight

assert len(sys.argv) == 3
ref = os.path.realpath(sys.argv[1])
output = os.path.realpath(sys.argv[2])
assert not os.path.exists(output), "Preserve previous receipts"
meta_path = os.path.join(ref, "reference.json")
with open(meta_path) as handle:
    metadata = json.load(handle)
assert str(metadata.get("version")) in ("7.1", "7.1.0"), "Inspect unexpected version; do not relabel"
preflight.check_refdata(ref, False)
features = list(reference.get_vdj_feature_iter(ref))
assert features and len(set(f.feature_id for f in features)) == len(features)
assert all(f.sequence for f in features)
preflight.check_inner_enrichment_primers(None, ref)
preflight.check_chain("TR")
hashes = {}
for relative in ("reference.json", "fasta/regions.fa"):
    digest = hashlib.sha256()
    with open(os.path.join(ref, relative), "rb") as handle:
        while True:
            chunk = handle.read(1048576)
            if not chunk:
                break
            digest.update(chunk)
    hashes[relative] = digest.hexdigest()
result = dict(
    status="PYTHON_REFERENCE_FORMAT_AND_PRIMER_CHECK_PASS",
    reference_path=ref,
    metadata=metadata,
    sha256=hashes,
    features=len(features),
    chains=dict(collections.Counter(f.chain for f in features)),
    regions=dict(collections.Counter(f.region_type for f in features)),
    full_vdj_pipeline_tested=False,
    rust_assembler_tested=False,
    real_research_reads=0,
    equivalence_to_reference_5_0_0_tested=False,
)
# Python 2.7-compatible exclusive creation.
fd = os.open(output, os.O_WRONLY | os.O_CREAT | os.O_EXCL, 0o600)
with os.fdopen(fd, "w") as handle:
    json.dump(result, handle, indent=2, sort_keys=True)
print(json.dumps(result, sort_keys=True))

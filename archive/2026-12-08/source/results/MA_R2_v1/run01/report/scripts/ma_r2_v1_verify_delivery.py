"""Remote read-only final evidence and frozen-input hash check."""
from pathlib import Path
import hashlib,csv,json
R=Path('/home/data/t130627/mouse_aorta_meta_atlas/google38_flash_a1');O=R/'results/MA_R2_v1/run01'
def sha(p):
    h=hashlib.sha256()
    with p.open('rb') as f:
        for b in iter(lambda:f.read(1048576),b''):h.update(b)
    return h.hexdigest()
with (O/'output_manifest.csv').open(encoding='utf-8') as f:rows=list(csv.DictReader(f))
bad=[]
for r in rows:
    p=O/r['relative_path']
    if not p.exists() or p.stat().st_size!=int(r['bytes']) or sha(p)!=r['sha256']:bad.append(r['relative_path'])
with (O/'tables/staging_manifest.csv').open(encoding='utf-8') as f:inputs=list(csv.DictReader(f))
badinputs=[]
for r in inputs:
    p=Path(r['staged_path'])
    if sha(p)!=r['sha256'] or p.stat().st_size!=int(r['bytes']):badinputs.append(r['relative_path'])
mh=sha(O/'output_manifest.csv');ok=mh==(O/'output_manifest.sha256').read_text().split()[0]
print(json.dumps(dict(delivered_artifacts=len(rows),bad_outputs=bad,frozen_inputs=len(inputs),bad_inputs=badinputs,manifest_sha256=mh,manifest_hash_matches=ok,RDS_expression_read=False)))
assert not bad and not badinputs and ok

"""Remote read-only verification of delivered artifacts and authoritative expression."""
import csv,hashlib,json
from pathlib import Path
root=Path('/home/data/t130627/mouse_aorta_meta_atlas/google38_flash_a1');run=root/'results/MA_S1_v1/run01'
def sha(p):
    h=hashlib.sha256()
    with p.open('rb') as f:
        for b in iter(lambda:f.read(1024*1024),b''):h.update(b)
    return h.hexdigest()
with (run/'output_manifest.csv').open(encoding='utf-8') as f:rows=list(csv.DictReader(f))
bad=[]
for row in rows:
    p=run/row['relative_path']
    if not p.exists() or p.stat().st_size!=int(row['bytes']) or sha(p)!=row['sha256']:bad.append(row['relative_path'])
rds=root/'results/A1_TR1_IR2_v2_run03/objects/IR2_v2_CD8.rds';rh=sha(rds)
manifest=sha(run/'output_manifest.csv');expected=(run/'output_manifest.sha256').read_text().split()[0]
print(json.dumps(dict(delivered_files=len(rows),bad=bad,manifest_sha256=manifest,manifest_hash_matches=manifest==expected,RDS_bytes=rds.stat().st_size,RDS_sha256=rh,RDS_unchanged=rh=='bc8be22782439ed1933e4e9cffa764058b063ba179a146b0a44cd10eabfdc179')))
assert not bad and manifest==expected and rh=='bc8be22782439ed1933e4e9cffa764058b063ba179a146b0a44cd10eabfdc179'

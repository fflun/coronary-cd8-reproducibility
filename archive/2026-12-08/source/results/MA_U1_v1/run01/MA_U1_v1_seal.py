"""Seal MA-U1 evidence; hashes only, no analysis."""
import csv,hashlib,shutil,json
from pathlib import Path
from datetime import datetime,timezone
R=Path(__file__).resolve().parents[2];O=R/'results/MA_U1_v1/run01';P='MA_U1_v1_'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def read(p):
    with open(p,encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
assert not (O/(P+'sealed.log')).exists(),'STOP: package already sealed'
for x in read(O/(P+'input_pre_post.csv')):assert sha(Path(x['path']))==x['pre_sha256'],x['path']
for x in read(O/(P+'source_manifest.csv')):
    if x['sha256']!='UNKNOWN':assert sha(Path(x['path']))==x['sha256'],x['path']
for file in (R/'scripts/atlas').glob('MA_U1_v1_*.py'):
    assert not (O/file.name).exists(),str(file)
    shutil.copy2(file,O/file.name)
with open(O/(P+'active.log'),'a',encoding='utf-8') as f:
    f.write(datetime.now(timezone.utc).isoformat()+' M5 12 output QA checks PASS;6 cached source remote/local hashes agree; frozen23unique_files/25records unchanged; reports complete. EXECUTION COMPLETE / PROPOSED PASS WITH LIMITATIONS / AWAITING CONTROLLER REVIEW. NO DOWNSTREAM START.\n')
shutil.copy2(O/(P+'active.log'),O/(P+'sealed.log'))
manifest=[]
for p in sorted(O.rglob('*')):
    if not p.is_file() or p.name==P+'output_manifest.csv':continue
    n=len(read(p)) if p.suffix=='.csv' else 'NOT_APPLICABLE'
    manifest.append(dict(relative_path=str(p.relative_to(O)).replace('\\','/'),absolute_path=str(p),bytes=p.stat().st_size,sha256=sha(p),rows=n))
with open(O/(P+'output_manifest.csv'),'x',encoding='utf-8',newline='') as f:
    w=csv.DictWriter(f,fieldnames=list(manifest[0]));w.writeheader();w.writerows(manifest)
for x in read(O/(P+'output_manifest.csv')):
    p=Path(x['absolute_path']);assert p.stat().st_size==int(x['bytes']) and sha(p)==x['sha256']
print(json.dumps(dict(manifest_artifacts=len(manifest),manifest_sha256=sha(O/(P+'output_manifest.csv')),frozen_unchanged=True,executor_status='EXECUTION COMPLETE / PROPOSED PASS WITH LIMITATIONS'),indent=2))

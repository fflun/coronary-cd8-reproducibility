import csv,json,hashlib
from pathlib import Path
R=Path(__file__).resolve().parents[2];P=R/'results/MA_GDT_ALIAS_TR1_v1/run02/control';B='/home/data/t130627/mouse_aorta_meta_atlas/google38_flash_a1/results/MA_GDT_ALIAS_TR1_v1/run02/control/'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
with (P/'input_manifest.csv').open(encoding='utf-8-sig') as f: rows=list(csv.DictReader(f))
for rel in ['scripts/atlas/MA_GDT_ALIAS_TR1_run02.R','reports/tasks/MA-GDT-ALIAS-TR1_run02_implementation_addendum.md']:
 p=R/rel;rows.append(dict(path=rel,bytes=p.stat().st_size,sha256=sha(p),remote_path=B+p.name))
# Mechanical control-manifest staging update; original run01 manifest immutable.
with (P/'input_manifest.csv').open('w',encoding='utf-8',newline='') as f:
 w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
x=dict(task='MA-GDT-ALIAS-TR1',run='run02',original_taskbook_unchanged=True,changes='missing-feature NA semantics/equality only',
 script_sha256=sha(R/'scripts/atlas/MA_GDT_ALIAS_TR1_run02.R'),inputs=rows,manifest_sha256=sha(P/'input_manifest.csv'))
with (R/'results/tables/MA-GDT-ALIAS-TR1_run02_freeze.json').open('x',encoding='utf-8') as f:json.dump(x,f,indent=2)
print(x['script_sha256'])

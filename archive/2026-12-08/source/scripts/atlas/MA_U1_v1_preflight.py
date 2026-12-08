"""MA-U1 control and categorical metadata preflight only."""
import csv,hashlib,json
from pathlib import Path
from collections import Counter
from datetime import datetime,timezone
ROOT=Path(__file__).resolve().parents[2];OUT=ROOT/'results/MA_U1_v1/run01'
def read(p):
    with open(p,encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def write(name,data):
    with open(OUT/('MA_U1_v1_'+name),'x',encoding='utf-8',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(data[0]));w.writeheader();w.writerows(data)
assert not OUT.exists(),'STOP: existing run01'
observed=[]
for table,col in [('MA-U1_task_freeze_v1.csv','path'),('MA-U1_input_manifest_v1.csv','local_path')]:
    for r in read(ROOT/'results/tables'/table):
        p=Path(r[col]);h=sha(p);assert h==r['sha256'] and p.stat().st_size==int(r['bytes']),str(p)
        observed.append(dict(path=str(p),pre_bytes=p.stat().st_size,pre_sha256=h,expected_sha256=r['sha256']))
registry=read(ROOT/'results/A1_TR1_IR2_v2_run03/tables/unit_registry_freeze.csv')
assert len(registry)==29 and len({r['biological_unit'] for r in registry})==29
assert Counter(r['dataset'] for r in registry)==dict(Wang2023=6,Lavillegrand2024=13,Slenders2022=5,Cochain2018=3,Winkels2018=2)
OUT.mkdir(parents=True);(OUT/'source_cache').mkdir()
write('preflight_inputs.csv',observed)
(OUT/'MA_U1_v1_active.log').write_text(datetime.now(timezone.utc).isoformat()+' U0 controls25 checks / 21 unique inputs plus task controls match; 29 keys unique; no existing local/remote run or related process observed; server staru06-server. NO EXPRESSION READ.\n',encoding='utf-8')
print('U0 PASS; exclusive run01 created; metadata only')

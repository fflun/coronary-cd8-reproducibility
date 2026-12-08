"""Hash-locked staging for MA-S1; no input overwrite."""
import csv,hashlib,subprocess,json
from pathlib import Path
R=Path(__file__).resolve().parents[2];local=R/'results/MA_S1_v1/run01'
base='/home/data/t130627/mouse_aorta_meta_atlas/google38_flash_a1';run=base+'/results/MA_S1_v1/run01';host='t130627@biotrainee.cn'
def rows(p):
    with open(p,encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
assert not local.exists(),'Local run exists'
records=rows(R/'results/tables/MA-S1_input_manifest_v1.csv')+rows(R/'results/tables/MA-S1_task_freeze_v1.csv')
f=R/'results/tables/MA-S1_task_freeze_v1.csv';records.append(dict(path=str(f),relative_path='results/tables/MA-S1_task_freeze_v1.csv',location='local',bytes=f.stat().st_size,sha256=sha(f),role='TASK_FREEZE_INDEX'))
unique={r['relative_path']:r for r in records};records=list(unique.values())
for r in records:
    if r['location']=='local':assert sha(Path(r['path']))==r['sha256'] and Path(r['path']).stat().st_size==int(r['bytes']),r['path']
subprocess.run(['ssh','-o','BatchMode=yes','-p','8061',host,'test ! -e '+run+' && mkdir -p '+run+'/{tables,figures,logs,report/control}'],check=True)
for sub in ['tables','figures','logs','report']: (local/sub).mkdir(parents=True,exist_ok=True)
for r in records:
    if r['location']!='local':r['staged_path']=r['path'];continue
    dest=run+'/report/control/'+r['relative_path'];r['staged_path']=dest
    subprocess.run(['ssh','-o','BatchMode=yes','-p','8061',host,'mkdir -p '+str(Path(dest).parent).replace('\\','/')],check=True)
    subprocess.run(['scp','-P','8061',r['path'],host+':'+dest],check=True)
with open(local/'tables/staging_manifest.csv','x',newline='',encoding='utf-8') as f:
    w=csv.DictWriter(f,fieldnames=list(records[0]));w.writeheader();w.writerows(records)
subprocess.run(['scp','-P','8061',str(local/'tables/staging_manifest.csv'),host+':'+run+'/tables/staging_manifest.csv'],check=True)
print(json.dumps(dict(staged_records=len(records),run=run)))

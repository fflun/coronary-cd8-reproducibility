"""Authorized MA-R2 fresh staging, exact input hashes, no S1 writes."""
from pathlib import Path
import csv,hashlib,tarfile,subprocess,json
root=Path(__file__).resolve().parents[2];run=root/'results/MA_R2_v1/run01'
remote='/home/data/t130627/mouse_aorta_meta_atlas/google38_flash_a1';dest=remote+'/results/MA_R2_v1/run01';host='t130627@biotrainee.cn'
def rows(p):
    with p.open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
records=rows(root/'results/tables/MA-R2_input_manifest_v1.csv')+rows(root/'results/tables/MA-R2_task_freeze_v1.csv')
p=root/'results/tables/MA-R2_task_freeze_v1.csv';records.append(dict(relative_path=p.relative_to(root).as_posix(),path=str(p),location='local',bytes=p.stat().st_size,sha256=sha(p),role='FREEZE_INDEX'))
assert len({r['relative_path'] for r in records})==len(records)
assert not run.exists(),'No reuse/overwrite of run01'
for r in records:
    if r['location']=='local':
        p=Path(r['path']);assert p.stat().st_size==int(r['bytes']) and sha(p)==r['sha256'],str(p)
subprocess.run(['ssh','-o','BatchMode=yes','-p','8061',host,'test ! -e '+dest+' && mkdir -p '+dest+'/{tables,figures,report/control,logs}'],check=True)
for d in ['tables','figures','report','logs']:(run/d).mkdir(parents=True)
bundle=run/'report/input_staging.tar.gz'
with tarfile.open(bundle,'w:gz') as tar:
    for r in records:
        r['staged_path']=dest+'/report/control/'+r['relative_path'] if r['location']=='local' else r['path']
        if r['location']=='local':tar.add(r['path'],arcname=r['relative_path'],recursive=False)
with (run/'tables/staging_manifest.csv').open('x',newline='',encoding='utf-8') as f:
    w=csv.DictWriter(f,fieldnames=records[0]);w.writeheader();w.writerows(records)
subprocess.run(['scp','-P','8061',str(bundle),str(run/'tables/staging_manifest.csv'),host+':'+dest+'/'],check=True)
subprocess.run(['ssh','-p','8061',host,'tar -xzf '+dest+'/input_staging.tar.gz -C '+dest+'/report/control && cp '+dest+'/staging_manifest.csv '+dest+'/tables/staging_manifest.csv'],check=True)
print(json.dumps(dict(staged_records=len(records),bundle_sha256=sha(bundle),run=dest)))

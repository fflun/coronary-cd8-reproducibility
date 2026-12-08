"""Verify newly supplied fixed-version packages; never install, extract or connect."""
from pathlib import Path
import hashlib,json,tarfile,datetime
ROOT=Path(__file__).resolve().parents[2]
IR=ROOT/'results/HUMAN_CD8_REFERENCE_MAP_01_v1/run01/env_ir1'
packages={'SparseArray':'1.10.10','DelayedArray':'0.36.1','Biobase':'2.70.0'}
rows=[]
for package,version in packages.items():
    p=Path('C:/Users/CYZ20/Downloads')/f'{package}_{version}.tar.gz'
    receipt=json.loads((IR/f'logs/{package}.receipt.json').read_text(encoding='utf-8-sig'))
    raw=p.read_bytes()
    md5=hashlib.md5(raw).hexdigest()
    assert md5==receipt['index_entry']['MD5sum']
    with tarfile.open(p,mode='r:gz') as tf:
        members=[m for m in tf.getmembers() if m.name.count('/')==1 and m.name.endswith('/DESCRIPTION')]
        assert len(members)==1
        description=tf.extractfile(members[0]).read().decode()
    fields=dict(line.split(': ',1) for line in description.splitlines() if ': ' in line and not line.startswith((' ','\t')))
    assert fields['Package']==package and fields['Version']==version==receipt['index_entry']['Version']
    assert p.read_bytes()==raw
    rows.append({'package':package,'version':version,'path':str(p),'bytes':len(raw),
                 'sha256':hashlib.sha256(raw).hexdigest(),'md5':md5,
                 'official_index_md5':receipt['index_entry']['MD5sum'],
                 'official_receipt_path':str(IR/f'logs/{package}.receipt.json'),
                 'description':description,'original_preserved':True,'result':'PASS'})
old=json.loads((ROOT/'results/tables/HUMAN-CD8-REFERENCE-MAP-01_input_freeze_v1.json').read_text(encoding='utf-8-sig'))['inputs']
updates=[];unchanged=0
for item in old:
    p=Path(item['path']);value=hashlib.sha256(p.read_bytes()).hexdigest()
    if value!=item['sha256']:
        assert p in [ROOT/'AGENTS.md',ROOT/'STATUS.md'],f'Unexpected drift: {p}'
        updates.append({'path':str(p),'original_sha256':item['sha256'],'current_sha256':value,
                        'reason':'Explicit user environment-preparation rule update' if p.name=='AGENTS.md' else 'Controller accepted ENV-IR1 technical return; historical record preserved'})
    else:unchanged+=1
result={'task':'HUMAN-CD8-REFERENCE-MAP-01-ENV-IR2','utc':datetime.datetime.now(datetime.timezone.utc).isoformat(),
        'result':'LOCAL FIXED-VERSION ARTIFACTS VERIFIED / NO INSTALLATION',
        'packages':rows,'prior_inputs_unchanged':unchanged,'authorized_administrative_updates':updates,
        'downloads':0,'ssh':0,'RDS_reads':0,'files_moved_or_deleted':0}
out=ROOT/'results/tables/HUMAN-CD8-REFERENCE-MAP-01-ENV-IR2_local_artifact_review_v1.json'
with out.open('x',encoding='utf-8') as f:json.dump(result,f,ensure_ascii=False,indent=2)
print(json.dumps({'result':result['result'],'packages':[{k:r[k] for k in ['package','version','bytes','sha256','md5']} for r in rows],'unchanged':unchanged,'administrative_changes':updates,'output_sha256':hashlib.sha256(out.read_bytes()).hexdigest()},ensure_ascii=False))

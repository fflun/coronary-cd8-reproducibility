"""Read-only remote failure collection, frozen-input post hashes, count diagnosis. No restart."""
import csv, hashlib, io, json, subprocess, tarfile
from pathlib import Path
from collections import Counter

ROOT = Path(__file__).resolve().parents[2]
RUN = ROOT / 'results/HUMAN_CD8_BIOLOGY_01_v1/run02'
def sha(b): return hashlib.sha256(b).hexdigest()
def save(p, b):
    p.parent.mkdir(parents=True, exist_ok=True)
    with p.open('xb') as f: f.write(b)
def js(p, obj): save(p, (json.dumps(obj, ensure_ascii=False, indent=2)+'\n').encode())
remote = r'''
import pathlib,json,hashlib,tarfile,io,sys,os
root=pathlib.Path('/home/data/t130627/coronary_Tcell/atlas')
run=root/'results/HUMAN_CD8_BIOLOGY_01_v1/run02'
def rec(p):
 h=hashlib.sha256()
 with p.open('rb') as f:
  for b in iter(lambda:f.read(1048576),b''):h.update(b)
 return {'path':str(p),'bytes':p.stat().st_size,'sha256':h.hexdigest()}
completion=json.loads((run/'logs/completion.json').read_text())
assert completion['science_completed'] is False
assert not pathlib.Path('/proc/2892742').exists(), 'Original launcher still exists; stop collection'
post=[]
for x in json.loads((run/'local_pre.json').read_text()):
 p=run/'inputs'/x['path'].replace('\\','/')
 y=rec(p);y['expected_sha256']=x['sha256'];y['match']=y['sha256']==x['sha256'];post.append(y)
rds=rec(root/'objects/atlas_CD8_only_provisional_v1.rds')
script=rec(root/'scripts/atlas/HUMAN_CD8_BIOLOGY_01_executor_run02_v1.R')
files=[p for d in ('tables','figures','logs') for p in (run/d).rglob('*') if p.is_file()]
manifest=[dict(rec(p),relative=p.relative_to(run).as_posix()) for p in files]
audit={'completion':completion,'inputs_post':post,'RDS_post':rds,'script':script,'remote_outputs':manifest,'no_RDS_deserialization':True,'no_restart':True}
with tarfile.open(fileobj=sys.stdout.buffer,mode='w|') as t:
 for p in files:t.add(p,arcname=p.relative_to(run).as_posix(),recursive=False)
 b=json.dumps(audit,indent=2).encode();i=tarfile.TarInfo('logs/failure_remote_post_audit.json');i.size=len(b);t.addfile(i,io.BytesIO(b))
'''
r = subprocess.run(['ssh','-o','BatchMode=yes','-o','ConnectTimeout=10','-p','8061','t130627@biotrainee.cn','python3 -'],input=remote.encode(),capture_output=True,timeout=120)
save(RUN/'logs/failure_collection.stderr',r.stderr)
assert r.returncode==0, r.stderr.decode(errors='replace')
with tarfile.open(fileobj=io.BytesIO(r.stdout)) as t:
    members=t.getmembers()
    for m in members:
        assert m.isfile() and not m.name.startswith('/') and '..' not in Path(m.name).parts
        assert Path(m.name).parts[0] in ('tables','figures','logs')
        assert not (RUN/m.name).exists(), m.name
    for m in members: save(RUN/m.name,t.extractfile(m).read())
audit=json.loads((RUN/'logs/failure_remote_post_audit.json').read_text())
for x in audit['remote_outputs']:
    b=(RUN/x['relative']).read_bytes(); assert len(b)==x['bytes'] and sha(b)==x['sha256']
post=[]
for x in json.loads((RUN/'local_pre.json').read_text()):
    for label,base in [('snapshot',RUN/'inputs'),('original',ROOT)]:
        p=base/x['path']; b=p.read_bytes();post.append(dict(path=str(p),kind=label,bytes=len(b),sha256=sha(b),match=sha(b)==x['sha256']))
controls=json.loads((RUN/'logs/local_launch_controls.json').read_text())['controls']
for name,expected in controls.items():
    b=(ROOT/name).read_bytes();post.append(dict(path=name,kind='launch_control',bytes=len(b),sha256=sha(b),match=sha(b)==expected))
js(RUN/'logs/failure_local_post_audit.json',post)
def rows(p):
    with p.open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
cells=rows(RUN/'tables/reference_role_prelock.csv')
samples=rows(RUN/'inputs/results/tables/atlas_CD8_metadata_gate01_reviewed_v1_sample_manifest.csv')
counts=Counter((x['dataset'],x['sample_batch']) for x in cells)
candidates=Counter((x['dataset'],x['sample_batch']) for x in cells if x['candidate_full127'].upper() in ('TRUE','1'))
differences=[]
for x in samples:
    k=(x['dataset'],x['sample_batch'])
    if int(x['n_cd8'])!=counts[k] or int(x['n_candidate127'])!=candidates[k]:
        differences.append(dict(dataset=k[0],sample_batch=k[1],reviewed_cd8=x['n_cd8'],observed_cd8=counts[k],reviewed_candidate=x['n_candidate127'],observed_candidate=candidates[k]))
keys=Counter((x['dataset'],x['sample_batch']) for x in samples)
diagnosis=dict(sample_manifest_rows=len(samples),unique_sample_keys=len(keys),duplicate_keys=[list(k)+[v] for k,v in keys.items() if v>1],cell_sample_keys=len(counts),unregistered_cell_keys=[list(k) for k in counts if k not in keys],count_differences=differences,cell_count=len(cells),candidate_count=sum(candidates.values()),registered_by_dataset=dict(Counter(x['dataset'] for x in samples)),failure_condition='nrow(sp)==54 AND reviewed counts equal observed counts',all_local_hashes_match=all(x['match'] for x in post),all_remote_input_hashes_match=all(x['match'] for x in audit['inputs_post']))
js(RUN/'logs/minimal_count_diagnosis.json',diagnosis)
print(json.dumps(diagnosis,ensure_ascii=False,indent=2))

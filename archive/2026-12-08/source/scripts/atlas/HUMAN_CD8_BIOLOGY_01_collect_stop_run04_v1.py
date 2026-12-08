"""Read-only collection after remote exit. No R invocation or restaging."""
import pathlib,subprocess,json,hashlib,tarfile,io
ROOT=pathlib.Path(__file__).resolve().parents[2];RUN=ROOT/'results/HUMAN_CD8_BIOLOGY_01_v1/run04';LOG=RUN/'logs'
remote=r'''
import pathlib,json,hashlib,tarfile,sys,io
root=pathlib.Path('/home/data/t130627/coronary_Tcell/atlas');run=root/'results/HUMAN_CD8_BIOLOGY_01_v1/run04'
assert not pathlib.Path('/proc/2930798').exists(),'Original process still exists'
def rec(p):
 h=hashlib.sha256()
 with p.open('rb') as f:
  for b in iter(lambda:f.read(1048576),b''):h.update(b)
 return dict(path=str(p),bytes=p.stat().st_size,sha256=h.hexdigest())
old=json.loads((run/'logs/old_remote_run02_pre.json').read_text())
for x in old:
 y=rec(pathlib.Path(x['path']));x['post_sha256']=y['sha256'];x['unchanged']=x['sha256']==y['sha256'] and x['bytes']==y['bytes']
inputs=[]
for x in json.loads((root/'results/HUMAN_CD8_BIOLOGY_01_v1/run02/local_pre.json').read_text()):
 y=rec(root/'results/HUMAN_CD8_BIOLOGY_01_v1/run02/inputs'/x['path'].replace('\\','/'));y['unchanged']=y['sha256']==x['sha256'];inputs.append(y)
rds=rec(root/'objects/atlas_CD8_only_provisional_v1.rds')
files=[p for sub in ('logs','tables','figures') for p in (run/sub).rglob('*') if p.is_file()]
audit=dict(old_remote_run02_post=old,inputs_post=inputs,RDS_post=rds,script=rec(root/'scripts/atlas/HUMAN_CD8_BIOLOGY_01_executor_run04_v1.R'),outputs=[dict(rec(p),relative=p.relative_to(run).as_posix()) for p in files],RDS_deserialized_by_audit=False)
with tarfile.open(fileobj=sys.stdout.buffer,mode='w|') as t:
 for p in files:t.add(p,arcname=p.relative_to(run).as_posix(),recursive=False)
 b=json.dumps(audit,indent=2).encode();i=tarfile.TarInfo('logs/remote_post_audit.json');i.size=len(b);t.addfile(i,io.BytesIO(b))
'''
p=subprocess.run(['ssh','-o','BatchMode=yes','-o','ConnectTimeout=10','-p','8061','t130627@biotrainee.cn','python3 -'],input=remote.encode(),capture_output=True,timeout=120)
with (LOG/'collection.stderr').open('xb') as f:f.write(p.stderr)
assert p.returncode==0,p.stderr.decode(errors='replace')
with tarfile.open(fileobj=io.BytesIO(p.stdout)) as t:
 members=t.getmembers()
 for m in members:assert m.isfile() and not m.name.startswith('/') and '..' not in pathlib.Path(m.name).parts and pathlib.Path(m.name).parts[0] in ('logs','tables','figures') and not (RUN/m.name).exists()
 for m in members:
  dest=RUN/m.name;dest.parent.mkdir(parents=True,exist_ok=True)
  with dest.open('xb') as f:f.write(t.extractfile(m).read())
audit=json.loads((LOG/'remote_post_audit.json').read_text(encoding='utf-8'))
for x in audit['outputs']:
 b=(RUN/x['relative']).read_bytes();assert len(b)==x['bytes'] and hashlib.sha256(b).hexdigest()==x['sha256']
print((LOG/'analysis.stderr').read_text(encoding='utf-8'))
print(json.dumps(dict(remote_inputs_unchanged=all(x['unchanged'] for x in audit['inputs_post']),old_run02_unchanged=all(x['unchanged'] for x in audit['old_remote_run02_post']),RDS_post=audit['RDS_post']),indent=2))

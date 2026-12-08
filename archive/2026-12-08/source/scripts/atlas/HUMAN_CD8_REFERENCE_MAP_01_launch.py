"""Second SSH connection, stage once and launch one pipeline; no source-object transfer."""
from pathlib import Path
import os,json,base64,subprocess,hashlib,time,datetime
ROOT=Path(__file__).resolve().parents[2];RUN=ROOT/'results/HUMAN_CD8_REFERENCE_MAP_01_v1/run01';OUT=RUN/'logs/ssh02';OUT.mkdir(exist_ok=False)
sources={
 'scripts/pipeline.R':ROOT/'scripts/atlas/HUMAN_CD8_REFERENCE_MAP_01_pipeline.R',
 'scripts/supervise.py':ROOT/'scripts/atlas/HUMAN_CD8_REFERENCE_MAP_01_supervise.py',
 'sources/ProjecTILs_pinned.tar.gz':RUN/'sources/ProjecTILs_pinned.tar.gz',
 'sources/pinned_main.R':RUN/'sources/ProjecTILs_source/ProjecTILs-1159e1778820180fd0233bbfc0d7f296e35bd25f/R/main.R',
 'preflight/gene_name_adaptation_lock.csv':RUN/'preflight/gene_name_adaptation_lock.csv',
 'preflight/gene_name_adaptation_lock.json':RUN/'preflight/gene_name_adaptation_lock.json',
 'preflight/full_feature_names_lock.csv':RUN/'preflight/full_feature_names_lock.csv',
 'input/descriptive_anchor.csv':ROOT/'results/HUMAN_TPEX_CLUSTER_REVIEW_01_v1/run01/resume01/tables/descriptive_anchor.csv',
 'input/legacy_membership_crosswalk.csv':ROOT/'results/HUMAN_TPEX_CLUSTER_REVIEW_01_v1/run01/m1_ir1/tables/legacy_membership_crosswalk.csv'}
for p in (RUN/'sources/dependencies').glob('*.tar.gz'):sources['sources/dependencies/'+p.name]=p
payload={n:dict(b64=base64.b64encode(p.read_bytes()).decode(),sha256=hashlib.sha256(p.read_bytes()).hexdigest()) for n,p in sources.items()}
probe=r'''
import pathlib,json,base64,hashlib,subprocess,time
run=pathlib.Path('/home/data/t130627/coronary_Tcell/atlas/results/HUMAN_CD8_REFERENCE_MAP_01_v1/run01')
assert not (run/'logs/pipeline_start.json').exists() and not (run/'launch.json').exists(),'Do not duplicate pipeline'
payload=PAYLOAD
for n,x in payload.items():
 p=run/n;assert not p.exists();p.parent.mkdir(parents=True,exist_ok=True);b=base64.b64decode(x['b64']);assert hashlib.sha256(b).hexdigest()==x['sha256'];p.write_bytes(b)
for d in ['input','mapping','tables','figures']: (run/d).mkdir(exist_ok=True)
(run/'preflight/staged_hashes.json').write_text(json.dumps({k:v['sha256'] for k,v in payload.items()}))
with (run/'logs/supervisor_stdout.log').open('xb') as so,(run/'logs/supervisor_stderr.log').open('xb') as se:
 p=subprocess.Popen(['python3',str(run/'scripts/supervise.py'),str(run)],stdout=so,stderr=se,start_new_session=True)
(run/'launch.json').write_text(json.dumps({'supervisor_pid':p.pid}))
print(json.dumps({'event':'LAUNCHED','supervisor_pid':p.pid}),flush=True)
for i in range(70):
 if (run/'logs/pipeline_exit.json').exists():break
 time.sleep(1)
files=[]
for d in ['logs','environment','preflight','mapping','input']:
 for p in (run/d).glob('*'):
  if p.is_file() and p.stat().st_size<64000000:
   b=p.read_bytes();files.append(dict(path=str(p.relative_to(run)),sha256=hashlib.sha256(b).hexdigest(),b64=base64.b64encode(b).decode()))
if (run/'implementation_and_input_lock.json').exists():
 p=run/'implementation_and_input_lock.json';b=p.read_bytes();files.append(dict(path=p.name,sha256=hashlib.sha256(b).hexdigest(),b64=base64.b64encode(b).decode()))
print(json.dumps({'event':'COLLECTION','files':files}),flush=True)
'''.replace('PAYLOAD',repr(payload))
cmd=['ssh','-vvv','-p','8061','-o','BatchMode=yes','-o','ConnectionAttempts=1','-o','ConnectTimeout=12','-o','StrictHostKeyChecking=yes','-o','UpdateHostKeys=no','t130627@biotrainee.cn','python3','-']
t=time.monotonic();rec=dict(attempt=2,start=datetime.datetime.now(datetime.timezone.utc).isoformat(),argv=cmd)
with (OUT/'stdout.jsonl').open('xb') as so,(OUT/'ssh_protocol.log').open('xb') as se:
 try:p=subprocess.run(cmd,input=probe.encode(),stdout=so,stderr=se,timeout=180);rec.update(ssh_exit=p.returncode,timeout=False)
 except subprocess.TimeoutExpired:rec.update(ssh_exit=None,timeout=True)
rec.update(elapsed=time.monotonic()-t,end=datetime.datetime.now(datetime.timezone.utc).isoformat());(OUT/'receipt.json').write_text(json.dumps(rec,indent=2))
for line in (OUT/'stdout.jsonl').read_text(encoding='utf-8',errors='replace').splitlines():
 try:x=json.loads(line)
 except json.JSONDecodeError:continue
 if x['event']=='COLLECTION':
  for f in x['files']:
   b=base64.b64decode(f['b64']);assert hashlib.sha256(b).hexdigest()==f['sha256'];p=OUT/'snapshot'/f['path'];p.parent.mkdir(exist_ok=True,parents=True);p.write_bytes(b)
  print(json.dumps({'collected':len(x['files']),'paths':[z['path'] for z in x['files']]}))
 else:print(json.dumps(x))
print(json.dumps(rec))

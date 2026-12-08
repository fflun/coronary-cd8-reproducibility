"""Final same-cycle connection: preserve bad Windows-name files, copy to POSIX names, audit only."""
from pathlib import Path
import subprocess,json,time,datetime,base64,hashlib
ROOT=Path(__file__).resolve().parents[2];D=ROOT/'results/HUMAN_CD8_REFERENCE_MAP_01_v1/run01/env_ir2';OUT=D/'logs/ssh03';OUT.mkdir()
probe=r'''
import pathlib,json,hashlib,subprocess,base64
run=pathlib.Path('/home/data/t130627/coronary_Tcell/atlas/results/HUMAN_CD8_REFERENCE_MAP_01_v1/run01');d=run/'env_ir2'
fixes=[]
for old,h in json.loads((d/'preflight/staged_hashes.json').read_text()).items():
 if '\\' not in old:continue
 p=d/old;b=p.read_bytes();assert hashlib.sha256(b).hexdigest()==h
 dest=d/old.replace('\\','/');assert not dest.exists();dest.write_bytes(b)
 fixes.append({'old':old,'new':str(dest.relative_to(d)),'sha256':h,'old_preserved':True})
(d/'preflight/path_repair.json').write_text(json.dumps(fixes))
# Isolate the new audit outputs; original audit never reached creation of these files.
assert not (d/'preflight/dependency_dag_audit.json').exists()
with (d/'logs/audit02.stdout').open('xb') as so,(d/'logs/audit02.stderr').open('xb') as se:
 p=subprocess.run(['/usr/local/bin/Rscript',str(d/'scripts/audit.R'),str(run)],stdout=so,stderr=se,timeout=100)
(d/'logs/audit02_exit.json').write_text(json.dumps({'actual_exit':p.returncode,'RDS_reads':0}))
for folder in ['preflight','logs']:
 for p in (d/folder).glob('*'):
  if p.is_file():
   b=p.read_bytes();print(json.dumps({'path':str(p.relative_to(d)),'sha256':hashlib.sha256(b).hexdigest(),'b64':base64.b64encode(b).decode()}),flush=True)
'''
cmd=['ssh','-vvv','-p','8061','-o','BatchMode=yes','-o','ConnectionAttempts=1','-o','ConnectTimeout=12','-o','StrictHostKeyChecking=yes','-o','UpdateHostKeys=no','t130627@biotrainee.cn','python3','-']
t=time.monotonic();rec={'attempt':3,'cycle':'ENV-IR2','start':datetime.datetime.now(datetime.timezone.utc).isoformat(),'argv':cmd}
with (OUT/'stdout.jsonl').open('xb') as so,(OUT/'ssh_protocol.log').open('xb') as se:
 try:p=subprocess.run(cmd,input=probe.encode(),stdout=so,stderr=se,timeout=180);rec.update(ssh_exit=p.returncode,timeout=False)
 except subprocess.TimeoutExpired:rec.update(ssh_exit=None,timeout=True)
rec.update(elapsed=time.monotonic()-t,end=datetime.datetime.now(datetime.timezone.utc).isoformat());(OUT/'receipt.json').write_text(json.dumps(rec,indent=2))
for line in (OUT/'stdout.jsonl').read_text().splitlines():
 x=json.loads(line);b=base64.b64decode(x['b64']);assert hashlib.sha256(b).hexdigest()==x['sha256'];p=OUT/'snapshot'/x['path'];p.parent.mkdir(parents=True,exist_ok=True);p.write_bytes(b)
print(json.dumps(rec))

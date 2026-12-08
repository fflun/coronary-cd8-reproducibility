from pathlib import Path
import sys,json,hashlib
from HUMAN_CD8_REFERENCE_MAP_01_env_ir2_resume01_transport import run_operation
ROOT=Path(__file__).resolve().parents[2];RUN=ROOT/'results/HUMAN_CD8_REFERENCE_MAP_01_v1/run01'
probe=r'''
import pathlib,json,hashlib,base64
run=pathlib.Path('/home/data/t130627/coronary_Tcell/atlas/results/HUMAN_CD8_REFERENCE_MAP_01_v1/run01');d=run/'class_export_ir1'
start=json.loads((d/'logs/pipeline_start.json').read_text());p=pathlib.Path('/proc')/str(start['pid']);exitfile=d/'logs/pipeline_exit.json'
print(json.dumps({'event':'STATUS','pid':start['pid'],'alive':p.exists(),'exit':json.loads(exitfile.read_text()) if exitfile.exists() else None}),flush=True)
for folder in ['preflight','logs']:
 for p in (d/folder).glob('*'):
  if p.is_file() and p.stat().st_size<24000000:
   b=p.read_bytes();print(json.dumps({'event':'FILE','path':'class_export_ir1/'+str(p.relative_to(d)),'sha256':hashlib.sha256(b).hexdigest(),'b64':base64.b64encode(b).decode()}),flush=True)
for folder in ['mapping','input','preflight']:
 for p in (run/folder).glob('*'):
  if p.is_file() and p.stat().st_size<32000000:
   b=p.read_bytes();print(json.dumps({'event':'FILE','path':'scientific/'+str(p.relative_to(run)),'sha256':hashlib.sha256(b).hexdigest(),'b64':base64.b64encode(b).decode()}),flush=True)
p=run/'implementation_and_input_lock.json';b=p.read_bytes();print(json.dumps({'event':'FILE','path':'scientific/'+p.name,'sha256':hashlib.sha256(b).hexdigest(),'b64':base64.b64encode(b).decode()}),flush=True)
if exitfile.exists():
 records=[]
 for p in [run/'env_ir2/resume01/version01/input_checkpoint.rds',run/'env_ir2/resume01/version01/projected_checkpoint.rds',d/'classification_raw_checkpoint.rds']:
  if p.exists():
   h=hashlib.sha256()
   with p.open('rb') as f:
    for b in iter(lambda:f.read(1048576),b''):h.update(b)
   records.append({'path':str(p),'bytes':p.stat().st_size,'sha256':h.hexdigest()})
 b=json.dumps(records).encode();print(json.dumps({'event':'FILE','path':'class_export_ir1/preflight/remote_checkpoint_manifest.json','sha256':hashlib.sha256(b).hexdigest(),'b64':base64.b64encode(b).decode()}),flush=True)
 p=d/'classification_raw_checkpoint.rds'
 if p.exists() and p.stat().st_size<32000000:
  b=p.read_bytes();print(json.dumps({'event':'FILE','path':'class_export_ir1/classification_raw_checkpoint.rds','sha256':hashlib.sha256(b).hexdigest(),'b64':base64.b64encode(b).decode()}),flush=True)
'''
a=run_operation(sys.argv[1],probe)
exit_path=a/'snapshot/class_export_ir1/logs/pipeline_exit.json'
if exit_path.exists() and json.loads(exit_path.read_text())['exit']==0:
 for p in (a/'snapshot/scientific').rglob('*'):
  if not p.is_file():continue
  dest=RUN/p.relative_to(a/'snapshot/scientific');b=p.read_bytes();dest.parent.mkdir(parents=True,exist_ok=True)
  if dest.exists():assert hashlib.sha256(dest.read_bytes()).digest()==hashlib.sha256(b).digest(),str(dest)
  else:dest.write_bytes(b)
 receipt=json.loads(exit_path.read_text());receipt.update(scope='Recovery classifier/export worker actual exit; parent projection worker exit1 preserved',parent_pid=2478280,parent_exit=1)
 dest=RUN/'logs/actual_science_exit.json';assert not dest.exists();dest.write_text(json.dumps(receipt,indent=2))
 print('SEALED_SCIENTIFIC_SIDECARS_PROMOTED')

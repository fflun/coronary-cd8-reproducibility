"""Read-only stage collection; never start a job or read serialized study objects."""
import sys
from HUMAN_CD8_REFERENCE_MAP_01_env_ir2_resume01_transport import run_operation
probe=r'''
import pathlib,json,hashlib,base64,os
run=pathlib.Path('/home/data/t130627/coronary_Tcell/atlas/results/HUMAN_CD8_REFERENCE_MAP_01_v1/run01');d=run/'env_ir2/resume01/version01'
start=json.loads((d/'logs/pipeline_start.json').read_text());p=pathlib.Path('/proc')/str(start['pid'])
print(json.dumps({'event':'STATUS','pid':start['pid'],'alive':p.exists(),'exit':json.loads((d/'logs/pipeline_exit.json').read_text()) if (d/'logs/pipeline_exit.json').exists() else None,'process_status':p.joinpath('status').read_text() if p.exists() else None,'checkpoints':[{'name':x.name,'bytes':x.stat().st_size} for x in d.glob('*.rds')]}),flush=True)
for folder in ['preflight','logs']:
 for p in (d/folder).glob('*'):
  if p.is_file() and p.stat().st_size<16000000:
   b=p.read_bytes();print(json.dumps({'event':'FILE','path':'version01/'+str(p.relative_to(d)),'sha256':hashlib.sha256(b).hexdigest(),'b64':base64.b64encode(b).decode()}),flush=True)
for folder in ['input','mapping','preflight']:
 for p in (run/folder).glob('*'):
  if p.is_file() and p.stat().st_size<32000000:
   b=p.read_bytes();print(json.dumps({'event':'FILE','path':'scientific/'+str(p.relative_to(run)),'sha256':hashlib.sha256(b).hexdigest(),'b64':base64.b64encode(b).decode()}),flush=True)
p=run/'implementation_and_input_lock.json'
if p.exists():
 b=p.read_bytes();print(json.dumps({'event':'FILE','path':'scientific/'+p.name,'sha256':hashlib.sha256(b).hexdigest(),'b64':base64.b64encode(b).decode()}),flush=True)
'''
run_operation(sys.argv[1],probe)

"""Sequential stage/launch/status/collect; no implicit reconnection loop or relaunch."""
import sys,subprocess,json,base64,hashlib,datetime,tarfile,io
from pathlib import Path
sys.dont_write_bytecode=True
import HUMAN_ADT_EXACT127_INPUT_01_run02_transport_v1 as t
def request(code,phase,payload=None,timeout=60):
 compile(code,'remote_'+phase,'exec')
 command="python3 -c \"import base64;exec(base64.b64decode('"+base64.b64encode(code.encode()).decode()+"'))\""
 started=t.now()
 p=subprocess.run(t.SSH+[command],input=json.dumps(payload).encode() if payload is not None else None,capture_output=True,timeout=timeout)
 for suffix,b in [('stdout',p.stdout),('stderr',p.stderr)]:
  with (t.OUT/'logs'/(phase+'.'+suffix)).open('xb') as f:f.write(b)
 t.save(t.OUT/'logs'/(phase+'_receipt.json'),dict(start=started,end=t.now(),exit_code=p.returncode,remote_code_sha256=hashlib.sha256(code.encode()).hexdigest(),attempts=1))
 if p.returncode:raise RuntimeError('TRANSPORT_OR_REMOTE_STOP '+p.stderr.decode(errors='replace'))
 return json.loads(p.stdout)
def launch():
 f=json.loads(t.FREEZE.read_text(encoding='utf-8-sig'))
 for a in f['inputs']:assert t.fp(a['path'])==a
 files=[('results/HUMAN_ADT_EXACT127_INPUT_01_v1/run01/tables/query_membership_prelock.csv','query_membership_prelock.csv'),('results/HUMAN_ADT_EXACT127_INPUT_01_v1/run01/tables/frozen_pair_trace_prelock.csv','frozen_pair_trace_prelock.csv'),('results/tables/human_ADT_exact127_feasibility01_prior_panel_scope.csv','prior_panel_scope.csv'),(str(t.OUT/'logs/source_live_pre.json'),'source_live_pre.json'),('scripts/atlas/HUMAN_ADT_EXACT127_INPUT_01_run02_extract_v1.R','extract_v1.R'),('scripts/atlas/HUMAN_ADT_EXACT127_INPUT_01_run02_supervisor_v1.py','HUMAN_ADT_EXACT127_INPUT_01_run02_supervisor_v1.py')]
 records=[dict(t.fp(p),remote='inputs/'+n) for p,n in files]
 t.save(t.OUT/'inputs/implementation_lock.json',records)
 items=[dict(remote='inputs/'+n,content=base64.b64encode(Path(p).read_bytes()).decode(),sha256=t.fp(p)['sha256']) for p,n in files]
 b=(t.OUT/'inputs/implementation_lock.json').read_bytes();items.append(dict(remote='inputs/implementation_lock.json',content=base64.b64encode(b).decode(),sha256=hashlib.sha256(b).hexdigest()))
 t.save(t.OUT/'inputs/required_outputs.json',dict(tables=['source_object_integrity','source_cell_inventory','source_layer_cell_inventory','source_layer_structure','source_ADT_feature_names','exact_cell_crosswalk','panel_and_layer_inventory','protein_counts_long','protein_data_long','normalization_and_QC_provenance','coverage_by_population_unit_marker','comparison_availability','input_pre_post','technical_QC_remote','authorized_value_probes'],reused_query_pair='run01 original bytes/hash',normalization=False,protein_comparison=False))
 code='RUN='+repr(t.REMOTE)+'\n'+r'''
import sys,json,pathlib,base64,hashlib,subprocess,os,time
run=pathlib.Path(RUN);assert not run.exists(),'REMOTE_OUTPUT_EXISTS'
related=[x for x in subprocess.check_output(['ps','-u',str(os.getuid()),'-o','args='],text=True).splitlines() if 'HUMAN_ADT_EXACT127_INPUT_01_run02_supervisor_v1.py' in x or 'inputs/extract_v1.R' in x]
assert not related,'RELATED_EXTRACTION_PROCESS'
for d in ('inputs','tables','logs'):(run/d).mkdir(parents=True,exist_ok=False)
items=json.load(sys.stdin)
for item in items:
 p=run/item['remote'];assert p.parent==run/'inputs'
 b=base64.b64decode(item['content']);assert hashlib.sha256(b).hexdigest()==item['sha256']
 with p.open('xb') as f:f.write(b)
so=(run/'logs/supervisor_stdout.log').open('xb');se=(run/'logs/supervisor_stderr.log').open('xb')
p=subprocess.Popen(['python3',str(run/'inputs/HUMAN_ADT_EXACT127_INPUT_01_run02_supervisor_v1.py')],stdin=subprocess.DEVNULL,stdout=so,stderr=se,start_new_session=True,cwd=run)
result=dict(stage='HASH_VERIFIED',supervisor_pid=p.pid)
for i in range(30):
 if (run/'logs/launch_receipt.json').exists():result['launch']=json.loads((run/'logs/launch_receipt.json').read_text());break
 time.sleep(.1)
print(json.dumps(result))
'''
 result=request(code,'stage_launch01',items);t.save(t.OUT/'logs/actual_launch.json',result);print(json.dumps(result))
def status(phase):
 code='RUN='+repr(t.REMOTE)+'\n'+r'''
import pathlib,json
r=pathlib.Path(RUN);result={}
for n in ['launch_receipt.json','read_started.json','read_finished.json','R_error.json','extraction_complete.json','exit_receipt.json','supervisor_done.json']:
 p=r/'logs'/n
 if p.exists():result[n]=json.loads(p.read_text())
print(json.dumps(result))
'''
 print(json.dumps(request(code,phase)))
def collect():
 code='RUN='+repr(t.REMOTE)+'\n'+r'''
import pathlib,json,tarfile,io,base64
r=pathlib.Path(RUN);assert (r/'logs/supervisor_done.json').exists(),'NOT_FINISHED_NO_RELAUNCH'
b=io.BytesIO()
with tarfile.open(fileobj=b,mode='w:gz') as tar:
 for p in sorted(r.rglob('*')):
  if p.is_file():tar.add(p,arcname=str(p.relative_to(r)))
print(json.dumps(dict(targz=base64.b64encode(b.getvalue()).decode())))
'''
 result=request(code,'collect01',timeout=180)
 data=base64.b64decode(result['targz']); dest=t.OUT/'remote_evidence';dest.mkdir()
 with tarfile.open(fileobj=io.BytesIO(data),mode='r:gz') as tar:
  for member in tar.getmembers():
   p=dest/member.name
   assert member.isfile() and p.resolve().is_relative_to(dest.resolve()) and not p.exists()
   p.parent.mkdir(parents=True,exist_ok=True)
   with p.open('xb') as f:f.write(tar.extractfile(member).read())
 m=json.loads((dest/'logs/remote_manifest.json').read_text())
 for a in m:
  p=dest/a['path'];assert p.stat().st_size==a['bytes'] and hashlib.sha256(p.read_bytes()).hexdigest()==a['sha256'],a['path']
 print('COLLECTED_REMOTE_FILES',len(m),'manifest records verified')
if __name__=='__main__':
 if sys.argv[1]=='launch':launch()
 elif sys.argv[1]=='status':status(sys.argv[2])
 elif sys.argv[1]=='collect':collect()

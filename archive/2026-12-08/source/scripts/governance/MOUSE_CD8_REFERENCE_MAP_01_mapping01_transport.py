from pathlib import Path
import json,base64,subprocess,sys,ast,time
import MOUSE_CD8_REFERENCE_MAP_01_M0_fixed_reference_resume02_remote as m
ROOT=Path(__file__).resolve().parents[2];D=ROOT/'results/MOUSE_CD8_REFERENCE_MAP_01_v1/run01/mapping01'
REMOTE='/home/data/t130627/mouse_aorta_meta_atlas/google38_flash_a1/results/MOUSE_CD8_REFERENCE_MAP_01_v1/run01/mapping01'
def row(p):return {'path':str(p),'bytes':p.stat().st_size,'sha256':m.digest(p)}
def main():
 D.mkdir(exist_ok=False)
 freeze=json.loads((ROOT/'results/tables/MOUSE-CD8-REFERENCE-MAP-01_authorization_freeze_v1.json').read_text())
 for x in freeze['inputs']:
  if x['path']!='AGENTS.md':assert m.digest(ROOT/x['path'])==x['sha256'],x['path']
 files={}
 for x in json.loads((ROOT/'results/tables/MOUSE-CD8-REFERENCE-MAP-01_M0_sidecar_scope_controller_v1.json').read_text())['records']:
  p=ROOT/x['file'];files['input/'+p.name]=p
 source=ROOT/'results/HUMAN_CD8_REFERENCE_MAP_01_v1/run01/sources/ProjecTILs_source/ProjecTILs-1159e1778820180fd0233bbfc0d7f296e35bd25f/R/main.R'
 files['sources/main.R']=source
 files['input/reference_lock.json']=ROOT/'results/tables/MOUSE-CD8-REFERENCE-MAP-01_M0_reference_input_lock_v1.json'
 assert m.digest(files['input/reference_lock.json'])=='0bc0dd8d3fe56ce9abf97c89fce16b61b5535ada45f4de251e1b6ef76b676dba'
 files['code/compute.R']=ROOT/'scripts/governance/MOUSE_CD8_REFERENCE_MAP_01_mapping01_compute.R'
 env=ROOT/'results/MOUSE_CD8_REFERENCE_MAP_01_v1/run01/m0_toy_mask_completion01_remote/snapshots/1789182154246261900'
 files['sources/accepted_capture.R']=env/'preflight/capture_cellstate_predict.R'
 for a,b in [('preflight/package_versions.csv','tables/environment_receipt.csv'),('preflight/toy_gate_checks.csv','tables/toy_gate_checks.csv'),('preflight/environment_receipt.json','input/accepted_environment.json')]:files[b]=env/a
 stage=ROOT/'results/MOUSE_CD8_REFERENCE_MAP_01_v1/run01/m0_local_reference_stage03/remote'
 files['tables/reference_contract.csv']=stage/'tables/reference_contract.csv'
 for name in ('ir2_v2_execute_run03.R','mouse_aorta_meta_atlas_A1_TR1_IR1_execute_v1.R'):files['sources/'+name]=ROOT/'scripts/atlas'/name
 controls=[ROOT/x['path'] for x in freeze['inputs']]+[Path(__file__),files['code/compute.R'],files['input/reference_lock.json'],ROOT/'reports/tasks/MOUSE-CD8-REFERENCE-MAP-01_M1-M4_execution_release_v1.md']
 m.save(D/'input_freeze_pre.json',[row(p) for p in controls])
 payload={rel:{'data':base64.b64encode(p.read_bytes()).decode(),'sha256':m.digest(p)} for rel,p in files.items()}
 boot='''import pathlib,os,socket,json,base64,hashlib,subprocess,time,datetime
run=pathlib.Path(__RUN__);P=__PAYLOAD__
assert socket.gethostname()=='staru06-server' and os.getuid()==1280
assert not run.exists(),'EXISTING_MAPPING_RUN_CHECK_REQUIRED'
run.mkdir()
for d in ('logs','tables','mapping','checkpoints','figures','reports','input','sources','code'): (run/d).mkdir()
def save(p,x):
 with p.open('x') as f:json.dump(x,f,indent=2)
def emit(x):print(json.dumps(x),flush=True)
for rel,x in P.items():
 b=base64.b64decode(x['data']);assert hashlib.sha256(b).hexdigest()==x['sha256']
 with (run/rel).open('xb') as f:f.write(b)
env=run.parent/'m0_toy_mask_completion01_remote/preflight/environment_receipt.json'
assert hashlib.sha256(env.read_bytes()).hexdigest()=='0ff9c6fd56d0f94e0b7a48e7b5e572cccff2500c43071d6dbaed42b1f630ce1b'
with (run/'logs/run.log').open('xb') as so,(run/'logs/stderr.log').open('xb') as se:
 p=subprocess.Popen(['/usr/bin/time','-v','/usr/local/bin/Rscript',str(run/'code/compute.R'),str(run)],stdout=so,stderr=se,start_new_session=True,env=dict(os.environ,OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1'))
 save(run/'logs/process_start.json',{'time_pid':p.pid,'supervisor_pid':os.getpid(),'start':datetime.datetime.now(datetime.timezone.utc).isoformat()});emit({'event':'ACTUAL_R_LAUNCH','time_pid':p.pid})
 last=''
 while p.poll() is None:
  time.sleep(5)
  txt=(run/'logs/run.log').read_text(errors='replace')
  if txt!=last:emit({'event':'PROGRESS','new_log':txt[len(last):]});last=txt
 rc=p.returncode
save(run/'logs/process_exit.json',{'time_pid':p.pid,'exit_code':rc,'end':datetime.datetime.now(datetime.timezone.utc).isoformat()})
for f in sorted(run.rglob('*')):
 if f.is_file():
  h=hashlib.sha256()
  with f.open('rb') as s:
   for b in iter(lambda:s.read(1048576),b''):h.update(b)
  emit({'event':'REMOTE_ARTIFACT','path':str(f.relative_to(run)),'bytes':f.stat().st_size,'sha256':h.hexdigest()})
  if f.suffix!='.rds' and f.stat().st_size<20000000:emit({'event':'FILE','path':str(f.relative_to(run)),'data':base64.b64encode(f.read_bytes()).decode(),'sha256':h.hexdigest()})
emit({'event':'EXIT','exit_code':rc});sys.exit(rc)
'''.replace('__RUN__',repr(REMOTE)).replace('__PAYLOAD__',repr(payload))
 ast.parse(boot)
 with (D/'bootstrap_start.py').open('x',encoding='utf-8') as f:f.write(boot)
 cmd=['ssh','-p','8061','-o','BatchMode=yes','-o','ConnectTimeout=12','-o','ConnectionAttempts=1','-o','StrictHostKeyChecking=yes','-o','UpdateHostKeys=no','t130627@biotrainee.cn','python3','-']
 with (D/'ssh_stderr.log').open('xb') as se,(D/'ssh_stdout.log').open('xb') as so:
  p=subprocess.Popen(cmd,stdin=subprocess.PIPE,stdout=subprocess.PIPE,stderr=se)
  m.save(D/'ssh_start.json',{'pid':p.pid,'start':m.now(),'command':cmd})
  p.stdin.write(boot.encode());p.stdin.close();art=[]
  for line in p.stdout:
   so.write(line);so.flush()
   try:x=json.loads(line)
   except ValueError:continue
   if x.get('event')=='FILE':
    dest=D/'remote'/x['path'];b=base64.b64decode(x['data']);assert m.hashlib.sha256(b).hexdigest()==x['sha256'];dest.parent.mkdir(parents=True,exist_ok=True)
    with dest.open('xb') as f:f.write(b)
   elif x.get('event')=='REMOTE_ARTIFACT':art.append(x)
   else:print(json.dumps(x),flush=True)
  rc=p.wait()
 m.save(D/'ssh_exit.json',{'pid':p.pid,'exit_code':rc,'end':m.now()});m.save(D/'remote_compute_manifest.json',art)
 print('COMPUTE_EXIT',rc,flush=True)
if __name__=='__main__':main()

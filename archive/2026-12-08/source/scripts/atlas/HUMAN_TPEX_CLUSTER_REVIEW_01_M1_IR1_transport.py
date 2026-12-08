"""Persistent finite SSH cycles; detached job idempotence; no automatic numerical restart."""
import os,sys,json,time,subprocess,hashlib,base64
from pathlib import Path
from HUMAN_TPEX_CLUSTER_REVIEW_01_M1_IR1_local_lock import ROOT,RUN,sha,save,now
SSH=['ssh','-vvv','-p','8061','-o','BatchMode=yes','-o','ConnectionAttempts=1','-o','ConnectTimeout=12','-o','StrictHostKeyChecking=yes','-o','UpdateHostKeys=no','t130627@biotrainee.cn','python3 -']
REMOTE='/home/data/t130627/coronary_Tcell/atlas/results/HUMAN_TPEX_CLUSTER_REVIEW_01_v1/run01/m1_ir1'
def request(label,payload):
 directory=RUN/'logs'/label;directory.mkdir(exist_ok=False);cycle=time.monotonic()
 for attempt in range(1,4):
  t=time.monotonic();start=now();timeout=False
  try:
   p=subprocess.run(SSH,input=payload.encode(),capture_output=True,timeout=min(180,900-(t-cycle)));so,se,code=p.stdout,p.stderr,p.returncode
  except subprocess.TimeoutExpired as e:so,se,code=e.stdout or b'',e.stderr or b'',None;timeout=True
  (directory/f'attempt{attempt}_stdout.bin').write_bytes(so);(directory/f'attempt{attempt}_stderr_vvv.log').write_bytes(se)
  st=se.decode('utf-8',errors='replace');stage='REMOTE_EXEC' if 'Sending command:' in st else 'AUTHENTICATED' if 'Authenticated to ' in st else 'KEX' if 'SSH2_MSG_KEXINIT' in st else 'TCP' if 'Connection established' in st else 'UNKNOWN'
  save(directory/f'attempt{attempt}_receipt.json',dict(start=start,end=now(),elapsed=time.monotonic()-t,attempt=attempt,ssh_exit=code,timeout=timeout,last_confirmed_stage=stage,argv=SSH,payload_sha256=hashlib.sha256(payload.encode()).hexdigest()))
  print(label,'attempt',attempt,'exit',code,stage,flush=True)
  if code==0:return json.loads(so)
  hard=any(x in st for x in ['REMOTE HOST IDENTIFICATION HAS CHANGED','Permission denied','Host key verification failed'])
  transient=timeout or any(x in st.lower() for x in ['connection closed','connection reset','connection timed out','maxstartups'])
  if hard or stage=='REMOTE_EXEC' or not transient or attempt==3:raise RuntimeError(f'STOP {label} {code} {stage}; no job restart')
  delay=60 if attempt==1 else 180
  assert time.monotonic()-cycle+delay+12<=900,'Budget exhausted'
  bt=time.monotonic();time.sleep(delay);save(directory/f'attempt{attempt}_backoff.json',dict(requested_seconds=delay,actual_seconds=time.monotonic()-bt))
def payload(phase,action):
 files={}
 if phase=='I0' and action=='launch':
  for remote,local in [('adapter.R','adapter.R'),('preflight.R','preflight.R'),('reader.R','reader.R'),('supervisor.py','supervisor.py')]:
   p=ROOT/'scripts/atlas'/('HUMAN_TPEX_CLUSTER_REVIEW_01_M1_IR1_'+local);files[remote]=base64.b64encode(p.read_bytes()).decode()
  old=ROOT/'results/HUMAN_TPEX_CLUSTER_REVIEW_01_v1/run01/resume01'
  files['expected.csv']=base64.b64encode((old/'canonical/expected_barcodes_clusters.csv').read_bytes()).decode()
  config=json.loads((old/'input_config.json').read_text(encoding='utf-8'))
  files['genes.txt']=base64.b64encode(('\n'.join(config['fixed_genes'])+'\n').encode()).decode()
 data={'root':REMOTE,'phase':phase,'action':action,'files':files}
 return 'CONFIG='+repr(data)+'\n'+r'''
import os,json,time,subprocess,hashlib,base64
from pathlib import Path
root=Path(CONFIG['root']);phase=CONFIG['phase'];action=CONFIG['action'];work=root/phase
if action=='launch':
 if phase=='I0':
  if not root.exists():
   ps=subprocess.check_output(['ps','-u',str(os.getuid()),'-o','pid=,args='],text=True)
   related=[s for s in ps.splitlines() if 'M1_IR1' in s or str(root) in s]
   assert not related,related
   root.mkdir()
   for n,b in CONFIG['files'].items():
    with (root/n).open('xb') as f:f.write(base64.b64decode(b))
  else:
   for n,b in CONFIG['files'].items():assert (root/n).read_bytes()==base64.b64decode(b),'Staged hash conflict'
 if phase=='I1':assert (root/'I0/I0_PASS.json').is_file() and json.loads((root/'I0/exit_receipt.json').read_text())['exit_code']==0
 launch=root/(phase+'_launch.json')
 if not launch.exists():
  assert not work.exists(),'Uncertain existing phase; do not restart'
  with (root/(phase+'_supervisor_stdout.log')).open('xb') as out,(root/(phase+'_supervisor_stderr.log')).open('xb') as err:
   p=subprocess.Popen(['python3',str(root/'supervisor.py'),phase],stdout=out,stderr=err,start_new_session=True,cwd=root)
  with launch.open('x') as f:json.dump({'supervisor_pid':p.pid,'phase':phase},f)
deadline=time.monotonic()+100
while not (work/'exit_receipt.json').is_file() and time.monotonic()<deadline:time.sleep(.5)
result={'hostname':os.uname().nodename,'uid':os.getuid(),'phase':phase,'launch':json.loads((root/(phase+'_launch.json')).read_text()),'state':'RUNNING_OR_UNKNOWN','files':[]}
if (work/'start_receipt.json').is_file():result['start']=json.loads((work/'start_receipt.json').read_text())
if (work/'exit_receipt.json').is_file():
 result['state']='EXITED';result['exit']=json.loads((work/'exit_receipt.json').read_text())
 files=[p for p in work.rglob('*') if p.is_file()]+[p for p in root.iterdir() if p.is_file()]
 for p in sorted(files):
  b=p.read_bytes();result['files'].append({'name':str(p.relative_to(root)),'bytes':len(b),'sha256':hashlib.sha256(b).hexdigest(),'base64':base64.b64encode(b).decode()})
print(json.dumps(result))
'''
def main():
 phase,action,label=sys.argv[1:4];assert phase in ('I0','I1') and action in ('launch','query')
 result=request(label,payload(phase,action));manifest=[]
 for x in result.pop('files'):
  dest=RUN/'staging/remote'/x['name'];dest.parent.mkdir(parents=True,exist_ok=True);b=base64.b64decode(x.pop('base64'))
  assert len(b)==x['bytes'] and hashlib.sha256(b).hexdigest()==x['sha256']
  if dest.exists():assert sha(dest)==x['sha256'],'Collected content changed: '+x['name']
  else:
   with dest.open('xb') as f:f.write(b)
  manifest.append(x)
 result['collected_files']=manifest;save(RUN/'logs'/(label+'_result.json'),result)
 print(json.dumps({k:v for k,v in result.items() if k!='collected_files'},ensure_ascii=True),flush=True)
 print('Collected files:',len(manifest),flush=True)
if __name__=='__main__':main()

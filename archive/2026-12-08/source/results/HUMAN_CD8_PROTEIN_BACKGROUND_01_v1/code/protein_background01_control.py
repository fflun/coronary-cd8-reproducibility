from pathlib import Path
import sys,json,shutil,hashlib,base64,subprocess,os
ROOT=Path(__file__).resolve().parents[1]
W=ROOT/'results/HUMAN_CD8_PROTEIN_BACKGROUND_01_v1'
REMOTE='/home/data/t130627/coronary_Tcell/atlas/results/HUMAN_CD8_PROTEIN_BACKGROUND_01_v1'
sys.path.insert(0,str(ROOT/'scripts/atlas'))
import HUMAN_GSE253903_feasibility_transport as t
t.RUN=W;t.REMOTE=REMOTE
def put(p,x):p.write_text(json.dumps(x,ensure_ascii=False,indent=2),encoding='utf8')
def sha(p):
 with p.open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def init():
 W.mkdir(exist_ok=False)
 for n in ['inputs','sources','code','receipts','logs','tables','figures','reports','administrative_before','patients']:(W/n).mkdir()
 for n in ['PROJECT_CURRENT.md','STATUS.md']:shutil.copy2(ROOT/n,W/'administrative_before'/n)
 for n in ['gene_sets41.json','definition.csv','cells.csv']:shutil.copy2(ROOT/'results/HUMAN_GSE314596_A_VS_B_RNA_01_v1/inputs'/n,W/'inputs'/n)
 shutil.copy2(ROOT/'results/HUMAN_GSE314596_A_VS_B_RNA_01_v1/code/original_edgeR.R',W/'code/original_edgeR.R')
 for p in (ROOT/'results/HUMAN_CD8_ADT_CAI_02_v1/sources').glob('ThresholdR*'):shutil.copy2(p,W/'sources'/p.name)
 put(W/'receipts/start.json',dict(task='HUMAN-CD8-PROTEIN-BACKGROUND-01',prior_local_task_directory=False,local_R_python_ssh_processes=0,CIM_inventory='unavailable; Get-Process fallback succeeded',scope='New protein-defined background AB minus nonAB; frozen labels; no MYC/clinical expansion'))
def probe():
 payload='root='+repr(REMOTE)+'\n'+r'''
from pathlib import Path
import json,os,subprocess
w=Path(root);b=w.parent
ps=subprocess.check_output(['ps','-u',str(os.getuid()),'-o','pid=,etime=,args='],text=True)
paths=[b/'HUMAN_GSE314596_ADT_RNA_01_v1/inventory/bounded_nonRNA_layers.rds',b/'HUMAN_GSE314596_FROZEN_AB_PROGRAM_01_v1/full_input_export_v2/GSE314596_frozen_entry_full_RNA_counts.rds']
print(json.dumps(dict(task_exists=w.exists(),task_files=[str(x.relative_to(w)) for x in w.rglob('*')] if w.exists() else [],processes=[x for x in ps.splitlines() if 'PROTEIN_BACKGROUND' in x or 'protein_background' in x],assets=[dict(path=str(p),exists=p.exists(),bytes=p.stat().st_size if p.exists() else None) for p in paths],load=os.getloadavg(),memory=[x for x in Path('/proc/meminfo').read_text().splitlines() if x.startswith('MemAvailable')])) )
'''
 if len(sys.argv)>2 and sys.argv[2]=='dns_retry_once':
  import time
  d=W/'ssh01_existing_state';first=json.loads((d/'attempt1.json').read_text());assert first['stage']=='UNKNOWN' and first['exit']==255
  assert b'Could not resolve hostname' in (d/'attempt1.stderr').read_bytes()
  assert not (d/'attempt2.json').exists()
  from datetime import datetime,timezone
  assert (datetime.now(timezone.utc)-datetime.fromisoformat(first['end'])).total_seconds()>=60
  start=t.now();timedout=False
  try:
   p=subprocess.run(t.SSH,input=payload.encode(),capture_output=True,timeout=55);out,err,rc=p.stdout,p.stderr,p.returncode
  except subprocess.TimeoutExpired as e:out,err,rc=e.stdout or b'',e.stderr or b'',None;timedout=True
  (d/'attempt2.stdout').write_bytes(out);(d/'attempt2.stderr').write_bytes(err)
  put(d/'attempt2.json',dict(start=start,end=t.now(),exit=rc,timeout=timedout,argv=t.SSH,reason='One allowed retry after >60 seconds; first DNS resolution failed before connection; no remote action executed',stage='REMOTE_EXEC' if b'Sending command:' in err else 'DNS_OR_TRANSPORT'))
  assert rc==0,'Second failure: STOP, no more connection or transport attempts'
  z=json.loads(out)
  (W/'CONNECTION_STOP.json').rename(W/'receipts/first_DNS_stop_resolved_by_single_retry.json')
 else:z=json.loads(t.request('ssh01_existing_state',payload))
 put(W/'receipts/remote_state.json',z);print(json.dumps(z,indent=2))
def launch():
 script=sys.argv[2];phase=sys.argv[3];label=sys.argv[4]
 p=ROOT/'scripts'/script
 payload='root='+repr(REMOTE)+'\nphase='+repr(phase)+'\nname='+repr(script)+'\ndata='+repr(base64.b64encode(p.read_bytes()).decode())+'\n'+r'''
from pathlib import Path
import json,base64,subprocess,os
w=Path(root)/phase;w.mkdir(parents=True,exist_ok=False);(w/name).write_bytes(base64.b64decode(data))
s=w/'supervisor.py';s.write_text("import subprocess,os,json,time\nfrom pathlib import Path\nw=Path(__file__).parent\ne=os.environ.copy();e.update(OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1')\nwith (w/'stdout.log').open('xb') as o,(w/'stderr.log').open('xb') as er:\n p=subprocess.Popen(['/usr/local/bin/Rscript','--vanilla',str(w/"+repr(name)+"),str(w)],env=e,stdout=o,stderr=er)\n (w/'pid.json').write_text(json.dumps(dict(pid=p.pid,time=time.time())))\n rc=p.wait()\n(w/'exit.json').write_text(json.dumps(dict(exit=rc,time=time.time())))\n")
with (w/'supervisor.stdout').open('xb') as o,(w/'supervisor.stderr').open('xb') as er:p=subprocess.Popen(['python3',str(s)],stdout=o,stderr=er,start_new_session=True)
print(json.dumps(dict(pid=p.pid,phase=phase)))
'''
 z=json.loads(t.request(label,payload));put(W/'receipts'/(label+'.json'),z);print(z)
def collect():
 phase=sys.argv[2];label=sys.argv[3]
 payload='root='+repr(REMOTE)+'\nphase='+repr(phase)+'\n'+r'''
from pathlib import Path
import json,base64,hashlib
w=Path(root)/phase;z=dict(exit=json.loads((w/'exit.json').read_text()) if (w/'exit.json').exists() else None,stdout=(w/'stdout.log').read_text()[-1500:],stderr=(w/'stderr.log').read_text()[-3000:],files=[])
if z['exit'] is not None:
 for p in w.iterdir():
  if p.is_file() and p.suffix not in ['.rds']:
   b=p.read_bytes();z['files'].append(dict(name=p.name,data=base64.b64encode(b).decode(),sha256=hashlib.sha256(b).hexdigest()))
print(json.dumps(z))
'''
 z=json.loads(t.request(label,payload));files=z.pop('files');out=W/'remote'/phase;out.mkdir(parents=True,exist_ok=True)
 for f in files:
  b=base64.b64decode(f['data']);assert hashlib.sha256(b).hexdigest()==f['sha256'];p=out/f['name']
  if p.exists():assert p.read_bytes()==b
  else:p.write_bytes(b)
 put(W/'receipts'/(label+'.json'),z);print(json.dumps(z,indent=2));print('files',len(files))
def counts():
 payload='root='+repr(REMOTE)+'\n'+r'''
from pathlib import Path
import json,base64,hashlib
p=Path(root)/'export02/raw_RNA_counts.rds';b=p.read_bytes();print(json.dumps(dict(data=base64.b64encode(b).decode(),sha256=hashlib.sha256(b).hexdigest(),bytes=len(b))))
'''
 z=json.loads(t.request('ssh06_counts_download',payload));b=base64.b64decode(z.pop('data'));assert hashlib.sha256(b).hexdigest()==z['sha256']=='71ada4d6337d1cf3a6a776e3df36c33808754fe282eb33606a7b8da03b07746f'
 p=W/'inputs/raw_RNA_counts.rds';assert not p.exists();p.write_bytes(b);put(W/'receipts/counts_download.json',z);print(z)
if __name__=='__main__':globals()[sys.argv[1]]()

import sys,json,shutil,hashlib,importlib.util,base64,csv,gzip
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1];B=ROOT/'results/HUMAN_CD8_GSE196943_VALIDATION_01_v1';D=B/'R3'
s=importlib.util.spec_from_file_location('transport',ROOT/'scripts/atlas/HUMAN_GSE253903_feasibility_transport.py');t=importlib.util.module_from_spec(s);s.loader.exec_module(t)
t.RUN=D;t.REMOTE='/home/data/t130627/coronary_Tcell/atlas/results/HUMAN_CD8_GSE196943_VALIDATION_01_v1/R3'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
if sys.argv[1]=='stage':
 fs=[]
 for p in (D/'inputs').iterdir():
  fs.append(dict(name=p.name,b64=base64.b64encode(p.read_bytes()).decode(),sha=sha(p)))
 payload='rootpath='+repr(t.REMOTE)+'\nfiles='+repr(fs)+'\n'+r'''
from pathlib import Path
import json,os,subprocess,base64,hashlib
root=Path(rootpath);assert not root.exists(),'R3 already exists; inspect instead of relaunch'
proc=subprocess.check_output(['ps','-u',str(os.getuid()),'-o','pid=,args='],text=True)
running=[x for x in proc.splitlines() if 'gse196943_r3_' in x];assert not running,running
(root/'inputs').mkdir(parents=True)
for x in files:
 b=base64.b64decode(x['b64']);assert hashlib.sha256(b).hexdigest()==x['sha'];(root/'inputs'/x['name']).write_bytes(b)
print(json.dumps(dict(status='STAGED_PUBLIC_DERIVED_METADATA_AND_CONFIG',load=os.getloadavg(),memory_available=[s for s in Path('/proc/meminfo').read_text().splitlines() if s.startswith('MemAvailable')],cpu=os.cpu_count(),scientific_started=False)))
'''
 r=json.loads(t.request('ssh01_stage_probe',payload));t.save(D/'receipts/STAGE.json',r);print(r)
elif sys.argv[1]=='phase':t.phase(*sys.argv[2:])
elif sys.argv[1]=='status':
 prev=D/'remote'/sys.argv[2]
 if prev.exists():prev.rename(prev.with_name(prev.name+'_snapshot_'+sys.argv[3]))
 t.status(sys.argv[2],sys.argv[3],True)
elif sys.argv[1]=='collect_compressed':
 phase=sys.argv[2];label=sys.argv[3]
 payload='workpath='+repr(t.REMOTE+'/'+phase)+'\n'+r'''
from pathlib import Path
import json,hashlib,base64
w=Path(workpath);assert (w/'exit.json').exists() and json.loads((w/'exit.json').read_text())['exit']==0
rows=[]
for p in w.glob('*.csv.gz'):
 assert p.stat().st_size<12000000
 b=p.read_bytes();rows.append(dict(name=p.name,sha=hashlib.sha256(b).hexdigest(),b64=base64.b64encode(b).decode()))
print(json.dumps(rows))
'''
 rows=json.loads(t.request(label,payload));dest=D/'remote'/phase;dest.mkdir(exist_ok=True)
 for x in rows:
  p=dest/x['name'];assert not p.exists();b=base64.b64decode(x['b64']);assert hashlib.sha256(b).hexdigest()==x['sha'];p.write_bytes(b)
 print('collected',len(rows),'compressed tables')
elif sys.argv[1]=='final_check':t.final_process_check()

from pathlib import Path
import sys,json,base64,hashlib
ROOT=Path(__file__).resolve().parents[2];RUN=ROOT/'results/LUO_SAMPLE_UPSTREAM_v1/run01'
sys.path.insert(0,str(ROOT/'scripts/luo_author_code_v1'));import transport
transport.RUN=RUN
REMOTE='/home/data/t130627/coronary_Tcell/atlas/results/LUO_SAMPLE_UPSTREAM_v1/run01'
def request(label,code,timeout=90):
 try:b=transport.request(label,code,timeout)
 except RuntimeError:
  d=RUN/'logs'/label;rc=json.loads((d/'1_receipt.json').read_text());err=(d/'1_stderr.log').read_text(errors='replace');b=(d/'1_stdout.log').read_bytes()
  assert rc['exit_code'] in (3221225477,3221226356) and 'debug1: Exit status 0' in err
  json.loads(b);(d/'client_cleanup_reconciled.json').write_text(json.dumps(dict(local_exit=rc['exit_code'],remote_exit=0,complete_JSON=True,replayed=False)))
 return json.loads(b)
def probe():
 code='root='+repr(REMOTE)+'\n'+r'''
import os,socket,json,subprocess
from pathlib import Path
assert socket.gethostname()=='staru06-server' and os.getuid()==1280
r=Path(root);assert not r.exists(),'Existing run; inspect before continuing';r.mkdir(parents=True)
py='/home/data/t130627/coronary_Tcell/atlas/results/HUMAN_CD8_PAGA_DPT_01_v1/private_env/bin/python'
e=dict(os.environ,OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1',NUMBA_NUM_THREADS='1')
p=subprocess.run([py,'-c',"import umap,numpy,pandas,scipy,sklearn,numba,json,sys;print(json.dumps(dict(python=sys.version,umap=umap.__version__,numpy=numpy.__version__,pandas=pandas.__version__,numba_threads=numba.get_num_threads())))"],env=e,capture_output=True,text=True,timeout=45)
z=dict(host=socket.gethostname(),uid=os.getuid(),load=os.getloadavg(),available_cpus=len(os.sched_getaffinity(0)),memory=[x for x in Path('/proc/meminfo').read_text().splitlines() if x.startswith(('MemTotal:','MemAvailable:'))],python_exit=p.returncode,python=p.stdout,stderr=p.stderr,own_processes=subprocess.check_output(['ps','-u',str(os.getuid()),'-o','pid=,comm=,etime=,rss='],text=True),budget=dict(cpus=4,workers=2,memory_GiB=24))
(r/'resource_probe.json').write_text(json.dumps(z));print(json.dumps(z))
'''
 z=request('probe01',code);(RUN/'resource_probe.json').write_text(json.dumps(z,indent=2));print(json.dumps(z,indent=2))
def stage(phase):
 files={n:RUN/n for n in ['config.json','selected_samples.csv','parent_manifest.json','selected_QC.csv']}
 files.update({n:Path(__file__).parent/n for n in ['pipeline.R','analyze.py']})
 payload={n:dict(data=base64.b64encode(p.read_bytes()).decode(),sha256=hashlib.sha256(p.read_bytes()).hexdigest()) for n,p in files.items()}
 code='root='+repr(REMOTE)+'\nphase='+repr(phase)+'\npayload='+repr(payload)+'\n'+r'''
import os,json,subprocess,base64,hashlib
from pathlib import Path
r=Path(root);assert not (r/(phase+'_launch.json')).exists(),'No duplicate stage'
if phase=='compute':assert json.loads((r/'preflight.json').read_text())['status']=='PREFLIGHT_PASS' and json.loads((r/'preflight02_exit.json').read_text())['exit']==0
if phase=='preflight02':
 import shutil
 assert json.loads((r/'preflight_exit.json').read_text())['exit']!=0 and not (r/'science_started.json').exists()
 old=r/'failed_preflight01';old.mkdir()
 for p in list(r.glob('preflight*'))+[r/'pipeline.R',r/'analyze.py',r/'config.json']:
  if p.is_file():shutil.copy2(p,old/p.name)
for n,x in payload.items():
 b=base64.b64decode(x['data']);assert hashlib.sha256(b).hexdigest()==x['sha256'];p=r/n
 if p.exists() and phase=='preflight02' and n=='pipeline.R':p.write_bytes(b)
 elif p.exists():assert p.read_bytes()==b,'Changed staged file '+n
 else:p.write_bytes(b)
supervisor="""import os,resource,subprocess,json,time
from pathlib import Path
r=Path(__file__).parent
resource.setrlimit(resource.RLIMIT_AS,(24*1024**3,24*1024**3));os.sched_setaffinity(0,sorted(os.sched_getaffinity(0))[:4])
phase=PHASE
py='/home/data/t130627/coronary_Tcell/atlas/results/HUMAN_CD8_PAGA_DPT_01_v1/private_env/bin/python'
e=dict(os.environ,OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1',NUMBA_NUM_THREADS='1',RETICULATE_PYTHON=py)
with (r/(phase+'_stdout.log')).open('x') as o,(r/(phase+'_stderr.log')).open('x') as er:
 p=subprocess.Popen([py,str(r/'analyze.py'),'preflight' if phase.startswith('preflight') else phase,str(r)],cwd=r,env=e,stdout=o,stderr=er)
 (r/(phase+'_pid.json')).write_text(json.dumps(dict(pid=p.pid,start=time.time())))
 rc=p.wait()
(r/(phase+'_exit.json')).write_text(json.dumps(dict(exit=rc,end=time.time())))
""".replace('PHASE',repr(phase))
sp=r/(phase+'_supervisor.py');sp.write_text(supervisor)
with (r/(phase+'_supervisor_out.log')).open('x') as o,(r/(phase+'_supervisor_err.log')).open('x') as er:p=subprocess.Popen(['python3',str(sp)],cwd=r,stdout=o,stderr=er,start_new_session=True)
z=dict(supervisor_pid=p.pid,phase=phase,files={n:x['sha256'] for n,x in payload.items()});(r/(phase+'_launch.json')).write_text(json.dumps(z));print(json.dumps(z))
'''
 z=request('launch_'+phase,code);(RUN/('launch_'+phase+'.json')).write_text(json.dumps(z,indent=2));print(json.dumps(z))
def status(phase,label):
 code='root='+repr(REMOTE)+'\nphase='+repr(phase)+'\n'+r'''
from pathlib import Path
import json,os
r=Path(root);out={}
for name in [phase+'_exit.json',phase+'_pid.json','preflight.json','upstream_complete.json','analysis_complete.json']:
 p=r/name
 if p.exists():out[name]=json.loads(p.read_text())
for name in [phase+'_stdout.log',phase+'_stderr.log',phase+'_supervisor_err.log']:
 p=r/name
 if p.exists():out[name]=p.read_text()[-4000:]
print(json.dumps(out))
'''
 z=request(label,code);(RUN/(label+'.json')).write_text(json.dumps(z,indent=2));print(json.dumps(z,indent=2))
def collect():
 code='root='+repr(REMOTE)+'\n'+r'''
from pathlib import Path
import json,hashlib,base64,tarfile,io
r=Path(root);assert json.loads((r/'compute_exit.json').read_text())['exit']==0 and json.loads((r/'analysis_complete.json').read_text())['status']=='ANALYSIS_COMPLETE'
files=[p for p in r.rglob('*') if p.is_file() and p.suffix in ('.csv','.json','.log','.txt') and not p.name.startswith('synthetic') and not p.name.startswith('SYN')]
b=io.BytesIO();manifest=[]
with tarfile.open(fileobj=b,mode='w:gz') as tar:
 for p in files:tar.add(p,arcname=str(p.relative_to(r)));manifest.append(dict(name=str(p.relative_to(r)),bytes=p.stat().st_size,sha256=hashlib.sha256(p.read_bytes()).hexdigest()))
z=b.getvalue();print(json.dumps(dict(manifest=manifest,sha256=hashlib.sha256(z).hexdigest(),data=base64.b64encode(z).decode())))
'''
 z=request('collect01',code,90);b=base64.b64decode(z.pop('data'));assert hashlib.sha256(b).hexdigest()==z['sha256']
 import tarfile,io
 (RUN/'collected_exports.tar.gz').write_bytes(b)
 with tarfile.open(fileobj=io.BytesIO(b),mode='r:gz') as tar:tar.extractall(RUN/'remote',filter='data')
 for item in z['manifest']:assert hashlib.sha256((RUN/'remote'/item['name']).read_bytes()).hexdigest()==item['sha256']
 (RUN/'collection_receipt.json').write_text(json.dumps(z,indent=2));print('COLLECTED',len(z['manifest']),'files',len(b),'bytes')
if __name__=='__main__':globals()[sys.argv[1]](*sys.argv[2:])

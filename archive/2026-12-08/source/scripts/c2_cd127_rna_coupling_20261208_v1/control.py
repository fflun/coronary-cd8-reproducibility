from common import *
import importlib.util,base64,tarfile,io,datetime
import pandas as pd
SCRIPT=Path(__file__).parent
REMOTE='/home/data/t130627/coronary_Tcell/atlas/results/C2_CD127_RNA_COUPLING_20261208_v1/run01'
spec=importlib.util.spec_from_file_location('transport',ROOT/'scripts/luo_author_code_v1/transport.py');t=importlib.util.module_from_spec(spec);spec.loader.exec_module(t);t.RUN=RUN
def req(label,code,timeout=90):return json.loads(t.request(label,code,timeout))
action=sys.argv[1]
if action=='start':
 assert (RUN/'python_preflight.json').exists() and (RUN/'r_preflight.json').exists()
 cells=pd.read_csv(ROOT/'results/tables/LUO_DISCOVERY_REFINEMENT_v1/M1_pure_cells_6state_DPT_and_FACS.csv.gz')
 c=cells.loc[cells.new_cluster.eq('LUO_V1_C2'),['barcode']];assert len(c)==2153
 text=c.to_csv(index=False)
 code=f'''import pathlib,subprocess,json,os
p=pathlib.Path({REMOTE!r});assert not p.exists(),'Existing run must be reconciled'
p.mkdir(parents=True);(p/'remote_export.R').write_text({(SCRIPT/'remote_export.R').read_text()!r});(p/'frozen_C2.csv').write_text({text!r})
mem={{l.split(':')[0]:int(l.split()[1]) for l in pathlib.Path('/proc/meminfo').read_text().splitlines() if l.startswith(('MemTotal:','MemAvailable:'))}}
assert mem['MemAvailable']>10*1024*1024
(p/'resource.json').write_text(json.dumps(dict(mem_kb=mem,load=os.getloadavg(),threads=1,memory_budget_GiB=8)))
env=os.environ.copy();env.update(OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1')
job=subprocess.Popen(['Rscript','remote_export.R'],cwd=p,stdout=open(p/'export.log','wb'),stderr=subprocess.STDOUT,env=env,start_new_session=True)
(p/'pid.json').write_text(json.dumps(dict(pid=job.pid)));print(json.dumps(dict(pid=job.pid,remote=str(p))))'''
 r=req('01_remote_export_start',code);dump(RUN/'remote_launch.json',r);print(r)
elif action=='status':
 code=f'''import pathlib,json
p=pathlib.Path({REMOTE!r});d={{'tail':(p/'export.log').read_text()[-1700:]}}
for n in ['remote_preflight.json','remote_export_done.json','remote_failed.json']:
 if (p/n).exists():d[n]=json.loads((p/n).read_text())
print(json.dumps(d))'''
 r=req('02_remote_status_'+datetime.datetime.now().strftime('%H%M%S'),code);dump(RUN/'remote_status.json',r);print(json.dumps(r))
elif action=='download':
 code=f'''import pathlib,json,base64,tarfile,io,hashlib
p=pathlib.Path({REMOTE!r});assert (p/'remote_export_done.json').exists()
b=io.BytesIO()
with tarfile.open(fileobj=b,mode='w') as z:
 for n in ['frozen_C2_RNA14275.rds','remote_export_done.json','remote_preflight.json','remote_sessionInfo.txt','resource.json']:z.add(p/n,arcname=n)
raw=b.getvalue();print(json.dumps(dict(payload=base64.b64encode(raw).decode(),sha256=hashlib.sha256(raw).hexdigest(),bytes=len(raw))))'''
 r=req('03_remote_download',code,120);raw=base64.b64decode(r.pop('payload'));assert hashlib.sha256(raw).hexdigest()==r['sha256']
 with tarfile.open(fileobj=io.BytesIO(raw)) as z:
  for m in z.getmembers():assert '/' not in m.name and '\\' not in m.name
  z.extractall(RUN/'inputs',filter='data')
 dump(RUN/'download_receipt.json',r);print(r)
else:raise ValueError(action)

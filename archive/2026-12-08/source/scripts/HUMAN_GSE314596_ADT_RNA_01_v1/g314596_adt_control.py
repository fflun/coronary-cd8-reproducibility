from pathlib import Path
import sys,json,hashlib,shutil,base64
ROOT=Path(r'C:\Users\CYZ20\Documents\单细胞测序')
HERE=Path(__file__).resolve().parent
W=HERE/'HUMAN_GSE314596_ADT_RNA_01_v1'
REMOTE='/home/data/t130627/coronary_Tcell/atlas/results/HUMAN_GSE314596_ADT_RNA_01_v1'
sys.path.insert(0,str(ROOT/'scripts/atlas'))
import HUMAN_GSE253903_feasibility_transport as t
t.RUN=W;t.REMOTE=REMOTE
def sha(p):
 with Path(p).open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def put(p,x):p.write_text(json.dumps(x,ensure_ascii=False,indent=2),encoding='utf-8')
def init():
 W.mkdir(exist_ok=False)
 for n in ['inputs','code','sources','logs','receipts','tables','figures']: (W/n).mkdir()
 old=ROOT/'results/HUMAN_CD8_ADT_CAI_02_v1';rna=ROOT/'results/HUMAN_GSE314596_FROZEN_AB_PROGRAM_01_v1'
 paths=[(old/'config.json','inputs/old_ADT_config.json'),(rna/'recovery01/rule_transfer/cell_rule_sidecar.csv','inputs/frozen_cells.csv'),(rna/'analysis01/DELIVERY_MANIFEST.json','inputs/frozen_RNA_analysis_manifest.json'),(rna/'recovery01/full_input_export_v2/input_export_receipt.json','inputs/counts_receipt.json')]
 for p in (old/'sources').glob('ThresholdR*'):
  if p.is_file():paths.append((p,'sources/'+p.name))
 for p in (old/'scripts').glob('*'):
  if p.is_file():paths.append((p,'code/old_'+p.name))
 for n in ['AGENTS.md','PROJECT_CURRENT.md','STATUS.md']:paths.append((ROOT/n,'inputs/'+n+'.before'))
 manifest=[]
 for p,d in paths:shutil.copy2(p,W/d);manifest.append(dict(source=str(p),staged=d,sha256=sha(p)))
 put(W/'input_manifest.json',manifest)
 put(W/'authorization.json',dict(task='HUMAN-GSE314596-ADT-RNA-01',scope=['ADT panel/layers and frozen CD8 match','Frozen A/B/C/U continuous protein and transparent per-cohort gates','Frozen RNA programs versus protein phenotype; patient and cell levels separate'],forbidden=['clinical association','trajectory','TCR','ATAC','repeat completed RNA validation','external upload'],entry=13330,ABCU=[1295,1624,5114,5297],cluster6=1435))
 print('INITIALIZED',W,len(paths),'sources')
def probe():
 payload=r'''
import os,json,subprocess
from pathlib import Path
b=Path('/home/data/t130627/coronary_Tcell');names=[]
for r in [b,b/'atlas/objects',b/'scripts',b/'atlas/scripts']:
 if r.exists():
  for p in r.iterdir():
   if '314596' in p.name or p.name in ['global_annotate.Rmd','mergeFiles.Rmd']:names.append(dict(path=str(p),is_dir=p.is_dir(),bytes=p.stat().st_size))
code=".libPaths(c('/home/data/t130627/R_libs',.libPaths()));cat(R.version.string,'\\n');for(p in c('Seurat','SeuratObject','Matrix','jsonlite','digest','mixtools','mclust','pracma','ggplot2','patchwork'))cat(p,if(requireNamespace(p,quietly=TRUE))as.character(packageVersion(p))else 'MISSING','\\n')"
e=os.environ.copy();e.update(OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1')
p=subprocess.run(['/usr/local/bin/Rscript','--vanilla','-e',code],capture_output=True,text=True,env=e,timeout=40)
ps=subprocess.check_output(['ps','-u',str(os.getuid()),'-o','pid=,etime=,args='],text=True)
print(json.dumps(dict(files=names,R_exit=p.returncode,R_stdout=p.stdout,R_stderr=p.stderr,processes=[x for x in ps.splitlines() if '314596' in x],remote_task_exists=(b/'atlas/results/HUMAN_GSE314596_ADT_RNA_01_v1').exists(),available_memory=next(x for x in Path('/proc/meminfo').read_text().splitlines() if x.startswith('MemAvailable:')),load=os.getloadavg())))
'''
 z=json.loads(t.request('ssh01_ADT_assets_environment_probe',payload));put(W/'receipts/server_probe.json',z);print(json.dumps(z,ensure_ascii=False,indent=2))
def inventory():
 files=[(W/'inputs/frozen_cells.csv','frozen_cells.csv'),(W/'code/adt_inventory_export.R','adt_inventory_export.R')]
 rows=[dict(name=n,data=base64.b64encode(p.read_bytes()).decode(),sha256=sha(p)) for p,n in files]
 payload='root='+repr(REMOTE)+'\nrows='+repr(rows)+'\n'+r'''
import os,json,subprocess,base64,hashlib
from pathlib import Path
r=Path(root);assert not r.exists(),'Existing task: do not duplicate';w=r/'inventory';w.mkdir(parents=True)
for x in rows:
 b=base64.b64decode(x['data']);assert hashlib.sha256(b).hexdigest()==x['sha256'];(w/x['name']).write_bytes(b)
s=w/'supervisor.py';s.write_text("import os,subprocess,json,time\nfrom pathlib import Path\nw=Path(__file__).resolve().parent\ne=os.environ.copy();e.update(OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1')\nwith (w/'stdout.log').open('xb') as o,(w/'stderr.log').open('xb') as er:\n p=subprocess.Popen(['/usr/local/bin/Rscript','--vanilla',str(w/'adt_inventory_export.R'),str(w)],env=e,stdout=o,stderr=er)\n (w/'pid.json').write_text(json.dumps(dict(pid=p.pid,time=time.time())))\n rc=p.wait()\n(w/'exit.json').write_text(json.dumps(dict(exit=rc,time=time.time())))\n")
with (w/'supervisor.stdout').open('xb') as o,(w/'supervisor.stderr').open('xb') as er:p=subprocess.Popen(['python3',str(s)],stdout=o,stderr=er,start_new_session=True)
print(json.dumps(dict(status='INVENTORY_STARTED',supervisor_pid=p.pid,root=str(w))))
'''
 z=json.loads(t.request('ssh02_ADT_inventory_launch',payload));put(W/'receipts/inventory_launch.json',z);print(json.dumps(z))
def collect():
 phase=sys.argv[2];label=sys.argv[3]
 payload='root='+repr(REMOTE)+'\nphase='+repr(phase)+'\n'+r'''
import json,base64,hashlib
from pathlib import Path
w=Path(root)/phase;z=dict(exit=json.loads((w/'exit.json').read_text()) if (w/'exit.json').exists() else None,stdout=(w/'stdout.log').read_text()[-2000:],stderr=(w/'stderr.log').read_text()[-3000:],files=[])
if z['exit'] is not None:
 for p in w.iterdir():
  if p.is_file() and p.suffix!='.rds':
   b=p.read_bytes();z['files'].append(dict(name=p.name,data=base64.b64encode(b).decode(),sha256=hashlib.sha256(b).hexdigest()))
print(json.dumps(z))
'''
 z=json.loads(t.request(label,payload));files=z.pop('files');out=W/'remote'/phase;out.mkdir(parents=True,exist_ok=True)
 for f in files:
  b=base64.b64decode(f['data']);assert hashlib.sha256(b).hexdigest()==f['sha256'];p=out/f['name']
  if p.exists():assert p.read_bytes()==b
  else:p.write_bytes(b)
 put(W/'receipts'/(label+'.json'),z);print(json.dumps(z,ensure_ascii=False,indent=2));print('FILES',len(files))
if __name__=='__main__':globals()[sys.argv[1]]()

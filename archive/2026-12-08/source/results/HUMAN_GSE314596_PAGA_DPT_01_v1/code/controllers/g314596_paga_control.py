from pathlib import Path
import sys,json,shutil,hashlib,base64
ROOT=Path('C:/Users/CYZ20/Documents/单细胞测序');W=Path(__file__).parent/'HUMAN_GSE314596_PAGA_DPT_01_v1'
REMOTE='/home/data/t130627/coronary_Tcell/atlas/results/HUMAN_GSE314596_PAGA_DPT_01_v1'
OLDREMOTE='/home/data/t130627/coronary_Tcell/atlas/results/HUMAN_CD8_PAGA_DPT_01_v1'
PY=OLDREMOTE+'/private_env/bin/python'
sys.path.insert(0,str(ROOT/'scripts/atlas'));import HUMAN_GSE253903_feasibility_transport as t
t.RUN=W;t.REMOTE=REMOTE
def sha(p):
 with Path(p).open('rb') as h:return hashlib.file_digest(h,'sha256').hexdigest()
def put(p,v):Path(p).write_text(json.dumps(v,ensure_ascii=False,indent=2),encoding='utf8')
def progress(s):
 with (W/'PROGRESS.md').open('a',encoding='utf8') as h:h.write('\n'+t.now()+' '+s+'\n')
def init():
 W.mkdir(exist_ok=False)
 for n in ['inputs','code','receipts','reports','tables','figures','logs']: (W/n).mkdir()
 a=ROOT/'results/HUMAN_GSE314596_ADT_RNA_01_v1';old=ROOT/'results/HUMAN_CD8_PAGA_DPT_01_v1'
 src=[(a/'inputs/frozen_cells.csv','inputs/frozen_cells.csv'),(a/'tables/full_cd8/cell_values_scores.csv.gz','inputs/frozen_RNA_ADT_scores.csv.gz'),(a/'config.json','inputs/ADT_config.json'),(old/'inputs/config.json','inputs/old_config.json'),(old/'inputs/definition.csv','inputs/definition.csv'),(ROOT/'results/tables/atlas_CD8_only_provisional_v1_cluster_decisions.csv','inputs/original_cluster_evidence.csv')]
 for n in ['analysis.py','export.R','root_layout.py','layout_closeout.py','delivery_review.py','environment.py']:src.append((ROOT/'scripts/atlas'/('HUMAN_CD8_PAGA_DPT_'+n),'code/old_'+n))
 for n in ['AGENTS.md','PROJECT_CURRENT.md','STATUS.md']:src.append((ROOT/n,'inputs/'+n+'.start'))
 rows=[]
 for p,q in src:shutil.copy2(p,W/q);rows.append(dict(source=str(p),staged=q,sha256=sha(p)))
 put(W/'protected_inputs.json',rows);progress('授权已接收；已冻结旧代码与新队列sidecar/既有RNA-ADT分数。尚未启动真实图计算。')
def probe():
 payload='py='+repr(PY)+'\nroot='+repr(REMOTE)+'\n'+r'''
import os,json,subprocess
from pathlib import Path
b=Path('/home/data/t130627/coronary_Tcell');paths=[b/'atlas/objects/atlas_CD8_only_provisional_v1.rds',Path(py),b/'atlas/results/HUMAN_GSE314596_FROZEN_AB_PROGRAM_01_v1/full_input_export_v2/GSE314596_frozen_entry_full_RNA_counts.rds']
e=os.environ.copy();e.update(OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1',NUMBA_NUM_THREADS='1')
code="import scanpy,anndata,numpy,scipy,igraph,skmisc; print({x.__name__:x.__version__ for x in [scanpy,anndata,numpy,scipy,igraph,skmisc]})"
p=subprocess.run([py,'-c',code],env=e,capture_output=True,text=True,timeout=40)
print(json.dumps(dict(files=[dict(path=str(p),exists=p.exists(),bytes=p.stat().st_size if p.exists() else None) for p in paths],exit=p.returncode,stdout=p.stdout,stderr=p.stderr,root_exists=Path(root).exists(),load=os.getloadavg(),available_memory=next(x for x in Path('/proc/meminfo').read_text().splitlines() if x.startswith('MemAvailable:')))))
'''
 z=json.loads(t.request('ssh01_probe',payload));put(W/'receipts/probe.json',z);print(z)
def launch():
 phase=sys.argv[2];script=sys.argv[3];label=sys.argv[4];kind=sys.argv[5]
 files=[p for p in (W/'inputs').iterdir() if p.is_file()]+[p for p in (W/'code').iterdir() if p.is_file() and not p.name.startswith('old_')]
 rows=[dict(path=('code/' if p.parent.name=='code' else 'inputs/')+p.name,data=base64.b64encode(p.read_bytes()).decode(),sha256=sha(p)) for p in files]
 payload='root='+repr(REMOTE)+'\npy='+repr(PY)+'\nphase='+repr(phase)+'\nscript='+repr(script)+'\nkind='+repr(kind)+'\nrows='+repr(rows)+'\n'+r'''
import json,os,base64,hashlib,subprocess
from pathlib import Path
r=Path(root);r.mkdir(exist_ok=True);w=r/phase
if w.exists():assert not any(w.iterdir()),'Existing nonempty phase: do not relaunch'
else:w.mkdir()
for x in rows:
 p=r/x['path'];p.parent.mkdir(exist_ok=True);b=base64.b64decode(x['data']);assert hashlib.sha256(b).hexdigest()==x['sha256']
 if p.exists():assert p.read_bytes()==b,'Do not mutate staged input/code'
 else:p.write_bytes(b)
cmd=([py,str(r/'code'/script),str(r)] if kind=='py' else ['/usr/local/bin/Rscript','--vanilla',str(r/'code'/script),str(r)])
s=w/'supervisor.py';s.write_text("import os,json,subprocess,time\nfrom pathlib import Path\nw=Path(__file__).resolve().parent\ne=os.environ.copy();e.update(OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1',NUMBA_NUM_THREADS='1')\nwith (w/'run.stdout').open('xb') as o,(w/'run.stderr').open('xb') as er:\n p=subprocess.Popen("+repr(cmd)+",cwd=w,env=e,stdout=o,stderr=er)\n (w/'pid.json').write_text(json.dumps(dict(pid=p.pid,time=time.time(),command="+repr(cmd)+")))\n rc=p.wait()\n(w/'exit.json').write_text(json.dumps(dict(exit=rc,time=time.time())))\n")
with (w/'supervisor.stdout').open('xb') as o,(w/'supervisor.stderr').open('xb') as er:p=subprocess.Popen(['python3',str(s)],stdout=o,stderr=er,start_new_session=True)
print(json.dumps(dict(status='STARTED',phase=phase,pid=p.pid)))
'''
 z=json.loads(t.request(label,payload));put(W/'receipts'/(label+'.json'),z);progress(str(z));print(z)
def collect():
 phase=sys.argv[2];label=sys.argv[3];pattern=sys.argv[4] if len(sys.argv)>4 else '*'
 payload='root='+repr(REMOTE)+'\nphase='+repr(phase)+'\npattern='+repr(pattern)+'\n'+r'''
import json,base64,hashlib
from pathlib import Path
w=Path(root)/phase;z=dict(exit=json.loads((w/'exit.json').read_text()) if (w/'exit.json').exists() else None,stdout=(w/'run.stdout').read_text()[-2500:] if (w/'run.stdout').exists() else '',stderr=(w/'run.stderr').read_text()[-2500:] if (w/'run.stderr').exists() else '',files=[])
for p in w.glob(pattern):
 if p.is_file() and p.suffix not in ['.h5ad','.rds'] and p.stat().st_size<50000000:
  b=p.read_bytes();z['files'].append(dict(path=str(p.relative_to(w)),data=base64.b64encode(b).decode(),sha256=hashlib.sha256(b).hexdigest()))
print(json.dumps(z))
'''
 z=json.loads(t.request(label,payload));files=z.pop('files');out=W/'remote'/phase;out.mkdir(parents=True,exist_ok=True)
 for f in files:
  b=base64.b64decode(f['data']);assert hashlib.sha256(b).hexdigest()==f['sha256'];p=out/f['path'];p.parent.mkdir(exist_ok=True,parents=True)
  # Logs may grow; snapshots are kept separately, finalized scientific outputs immutable.
  if p.exists() and p.read_bytes()!=b:
   assert p.name in ['run.stdout','run.stderr','execution.jsonl','output_manifest.csv'];p=out/(p.name+'.'+label)
  if not p.exists():p.write_bytes(b)
 put(W/'receipts'/(label+'.json'),z);progress('读取 '+phase+'：'+str(z['exit'])+'，收取文件 '+str(len(files)));print(json.dumps(z,ensure_ascii=False));print('FILES',len(files))
if __name__=='__main__':globals()[sys.argv[1]]()

import sys,json,shutil,importlib.util
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]
spec=importlib.util.spec_from_file_location('transport',ROOT/'scripts/atlas/HUMAN_GSE253903_feasibility_transport.py')
t=importlib.util.module_from_spec(spec);spec.loader.exec_module(t)
t.RUN=ROOT/'results/HUMAN_CD8_GSE196943_VALIDATION_01_v1'
t.REMOTE='/home/data/t130627/coronary_Tcell/atlas/results/HUMAN_CD8_GSE196943_VALIDATION_01_v1'
if sys.argv[1]=='init':
 t.RUN.mkdir(exist_ok=False)
 for d in ['reports','receipts','tables','code','administrative_before']: (t.RUN/d).mkdir()
 for name in ['AGENTS.md','PROJECT_CURRENT.md','STATUS.md']: shutil.copy2(ROOT/name,t.RUN/'administrative_before'/name)
 t.save(t.RUN/'receipts/START.json',dict(task='HUMAN-CD8-GSE196943-VALIDATION-01',status='INPUT_REPAIR_STARTED',DE_starts=0,GSEA_starts=0,unique_executor=True,scope='Trace exact old cell identity; stop before new QC/clustering/annotation if required',resources='1 worker x 1 thread; sequential object inspection prevents duplicate large loads'))
elif sys.argv[1]=='probe':
 payload=r'''import subprocess,json,os,shutil
from pathlib import Path
base=Path('/home/data/t130627/coronary_Tcell')
code='cat(R.version.string,"\\n"); for(p in c("Seurat","SeuratObject","Matrix","data.table","digest","jsonlite")) cat(p,if(requireNamespace(p,quietly=TRUE)) as.character(packageVersion(p)) else "MISSING","\\n"); library(Matrix); m<-Matrix(matrix(c(0,1,2,0,3,0),nrow=3),sparse=TRUE); stopifnot(sum(m)==6); library(Seurat); rownames(m)<-paste0("g",1:3); colnames(m)<-c("a","b"); x<-CreateSeuratObject(m,min.cells=0,min.features=0); stopifnot(ncol(x)==2); cat("SYNTHETIC_PASS\\n")'
p=subprocess.run(['/usr/local/bin/Rscript','-e',code],capture_output=True,text=True,timeout=38)
processes=subprocess.check_output(['ps','-u',str(os.getuid()),'-o','pid=,etime=,args='],text=True)
print(json.dumps(dict(R_exit=p.returncode,R_stdout=p.stdout,R_stderr=p.stderr,load=os.getloadavg(),memory=Path('/proc/meminfo').read_text(),task_processes=[x for x in processes.splitlines() if '196943' in x],objects=[dict(path=str(p),bytes=p.stat().st_size) for p in (base/'revision_v4/objects').glob('*196943*')],root_exists=(base/'atlas/results/HUMAN_CD8_GSE196943_VALIDATION_01_v1').exists())))
'''
 r=json.loads(t.request('ssh01_environment',payload));t.save(t.RUN/'receipts/ENVIRONMENT.json',r);print(json.dumps(r,indent=2))
elif sys.argv[1]=='source_probe':
 payload=r'''from pathlib import Path
import csv,json,os
p=Path('/home/data/t130627/project_TLO/data_raw/ASCVD/unused/GSE196943_gz/GSE196943/GSE196943_counts_matrix.txt')
with p.open() as f:header=f.readline().split();first=f.readline().split()
root=Path('/home/data/t130627/coronary_Tcell/atlas/results/HUMAN_CD8_GSE196943_VALIDATION_01_v1')
names={};recreated=[]
for val in first[1:]:
 n=names.get(val,0);recreated.append(val if n==0 else val+'.'+str(n));names[val]=n+1
old=list(csv.DictReader((root/'trace/raw_fingerprints.csv').open()))
base=Path('/home/data/t130627/project_TLO/data_raw/ASCVD')
assets=[]
for b in [base,base/'unused',p.parent]:
 if b.exists():
  assets.extend([dict(path=str(x),directory=x.is_dir(),bytes=x.stat().st_size) for x in b.iterdir() if ('131778' in x.name or '196943' in x.name)])
st=p.stat()
print(json.dumps(dict(header_fields=len(header),first_row_fields=len(first),first_gene=first[0],first_gene_values_as_renamed_cells_all_match=all(x['old_cell']==y for x,y in zip(old,recreated)),n_names=len(recreated),file_bytes=st.st_size,mtime_ns=st.st_mtime_ns,assets=assets)))
'''
 r=json.loads(t.request('ssh10_source_probe',payload));t.save(t.RUN/'receipts/SOURCE_PROBE.json',r);print(json.dumps(r,indent=2))
elif sys.argv[1]=='pause':
 payload='rootpath='+repr(t.REMOTE)+'\n'+r'''
import os,json,signal,time
from pathlib import Path
root=Path(rootpath);rows=[]
for p in root.glob('*/pid.json'):
 w=p.parent;pid=json.loads(p.read_text())['pid'];proc=Path('/proc')/str(pid)/'cmdline'
 cmd=proc.read_bytes().decode().replace('\x00',' ') if proc.exists() else ''
 active=str(w) in cmd
 if active:os.kill(pid,signal.SIGTERM)
 rows.append(dict(phase=w.name,pid=pid,was_active=active,termination_sent=active,exit=json.loads((w/'exit.json').read_text()) if (w/'exit.json').exists() else None))
time.sleep(1)
for x in rows:
 p=Path('/proc')/str(x['pid'])/'cmdline';s=p.read_bytes().decode().replace('\x00',' ') if p.exists() else ''
 x['still_active']=str(root/x['phase']) in s
print(json.dumps(dict(status='PAUSED_BY_USER',phases=rows,DE_starts=0,GSEA_starts=0)))
'''
 r=json.loads(t.request('ssh07_user_pause',payload));t.save(t.RUN/'receipts/PAUSED.json',r);print(json.dumps(r,indent=2))
elif sys.argv[1]=='final_check': t.final_process_check()
elif sys.argv[1]=='phase': t.phase(*sys.argv[2:])
elif sys.argv[1]=='status':
 prev=t.RUN/'remote'/sys.argv[2]
 if prev.exists(): prev.rename(prev.with_name(sys.argv[2]+'_snapshot_before_'+sys.argv[3]))
 t.status(sys.argv[2],sys.argv[3],True)

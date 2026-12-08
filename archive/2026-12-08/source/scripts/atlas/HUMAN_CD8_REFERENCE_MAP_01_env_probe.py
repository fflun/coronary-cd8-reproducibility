"""First SSH cycle, environment and authoritative file hashes only."""
from pathlib import Path
import subprocess,json,time,datetime
ROOT=Path(__file__).resolve().parents[2];RUN=ROOT/'results/HUMAN_CD8_REFERENCE_MAP_01_v1/run01';OUT=RUN/'logs/ssh01';OUT.mkdir(exist_ok=False)
probe=r'''
import pathlib,subprocess,json,hashlib,os,socket
root=pathlib.Path('/home/data/t130627/coronary_Tcell/atlas');run=root/'results/HUMAN_CD8_REFERENCE_MAP_01_v1/run01';run.mkdir(parents=True,exist_ok=False)
(run/'preflight').mkdir();(run/'logs').mkdir();(run/'environment').mkdir()
files=[]
for rel in ['objects/atlas_CD8_only_provisional_v1.rds','data/references/HUMAN_CD8_STATE_REFERENCE_01_v1/R1/CD8T_human_ref_v1.rds']:
 p=root/rel;h=hashlib.sha256()
 with p.open('rb') as f:
  for b in iter(lambda:f.read(1048576),b''):h.update(b)
 files.append({'path':str(p),'bytes':p.stat().st_size,'sha256':h.hexdigest()})
r="""pkgs<-c('R','Seurat','SeuratObject','ProjecTILs','STACAS','BiocNeighbors','BiocParallel','umap','uwot','UCell','scGate','jsonlite','digest','remotes','BiocManager','Matrix','pracma','pheatmap','reshape2','patchwork','dplyr','tidyr'); out<-lapply(pkgs,function(p){if(p=='R')return(data.frame(package=p,version=as.character(getRversion()),path=R.home(),RemoteSha=NA)); d<-tryCatch(packageDescription(p),error=function(e)NA);data.frame(package=p,version=if(is.list(d))d$Version else NA,path=if(is.list(d))find.package(p) else NA,RemoteSha=if(is.list(d)&&!is.null(d$RemoteSha))d$RemoteSha else NA)});write.csv(do.call(rbind,out),file='OUTPATH/environment.csv',row.names=FALSE);writeLines(capture.output(sessionInfo()),'OUTPATH/sessionInfo.txt');writeLines(.libPaths(),'OUTPATH/library_paths.txt')""".replace('OUTPATH',str(run/'preflight'))
(run/'preflight/env.R').write_text(r)
with (run/'logs/env_stdout.log').open('xb') as so,(run/'logs/env_stderr.log').open('xb') as se:
 p=subprocess.run(['/usr/local/bin/Rscript',str(run/'preflight/env.R')],stdout=so,stderr=se,timeout=80)
receipt={'hostname':socket.gethostname(),'uid':os.getuid(),'environment_exit':p.returncode,'file_hashes':files,'query_RDS_reads':0,'reference_RDS_reads':0,'free_memory':pathlib.Path('/proc/meminfo').read_text().splitlines()[:4]}
(run/'preflight/receipt.json').write_text(json.dumps(receipt))
print(json.dumps(receipt))
for p in run.rglob('*'):
 if p.is_file():print(json.dumps({'path':str(p.relative_to(run)),'text':p.read_text()}))
'''
cmd=['ssh','-vvv','-p','8061','-o','BatchMode=yes','-o','ConnectionAttempts=1','-o','ConnectTimeout=12','-o','StrictHostKeyChecking=yes','-o','UpdateHostKeys=no','t130627@biotrainee.cn','python3','-']
t=time.monotonic();rec=dict(attempt=1,start=datetime.datetime.now(datetime.timezone.utc).isoformat(),argv=cmd)
with (OUT/'stdout.jsonl').open('xb') as so,(OUT/'ssh_protocol.log').open('xb') as se:
 try:p=subprocess.run(cmd,input=probe.encode(),stdout=so,stderr=se,timeout=180);rec.update(ssh_exit=p.returncode,timeout=False)
 except subprocess.TimeoutExpired:rec.update(ssh_exit=None,timeout=True)
rec.update(elapsed=time.monotonic()-t,end=datetime.datetime.now(datetime.timezone.utc).isoformat());(OUT/'receipt.json').write_text(json.dumps(rec,indent=2))
for line in (OUT/'stdout.jsonl').read_text(encoding='utf-8').splitlines():
 x=json.loads(line)
 if 'text' in x:
  dest=OUT/'snapshot'/x['path'];dest.parent.mkdir(exist_ok=True,parents=True);dest.write_text(x['text'],encoding='utf-8')
 else:print(json.dumps(x))
print(json.dumps(rec))

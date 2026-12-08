"""MYC task transport: code only upstream, existing server inputs reused."""
from pathlib import Path
import sys,json,base64,hashlib
ROOT=Path(__file__).resolve().parents[2]
RUN=ROOT/'results/HUMAN_CD8_MYC_VALIDATION_01_v1'
REMOTE='/home/data/t130627/coronary_Tcell/atlas/results/HUMAN_CD8_MYC_VALIDATION_01_v1'
sys.path.insert(0,str(ROOT/'scripts/atlas'))
import HUMAN_GSE253903_feasibility_transport as tr
tr.RUN=RUN;tr.REMOTE=REMOTE
def request(label,payload):
 r=json.loads(tr.request(label,payload));(RUN/'receipts'/f'{label}.json').write_text(json.dumps(r,indent=2),encoding='utf-8');return r
def probe():
 p=r'''import os,json,subprocess
from pathlib import Path
base=Path('/home/data/t130627/coronary_Tcell/atlas/results')
new=base/'HUMAN_CD8_MYC_VALIDATION_01_v1'
paths=[]
for d in base.glob('*GSE246315*'):
 for f in d.rglob('*'):
  if f.is_file() and (f.suffix in ['.npz','.rds'] or f.name in ['entry_metadata.csv','features.tsv']):paths.append(dict(path=str(f),bytes=f.stat().st_size))
old=base/'HUMAN_GSE314596_A_VS_B_RNA_01_v1'
existing=[dict(path=str(f),bytes=f.stat().st_size) for f in old.glob('*.rds')]
ps=subprocess.check_output(['ps','-u',str(os.getuid()),'-o','pid=,etime=,args='],text=True)
processes=[x for x in ps.splitlines() if 'MYC_VALIDATION' in x or 'myc_validation' in x]
code=".libPaths(c('/home/data/t130627/coronary_Tcell/atlas/results/HUMAN_GSE253903_CAI41_PROGRAM_ANALYSIS_01_v1/Rlib','/home/data/t130627/R_libs',.libPaths()));cat(R.version.string,'\\n');for(p in c('Matrix','edgeR','limma','statmod','fgsea','BiocParallel','jsonlite','digest'))cat(p,if(requireNamespace(p,quietly=TRUE))as.character(packageVersion(p))else 'MISSING','\\n')"
p=subprocess.run(['/usr/local/bin/Rscript','--vanilla','-e',code],capture_output=True,text=True,timeout=35)
print(json.dumps(dict(new_exists=new.exists(),new_files=[str(f.relative_to(new)) for f in new.rglob('*') if f.is_file()] if new.exists() else [],processes=processes,existing=existing,external_inputs=paths,R_exit=p.returncode,R_stdout=p.stdout,R_stderr=p.stderr,load=os.getloadavg())))
'''
 print(json.dumps(request('ssh01_resume_probe',p),indent=2))
if __name__=='__main__':
 if sys.argv[1]=='probe':probe()

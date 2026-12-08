from pathlib import Path
import sys,json,base64,hashlib
ROOT=Path(__file__).resolve().parents[1];W=ROOT/'results/HUMAN_CD8_FULLBACKGROUND_VALIDATION_01_v1'
sys.path.insert(0,str(ROOT/'scripts/atlas'))
import HUMAN_GSE253903_feasibility_transport as t
t.RUN=W
payload=r'''
from pathlib import Path
import subprocess,os,json,hashlib
base=Path('/home/data/t130627/coronary_Tcell/atlas/results')
old=base/'HUMAN_GSE314596_FROZEN_AB_PROGRAM_01_v1/analysis01'
new=base/'HUMAN_CD8_FULLBACKGROUND_VALIDATION_01_v1'
paths=[old/'pseudobulk/P16_full_counts.csv.gz',old/'pseudobulk/P16.rds',old/'pseudobulk/P16_design.csv',old/'de/primary_filter_ledger.csv',old/'de/P16/fixed853_effects.csv',old/'inputs/gene_sets41.json',old/'inputs/core17.csv']
code=".libPaths(c('/home/data/t130627/coronary_Tcell/atlas/results/HUMAN_GSE253903_CAI41_PROGRAM_ANALYSIS_01_v1/Rlib','/home/data/t130627/R_libs',.libPaths()));cat(R.version.string,'\\n');for(p in c('edgeR','limma','statmod','fgsea','BiocParallel','jsonlite','digest'))cat(p,as.character(packageVersion(p)),find.package(p),'\\n');cat(extSoftVersion()['BLAS'],'\\n')"
e=os.environ.copy();e.update(OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1')
r=subprocess.run(['/usr/local/bin/Rscript','--vanilla','-e',code],capture_output=True,text=True,env=e,timeout=30)
ps=subprocess.check_output(['ps','-u',str(os.getuid()),'-o','pid=,etime=,args='],text=True)
print(json.dumps(dict(R_exit=r.returncode,R_stdout=r.stdout,R_stderr=r.stderr,new_task_exists=new.exists(),matching_processes=[x for x in ps.splitlines() if 'fullbackground_validation' in x.lower()],load=os.getloadavg(),mem_available=[x for x in Path('/proc/meminfo').read_text().splitlines() if x.startswith('MemAvailable')],files=[dict(path=str(p),exists=p.exists(),bytes=p.stat().st_size if p.exists() else None,sha256=hashlib.sha256(p.read_bytes()).hexdigest() if p.exists() else None) for p in paths])))
'''
if __name__=='__main__':
 raw=t.request('ssh01_original_environment_probe',payload)
 (W/'receipts/ORIGINAL_ENVIRONMENT_PROBE.json').write_text(raw,encoding='utf-8')
 print(raw)

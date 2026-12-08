"""Single writer / two isolated local R workers; no server connections."""
import os,sys,subprocess,datetime,concurrent.futures
from HUMAN_GSE253902_RNA_ADT_runtime_v1 import ROOT,RUN,RS,log,dump
os.chdir(ROOT)
env=os.environ.copy()
for k in list(env):
    if k.startswith('LC_') or k in ['LANG','LANGUAGE']:env.pop(k,None)
env.update(OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1')
def run_r(stage,*args):
    tag='_'.join([stage,*args]);out=RUN/(tag+'.stdout');err=RUN/(tag+'.stderr')
    if out.exists(): raise RuntimeError('Existing run receipt: resume explicitly; do not overwrite '+tag)
    cmd=[RS,'--vanilla','scripts/atlas/HUMAN_GSE253902_RNA_ADT_v1.R',stage,*args]
    log('R_START',stage=stage,args=args,command=cmd)
    with out.open('wb') as o,err.open('wb') as e:
        p=subprocess.Popen(cmd,stdout=o,stderr=e,env=env);dump(tag+'_pid.json',{'pid':p.pid,'stage':stage});rc=p.wait()
    log('R_EXIT',stage=stage,args=args,returncode=rc)
    print(tag,rc,flush=True)
    if rc:print(err.read_text(errors='replace'));raise RuntimeError('R failure '+tag)
if sys.argv[1]=='patients':
    with concurrent.futures.ThreadPoolExecutor(max_workers=2) as ex:list(ex.map(lambda i:run_r('patient',str(i)),range(1,7)))
else:run_r(*sys.argv[1:])

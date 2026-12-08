from pathlib import Path
import os,sys,json,subprocess,time,datetime,ctypes,hashlib
from ctypes import wintypes
ROOT=Path(__file__).resolve().parents[1];OUT=ROOT/'results/HUMAN_CD8_FULLBACKGROUND_VALIDATION_01_v1'
class PMC(ctypes.Structure):
 _fields_=[('cb',wintypes.DWORD),('PageFaultCount',wintypes.DWORD),('PeakWorkingSetSize',ctypes.c_size_t),('WorkingSetSize',ctypes.c_size_t),('QuotaPeakPagedPoolUsage',ctypes.c_size_t),('QuotaPagedPoolUsage',ctypes.c_size_t),('QuotaPeakNonPagedPoolUsage',ctypes.c_size_t),('QuotaNonPagedPoolUsage',ctypes.c_size_t),('PagefileUsage',ctypes.c_size_t),('PeakPagefileUsage',ctypes.c_size_t),('PrivateUsage',ctypes.c_size_t)]
def memory(p):
 m=PMC();m.cb=ctypes.sizeof(m)
 ok=ctypes.windll.psapi.GetProcessMemoryInfo(wintypes.HANDLE(int(p._handle)),ctypes.byref(m),m.cb)
 return int(m.WorkingSetSize) if ok else 0
def now():return datetime.datetime.now(datetime.timezone.utc).isoformat()
def main():
 stage=sys.argv[1];assert stage in ['de','gsea']
 assert json.loads((OUT/'preflight/PASS.json').read_text(encoding='utf-8'))['status']=='PASS'
 if stage=='gsea':assert all(json.loads((OUT/c/'DE_COMPLETE.json').read_text(encoding='utf-8'))['status']=='PASS' for c in ['GSE246315','GSE314596'])
 lock=OUT/'receipts'/f'{stage}_launch.json';assert not lock.exists(),'Existing launch: inspect process/receipt; never duplicate successful stage'
 env=os.environ.copy();env.update(OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1',LANG='',LC_ALL='')
 src=ROOT/'scripts/fullbackground_validation01.R'
 lock.write_text(json.dumps(dict(stage=stage,start=now(),script_sha256=hashlib.sha256(src.read_bytes()).hexdigest(),workers=2,threads_per_worker=1,memory_budget_bytes=4*1024**3)),encoding='utf-8')
 jobs=[]
 for c in ['GSE246315','GSE314596']:
  stdout=(OUT/'logs'/f'{c}_{stage}.stdout.txt').open('xb');stderr=(OUT/'logs'/f'{c}_{stage}.stderr.txt').open('xb')
  p=subprocess.Popen(['C:/Program Files/R/R-4.6.1/bin/Rscript.exe','--vanilla',str(src),str(OUT),stage,c],env=env,stdout=stdout,stderr=stderr)
  jobs.append(dict(cohort=c,p=p,stdout=stdout,stderr=stderr,peak_RSS=0))
 print('STARTED',stage,[(j['cohort'],j['p'].pid) for j in jobs],flush=True)
 peak_total=0
 while any(j['p'].poll() is None for j in jobs):
  sizes=[memory(j['p']) if j['p'].poll() is None else 0 for j in jobs]
  peak_total=max(peak_total,sum(sizes))
  for j,s in zip(jobs,sizes):j['peak_RSS']=max(j['peak_RSS'],s)
  if sum(sizes)>4*1024**3:
   for j in jobs:
    if j['p'].poll() is None:j['p'].terminate()
   raise RuntimeError('Resource budget exceeded; inspect saved stages before recovery')
  time.sleep(.2)
 result=[]
 for j in jobs:
  j['stdout'].close();j['stderr'].close()
  r=dict(cohort=j['cohort'],stage=stage,pid=j['p'].pid,exit_code=j['p'].returncode,peak_RSS_bytes=j['peak_RSS']);result.append(r)
  print(json.dumps(r),flush=True)
  if r['exit_code']:
   print((OUT/'logs'/f"{j['cohort']}_{stage}.stderr.txt").read_text(errors='replace')[-2000:],flush=True)
 (OUT/'receipts'/f'{stage}_processes.json').write_text(json.dumps(dict(end=now(),peak_total_RSS_bytes=peak_total,processes=result),indent=2),encoding='utf-8')
 assert all(r['exit_code']==0 for r in result),'Stage failed; do not proceed or blindly refit'
if __name__=='__main__':main()

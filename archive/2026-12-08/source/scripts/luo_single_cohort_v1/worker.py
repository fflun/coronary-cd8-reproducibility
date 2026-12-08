from pathlib import Path
import subprocess,os,json,time,resource,concurrent.futures
d=Path.cwd(); cfg=json.loads((d/'config.json').read_text()); cpus=sorted(os.sched_getaffinity(0))[:8]
assert len(cpus)==8
def run(name,args,slot=0):
 env=os.environ.copy();env.update(OPENBLAS_NUM_THREADS='4',MKL_NUM_THREADS='4',OMP_NUM_THREADS='4',NUMBA_NUM_THREADS='1')
 cores=cpus[slot*4:slot*4+4]
 def limits():
  resource.setrlimit(resource.RLIMIT_AS,(24*1024**3,24*1024**3));os.sched_setaffinity(0,cores)
 start=time.time()
 with open(name+'.log','x') as log:
  p=subprocess.Popen(['/usr/local/bin/Rscript','runner.R',*args],env=env,stdout=log,stderr=subprocess.STDOUT,preexec_fn=limits)
  (d/(name+'_pid.json')).write_text(json.dumps(dict(pid=p.pid,start=start)))
  rc=p.wait()
 (d/(name+'_exit.json')).write_text(json.dumps(dict(rc=rc,seconds=time.time()-start,CPU=cores,GiB=24)))
 return rc
if run('preflight',['preflight',str(d)]):raise SystemExit('preflight failed; real input not read')
if run('extract',['extract',str(d)]):raise SystemExit('extract failed')
for layer in ['TNK','CD8']:
 with concurrent.futures.ThreadPoolExecutor(max_workers=2) as ex:
  fs=[ex.submit(run,layer+'_'+a,['fit',str(d),layer,a],i) for i,a in enumerate(['human','mouse'])]
  rc=[f.result() for f in fs]
 if any(rc):raise SystemExit('fit failed; no automatic restart')
(d/'worker_finished.json').write_text(json.dumps(dict(complete=True,time=time.time())))

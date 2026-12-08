"""Detached single R pipeline with aggregate child RSS guard and actual exit receipt."""
from pathlib import Path
import os,sys,time,json,subprocess,signal,datetime,traceback
RUN=Path(sys.argv[1]);LOG=RUN/'env_ir2/resume01/version01/logs'
def now():return datetime.datetime.now(datetime.timezone.utc).isoformat()
def save(n,x):
 with (LOG/n).open('x') as f:json.dump(x,f,indent=2)
env=os.environ.copy();env.update({k:'1' for k in ['OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS']});env['MAKEFLAGS']='-j1'
with (LOG/'pipeline_stdout.log').open('xb') as so,(LOG/'pipeline_stderr.log').open('xb') as se:
 p=subprocess.Popen(['/usr/local/bin/Rscript',str(RUN/'env_ir2/resume01/version01/scripts/driver.R'),str(RUN)],stdout=so,stderr=se,env=env,start_new_session=True)
 save('pipeline_start.json',dict(pid=p.pid,supervisor_pid=os.getpid(),utc=now(),threads=1,max_tree_RSS=16*1024**3))
 peak=0;violation=False
 with (LOG/'resource_samples.jsonl').open('x') as log:
  while p.poll() is None:
   tree=[]
   for d in Path('/proc').iterdir():
    if not d.name.isdigit():continue
    try:
     if d.stat().st_uid!=os.getuid():continue
     st=(d/'stat').read_text().split(') ')[1].split()
     if int(st[2])!=p.pid:continue
     status=(d/'status').read_text().splitlines();rss=next((int(x.split()[1])*1024 for x in status if x.startswith('VmRSS:')),0)
     tree.append(dict(pid=int(d.name),rss=rss,cpu_ticks=int(st[11])+int(st[12])))
    except (FileNotFoundError,ProcessLookupError,PermissionError):pass
   total=sum(x['rss'] for x in tree);peak=max(total,peak);log.write(json.dumps(dict(utc=now(),rss=total,processes=tree))+'\n');log.flush()
   if total>16*1024**3:violation=True;os.killpg(p.pid,signal.SIGTERM);break
   time.sleep(5)
  rc=p.wait()
 save('pipeline_exit.json',dict(pid=p.pid,exit=rc,utc=now(),peak_tree_RSS=peak,resource_violation=violation,actual_exit_observed=True))

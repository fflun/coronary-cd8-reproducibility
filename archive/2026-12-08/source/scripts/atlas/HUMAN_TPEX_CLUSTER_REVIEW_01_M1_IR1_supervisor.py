import os,sys,json,time,subprocess,datetime,resource,hashlib
from pathlib import Path
def now():return datetime.datetime.now(datetime.timezone.utc).isoformat()
def save(p,x):
 with Path(p).open('x',encoding='utf-8') as f:json.dump(x,f,indent=2)
def sourcehash():
 p=Path('/home/data/t130627/coronary_Tcell/atlas/objects/atlas_CD8_only_provisional_v1.rds');out={'path':str(p),'bytes':p.stat().st_size,'time':now()}
 for alg in ['md5','sha256']:
  h=hashlib.new(alg)
  with p.open('rb') as f:
   for b in iter(lambda:f.read(1048576),b''):h.update(b)
  out[alg]=h.hexdigest()
 return out
def sample(pid):
 try:
  stat=Path(f'/proc/{pid}/status').read_text();rss=next((int(x.split()[1])*1024 for x in stat.splitlines() if x.startswith('VmRSS:')),0)
  ticks=Path(f'/proc/{pid}/stat').read_text().split();cpu=(int(ticks[13])+int(ticks[14]))/os.sysconf('SC_CLK_TCK')
  children=Path(f'/proc/{pid}/task/{pid}/children').read_text().split()
  return [dict(pid=pid,rss=rss,cpu_seconds=cpu)]+[r for x in children for r in sample(int(x))]
 except (FileNotFoundError,ProcessLookupError):return []
phase=sys.argv[1];assert phase in ('I0','I1')
root=Path(__file__).resolve().parent;work=root/phase;work.mkdir(exist_ok=False);os.chdir(work)
for k in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS'):os.environ[k]='1'
if phase=='I1':
 pre=sourcehash();save('source_pre.json',pre)
 assert pre['bytes']==212601105 and pre['md5']=='43e1d7f3fd37b75de44a2062cea99570' and pre['sha256']=='52cf5371482f82c5d12d9af7dd782252395f3ef00e100611893b40808a134634'
with open('stdout.log','xb') as out,open('stderr.log','xb') as err:
 p=subprocess.Popen(['/usr/local/bin/Rscript','../preflight.R' if phase=='I0' else '../reader.R'],stdout=out,stderr=err)
 save('start_receipt.json',dict(time=now(),pid=p.pid,supervisor_pid=os.getpid(),phase=phase,worker_count=1,internal_threads=1))
 samples=[];stopped=False
 while p.poll() is None:
  procs=sample(os.getpid());row=dict(time=now(),processes=procs,tree_rss=sum(x['rss'] for x in procs));samples.append(row)
  if row['tree_rss']>8*1024**3:p.terminate();stopped=True
  time.sleep(.5)
 ex=p.wait()
save('resource_samples.json',samples)
if phase=='I1':save('source_post.json',sourcehash())
save('exit_receipt.json',dict(time=now(),pid=p.pid,exit_code=ex,resource_stop=stopped,tree_peak=max((x['tree_rss'] for x in samples),default=0),child_os_peak_rss=resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss*1024))

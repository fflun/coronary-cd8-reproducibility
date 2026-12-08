"""Remote single-reader supervisor; writes only the exclusive run02 evidence root."""
from pathlib import Path
import subprocess, os, json, time, datetime, hashlib, signal
ROOT=Path('/home/data/t130627/coronary_Tcell/atlas')
RUN=ROOT/'results/HUMAN_ADT_EXACT127_INPUT_01_v1/run02'
SRC=Path('/home/data/t130627/coronary_Tcell/GSE314596_CD8_purified.rds')
def now():return datetime.datetime.now(datetime.timezone.utc).isoformat()
def save(n,x):
 with (RUN/'logs'/n).open('x') as f:json.dump(x,f,indent=2)
def main():
 lock=json.loads((RUN/'inputs/implementation_lock.json').read_text())
 for a in lock:
  p=RUN/a['remote'];assert p.stat().st_size==a['bytes'] and hashlib.sha256(p.read_bytes()).hexdigest()==a['sha256']
 env=dict(os.environ,OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1',NUMEXPR_NUM_THREADS='1')
 with (RUN/'logs/R_stdout.log').open('xb') as so,(RUN/'logs/R_stderr.log').open('xb') as se:
  p=subprocess.Popen(['/usr/local/bin/Rscript',str(RUN/'inputs/extract_v1.R')],cwd=ROOT,env=env,stdin=subprocess.DEVNULL,stdout=so,stderr=se,start_new_session=True)
  save('launch_receipt.json',dict(pid=p.pid,supervisor_pid=os.getpid(),utc=now(),argv=['/usr/local/bin/Rscript',str(RUN/'inputs/extract_v1.R')],workers=1,threads=1,budget_bytes=8*1024**3))
  peak=0;trace=[];budget_breached=False
  while p.poll() is None:
   try:
    status=Path(f'/proc/{p.pid}/status').read_text();rss=int(next(x.split()[1] for x in status.splitlines() if x.startswith('VmRSS:')))*1024
    peak=max(peak,rss);trace.append(dict(utc=now(),pid=p.pid,rss_bytes=rss))
    if rss>8*1024**3:budget_breached=True;os.killpg(p.pid,signal.SIGTERM)
   except FileNotFoundError:pass
   time.sleep(1)
  save('resource_trace.json',trace)
  save('exit_receipt.json',dict(pid=p.pid,exit_code=p.returncode,utc=now(),peak_sampled_rss_bytes=peak,budget_breached=budget_breached))
 a=SRC.stat();md5=hashlib.md5();sha=hashlib.sha256()
 with SRC.open('rb') as f:
  for b in iter(lambda:f.read(8*1024**2),b''):md5.update(b);sha.update(b)
 save('source_live_post.json',dict(path=str(SRC),bytes=a.st_size,mtime_ns=a.st_mtime_ns,mtime_epoch=a.st_mtime,md5=md5.hexdigest(),sha256=sha.hexdigest(),utc=now()))
 files=[]
 for path in sorted(RUN.rglob('*')):
  if path.is_file() and path.name not in ('supervisor_stdout.log','supervisor_stderr.log'):
   files.append(dict(path=str(path.relative_to(RUN)),bytes=path.stat().st_size,sha256=hashlib.sha256(path.read_bytes()).hexdigest()))
 save('remote_manifest.json',files)
 save('supervisor_done.json',dict(status='COMPLETED' if p.returncode==0 else 'RETURN',utc=now(),exit_code=p.returncode))
if __name__=='__main__':main()

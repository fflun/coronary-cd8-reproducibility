"""Single isolated reference reader, official-source download, no project RDS."""
import os,json,sys,time,hashlib,urllib.request,subprocess,datetime,traceback
from pathlib import Path
BASE=Path('/home/data/t130627/coronary_Tcell/atlas')
RUN=BASE/'results/HUMAN_CD8_STATE_REFERENCE_01_v1/run01'
OUT=RUN/'B'; CACHE=BASE/'data/references/HUMAN_CD8_STATE_REFERENCE_01_v1/R1'
def now(): return datetime.datetime.now(datetime.timezone.utc).isoformat()
def save(p,x):
 with p.open('x',encoding='utf-8') as f: json.dump(x,f,indent=2)
def hashes(p):
 h=hashlib.sha256();m=hashlib.md5()
 with p.open('rb') as f:
  for b in iter(lambda:f.read(1048576),b''): h.update(b);m.update(b)
 return dict(bytes=p.stat().st_size,sha256=h.hexdigest(),md5=m.hexdigest())
def rrun(mode,path=None):
 out=OUT/mode;out.mkdir()
 env=os.environ.copy();env.update({k:'1' for k in ['OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS']})
 cmd=['/usr/local/bin/Rscript',str(RUN/'scripts/inspect.R'),mode,str(out)]+([str(path)] if path else [])
 with (out/'stdout.log').open('xb') as so,(out/'stderr.log').open('xb') as se:
  p=subprocess.Popen(cmd,stdout=so,stderr=se,env=env)
  save(out/'process_start.json',dict(pid=p.pid,start=now(),cmd=cmd,threads=1))
  peak=0
  while p.poll() is None:
   try:
    stat=Path('/proc',str(p.pid),'status').read_text();rss=next((int(x.split()[1])*1024 for x in stat.splitlines() if x.startswith('VmRSS:')),0);peak=max(peak,rss)
    if rss>8*1024**3: p.terminate();raise RuntimeError('8GiB RSS guard exceeded')
   except FileNotFoundError: pass
   time.sleep(1)
  save(out/'process_exit.json',dict(pid=p.pid,exit=p.returncode,end=now(),sampled_peak_rss=peak,guard='reader RSS 8GiB; parent negligible; no nested workers'))
  if p.returncode: raise RuntimeError(mode+' R inspector failed; do not retry body')
def main():
 OUT.mkdir();CACHE.mkdir(parents=True,exist_ok=True)
 save(OUT/'supervisor_start.json',dict(pid=os.getpid(),start=now(),script=hashes(Path(__file__))))
 rrun('toy')
 url='https://api.figshare.com/v2/articles/23608308/versions/1'
 with urllib.request.urlopen(url,timeout=60) as r: meta=json.load(r)
 save(OUT/'official_metadata_live.json',meta)
 file=next(x for x in meta['files'] if x['id']==41414556)
 assert meta['version']==1 and file['size']==257797783 and file['computed_md5']=='524d9a554241f18ad3bb976c88c6a179'
 assert meta['license']['name']=='CC BY 4.0'
 final=CACHE/'CD8T_human_ref_v1.rds';assert not final.exists(),'Unexpected existing cache; STOP for audit'
 for attempt in range(1,4):
  partial=CACHE/('CD8T_human_ref_v1.rds.attempt%d.partial'%attempt);receipt=dict(attempt=attempt,start=now(),official_url='https://ndownloader.figshare.com/files/41414556')
  try:
   with urllib.request.urlopen(receipt['official_url'],timeout=90) as r,partial.open('xb') as f:
    receipt['redirect_url']=r.geturl()
    while True:
     b=r.read(1048576)
     if not b:break
     f.write(b)
   receipt.update(hashes(partial));receipt['end']=now()
   if receipt['bytes']!=257797783 or receipt['md5']!='524d9a554241f18ad3bb976c88c6a179':
    receipt['status']='HASH_OR_SIZE_CONFLICT';save(OUT/('download_attempt%d.json'%attempt),receipt);raise AssertionError('Official body hash/size conflict')
   partial.rename(final);receipt['status']='VERIFIED';receipt['path']=str(final);save(OUT/('download_attempt%d.json'%attempt),receipt);break
  except AssertionError:raise
  except Exception as e:
   receipt.update(status='NETWORK_FAILURE',error=repr(e),end=now());save(OUT/('download_attempt%d.json'%attempt),receipt)
   if attempt==3:raise
   time.sleep(10)
 pre=hashes(final);save(OUT/'reference_pre.json',pre)
 rrun('body',final)
 post=hashes(final);save(OUT/'reference_post.json',post);assert pre==post
 save(OUT/'sealed.json',dict(status='REFERENCE_BODY_AUDIT_COMPLETE',end=now(),reference_reads=1,project_reads=0,pre_post_equal=True))
if __name__=='__main__':
 try:main()
 except Exception as e:
  OUT.mkdir(exist_ok=True);save(OUT/'supervisor_error.json',dict(error=repr(e),traceback=traceback.format_exc(),end=now()));sys.exit(1)

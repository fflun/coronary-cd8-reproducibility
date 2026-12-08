"""Resume original feasibility task from a user-supplied official archive; preserve prior run."""
import csv,gzip,hashlib,io,json,os,shutil,subprocess,sys,tarfile,time
from pathlib import Path
import HUMAN_GSE253903_feasibility_transport as t

BASE=t.RUN;RUN=BASE/'resume01';t.RUN=RUN
ARCHIVE=Path('C:/Users/CYZ20/Downloads/GSE253903_RAW.tar')
EXPECTED_BYTES=415416320
REMOTE=t.REMOTE

def prepare():
 RUN.mkdir(exist_ok=False)
 assert ARCHIVE.is_file() and ARCHIVE.stat().st_size==EXPECTED_BYTES
 start=t.now();archive_sha=t.sha(ARCHIVE)
 frozen=json.loads((BASE/'method_input_lock_before_expression.json').read_text())
 assert t.sha(t.ROOT/'reports/tasks/HUMAN-GSE253903-INPUT-CD8-FEASIBILITY-01_method_lock_v1.md')==frozen['method_lock_sha256']
 assert all(t.sha(t.ROOT/r['path'])==r['sha256'] for r in frozen['codes'])
 for name in ['PROJECT_CURRENT.md','STATUS.md','AGENTS.md']:
  shutil.copy2(t.ROOT/name,RUN/(name+'.resume_start_snapshot'))
 design=list(csv.DictReader((BASE/'remote/prepare/sample_design.csv').open()))
 expected={f for row in design for f in row['files'].split(';')}
 small={r['file']:r for r in json.loads((BASE/'remote/small_inputs/small_input_manifest.json').read_text())}
 rows=[]
 with tarfile.open(ARCHIVE,'r:') as tf:
  members=tf.getmembers();assert len(members)==len(expected)==36
  assert {m.name for m in members}==expected and all(m.isfile() and '/' not in m.name and '\\' not in m.name for m in members)
  for m in members:
   stream=tf.extractfile(m);h=hashlib.sha256();b=stream.read();h.update(b)
   assert len(b)==m.size
   with gzip.GzipFile(fileobj=io.BytesIO(b)) as g:
    while g.read(1024*1024):pass
   row=dict(file=m.name,bytes=m.size,sha256=h.hexdigest(),gzip_integrity=True)
   if m.name in small:assert row['sha256']==small[m.name]['sha256'];row['prior_small_hash_match']=True
   rows.append(row)
 receipt=dict(status='LOCAL_ARCHIVE_INTEGRITY_PASS',start=start,end=t.now(),source=str(ARCHIVE),bytes=EXPECTED_BYTES,sha256=archive_sha,n_members=36,matched_prior_small_files=24,members=rows,publisher_sha256='NOT_PUBLISHED_IN_CURRENT_EVIDENCE',count_values_read=False)
 t.save(RUN/'archive_local_receipt.json',receipt);t.log('LOCAL_ARCHIVE_VERIFIED',sha256=archive_sha,n_members=36,prior_small_matches=24)
 p='rootpath='+repr(REMOTE)+'\n'+r'''
import os,json,subprocess,hashlib
from pathlib import Path
root=Path(rootpath)
old_env=json.loads((root/'environment_resume/receipt.json').read_text());assert old_env['status']=='ENVIRONMENT_PASS'
alive=[]
for x in root.glob('*/pid.json'):
 pid=json.loads(x.read_text())['pid'];q=Path('/proc')/str(pid)/'cmdline'
 if q.exists() and str(x.parent).encode() in q.read_bytes():alive.append(dict(pid=pid,phase=x.parent.name))
assert not alive,'Existing task process: no duplicate launch'
py=subprocess.run([old_env['python'],'-c','import scrublet,numpy,scipy;from importlib.metadata import version;print(version("scrublet"),numpy.__version__,scipy.__version__)'],capture_output=True,text=True,timeout=20)
r=subprocess.run(['/usr/local/bin/Rscript','-e','stopifnot(as.character(packageVersion("Seurat"))=="5.5.1",as.character(packageVersion("SeuratObject"))=="5.4.0");cat(as.character(getRversion()),"Seurat/SeuratObject versions unchanged")'],capture_output=True,text=True,timeout=20)
assert py.returncode==0 and r.returncode==0
assert not (root/'input/GSE253903_RAW.tar.manual_attempt1.uploading').exists()
print(json.dumps(dict(host=os.uname().nodename,alive=alive,python=py.stdout,R=r.stdout,load=os.getloadavg(),memory=Path('/proc/meminfo').read_text(),environment_reused=True,prior_toy_rerun=False)))
'''
 response=json.loads(t.request('ssh29_resume_preflight',p));t.save(RUN/'resume_preflight.json',response);print(json.dumps(response,indent=2))

def upload():
 r=json.loads((RUN/'archive_local_receipt.json').read_text());assert t.sha(ARCHIVE)==r['sha256']
 assert not (RUN/'CONNECTION_STOP.json').exists()
 for attempt in [1,2]:
  dest=REMOTE+f'/input/GSE253903_RAW.tar.manual_attempt{attempt}.uploading'
  cmd=['scp','-v','-P','8061','-o','BatchMode=yes','-o','ConnectionAttempts=1','-o','ConnectTimeout=15','-o','StrictHostKeyChecking=yes','-o','UpdateHostKeys=no',str(ARCHIVE),'t130627@biotrainee.cn:'+dest]
  d=RUN/f'upload_attempt{attempt}';d.mkdir(exist_ok=False);start=t.now();timedout=False
  with (d/'stdout.log').open('xb') as out,(d/'stderr.log').open('xb') as err:
   p=subprocess.Popen(cmd,stdout=out,stderr=err);t.save(d/'pid.json',dict(pid=p.pid,argv=cmd));beg=time.monotonic()
   while p.poll() is None:
    if time.monotonic()-beg>1800:p.terminate();timedout=True;break
    time.sleep(10)
    print(json.dumps(dict(event='UPLOAD_PROGRESS',seconds=round(time.monotonic()-beg),pid=p.pid)),flush=True)
   rc=p.wait()
  result=dict(start=start,end=t.now(),destination=dest,exit=rc,timeout=timedout,bytes_expected=EXPECTED_BYTES,source_sha256=r['sha256'])
  t.save(d/'receipt.json',result);t.log('UPLOAD_END',**result)
  if rc==0:t.save(RUN/'upload_success.json',result);return
  error=(d/'stderr.log').read_text(errors='replace');hard=any(x in error for x in ['Permission denied','Host key verification failed','REMOTE HOST IDENTIFICATION HAS CHANGED'])
  if hard or attempt==2:t.save(RUN/'CONNECTION_STOP.json',result);raise RuntimeError('Transfer stopped; user check required')
  t.log('RETRY_WAIT',seconds=60);time.sleep(60)

def status(phase,label,collect=False):t.status(phase,label,collect)
if __name__=='__main__':
 a=sys.argv[1:]
 if a[0]=='prepare':prepare()
 elif a[0]=='upload':upload()
 elif a[0]=='phase':t.phase(*a[1:])
 elif a[0]=='status':status(a[1],a[2],len(a)>3 and a[3]=='collect')

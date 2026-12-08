import os,sys,time,json,subprocess,resource,hashlib,datetime
from pathlib import Path
def now():return datetime.datetime.now(datetime.timezone.utc).isoformat()
def save(p,o):
    with open(p,'x',encoding='utf-8') as f:json.dump(o,f,indent=2)
def rss(pid):
    try:return int(next(x.split()[1] for x in Path(f'/proc/{pid}/status').read_text().splitlines() if x.startswith('VmRSS:')))*1024
    except (FileNotFoundError,StopIteration,ProcessLookupError):return 0
for k in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS'):os.environ[k]='1'
with open('reader_stdout.log','xb') as out,open('reader_stderr.log','xb') as err:
    p=subprocess.Popen(['/usr/local/bin/Rscript','reader.R'],stdout=out,stderr=err)
    save('reader_start_receipt.json',dict(pid=p.pid,supervisor_pid=os.getpid(),start=now(),readRDS_limit=1,worker_count=1,internal_threads=1))
    samples=[];stopped=False
    while p.poll() is None:
        row=dict(utc=now(),reader_rss=rss(p.pid),supervisor_rss=rss(os.getpid()))
        row['tree_rss']=row['reader_rss']+row['supervisor_rss'];samples.append(row)
        if row['tree_rss']>8*1024**3:p.terminate();stopped=True
        time.sleep(.5)
    ex=p.wait()
save('resource_samples.json',samples)
source=Path('/home/data/t130627/coronary_Tcell/atlas/objects/atlas_CD8_only_provisional_v1.rds')
hashes={}
for a in ['md5','sha256']:
    h=hashlib.new(a)
    with source.open('rb') as f:
        for b in iter(lambda:f.read(1048576),b''):h.update(b)
    hashes[a]=h.hexdigest()
save('RDS_post.json',dict(path=str(source),bytes=source.stat().st_size,**hashes))
save('reader_exit_receipt.json',dict(pid=p.pid,exit_code=ex,end=now(),resource_stop=stopped,sampled_tree_peak=max((s['tree_rss'] for s in samples),default=0),reader_os_peak_rss=resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss*1024))

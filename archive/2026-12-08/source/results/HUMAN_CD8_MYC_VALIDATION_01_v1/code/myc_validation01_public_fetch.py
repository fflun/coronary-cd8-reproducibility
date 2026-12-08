"""Bounded downloads of explicitly configured public resources; no private data uploads."""
from pathlib import Path
import sys,json,urllib.request,urllib.error,time,hashlib
from datetime import datetime,timezone
ROOT=Path(__file__).resolve().parents[2];R=ROOT/'results/HUMAN_CD8_MYC_VALIDATION_01_v1'
def now():return datetime.now(timezone.utc).isoformat()
def run():
 jobs=json.loads(Path(sys.argv[1]).read_text(encoding='utf-8'))
 for job in jobs:
  dest=R/'sources'/job['name'];log=R/'logs'/(job['name']+'.download.jsonl')
  if dest.exists():print('CACHED',job['name'],flush=True);continue
  if log.exists():raise RuntimeError('Prior attempt exists: inspect bounded log before any retry '+str(log))
  for attempt in [1,2]:
   start=now();rec=dict(start=start,url=job['url'],attempt=attempt,target=job['name'])
   try:
    req=urllib.request.Request(job['url'],headers={'User-Agent':'Research-data-retrieval/1.0','Accept':'*/*'})
    with urllib.request.urlopen(req,timeout=30) as response:
     data=response.read(35*1024*1024+1);rec.update(status=response.status,content_type=response.headers.get('Content-Type'),final_url=response.url)
    assert len(data)<=35*1024*1024,'Public file exceeds 35 MiB budget; stop'
    if b'recaptcha' in data[:10000].lower() or b'client challenge' in data[:10000].lower():raise RuntimeError('Challenge page; no automated bypass')
    dest.write_bytes(data);rec.update(end=now(),ok=True,bytes=len(data),sha256=hashlib.sha256(data).hexdigest())
    with log.open('a',encoding='utf-8') as f:f.write(json.dumps(rec)+'\n')
    print('PASS',job['name'],len(data),flush=True);break
   except Exception as e:
    rec.update(end=now(),ok=False,error=repr(e))
    with log.open('a',encoding='utf-8') as f:f.write(json.dumps(rec)+'\n')
    print('FAIL',job['name'],attempt,repr(e),flush=True)
    hard=isinstance(e,urllib.error.HTTPError) and e.code in [400,401,403,404,410,422]
    if hard or isinstance(e,(RuntimeError,AssertionError)) or attempt==2:break
    print('RETRY_AFTER_60_SECONDS',job['name'],flush=True);time.sleep(60)
if __name__=='__main__':run()

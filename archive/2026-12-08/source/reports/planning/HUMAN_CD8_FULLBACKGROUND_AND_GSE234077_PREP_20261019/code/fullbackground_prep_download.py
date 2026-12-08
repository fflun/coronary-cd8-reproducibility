"""Public processed GEO archive only; bounded download with persistent attempt log."""
from pathlib import Path
import urllib.request, urllib.error, json, hashlib, time, datetime, sys
ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT/'reports/planning/HUMAN_CD8_FULLBACKGROUND_AND_GSE234077_PREP_20261019'
URL = 'https://ftp.ncbi.nlm.nih.gov/geo/series/GSE234nnn/GSE234077/suppl/GSE234077_RAW.tar'
EXPECTED = 468531200
def now(): return datetime.datetime.now(datetime.timezone.utc).isoformat()
def log(d):
    with (OUT/'logs/download.jsonl').open('a',encoding='utf-8') as f: f.write(json.dumps(d)+'\n')
def sha(p):
    h=hashlib.sha256()
    with p.open('rb') as f:
        for b in iter(lambda:f.read(8*1024*1024),b''):h.update(b)
    return h.hexdigest()
def main():
    dst=OUT/'data/GSE234077_RAW.tar'; part=dst.with_suffix('.tar.partial')
    if dst.exists():
        assert dst.stat().st_size==EXPECTED
        print('EXISTING_COMPLETE',dst,sha(dst),flush=True);return
    previous=[]
    lp=OUT/'logs/download.jsonl'
    if lp.exists():previous=[json.loads(l) for l in lp.read_text().splitlines()]
    failures=sum(x.get('status')=='FAILED' for x in previous)
    if failures:
        last=[x for x in previous if x.get('status')=='FAILED'][-1]
        if not ('--resume-after-local-sandbox-denial' in sys.argv and failures==1 and 'PermissionError' in last.get('error','')):
            raise RuntimeError('Prior failed attempt exists; explicit recovery must be assessed before rerunning')
        log(dict(event='LOCAL_SANDBOX_PERMISSION_RECOVERY',time=now(),reason='Socket denied before public HTTP connection; no server retry consumed'))
    for attempt in (1,2):
        started=now(); offset=part.stat().st_size if part.exists() else 0
        log(dict(event='START',start=started,url=URL,attempt=attempt,offset=offset,protocol='HTTPS',timeout_seconds=60))
        try:
            req=urllib.request.Request(URL,headers={'Range':f'bytes={offset}-'} if offset else {})
            with urllib.request.urlopen(req,timeout=60) as r:
                if offset:
                    assert r.status==206 and r.headers.get('Content-Range','').startswith(f'bytes {offset}-'), 'Server did not honor resume; partial retained'
                total=offset+int(r.headers['Content-Length']) if r.headers.get('Content-Length') else None
                assert total in (EXPECTED,None), (total,EXPECTED)
                log(dict(event='HEADERS',attempt=attempt,http_status=r.status,content_length=r.headers.get('Content-Length'),etag=r.headers.get('ETag'),last_modified=r.headers.get('Last-Modified')))
                with part.open('ab' if offset else 'wb') as f:
                    last=time.monotonic()
                    while True:
                        b=r.read(1024*1024)
                        if not b:break
                        f.write(b)
                        if time.monotonic()-last>15:
                            print('DOWNLOADED',f.tell(),EXPECTED,flush=True);last=time.monotonic()
            assert part.stat().st_size==EXPECTED,(part.stat().st_size,EXPECTED)
            digest=sha(part);part.rename(dst)
            receipt=dict(status='COMPLETE',start=started,end=now(),url=URL,bytes=EXPECTED,sha256=digest,publisher_sha256_available=False,attempt=attempt)
            (OUT/'evidence/download_receipt.json').write_text(json.dumps(receipt,indent=2),encoding='utf-8');log(receipt)
            print(json.dumps(receipt),flush=True);return
        except Exception as e:
            log(dict(status='FAILED',start=started,end=now(),url=URL,attempt=attempt,error=repr(e),partial_bytes=part.stat().st_size if part.exists() else 0))
            print('DOWNLOAD_FAILURE',attempt,repr(e),flush=True)
            if isinstance(e,(AssertionError,urllib.error.HTTPError,PermissionError)) or isinstance(getattr(e,'reason',None),PermissionError) or attempt==2:raise
            print('WAIT_60_SECONDS_THEN_SINGLE_RETRY',flush=True);time.sleep(60)
if __name__=='__main__':main()

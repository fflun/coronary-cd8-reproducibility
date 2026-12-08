"""Official per-GSM triples transport, max four independent downloads; no expression analysis."""
import concurrent.futures,csv,gzip,hashlib,json,sys,time,urllib.request
from pathlib import Path
ROOT=Path(sys.argv[1]);OUT=Path.cwd();DEST=ROOT/'input/GSE253903';DEST.mkdir(exist_ok=True)
rows=list(csv.DictReader((ROOT/'prepare/sample_design.csv').open()))
def download(url):
 url=url.replace('ftp://','https://',1);p=DEST/url.rsplit('/',1)[-1];r=dict(url=url,file=p.name,start=time.time(),max_seconds=600)
 try:
  assert not p.exists(),'Existing source requires explicit reuse validation'
  with urllib.request.urlopen(url,timeout=30) as resp,p.open('xb') as f:
   r['http']=resp.status;r['content_length']=resp.headers.get('Content-Length');h=hashlib.sha256()
   while True:
    b=resp.read(65536)
    if not b:break
    f.write(b);h.update(b)
    if time.time()-r['start']>600:raise TimeoutError('600-second bounded download exceeded; partial preserved')
  r['bytes']=p.stat().st_size
  if r['content_length']:assert r['bytes']==int(r['content_length'])
  with gzip.open(p,'rb') as f:
   while f.read(1024*1024):pass
  r.update(ok=True,sha256=h.hexdigest(),gzip_integrity=True)
 except Exception as e:r.update(ok=False,error=str(e),partial_bytes=p.stat().st_size if p.exists() else 0)
 r['end']=time.time();(OUT/(p.name+'.receipt.json')).write_text(json.dumps(r,indent=2));print(json.dumps(r),flush=True);return r
if __name__=='__main__':
 urls=[u for r in rows for u in r['file_urls'].split(';')]
 with concurrent.futures.ThreadPoolExecutor(max_workers=4) as ex:results=list(ex.map(download,urls))
 (OUT/'input_manifest.json').write_text(json.dumps(results,indent=2));passed=sum(r['ok'] for r in results)
 (OUT/'receipt.json').write_text(json.dumps(dict(status='TRIPLES_INTEGRITY_PASS' if passed==36 else 'PARTIAL_INPUT_DOWNLOAD',n_complete=passed,n_required=36,workers=4,expression_read=False),indent=2))
 assert passed==36,'Incomplete downloads; stop before expression'

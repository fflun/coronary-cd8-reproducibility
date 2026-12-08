"""Complete task-private source dependency bundle using existing official index caches."""
from pathlib import Path
import gzip,json,hashlib,urllib.request,urllib.error,time
from datetime import datetime,timezone
ROOT=Path(__file__).resolve().parents[2];OUT=ROOT/'results/HUMAN_GSE253903_CAI41_PROGRAM_ANALYSIS_01_v1';SRC=OUT/'resources'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def log(**x):
 with (OUT/'preparation.jsonl').open('a',encoding='utf8') as f:f.write(json.dumps(dict(utc=datetime.now(timezone.utc).isoformat(),**x))+'\n')
assert not (OUT/'FASTMATCH_DOWNLOAD_STOP.json').exists()
paths={'fgsea':ROOT/'results/HUMAN_CD8_REFERENCE_MAP_01_v1/run01/env_ir1/sources/Bioc3.22_PACKAGES.gz','fastmatch':ROOT/'results/HUMAN_CD8_REFERENCE_MAP_01_v1/run01/env_ir1/sources/CRAN_PACKAGES.gz'}
records=[]
for package,index in paths.items():
 block=next(x for x in gzip.decompress(index.read_bytes()).decode().split('\n\n') if x.startswith('Package: '+package+'\n'))
 fields=dict(x.split(': ',1) for x in block.splitlines() if ': ' in x and not x.startswith(' '))
 name=package+'_'+fields['Version']+'.tar.gz';p=SRC/name
 if not p.exists():
  assert package=='fastmatch';url='https://cran.r-project.org/src/contrib/'+name
  for a in [1,2]:
   log(event='fastmatch_download_start',url=url,attempt=a)
   try:
    with urllib.request.urlopen(url,timeout=45) as r:b=r.read(2*1024*1024)
    assert hashlib.md5(b).hexdigest()==fields['MD5sum'],'source MD5 conflict'
    p.write_bytes(b);log(event='fastmatch_download_success',url=url,bytes=len(b),sha256=sha(p));break
   except Exception as e:
    log(event='fastmatch_download_error',url=url,attempt=a,error=str(e))
    if a==2 or isinstance(e,urllib.error.HTTPError):
     (OUT/'FASTMATCH_DOWNLOAD_STOP.json').write_text(json.dumps(dict(url=url,error=str(e),attempt=a)));raise
    time.sleep(60)
 assert hashlib.md5(p.read_bytes()).hexdigest()==fields['MD5sum']
 records.append(dict(package=package,version=fields['Version'],bytes=p.stat().st_size,sha256=sha(p),publisher_MD5=fields['MD5sum'],cached_official_index=str(index.relative_to(ROOT)),index_sha256=sha(index),verified=True))
(OUT/'dependency_source_receipt.json').write_text(json.dumps(records,indent=2));print(json.dumps(records,indent=2))

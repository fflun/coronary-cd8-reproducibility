from pathlib import Path
import urllib.request,urllib.parse,json,hashlib,time,datetime
root=Path(__file__).resolve().parents[2]/'results/HUMAN_GSE222318_AZ_AT3_CD8_IDENTITY_STATE_TCR_02_v1'
url='https://gypsum.artifactdb.com/file/'+urllib.parse.quote('celldex/monaco_immune/2024-02-26/assays/0/array.h5',safe='')
p=root/'sources/MONACO_array.h5.partial';final=root/'sources/MONACO_array.h5';receipt=root/'receipts/MONACO_LOCAL_DOWNLOAD.json'
assert not p.exists() and not final.exists() and not receipt.exists()
started=time.monotonic();record={'url':url,'start_UTC':datetime.datetime.now(datetime.timezone.utc).isoformat(),'attempts':1,'expected_bytes':24050007,'expected_md5':'387ad77c59a41da5129af7653d469b97'}
try:
 with urllib.request.urlopen(url,timeout=30)as response,p.open('xb')as f:
  record['http_status']=response.status
  while True:
   block=response.read(1024*1024)
   if not block:break
   f.write(block)
   if f.tell()>24050007:raise RuntimeError('Unexpected oversized source')
   if time.monotonic()-started>120:raise TimeoutError('Bounded local download exceeded 120s')
 record['bytes']=p.stat().st_size;record['md5']=hashlib.md5(p.read_bytes()).hexdigest();record['sha256']=hashlib.sha256(p.read_bytes()).hexdigest()
 assert record['bytes']==record['expected_bytes'] and record['md5']==record['expected_md5']
 p.rename(final);record['status']='PASS'
except Exception as e:record.update(status='FAILED_NO_RETRY',error=str(e),partial_bytes=p.stat().st_size if p.exists()else 0)
record['end_UTC']=datetime.datetime.now(datetime.timezone.utc).isoformat();receipt.write_text(json.dumps(record,indent=2),encoding='utf-8');print(json.dumps(record))

from pathlib import Path
import urllib.request,urllib.error,json,hashlib,datetime,time
p=Path(__file__).resolve().parents[2]/'results/HUMAN_GSE222318_AZ_AT3_RNA_TCR_TECH_PILOT_01_v1/reports/REFERENCE_7_1_0_COMPATIBILITY_20261020_v1'
url='https://cf.10xgenomics.com/supp/cell-vdj/refdata-cellranger-vdj-GRCh38-alts-ensembl-7.1.0.tar.gz'
target=p/'refdata-cellranger-vdj-GRCh38-alts-ensembl-7.1.0.tar.gz'
assert not target.exists() and not (p/'DOWNLOAD_RECEIPT.json').exists()
def now():return datetime.datetime.now(datetime.timezone.utc).isoformat()
for attempt in (1,2):
 r=dict(url=url,method='GET',start=now(),attempt=attempt,real_sample_input=False)
 partial=p/('reference_attempt%d.partial'%attempt)
 try:
  with urllib.request.urlopen(url,timeout=30) as response,partial.open('xb') as f:
   r.update(http_status=response.status,headers=dict(response.headers),final_url=response.url)
   while True:
    b=response.read(1024*1024)
    if not b:break
    f.write(b)
    if f.tell()>20*1024*1024:raise RuntimeError('Unexpected size >20 MiB')
  data=partial.read_bytes();r.update(bytes=len(data),md5=hashlib.md5(data).hexdigest(),sha256=hashlib.sha256(data).hexdigest())
  r['expected_md5']='65b5b033723b07fc1bb5375e5645761c';r['md5_match']=r['md5']==r['expected_md5']
  assert r['md5_match'], 'Publisher MD5 mismatch; do not use'
  partial.rename(target);r.update(end=now(),status='DOWNLOADED_CHECKSUM_PASS')
  (p/'DOWNLOAD_RECEIPT.json').write_text(json.dumps(r,indent=2));print(json.dumps(r));break
 except Exception as e:
  r.update(end=now(),status='FAILED',error=type(e).__name__+': '+str(e))
  (p/('DOWNLOAD_ATTEMPT%d.json'%attempt)).write_text(json.dumps(r,indent=2));print(json.dumps(r),flush=True)
  if isinstance(e,urllib.error.HTTPError) or not isinstance(e,(TimeoutError,urllib.error.URLError)) or attempt==2:raise
  print('Transient connection failure; wait60 then sole retry',flush=True);time.sleep(60)

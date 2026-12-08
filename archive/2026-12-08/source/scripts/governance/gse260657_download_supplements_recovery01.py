"""User-authorized bounded attachment recovery. Download only; no analysis."""
from pathlib import Path
import urllib.request, json, datetime, hashlib, zipfile, sys

ROOT=Path(__file__).resolve().parents[2]
OUT=ROOT/'results/HUMAN_GSE260657_SUPPLEMENT_DOWNLOAD_RECOVERY_01_v1'
URL='https://www.ebi.ac.uk/europepmc/webservices/rest/PMC11994450/supplementaryFiles'
TARGETS={
 '44161_2025_628_MOESM3_ESM.xlsx':(6624531,'d32923ccc5fc57bbba9b22e188810aa4'),
 '44161_2025_628_MOESM11_ESM.xlsx':(10256,'8f03a8b267d1a2f452542a6c85d21a11'),
}
def now(): return datetime.datetime.now(datetime.timezone.utc).isoformat()
def record(x):
 with (OUT/'download_log.jsonl').open('a',encoding='utf-8') as f: f.write(json.dumps(x,ensure_ascii=False)+'\n')
def fingerprint(p):
 b=p.read_bytes()
 return {'file':p.name,'bytes':len(b),'md5':hashlib.md5(b).hexdigest(),'sha256':hashlib.sha256(b).hexdigest()}

OUT.mkdir(exist_ok=True)
attempt=int(sys.argv[1]); assert attempt in (1,2)
if (OUT/'download_receipt.json').exists():
 print('Already complete; no download restarted'); sys.exit(0)
if attempt==2:
 rows=[json.loads(x) for x in (OUT/'download_log.jsonl').read_text().splitlines()]
 failures=[r for r in rows if r.get('event')=='download_failed']
 assert len(failures)==1 and failures[0]['attempt']==1
 assert (datetime.datetime.now(datetime.timezone.utc)-datetime.datetime.fromisoformat(failures[0]['end'])).total_seconds()>=60
partial=OUT/f'supplementaryFiles_attempt{attempt}.zip.partial'
assert not partial.exists()
row={'start':now(),'attempt':attempt,'url':URL,'scope':'two existing publication supplements; no expression analysis','size_cap_bytes':33554432}
try:
 req=urllib.request.Request(URL,headers={'User-Agent':'Academic supplementary-file download'})
 with urllib.request.urlopen(req,timeout=45) as response:
  row.update(http_status=response.status,content_type=response.headers.get('Content-Type'),content_length=response.headers.get('Content-Length'))
  total=0
  with partial.open('xb') as f:
   while True:
    b=response.read(262144)
    if not b: break
    total+=len(b)
    if total>33554432: raise ValueError('Supplementary document size cap exceeded')
    f.write(b)
 row['downloaded_bytes']=total
 if not zipfile.is_zipfile(partial): raise ValueError('Response is not a ZIP archive; not accepted as spreadsheet')
 archive=OUT/'PMC11994450_supplementaryFiles.zip'
 assert not archive.exists()
 partial.rename(archive)
 with zipfile.ZipFile(archive) as z:
  found=[]
  for name,(size,md5) in TARGETS.items():
   matches=[x for x in z.infolist() if Path(x.filename).name==name]
   assert len(matches)==1,(name,'Missing or ambiguous archive entry')
   info=matches[0]; assert info.file_size==size,(name,'Size mismatch')
   b=z.read(info); assert hashlib.md5(b).hexdigest()==md5,(name,'Publisher MD5 mismatch')
   p=OUT/name
   with p.open('xb') as f: f.write(b)
   with zipfile.ZipFile(p) as workbook:
    assert '[Content_Types].xml' in workbook.namelist() and 'xl/workbook.xml' in workbook.namelist()
   found.append(dict(fingerprint(p),publisher_size_match=True,publisher_md5_match=True,xlsx_container_valid=True))
 receipt={'completed_at':now(),'source_url':URL,'archive':fingerprint(archive),'files':found,'scientific_analysis_started':False,'lists_modified':False}
 with (OUT/'download_receipt.json').open('x',encoding='utf-8') as f: json.dump(receipt,f,ensure_ascii=False,indent=2)
 row.update(event='download_complete',end=now(),exit_code=0,files=found)
 record(row); print(json.dumps(receipt,ensure_ascii=False))
except Exception as e:
 row.update(event='download_failed',end=now(),exit_code=1,error_type=type(e).__name__,error=str(e),partial_bytes=partial.stat().st_size if partial.exists() else None,automatic_retry=False)
 record(row); print(json.dumps(row,ensure_ascii=False)); sys.exit(1)

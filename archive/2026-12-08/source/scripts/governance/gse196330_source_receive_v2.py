"""Authorized source reception only; never execute author code/read expression."""
from pathlib import Path
import urllib.request,ssl,time,json,hashlib,datetime,zipfile,csv,sys
ROOT=Path(__file__).resolve().parents[2]
OUT=ROOT/'results/HUMAN_FIXED19_INDEPENDENT_ANCHOR_RESOURCE_FIT_01_supplement_v2'
SRC=OUT/'sources';SRC.mkdir(exist_ok=True)
def sha(p):
 h=hashlib.sha256()
 with p.open('rb') as f:
  for c in iter(lambda:f.read(4*1024*1024),b''):h.update(c)
 return h.hexdigest()
def log(**kw):
 kw['utc']=datetime.datetime.now(datetime.timezone.utc).isoformat()
 with (OUT/'source_requests.jsonl').open('a',encoding='utf-8') as f:f.write(json.dumps(kw)+'\n')
 print(json.dumps(kw),flush=True)
def fetch(url,name):
 dest=SRC/name
 if dest.exists():log(event='reuse_complete',name=name,bytes=dest.stat().st_size,sha256=sha(dest));return dest
 for attempt in (1,2):
  part=SRC/(name+f'.attempt{attempt}.partial')
  if part.exists():raise RuntimeError('Existing failed attempt requires review; no automatic new cycle')
  log(event='start',url=url,name=name,attempt=attempt)
  try:
   req=urllib.request.Request(url,headers={'User-Agent':'Mozilla/5.0 academic-source-audit'})
   with urllib.request.urlopen(req,timeout=60,context=ssl.create_default_context()) as r,part.open('xb') as f:
    expected=r.headers.get('Content-Length');n=0
    while True:
     c=r.read(1024*1024)
     if not c:break
     f.write(c);n+=len(c)
    if expected and n!=int(expected):raise RuntimeError('Content-Length mismatch')
   part.rename(dest);log(event='complete',name=name,attempt=attempt,bytes=n,sha256=sha(dest));return dest
  except Exception as e:
   log(event='failure',name=name,attempt=attempt,error=repr(e))
   if attempt==2 or isinstance(e,urllib.error.HTTPError) and e.code in (401,403):raise
   time.sleep(60)
if '--methods-only' in sys.argv:
 fetch('https://media.springernature.com/original/springer-static/esm/art%3A10.1038%2Fs41467-022-35281-7/MediaObjects/41467_2022_35281_MOESM1_ESM.pdf','41467_2022_35281_MOESM1_ESM.pdf')
 raise SystemExit(0)
csvp=fetch('https://media.springernature.com/original/springer-static/esm/art%3A10.1038%2Fs41467-022-35281-7/MediaObjects/41467_2022_35281_MOESM6_ESM.csv','41467_2022_35281_MOESM6_ESM.csv')
assert sha(csvp)=='d935bbeeedb180223a57c14ae4ac087a1c34883e50754b534be5a60351ccb00b'
zp=fetch('https://zenodo.org/api/records/7309628/files/SUPPLEMENTARY_CODE_AND_DATA.zip/content','SUPPLEMENTARY_CODE_AND_DATA.zip')
md5=hashlib.md5()
with zp.open('rb') as f:
 for c in iter(lambda:f.read(4*1024*1024),b''):md5.update(c)
assert md5.hexdigest()=='5fc3ada3c378b906b72fba54fbe7dbc3'
expected={'SUPPLEMENTARY_CODE_AND_DATA/Referenced_files/HCV_metadata_August20_2022.csv':'567c14babafc66e8cc8b43e0fd68a73b0945416d3da20b99900b3c51676d9dad','SUPPLEMENTARY_CODE_AND_DATA/Referenced_files/sct_combine/barcodes.tsv':'63c7887036a779e432c68a908548d3dbbe5363ee76204f33ee11031495788267'}
manifest=[]
with zipfile.ZipFile(zp) as z:
 with (OUT/'zip_inventory.csv').open('w',encoding='utf-8-sig',newline='') as f:
  w=csv.writer(f);w.writerow(['member','bytes','compressed_bytes','CRC']);w.writerows((i.filename,i.file_size,i.compress_size,i.CRC) for i in z.infolist())
 for i in z.infolist():
  name=i.filename
  selected=name in expected or (name.lower().endswith(('.r','.py','.md','.txt')) and ('Code_for_' in name or 'readme' in name.lower()))
  if not selected:continue
  dest=SRC/'author_selected'/name
  if '..' in Path(name).parts or Path(name).is_absolute():raise RuntimeError('Unsafe archive path')
  data=z.read(i) # zipfile verifies CRC for each selected member
  h=hashlib.sha256(data).hexdigest()
  if name in expected:assert h==expected[name],name
  dest.parent.mkdir(parents=True,exist_ok=True)
  if dest.exists():assert sha(dest)==h
  else:dest.write_bytes(data)
  manifest.append(dict(member=name,path=str(dest),bytes=len(data),sha256=h,CRC_verified=True))
assert set(expected).issubset({r['member'] for r in manifest})
(OUT/'selected_source_manifest.json').write_text(json.dumps(manifest,indent=2),encoding='utf-8')
log(event='source_reception_complete',selected_files=len(manifest),expression_read=False,zip_md5=md5.hexdigest())

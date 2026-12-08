"""Collect exact authorized public metadata/body; extract supplied papers locally."""
from pathlib import Path
import json,urllib.request,hashlib,time,datetime,traceback
import xml.etree.ElementTree as ET
from pypdf import PdfReader
ROOT=Path(__file__).resolve().parents[2];RUN=ROOT/'results/HUMAN_CD8_STATE_REFERENCE_01_v1/run01'
S=RUN/'sources'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def write(p,x):
 with p.open('x',encoding='utf-8') as f:json.dump(x,f,ensure_ascii=False,indent=2)
def now():return datetime.datetime.now(datetime.timezone.utc).isoformat()
manifest=[]
for pmc in ['PMC8137700','PMC9729230']:
 p=ROOT/'reports/sources/HUMAN-TPEX-METHOD-COMPARISON-01_v1'/f'{pmc}.xml'
 manifest.append(dict(path=str(p),bytes=p.stat().st_size,sha256=sha(p)))
 root=ET.parse(p).getroot();rows=[]
 def rec(el,sections):
  if el.tag=='sec':sections=sections+[' '.join(el.findtext('title','').split())]
  if el.tag in ['p','caption']:
   text=' '.join(''.join(el.itertext()).split())
   if text:rows.append(dict(anchor=el.attrib.get('id',''),section=' / '.join(sections),text=text))
  for child in el:rec(child,sections)
 rec(root,[]);write(S/f'{pmc}_paragraph_anchors.json',rows)
p=Path('C:/Users/CYZ20/Desktop/project/参考文献PDF_汇总/2023 Liu Progenitor-like exhausted SPRY1+CD8+ T cells potentiate responsiveness to neoadjuvant PD-1 blockade in esophageal squamous cell carcinoma.pdf')
manifest.append(dict(path=str(p),bytes=p.stat().st_size,sha256=sha(p)))
write(S/'Liu2023_page_text.json',[dict(pdf_page=i+1,text=p.extract_text()) for i,p in enumerate(PdfReader(str(p)).pages)])
write(S/'extraction_input_hashes.json',manifest)
u='https://api.figshare.com/v2/articles/23608308/versions/1'
with urllib.request.urlopen(u,timeout=30) as r:meta=json.load(r)
write(S/'figshare_official_live_local.json',meta)
f=next(x for x in meta['files'] if x['id']==41414556)
assert f['size']==257797783 and f['computed_md5']=='524d9a554241f18ad3bb976c88c6a179' and meta['license']['name']=='CC BY 4.0'
cache=ROOT/'data/references/HUMAN_CD8_STATE_REFERENCE_01_v1/R1';cache.mkdir(parents=True,exist_ok=True)
final=cache/'CD8T_human_ref_v1.rds';assert not final.exists()
for a in range(1,4):
 receipt=dict(attempt=a,start=now(),url='https://ndownloader.figshare.com/files/41414556',server_body_download_attempts=0)
 partial=cache/f'CD8T_human_ref_v1.rds.local_attempt{a}.partial'
 try:
  h=hashlib.sha256();m=hashlib.md5()
  with urllib.request.urlopen(receipt['url'],timeout=90) as r,partial.open('xb') as w:
   receipt['redirect_url']=r.geturl()
   while True:
    b=r.read(1048576)
    if not b:break
    w.write(b);h.update(b);m.update(b)
  receipt.update(bytes=partial.stat().st_size,sha256=h.hexdigest(),md5=m.hexdigest(),end=now())
  if receipt['bytes']!=257797783 or receipt['md5']!='524d9a554241f18ad3bb976c88c6a179':
   receipt['status']='HASH_CONFLICT';write(S/f'local_download_attempt{a}.json',receipt);raise AssertionError('Hash/size conflict')
  partial.rename(final);receipt.update(status='VERIFIED',local_path=str(final));write(S/f'local_download_attempt{a}.json',receipt);print(json.dumps(receipt));break
 except AssertionError:raise
 except Exception as e:
  receipt.update(status='NETWORK_ERROR',error=repr(e),end=now());write(S/f'local_download_attempt{a}.json',receipt)
  if a==3:raise
  time.sleep(10)

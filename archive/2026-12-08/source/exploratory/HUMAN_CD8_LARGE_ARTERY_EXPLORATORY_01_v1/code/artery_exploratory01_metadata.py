"""Exploratory resource feasibility only. No expression/model/QC changes."""
from pathlib import Path
import json,csv,gzip,hashlib,datetime,urllib.request,urllib.error
ROOT=Path(__file__).resolve().parents[1];W=ROOT/'exploratory/HUMAN_CD8_LARGE_ARTERY_EXPLORATORY_01_v1'
W.mkdir(parents=True,exist_ok=False)
for n in ['sources','tables','reports','code','receipts']: (W/n).mkdir()
def put(p,x):p.write_text(json.dumps(x,ensure_ascii=False,indent=2),encoding='utf-8')
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
put(W/'receipts/AUTHORIZATION.json',dict(status='EXPLORATORY_ONLY_NOT_FORMAL_MAINLINE',user_message='Sentinel_e216bc5cacb48191a55f3729c7053ac6',code_rule='Reuse validated project code and parameters; only justified minimal I/O adapters; no algorithm substitution',stage='resource/sample/metadata feasibility, not a new biological inference',new_expression_downloads=0,fees=0,external_private_uploads=0))
rows=[];manifest=[]
for gse in ['GSE155468','GSE166676','GSE207784','GSE222318','GSE234077']:
 p=ROOT/f'results/HUMAN_ARTERY_SINGLECELL_INVENTORY_ROLE_AUDIT_01_v1/sources/{gse}_metadata.txt'
 if not p.exists():continue
 manifest.append(dict(path=str(p.relative_to(ROOT)),sha256=sha(p),provenance='Previously archived official GEO SOFT, read directly this exploration'))
 current=None
 for line in p.read_text('utf-8-sig').splitlines():
  if line.startswith('^SAMPLE = '):
   current=dict(gse=gse,gsm=line.split(' = ',1)[1],title='',organism='',source='',characteristics=[],processing=[],files=[]);rows.append(current)
  elif current and ' = ' in line:
   k,v=line.split(' = ',1)
   if k=='!Sample_title':current['title']=v
   elif k=='!Sample_organism_ch1':current['organism']=v
   elif k=='!Sample_source_name_ch1':current['source']=v
   elif k=='!Sample_characteristics_ch1':current['characteristics'].append(v)
   elif k=='!Sample_data_processing':current['processing'].append(v)
   elif k=='!Sample_supplementary_file':current['files'].append(v)
put(W/'tables/official_cached_sample_records.json',rows);put(W/'receipts/cached_sources.json',manifest)
# Public supplementary metadata URL is explicitly listed in the already archived official GEO record.
# This is a small data file, not a retry of the browser verification page; no captcha/auth endpoint is used.
url='https://ftp.ncbi.nlm.nih.gov/geo/series/GSE222nnn/GSE222318/suppl/GSE222318_Cell_metadata.csv.gz'
src=ROOT/'results/HUMAN_ARTERY_SINGLECELL_INVENTORY_ROLE_AUDIT_01_v1/sources/GSE222318_metadata.txt'
assert url.replace('https://','ftp://') in src.read_text('utf-8-sig')
p=W/'sources/GSE222318_Cell_metadata.csv.gz';start=datetime.datetime.now(datetime.timezone.utc).isoformat()
try:
 with urllib.request.urlopen(url,timeout=45) as response:
  assert response.status==200
  b=response.read(12000000)
  assert len(b)<12000000,'Unexpected metadata size; do not fetch more'
 p.write_bytes(b)
 with gzip.open(p,'rt',encoding='utf-8-sig',newline='') as f:data=list(csv.DictReader(f))
 put(W/'receipts/metadata_download.json',dict(url=url,start=start,end=datetime.datetime.now(datetime.timezone.utc).isoformat(),status='SUCCESS',bytes=len(b),sha256=sha(p),rows=len(data),columns=list(data[0])))
 print(json.dumps(dict(status='SUCCESS',rows=len(data),columns=list(data[0]),sample=data[:2]),ensure_ascii=False))
except Exception as e:
 put(W/'receipts/metadata_download.json',dict(url=url,start=start,end=datetime.datetime.now(datetime.timezone.utc).isoformat(),status='STOPPED',error_type=type(e).__name__,error=str(e),no_automatic_retry=True,partial_exists=p.exists()))
 print(type(e).__name__,str(e))

"""Metadata-only public source acquisition and environment inventory; no expression reads."""
import csv, gzip, hashlib, importlib.util, json, os, re, subprocess, sys, time, urllib.request
from pathlib import Path
ROOT=Path(sys.argv[1]); OUT=Path.cwd(); SRC=OUT/'sources'; SRC.mkdir(exist_ok=True)
def sha(p):
 h=hashlib.sha256()
 with p.open('rb') as f:
  for b in iter(lambda:f.read(1024*1024),b''):h.update(b)
 return h.hexdigest()
receipts=[]
def fetch(url,name):
 p=SRC/name;t=time.time();r=dict(url=url,file=name,start=t)
 try:
  with urllib.request.urlopen(urllib.request.Request(url,headers={'User-Agent':'ResearchMetadataAudit/1.0'}),timeout=50) as resp, p.open('xb') as f:
   r['http_status']=resp.status; r['headers']=dict(resp.headers)
   while True:
    b=resp.read(1024*1024)
    if not b:break
    f.write(b)
  r.update(ok=True,bytes=p.stat().st_size,sha256=sha(p));return p
 except Exception as e:r.update(ok=False,error=str(e));return None
 finally:
  r['end']=time.time();receipts.append(r);(OUT/'source_receipts.json').write_text(json.dumps(receipts,indent=2));print(json.dumps(r),flush=True)
def parse(text):
 result=[];rec=None
 for line in text.splitlines():
  if line.startswith('^'):
   if rec:result.append(rec)
   key,val=line[1:].split(' = ',1);rec={'entity':key,'accession':val,'fields':{}}
  elif rec and line.startswith('!') and ' = ' in line:
   key,val=line[1:].split(' = ',1);rec['fields'].setdefault(key,[]).append(val)
 if rec:result.append(rec)
 return result
for acc in ['GSE253903','GSE253902','GSE253904']:
 url='https://ftp.ncbi.nlm.nih.gov/geo/series/GSE253nnn/'+acc+'/soft/'+acc+'_family.soft.gz'
 p=fetch(url,acc+'_family.soft.gz')
 if p:
  records=parse(gzip.decompress(p.read_bytes()).decode())
  (OUT/(acc+'_metadata.json')).write_text(json.dumps(records,indent=2))
  print(acc,[(x['entity'],x['accession']) for x in records],flush=True)
fetch('https://ftp.ncbi.nlm.nih.gov/geo/series/GSE253nnn/GSE253903/suppl/','GSE253903_suppl_index.html')
fetch('https://ftp.ncbi.nlm.nih.gov/geo/series/GSE253nnn/GSE253902/suppl/','GSE253902_suppl_index.html')
paths=[Path('/home/data/t130627/.local'),Path('/home/data/t130627/miniconda3'),Path('/home/data/t130627/coronary_Tcell/atlas'),Path('/home/data/t130627/venvs')]
interpreters=[sys.executable]
for base in paths:
 if base.exists():
  for p in base.glob('**/bin/python*'):
   if p.name in ['python','python3'] and len(interpreters)<40:interpreters.append(str(p))
env=[]
for p in dict.fromkeys(interpreters):
 try:
  code='import sys,importlib.util,json;print(json.dumps(dict(python=sys.version,packages={x:bool(importlib.util.find_spec(x)) for x in ["scrublet","scanpy","scipy","pandas","numpy","anndata"]})))'
  r=subprocess.run([p,'-c',code],capture_output=True,text=True,timeout=10)
  env.append(dict(executable=p,exit=r.returncode,stdout=r.stdout,stderr=r.stderr))
 except Exception as e:env.append(dict(executable=p,error=str(e)))
(OUT/'python_environment_inventory.json').write_text(json.dumps(env,indent=2));print(json.dumps(env),flush=True)
(OUT/'receipt.json').write_text(json.dumps(dict(metadata_only=True,mouse_read=False,expression_read=False,sources_ok=sum(r['ok'] for r in receipts),sources_total=len(receipts)),indent=2))

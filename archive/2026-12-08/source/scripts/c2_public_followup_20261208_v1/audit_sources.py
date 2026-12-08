"""Read-only public-source eligibility audit; no expression matrices or inference."""
from pathlib import Path
import json,hashlib,urllib.request,time
ROOT=Path(__file__).resolve().parents[2]
OUT=ROOT/'reports/C2供体去重与生信扩展检索_20261208_v1'
SRC=OUT/'sources'
SRC.mkdir(parents=True,exist_ok=True)
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def dump(p,x):Path(p).write_text(json.dumps(x,ensure_ascii=False,indent=2,default=str),encoding='utf-8')
def fetch(name,url,limit=12*1024*1024):
 p=SRC/name
 if p.exists():return {'file':name,'url':url,'status':'CACHED','sha256':sha(p)}
 start=time.time()
 try:
  with urllib.request.urlopen(urllib.request.Request(url,headers={'User-Agent':'C2-donor-source-audit/1.0'}),timeout=30) as r:
   b=r.read(limit+1);typ=r.headers.get('Content-Type')
  if len(b)>limit:raise ValueError('Source exceeds metadata budget')
  p.write_bytes(b);return {'file':name,'url':url,'status':'OK','bytes':len(b),'content_type':typ,'sha256':sha(p),'elapsed':time.time()-start}
 except Exception as e:return {'file':name,'url':url,'status':'FAILED_NO_RETRY','error':str(e),'elapsed':time.time()-start}
if __name__=='__main__':
 import concurrent.futures
 items=[('HF_fulltext_public.xml','https://pmc.ncbi.nlm.nih.gov/api/oai/v1/mh/?verb=GetRecord&identifier=oai:pubmedcentral.nih.gov:12334188&metadataPrefix=pmc'),('HF_repo_commits.json','https://api.github.com/repos/jamrute/immune-fibroblast-heart-failure/commits?per_page=10')]
 with concurrent.futures.ThreadPoolExecutor(max_workers=2) as pool:r=list(pool.map(lambda x:fetch(*x),items))
 dump(SRC/'fetch_round1.json',r)
 print(json.dumps(r,ensure_ascii=False,indent=2))

"""Public metadata/code only; never downloads new cohort expression matrices."""
from common import *
import urllib.request,gzip,time,concurrent.futures
items=[
 ('GSE344379_family.soft.gz','https://ftp.ncbi.nlm.nih.gov/geo/series/GSE344nnn/GSE344379/soft/GSE344379_family.soft.gz'),
 ('GSE218392_family.soft.gz','https://ftp.ncbi.nlm.nih.gov/geo/series/GSE218nnn/GSE218392/soft/GSE218392_family.soft.gz'),
 ('EAT_AF_fulltext.xml','https://www.ebi.ac.uk/europepmc/webservices/rest/PMC11399095/fullTextXML'),
 ('OPTICO_tree.json','https://api.github.com/repos/haukeh90/Multiomics_OPTICO_ACS_Study/git/trees/main?recursive=1'),
 ('HF_tree.json','https://api.github.com/repos/jamrute/immune-fibroblast-heart-failure/git/trees/main?recursive=1'),
]
def get(item):
 name,url=item;p=RUN/'literature'/name;t=time.time()
 if p.exists():return {'file':name,'url':url,'status':'CACHED','bytes':p.stat().st_size,'sha256':sha(p)}
 try:
  req=urllib.request.Request(url,headers={'User-Agent':'C2-public-metadata-audit/1.0'})
  with urllib.request.urlopen(req,timeout=25) as r:raw=r.read(20*1024*1024+1)
  assert len(raw)<=20*1024*1024,'Metadata response too large'
  p.write_bytes(raw)
  if name.endswith('.gz'):(RUN/'literature'/name[:-3]).write_bytes(gzip.decompress(raw))
  return {'file':name,'url':url,'status':'OK','bytes':len(raw),'sha256':sha(p),'elapsed':time.time()-t}
 except Exception as e:return {'file':name,'url':url,'status':'FAILED_NO_RETRY','error':str(e),'elapsed':time.time()-t}
with concurrent.futures.ThreadPoolExecutor(max_workers=2) as pool:r=list(pool.map(get,items))
dump(RUN/'literature/public_metadata_fetch.json',r)
for x in r:print({k:x[k] for k in x if k not in ['sha256','url']})

"""Finite directed source metadata/method text retrieval; no expression download."""
import urllib.request,hashlib,csv,time
from pathlib import Path
from datetime import datetime,timezone
ROOT=Path(__file__).resolve().parents[2]/'results/MA_U1_v1/run01';OUT=ROOT/'source_cache'
targets=[
 ('Wang_methods.html','https://www.nature.com/articles/s44161-023-00218-w'),
 ('Lavillegrand_methods.html','https://pmc.ncbi.nlm.nih.gov/articles/PMC12019644/'),
 ('GSE97310_readme.txt','https://ftp.ncbi.nlm.nih.gov/geo/series/GSE97nnn/GSE97310/suppl/GSE97310_README.txt'),
 ('publications.xml','https://www.ebi.ac.uk/europepmc/webservices/rest/search?query=EXT_ID:29545365%20OR%20EXT_ID:29545366%20OR%20EXT_ID:34897380%20OR%20EXT_ID:39232165&format=xml'),
 ('Cochain_pubmed.html','https://pubmed.ncbi.nlm.nih.gov/29545365/'),
 ('Winkels_pubmed.html','https://pubmed.ncbi.nlm.nih.gov/29545366/'),
 ('Slenders_pubmed.html','https://pubmed.ncbi.nlm.nih.gov/34897380/')]
records=[]
for name,url in targets:
    p=OUT/name;assert not p.exists(),name
    r=dict(file=name,url=url,access_time=datetime.now(timezone.utc).isoformat(),status='',bytes='',sha256='')
    try:
        req=urllib.request.Request(url,headers={'User-Agent':'MA-U1 metadata audit'})
        with urllib.request.urlopen(req,timeout=30) as f:data=f.read(4000000);r['final_url']=f.url
        if len(data)>=4000000:raise ValueError('metadata response exceeds size guard')
        p.write_bytes(data);r.update(status='RETRIEVED_NOT_YET_CONTENT_VALIDATED',bytes=len(data),sha256=hashlib.sha256(data).hexdigest())
    except Exception as e:r.update(status=type(e).__name__+': '+str(e),final_url=url)
    records.append(r);print(name,r['status'],flush=True)
with open(ROOT/'MA_U1_v1_directed_retrieval_log.csv','x',newline='',encoding='utf-8') as f:
    w=csv.DictWriter(f,fieldnames=list(records[0]));w.writeheader();w.writerows(records)

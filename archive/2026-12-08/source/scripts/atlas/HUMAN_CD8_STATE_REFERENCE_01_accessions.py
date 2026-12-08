"""Public accession metadata only. No GEO expression supplements."""
from pathlib import Path
import pandas as pd,urllib.request,json,re,hashlib,datetime,concurrent.futures
ROOT=Path(__file__).resolve().parents[2];RUN=ROOT/'results/HUMAN_CD8_STATE_REFERENCE_01_v1/run01';S=RUN/'sources'
md=pd.read_csv(RUN/'logs/transport03/snapshot/body/reference_public_metadata.csv',keep_default_na=False)
acc=sorted(set(md.GEO_RNA)-{'NA',''})
def one(a):
 u=f'https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc={a}&targ=self&form=text&view=brief' if a.startswith('GSM') else f'https://www.ncbi.nlm.nih.gov/sra/{a}'
 row=dict(accession=a,url=u,utc=datetime.datetime.now(datetime.timezone.utc).isoformat())
 try:
  with urllib.request.urlopen(u,timeout=25) as r:b=r.read(2000000)
  p=S/f'NCBI_{a}.txt'
  with p.open('xb') as f:f.write(b)
  t=b.decode(errors='replace');row.update(status='FETCHED',path=str(p),sha256=hashlib.sha256(b).hexdigest(),bytes=len(b),gse=';'.join(sorted(set(re.findall(r'GSE\d+',t)))))
 except Exception as e:row.update(status='UNAVAILABLE',error=repr(e),gse='')
 return row
with concurrent.futures.ThreadPoolExecutor(max_workers=2) as pool:rows=list(pool.map(one,acc))
for a,u in [('Xue_README_current','https://raw.githubusercontent.com/WanluLiuLab/scAtlasVAE/main/README.md')]:
 row=dict(accession=a,url=u,utc=datetime.datetime.now(datetime.timezone.utc).isoformat())
 try:
  with urllib.request.urlopen(u,timeout=25) as r:b=r.read(2000000)
  p=S/(a+'.md');p.write_bytes(b);row.update(status='FETCHED',path=str(p),bytes=len(b),sha256=hashlib.sha256(b).hexdigest())
 except Exception as e:row.update(status='UNAVAILABLE',error=repr(e))
 rows.append(row)
with (S/'accession_fetch_manifest.json').open('x') as f:json.dump(rows,f,indent=2)
pd.DataFrame(rows).to_csv(RUN/'tables/reference_accession_study_links.csv',index=False,na_rep='NA')
print(pd.DataFrame(rows)[['accession','status','gse']].to_string(index=False))

from common import *
import urllib.request,gzip,time,pandas as pd
L=RUN/'literature';records=[]
base='https://ftp.ncbi.nlm.nih.gov/geo/series/GSE217nnn/GSE217494/suppl/'
for name in ['GSE217494_sample1.features.tsv.gz','GSE217494_cell.metadata.csv.gz']:
 p=L/name;t=time.time()
 if not p.exists():
  try:
   with urllib.request.urlopen(urllib.request.Request(base+name,headers={'User-Agent':'C2-public-metadata-audit/1.0'}),timeout=25) as r:b=r.read(8*1024*1024+1)
   assert len(b)<=8*1024*1024;p.write_bytes(b)
   records.append(dict(file=name,url=base+name,status='OK',sha256=sha(p),bytes=len(b),elapsed=time.time()-t))
  except Exception as e:
   records.append(dict(file=name,url=base+name,status='FAILED_NO_RETRY',error=str(e)));continue
 if 'features' in name:
  f=pd.read_csv(p,sep='\t',header=None)
  hit=f[f.apply(lambda c:c.astype(str).str.contains('CD127|IL7R',case=False)).any(axis=1)]
  hit.to_csv(L/'GSE217494_CD127_features_evidence.csv',index=False,encoding='utf-8-sig')
  print('Measured feature matches:',hit.to_dict('records'))
 else:
  m=pd.read_csv(p);print('Cell metadata schema:',list(m.columns));print('Metadata rows:',len(m))
  keep=[c for c in m.columns if any(x in c.lower() for x in ['sample','donor','patient','etiol','age','gender','sex','sex','race','ef','condition'])]
  q=m[keep].drop_duplicates();q.to_csv(L/'GSE217494_sample_metadata_distinct.csv',index=False,encoding='utf-8-sig')
  print('Distinct sample-level metadata rows:',len(q));print(q.head(4).to_string(index=False))
dump(L/'HF_metadata_feature_fetch.json',records)

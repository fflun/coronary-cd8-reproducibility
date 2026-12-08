"""Bounded metadata and public code inspection; no expression matrix download."""
from common import *
import urllib.request, gzip, time, base64, re, csv
L=RUN/'literature'; receipts=[]
def fetch(name,url,limit=2*1024*1024):
 p=L/name
 if p.exists(): return p.read_bytes()
 t=time.time()
 try:
  with urllib.request.urlopen(urllib.request.Request(url,headers={'User-Agent':'C2-cohort-eligibility/1.0'}),timeout=25) as r: b=r.read(limit+1)
  assert len(b)<=limit,'Metadata size budget exceeded'
  p.write_bytes(b);receipts.append(dict(file=name,url=url,status='OK',bytes=len(b),sha256=sha(p),elapsed=time.time()-t));return b
 except Exception as e:
  receipts.append(dict(file=name,url=url,status='FAILED_NO_RETRY',error=str(e),elapsed=time.time()-t));return None
for prefix,paths in [('HF',['README.md','LICENSE','human_citeseq/01_dsb_normalization.Rmd','human_citeseq/03_harmony_integration.Rmd','human_citeseq/06_pseudobulk_de.Rmd']),('OPTICO',['README.md','code/Figure_3/Fig3g_pseudobulk_DE.R'])]:
 tree=json.loads((L/(prefix+'_tree.json')).read_text())
 for path in paths:
  hit=next(x for x in tree['tree'] if x['path']==path)
  b=fetch(prefix+'_'+Path(path).name+'.blob.json',hit['url'])
  if b:
   raw=base64.b64decode(json.loads(b)['content']);f=L/(prefix+'_'+Path(path).name);f.write_bytes(raw)
   receipts.append(dict(file=f.name,author_path=path,git_tree_sha=tree['sha'],git_blob_sha=hit['sha'],sha256=sha(f),status='DECODED_AUTHOR_SOURCE_NOT_EXECUTED'))
b=fetch('GSE217494_family.soft.gz','https://ftp.ncbi.nlm.nih.gov/geo/series/GSE217nnn/GSE217494/soft/GSE217494_family.soft.gz')
if b: (L/'GSE217494_family.soft').write_bytes(gzip.decompress(b))
b=fetch('GSE217494_suppl_index.html','https://ftp.ncbi.nlm.nih.gov/geo/series/GSE217nnn/GSE217494/suppl/')
s=(L/'GSE218392_family.soft').read_text()
rows=[]
for part in s.split('^SAMPLE = ')[1:]:
 lines=part.splitlines(); r={'GSM':lines[0]}
 for key in ['title','organism_ch1','source_name_ch1','characteristics_ch1','series_id','supplementary_file_1']:
  r[key]=' | '.join(x.split(' = ',1)[1] for x in lines if x.startswith('!Sample_'+key+' = '))
 rows.append(r)
with (L/'GSE218392_metadata_inventory.csv').open('w',newline='',encoding='utf-8-sig') as f:
 w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
dump(L/'source_detail_fetch.json',receipts)
for r in receipts:print({k:r[k] for k in ['file','status']})
print('Human CITE metadata libraries:',sum('GSE217494' in r['series_id'] for r in rows))

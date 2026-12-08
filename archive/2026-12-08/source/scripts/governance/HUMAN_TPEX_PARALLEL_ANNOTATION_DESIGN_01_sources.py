"""Retrieve small public design sources only; no reference/query expression or model download."""
import urllib.request,json,hashlib
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
ROOT=Path(__file__).resolve().parents[2]
OUT=ROOT/'reports/sources/HUMAN-TPEX-PARALLEL-ANNOTATION-DESIGN-01_v1'
OUT.mkdir(parents=True,exist_ok=True)
COMMIT='3308c6605a7c36d87dcaea90aa2e5bf772255330'
urls={'human_reference_figshare_v1.json':'https://api.figshare.com/v2/articles/23608308/versions/1'}
for f in ['README.md','1-QC_CD8_atlas.Rmd','3-Clustering_annotation.Rmd']:
    urls['construction_'+f]='https://raw.githubusercontent.com/carmonalab/CD8_human_TIL_atlas_construction/'+COMMIT+'/'+f
def fetch(item):
    name,url=item; p=OUT/name
    if p.exists(): b=p.read_bytes()
    else:
        b=urllib.request.urlopen(urllib.request.Request(url,headers={'User-Agent':'method-design-review'}),timeout=25).read()
        p.write_bytes(b)
    return {'path':str(p),'url':url,'bytes':len(b),'sha256':hashlib.sha256(b).hexdigest()}
with ThreadPoolExecutor(max_workers=3) as pool:
    records=list(pool.map(fetch,urls.items()))
p=OUT/'source_manifest.json'
if p.exists(): raise RuntimeError('No overwrite')
p.write_text(json.dumps({'date':'2026-09-11','construction_commit':COMMIT,'expression_downloads':0,'sources':records},ensure_ascii=False,indent=2),encoding='utf-8')
print(json.dumps({'sources':len(records),'expression_downloads':0}))

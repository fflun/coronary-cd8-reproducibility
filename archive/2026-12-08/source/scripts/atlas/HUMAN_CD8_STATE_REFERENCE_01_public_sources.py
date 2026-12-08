"""Only small official provenance/code/method files; no further expression/model bodies."""
from pathlib import Path
import urllib.request,json,hashlib,datetime,re
ROOT=Path(__file__).resolve().parents[2];S=ROOT/'results/HUMAN_CD8_STATE_REFERENCE_01_v1/run01/sources'
rows=[]
def fetch(url,name,limit=4000000):
 p=S/name;row=dict(url=url,path=str(p),utc=datetime.datetime.now(datetime.timezone.utc).isoformat())
 try:
  with urllib.request.urlopen(urllib.request.Request(url,headers={'User-Agent':'ScientificProvenanceAudit/1.0'}),timeout=25) as r:
   b=r.read(limit+1);assert len(b)<=limit,'Source exceeds small-file bound'
  with p.open('xb') as f:f.write(b)
  row.update(status='FETCHED',bytes=len(b),sha256=hashlib.sha256(b).hexdigest());rows.append(row);return b
 except Exception as e:row.update(status='UNAVAILABLE',error=repr(e));rows.append(row);return None
pin='3308c6605a7c36d87dcaea90aa2e5bf772255330'
b=fetch(f'https://api.github.com/repos/carmonalab/CD8_human_TIL_atlas_construction/git/trees/{pin}?recursive=1','construction_tree_pinned.json')
if b:
 for x in json.loads(b).get('tree',[]):
  if x['type']=='blob' and ('2-' in x['path'] or 'sample.directory' in x['path']):
   fetch(f'https://raw.githubusercontent.com/carmonalab/CD8_human_TIL_atlas_construction/{pin}/'+x['path'],'construction_'+x['path'].replace('/','__'))
b=fetch('https://zenodo.org/api/records/6325603','collection_zenodo6325603_metadata.json')
if b:
 for x in json.loads(b).get('files',[]):
  if 'sample.directory' in x['key'].lower() and x.get('size',99999999)<2000000:fetch(x['links']['self'],'collection_sample.directory.xlsx')
fetch('https://huarc.net/v2/download/','Xue_download_official.html')
fetch('https://www.nature.com/articles/s41592-024-02530-0','Xue_methods_official.html')
b=fetch('https://api.github.com/repos/WanluLiuLab/scAtlasVAE','Xue_repo_metadata.json')
if b:
 branch=json.loads(b)['default_branch'];c=fetch('https://api.github.com/repos/WanluLiuLab/scAtlasVAE/commits/'+branch,'Xue_repo_commit.json')
 if c:
  sha=json.loads(c)['sha'];fetch(f'https://raw.githubusercontent.com/WanluLiuLab/scAtlasVAE/{sha}/README.md','Xue_README_pinned.md')
with (S/'public_fetch_manifest.json').open('x',encoding='utf-8') as f:json.dump(rows,f,indent=2)
print(json.dumps(rows,indent=2))

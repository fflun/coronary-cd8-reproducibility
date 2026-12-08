"""Download official dependency source snapshots for task-private installation."""
from pathlib import Path
import urllib.request,gzip,json,hashlib,tarfile,datetime
ROOT=Path(__file__).resolve().parents[2];RUN=ROOT/'results/HUMAN_CD8_REFERENCE_MAP_01_v1/run01';D=RUN/'sources/dependencies';D.mkdir()
rows=[]
def fetch(url,name):
 p=D/name
 with urllib.request.urlopen(url,timeout=60) as r:b=r.read(40000000)
 with p.open('xb') as f:f.write(b)
 rows.append(dict(url=url,path=str(p),bytes=len(b),sha256=hashlib.sha256(b).hexdigest(),utc=datetime.datetime.now(datetime.timezone.utc).isoformat()));return p
idx=fetch('https://cloud.r-project.org/src/contrib/PACKAGES.gz','CRAN_PACKAGES.gz')
blocks=gzip.decompress(idx.read_bytes()).decode().split('\n\n');versions={}
for b in blocks:
 fields=dict(x.split(': ',1) for x in b.splitlines() if ': ' in x and not x.startswith(' '))
 if 'Package' in fields:versions[fields['Package']]=fields['Version']
for pkg in ['umap','pracma']:
 p=fetch(f'https://cloud.r-project.org/src/contrib/{pkg}_{versions[pkg]}.tar.gz',pkg+'.tar.gz')
for pkg in ['STACAS','scGate','UCell']:
 p=fetch(f'https://codeload.github.com/carmonalab/{pkg}/tar.gz/refs/heads/master',pkg+'.tar.gz')
for p in D.glob('*.tar.gz'):
 with tarfile.open(p) as tf:
  ds=[m for m in tf.getmembers() if m.name.count('/')==1 and m.name.endswith('/DESCRIPTION')];assert len(ds)==1
  text=tf.extractfile(ds[0]).read().decode();(D/(p.stem+'.DESCRIPTION')).write_text(text,encoding='utf-8');print(p.name+'\n'+text)
with (D/'download_manifest.json').open('x') as f:json.dump(rows,f,indent=2)

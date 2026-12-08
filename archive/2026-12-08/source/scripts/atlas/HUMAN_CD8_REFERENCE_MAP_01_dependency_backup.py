"""Same-source official dependency transport backup; no installation or analysis."""
from pathlib import Path
import urllib.request,gzip,json,hashlib,datetime
ROOT=Path(__file__).resolve().parents[2];RUN=ROOT/'results/HUMAN_CD8_REFERENCE_MAP_01_v1/run01';D=RUN/'sources/dependency_backup01';D.mkdir()
rows=[]
def get(url,name):
 p=D/name
 with urllib.request.urlopen(url,timeout=45) as r:b=r.read(50000000)
 with p.open('xb') as f:f.write(b)
 rows.append(dict(url=url,path=str(p),bytes=len(b),sha256=hashlib.sha256(b).hexdigest(),utc=datetime.datetime.now(datetime.timezone.utc).isoformat()));return p
def parse(p):
 out={}
 for b in gzip.decompress(p.read_bytes()).decode().split('\n\n'):
  d=dict(x.split(': ',1) for x in b.splitlines() if ': ' in x and not x.startswith(' '))
  if 'Package' in d:out[d['Package']]=d['Version']
 return out
cran=parse(RUN/'sources/dependencies/CRAN_PACKAGES.gz')
for pkg in ['colorspace','R.utils','R.oo','R.methodsS3']:get(f'https://cloud.r-project.org/src/contrib/{pkg}_{cran[pkg]}.tar.gz',pkg+'.tar.gz')
idx=get('https://bioconductor.org/packages/3.22/bioc/src/contrib/PACKAGES.gz','Bioc3.22_PACKAGES.gz');bioc=parse(idx)
for pkg in ['SingleCellExperiment','SummarizedExperiment','BiocGenerics','S4Vectors','IRanges','GenomeInfoDb','GenomicRanges','XVector','S4Arrays','SparseArray','DelayedArray','MatrixGenerics']:
 if pkg in bioc:get(f'https://bioconductor.org/packages/3.22/bioc/src/contrib/{pkg}_{bioc[pkg]}.tar.gz',pkg+'.tar.gz')
with (D/'download_manifest.json').open('x') as f:json.dump(rows,f,indent=2)
print(json.dumps(rows))

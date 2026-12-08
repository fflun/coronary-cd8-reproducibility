from pathlib import Path
import json,hashlib,tarfile,io,gzip,re
ROOT=Path(__file__).resolve().parents[2];RUN=ROOT/'results/HUMAN_CD8_REFERENCE_MAP_01_v1/run01';D=RUN/'env_ir2'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
f=ROOT/'results/tables/HUMAN-CD8-REFERENCE-MAP-01-ENV-IR2_controller_freeze_v1.json'
assert sha(f)=='61c650e0a497a03d235d3d9c90848fda90828e23ee5d5a2c84225d317e4be2b4'
freeze=json.loads(f.read_text(encoding='utf-8'));assert len(freeze['inputs'])==202
for x in freeze['inputs']:
 p=Path(x['path']);assert sha(p)==x['sha256'] and p.stat().st_size==x['bytes'],str(p)
D.mkdir(exist_ok=False)
for n in ['sources','scripts','logs','preflight']:(D/n).mkdir()
(D/'preflight/input_pre.json').write_text(json.dumps(freeze,ensure_ascii=False,indent=2),encoding='utf-8')
def dcf(s):
 d={};key=None
 for l in s.splitlines():
  if l.startswith((' ','\t')) and key:d[key]+=' '+l.strip()
  elif ': ' in l:key,v=l.split(': ',1);d[key]=v
 return d
index={}
for p in [RUN/'env_ir1/sources/CRAN_PACKAGES.gz',RUN/'env_ir1/sources/Bioc3.22_PACKAGES.gz']:
 for b in gzip.decompress(p.read_bytes()).decode().split('\n\n'):
  e=dcf(b)
  if 'Package' in e:index[e['Package']]=e
sources=list((RUN/'env_ir1/sources').glob('*_*.tar.gz'))+[Path('C:/Users/CYZ20/Downloads')/n for n in ['SparseArray_1.10.10.tar.gz','DelayedArray_0.36.1.tar.gz','Biobase_2.70.0.tar.gz']]+list((RUN/'sources/dependencies').glob('*.tar.gz'))+[RUN/'sources/ProjecTILs_pinned.tar.gz']
rows=[]
for p in sources:
 b=p.read_bytes()
 with tarfile.open(fileobj=io.BytesIO(b),mode='r:gz') as t:
  members=t.getmembers();ds=[m for m in members if m.name.endswith('/DESCRIPTION') and m.name.count('/')==1];assert len(ds)==1
  desc=dcf(t.extractfile(ds[0]).read().decode());pkg=desc['Package']
  for m in members:
   if m.isfile():t.extractfile(m).read()
 md5=hashlib.md5(b).hexdigest();official=pkg in index and index[pkg]['Version']==desc['Version']
 if official:assert md5==index[pkg]['MD5sum'],pkg
 dest=D/'sources'/f"{pkg}_{desc['Version']}.tar.gz";assert not dest.exists();dest.write_bytes(b)
 edges=[]
 for field in ['Depends','Imports','LinkingTo']:
  for token in desc.get(field,'').split(','):
   if token.strip():edges.append({'kind':field,'requirement':token.strip()})
 rows.append({'package':pkg,'version':desc['Version'],'path':str(dest),'original_path':str(p),'sha256':sha(dest),'md5':md5,'official_index_checked':official,'description':desc,'edges':edges})
(D/'sources/package_manifest.json').write_text(json.dumps(rows,indent=2),encoding='utf-8')
print(json.dumps({'inputs_verified':202,'packages':[(r['package'],r['version']) for r in rows]}))

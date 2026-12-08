"""Bounded same-artifact transport; two workers, two attempts per missing package."""
from pathlib import Path
import sys,json,gzip,hashlib,tarfile,io,subprocess,time,datetime,urllib.request,concurrent.futures
if len(sys.argv)>1 and sys.argv[1]=='child':
 url,dest=sys.argv[2:4]
 with urllib.request.urlopen(url,timeout=40) as r,open(dest,'xb') as f:
  print(json.dumps({'final_url':r.url,'headers':dict(r.headers)}),flush=True)
  while True:
   b=r.read(65536)
   if not b:break
   f.write(b)
 sys.exit(0)
ROOT=Path(__file__).resolve().parents[2];RUN=ROOT/'results/HUMAN_CD8_REFERENCE_MAP_01_v1/run01';D=RUN/'env_ir1';D.mkdir(exist_ok=False)
for n in ['sources','logs','preflight','scripts']:(D/n).mkdir()
start=time.monotonic()
def dcf(s):
 out={};key=None
 for line in s.splitlines():
  if line.startswith((' ','\t')) and key:out[key]+=' '+line.strip()
  elif ': ' in line:key,val=line.split(': ',1);out[key]=val
 return out
indices={}
for kind,path in [('cran',RUN/'sources/dependencies/CRAN_PACKAGES.gz'),('bioc',RUN/'sources/dependency_backup01/Bioc3.22_PACKAGES.gz')]:
 indices[kind]={x['Package']:x for block in gzip.decompress(path.read_bytes()).decode().split('\n\n') if (x:=dcf(block)).get('Package')}
 (D/'sources'/path.name).write_bytes(path.read_bytes())
expected={'colorspace':'2.1-3','R.utils':'2.13.0','SparseArray':'1.10.10','DelayedArray':'0.36.1','Biobase':'2.70.0','SummarizedExperiment':'1.40.0','SingleCellExperiment':'1.32.0'}
mirror='https://mirrors.tuna.tsinghua.edu.cn/bioconductor/'
(D/'sources/mirror_authority.json').write_text(json.dumps({'official_listing':'https://bioconductor.org/about/mirrors/','mirror':mirror,'verified_utc':datetime.datetime.now(datetime.timezone.utc).isoformat()}))
def validate(path,pkg,entry):
 b=path.read_bytes();assert hashlib.md5(b).hexdigest()==entry['MD5sum'],'official MD5 mismatch'
 with tarfile.open(fileobj=io.BytesIO(b),mode='r:gz') as t:
  names=[m for m in t.getmembers() if m.name.endswith('/DESCRIPTION') and m.name.count('/')==1];assert len(names)==1
  desc=dcf(t.extractfile(names[0]).read().decode());assert desc['Package']==pkg and desc['Version']==entry['Version']
 return {'sha256':hashlib.sha256(b).hexdigest(),'md5':entry['MD5sum'],'bytes':len(b),'description':desc}
def work(pkg,version):
 kind='cran' if pkg in ['colorspace','R.utils'] else 'bioc';e=indices[kind][pkg];assert e['Version']==version
 row={'package':pkg,'version':version,'index_entry':e,'attempts':[],'status':'UNRESOLVED'}
 dest=D/'sources'/f'{pkg}_{version}.tar.gz';cached=RUN/'sources/dependency_backup01'/f'{pkg}.tar.gz'
 if cached.exists():
  try:
   row.update(validate(cached,pkg,e));dest.write_bytes(cached.read_bytes());row.update(status='VERIFIED',reused=str(cached),path=str(dest))
  except Exception as exc:row['cache_error']=str(exc)
 urls=[f'https://cloud.r-project.org/src/contrib/{pkg}_{version}.tar.gz'] if kind=='cran' else [f'https://bioconductor.org/packages/3.22/bioc/src/contrib/{pkg}_{version}.tar.gz',f'{mirror}packages/3.22/bioc/src/contrib/{pkg}_{version}.tar.gz']
 if row['status']!='VERIFIED':
  for attempt,url in enumerate(urls,1):
   if time.monotonic()-start>=480:row['budget_stop']=True;break
   partial=D/'sources'/f'{pkg}.attempt{attempt}.partial';t=time.monotonic();rec={'attempt':attempt,'url':url,'utc':datetime.datetime.now(datetime.timezone.utc).isoformat()}
   with (D/'logs'/f'{pkg}.{attempt}.stdout').open('xb') as so,(D/'logs'/f'{pkg}.{attempt}.stderr').open('xb') as se:
    try:
     p=subprocess.run([sys.executable,'-X','utf8',__file__,'child',url,str(partial)],stdout=so,stderr=se,timeout=min(120,600-(time.monotonic()-start)))
     rec['exit']=p.returncode
     if p.returncode==0:
      row.update(validate(partial,pkg,e));dest.write_bytes(partial.read_bytes());row.update(status='VERIFIED',path=str(dest))
    except Exception as exc:rec['error']=str(exc)
   rec['elapsed']=time.monotonic()-t;row['attempts'].append(rec)
   if row['status']=='VERIFIED':break
 (D/'logs'/f'{pkg}.receipt.json').write_text(json.dumps(row,indent=2));print(json.dumps({'package':pkg,'status':row['status']}),flush=True)
 return row
with concurrent.futures.ThreadPoolExecutor(max_workers=2) as pool:rows=list(pool.map(lambda kv:work(*kv),expected.items()))
result={'status':'VERIFIED' if all(x['status']=='VERIFIED' for x in rows) else 'ENVIRONMENT INPUT UNRESOLVED','elapsed':time.monotonic()-start,'max_workers':2,'rows':rows}
(D/'sources/download_manifest.json').write_text(json.dumps(result,indent=2));print(json.dumps({'status':result['status'],'elapsed':result['elapsed']}));sys.exit(0 if result['status']=='VERIFIED' else 2)

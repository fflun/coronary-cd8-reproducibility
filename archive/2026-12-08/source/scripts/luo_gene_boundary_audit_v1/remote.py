"""Read-only feature-ID inventory via existing bounded, logged SSH transport."""
from pathlib import Path
import sys,json,base64,gzip,hashlib,io,tarfile
ROOT=Path(__file__).resolve().parents[2];RUN=ROOT/'results/LUO_GENE_BOUNDARY_AUDIT_v1/run01';RUN.mkdir(parents=True,exist_ok=True)
sys.path.insert(0,str(ROOT/'scripts/luo_author_code_v1'));import transport
transport.RUN=RUN
HEAD="""from pathlib import Path
import json,os,subprocess,hashlib,gzip,base64,io,tarfile
b=Path('/home/data/t130627/coronary_Tcell');a=b/'atlas';d=a/'results/LUO_GENE_BOUNDARY_AUDIT_v1/run01'
"""
def req(tag,code,timeout=100):
 z=json.loads(transport.request(tag,code,timeout));(RUN/(tag+'.json')).write_text(json.dumps(z,ensure_ascii=False,indent=2),encoding='utf-8');return z
if sys.argv[1]=='stage':
 files={n:base64.b64encode(gzip.compress(Path(__file__).with_name(n).read_bytes())).decode() for n in ['features.R','worker.py']}
 code=HEAD+f'files={files!r}\n'+"""
assert not d.exists();d.mkdir(parents=True)
avail=int(next(x for x in Path('/proc/meminfo').read_text().splitlines() if x.startswith('MemAvailable:')).split()[1])
assert avail>110*1024**2 and len(os.sched_getaffinity(0))>=4
for n,x in files.items():(d/n).write_bytes(gzip.decompress(base64.b64decode(x)))
p=subprocess.Popen(['python3','worker.py'],cwd=d,stdout=open(d/'worker.log','x'),stderr=subprocess.STDOUT,stdin=subprocess.DEVNULL,start_new_session=True)
print(json.dumps(dict(pid=p.pid,available_kB=avail,load=os.getloadavg(),phase='synthetic preflight then read-only feature metadata')))
"""
 print(req('01_stage',code))
elif sys.argv[1]=='status':
 code=HEAD+"""
names=['preflight.json','preflight_exit.json','features_done.json','extract_exit.json','preflight.log','extract.log','worker.log']
print(json.dumps({n:(d/n).read_text(errors='replace')[-2400:] for n in names if (d/n).exists()}))
"""
 print(json.dumps(req('status_'+sys.argv[2],code),ensure_ascii=False,indent=2))
elif sys.argv[1]=='collect':
 code=HEAD+"""
assert (d/'features_done.json').exists()
buf=io.BytesIO();manifest=[]
with tarfile.open(fileobj=buf,mode='w:gz') as t:
 for f in d.rglob('*'):
  if not f.is_file():continue
  data=f.read_bytes();n=str(f.relative_to(d));manifest.append(dict(name=n,bytes=len(data),sha256=hashlib.sha256(data).hexdigest()));t.add(f,arcname=n,recursive=False)
data=buf.getvalue();print(json.dumps(dict(manifest=manifest,data=base64.b64encode(data).decode(),sha256=hashlib.sha256(data).hexdigest())))
"""
 z=req('collect',code,180);data=base64.b64decode(z.pop('data'));assert hashlib.sha256(data).hexdigest()==z['sha256'];dest=RUN/'remote';dest.mkdir(exist_ok=False)
 with tarfile.open(fileobj=io.BytesIO(data),mode='r:gz') as t:t.extractall(dest,filter='data')
 assert all(hashlib.sha256((dest/x['name']).read_bytes()).hexdigest()==x['sha256'] for x in z['manifest'])
 (RUN/'remote_manifest.json').write_text(json.dumps(z,indent=2));print('Collected',len(z['manifest']),'files; SHA verified')

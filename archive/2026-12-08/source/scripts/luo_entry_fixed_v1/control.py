from pathlib import Path
import sys,json,hashlib,gzip,base64,tarfile,io
ROOT=Path(__file__).resolve().parents[2];R=ROOT/'results/LUO_ENTRY_FIXED_v1/run01'
sys.path.insert(0,str(ROOT/'scripts/luo_author_code_v1'));import transport
transport.RUN=R
def req(tag,code,timeout=100):
 z=json.loads(transport.request(tag,code,timeout));(R/(tag+'.json')).write_text(json.dumps(z,ensure_ascii=False,indent=2),encoding='utf-8');return z
HEAD="""from pathlib import Path
import os,json,hashlib,subprocess,gzip,base64
a=Path('/home/data/t130627/coronary_Tcell/atlas');d=a/'results/LUO_ENTRY_FIXED_v1/run01';p=a/'results/LUO_MAPPING_FIXED_v1/run01'
"""
if sys.argv[1]=='stage':
 names=['config.json','selected_features.csv','baseline_members.csv','MINUS642_members.csv','PLUS6_members.csv','six_metadata.csv','six_existing_RNA_counts.csv','h30_pipeline_source.R']
 files={n:R/n for n in names};files.update({n:Path(__file__).with_name(n) for n in ['pipeline.R','worker.py']});payload={n:base64.b64encode(gzip.compress(q.read_bytes())).decode() for n,q in files.items()}
 code=HEAD+f'payload={payload!r}\n'+"""
assert not d.exists(),'Existing run; no duplicate launch'
assert json.loads((p/'complete.json').read_text())['status']=='COMPLETE'
avail=int(next(v for v in Path('/proc/meminfo').read_text().splitlines() if v.startswith('MemAvailable:')).split()[1])
assert avail>110*1024**2 and len(os.sched_getaffinity(0))>=8 and os.getloadavg()[0]<os.cpu_count()
d.mkdir(parents=True)
for n,v in payload.items():(d/n).write_bytes(gzip.decompress(base64.b64decode(v)))
py=json.loads((a/'results/LUO_UMAP_SEPARATION_v1/run01/config.json').read_text())['python']
j=subprocess.Popen(['python3','worker.py'],cwd=d,env=dict(os.environ,RETICULATE_PYTHON=py),stdout=open(d/'worker.log','x'),stderr=subprocess.STDOUT,stdin=subprocess.DEVNULL,start_new_session=True)
print(json.dumps(dict(pid=j.pid,available_kB=avail,load=os.getloadavg(),phase='synthetic preflight -> extraction -> two isolated entry fits')))
"""
 print(req('01_stage',code))
elif sys.argv[1]=='status':
 code=HEAD+"""
names=['preflight.json','preflight_exit.json','extract_done.json','extract_exit.json','MINUS642_done.json','MINUS642_exit.json','PLUS6_done.json','PLUS6_exit.json','complete.json']
o={n:(d/n).read_text() for n in names if (d/n).exists()}
for n in ['preflight.log','extract.log','MINUS642.log','PLUS6.log','worker.log']:
 if (d/n).exists():o[n]='\\n'.join(l for l in (d/n).read_text(errors='replace').splitlines() if not l.startswith(('0%','****','[----','Epochs completed')))[-1600:]
print(json.dumps(o))
"""
 print(json.dumps(req('status_'+sys.argv[2],code),ensure_ascii=False,indent=2))
elif sys.argv[1]=='collect':
 code=HEAD+"""
import tarfile,io
assert (d/'complete.json').exists()
buf=io.BytesIO();manifest=[]
with tarfile.open(fileobj=buf,mode='w:gz') as t:
 for f in d.iterdir():
  if not f.is_file() or f.suffix=='.rds' or f.name.startswith('synthetic') or f.name.endswith('_members.csv'):continue
  data=f.read_bytes();manifest.append(dict(name=f.name,bytes=len(data),sha256=hashlib.sha256(data).hexdigest()));t.add(f,arcname=f.name,recursive=False)
data=buf.getvalue();print(json.dumps(dict(manifest=manifest,sha256=hashlib.sha256(data).hexdigest(),data=base64.b64encode(data).decode())))
"""
 z=req('collect_final',code,180);data=base64.b64decode(z.pop('data'));assert hashlib.sha256(data).hexdigest()==z['sha256']
 dest=R/'remote';dest.mkdir(exist_ok=False)
 with tarfile.open(fileobj=io.BytesIO(data),mode='r:gz') as t:t.extractall(dest,filter='data')
 assert all(hashlib.sha256((dest/v['name']).read_bytes()).hexdigest()==v['sha256'] for v in z['manifest'])
 (R/'remote_manifest.json').write_text(json.dumps(z,indent=2));print('Collected and SHA verified',len(z['manifest']),'files')

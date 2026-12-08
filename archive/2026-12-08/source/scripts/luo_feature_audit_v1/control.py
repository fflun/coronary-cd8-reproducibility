"""Task-local logged transport. No scientific job replay; reuse established SSH policy."""
from pathlib import Path
import sys, json, gzip, base64, hashlib, tarfile, io
ROOT=Path(__file__).resolve().parents[2]
RUN=ROOT/'results/LUO_FEATURE_SPACE_AUDIT_v1/run01'
RUN.mkdir(parents=True,exist_ok=True)
sys.path.insert(0,str(ROOT/'scripts/luo_author_code_v1'))
import transport
transport.RUN=RUN

def request(tag,code,timeout=100):
    data=json.loads(transport.request(tag,code,timeout))
    (RUN/(tag+'.json')).write_text(json.dumps(data,ensure_ascii=False,indent=2),encoding='utf-8')
    return data

HEAD="""from pathlib import Path
import os,json,subprocess,hashlib,gzip,base64
a=Path('/home/data/t130627/coronary_Tcell/atlas');d=a/'results/LUO_FEATURE_SPACE_AUDIT_v1/run01'
"""
if __name__=='__main__' and sys.argv[1]=='probe':
    code="""
from pathlib import Path
import os,json
b=Path('/home/data/t130627/coronary_Tcell');a=b/'atlas'
paths=[b/'GSE314596_integrated_annotated.rds',a/'objects/GSE314596_slim.rds',
       a/'objects/atlas_CD8_only_provisional_v1.rds',a/'results/LUO_UPSTREAM_RECOMPUTE_v1/run01/luo_upstream_v1.rds',
       a/'results/LUO_TNK_PARENT_v1/run01/context.rds',a/'results/LUO_UPSTREAM_RECOMPUTE_v1/run01/task_library',
       a/'results/LUO_UPSTREAM_RECOMPUTE_v1/run01/preflight.json']
items=[]
for p in paths:
 items.append(dict(path=str(p),exists=p.exists(),bytes=p.stat().st_size if p.is_file() else None))
dirs={}
for p in [b,b/'GSE314596',a/'objects']:
 if p.is_dir():
  dirs[str(p)]=[dict(name=f.name,bytes=f.stat().st_size if f.is_file() else None) for f in p.iterdir() if '314596' in f.name or 'feature' in f.name.lower() or 'gene' in f.name.lower()]
pycfg=json.loads((a/'results/LUO_UMAP_SEPARATION_v1/run01/config.json').read_text())
print(json.dumps(dict(paths=items,dirs=dirs,python=pycfg['python'],Rscript='/usr/local/bin/Rscript',affinity=len(os.sched_getaffinity(0)),load=os.getloadavg(),memory=[s for s in Path('/proc/meminfo').read_text().splitlines() if s.startswith(('MemAvailable:','MemTotal:'))])))
"""
    print(json.dumps(request('01_probe',code),ensure_ascii=False,indent=2))
elif __name__=='__main__' and sys.argv[1]=='stage':
    files={n:RUN/n for n in ['config.json','context.csv','h30_pipeline_source.R']}
    files.update({n:Path(__file__).with_name(n) for n in ['pipeline.R','worker.py']})
    payload={n:base64.b64encode(gzip.compress(p.read_bytes())).decode() for n,p in files.items()}
    code=HEAD+f'payload={payload!r}\n'+"""
assert not d.exists(),'Existing run; no duplicate launch'
d.mkdir(parents=True)
for n,v in payload.items():(d/n).write_bytes(gzip.decompress(base64.b64decode(v)))
py=json.loads((a/'results/LUO_UMAP_SEPARATION_v1/run01/config.json').read_text())['python']
env=dict(os.environ,RETICULATE_PYTHON=py)
j=subprocess.Popen(['python3','worker.py','preflight'],cwd=d,env=env,stdout=open(d/'preflight_worker.log','x'),stderr=subprocess.STDOUT,stdin=subprocess.DEVNULL,start_new_session=True)
print(json.dumps(dict(pid=j.pid,phase='synthetic_preflight_only')))
"""
    print(request('02_stage_preflight',code))
elif __name__=='__main__' and sys.argv[1]=='repair_preflight':
    data=base64.b64encode(gzip.compress(Path(__file__).with_name('pipeline.R').read_bytes())).decode()
    code=HEAD+f'data={data!r}\n'+"""
assert json.loads((d/'preflight_exit.json').read_text())['exit_code']!=0
assert not (d/'extract_worker.log').exists()
archive=d/'failed_preflight01';archive.mkdir(exist_ok=False)
for f in list(d.iterdir()):
 if f.is_file() and (f.name.startswith(('preflight','synthetic_')) or f.name=='pipeline.R'):f.rename(archive/f.name)
(d/'pipeline.R').write_bytes(gzip.decompress(base64.b64decode(data)))
rec=dict(reason='Synthetic feature underscores converted by Seurat; use compatible SYNG names',scientific_parameters_changed=False,real_data_read=False,old_sha=hashlib.sha256((archive/'pipeline.R').read_bytes()).hexdigest(),new_sha=hashlib.sha256((d/'pipeline.R').read_bytes()).hexdigest())
(d/'technical_repair01.json').write_text(json.dumps(rec,indent=2))
py=json.loads((a/'results/LUO_UMAP_SEPARATION_v1/run01/config.json').read_text())['python']
j=subprocess.Popen(['python3','worker.py','preflight'],cwd=d,env=dict(os.environ,RETICULATE_PYTHON=py),stdout=open(d/'preflight_worker.log','x'),stderr=subprocess.STDOUT,stdin=subprocess.DEVNULL,start_new_session=True)
print(json.dumps(dict(pid=j.pid,repair=rec)))
"""
    print(request('03_preflight_name_repair',code))
elif __name__=='__main__' and sys.argv[1]=='launch':
    phase=sys.argv[2];assert phase in ['extract','fits']
    code=HEAD+f'phase={phase!r}\n'+"""
assert json.loads((d/'preflight.json').read_text())['status']=='PREFLIGHT_PASS'
assert not (d/(phase+'_worker.log')).exists(),'Do not repeat stage'
avail=int(next(l for l in Path('/proc/meminfo').read_text().splitlines() if l.startswith('MemAvailable:')).split()[1])
assert avail>110*1024**2 and len(os.sched_getaffinity(0))>=8 and os.getloadavg()[0]<os.cpu_count()
if phase=='fits':assert (d/'extract_done.json').is_file()
py=json.loads((a/'results/LUO_UMAP_SEPARATION_v1/run01/config.json').read_text())['python']
j=subprocess.Popen(['python3','worker.py',phase],cwd=d,env=dict(os.environ,RETICULATE_PYTHON=py),stdout=open(d/(phase+'_worker.log'),'x'),stderr=subprocess.STDOUT,stdin=subprocess.DEVNULL,start_new_session=True)
print(json.dumps(dict(pid=j.pid,phase=phase,memory_available_kB=avail,load=os.getloadavg())))
"""
    print(request('launch_'+phase,code))
elif __name__=='__main__' and sys.argv[1]=='status':
    code=HEAD+"""
names=['preflight.json','preflight_exit.json','extract_done.json','extract_exit.json','COMMON_done.json','COMMON_exit.json','FULL_done.json','FULL_exit.json','fits_complete.json']
out={n:(d/n).read_text() for n in names if (d/n).is_file()}
for n in ['preflight.log','extract.log','COMMON.log','FULL.log','preflight_worker.log','extract_worker.log','fits_worker.log']:
 if (d/n).is_file():out[n]='\\n'.join(l for l in (d/n).read_text(errors='replace').splitlines() if not l.startswith(('0%','[----','****')))[-1800:]
print(json.dumps(out))
"""
    print(json.dumps(request('status_'+sys.argv[2],code),ensure_ascii=False,indent=2))
elif __name__=='__main__' and sys.argv[1]=='collect':
    stage=sys.argv[2]
    code=HEAD+"""
import io,tarfile
files=[f for f in d.iterdir() if f.is_file() and f.suffix!='.rds' and f.name!='context.csv' and not f.name.startswith('synthetic_')]
buf=io.BytesIO();manifest=[]
with tarfile.open(fileobj=buf,mode='w:gz') as t:
 for f in files:
  data=f.read_bytes();manifest.append(dict(name=f.name,bytes=len(data),sha256=hashlib.sha256(data).hexdigest()));t.add(f,arcname=f.name,recursive=False)
data=buf.getvalue();print(json.dumps(dict(manifest=manifest,data=base64.b64encode(data).decode(),sha256=hashlib.sha256(data).hexdigest())))
"""
    z=request('collect_'+stage,code,180)
    data=base64.b64decode(z['data']);assert hashlib.sha256(data).hexdigest()==z['sha256']
    dest=RUN/('collected_'+stage);dest.mkdir(exist_ok=False)
    with tarfile.open(fileobj=io.BytesIO(data),mode='r:gz') as t:t.extractall(dest,filter='data')
    for f in z['manifest']:assert hashlib.sha256((dest/f['name']).read_bytes()).hexdigest()==f['sha256']
    print(stage,len(z['manifest']),'files SHA verified')

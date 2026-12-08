from pathlib import Path
import sys,json,gzip,base64,hashlib
ROOT=Path(__file__).resolve().parents[2];RUN=ROOT/'results/LUO_TNK_PARENT_v1/run01';RUN.mkdir(parents=True,exist_ok=True)
sys.path.insert(0,str(ROOT/'scripts/luo_author_code_v1'));import transport
transport.RUN=RUN
header="""from pathlib import Path
import os,json,subprocess,gzip,base64,hashlib
a=Path('/home/data/t130627/coronary_Tcell/atlas');d=a/'results/LUO_TNK_PARENT_v1/run01'
"""
def req(tag,code):
    z=json.loads(transport.request(tag,header+code,120));(RUN/(tag+'.json')).write_text(json.dumps(z,ensure_ascii=False,indent=2),encoding='utf-8');return z
mode=sys.argv[1]
if mode=='launch':
    files=[Path(__file__).with_name(n) for n in ['pipeline.R','worker.py']]+[RUN/'config.json']
    payload={p.name:base64.b64encode(gzip.compress(p.read_bytes())).decode() for p in files}
    print(req('01_launch_preflight',f'payload={payload!r}\n'+"""
assert not d.exists(),'Existing run: inspect it; never restart'
assert len(os.sched_getaffinity(0))>=8 and os.getloadavg()[0]<os.cpu_count()
assert int(next(l for l in Path('/proc/meminfo').read_text().splitlines() if l.startswith('MemAvailable:')).split()[1])>100*1024**2
d.mkdir(parents=True)
for n,v in payload.items():(d/n).write_bytes(gzip.decompress(base64.b64decode(v)))
env=dict(os.environ,RETICULATE_PYTHON=json.loads((a/'results/LUO_UMAP_SEPARATION_v1/run01/config.json').read_text())['python'])
j=subprocess.Popen(['python3','worker.py','preflight'],cwd=d,env=env,stdout=open(d/'preflight_worker.log','x'),stderr=subprocess.STDOUT,stdin=subprocess.DEVNULL,start_new_session=True)
print(json.dumps(dict(pid=j.pid,load=os.getloadavg(),memory=next(l for l in Path('/proc/meminfo').read_text().splitlines() if l.startswith('MemAvailable:')),phase='synthetic_preflight_only')))
"""))
elif mode=='status':
    z=req('status_'+sys.argv[2],"""
names=['extract.log','extract_done.json','extract_exit.json','human.log','human_done.json','human_exit.json','mouse.log','mouse_done.json','mouse_exit.json','science_worker.log','science_finished.json'] if (d/'science_worker.log').exists() else ['preflight.json','preflight_worker.log','preflight01/preflight.log','preflight01/preflight_exit.json']
data={}
for n in names:
 if not (d/n).is_file():continue
 txt=(d/n).read_text(errors='replace')
 if n.endswith('.log'):txt='\\n'.join(l for l in txt.splitlines() if not l.startswith(('0%','[----','*****')))
 data[n]=txt[-1400:]
print(json.dumps(data))
""");print(json.dumps(z,ensure_ascii=False,indent=2))
elif mode=='science':
    print(req('02_launch_science',"""
assert json.loads((d/'preflight.json').read_text())['status']=='PREFLIGHT_PASS'
assert not (d/'science_worker.log').exists(),'No duplicate launch'
env=dict(os.environ,RETICULATE_PYTHON=json.loads((a/'results/LUO_UMAP_SEPARATION_v1/run01/config.json').read_text())['python'])
j=subprocess.Popen(['python3','worker.py','science'],cwd=d,env=env,stdout=open(d/'science_worker.log','x'),stderr=subprocess.STDOUT,stdin=subprocess.DEVNULL,start_new_session=True)
print(json.dumps(dict(pid=j.pid,phase='parent_extract_then_two_arms')))
"""))
elif mode=='get':
    name=sys.argv[2];z=req('get_'+name.replace('/','_'),f"f=d/{name!r};data=f.read_bytes();print(json.dumps(dict(sha=hashlib.sha256(data).hexdigest(),data=base64.b64encode(gzip.compress(data)).decode())))")
    b=gzip.decompress(base64.b64decode(z['data']));assert hashlib.sha256(b).hexdigest()==z['sha'];p=RUN/'remote'/name;p.parent.mkdir(parents=True,exist_ok=True);p.write_bytes(b);print(name,len(b),'verified')
elif mode=='evidence':
    files={n:Path(__file__).with_name(n) for n in ['adt.R','diagnostics.py','evidence_worker.py']}
    files.update({'entry.csv':ROOT/'results/tables/atlas_CD8_entry_reviewed_v1.csv','old_H30.csv':ROOT/'results/LUO_UPSTREAM_RECOMPUTE_v1/run01/remote/cell_comparison.csv','protein_panel_presence.csv':ROOT/'results/HUMAN_GSE314596_ADT_RNA_01_v1/remote/prepare01/panel_presence.csv'})
    payload={n:base64.b64encode(gzip.compress(p.read_bytes())).decode() for n,p in files.items()}
    print(req('03_evidence_launch',f'payload={payload!r}\n'+"""
assert (d/'science_finished.json').is_file() and not (d/'evidence_worker.log').exists()
for n,v in payload.items():
 assert not (d/n).exists()
 (d/n).write_bytes(gzip.decompress(base64.b64decode(v)))
py=json.loads((a/'results/LUO_UMAP_SEPARATION_v1/run01/config.json').read_text())['python']
env=dict(os.environ,RETICULATE_PYTHON=py,OPENBLAS_NUM_THREADS='4',OMP_NUM_THREADS='4',MKL_NUM_THREADS='4',NUMBA_NUM_THREADS='1')
j=subprocess.Popen(['taskset','-c',','.join(map(str,sorted(os.sched_getaffinity(0))[:4])),py,'evidence_worker.py'],cwd=d,env=env,stdout=open(d/'evidence_worker.log','x'),stderr=subprocess.STDOUT,stdin=subprocess.DEVNULL,start_new_session=True)
print(json.dumps(dict(pid=j.pid,phase='ADT_then_diagnostics')))
"""))
elif mode=='evidence_status':
    z=req('evidence_status_'+sys.argv[2],"""
names=['evidence_worker.log','diagnostic_preflight.json','ADT.log','ADT_exit.json','adt_done.json','diagnostics.log','diagnostics_exit.json','diagnostics/complete.json','evidence_finished.json']
print(json.dumps({n:(d/n).read_text(errors='replace')[-2200:] for n in names if (d/n).is_file()}))
""");print(json.dumps(z,ensure_ascii=False,indent=2))
elif mode=='collect':
    stage=sys.argv[2]
    z=req('collect_'+stage,"""
import io,tarfile
files=[]
for f in d.rglob('*'):
 if not f.is_file() or f.is_symlink():continue
 rel=f.relative_to(d)
 if 'preflight01' in rel.parts and f.name not in ['preflight_sessionInfo.txt','installed_interfaces.txt']:continue
 if f.suffix in ['.rds','.npz'] or f.name in ['entry.csv','old_H30.csv']:continue
 if f.name.endswith('_pca.csv.gz') or f.name.endswith('_harmony.csv.gz'):continue
 if f.name.endswith('_all_gene_markers.csv.gz'):continue
 files.append(f)
buf=io.BytesIO()
manifest=[]
with tarfile.open(fileobj=buf,mode='w:gz') as tar:
 for f in files:
  data=f.read_bytes();n=str(f.relative_to(d));manifest.append(dict(name=n,sha256=hashlib.sha256(data).hexdigest(),bytes=len(data)));tar.add(f,arcname=n,recursive=False)
data=buf.getvalue();print(json.dumps(dict(manifest=manifest,data=base64.b64encode(data).decode(),sha=hashlib.sha256(data).hexdigest())))
""")
    import tarfile,io
    b=base64.b64decode(z['data']);assert hashlib.sha256(b).hexdigest()==z['sha'];dest=RUN/('collected_'+stage);dest.mkdir(exist_ok=False)
    with tarfile.open(fileobj=io.BytesIO(b),mode='r:gz') as tf:tf.extractall(dest,filter='data')
    for f in z['manifest']:assert hashlib.sha256((dest/f['name']).read_bytes()).hexdigest()==f['sha256']
    (RUN/('manifest_'+stage+'.json')).write_text(json.dumps(z['manifest'],indent=2));print(stage,len(z['manifest']),'files verified')

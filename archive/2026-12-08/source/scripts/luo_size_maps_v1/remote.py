from pathlib import Path
import sys,base64,json,gzip,hashlib
root=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(root/'scripts/luo_author_code_v1'))
import transport
run=root/'results/LUO_SIZE_MAPS_v1/run01';transport.RUN=run
def req(tag,code,timeout=90):
    try:raw=transport.request(tag,code,timeout)
    except RuntimeError:
        f=run/'logs'/tag
        if 'debug1: Exit status 0' not in (f/'1_stderr.log').read_text(errors='replace'):raise
        raw=(f/'1_stdout.log').read_bytes()
    return json.loads(raw)
pref="""import json,os,subprocess,base64,shutil,gzip,hashlib,resource
from pathlib import Path
base=Path('/home/data/t130627/coronary_Tcell/atlas/results')
p=base/'LUO_UPSTREAM_RECOMPUTE_v1/run01';d=base/'LUO_SIZE_MAPS_v1/run01'
"""
if sys.argv[1]=='go':
    specs={'draw4000.csv':run/'draw4000.csv','subset.R':Path(__file__).with_name('subset.R')}
    payload={k:base64.b64encode(v.read_bytes()).decode() for k,v in specs.items()}
    print(req('launch',pref+f'payload={payload!r}\n'+"""
assert os.getloadavg()[0]<os.cpu_count()
d.mkdir(parents=True,exist_ok=False)
for f in ['pipeline.R','resolved_config.json','environment_install_current.json','task_library']:(d/f).symlink_to(p/f)
for f,b in payload.items():(d/f).write_bytes(base64.b64decode(b))
env=os.environ.copy();env.update(OPENBLAS_NUM_THREADS='4',OMP_NUM_THREADS='4',MKL_NUM_THREADS='4',NUMBA_NUM_THREADS='1',RETICULATE_PYTHON=json.loads((base/'LUO_UMAP_SEPARATION_v1/run01/config.json').read_text())['python'])
def limit():
 os.sched_setaffinity(0,sorted(os.sched_getaffinity(0))[:4]);resource.setrlimit(resource.RLIMIT_AS,(24*1024**3,24*1024**3))
cmd="import subprocess,json; from pathlib import Path; a=subprocess.call(['/usr/local/bin/Rscript','pipeline.R','preflight','.']); b=subprocess.call(['/usr/local/bin/Rscript','subset.R']) if a==0 else None; Path('exit.json').write_text(json.dumps({'preflight':a,'science':b}))"
job=subprocess.Popen(['python3','-c',cmd],cwd=d,env=env,preexec_fn=limit,start_new_session=True,stdin=subprocess.DEVNULL,stdout=open(d/'session.log','x'),stderr=subprocess.STDOUT)
print(json.dumps(dict(pid=job.pid)))
"""))
elif sys.argv[1]=='status':
    print(req('check'+sys.argv[2],pref+"""print(json.dumps({'exit':(d/'exit.json').read_text() if (d/'exit.json').exists() else None,'log':(d/'session.log').read_text(errors='replace')[-480:]}))"""))
else:
    for f in ['fit4000.csv','subset_receipt.json','preflight.json','exit.json']:
        z=req('get_'+f,pref+f"b=(d/{f!r}).read_bytes();print(json.dumps(dict(sha=hashlib.sha256(b).hexdigest(),data=base64.b64encode(gzip.compress(b)).decode())))")
        b=gzip.decompress(base64.b64decode(z['data']));assert hashlib.sha256(b).hexdigest()==z['sha'];(run/f).write_bytes(b)

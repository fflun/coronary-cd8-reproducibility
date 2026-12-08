import sys,base64,gzip,json,hashlib
from pathlib import Path
root=Path(__file__).resolve().parents[2];task='LUO_HVG_LAMBDA_v1'
sys.path.insert(0,str(root/'scripts/luo_author_code_v1'));import transport
run=root/'results'/task/'run01';transport.RUN=run
pref="""from pathlib import Path
import os,subprocess,json,base64,gzip,hashlib
base=Path('/home/data/t130627/coronary_Tcell/atlas/results')
p=base/'LUO_UPSTREAM_RECOMPUTE_v1/run01';d=base/'LUO_HVG_LAMBDA_v1/run01'
"""
def req(tag,code):
    try:raw=transport.request(tag,pref+code,120)
    except RuntimeError:
        f=run/'logs'/tag
        if 'debug1: Exit status 0' not in (f/'1_stderr.log').read_text(errors='replace'):raise
        raw=(f/'1_stdout.log').read_bytes()
    return json.loads(raw)
if sys.argv[1]=='go':
    import pandas as pd
    run.mkdir(parents=True,exist_ok=False)
    cells=pd.read_csv(root/'results/LUO_CD4_BOUNDARY_v1/run01/exports/refit.csv',usecols=['barcode']).merge(pd.read_csv(root/'results/LUO_UPSTREAM_RECOMPUTE_v1/run01/remote/cell_comparison.csv',usecols=['barcode','dataset','sample_batch']),on='barcode',validate='one_to_one')
    assert len(cells)==15681;cells.to_csv(run/'cells.csv',index=False)
    payload={s.name:base64.b64encode(gzip.compress(s.read_bytes())).decode() for s in [run/'cells.csv',Path(__file__).with_name('arm.R'),Path(__file__).with_name('worker.py')]}
    print(req('launch',f'payload={payload!r}\n'+"""
assert os.getloadavg()[0]<os.cpu_count() and len(os.sched_getaffinity(0))>=8
assert int(next(l for l in Path('/proc/meminfo').read_text().splitlines() if l.startswith('MemAvailable:')).split()[1])>48*1024**2
d.mkdir(parents=True,exist_ok=False)
for f in ['pipeline.R','resolved_config.json','environment_install_current.json','task_library']:(d/f).symlink_to(p/f)
for n,v in payload.items():(d/n).write_bytes(gzip.decompress(base64.b64decode(v)))
env=dict(os.environ,RETICULATE_PYTHON=json.loads((base/'LUO_UMAP_SEPARATION_v1/run01/config.json').read_text())['python'])
j=subprocess.Popen(['python3','worker.py'],cwd=d,env=env,start_new_session=True,stdin=subprocess.DEVNULL,stdout=open(d/'worker.log','x'),stderr=subprocess.STDOUT);print(json.dumps({'pid':j.pid}))
"""))
elif sys.argv[1]=='status':
    print(req('check'+sys.argv[2],"""print(json.dumps({str(f.relative_to(d)):f.read_text(errors='replace')[-350:] for f in [d/'worker.log',d/'run.log',d/'exit.json',d/'finished.json',d/'balanced/run.log',d/'automatic/run.log',d/'balanced/exit.json',d/'automatic/exit.json'] if f.exists()}))"""))
else:
    for f in ['finished.json','preflight.json','balanced/fit.csv','balanced/hvg.csv','balanced/source_ranks.csv','balanced/done.json','automatic/fit.csv','automatic/hvg.csv','automatic/done.json','automatic/run.log','balanced/run.log','run.log','balanced/exit.json','automatic/exit.json']:
        z=req('get_'+f.replace('/','_'),f"b=(d/{f!r}).read_bytes();print(json.dumps(dict(sha=hashlib.sha256(b).hexdigest(),data=base64.b64encode(gzip.compress(b)).decode())))")
        b=gzip.decompress(base64.b64decode(z['data']));assert hashlib.sha256(b).hexdigest()==z['sha'];path=run/f;path.parent.mkdir(parents=True,exist_ok=True);path.write_bytes(b)


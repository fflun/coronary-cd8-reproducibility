from remote import call
from pathlib import Path
import base64
s=Path(__file__).with_name('contrast.R').read_text(encoding='utf-8-sig').replace('x <- fit_upstream(x); x <- fit_umap(x)',"x <- fit_upstream(x); saveRDS(x,'after_graph.rds'); x <- fit_umap(x)")
extra="""
import numpy as np, umap, joblib
x=np.random.default_rng(20260827).normal(size=(4500,30)).astype('float32')
assert joblib.cpu_count()<=4
z=umap.UMAP(n_neighbors=30,n_epochs=12,metric='cosine',random_state=20260827,min_dist=.3).fit_transform(x)
assert z.shape==(4500,2) and np.isfinite(z).all()
"""
worker="""
import os,resource,subprocess,json,sys
from pathlib import Path
a=Path.cwd(); d=a.parent
resource.setrlimit(resource.RLIMIT_AS,(24*1024**3,24*1024**3))
os.sched_setaffinity(0,sorted(os.sched_getaffinity(0))[:4])
os.environ.update(OPENBLAS_NUM_THREADS='4',MKL_NUM_THREADS='4',OMP_NUM_THREADS='4',NUMBA_NUM_THREADS='1')
for name,cmd in [('large_preflight',[os.environ['RETICULATE_PYTHON'],'large_preflight.py']),('compute',['/usr/local/bin/Rscript','contrast.R',str(a),sys.argv[1]])]:
    with open(name+'.log','x') as log:
        rc=subprocess.call(cmd,stdout=log,stderr=subprocess.STDOUT)
    (a/(name+'_exit.json')).write_text(json.dumps(dict(rc=rc,cores=sorted(os.sched_getaffinity(0)))))
    if rc: sys.exit(rc)
"""
print(call('repair_launch',f"import base64\nfiles={dict([ (k,base64.b64encode(v.encode()).decode()) for k,v in [('contrast.R',s),('large_preflight.py',extra),('worker.py',worker)]])!r}\n"+"""
assert "DummyProcess" in (d/'compute.log').read_text() and not (d/'done.json').exists()
a=d/'attempt02';a.mkdir(exist_ok=False)
for name in ['preflight.json','pipeline.R','resolved_config.json','environment_install_current.json','task_library','candidate642.csv']: (a/name).symlink_to(d/name)
for name,val in files.items(): (a/name).write_bytes(base64.b64decode(val))
env=os.environ.copy();env['RETICULATE_PYTHON']=json.loads((q/'config.json').read_text())['python']
j=subprocess.Popen(['python3','worker.py',str(q)],cwd=a,env=env,stdout=open(a/'worker.log','x'),stderr=subprocess.STDOUT,start_new_session=True,stdin=subprocess.DEVNULL)
print(json.dumps(dict(pid=j.pid,stage='large synthetic preflight then real run')))
"""))

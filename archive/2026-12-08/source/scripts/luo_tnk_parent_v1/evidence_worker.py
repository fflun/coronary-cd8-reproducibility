from pathlib import Path
import os,json,subprocess,time,hashlib,ast
import numpy as np,pandas as pd
from scipy.spatial import cKDTree,distance
from scipy.stats import spearmanr
from sklearn.metrics import silhouette_score
d=Path.cwd();env=dict(os.environ,R_LIBS_USER='/home/data/t130627/R_libs',NUMBA_NUM_THREADS='1',OPENBLAS_NUM_THREADS='4',OMP_NUM_THREADS='4',MKL_NUM_THREADS='4');cores=sorted(os.sched_getaffinity(0))[:4]
# Exercise actual diagnostic functions without executing module-level real-data reads.
tree=ast.parse((d/'diagnostics.py').read_text());defs=[x for x in tree.body if isinstance(x,ast.FunctionDef) and x.name in ['knn','silhouette']]
exec(compile(ast.Module(body=defs,type_ignores=[]),'synthetic_functions','exec'))
x=np.random.default_rng(7).normal(size=(90,30));nn=knn(x)
brute=np.argsort(distance.cdist(x,x),axis=1)[:,1:21];assert np.array_equal(nn,brute)
assert np.isfinite(silhouette(x,np.repeat([0,1,2],30)))
assert abs(np.log2((1+3)/(3+7)*1e6+1)-np.log2(400001))<1e-12
assert pd.Series(['LUO_V1_C7','LUO_V1_C12']).str.extract(r'^LUO_V1_C(\d+)$',expand=False).astype(int).tolist()==[7,12]
(d/'diagnostic_preflight.json').write_text(json.dumps(dict(status='PASS',synthetic_only=True,n=90,exact_neighbor_bruteforce_equal=True,script_sha=hashlib.sha256((d/'diagnostics.py').read_bytes()).hexdigest())))
def run(name,cmd):
    cmd=['taskset','-c',','.join(map(str,cores)),'prlimit','--as='+str(24*1024**3)]+cmd
    with (d/(name+'.log')).open('x') as f:rc=subprocess.call(cmd,cwd=d,env=env,stdout=f,stderr=subprocess.STDOUT)
    (d/(name+'_exit.json')).write_text(json.dumps(dict(rc=rc,cpu=cores,memory_GiB=24)))
    if rc:raise RuntimeError(name+' failed')
assert json.loads((d/'science_finished.json').read_text())['status']=='TWO_ARMS_COMPLETE'
run('ADT',['/usr/local/bin/Rscript','--vanilla','adt.R',str(d)])
run('diagnostics',[os.environ['RETICULATE_PYTHON'],'diagnostics.py'])
(d/'evidence_finished.json').write_text(json.dumps(dict(status='EVIDENCE_COMPLETE')))

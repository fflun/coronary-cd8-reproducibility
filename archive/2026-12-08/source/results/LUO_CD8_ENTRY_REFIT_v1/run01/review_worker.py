
import os,resource,subprocess,json,time,sys
from pathlib import Path
d=Path.cwd();resource.setrlimit(resource.RLIMIT_AS,(24*1024**3,24*1024**3));os.sched_setaffinity(0,sorted(os.sched_getaffinity(0))[:4]);os.environ.update(OPENBLAS_NUM_THREADS='4',OMP_NUM_THREADS='4',MKL_NUM_THREADS='4')
pre="import numpy as np;from scipy.spatial import cKDTree;from scipy.stats import spearmanr;from sklearn.metrics import adjusted_rand_score; x=np.array([[0.,0.],[1.,0.],[3.,0.]]);assert cKDTree(x).query(x,k=2,workers=4)[1][0,1]==1;assert spearmanr([1,2,3],[1,2,3]).statistic==1;assert adjusted_rand_score([0,0,1],[1,1,0])==1;print('DIAGNOSTIC_SYNTHETIC_PASS')"
for name,cmd in [('review_preflight',[sys.argv[1],'-c',pre]),('assess',[sys.argv[1],'review_assess.py']),('supplement',[sys.argv[1],'review_supplement.py'])]:
 with open(name+'.log','x') as log:rc=subprocess.call(cmd,stdout=log,stderr=subprocess.STDOUT)
 (d/(name+'_exit.json')).write_text(json.dumps(dict(rc=rc,time=time.time())))
 if rc:raise SystemExit(rc)
(d/'review_done.json').write_text(json.dumps(dict(complete=True)))

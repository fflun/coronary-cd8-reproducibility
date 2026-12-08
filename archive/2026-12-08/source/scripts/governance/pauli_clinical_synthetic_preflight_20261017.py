"""Bounded synthetic checks, no research expression input; not a complete scientific preflight."""
import sys, os
from pathlib import Path
ROOT=Path(__file__).resolve().parents[2]
sys.path[:0]=[str(ROOT/'results/HUMAN_GSE246315_MODULE_VALIDATION_01_v1/run01/private_packages'),str(ROOT/'results/HUMAN_GSE247238_GSE294291_PAIRED_CD8_FEASIBILITY_01_v1/private_packages')]
for k in ['OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS']:os.environ[k]='1'
import numpy as np, pandas as pd, scipy, h5py, json, inspect, hashlib
from scipy.stats import mannwhitneyu,rankdata
from scipy.stats._mannwhitneyu import _mwu_choose_method
out=ROOT/'results/HUMAN_PAULI_CLINICAL_01_v1/receipts'
checks=[]
def check(name,cond):
    checks.append({'check':name,'pass':bool(cond)})
    assert cond,name
check('auto small no ties -> exact',_mwu_choose_method(7,10,False)=='exact')
check('auto ties -> asymptotic',_mwu_choose_method(7,10,True)=='asymptotic')
for name,x,y,method in [('no_ties',[1,2,3],[4,5,6,7],'exact'),('ties',[1,1,2],[1,3,4,4],'asymptotic'),('constant',[1,1,1],[1,1,1,1],'asymptotic')]:
    a=mannwhitneyu(x,y,method='auto',use_continuity=True,alternative='two-sided')
    b=mannwhitneyu(x,y,method=method,use_continuity=True,alternative='two-sided')
    check(name+' auto matches documented branch',a==b)
check('constant midrank = .5',np.all((rankdata([0,0,0])-.5)/3==.5))
check('ties average rank',np.allclose((rankdata([0,0,2])-.5)/3,[1/3,1/3,5/6]))
p=np.array([.01,.04,1.,1.,1.,1.]);q=np.minimum.accumulate((np.sort(p)*6/np.arange(1,7))[::-1])[::-1].clip(0,1)
check('fixed six family padding',np.allclose(q,[.06,.12,1,1,1,1]))
f=out/'synthetic_counts.h5'
with h5py.File(f,'w') as h:
    h.create_dataset('counts',data=[[1,2,0],[0,1,1]])
with h5py.File(f,'r') as h:
    x=h['counts'][:];norm=np.log1p(1e4*x/x.sum(axis=1,keepdims=True))
    check('synthetic H5 counts library and normalization',np.isfinite(norm).all() and norm[0,2]==0)
source=inspect.getsource(_mwu_choose_method)
(out/'scipy_mwu_auto_source.txt').write_text(source,encoding='utf-8')
result={'status':'PARTIAL_SYNTHETIC_PREFLIGHT_PASS_NOT_FULL_ENVIRONMENT_READY','checks':checks,
 'python':sys.version,'executable':sys.executable,'versions':{'numpy':np.__version__,'pandas':pd.__version__,'scipy':scipy.__version__,'h5py':h5py.__version__},
 'package_paths':{'numpy':np.__file__,'pandas':pd.__file__,'scipy':scipy.__file__,'h5py':h5py.__file__},
 'test_settings':{'alternative':'two-sided','method':'auto','use_continuity':True,'auto_logic':'exact if either n<=8 and no ties, else asymptotic; real branch must be reported per endpoint'},
 'remaining':['unique frozen CD8 entry/list','full adapted A/B/score/statistics/plot pipeline synthetic validation before formal computation','matplotlib import absent in tested combination; no installation attempted'],
 'research_expression_read':False,'clinical_tests_run':False}
(out/'synthetic_preflight.json').write_text(json.dumps(result,ensure_ascii=False,indent=2),encoding='utf-8')
(out/'technical_repairs.txt').write_text('Initial bundled runtime plus Pauli H5 private directory lacked scipy (ModuleNotFoundError). Added existing verified GSE246315 module private_packages; scipy import succeeded. Attempt to import matplotlib found it absent. No package installed, no shared environment altered. This receipt is intentionally partial; full pipeline is not claimed ready. All operations synthetic and no research expression read.\n',encoding='utf-8')
print(json.dumps(result,ensure_ascii=False))

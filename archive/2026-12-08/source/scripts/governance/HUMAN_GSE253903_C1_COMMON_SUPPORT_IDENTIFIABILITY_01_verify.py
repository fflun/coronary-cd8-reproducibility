"""Alternate equality-constraint LP audit; not a second support design or DE."""
import os,sys,json,csv,hashlib,warnings
from pathlib import Path
for k in ['OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS']:os.environ[k]='1'
ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT/'results/HUMAN_GSE246315_MODULE_VALIDATION_01_v1/run01/private_packages'))
import numpy as np
from scipy.optimize import linprog,OptimizeWarning
R=ROOT/'results/HUMAN_GSE253903_C1_COMMON_SUPPORT_IDENTIFIABILITY_01_v1'
O=R/'verification'
if O.exists():raise RuntimeError('verification output already exists')
O.mkdir()
cfg=json.loads((R/'design_and_input_freeze.json').read_text(encoding='utf-8'))
with (R/'fixed_cell_covariates.csv').open(encoding='utf-8') as f:cells=list(csv.DictReader(f))
with (R/'cell_support_diagnostics.csv').open(encoding='utf-8') as f:published=list(csv.DictReader(f))
with (R/'patient_support_summary.csv').open(encoding='utf-8') as f:summary=list(csv.DictReader(f))
bykey={r['cell_key']:r for r in cells}
out=[]
for r in published:
    cols=cfg['layers'][r['layer']];own=bykey[r['cell_key']]
    both=[q for q in cells if q['patient_unit_id']==r['patient']]
    refs=[q for q in both if q['group']!=r['group']]
    X=np.array([[float(q[c]) for c in cols] for q in both]);scale=X.std(axis=0,ddof=1);scale=np.where(scale>0,scale,1.);center=X.mean(axis=0)
    V=(np.array([[float(q[c]) for c in cols] for q in refs])-center)/scale
    x=(np.array([float(own[c]) for c in cols])-center)/scale
    with warnings.catch_warnings():
        warnings.filterwarnings('ignore',message='Unrecognized options detected.*',category=OptimizeWarning)
        z=linprog(np.zeros(len(V)),A_eq=np.vstack([np.ones(len(V)),V.T]),b_eq=np.r_[1.,x],bounds=[(0,None)]*len(V),method='highs',options={'threads':1,'primal_feasibility_tolerance':1e-9,'dual_feasibility_tolerance':1e-9})
    assert z.status in [0,2],z.message
    expected=r['joint_convex_hull_inside']=='True'
    same=bool(z.success)==expected
    residual=float(np.max(abs(V.T@z.x-x))) if z.success else None
    assert same,(r['cell_key'],r['layer'],r['minimum_scaled_Linf_residual'],z.status)
    out.append({'cell_key':r['cell_key'],'layer':r['layer'],'equality_LP_status':int(z.status),'agrees_with_min_residual_formulation':same,'witness_residual':residual})
for r in summary:
    for group in ['AB','U']:
        got=sum(q['patient']==r['patient'] and q['layer']==r['layer'] and q['group']==group and q['joint_convex_hull_inside']=='True' for q in published)
        assert got==int(r[group+'_joint'])
with (O/'alternate_equality_lp_checks.csv').open('w',encoding='utf-8',newline='') as f:
    w=csv.DictWriter(f,fieldnames=list(out[0]));w.writeheader();w.writerows(out)
receipt={'checks':len(out),'all_agree':True,'independent_formulation_not_independent_solver':True,'summary_count_reconciliation':True,'no_new_effects_or_design_changes':True}
(O/'verification_receipt.json').write_text(json.dumps(receipt,indent=2),encoding='utf-8')
print(json.dumps(receipt))

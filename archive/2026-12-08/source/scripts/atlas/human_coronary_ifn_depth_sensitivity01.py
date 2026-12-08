"""Fixed outcome-blind quality matching; reuse existing IFN scores only."""
import os
for key in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS'):
    os.environ[key] = '1'
import argparse
import csv
import json
import math
import shutil
import statistics
import sys
import traceback
from datetime import datetime, timezone
from pathlib import Path
import human_coronary_within_unit_program01 as old
ROOT = old.ROOT
PRIVATE = ROOT / 'results/HUMAN_GSE246315_MODULE_VALIDATION_01_v1/run01/private_packages'
sys.path.insert(0, str(PRIVATE))
import numpy as np
import scipy
from scipy.optimize import linear_sum_assignment

TASK = 'HUMAN-CORONARY-IFN-DEPTH-SENSITIVITY-01'
PREFIX = TASK + '_v1'
OUT = ROOT / 'results/HUMAN_CORONARY_IFN_DEPTH_SENSITIVITY_01_v1'
PLAN = ROOT / 'reports/tasks' / (TASK + '_plan_v1.md')
INPUTS = dict(scores=old.INPUTS['scores'], context=old.INPUTS['context'],
              baseline=ROOT/'results/tables'/ (old.PREFIX+'_unit_comparisons.csv'),
              baseline_summary=ROOT/'results/tables'/(old.PREFIX+'_direction_summary.csv'),
              parent_report=ROOT/'reports/HUMAN-CORONARY-WITHIN-UNIT-PROGRAM-01_completion_v1.md',
              original_dictionary=old.INPUTS['dictionary'], original_scoring_code=old.INPUTS['old_code'],
              helper=Path(old.__file__), plan=PLAN, script=Path(__file__).resolve())
CALIPER = .25

def dump(name, obj):
    (OUT/name).write_text(json.dumps(obj,ensure_ascii=False,indent=2,allow_nan=False),encoding='utf-8')

def write(name, rows, fields=None):
    p=ROOT/'results/tables'/(PREFIX+'_'+name+'.csv')
    assert not p.exists(), 'Refusing overwrite: '+str(p)
    with p.open('w',encoding='utf-8-sig',newline='') as f:
        w=csv.DictWriter(f,fieldnames=fields or list(rows[0])); w.writeheader()
        for r in rows:
            w.writerow({k:('NA' if v is None else v) for k,v in r.items()})
    return p

def solve(a, b, scales, batches_a, batches_b):
    """No expression, IFN, hits, candidate status, or other outcomes are arguments."""
    if not len(a) or not len(b): return []
    a,b=np.asarray(a,dtype=float),np.asarray(b,dtype=float)
    delta=(b[:,None,:]-a[None,:,:])/scales
    allowed=np.all(np.abs(delta)<=CALIPER+1e-12,axis=2)
    allowed &= np.asarray(batches_b)[:,None] == np.asarray(batches_a)[None,:]
    distance=np.sum(delta**2,axis=2)
    penalty=len(b)+1.0
    cost=np.concatenate((np.where(allowed,distance,2*penalty),np.full((len(b),len(b)),penalty)),axis=1)
    ri,ci=linear_sum_assignment(cost)
    pairs=[(int(c),int(r)) for r,c in zip(ri,ci) if c<len(a) and allowed[r,c]]
    assert len({a for a,b in pairs})==len(pairs)==len({b for a,b in pairs})
    return pairs

def preflight():
    assert scipy.__version__=='1.16.2' and np.__version__=='2.3.5'
    a=np.array([[0.,0.],[.3,0.]]); b=np.array([[.1,0.],[-.2,0.]])
    p=solve(a,b,np.ones(2),['x','x'],['x','x'])
    assert set(p)=={(1,0),(0,1)}  # Greedy nearest choice loses cardinality.
    assert solve(a,b,np.ones(2),['x','x'],['y','y'])==[]
    assert solve([[0,0]],[[1,1]],np.ones(2),['x'],['x'])==[]
    assert solve([],b,np.ones(2),[],['x','x'])==[]
    assert solve([[0,0]],[[.25,.25]],np.ones(2),['x'],['x'])==[(0,0)]
    assert set(solve([[0,0],[.2,.2]],[[.19,.19],[.01,.01]],np.ones(2),['x','x'],['x','x']))=={(1,0),(0,1)}
    for v in ([1],[3,1,2],[1,2,3,4]): assert old.median(v)==old.alternate_median(v)
    assert old.direction(None)=='NOT_EVALUABLE'
    OUT.mkdir(parents=True,exist_ok=True)
    dump('environment_preflight.json',dict(status='PASS',synthetic_checks=10,python=sys.version,
         numpy=np.__version__,scipy=scipy.__version__,scipy_path=scipy.__file__,workers=1,internal_threads=1,
         script_sha256=old.digest(Path(__file__)),plan_sha256=old.digest(PLAN),real_data_read=False,
         environment_note='Default bundled Python scipy import failed before data read; reused existing private_packages without installation',
         utc=datetime.now(timezone.utc).isoformat()))
    print('M0 PASS: 10 synthetic checks; numpy '+np.__version__+' scipy '+scipy.__version__)

def run():
    assert not (OUT/'numeric_complete.json').exists()
    env=json.loads((OUT/'environment_preflight.json').read_text())
    assert env['script_sha256']==old.digest(Path(__file__)) and env['plan_sha256']==old.digest(PLAN)
    pre={k:old.digest(p) for k,p in INPUTS.items()}; dump('input_pre.json',pre)
    for n in ('PROJECT_CURRENT.md','STATUS.md'): shutil.copy2(ROOT/n,OUT/(n+'.before'))
    scores=old.unique_index(old.read(INPUTS['scores']),'barcode')
    ctx=old.unique_index(old.read(INPUTS['context']),'barcode')
    assert scores.keys()==ctx.keys() and len(ctx)==16323
    assert old.digest(INPUTS['scores'],'md5')=='0555e5908365e90793ae02c6d0ba4881'
    baseline=[r for r in old.read(INPUTS['baseline']) if r['program']=='IFN_response']
    assert len(baseline)==29
    bags={}
    for c in ctx.values():
        if c['dataset'] not in ('GSE198750','GSE314596') or c['working_cluster'] not in ('SNN_WORK_0','SNN_WORK_8'): continue
        unit=c['donor_id'] if c['dataset']=='GSE198750' else c['sample_batch']
        bags.setdefault((c['dataset'],unit,c['working_cluster']),[]).append(c['barcode'])
    pairrows,cache=[],{}
    for r in baseline:
        key=(r['dataset'],r['unit'])
        ids=[sorted(bags.get(key+('SNN_WORK_'+str(g),),[])) for g in (0,8)]
        assert list(map(len,ids))==[int(r['n_group0']),int(r['n_group8'])]
        xx=[np.array([[math.log1p(float(scores[b]['nCount_RNA'])),math.log1p(float(scores[b]['nFeature_RNA']))] for b in bb],dtype=float).reshape(-1,2) for bb in ids]
        if not all(map(len,ids)):
            cache[key]=(r,ids,xx,None,[]); continue
        scales=np.sqrt((np.var(xx[0],axis=0,ddof=1)+np.var(xx[1],axis=0,ddof=1))/2)
        assert np.all(np.isfinite(scales)); scales=np.where(scales>0,scales,1.0)
        batch=[[ctx[b]['sample_batch'] for b in bb] for bb in ids]
        pairs=solve(xx[0],xx[1],scales,batch[0],batch[1])
        for i,j in pairs:
            dd=(xx[0][i]-xx[1][j])/scales
            assert np.all(np.abs(dd)<=CALIPER+1e-12) and batch[0][i]==batch[1][j]
            pairrows.append(dict(dataset=key[0],unit=key[1],sample_batch=batch[0][i],barcode_group0=ids[0][i],barcode_group8=ids[1][j],
                                 scaled_log_count_gap=float(dd[0]),scaled_log_feature_gap=float(dd[1])))
        cache[key]=(r,ids,xx,scales,pairs)
    pp=write('frozen_quality_pairs',pairrows,['dataset','unit','sample_batch','barcode_group0','barcode_group8','scaled_log_count_gap','scaled_log_feature_gap'])
    dump('quality_pairs_freeze.json',dict(path=str(pp),sha256=old.digest(pp),n_pairs=len(pairrows),
        outcome_used_in_matching=False,IFN_endpoint_evaluated=False,utc=datetime.now(timezone.utc).isoformat()))
    rows=[]
    for key,(base,ids,xx,scales,pairs) in cache.items():
        matched_ids=[[ids[0][i] for i,j in pairs],[ids[1][j] for i,j in pairs]]
        n=len(pairs)
        before_smd=(np.mean(xx[0],axis=0)-np.mean(xx[1],axis=0))/scales if all(map(len,ids)) else [None,None]
        after_smd=(np.mean([xx[0][i] for i,j in pairs],axis=0)-np.mean([xx[1][j] for i,j in pairs],axis=0))/scales if n else [None,None]
        vals=[[float(scores[b]['score_IFN_response']) for b in bb] for bb in matched_ids]
        med=[old.median(v) for v in vals]
        d=med[0]-med[1] if n else None
        if n: assert abs(d-(old.alternate_median(vals[0])-old.alternate_median(vals[1])))<1e-12
        balance=n>0 and max(abs(float(v)) for v in after_smd)<=.10
        row=dict(dataset=key[0],unit=key[1],unit_semantics=base['unit_semantics'],original_n0=len(ids[0]),original_n8=len(ids[1]),
                 pairs=n,retention_group0=n/len(ids[0]) if ids[0] else None,retention_group8=n/len(ids[1]) if ids[1] else None,
                 original_delta=None if base['delta_group0_minus_group8']=='NA' else float(base['delta_group0_minus_group8']),
                 matched_median_group0=med[0],matched_median_group8=med[1],matched_delta=d,matched_direction=old.direction(d),
                 before_count_SMD=None if before_smd[0] is None else float(before_smd[0]),before_feature_SMD=None if before_smd[1] is None else float(before_smd[1]),
                 after_count_SMD=None if after_smd[0] is None else float(after_smd[0]),after_feature_SMD=None if after_smd[1] is None else float(after_smd[1]),
                 low_residual_mean_imbalance=balance,interpretation_subset=bool(n>=3 and balance),
                 coverage_status='NO_MATCH' if n==0 else ('LOW_INFORMATION_1_2_PAIRS' if n<3 else 'AT_LEAST_3_PAIRS'))
        for g,bb in zip((0,8),matched_ids):
            row['zero_IFN_hits_group'+str(g)]=sum(int(scores[b]['hits_IFN_response'])==0 for b in bb) if bb else None
            for field in ('nCount_RNA','nFeature_RNA'):
                row[field+'_median_group'+str(g)]=old.median([float(scores[b][field]) for b in bb])
        rows.append(row)
    write('unit_sensitivity',rows)
    sums=[]
    for ds in ('GSE198750','GSE314596'):
        rr=[r for r in rows if r['dataset']==ds]
        for subset in ('ANY_MATCH','GE3_PAIRS_LOW_RESIDUAL_SMD'):
            rs=[r for r in rr if r['pairs']>0 and (subset=='ANY_MATCH' or r['interpretation_subset'])]
            bd=[r['original_delta'] for r in rs]; dd=[r['matched_delta'] for r in rs]
            sums.append(dict(dataset=ds,summary_subset=subset,units=len(rs),pairs=sum(r['pairs'] for r in rs),
                             group0_higher=sum(old.direction(d)=='GROUP0_HIGHER' for d in dd),group8_higher=sum(old.direction(d)=='GROUP8_HIGHER' for d in dd),
                             equal=sum(old.direction(d)=='EQUAL' for d in dd),same_units_before_mean=old.median([]) if not bd else statistics.mean(bd),
                             matched_mean=None if not dd else statistics.mean(dd),matched_median=old.median(dd),
                             units_no_match=sum(r['pairs']==0 for r in rr),units_low_information=sum(0<r['pairs']<3 for r in rr),
                             units_residual_SMD_gt_0_10=sum(r['pairs']>0 and not r['low_residual_mean_imbalance'] for r in rr)))
    write('summary',sums)
    integ=[dict(input=k,path=str(p),sha256_pre=pre[k],sha256_post=old.digest(p),unchanged=pre[k]==old.digest(p)) for k,p in INPUTS.items()]
    assert all(r['unchanged'] for r in integ);write('input_integrity',integ)
    dump('numeric_complete.json',dict(status='COMPLETE / FIXED QUALITY MATCH SENSITIVITY',n_pairs=len(pairrows),
         protected_inputs=len(integ),quality_only_matching=True,new_scores=False,summary=sums,utc=datetime.now(timezone.utc).isoformat()))
    print(json.dumps(sums,indent=2))

if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--preflight',action='store_true');args=ap.parse_args()
    log=ROOT/'logs'/(PREFIX+'.log')
    with log.open('a',encoding='utf-8') as f:
        f.write(datetime.now(timezone.utc).isoformat()+' '+('M0_START' if args.preflight else 'RUN_START')+'\n')
        if args.preflight: f.write('Initial bundled scipy import ModuleNotFoundError before scientific execution; reused existing private library, no installation\n')
        try:
            preflight() if args.preflight else run()
            f.write(datetime.now(timezone.utc).isoformat()+' COMPLETE\n')
        except Exception:
            f.write(traceback.format_exc());raise

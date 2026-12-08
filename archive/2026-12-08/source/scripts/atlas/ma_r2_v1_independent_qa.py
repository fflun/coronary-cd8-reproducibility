"""Independent reconstruction from frozen sidecars using pandas ranks + pseudoinverse."""
from pathlib import Path
import pandas as pd,numpy as np,hashlib,json
R=Path(__file__).resolve().parents[2];O=R/'results/MA_R2_v1/run01';T=O/'tables';S=R/'results/MA_S1_v1/run01/tables'
def read(n):return pd.read_csv(T/(n+'.csv'))
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
checks=[]
def ck(name,value,detail=''):
    checks.append(dict(check=name,passed=bool(value),detail=str(detail)))
    assert value,name+': '+str(detail)
m=pd.read_csv(S/'cell_program_scores.csv').set_index('cell_key');f=pd.read_csv(S/'thresholds_and_working_flags.csv').set_index('cell_key')
mk=pd.read_csv(S/'cell_marker_evidence.csv');raw=mk.pivot(index='cell_key',columns='gene',values='raw_count');ex=mk.pivot(index='cell_key',columns='gene',values='display_log1p')
ck('37 input records preserved',len(read('input_pre_post'))==37 and read('input_pre_post').unchanged.all())
ck('main checks',read('qc_checks').passed.all())
ck('13 meaningful fixtures',len(read('fixture_checks'))==13 and read('fixture_checks').passed.all())
local=[]
for r in read('staging_manifest').itertuples():
    if r.location=='local':
        h=sha(Path(r.path));ok=h==r.sha256;local.append(dict(path=r.path,relative_path=r.relative_path,expected_sha256=r.sha256,post_sha256=h,unchanged=ok))
        if r.relative_path!='STATUS.md':ck('local frozen '+r.relative_path,ok)
pd.DataFrame(local).to_csv(T/'local_source_post_hash.csv',index=False)
tables=[read(n) for n in ['unit_split_coherence','unit_axis_associations','shared_gene_sensitivity']];allrows=pd.concat(tables,ignore_index=True)
ck('1160 rows no duplicate',len(allrows)==1160 and not allrows.duplicated(['view','cohort','registered_unit','test']).any())
maxerr=0;reason_counts={}
for row in allrows.itertuples():
    sub=m[m.registered_unit.eq(row.registered_unit)]
    if row.view=='EXCLUDE70':sub=sub[~sub.Wang70]
    n=len(sub);ck('n '+row.view+' '+row.registered_unit+' '+row.test,n==row.n_CD8)
    why=[]
    if n<20:why.append('N_LT20')
    if row.kind=='axis_pair':
        a=sub[row.half_A+'_score'];b=sub[row.half_B+'_score']
        if a.isna().any() or b.isna().any():why.append('UNMEASURED')
        if min(a.nunique(),b.nunique())<3:why.append('VALUES')
    else:
        vv=[]
        for gs in [row.half_A.split(';'),row.half_B.split(';')]:
            x=ex.loc[sub.index,gs];rc=raw.loc[sub.index,gs]
            if x.isna().any().any():why.append('UNMEASURED')
            if (((rc>0).sum()>=5)&(x.nunique()>=2)).sum()<2:why.append('GENES')
            v=((x.rank(method='average')-.5)/n).mean(axis=1,skipna=False)
            if v.nunique()<3:why.append('VALUES')
            vv.append(v)
        a,b=vv
    raw_expected=np.nan;depth_expected=np.nan
    if not why:
        ar=a.rank(method='average').to_numpy();br=b.rank(method='average').to_numpy();raw_expected=np.corrcoef(ar,br)[0,1]
        X=np.column_stack([np.ones(n),np.log1p(sub.nCount_native).rank().to_numpy(),sub.nFeature_native.rank().to_numpy()])
        if np.linalg.matrix_rank(X)==3:
            # Alternative pseudoinverse projector, not main lstsq implementation.
            res=np.column_stack([ar,br])-X@(np.linalg.pinv(X)@np.column_stack([ar,br]))
            if np.min(res.var(axis=0))>1e-12:depth_expected=np.corrcoef(res.T)[0,1]
    for metric,expected in [('rho_raw',raw_expected),('rho_depth',depth_expected)]:
        actual=getattr(row,metric);match=(np.isnan(actual) and np.isnan(expected)) or np.isclose(actual,expected,rtol=0,atol=2e-10)
        ck('recompute '+row.view+' '+row.registered_unit+' '+row.test+' '+metric,match,f'{actual} vs {expected}')
        if np.isfinite(expected):maxerr=max(maxerr,abs(actual-expected))
for r in pd.concat([read('cohort_split_summary'),read('cohort_axis_summary')]).itertuples():
    sub=allrows[(allrows.view==r.view)&(allrows.cohort==r.cohort)&(allrows.kind==r.kind)&(allrows.test==r.test)][r.metric].dropna()
    ck('cohort denominator '+r.view+r.cohort+r.test+r.metric,len(sub)==r.n_evaluable_units)
    ck('cohort median '+r.view+r.cohort+r.test+r.metric,(len(sub)==0 and np.isnan(r.median)) or (len(sub)>0 and np.isclose(sub.median(),r.median,atol=1e-12)))
sm=pd.concat([read('cohort_split_summary'),read('cohort_axis_summary')])
for r in read('LODO_source_consistency').itertuples():
    z=sm[(sm.view=='PRIMARY1757')&(sm.kind==r.kind)&(sm.test==r.test)&(sm.metric==r.metric)]
    tr=z[(z.cohort!=r.held_out_cohort)&(z.n_evaluable_units>=2)];te=z[z.cohort==r.held_out_cohort].iloc[0]
    ok=len(tr)>=2 and te.n_evaluable_units>=2
    ck('LODO gate '+r.test+r.metric+r.held_out_cohort,ok==(r.status=='RETROSPECTIVE_SOURCE_HELD_OUT'))
    if ok:ck('LODO reference '+r.test+r.metric+r.held_out_cohort,np.isclose(tr['median'].median(),r.reference_median) and bool(r.direction_agrees)==bool(np.sign(r.reference_median)==np.sign(r.test_median)))
for r in read('program_consistency_class').itertuples():
    z=sm[(sm.view==r.view)&(sm.test==r.program)&(sm.kind=='split')]
    rawsum=z[z.metric=='rho_raw'].set_index('cohort');deps=z[z.metric=='rho_depth'].set_index('cohort')
    co=rawsum.index[(rawsum.n_evaluable_units>=2)&(deps.n_evaluable_units>=2)];ds=deps.loc[co];rs=rawsum.loc[co]
    pass_=len(co)>=3 and (ds['median']>0).all() and (rs['median']>0).all() and ds['median'].median()>=.2 and (ds.positive_fraction>=2/3).all() and all(ds.drop(c)['median'].median()>0 for c in co)
    expected='INSUFFICIENT_EVALUABLE_COVERAGE' if len(co)<3 else 'COHORT_CONSISTENT_PROGRAM_SUPPORT' if pass_ else 'MIXED_OR_COHORT_DEPENDENT'
    ck('consistency class '+r.view+r.program,expected==r.status)
for r in read('leave_largest_unit_definition').itertuples():
    v=m[m.cohort==r.cohort].registered_unit.value_counts();tie=sorted(v[v==v.max()].index)
    ck('largest n unit '+r.cohort,r.removed_unit==tie[0] and r.tie_n==len(tie) and r.n_removed==v.max())
pd.DataFrame(checks).to_csv(T/'independent_qc.csv',index=False)
print(json.dumps(dict(checks=len(checks),passed=all(x['passed'] for x in checks),max_numeric_error=maxerr)))
print(read('cohort_axis_summary').query("view == 'PRIMARY1757' and metric == 'rho_depth'") [['cohort','test','n_evaluable_units','median']].to_string(index=False))

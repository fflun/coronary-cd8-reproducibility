"""One-gene, fixed-summary, sample-level exploration; no expression access."""
import os
for k in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS'): os.environ[k]='1'
import csv, json, math, hashlib, sys, statistics as st, itertools, shutil
from pathlib import Path
from fractions import Fraction
from datetime import datetime, timezone
R=Path(__file__).resolve().parents[2]
PRIVATE=R/'results/HUMAN_GSE246315_MODULE_VALIDATION_01_v1/run01/private_packages'
sys.path.insert(0,str(PRIVATE))
import numpy as np
import scipy
from scipy import stats
TASK='HUMAN-CORONARY-HLADRB1-ICM-NICM-EXPLORATORY-01'
O=R/'results/HUMAN_CORONARY_HLADRB1_ICM_NICM_EXPLORATORY_01_v1'
T=R/'results/tables'
PLAN=R/'reports/tasks'/f'{TASK}_plan_v1.md'
OLD='HUMAN-CORONARY-HLAII-CLINICAL-CONTEXT-01_v1_'
SRC=T/'HUMAN-CORONARY-HLAII-GENE-SUPPORT-01_v1_unit_gene_evidence.csv'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def rows(p):
    with p.open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def js(p,x):p.write_text(json.dumps(x,ensure_ascii=False,indent=2,allow_nan=False),encoding='utf-8')
def tab(name,rs):
    p=T/f'{TASK}_v1_{name}.csv'
    with p.open('w',encoding='utf-8-sig',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rs[0]));w.writeheader();w.writerows(rs)
def stat(a,b):
    d=st.mean(a)-st.mean(b);v=st.variance(a)/len(a)+st.variance(b)/len(b)
    return d/math.sqrt(v) if v>0 else (0. if d==0 else math.copysign(math.inf,d))
def test(a,b):
    d=st.mean(a)-st.mean(b);v1=st.variance(a)/len(a);v2=st.variance(b)/len(b);se=math.sqrt(v1+v2)
    df=(v1+v2)**2/(v1*v1/(len(a)-1)+v2*v2/(len(b)-1)) if se else None
    ci=(d-stats.t.ppf(.975,df)*se,d+stats.t.ppf(.975,df)*se) if se else (None,None)
    z=a+b;obs=stat(a,b);null=[]
    for ix in itertools.combinations(range(len(z)),len(a)):
        ss=set(ix);null.append(stat([z[i] for i in ix],[z[i] for i in range(len(z)) if i not in ss]))
    extreme=sum(abs(t)>=abs(obs)-1e-10 for t in null)
    return dict(n_ICM=len(a),n_NICM=len(b),mean_ICM=st.mean(a),mean_NICM=st.mean(b),D_pp=d,
      SE=se,welch_df=df,CI95_low=ci[0],CI95_high=ci[1],T=obs if math.isfinite(obs) else str(obs),
      permutation_extreme=extreme,permutation_total=len(null),P_exploratory=extreme/len(null),
      P_four_HLA_Bonferroni_context=min(1,4*extreme/len(null))),null
def preflight():
    O.mkdir(exist_ok=True)
    assert scipy.__version__=='1.16.2'
    a=[0.,1.,2.];b=[3.,4.,5.]
    q,n=test(a,b)
    assert q['permutation_total']==20 and q['permutation_extreme']==2
    assert test(b,a)[0]['P_exploratory']==q['P_exploratory']
    assert stat([1,1],[1,1])==0 and math.isinf(stat([2,2],[1,1]))
    assert test([1.,1.],[1.,1.])[0]['P_exploratory']==1
    tt=stats.ttest_ind(a,b,equal_var=False)
    assert abs(q['T']-tt.statistic)<1e-12
    assert np.allclose([q['CI95_low'],q['CI95_high']],tt.confidence_interval())
    sp=stats.permutation_test((a,b),stat,vectorized=False,n_resamples=np.inf)
    assert np.allclose(sorted(n),sorted(sp.null_distribution))
    assert Fraction(3,10)-Fraction(1,10)==Fraction(1,5)
    js(O/'environment_preflight.json',dict(status='PASS',checks=9,python=sys.version,numpy=np.__version__,scipy=scipy.__version__,
       scipy_path=scipy.__file__,script_sha256=sha(Path(__file__)),plan_sha256=sha(PLAN),real_inputs_read=False,
       workers=1,threads=1,note='Bundled scipy absent in initial import; reused previously validated private_packages, no installation',utc=datetime.now(timezone.utc).isoformat()))
    print('SYNTHETIC PREFLIGHT PASS')
def main():
    pf=json.loads((O/'environment_preflight.json').read_text(encoding='utf-8'))
    assert pf['script_sha256']==sha(Path(__file__)) and pf['plan_sha256']==sha(PLAN)
    assert not (O/'COMPLETE.json').exists(),'Already completed; do not rerun'
    inp=[T/(OLD+x+'.csv') for x in ('unit_endpoints','coverage','clinical_effects','output_manifest')]+[SRC,
      T/'HUMAN-CORONARY-HLAII-GENE-SUPPORT-01_v1_output_manifest.csv',
      R/'results/GSE314596_14unit_independence_review_20261015/14unit_patient_evidence.csv',
      R/'reports/GSE314596_14unit_independence_review_20261015.md',PLAN,Path(__file__),R/'STATUS.md']
    before=[dict(path=p.relative_to(R).as_posix(),bytes=p.stat().st_size,sha256=sha(p)) for p in inp]
    js(O/'input_freeze.json',before)
    shutil.copy2(R/'PROJECT_CURRENT.md',O/'PROJECT_CURRENT.before.md')
    checks=[]
    def ck(n,v):
        checks.append(dict(check=n,status='PASS' if v else 'FAIL'));assert v,n
    for m,paths in [(T/(OLD+'output_manifest.csv'),inp[:3]),(inp[5],[SRC])]:
        manifest={r['path'].replace('\\','/'):r for r in rows(m)}
        for p in paths:
            e=manifest[p.relative_to(R).as_posix()];ck('canonical_'+p.name,sha(p)==e['sha256'] and p.stat().st_size==int(e['bytes']))
    cov={r['unit']:r for r in rows(inp[1]) if r['primary_included']=='True'}
    ck('14_unique_units',len(cov)==14)
    ck('7_by_7',sum(c['group']=='ICM' for c in cov.values())==7 and sum(c['group']=='NICM' for c in cov.values())==7)
    links={r['unit']:r for r in rows(inp[6])};ck('14_unique_provisional_labels',len({links[u]['clinical_Label'] for u in cov})==14)
    ee=[r for r in rows(inp[0]) if r['unit'] in cov and r['gene']=='HLA-DRB1']
    index={(r['unit'],r['scope'],r['measure']):r for r in ee};ck('56_unique_rows',len(index)==len(ee)==56)
    source={(r['unit'].removeprefix('GSE314596_'),r['scope']):r for r in rows(SRC) if r['dataset']=='GSE314596' and r['gene']=='HLA-DRB1'}
    units=[]
    for u,c in cov.items():
        ck('clinical_'+u,c['group']==links[u]['clinical_group'] and c['provisional_label']==links[u]['clinical_Label'])
        for scope in ('MATCHED','ORIGINAL'):
            r=index[u,scope,'detection_pp'];e=index[u,scope,'mean_data'];s=source[u,scope]
            d=100*(Fraction(int(s['detected8']),int(s['n8']))-Fraction(int(s['detected0']),int(s['n0'])))
            ck('source_detection_'+u+'_'+scope,math.isclose(float(d),float(r['delta_8_minus_0']),abs_tol=1e-10))
            ck('source_denominator_'+u+'_'+scope,int(s['n0'])==int(float(r['n0'])) and int(s['n8'])==int(float(r['n8'])))
            ck('source_expression_'+u+'_'+scope,math.isclose(float(e['delta_8_minus_0']),float(s['mean_data8'])-float(s['mean_data0']),abs_tol=1e-12))
            units.append(dict(unit=u,group=c['group'],provisional_patient=links[u]['clinical_Label'],scope=scope,
               n0=int(s['n0']),n8=int(s['n8']),detected0=int(s['detected0']),detected8=int(s['detected8']),
               value0_pp=float(r['value0']),value8_pp=float(r['value8']),delta_pp=float(d),
               expression_delta=float(e['delta_8_minus_0']),balanced=c['matched_balanced']=='True',
               independent_patient_assumption='PROVISIONAL_COMPOSITE_LINK_NOT_DIRECT_DICTIONARY'))
    tab('unit_evidence',units)
    matched=[r for r in units if r['scope']=='MATCHED']
    ck('103_pairs',sum(r['n0'] for r in matched)==sum(r['n8'] for r in matched)==103)
    views={'PRIMARY_MATCHED14':matched,'SAME14_UNMATCHED':[r for r in units if r['scope']=='ORIGINAL'],
      'FIXED_BALANCED10':[r for r in matched if r['balanced']], 'EXCLUDE_SAMPLE10':[r for r in matched if r['unit']!='sample10']}
    ck('balanced5_by5',all(sum(r['group']==g for r in views['FIXED_BALANCED10'])==5 for g in ('ICM','NICM')))
    summaries=[];nullrows=[]
    for name,rs in views.items():
        a=[r['delta_pp'] for r in rs if r['group']=='ICM'];b=[r['delta_pp'] for r in rs if r['group']=='NICM']
        q,dist=test(a,b)
        # Independent implementation of all partitions and Welch interval.
        alt=stats.permutation_test((a,b),lambda a,b: (np.mean(a)-np.mean(b))/np.sqrt(np.var(a,ddof=1)/len(a)+np.var(b,ddof=1)/len(b)),vectorized=False,n_resamples=np.inf)
        ck('independent_null_'+name,np.allclose(sorted(dist),sorted(alt.null_distribution),atol=1e-10))
        ck('independent_CI_'+name,np.allclose([q['CI95_low'],q['CI95_high']],stats.ttest_ind(a,b,equal_var=False).confidence_interval()))
        frac={g:[100*(Fraction(r['detected8'],r['n8'])-Fraction(r['detected0'],r['n0'])) for r in rs if r['group']==g] for g in ('ICM','NICM')}
        fd=sum(frac['ICM'])/len(a)-sum(frac['NICM'])/len(b)
        ck('exact_fraction_effect_'+name,math.isclose(float(fd),q['D_pp'],abs_tol=1e-10))
        expr=st.mean(r['expression_delta'] for r in rs if r['group']=='ICM')-st.mean(r['expression_delta'] for r in rs if r['group']=='NICM')
        summaries.append(dict(view=name,**q,expression_D_descriptive=expr,inference='POST_SELECTION_EXPLORATORY_CONDITIONAL_ON_INDEPENDENCE'))
        if name=='PRIMARY_MATCHED14':nullrows=[dict(permutation=i+1,T=t) for i,t in enumerate(dist)]
    loo=[]
    for u in cov:
        rs=[r for r in matched if r['unit']!=u]
        d=st.mean(r['delta_pp'] for r in rs if r['group']=='ICM')-st.mean(r['delta_pp'] for r in rs if r['group']=='NICM')
        loo.append(dict(omitted=u,D_pp=d,negative=d<0))
    old=[r for r in rows(inp[2]) if r['endpoint']=='HLA-DRB1__detection_pp']
    ck('primary_matches_frozen_effect',any(math.isclose(float(r['clinical_delta_ICM_minus_NICM']),summaries[0]['D_pp'],abs_tol=1e-10) and r['ICM_n_units']=='7' and r['NICM_n_units']=='7' for r in old))
    tab('statistics',summaries);tab('loo',loo);tab('primary_null',nullrows)
    post=[dict(**x,post_sha256=sha(R/x['path']),unchanged=sha(R/x['path'])==x['sha256']) for x in before]
    ck('all_protected_inputs_unchanged',all(x['unchanged'] for x in post));js(O/'input_integrity_post.json',post);tab('qc',checks)
    notebook={'nbformat':4,'nbformat_minor':5,'metadata':{'kernelspec':{'name':'python3','display_name':'Python 3','language':'python'}},'cells':[{'cell_type':'markdown','metadata':{},'source':['Fixed summaries only; script contains synthetic preflight, exact permutation and source checks. Completed results are not automatically rerun.']},{'cell_type':'code','metadata':{},'execution_count':None,'outputs':[],'source':Path(__file__).read_text(encoding='utf-8').splitlines(True)}]}
    js(O/'analysis.ipynb',notebook)
    js(O/'COMPLETE.json',dict(status='COMPLETE / EXPLORATORY / STOPPED',utc=datetime.now(timezone.utc).isoformat(),
       checks=len(checks),protected_inputs=len(before),scientific_expression_read=False,models_or_scores_rerun=False,
       main=summaries[0],LOO_negative=sum(r['negative'] for r in loo),LOO_min=min(r['D_pp'] for r in loo),LOO_max=max(r['D_pp'] for r in loo)))
    print(json.dumps(summaries,ensure_ascii=False,indent=2))
if __name__=='__main__':
    if sys.argv[1]=='preflight':preflight()
    elif sys.argv[1]=='run':main()

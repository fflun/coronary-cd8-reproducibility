"""Independent deterministic recomputation of exported effects; no new hypotheses."""
import csv,gzip,math,pathlib,json,statistics
import numpy as np
from HUMAN_GSE253902_RNA_ADT_resume_v1a import ROOT,RUN,TASK

def read(p):
    with (gzip.open if str(p).endswith('.gz') else open)(p,'rt',encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def num(x):return float(x) if x not in ('NA','NaN','') else math.nan
def tf(x):return x=='TRUE'
def ranks(v):
    s=np.sort(v)
    return (np.searchsorted(s,v,'left')+np.searchsorted(s,v,'right')+1)/2
def equal(a,b):return (not math.isfinite(a) and not math.isfinite(b)) or math.isclose(a,b,rel_tol=1e-9,abs_tol=1e-10)
checks=[]
def ck(name,ok,detail=''):
    checks.append(dict(check=name,passed=bool(ok),detail=detail))
    if not ok:raise AssertionError((name,detail))

P=ROOT/'results/tables'
tables=lambda name:read(P/f'{TASK}_{name}_v1a.csv')
allcells=read(P/f'{TASK}_cell_RNA_ADT_evidence_v1a.csv.gz')
relations=tables('continuous_relationships');effects=tables('patient_comparison_effects')
patientkeys=sorted(set(r['patient'] for r in allcells))
for p in patientkeys:
    rows=[r for r in allcells if r['patient']==p]
    arr=lambda field:np.array([num(r[field]) for r in rows])
    domains={'L_clear_working':np.array([tf(r['L_clear_working']) for r in rows]),'ALL_P_AB':np.array([tf(r['P_AB']) for r in rows]),'P_B_clear':np.array([tf(r['P_B_clear']) for r in rows])}
    cov=np.column_stack((arr('A_recent_activation'),np.log1p(arr('RNA_UMI')),np.log1p(arr('nonisotype_ADT_UMI')),arr('median_log1p_9_isotypes')))
    ncor=0
    for r in relations:
        if r['patient']!=p:continue
        x=arr(r['axis']);y=arr('ADT_'+r['scale']+'_'+r['marker']);ok=domains[r['domain']]&np.isfinite(x)&np.isfinite(y)
        result=math.nan
        if r['method']=='Spearman_descriptive':
            if sum(ok)>=10 and np.std(x[ok])>0 and np.std(y[ok])>0:result=np.corrcoef(ranks(x[ok]),ranks(y[ok]))[0,1]
        else:
            ok=ok&np.all(np.isfinite(cov),axis=1)
            design=np.column_stack((np.ones(sum(ok)),cov[ok]))
            if sum(ok)>=30 and np.linalg.matrix_rank(design)==design.shape[1]:
                rx=ranks(x[ok]);ry=ranks(y[ok]);rx-=design@np.linalg.lstsq(design,rx,rcond=None)[0];ry-=design@np.linalg.lstsq(design,ry,rcond=None)[0]
                if np.std(rx)>1e-10 and np.std(ry)>1e-10:result=np.corrcoef(rx,ry)[0,1]
        assert sum(ok)==int(r['n']),r
        assert equal(result,num(r['effect'])),r
        ncor+=1
    ck(p+'_all_continuous_effects',True,str(ncor)+' including NA and fixed-covariate partial ranks')
    neff=0
    tech=np.column_stack((np.log1p(arr('RNA_UMI')),np.log1p(arr('nonisotype_ADT_UMI')),arr('RNA_nFeature'),arr('median_log1p_9_isotypes')))
    for r in effects:
        if r['patient']!=p:continue
        one,two=r['contrast'].split('_minus_');a=domains[r['domain']]&np.array([z['anchor']==one for z in rows]);b=domains[r['domain']]&np.array([z['anchor']==two for z in rows])
        if r['sensitivity']=='technical_overlap':
            keep=np.zeros(len(rows),dtype=bool)
            if a.any() and b.any():
                lo=np.maximum(tech[a].min(axis=0),tech[b].min(axis=0));hi=np.minimum(tech[a].max(axis=0),tech[b].max(axis=0))
                keep=((tech>=lo)&(tech<=hi)).all(axis=1)
            a&=keep;b&=keep
        v=arr('ADT_'+r['scale']+'_'+r['marker']);x=v[a&np.isfinite(v)];y=v[b&np.isfinite(v)]
        assert len(x)==int(r['n1']) and len(y)==int(r['n2']),r
        m1=float(np.median(x)) if len(x) else math.nan;m2=float(np.median(y)) if len(y) else math.nan
        assert equal(m1,num(r['median1'])) and equal(m2,num(r['median2'])) and equal(m1-m2,num(r['effect'])),r
        if len(x):assert equal(float(np.quantile(x,.75)-np.quantile(x,.25)),num(r['IQR1'])),r
        if len(y):assert equal(float(np.quantile(y,.75)-np.quantile(y,.25)),num(r['IQR2'])),r
        neff+=1
    ck(p+'_all_anchor_effects',True,str(neff)+' fixed domain/scale/technical-overlap comparisons including NA')

for family,source,keycols,okstatus in [('continuous',relations,['domain','scale','axis','marker','method'],'EVALUABLE'),('contrast',effects,['domain','contrast','sensitivity','scale','marker'],'PATIENT_DIRECTION_ELIGIBLE')]:
    summary=tables(family+'_patient_summary');loos=tables(family+'_patient_LOO')
    for r in summary:
        zz=[x for x in source if all(x[k]==r[k] for k in keycols) and x['status']==okstatus and math.isfinite(num(x['effect']))]
        assert len(zz)==int(r['n_evaluable_patients'])
        expected=statistics.median(num(x['effect']) for x in zz) if zz else math.nan
        assert equal(expected,num(r['median_effect']))
        for l in [l for l in loos if all(l[k]==r[k] for k in keycols)]:
            left=[num(x['effect']) for x in zz if x['patient']!=l['omitted_patient']]
            assert len(left)==int(l['n_remaining']) and equal(statistics.median(left) if left else math.nan,num(l['median_effect']))
    ck(family+'_patient_aggregation_LOO',True,f'{len(summary)} summaries; {len(loos)} LOO rows')

out=P/f'{TASK}_independent_result_checks_v1a.csv'
with out.open('x',encoding='utf-8-sig',newline='') as f:
    w=csv.DictWriter(f,fieldnames=list(checks[0]));w.writeheader();w.writerows(checks)
print(json.dumps(dict(checks=len(checks),passed=sum(x['passed'] for x in checks))))

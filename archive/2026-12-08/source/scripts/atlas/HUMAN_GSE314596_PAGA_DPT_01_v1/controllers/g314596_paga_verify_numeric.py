"""Independent read-back arithmetic; never fits graphs, DPT, KDE or LOESS."""
from pathlib import Path
import json, itertools, math, sys
import numpy as np
import pandas as pd
from g314596_paga_control import W, put, progress
A=W/'remote/analysis'; T=W/'tables'; checks=[]; summaries=[]; windows=[]; trends=[]; ptall={}; state_summaries=[]; patient_summaries=[]
m=pd.read_csv(W/'remote/export/cells.csv',dtype={'cluster':str}).set_index('cell_key')
roots=pd.read_csv(A/'roots.csv').set_index('root')
def ck(name,ok,detail=''):
    checks.append(dict(check=name,passed=bool(ok),detail=str(detail)))
for k,r in itertools.product([15,30],[1,2,3]):
    d=A/f'k{k}/root{r}'; tag=f'k{k}_root{r}'
    if not (d/'numeric_receipt.json').exists():continue
    p=pd.read_csv(d/'all13330_dpt.csv',dtype={'cluster':str}).set_index('cell_key')
    ck(tag+'_keys_order',list(p.index)==list(m.index) and p.index.is_unique)
    p=p.loc[m.index];ptall[tag]=p.DPT
    for state,g in p.groupby('cluster'):
        state_summaries.append(dict(combo=tag,state=state,n=len(g),patients=g.patient_unit_id.nunique(),A=int(g.is_A.sum()),B=int(g.is_B.sum()),median=g.DPT.median(),q25=g.DPT.quantile(.25),q75=g.DPT.quantile(.75),q95=g.DPT.quantile(.95),minimum=g.DPT.min(),maximum=g.DPT.max()))
    for (state,patient),g in p.groupby(['cluster','patient_unit_id']):
        patient_summaries.append(dict(combo=tag,state=state,patient=patient,n=len(g),A=int(g.is_A.sum()),B=int(g.is_B.sum()),median=g.DPT.median(),maximum=g.DPT.max(),median_nCount=g.nCount.median(),median_nFeature=g.nFeature.median()))
    ck(tag+'_frozen_labels',p[['patient_unit_id','cluster','is_A','is_B']].equals(m[['patient_unit_id','cluster','is_A','is_B']]))
    ck(tag+'_complete_finite_bounds',len(p)==13330 and p.DPT.notna().all() and p.DPT.between(0,1).all())
    ck(tag+'_root_zero',p.loc[roots.loc[r,'cell_key'],'DPT']==0)
    ck(tag+'_C6_preserved',int((p.cluster=='6').sum())==1435 and not p.is_excluded.any())
    paths=pd.read_csv(A/f'k{k}/paths.csv').set_index('path_id')
    win=pd.read_csv(d/'windows.csv');errs=[];perpath=[]
    for path,v in win.groupby('path'):
        mask=m.cluster.isin(str(paths.loc[path,'node_ids']).split(',')); inds=np.flatnonzero(mask)
        x=p.DPT.to_numpy()[inds]; aa=m.is_A.to_numpy()[inds];bb=m.is_B.to_numpy()[inds];pat=m.patient_unit_id.to_numpy()[inds]
        for z in v.itertuples():
            sel=np.logical_and(x>=z.start,x<=1 if z.end==1 else x<z.end)
            n=int(sel.sum());a=int(aa[sel].sum());b=int(bb[sel].sum());npat=len(set(pat[sel]))
            errs.append(n==z.n and a==z.A and b==z.B and npat==z.patients and (math.isclose(a/n,z.A_fraction,abs_tol=1e-14) and math.isclose(b/n,z.B_fraction,abs_tol=1e-14) if n else math.isnan(z.A_fraction) and math.isnan(z.B_fraction)))
        perpath.append(dict(combo=tag,path=path,path_cells=len(x),DPT_median=float(np.median(x)),DPT_q95=float(np.quantile(x,.95)),windows=len(v),empty=int((v.n==0).sum()),positive_under10=int(((v.n>0)&(v.n<10)).sum()),max_n=int(v.n.max()),max_A_fraction=float(v.A_fraction.max()),max_B_fraction=float(v.B_fraction.max())))
    ck(tag+'_all_window_counts_fractions_patients',all(errs),len(errs));windows.extend(perpath)
    kde=pd.read_csv(d/'kde.csv');ke=[]
    for group,z in kde.groupby('group'):
        mask=m.is_A if group=='A' else m.is_B if group=='B' else m.cluster==group[1:]
        ke.append(z.n.eq(int(mask.sum())).all() and np.isfinite(z.density).all() and (z.density>=0).all() and math.isclose(float(np.trapezoid(z.density,z.DPT)),1,abs_tol=1e-12))
    ck(tag+'_KDE_denominators_integrals',all(ke),len(ke))
    status=pd.read_csv(d/'loess_status.csv');ck(tag+'_complete_trend_grid',len(status)==10*3*71 and not status[['path','scale','variable']].duplicated().any())
    tv=pd.read_csv(d/'loess_values.csv.gz');ck(tag+'_trend_points',len(tv)==len(status)*101)
    scale=pd.read_csv(A/'scaling_parameters.csv').set_index('variable');maxerr=0.
    for (path,var),g in tv.groupby(['path','variable']):
        raw=g[g.scale=='raw'].value.to_numpy();z=g[g.scale=='zscore'].value.to_numpy();mi=g[g.scale=='minmax'].value.to_numpy();ss=scale.loc[var]
        if ss['sd']>0 and np.isfinite(raw).all():
            maxerr=max(maxerr,float(np.max(abs(z-(raw-ss['mean'])/ss['sd']))),float(np.max(abs(mi-(raw-ss['min'])/(ss['max']-ss['min'])))))
        h=g[g.scale=='raw'];trends.append(dict(combo=tag,path=path,variable=var,first_DPT=h.DPT.iloc[0],last_DPT=h.DPT.iloc[-1],first_value=h.value.iloc[0],last_value=h.value.iloc[-1],min_fitted=h.value.min(),max_fitted=h.value.max(),status=h.status.iloc[0]))
    ck(tag+'_LOESS_affine_scale_consistency',maxerr<1e-8,maxerr)
    for group,mask in [('A',m.is_A),('B',m.is_B),('non_AB',~(m.is_A|m.is_B))]:
        x=p.loc[mask,'DPT'];summaries.append(dict(combo=tag,k=k,root=r,group=group,n=len(x),median=x.median(),q25=x.quantile(.25),q75=x.quantile(.75),q95=x.quantile(.95),fraction_below_005=(x<.05).mean()))
    membership=pd.read_csv(d/'path_membership.csv'); expected=sum(int(m.cluster.isin(str(row.node_ids).split(',')).sum()) for row in paths.itertuples())
    ck(tag+'_membership_rows',len(membership)==expected and not membership[['path','cell_key']].duplicated().any())
corr=[]
for x,y in itertools.combinations(ptall,2):
    corr.append(dict(run1=x,run2=y,n=13330,spearman=ptall[x].rank().corr(ptall[y].rank())))
for name,rows in [('independent_numeric_checks',checks),('independent_candidate_DPT_summary',summaries),('window_information_summary',windows),('raw_trend_endpoints_descriptive',trends),('independent_six_combination_concordance',corr),('state_DPT_summary',state_summaries),('state_patient_DPT_summary',patient_summaries)]:pd.DataFrame(rows).to_csv(T/(name+'.csv'),index=False)
rec=dict(status='PASS' if all(x['passed'] for x in checks) else 'FAIL',combinations_checked=len(ptall),checks=len(checks),new_model_fits=0,scope='Independent saved-output arithmetic; empirical window recount, KDE integrals, cross-scale LOESS linearity, rank-correlation. Not an independent reimplementation of DPT.')
put(W/'receipts/independent_numeric_checks.json',rec);print(json.dumps(rec));assert rec['status']=='PASS'
if '--final' in sys.argv:assert len(ptall)==6
progress('独立数值核验 '+str(len(ptall))+'/6：'+str(len(checks))+' 项通过；无模型重拟合。')

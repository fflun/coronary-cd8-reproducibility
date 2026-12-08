"""Frozen output arithmetic and QA only; never refits, rescores, or selects genes."""
import HUMAN_GSE246315_paired_replication_control_v1a as c
import numpy as np,pandas as pd,json,shutil
from scipy.stats import spearmanr
R=c.RUN;D=R/'remote_final/analysis';T=c.TAB;P=c.TASK
checks=[]
def ck(name,value,detail=''):
 checks.append(dict(check=name,pass_=bool(value),detail=str(detail)));assert value,(name,detail)
def save(df,name):
 p=T/f'{P}_{name}_v1a.csv';assert not p.exists();df.to_csv(p,index=False,na_rep='NA');return p
ret=c.load(R/'numeric_return_v1a.json');ck('remote_exit0_no_active',ret['exit']['exit']==0 and not ret['active'])
receipt=c.load(D/'numeric_complete.json');ck('twelve_fits',receipt['fits']==12)
models=['P8','U7','P8_depth','U7_depth']+[f'LOO_{i}' for i in [3,6,7,8,9,10,11,12]]
end=c.rd(T/f'{P}_frozen_gene_endpoints_v1.csv').set_index('source_feature_id',drop=False)
effects={};parameters=[];librows=[];dsall=c.rd(R/'input/library_design.csv');allcounts=c.rd(R/'input/all_counts.csv.gz').set_index('feature_id')
ledger=c.rd(D/'primary_filter_ledger.csv');mask=ledger.set_index('feature_id')['keep']
mainlibs=dsall.loc[dsall.model=='P8','library'];mc=allcounts[mainlibs];cut=10/mc.sum().median()*1e6
manual=(mc.div(mc.sum(),axis=1)*1e6>=cut).sum(axis=1)>=8;manual&=mc.sum(axis=1)>=15
ck('independent_allfeature_filter',np.array_equal(manual,mask))
for model in models:
 path=D/model;f=c.rd(path/'fixed853_effects.csv').set_index('source_feature_id',drop=False)
 ck(model+'_853_order',list(f.index)==list(end.index))
 ck(model+'_frozen_endpoints',np.allclose(f.frozen_logFC,end.frozen_logFC) and np.array_equal(f.fixed19,end.fixed19) and np.array_equal(f.fixed33,end.fixed33))
 good=f.estimable.to_numpy();ck(model+'_NA_semantics',f.loc[~good,['logFC','F','PValue','FDR_fixed853']].isna().all().all())
 p=f.loc[good,'PValue'].to_numpy();order=np.argsort(p);b=np.minimum(1,np.minimum.accumulate((p[order]*853/np.arange(1,len(p)+1))[::-1])[::-1]);bh=np.empty(len(p));bh[order]=b
 ck(model+'_independent_BH853',np.allclose(bh,f.loc[good,'FDR_fixed853'],rtol=1e-12,atol=1e-14))
 params=c.load(path/'parameters_before_fit.json');ck(model+'_model_rules',params['BH_family']==853 and not params['filter_recomputed'] and params['robust'] and params['legacy']==False and params['coef']=='candidate_statuscandidate')
 ck(model+'_rank',params['rank']==(9 if model in ['P8','P8_depth'] else 8))
 lib=c.rd(path/'library_QC.csv');design=c.rd(path/'design_matrix.csv');delta=c.rd(path/'patient_deltas.csv').set_index('source_feature_id');lc=c.rd(path/'target_logCPM.csv').set_index('target_feature_id')
 ck(model+'_paired_design',len(lib)==2*lib.patient_unit.nunique() and lib.groupby('patient_unit').arm.nunique().eq(2).all() and np.array_equal(design.candidate_statuscandidate,lib.arm.eq('candidate').astype(int)))
 ck(model+'_filtered_lib_sum',np.array_equal(allcounts.loc[mask,lib.library].sum().to_numpy(),lib['lib.size'].to_numpy()))
 for pt in lib.patient_unit.unique():
  cl=lib[(lib.patient_unit==pt)&(lib.arm=='candidate')].library.iloc[0];rl=lib[(lib.patient_unit==pt)&(lib.arm=='reference')].library.iloc[0]
  dd=lc.loc[f.loc[good,'target_feature_ids'],cl].to_numpy()-lc.loc[f.loc[good,'target_feature_ids'],rl].to_numpy()
  ck(model+'_patient_delta_'+pt,np.allclose(dd,delta.loc[f.index[good],pt],rtol=1e-11,atol=1e-12))
 fr=c.load(path/'fit_receipt.json');ck(model+'_receipt',fr['status']=='FIT_COMPLETE' and fr['estimable']==sum(good))
 params.update(estimable=int(sum(good)),fixed19_estimable=int((f.fixed19&f.estimable).sum()));parameters.append(params);librows.append(lib)
 # Frozen input carried a design-only placeholder; expose actual execution separately.
 f=f.rename(columns={'external_effect':'design_placeholder_at_freeze'});f['execution_status']='NUMERIC_EXECUTED';effects[model]=f
 save(f.reset_index(drop=True),model+'_fixed853_effects')
save(pd.DataFrame(parameters),'model_parameter_receipts');save(pd.concat(librows),'all_library_QC')
save(ledger,'primary_filter_ledger');save(c.rd(D/'target_evaluability.csv'),'target_evaluability')
save(c.rd(R/'depth_aggregation_QA.csv'),'depth_aggregation_QA');save(dsall,'library_design')
definition=c.rd(R/'input/definition.csv');save(definition,'definition_exclusion_ledger')
ck('definition_excluded',not effects['P8'].loc[effects['P8'].estimable,'target_feature_ids'].isin(definition.feature_ids).any())
# Same seven patients and candidates, different reference only.
l7=c.rd(D/'LOO_11/library_QC.csv');lu=c.rd(D/'U7/library_QC.csv');ck('same7_patients',set(l7.patient_unit)==set(lu.patient_unit))
for pt in l7.patient_unit.unique():
 a=l7[(l7.patient_unit==pt)&l7.arm.eq('candidate')].library.iloc[0];b=lu[(lu.patient_unit==pt)&lu.arm.eq('candidate')].library.iloc[0];ck('same7_candidate_counts_'+pt,allcounts[a].equals(allcounts[b]))
main=effects['P8'];deltas=c.rd(D/'P8/patient_deltas.csv').set_index('source_feature_id');rows=[]
for fid,row in main[main.fixed19].iterrows():
 expected=np.sign(row.frozen_logFC);lo=np.array([effects[m].loc[fid,'logFC'] for m in models if m.startswith('LOO_')]);pv=deltas.loc[fid].to_numpy(float);dep=effects['P8_depth'].loc[fid]
 if not row.estimable:grade='NOT_EVALUABLE'
 elif row.logFC==0:grade='ZERO_ESTIMATE'
 elif np.sign(row.logFC)!=expected:grade='OPPOSITE_DIRECTION'
 elif row.FDR_fixed853<.05:grade='DIRECTIONAL_STATISTICAL_SUPPORT'
 else:grade='DIRECTION_ONLY_UNCERTAIN'
 stable='INCOMPLETE_SENSITIVITY' if not np.isfinite(lo).all() or not np.isfinite(dep.logFC) else ('STABLE_DIRECTION' if (np.sign(lo)==expected).all() and np.sign(dep.logFC)==expected else 'SENSITIVITY_DEPENDENT')
 r=dict(source_feature_id=fid,gene=row.source_symbol,original_logFC=row.frozen_logFC,original_FDR=row.frozen_FDR,P8_logFC=row.logFC,P8_PValue=row.PValue,P8_FDR_fixed853=row.FDR_fixed853,reason=row.reason,evidence_grade=grade,sensitivity_grade=stable,external_minus_original=row.logFC-row.frozen_logFC,same_direction_magnitude_ratio=abs(row.logFC/row.frozen_logFC) if np.sign(row.logFC)==expected else np.nan,patient_valid=int(np.isfinite(pv).sum()),patient_same_original=int((np.sign(pv)==expected).sum()),patient_same_external=int((np.sign(pv)==np.sign(row.logFC)).sum()),patient_median_delta=float(np.nanmedian(pv)) if np.isfinite(pv).any() else np.nan,LOO_valid=int(np.isfinite(lo).sum()),LOO_same_original=int((np.sign(lo)==expected).sum()),LOO_same_external=int((np.sign(lo)==np.sign(row.logFC)).sum()),LOO_min=float(np.nanmin(lo)) if np.isfinite(lo).any() else np.nan,LOO_max=float(np.nanmax(lo)) if np.isfinite(lo).any() else np.nan)
 for m in ['P8_depth','LOO_11','U7','U7_depth']:r[m+'_logFC']=effects[m].loc[fid,'logFC'];r[m+'_FDR_fixed853']=effects[m].loc[fid,'FDR_fixed853']
 r['U7_minus_same7_CU_logFC']=r['U7_logFC']-r['LOO_11_logFC'];rows.append(r)
summary=pd.DataFrame(rows);save(summary,'fixed19_evidence_summary')
save(deltas.reset_index(),'P8_patient_deltas')
loo=pd.concat([effects[m].assign(omitted_patient=m) for m in models if m.startswith('LOO_')]);save(loo[loo.fixed19].reset_index(drop=True),'fixed19_LOO_effects')
contrast=[]
for fid,r in main.iterrows():
 z=dict(source_feature_id=fid,gene=r.source_symbol,fixed19=r.fixed19)
 for m in ['P8','P8_depth','LOO_11','U7','U7_depth']:z[m]=effects[m].loc[fid,'logFC']
 z.update(depth_minus_main=z['P8_depth']-z['P8'],U_depth_minus_U=z['U7_depth']-z['U7'],U_minus_same7_CU=z['U7']-z['LOO_11']);contrast.append(z)
save(pd.DataFrame(contrast),'depth_and_reference_effects')
origU=c.rd(T/'HUMAN-GSE253903-C1-REFERENCE-COMPOSITION-SENSITIVITY-01_U_primary_all_gene_effects_v1.csv').set_index('feature_id')
comparisons=[]
for name,xx,yy in [('P8_vs_original_main',main.frozen_logFC,main.logFC),('P8_depth_vs_original_main',main.frozen_logFC,effects['P8_depth'].logFC),('U7_vs_original_main',main.frozen_logFC,effects['U7'].logFC),('U7_vs_original_U6',origU.logFC.reindex(main.index),effects['U7'].logFC)]:
 valid=np.isfinite(xx)&np.isfinite(yy);comparisons.append(dict(comparison=name,n=int(valid.sum()),fixed_family=853,same_direction=int((np.sign(xx[valid])==np.sign(yy[valid])).sum()),spearman_rho=float(spearmanr(xx[valid],yy[valid]).statistic),gene_independence_pvalue='NOT_COMPUTED'))
comp=pd.DataFrame(comparisons);save(comp,'fixed853_concordance')
pre=c.load(R/'input_pre.json');post=c.check_inputs();ck('64_frozen_inputs_unchanged',pre==post);c.put(R/'input_post_v1a.json',post)
freeze=c.load(R/'v1a_authorization_and_freeze.json');ck('v1a_freeze_retained',all(c.sha(c.ROOT/x['path'])==x['sha256'] for x in freeze['amendment']))
ck('remote_local_artifact_integrity',all(c.sha(R/'remote_final'/x['path'])==x['sha256'] for x in ret['files']))
save(pd.DataFrame(checks),'numeric_QA')
result=dict(status='NUMERIC_SUMMARY_COMPLETE',fits=12,filtered_genes=int(mask.sum()),fixed853_evaluable=int(main.estimable.sum()),fixed19_evaluable=int(summary.P8_logFC.notna().sum()),grades=summary.evidence_grade.value_counts().to_dict(),sensitivities=summary.sensitivity_grade.value_counts().to_dict(),fixed19_same_direction=int(summary.evidence_grade.isin(['DIRECTIONAL_STATISTICAL_SUPPORT','DIRECTION_ONLY_UNCERTAIN']).sum()),original_up_same=int(((summary.original_logFC>0)&(summary.P8_logFC>0)).sum()),original_down_same=int(((summary.original_logFC<0)&(summary.P8_logFC<0)).sum()),QA=len(checks),remote_files=len(ret['files']),concordance=comparisons)
c.put(R/'summary_receipt_v1a.json',result);print(json.dumps(result,indent=2));print(summary[['gene','original_logFC','P8_logFC','P8_FDR_fixed853','evidence_grade','sensitivity_grade','patient_same_original','LOO_same_original','P8_depth_logFC','U7_logFC']].to_string(index=False))
c.t.log('NUMERIC_SUMMARY_QA_COMPLETE',fits=12,QA=len(checks),new_models_run=False)

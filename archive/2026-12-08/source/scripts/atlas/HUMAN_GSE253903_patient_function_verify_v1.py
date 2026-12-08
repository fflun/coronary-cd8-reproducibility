"""Independent Python checks of paired outputs; no RDS read or model re-fit."""
import hashlib,json,math
from pathlib import Path
import numpy as np
import pandas as pd
ROOT=Path(__file__).resolve().parents[2]
RUN=ROOT/'results/HUMAN_GSE253903_PATIENT_STATE_FUNCTION_01_v1/run01'
W=RUN/'remote/analysis';T=W/'tables'
OUT=RUN/'independent_review';OUT.mkdir(exist_ok=False)
cfg=json.loads((RUN/'inputs.json').read_text());checks=[]
def ck(name,ok,detail=''):
    checks.append(dict(check=name,status='PASS' if bool(ok) else 'FAIL',detail=str(detail)))
    if not ok:raise AssertionError((name,detail))
def sha(p):
    with p.open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def read(n):return pd.read_csv(T/(n+'.csv'))
def matchnum(a,b):return np.allclose(np.asarray(a,dtype=float),np.asarray(b,dtype=float),atol=1e-8,rtol=1e-8,equal_nan=True)
def bh(p):
    p=np.asarray(p);o=np.argsort(p);q=np.minimum.accumulate((p[o]*len(p)/np.arange(1,len(p)+1))[::-1])[::-1];out=np.empty_like(q);out[o]=np.minimum(q,1);return out
try:
    for x in cfg['scientific_inputs']:
        p=ROOT/x['path'];ck('frozen_local:'+x['path'],p.stat().st_size==x['bytes'] and sha(p)==x['sha256'])
    receipt=json.loads((W/'receipt.json').read_text());ck('completed_actual_exit',json.loads((W/'exit.json').read_text())['exit']==0)
    ck('no_unrequested_analysis',not any(receipt[x] for x in ['new_RDS','new_candidate','symptom_analysis','pathway','Mouse']))
    ck('one_RDS_read',receipt['main_RDS_read_count']==1 and (W/'run.stdout').read_text().count('REAL_RDS_READ_START')==1)
    cell=read('cell_analysis_eligibility');src=pd.read_csv(ROOT/'results/tables/HUMAN-GSE253903-FUNCTION-INPUT-REFERENCE-01_analysis_metadata_sidecar_v1.csv')
    ck('2698_order_exact',len(cell)==2698 and cell.cell_key.tolist()==src.cell_key.tolist() and cell.cell_key.is_unique)
    for c in ['cluster','patient_unit_id','exploratory_layer','is_A','is_B','is_AB','nCount','nFeature']:
        ck('frozen_cell_field:'+c,cell[c].equals(src[c]))
    ck('members_90_222_20',(sum(cell.is_A),sum(cell.is_B),sum(cell.is_C6))==(90,222,20))
    patients=[x['patient_unit_id'] for x in cfg['implementation_lock']['primary_pairs']]
    expected=(cell.cluster==1)&cell.patient_unit_id.isin(patients)
    ck('primary_exact_eligibility',cell.primary_C1.equals(expected))
    ck('no_C6_or_other_states_in_primary',set(cell.loc[cell.primary_C1,'cluster'])=={1})
    ck('candidate_ref_143_467',(sum(cell.primary_C1&cell.is_AB),sum(cell.primary_C1&~cell.is_AB))==(143,467))
    priorov=pd.read_csv(ROOT/'results/tables/HUMAN-GSE253903-FUNCTION-INPUT-REFERENCE-01_candidate_reference_coverage_v1.csv').set_index('cell_key')
    ov=cell.cell_key.map(priorov.within_both_marginal_ranges)
    es1=expected&(~cell.is_AB|ov.eq(True));ck('S1_exact_frozen_overlap',cell.S1_depth_overlap.equals(es1))
    ck('S1_131_467',(sum(es1&cell.is_AB),sum(es1&~cell.is_AB))==(131,467))
    pb=pd.read_csv(T/'primary_raw_pseudobulk_14_libraries.csv.gz').set_index('feature_id');s1pb=pd.read_csv(T/'S1_raw_pseudobulk_14_libraries.csv.gz').set_index('feature_id')
    design=read('primary_library_design');sq=read('S1_library_design');lib=read('primary_library_QC')
    ck('full_counts_36601_14',pb.shape==(36601,14) and pb.index.is_unique)
    for label,df,dd,sel in [('PRIMARY',pb,design,expected),('S1',s1pb,sq,es1)]:
        v=df.to_numpy();ck(label+'_all_integer_counts',np.isfinite(v).all() and (v>=0).all() and (v==np.round(v)).all())
        ck(label+'_14_unique_libraries',dd.library_id.is_unique and df.columns.tolist()==dd.library_id.tolist())
        for d in dd.to_dict('records'):
            ids=sel&cell.patient_unit_id.eq(d['patient_unit_id'])&cell.is_AB.eq(d['candidate_status']=='Candidate')
            ck(label+'_yield:'+d['library_id'],int(ids.sum())==d['n_cells'])
            ck(label+'_countsum:'+d['library_id'],int(df[d['library_id']].sum())==int(cell.loc[ids,'nCount'].sum())==d['raw_library_counts'])
    ck('S1_refs_unchanged',s1pb.loc[:,[c for c in pb if c.endswith('Reference')]].equals(pb.loc[:,[c for c in pb if c.endswith('Reference')]]))
    ledger=read('all_feature_filter_ledger').set_index('feature_id');counts=pb.to_numpy();cutoff=10/np.median(counts.sum(axis=0))*1e6
    keep=(counts/(counts.sum(axis=0)[None,:])*1e6>=cutoff).sum(axis=1)>=7;keep &= counts.sum(axis=1)>=15
    ck('native_filter_independent_allgenes',np.array_equal(keep,ledger.filterByExpr_pass))
    ck('filter_totals',np.array_equal(ledger.raw_total,counts.sum(axis=1)))
    exclusions=pd.read_csv(ROOT/'results/tables/HUMAN-GSE253903-FUNCTION-INPUT-REFERENCE-01_selection_evidence_feature_inventory_v1.csv')
    ck('25_exact_definition_ids',set(ledger.index[ledger.selection_or_previously_described])==set(exclusions.feature_ids))
    de=read('primary_all_gene_effects').set_index('feature_id');fam=de.primary_family
    ck('all36601_output',de.index.tolist()==pb.index.tolist())
    ck('new_test_family_exact',np.array_equal(fam,keep & ~pb.index.isin(exclusions.feature_ids)))
    ck('BH_independent',matchnum(de.loc[fam,'FDR'],bh(de.loc[fam,'PValue'])))
    ck('definition_no_new_P_FDR',de.loc[de.selection_or_previously_described,['PValue','FDR']].isna().all().all())
    ck('report_threshold_not_membership',np.array_equal(de.report_flag,(de.FDR<.05)&(de.logFC.abs()>=.5)))
    ck('TMM_product1',abs(np.log(lib['norm.factors']).sum())<1e-8)
    ck('filtered_library_size',matchnum(lib['lib.size'],pb.loc[keep].sum(axis=0)))
    ck('effective_library',matchnum(lib.effective_library,lib['lib.size']*lib['norm.factors']))
    mm=pd.read_csv(W/'primary/design_matrix.csv').drop(columns='library_id').to_numpy()
    ck('paired_design_rank8_df6',mm.shape==(14,8) and np.linalg.matrix_rank(mm)==8)
    ck('candidate_coefficient',np.array_equal(mm[:,-1],design.candidate_status.eq('Candidate').astype(int)))
    top=read('display_top10_predefined_ranking');r=de.loc[fam].copy();r['absFC']=r.logFC.abs();r=r.reset_index().sort_values(['FDR','absFC','feature_id'],ascending=[True,False,True]).head(10)
    ck('top10_order_not_story_selection',top.feature_id.tolist()==r.feature_id.tolist())
    summary=read('gene_patient_consistency_sensitivity_summary').set_index('feature_id')
    delta=pd.read_csv(T/'all_feature_patient_descriptive_delta.csv.gz').set_index('feature_id')
    lcpm=pd.read_csv(W/'primary/descriptive_logCPM.csv').set_index('feature_id')
    for pt in patients:
        nm=pt.split('::')[1];calc=lcpm[nm+'__Candidate']-lcpm[nm+'__Reference']
        ck('patient_logCPM_delta:'+pt,matchnum(delta.loc[calc.index,pt],calc))
    ck('patient_direction_tally',np.array_equal(summary.patient_delta_same_sign_n,(np.sign(delta.to_numpy())==np.sign(de.logFC.to_numpy())[:,None]).sum(axis=1)))
    loo=pd.read_csv(T/'S3_leave_one_patient_out_all_gene_effects.csv.gz')
    ck('7_LOO_allgenes',len(loo)==7*36601 and set(loo.omitted_patient)==set(patients))
    lom=loo.pivot(index='feature_id',columns='omitted_patient',values='logFC').reindex(index=de.index,columns=patients)
    ck('LOO_direction_tally',np.array_equal(summary.LOO_sign_agree_n,(np.sign(lom.to_numpy())==np.sign(de.logFC.to_numpy())[:,None]).sum(axis=1)))
    ck('LOO_minmax',matchnum(summary.LOO_min_logFC,lom.min(axis=1)) and matchnum(summary.LOO_max_logFC,lom.max(axis=1)))
    for i,pt in enumerate(patients,1):
        p=json.loads((W/f'workers/LOO_{i}/parameters_before_fit.json').read_text());d=pd.read_csv(W/f'workers/LOO_{i}/library_QC.csv')
        ck('LOO_exact_omission:'+pt,p['patient_pairs']==6 and set(d.patient_unit_id)==set(patients)-{pt})
        dres=pd.read_csv(W/f'workers/LOO_{i}/all_gene_effects.csv');ff=dres.primary_family
        ck('LOO_BH:'+pt,matchnum(dres.loc[ff,'FDR'],bh(dres.loc[ff,'PValue'])))
    s1=read('S1_depth_overlap_all_gene_effects').set_index('feature_id');ff=s1.primary_family
    ck('S1_BH',matchnum(s1.loc[ff,'FDR'],bh(s1.loc[ff,'PValue'])))
    ck('same_primary_filter_all_sens',all(np.array_equal(pd.read_csv(W/f'workers/{name}/all_gene_effects.csv').low_expression_pass,keep) for name in ['S1']+[f'LOO_{i}' for i in range(1,8)]))
    s2=read('S2_five_patient_descriptive_deltas');ck('S2_five_patients_no_P',len(s2.columns)==6 and not any('PValue' in c or 'FDR' in c for c in s2))
    desc=read('all37_strata_top10_existing_RNA_description');ck('37_strata_descriptive_only',len(desc)==370 and not desc.stable_group_effect_claim.any() and desc.loc[desc.n_candidate<5,'difference'].isna().all())
    ck('analysis_qc_no_FAIL',read('qc_checks').status.eq('PASS').all())
    st=summary[summary.report_flag]
    synopsis=dict(family_n=int(fam.sum()),report_n=int(de.report_flag.sum()),up=int(((de.logFC>0)&de.report_flag).sum()),down=int(((de.logFC<0)&de.report_flag).sum()),report_S1_same_direction=int(st.S1_sign_agreement.eq(True).sum()),report_S1_FDR_lt05=int((s1.loc[st.index,'FDR']<.05).sum()),report_all7_LOO_same_direction=int(st.LOO_sign_agree_n.eq(7).sum()),report_patient_direction_7=int(st.patient_delta_same_sign_n.eq(7).sum()),report_patient_direction_ge6=int(st.patient_delta_same_sign_n.ge(6).sum()),report_S2_five_same_direction=int(st.S2_five_patient_same_sign_n.eq(5).sum()),max_raw_library_ratio=float(lib.raw_library_counts.max()/lib.raw_library_counts.min()),TMM_range=[float(lib['norm.factors'].min()),float(lib['norm.factors'].max())],top10=summary.loc[top.feature_id].reset_index().to_dict('records'))
    (OUT/'result_synopsis.json').write_text(json.dumps(synopsis,ensure_ascii=False,indent=2),encoding='utf-8')
    print(json.dumps(synopsis,ensure_ascii=False,indent=2))
finally:
    pd.DataFrame(checks).to_csv(OUT/'independent_QC.csv',index=False)
    print('Independent checks:',len(checks),'PASS:',sum(x['status']=='PASS' for x in checks),'FAIL:',sum(x['status']=='FAIL' for x in checks))

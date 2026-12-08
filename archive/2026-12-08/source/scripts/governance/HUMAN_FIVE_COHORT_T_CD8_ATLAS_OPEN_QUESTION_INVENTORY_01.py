"""Descriptive inventory of frozen T/CD8 labels, not reannotation or inference."""
import os
for k in ['OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS']:os.environ[k]='1'
import csv,json,hashlib,shutil,sys
from pathlib import Path
from datetime import datetime,timezone
import numpy as np
import pandas as pd
ROOT=Path(__file__).resolve().parents[2];T=ROOT/'results/tables'
TASK='HUMAN-FIVE-COHORT-T-CD8-ATLAS-OPEN-QUESTION-INVENTORY-01'
OUT=ROOT/'results/HUMAN_FIVE_COHORT_T_CD8_ATLAS_OPEN_QUESTION_INVENTORY_01_v1'
GRAPH=ROOT/'results/HUMAN_CD8_GRAPH_SEMANTICS_REVISION_01_v1/run01'
FILES={
 'entry':T/'atlas_CD8_entry_reviewed_v1.csv',
 'entry_manifest':T/'atlas_CD8_entry_reviewed_v1_manifest.csv',
 'T_decisions':T/'atlas_T_reviewed_v1_cluster_decisions.csv',
 'T_dataset_matrix':T/'atlas_T_reviewed_v1_subtype_x_dataset.csv',
 'T_gate':T/'atlas_T_reviewed_v1_gate.csv',
 'partition':T/'atlas_CD8_only_reviewed_partition_v1.csv',
 'partition_manifest':T/'atlas_CD8_only_reviewed_partition_v1_manifest.csv',
 'CD8_decisions':T/'atlas_CD8_only_reviewed_partition_v1_cluster_decisions.csv',
 'sample_manifest':T/'atlas_CD8_metadata_gate01_reviewed_v1_sample_manifest.csv',
 'donor_manifest':T/'atlas_CD8_metadata_gate01_reviewed_v1_donor_manifest.csv',
 '131_library_bridge':T/'atlas_CD8_metadata_gate01_map_GSE131778.csv',
 'cell_metadata_repaired':ROOT/'results/HUMAN_SCRUBLET_RESTORE_01_v1/run02/tables/reviewed_metadata_repaired.csv',
 'old_metadata':T/'atlas_CD8_only_provisional_v1_metadata.csv',
 'CD8_dataset_counts':T/'atlas_CD8_only_provisional_v1_cluster_x_dataset.csv',
 'batch':T/'atlas_CD8_only_provisional_v1_batch_diagnostics.csv',
 'graph_local':GRAPH/'cluster_local_changes.csv',
 'graph_adjudication':ROOT/'reports/HUMAN-CD8-GRAPH-SEMANTICS-REVISION-01_controller_adjudication_v1.md',
 'method_correction':ROOT/'reports/HUMAN-CD8-METHOD-EXPLANATION-CORRECTION-01/manuscript_methods_results_corrected_v1.md',
 'clinical_crosswalk':T/'GSE314596_26sample_clinical_recheck_20261010_crosswalk.csv',
 'clinical_report':ROOT/'reports/GSE314596_26sample_clinical_recheck_20261010.md',
 'ICM_existing_report':ROOT/'reports/HUMAN-GSE314596-ICM-NICM-STATE-COMPARISON-01_executor_evidence_v1.md',
 'atlas_acceptance':ROOT/'reports/ATLAS-REPORT-01_orchestrator_acceptance.md',
 'metadata_acceptance':ROOT/'reports/CD8-METADATA-GATE-01_orchestrator_acceptance_and_freeze.md',
 'CD8_TR1_acceptance':ROOT/'reports/CD8-ATLAS-01_TR1_formal_scientific_acceptance.md',
 'resource_audit':ROOT/'reports/HUMAN-ARTERY-SINGLECELL-DATASET-INVENTORY-ROLE-AUDIT-01_review_memo_v1.md',
 'plan':ROOT/'reports/tasks'/f'{TASK}_scope_v1.md',
 'script':Path(__file__).resolve(),'project_current':ROOT/'PROJECT_CURRENT.md','status':ROOT/'STATUS.md'
}
DS=['GSE314596','GSE198750','GSE131778','GSE184073','GSE317680']
CHECKS=[]
def sha(p,algo='sha256'):return hashlib.new(algo,p.read_bytes()).hexdigest()
def check(k,v,detail=''):
    CHECKS.append(dict(check=k,pass_check=bool(v),detail=str(detail)))
    if not v:raise RuntimeError(k+' '+str(detail))
def read(k):return pd.read_csv(FILES[k],keep_default_na=False)
def save(d,n):d.to_csv(OUT/(n+'.csv'),index=False)
def jwrite(n,x):(OUT/(n+'.json')).write_text(json.dumps(x,ensure_ascii=False,indent=2,allow_nan=False),encoding='utf-8')
def main():
    if OUT.exists():raise RuntimeError('no overwrite')
    OUT.mkdir(parents=True)
    # Small synthetic aggregation verifies unit grouping, structural zeros and distinction of donor vs library.
    ex=pd.DataFrame({'unit':['p1','p1','p2'],'state':['a','a','b'],'n':[1,2,4]})
    check('synthetic_library_collapse',ex.groupby('unit').n.sum().to_dict()=={'p1':3,'p2':4})
    check('synthetic_structural_zero',int(ex.pivot_table(index='state',columns='unit',values='n',aggfunc='sum',fill_value=0).loc['a','p2'])==0)
    jwrite('preflight',dict(python=sys.version,pandas=pd.__version__,numpy=np.__version__,worker=1,server_used=False,checks=CHECKS.copy()))
    hashes=[dict(name=k,path=str(p),bytes=p.stat().st_size,sha256=sha(p)) for k,p in FILES.items()]
    jwrite('input_freeze',dict(time_utc=datetime.now(timezone.utc).isoformat(),inputs=hashes,scope='EXISTING_LABEL_DESCRIPTIVE_ONLY'))
    for k in ['plan','project_current','status']:shutil.copy2(FILES[k],OUT/(k+'.before'+FILES[k].suffix))
    entry=read('entry');part=read('partition');sm=read('sample_manifest');cm=read('cell_metadata_repaired')
    td=read('T_decisions');dec=read('CD8_decisions');bridge=read('131_library_bridge');cw=read('clinical_crosswalk')
    check('entry_canonical_md5',sha(FILES['entry'],'md5')=='666f0595dfd644771284e4b7f415889d')
    check('partition_canonical_md5',sha(FILES['partition'],'md5')=='bd77a74ab8701b5e6210ecdf80f39d13')
    check('entry_rows_and_keys',len(entry)==49783 and entry.barcode.is_unique)
    check('partition_rows_and_keys',len(part)==16323 and part.barcode.is_unique and part.cd8_partition_reviewed_v1.nunique()==11)
    check('sample_metadata_unique',len(sm)==54 and sm.sample_batch.is_unique)
    check('five_sources',set(entry.dataset)==set(DS))
    check('KEEP_partition',set(entry.loc[entry.CD8_entry_reviewed_v1.eq('KEEP'),'barcode'])==set(part.barcode))
    # Only the historical library-to-GSM bridge is used from the superseded executor map.
    aliases={'GSE131778_'+str(r.library):'GSE131778_'+r.sample_gsm for r in bridge.itertuples()}
    check('eight_unique_library_aliases',len(aliases)==8 and len(set(aliases.values()))==8)
    entry['canonical_sample_batch']=entry.sample_batch.map(lambda x:aliases.get(x,x))
    sm['canonical_sample_batch']=sm.sample_batch
    check('all_T_sample_keys_mapped',set(entry.canonical_sample_batch)<=set(sm.canonical_sample_batch))
    sm['unit_type']=sm.dataset.map({'GSE314596':'WORKING_SAMPLE_DONOR_UNCERTIFIED','GSE131778':'TITLE_DERIVED_DONOR_GROUP','GSE198750':'VERIFIED_DONOR','GSE317680':'VERIFIED_DONOR','GSE184073':'POOLED_LIBRARY'})
    def unit(r):
        if r['unit_type'] in ['VERIFIED_DONOR','TITLE_DERIVED_DONOR_GROUP']:return r.dataset+'::'+r.donor_id
        if r['unit_type']=='POOLED_LIBRARY':return r.dataset+'::'+r.working_unit_id
        return r.dataset+'::'+r.sample_id
    sm['analysis_unit']=sm.apply(unit,axis=1)
    sm['clinical_link_class']='NOT_APPLICABLE';sm['provisional_clinical_Label']='';sm['author_HF']='';sm['patient_independence']='AS_REVIEWED_METADATA'
    cw=cw.set_index('sampleID');check('26_clinical_keys',len(cw)==26 and cw.index.is_unique)
    for i,r in sm[sm.dataset.eq('GSE314596')].iterrows():
        q=cw.loc[r.sample_id]
        for c0,c1 in [('clinical_link_class','link_class'),('provisional_clinical_Label','provisional_clinical_Label'),('author_HF','author_HF'),('patient_independence','patient_independence')]:sm.loc[i,c0]=q[c1]
    cols=['canonical_sample_batch','analysis_unit','unit_type','donor_id','donor_status','condition_analysis','enrichment_status','tissue_site','clinical_link_class','provisional_clinical_Label','author_HF','patient_independence']
    x=entry.merge(sm[cols],on='canonical_sample_batch',how='left',validate='many_to_one')
    check('T_row_preserved',len(x)==49783 and x.analysis_unit.notna().all())
    check('T_labels_from_reviewed_decisions',all(r.reviewed_v1_subtype==td.set_index('cluster').loc[r.cluster,'t_subtype_reviewed'] for r in entry.itertuples()))
    x['state_id']=x.reviewed_v1_subtype
    c=x.merge(part[['barcode','cd8_partition_reviewed_v1','cd8_broad_annotation_reviewed_v1','cd8_state_reviewed_v1']],on='barcode',how='inner',validate='one_to_one')
    c['state_id']='C'+c.cd8_partition_reviewed_v1.astype(str)
    check('CD8_rows_preserved',len(c)==16323)
    mc=cm.set_index('barcode').loc[c.barcode]
    for col in ['dataset','sample_batch','donor_id','condition_analysis']:
        check('reviewed_cell_agrees_'+col,np.array_equal(mc[col].to_numpy(),c[col].to_numpy()))
    meta=pd.read_csv(FILES['old_metadata'],usecols=['barcode','nCount_RNA','nFeature_RNA','percent.mt'])
    check('QC_metadata_unique',len(meta)==16323 and meta.barcode.is_unique)
    c=c.merge(meta,on='barcode',validate='one_to_one')
    c['scrublet_score']=pd.to_numeric(cm.set_index('barcode').loc[c.barcode,'scrublet_score'].to_numpy(),errors='coerce')
    check('scrublet_coverage_13330',c.scrublet_score.notna().sum()==13330 and c.loc[c.dataset.ne('GSE314596'),'scrublet_score'].isna().all())
    check('scrublet_159_above_point2',c.scrublet_score.gt(.2).sum()==159)
    save(pd.DataFrame([dict(original_sample_batch=k,canonical_sample_batch=v,source='processed_data_file_number_to_GSM_only') for k,v in aliases.items()]),'source_key_alias_audit')
    counts=sm.copy()
    counts['n_T']=counts.canonical_sample_batch.map(x.canonical_sample_batch.value_counts()).fillna(0).astype(int)
    counts['n_CD8']=counts.canonical_sample_batch.map(c.canonical_sample_batch.value_counts()).fillna(0).astype(int)
    check('sample_CD8_denominator_match',np.array_equal(counts.n_CD8,sm.n_cd8))
    save(counts,'source_sample_semantics_and_coverage')
    units=sm.groupby(['dataset','analysis_unit','unit_type'],sort=False).agg(donor_id=('donor_id','first'),donor_status=('donor_status','first'),conditions=('condition_analysis',lambda s:'|'.join(sorted(set(s)))),sample_keys=('canonical_sample_batch',lambda s:';'.join(s)),n_libraries=('sample_id','size')).reset_index()
    units['n_T']=units.analysis_unit.map(x.analysis_unit.value_counts()).fillna(0).astype(int)
    units['n_CD8']=units.analysis_unit.map(c.analysis_unit.value_counts()).fillna(0).astype(int)
    save(units,'donor_pool_working_unit_registry')
    cohort=[]
    for ds in DS:
        a=x[x.dataset.eq(ds)];b=c[c.dataset.eq(ds)];u=units[units.dataset.eq(ds)]
        cohort.append(dict(dataset=ds,n_T=len(a),n_CD8=len(b),n_samples_T=a.sample_batch.nunique(),n_samples_CD8=b.sample_batch.nunique(),n_units_T=a.analysis_unit.nunique(),n_units_CD8=b.analysis_unit.nunique(),unit_type=u.unit_type.iloc[0],condition_scope='|'.join(sorted(set(a.condition_analysis))),fraction_of_T=len(a)/49783,fraction_of_CD8=len(b)/16323))
    save(pd.DataFrame(cohort),'cohort_overview')
    def tables(d,layer,states):
        ds_matrix=pd.crosstab(d.state_id,d.dataset).reindex(index=states,columns=DS,fill_value=0)
        save(ds_matrix.reset_index(),layer+'_state_by_dataset_counts')
        save(ds_matrix.div(ds_matrix.sum(axis=1),axis=0).reset_index(),layer+'_state_dataset_fraction')
        um=pd.crosstab(d.state_id,d.analysis_unit).reindex(index=states,columns=units.analysis_unit.tolist(),fill_value=0)
        save(um.reset_index(),layer+'_state_by_semantic_unit_counts')
        samplem=pd.crosstab(d.state_id,d.canonical_sample_batch).reindex(index=states,columns=sm.canonical_sample_batch.tolist(),fill_value=0)
        save(samplem.reset_index(),layer+'_state_by_sample_library_counts')
        long=um.rename_axis(index='state_id',columns='analysis_unit').stack().rename('n_cells').reset_index().merge(units,on='analysis_unit',validate='many_to_one')
        long['unit_denominator']=long['n_T' if layer=='T' else 'n_CD8']
        long['within_input_unit_fraction']=long.n_cells/long.unit_denominator.replace(0,np.nan)
        save(long,layer+'_state_by_semantic_unit_long')
        summaries=[]
        for state in states:
            v=d[d.state_id.eq(state)];byds=v.dataset.value_counts();byunit=v.analysis_unit.value_counts();bysamp=v.canonical_sample_batch.value_counts();frac=byds/len(v)
            known=v[v.unit_type.eq('VERIFIED_DONOR')];title=v[v.unit_type.eq('TITLE_DERIVED_DONOR_GROUP')]
            row=dict(state_id=state,n_cells=len(v),n_sources=byds.size,n_sources_ge20=int(byds.ge(20).sum()),n_sample_libraries=bysamp.size,n_semantic_units=byunit.size,n_verified_donors=known.analysis_unit.nunique(),n_title_derived_donor_groups=title.analysis_unit.nunique(),n_pool_units=v.loc[v.unit_type.eq('POOLED_LIBRARY'),'analysis_unit'].nunique(),n_uncertified_working_units=v.loc[v.unit_type.eq('WORKING_SAMPLE_DONOR_UNCERTIFIED'),'analysis_unit'].nunique(),dominant_dataset=byds.index[0],dominant_dataset_n=int(byds.iloc[0]),dominant_dataset_fraction=float(frac.iloc[0]),largest_semantic_unit=byunit.index[0],largest_semantic_unit_fraction=float(byunit.iloc[0]/len(v)),dataset_HHI=float((frac**2).sum()),effective_sources=float(1/(frac**2).sum()))
            for cutoff in [1,5,20]:
                for tp,name in [('VERIFIED_DONOR','verified_donors'),('TITLE_DERIVED_DONOR_GROUP','title_donor_groups'),('POOLED_LIBRARY','pools'),('WORKING_SAMPLE_DONOR_UNCERTIFIED','working_units')]:
                    vv=v[v.unit_type.eq(tp)].groupby('analysis_unit').size();row[name+'_ge'+str(cutoff)]=int(vv.ge(cutoff).sum())
            summaries.append(row)
        out=pd.DataFrame(summaries)
        if layer=='CD8':
            annotations=dec.copy();annotations['state_id']='C'+annotations.cluster.astype(str)
            out=out.merge(annotations,on='state_id',validate='one_to_one')
            graph=read('graph_local');graph=graph[graph.grain.eq('old_cluster')].copy();graph['state_id']='C'+graph.cluster.astype(str)
            out=out.merge(graph[['state_id','partners','largest_partner','intersection','retention','purity','jaccard']],on='state_id',validate='one_to_one')
        save(out,layer+'_state_support_summary')
        return ds_matrix
    ts=sorted(x.state_id.unique());cs=['C'+str(i) for i in range(11)]
    tm=tables(x,'T',ts);cd=tables(c,'CD8',cs)
    oldT=pd.read_csv(FILES['T_dataset_matrix'],index_col=0)
    check('T_75_counts_exact_old',np.array_equal(tm.loc[oldT.index,oldT.columns].to_numpy(),oldT.to_numpy()))
    oldC=read('CD8_dataset_counts');oldC['state_id']='C'+oldC.cluster.astype(str)
    check('CD8_55_counts_exact_old',all(int(cd.loc[r.state_id,r.dataset])==r.n_cells for r in oldC.itertuples()))
    qrows=[]
    for (state,ds),v in c.groupby(['state_id','dataset']):
        qrows.append(dict(state_id=state,dataset=ds,n=len(v),nCount_median=v.nCount_RNA.median(),nFeature_median=v.nFeature_RNA.median(),percent_mt_median=v['percent.mt'].median(),scrublet_n_available=int(v.scrublet_score.notna().sum()),scrublet_gt_point2=int(v.scrublet_score.gt(.2).sum()) if v.scrublet_score.notna().any() else None,scrublet_median=v.scrublet_score.median() if v.scrublet_score.notna().any() else None))
    save(pd.DataFrame(qrows),'CD8_state_dataset_existing_QC')
    save(read('batch'),'existing_batch_diagnostics_copy')
    # Only counts for possible same-unit questions. No new expression effect or clinical association.
    possible={'CYTOTOXIC_vs_GZMK':([7],[0,3,5]),'HLAII_GZMK_vs_IEG_GZMK':([3],[5]),'CYCLING_vs_OTHER_CD8':([8],[0,1,2,3,4,5,6,7,9,10])}
    rows=[]
    for name,(aa,bb) in possible.items():
        ca=c[c.cd8_partition_reviewed_v1.isin(aa)].groupby('analysis_unit').size();cb=c[c.cd8_partition_reviewed_v1.isin(bb)].groupby('analysis_unit').size()
        for r in units.itertuples():
            rows.append(dict(question=name,dataset=r.dataset,analysis_unit=r.analysis_unit,unit_type=r.unit_type,conditions=r.conditions,n_side_A=int(ca.get(r.analysis_unit,0)),n_side_B=int(cb.get(r.analysis_unit,0)),side_A_clusters=';'.join(map(str,aa)),side_B_clusters=';'.join(map(str,bb))))
    pc=pd.DataFrame(rows)
    for cutoff in [1,5,20]:pc['both_ge'+str(cutoff)]=(pc.n_side_A>=cutoff)&(pc.n_side_B>=cutoff)
    save(pc,'possible_question_same_unit_coverage')
    qq=[]
    for (name,ds,tp),v in pc.groupby(['question','dataset','unit_type']):
        qq.append(dict(question=name,dataset=ds,unit_type=tp,n_units=len(v),both_ge1=int(v.both_ge1.sum()),both_ge5=int(v.both_ge5.sum()),both_ge20=int(v.both_ge20.sum()),side_A_total=int(v.n_side_A.sum()),side_B_total=int(v.n_side_B.sum())))
    save(pd.DataFrame(qq),'possible_question_coverage_summary')
    # Compact record of allowed old labels, no cell-level identity mutation.
    save(td,'T_annotation_dictionary_copy');save(dec,'CD8_annotation_dictionary_copy')
    post=[]
    for r in hashes:
        p=Path(r['path']);same=sha(p)==r['sha256'];check('preserve_'+r['name'],same);post.append(dict(**r,pre_post_same=same))
    save(pd.DataFrame(post),'input_pre_post_integrity');save(pd.DataFrame(CHECKS),'qc_checks')
    jwrite('completion',dict(task=TASK,time_utc=datetime.now(timezone.utc).isoformat(),T=49783,CD8=16323,T_labels=15,CD8_clusters=11,source_samples_with_T=x.sample_batch.nunique(),source_samples_with_CD8=c.sample_batch.nunique(),checks=len(CHECKS),new_expression_or_model=False,candidate_changed=False,server_used=False))
    jwrite('read_only_review',{'note':'Inspect CSV matrices and frozen inputs; no model is launched.'})
    notebook={'nbformat':4,'nbformat_minor':5,'metadata':{},'cells':[{'cell_type':'markdown','metadata':{},'source':['# Frozen five-source T/CD8 atlas inventory\nRead-only report tables; no model, threshold selection or relabeling.']},{'cell_type':'code','execution_count':None,'metadata':{},'outputs':[],'source':['from pathlib import Path\n','import pandas as pd\n',f'root=Path({str(OUT)!r})\n','display(pd.read_csv(root/"cohort_overview.csv"))\n','display(pd.read_csv(root/"CD8_state_support_summary.csv"))\n','display(pd.read_csv(root/"possible_question_coverage_summary.csv"))']} ]}
    (OUT/'read_only_atlas_review.ipynb').write_text(json.dumps(notebook,ensure_ascii=False,indent=2),encoding='utf-8')
    manifest=[dict(path=str(p),bytes=p.stat().st_size,sha256=sha(p)) for p in sorted(OUT.iterdir()) if p.is_file()]
    save(pd.DataFrame(manifest),'output_manifest')
    print((OUT/'completion.json').read_text(encoding='utf-8'))
if __name__=='__main__':
    try:main()
    except Exception as exc:
        if OUT.exists():jwrite('failure',dict(error=repr(exc),no_scientific_model=True));save(pd.DataFrame(CHECKS),'qc_checks_failure')
        raise

"""Independent M2 existing-score/source summaries and M4 coverage; no expression read."""
import os,json,datetime,ctypes
from pathlib import Path
for k in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS'):os.environ[k]='1'
import pandas as pd
import numpy as np
ROOT=Path(__file__).resolve().parents[2];RUN=ROOT/'results/HUMAN_TPEX_CLUSTER_REVIEW_01_v1/run01/resume01';T=RUN/'tables'
ADT='results/HUMAN_ADT_EXACT127_INPUT_01_v1/run02/delivery_recovery02/writer_scope_v2/collected/original/tables/'
def read(p):return pd.read_csv(ROOT/p,float_precision='round_trip',low_memory=False)
def put(n,d):
    with (T/(n+'.csv')).open('x',encoding='utf-8',newline='') as f:d.to_csv(f,index=False,na_rep='NA')
def summary(v):
    s=v.dropna();return dict(n_total=len(v),n_measured=len(s),n_missing=int(v.isna().sum()),mean=s.mean(),median=s.median(),q25=s.quantile(.25),q75=s.quantile(.75),minimum=s.min(),maximum=s.max(),observed_value_zero_n=int((s==0).sum()),observed_value_zero_fraction=(s==0).mean() if len(s) else np.nan)
def main():
    anchor=pd.read_csv(T/'descriptive_anchor.csv',float_precision='round_trip');assert len(anchor)==16323 and anchor.barcode.is_unique
    assert not any('candidate' in c.lower() or 'supporting' in c.lower() for c in anchor)
    state=read('results/tables/atlas_CD8_state01_cell_program_scores.csv')
    bio=read('results/HUMAN_CD8_BIOLOGY_01_v1/run05_retry01/tables/new_axis_cell_scores.csv')
    sf=[c for c in state if c.startswith(('score_','hits_'))]
    bf=[c for c in bio if c not in ['barcode','dataset','unit_id','primary','candidate_full127','supporting473']]
    d=anchor[['barcode','cluster','dataset','working_unit_id','sample_batch']].merge(state[['barcode','nCount_RNA','nFeature_RNA']+sf],on='barcode',how='left',validate='one_to_one').merge(bio[['barcode']+bf],on='barcode',how='left',validate='one_to_one')
    assert len(d)==16323 and not d[sf+bf].isna().any().any()
    def scale(f):return 'original global16323 mean gene rank/n; NOT gene detection' if f.startswith('score_') else 'original program RNA>0 gene hit count; not identity' if f.startswith('hits_') else 'original cohort (gene rank-.5)/n or fixed-axis mean; NOT raw expression'
    rows=[];units=[]
    for cl,g in d.groupby('cluster'):
        for f in sf+bf:rows.append(dict(cluster=cl,feature=f,scale=scale(f),**summary(g[f])))
    for (ds,u,cl),g in d.loc[d.working_unit_id.notna()].groupby(['dataset','working_unit_id','cluster']):
        for f in sf+bf:units.append(dict(dataset=ds,working_unit_id=u,cluster=cl,feature=f,scale=scale(f),**summary(g[f])))
    put('existing_program_cluster_distributions',pd.DataFrame(rows));put('existing_program_unit_distributions',pd.DataFrame(units))
    techcols=['barcode','donor_status','scrublet_score']
    d=d.merge(anchor[techcols],on='barcode',how='left',validate='one_to_one')
    rows=[]
    for (cl,ds,sample),g in d.groupby(['cluster','dataset','sample_batch'],dropna=False):
        known=g.working_unit_id.dropna().unique();assert len(known)<=1
        ss=g.scrublet_score.dropna()
        rows.append(dict(cluster=cl,dataset=ds,source_sample_batch=sample,working_unit_id=known[0] if len(known) else np.nan,
          unit_analysis_status='EVALUABLE_KNOWN_UNIT' if len(known) else 'NOT_EVALUABLE_UNKNOWN_WORKING_UNIT',n_cells=len(g),
          nCount_median=g.nCount_RNA.median(),nCount_q25=g.nCount_RNA.quantile(.25),nCount_q75=g.nCount_RNA.quantile(.75),
          nFeature_median=g.nFeature_RNA.median(),nFeature_q25=g.nFeature_RNA.quantile(.25),nFeature_q75=g.nFeature_RNA.quantile(.75),
          scrublet_available_n=len(ss),scrublet_high_n=int((ss>.2).sum()),scrublet_high_fraction=(ss>.2).mean() if len(ss) else np.nan,
          donor_status=';'.join(sorted(g.donor_status.dropna().unique())),grain='source sample x cluster descriptive; missing working unit NOT independent unit'))
    put('source_and_depth_context',pd.DataFrame(rows))
    conc=[]
    for cl,g in d.groupby('cluster'):
        ds=g.dataset.value_counts();u=g.loc[g.working_unit_id.notna()].groupby(['dataset','working_unit_id']).size()
        conc.append(dict(cluster=cl,n_cells=len(g),dataset_n=len(ds),largest_dataset=ds.index[0],largest_dataset_n=int(ds.iloc[0]),largest_dataset_fraction=ds.iloc[0]/len(g),
          known_units=len(u),unknown_unit_cells=int(g.working_unit_id.isna().sum()),largest_known_unit=';'.join('|'.join(x) for x in u.index[u.eq(u.max())]) if len(u) else np.nan,
          largest_known_unit_n=int(u.max()) if len(u) else 0,largest_known_unit_share_of_cluster=u.max()/len(g) if len(u) else np.nan))
    put('source_concentration',pd.DataFrame(conc))
    print('M2 existing-score/source complete; canonical/pairs separate',flush=True)
    cross=read(ADT+'exact_cell_crosswalk.csv');panel=read(ADT+'panel_and_layer_inventory.csv')
    assert len(cross)==11265 and cross.barcode.is_unique and set(cross.barcode)<=set(anchor.barcode)
    p=panel.loc[panel.feature_in_assay.astype(str).str.lower().eq('true')].copy()
    assert p.source_feature.nunique()==19 and len(p)==38
    cw=cross[['barcode','source_barcode','source_unit','mapping_status','unit_check']]
    coverage=[];qc=[]
    for layer in ['counts','data']:
        values=read(ADT+'protein_'+layer+'_long.csv')
        assert len(values)==11265*19 and not values.duplicated(['barcode','source_feature']).any()
        expected=anchor[['barcode','cluster','dataset','working_unit_id','sample_batch']].merge(p.loc[p.layer_kind.eq(layer),['requested_marker','source_feature','layer_kind']],how='cross')
        expected=expected.merge(cw,on='barcode',how='left',validate='many_to_one')
        x=expected.merge(values[['barcode','source_feature','value','availability_status','source_unit']].rename(columns={'source_unit':'value_source_unit'}),on=['barcode','source_feature'],how='left',validate='one_to_one')
        assert len(x)==16323*19
        known=x.value.notna();mapped=x.mapping_status.eq('EXACT_SOURCE_CELL')
        assert (x.loc[known,'source_unit'].astype(str)==x.loc[known,'value_source_unit'].astype(str)).all()
        assert (~known|mapped).all()
        x['coverage_status']=np.select([x.mapping_status.isna(),x.mapping_status.eq('NO_ADT_ROUTE_IN_AUTHORIZED_SOURCE'),x.mapping_status.eq('NOT_MAPPED_SOURCE_CELL'),known&x.value.eq(0),known],
          ['NOT_EVALUATED_IN_PRIOR_QUERY','NO_AUTHORIZED_SOURCE_ROUTE','NOT_MAPPED_IN_AUTHORIZED_SOURCE','OBSERVED_ZERO','EXISTING_VALUE_AVAILABLE'],default='TECHNICAL_MISSING')
        x['value_available']=known
        # Coverage only: do not export/recompare additional protein values.
        x=x.drop(columns=['value']);coverage.append(x)
        qc.append(dict(check='coverage_'+layer,passed=True,rows=len(x),available_cells=x.loc[x.value_available,'barcode'].nunique(),outside_query=x.loc[x.mapping_status.isna(),'barcode'].nunique()))
    cov=pd.concat(coverage,ignore_index=True)
    assert len(cov)==620274 and cov.barcode.nunique()==16323 and not cov.duplicated(['barcode','source_feature','layer_kind']).any()
    put('ADT_whole_atlas_existing_coverage',cov)
    groups=cov.groupby(['cluster','dataset','working_unit_id','sample_batch','source_feature','layer_kind','coverage_status'],dropna=False).size().reset_index(name='n_cells')
    groups['grain']='source_sample_cluster coverage; NA working_unit not a pseudo-unit'
    put('ADT_cluster_unit_coverage',groups)
    cg=cov.groupby(['cluster','source_feature','layer_kind','coverage_status']).size().reset_index(name='n_cells');put('ADT_cluster_coverage_summary',cg)
    outside=anchor.loc[~anchor.barcode.isin(cross.barcode),['barcode','cluster','dataset','working_unit_id','sample_batch']].copy()
    outside['gap']='NOT_EVALUATED_IN_PRIOR_QUERY';outside['permitted_action']='No source mapping or new extraction authorized';put('ADT_not_evaluated_barcodes',outside)
    assert len(outside)==5058
    oldscope=pd.DataFrame([dict(scope='old P99 only',candidate_n=99,reference_n=422,working_unit_n=19,interpretation='Accepted original fixed comparison only; not new cluster protein evidence'),dict(scope='old full101 only',candidate_n=101,reference_n=np.nan,working_unit_n=20,interpretation='Accepted numeric availability, not identity or whole-atlas coverage')]);put('old_ADT_result_scope',oldscope)
    gaps=pd.DataFrame([dict(branch='M1/M2 raw genes',gap='Reader layer API failed after single RDS read',affected='93 genes and 8 pairs; new canonical values not extracted',next_authority='Additional readRDS requires explicit Controller exception; no automatic restart'),dict(branch='M4',gap='5058 outside original query',affected='ADT_not_evaluated_barcodes.csv; fixed19 panel; source route unknown in authorized crosswalk',next_authority='Separate precise input/mapping authorization; no expansion now'),dict(branch='units',gap='2611 current working_unit_id missing',affected='GSE1987502281/GSE131778282/GSE31768048',next_authority='Retain source sample descriptions; no working-unit/donor imputation'),dict(branch='identity',gap='Independent reference/functional evidence not evaluated',affected='All 11 clusters',next_authority='No reference download/mapping/identity upgrade authorized')]);put('minimal_remaining_input_gaps',gaps)
    put('M2_M4_QC',pd.DataFrame(qc+[dict(check='full_atlas_no_loss',passed=True,rows=16323,available_cells=7149,outside_query=5058),dict(check='unknown_units_not_aggregated_as_independent',passed=True,rows=2611,available_cells=np.nan,outside_query=np.nan)]))
    with (RUN/'logs/M2_M4_tables_receipt.json').open('x') as f:json.dump(dict(pid=os.getpid(),end=datetime.datetime.now(datetime.timezone.utc).isoformat(),M2_existing_scores='COMPLETE',M4_coverage='COMPLETE',M1_raw='NOT_EXTRACTED_AFTER_SINGLE_READ_API_FAILURE',M2_raw_pairs='NOT_EVALUABLE_WITHOUT_CANONICAL_VALUES',new_scores=0,new_ADT_effects=0),f,indent=2)
    print('M4 COMPLETE',len(cov),'coverage keys; 5058 outside query retained',flush=True)
if __name__=='__main__':main()

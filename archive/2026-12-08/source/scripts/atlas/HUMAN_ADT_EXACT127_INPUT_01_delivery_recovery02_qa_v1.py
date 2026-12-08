"""Local independent technical input QA; no expression transformation/comparison."""
from pathlib import Path
import pandas as pd,numpy as np,json,hashlib,traceback
ROOT=Path(__file__).resolve().parents[2]
BASE=ROOT/'results/HUMAN_ADT_EXACT127_INPUT_01_v1/run02/delivery_recovery02/writer_scope_v2'
SRC=BASE/'collected/original';OUT=BASE/'qa_v1';OUT.mkdir(exist_ok=False)
checks=[]
def read(p):return pd.read_csv(p,dtype=str,keep_default_na=False)
def tab(n):return read(SRC/'tables'/f'{n}.csv')
def truth(s):return s.str.lower().eq('true')
def write(n,d):d.to_csv(OUT/(n+'.csv'),index=False,na_rep='NA')
def ck(ok,name,details=''):
    checks.append(dict(check=name,passed=bool(ok),details=str(details)))
    if not ok:
        write('technical_QC',pd.DataFrame(checks));raise AssertionError(name)
def main():
    q=read(ROOT/'results/HUMAN_ADT_EXACT127_INPUT_01_v1/run01/tables/query_membership_prelock.csv').set_index('barcode',drop=False)
    x=tab('exact_cell_crosswalk').set_index('barcode',drop=False)
    inv=tab('source_cell_inventory').set_index('source_barcode',drop=False)
    layers=tab('source_layer_cell_inventory');struct=tab('source_layer_structure');panel=tab('panel_and_layer_inventory');probes=tab('authorized_value_probes')
    roles=read(ROOT/'results/HUMAN_SCRUBLET_RESTORE_01_v1/run02/tables/reference_role_repaired.csv').set_index('barcode',drop=False)
    pairs=read(ROOT/'results/HUMAN_ADT_EXACT127_INPUT_01_v1/run01/tables/frozen_pair_trace_prelock.csv')
    ck(len(roles)==16323 and roles.index.is_unique,'frozen_atlas16323')
    ck(truth(roles.candidate_full127).sum()==127 and truth(roles.supporting473).sum()==473,'frozen127_473')
    ck(len(q)==11265 and q.index.is_unique and x.index.is_unique and set(x.index)==set(q.index),'query_crosswalk_keys11265')
    x=x.loc[q.index]
    for col in q.columns:
        if col=='mapping_status':continue
        ck((q[col]==x[col]).all(),'query_column_preserved_'+col)
    ck(len(inv)==13729 and inv.index.is_unique,'source_inventory13729_unique')
    ck(not layers.duplicated(['assay','layer','source_barcode']).any(),'actual_layer_unique_keys')
    for (assay,layer),g in layers.groupby(['assay','layer']):
        keys=set(g.source_barcode);flag=f'{assay}__{layer}__present'
        ck(keys<=set(inv.index) and set(inv.index[truth(inv[flag])])==keys,'inventory_actual_layer_'+flag)
        st=struct[(struct.assay==assay)&(struct.layer==layer)]
        ck(len(st)==1 and int(st.iloc[0].n_cells)==len(keys),'layer_dimension_'+flag)
    route=q.dataset.eq('GSE314596');source=pd.Series('NA',index=q.index,dtype=str)
    source.loc[route]=q.loc[route,'barcode'].str.removeprefix('atlas_GSE314596_')
    ck(route.sum()==8735 and source[route].is_unique,'source_query8735_unique')
    ck((source==q.source_query_barcode).all(),'independent_exact_one_prefix')
    hits=route & source.isin(inv.index)
    ck((hits==truth(x.source_cell_hit)).all(),'independent_crosswalk_hits')
    ck((x.loc[hits,'source_unit']==source[hits].map(inv.source_unit)).all(),'source_unit_mapping')
    ck((x.loc[hits,'source_unit']==q.loc[hits,'unit_id']).all(),'source_unit_equals_frozen_unit')
    ck((x.loc[hits,'unit_check']=='EXACT_UNIT_MATCH').all(),'unit_check_labels')
    ck((x.loc[route&~hits,'mapping_status']=='NOT_MAPPED_SOURCE_CELL').all() and (x.loc[~route,'mapping_status']=='NO_ADT_ROUTE_IN_AUTHORIZED_SOURCE').all(),'mapping_reason_semantics')
    for kind in ['counts','data']:
        keys=set(layers[(layers.assay=='ADT')&layers.layer.str.match('^'+kind+'(\\.|$)')].source_barcode)
        ck((truth(x['ADT_'+kind+'_cell_present'])==(route&source.isin(keys))).all(),'ADT_layer_presence_'+kind)
    rn=set(layers[layers.assay=='RNA'].source_barcode)
    ck((truth(x.RNA_cell_present)==(route&source.isin(rn))).all(),'RNA_name_presence_only')
    roles=roles.loc[q.index]
    candidates=set(q.index[truth(q.candidate_full127)])
    for col,n in [('candidate_full127',127),('primary126',126),('unmatched1',1),('fixed_reference630',630),('reference_N',500),('reference_M',2343),('reference_A',8284)]:ck(truth(q[col]).sum()==n,col+'_frozen_n')
    ck((truth(q.candidate_full127)==truth(roles.candidate_full127)).all(),'candidate_membership_exact')
    ck(not truth(roles.supporting473).any(),'no_supporting_in_query')
    ck((truth(q.primary126)==(truth(roles.candidate_full127)&truth(roles.primary))).all(),'primary126_original_membership')
    for a,b in [('reference_N','N'),('reference_M','M'),('reference_A','A')]:ck((truth(q[a])==(truth(roles.eligible)&truth(roles[b]))).all(),'reference_definition_'+a)
    ck((truth(q.reference_M)&truth(q.reference_A)).sum()==74,'M_A_overlap74')
    ck(len(pairs)==630 and pairs.barcode.is_unique and set(pairs.barcode)==set(q.index[truth(q.fixed_reference630)]),'frozen_reference630_exact')
    ck(pairs.pairing_candidate_barcode.nunique()==126 and q.loc[truth(q.primary126),'stratum_id'].nunique()==60,'frozen_pair126_strata60')
    for row in pairs.itertuples():
        c=q.loc[row.pairing_candidate_barcode];r=q.loc[row.barcode]
        ck(c.dataset==r.dataset and c.unit_id==r.unit_id and c.cluster==r.cluster,'pair_same_stratum_'+row.barcode)
    features=tab('source_ADT_feature_names');scope=read(SRC/'inputs/prior_panel_scope.csv');expected=dict(zip(scope.loc[scope.prior_marker!='NCR1','prior_marker'],scope.loc[scope.prior_marker!='NCR1','documented_feature']))
    ck(len(features)==279 and features.source_feature.is_unique,'feature_names279_only')
    ck(set(panel.requested_marker)==set(scope.prior_marker) and len(panel)==40,'panel20_two_layers')
    ck(panel.loc[panel.requested_marker=='NCR1','status'].eq('NOT_MEASURED_FEATURE').all(),'NCR1_not_measured_no_substitute')
    populations=['candidate_full127','primary126','unmatched1','fixed_reference630','reference_N','reference_M','reference_A']
    coverage=[];stats=[];avail=[];probe_results=[]
    for kind in ['counts','data']:
        z=tab('protein_'+kind+'_long');ck(len(z)==214035 and not z.duplicated(['barcode','source_feature','layer_kind']).any(),'long_unique214035_'+kind)
        ck(set(z.barcode)==set(q.index) and set(z.source_feature)==set(expected.values()) and z.layer_kind.eq(kind).all(),'long_scope_'+kind)
        ck(z.requested_marker.map(expected).eq(z.source_feature).all(),'exact_marker_feature_'+kind)
        for c in ['source_barcode','source_unit','dataset','unit_id','cluster']:ck(z[c].eq(z.barcode.map(x[c])).all(),'value_table_metadata_'+kind+'_'+c)
        for c in ['barcode','source_feature']:ck(z.groupby(c).size().eq(19 if c=='barcode' else 11265).all(),'cartesian_closure_'+kind+'_'+c)
        numeric=pd.to_numeric(z.value.replace('NA',np.nan),errors='raise');measured=z.availability_status.isin(['OBSERVED_ZERO','OBSERVED_NONZERO'])
        ck(np.isfinite(numeric[measured]).all() and numeric[~measured].isna().all(),'finite_NA_semantics_'+kind)
        ck((numeric[z.availability_status.eq('OBSERVED_ZERO')]==0).all() and (numeric[z.availability_status.eq('OBSERVED_NONZERO')]!=0).all(),'zero_nonzero_semantics_'+kind)
        ck(z.loc[~z.barcode.map(route),'availability_status'].eq('NO_ADT_ROUTE_IN_AUTHORIZED_SOURCE').all(),'nonroute_NA_'+kind)
        ck(z.loc[z.barcode.map(route&~hits),'availability_status'].eq('NOT_MAPPED_SOURCE_CELL').all(),'miss_NA_'+kind)
        ck(z.loc[measured,'barcode'].map(hits).all(),'measured_exact_hit_'+kind)
        laysets={name:set(g.source_barcode) for name,g in layers[layers.assay=='ADT'].groupby('layer')}
        ck(all(g.source_barcode.isin(laysets.get(name,set())).all() for name,g in z[measured].groupby('layer')),'measured_actual_layer_keys_'+kind)
        count_valid=bool((numeric[measured]>=0).all() and (numeric[measured]%1==0).all())
        if kind=='counts':ck(count_valid and z.scale_status.eq('NONNEGATIVE_INTEGER_VALUES_SOURCE_COUNTS_LAYER').all(),'count_nonnegative_integer_scale')
        else:ck(z.scale_status.eq('EXISTING_DATA_LAYER_NO_TRANSFORM').all(),'data_existing_scale')
        zi=z.set_index(['barcode','source_feature','layer'])
        for p in probes[probes.layer_kind==kind].itertuples():
            row=zi.loc[(p.barcode,p.source_feature,p.layer)]
            nums=[float(v) if v!='NA' else np.nan for v in [p.source_value,p.exported_value,row.value]]
            ok=(all(np.isnan(v) for v in nums) or np.allclose(nums,nums[0],rtol=1e-14,atol=0)) and p.exact_equal.lower()=='true'
            probe_results.append(dict(barcode=p.barcode,source_feature=p.source_feature,layer=kind,passed=ok,comparison='original_source_probe_vs_exported_CSV; serialization tolerance 1e-14'))
        ck(all(a['passed'] for a in probe_results),'existing_value_probes_'+kind)
        for status,g in z.groupby('availability_status'):stats.append(dict(layer=kind,status=status,value_rows=len(g),distinct_cells=g.barcode.nunique()))
        # Counts only: no protein magnitude aggregation or group effects.
        for pop in populations:
            mask=z.barcode.map(truth(q[pop]));g=z[mask].copy();g['is_finite']=measured[mask].values;g['is_hit']=g.barcode.map(hits)
            for keys,block in g.groupby(['dataset','unit_id','cluster','requested_marker'],dropna=False):
                counts=block.availability_status.value_counts().to_dict()
                coverage.append(dict(population=pop,dataset=keys[0],unit_id=keys[1],cluster=keys[2],marker=keys[3],layer=kind,denominator_cells=len(block),exact_source_cells=int(block.is_hit.sum()),finite_cells=int(block.is_finite.sum()),observed_zero=int(counts.get('OBSERVED_ZERO',0)),observed_nonzero=int(counts.get('OBSERVED_NONZERO',0)),technical_missing=int(counts.get('TECHNICAL_NA/NONFINITE',0)),unavailable_cells=int((~block.is_finite).sum()),finite_proportion=float(block.is_finite.sum()/len(block))))
        for (dataset,unit,marker),g in z.groupby(['dataset','unit_id','requested_marker']):
            finite=g.loc[measured[g.index],'barcode'];cs=set(finite)&candidates
            for ref in ['fixed_reference630','reference_N','reference_M','reference_A']:
                rs=set(finite)&set(q.index[truth(q[ref])]);den=q[(q.dataset==dataset)&(q.unit_id==unit)]
                avail.append(dict(dataset=dataset,unit_id=unit,unit_level=';'.join(sorted(set(den.unit_level))),marker=marker,layer=kind,reference=ref,candidate_denominator=int(truth(den.candidate_full127).sum()),reference_denominator=int(truth(den[ref]).sum()),candidate_finite_n=len(cs),reference_finite_n=len(rs),availability='DESCRIPTIVE_INPUT_AVAILABLE' if cs and rs else 'NA_NOT_EVALUABLE',independent_donor_inference='NOT_AUTHORIZED',protein_comparison='NOT_EXECUTED'))
        del z,zi
    write('value_probe_QC',pd.DataFrame(probe_results));write('value_availability_summary',pd.DataFrame(stats));write('coverage_by_population_unit_marker',pd.DataFrame(coverage));write('comparison_availability',pd.DataFrame(avail))
    distribution=[]
    for pop in populations:
        mask=truth(q[pop])
        for dataset,g in q[mask].groupby('dataset'):
            n=int(hits.loc[g.index].sum());distribution.append(dict(population=pop,dataset=dataset,denominator=len(g),exact_mapped=n,proportion=n/len(g)))
    write('coverage_by_population_dataset',pd.DataFrame(distribution))
    summary={p:dict(denominator=int(truth(q[p]).sum()),exact_mapped=int((truth(q[p])&hits).sum())) for p in populations}
    ck(int(hits.sum())==7149 and summary['candidate_full127']['exact_mapped']==101 and summary['fixed_reference630']['exact_mapped']==484,'independent_receipt_reconciliation7149_101_484')
    rec=json.loads((BASE/'collected/recovery/recovery_receipt.json').read_text());pre=json.loads((SRC/'inputs/source_live_pre.json').read_text());post=rec['source_post']
    ck(all(pre[k]==post[k] for k in ['bytes','mtime_ns','md5','sha256']),'source_pre_post_integrity')
    write('source_object_integrity',pd.DataFrame([dict(observation='ORIGINAL_LIVE_PRE',**pre),dict(observation='POST_OBSERVED_AT_RECOVERY',observed_utc=rec['recovery_observed_utc'],**post)]))
    prov=tab('normalization_and_QC_provenance');write('normalization_and_QC_provenance',prov)
    write('technical_QC',pd.DataFrame(checks))
    result=dict(status='TECHNICAL_QA_COMPLETE',checks=len(checks),query_cells=len(q),exact_hits=int(hits.sum()),populations=summary,source_cells=len(inv),protein_features=19,unmeasured='NCR1',original_exit_code=rec['original_exit_code'],new_readRDS_calls=0,protein_comparisons=0)
    (OUT/'summary.json').write_text(json.dumps(result,indent=2))
    print(json.dumps(result))
try:main()
except Exception:
    (OUT/'error.log').write_text(traceback.format_exc());raise

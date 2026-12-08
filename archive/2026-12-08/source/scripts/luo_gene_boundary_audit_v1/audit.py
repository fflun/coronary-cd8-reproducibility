"""Evidence-only ID conflicts and parent T/NK RNA/protein boundary review."""
from pathlib import Path
import sys,json,hashlib,collections,platform,os
ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT/'results/LUO_SINGLE_COHORT_v1/run01/local_site'))
os.environ.update(OMP_NUM_THREADS='2',OPENBLAS_NUM_THREADS='2',MKL_NUM_THREADS='2')
import numpy as np,pandas as pd
R=ROOT/'results/LUO_GENE_BOUNDARY_AUDIT_v1/run01';T=ROOT/'results/tables/LUO_GENE_BOUNDARY_AUDIT_v1';P=ROOT/'reports/基因ID与父TNK_CD4CD8边界核查_20261114_v1'
for p in [R,T,P]:p.mkdir(parents=True,exist_ok=True)
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def dump(p,x):p.write_text(json.dumps(x,ensure_ascii=False,indent=2,allow_nan=False),encoding='utf-8')
def index_hgnc(docs):
 ix=collections.defaultdict(lambda:collections.defaultdict(set));byid={}
 for d in docs:
  if d.get('status')!='Approved':continue
  hid=d['hgnc_id'];byid[hid]=d
  for typ in ['symbol','prev_symbol','alias_symbol','ensembl_gene_id']:
   vals=d.get(typ,[]);vals=[vals] if isinstance(vals,str) else vals
   for v in vals:ix[v][hid].add(typ)
 return ix,byid
def preflight():
 docs=[dict(status='Approved',hgnc_id='H:1',symbol='A',prev_symbol=['OLD'],alias_symbol=['X'],ensembl_gene_id='ENSG1'),dict(status='Approved',hgnc_id='H:2',symbol='B',alias_symbol=['X','A'])]
 ix,by=index_hgnc(docs);assert set(ix['OLD'])=={'H:1'} and set(ix['X'])=={'H:1','H:2'} and len(ix['A'])==2
 x=pd.DataFrame({'barcode':['a','b','c'],'v':[1,0,2]}).set_index('barcode');y=pd.DataFrame({'barcode':['b','a'],'protein':[3.,4.]}).set_index('barcode');z=x.join(y,validate='one_to_one');assert z.loc['a','protein']==4 and pd.isna(z.loc['c','protein'])
 # Missing protein stays unknown; no negative cell call is inferred.
 assert z.protein.isna().sum()==1
 dump(R/'local_preflight.json',dict(status='PASS',synthetic_only=True,python=platform.python_version(),pandas=pd.__version__,numpy=np.__version__,code_sha=sha(Path(__file__)),tests=['alias ambiguity retained','exact-symbol alias collision retained','barcode join identity','missing protein is unknown']))
 print('LOCAL_PREFLIGHT_PASS')
def input_lock(paths,name):
 rows=[dict(path=str(p.relative_to(ROOT)),bytes=p.stat().st_size,sha256=sha(p)) for p in paths];dump(R/(name+'_input_manifest.json'),rows);return rows
def verify_inputs(rows):assert all(sha(ROOT/z['path'])==z['sha256'] for z in rows)
def genes():
 assert json.loads((R/'local_preflight.json').read_text())['status']=='PASS'
 E=ROOT/'results/LUO_FEATURE_SPACE_AUDIT_v1/run01/collected_final';remote=R/'remote';rec=json.loads((remote/'features_done.json').read_text());assert rec['status']=='FEATURE_METADATA_COMPLETE'
 hp=ROOT/'results/HUMAN_CD8_REFERENCE_MAP_01_v1/run01/sources/hgnc_complete_set.json'
 files=[hp,E/'upstream_feature_presence.csv',E/'gene_retention.csv']+list((remote/'tables').glob('*.csv.gz'))
 lock=input_lock(files,'gene');assert sha(hp)=='5190d7d628c9983b34bc4a6ed7f3523788c61120e6b1734a0b65ca2232d8eba4'
 docs=json.loads(hp.read_text())['response']['docs'];ix,byid=index_hgnc(docs)
 pres=pd.read_csv(E/'upstream_feature_presence.csv').set_index('gene');g=pd.read_csv(E/'gene_retention.csv').set_index('gene')
 sources=list(pres.columns);rawids=collections.defaultdict(set);rawproof=collections.defaultdict(list);rawsumm=[]
 for n,info in rec['raw_features'].items():
  z=pd.read_csv(remote/'tables'/n,keep_default_na=False)
  for v in z.itertuples():
   key=(info['dataset'],v.object_symbol);rawids[key].add(v.raw_id);rawproof[key].append(n)
  rawsumm.append(dict(dataset=info['dataset'],file=n,rows=len(z),duplicate_raw_symbols=int(z.raw_symbol.duplicated(keep=False).sum()),unique_object_symbols=z.object_symbol.nunique(),unique_raw_ids=z.raw_id.nunique(),source_path=info['source_path'],source_sha256=info['sha256']))
 # Recover direct Ensembl evidence only from existing feature fields with actual ENSG values.
 meta_fields=[]
 for ds in sources:
  z=pd.read_csv(remote/'tables'/f'{ds}_feature_metadata.csv.gz',keep_default_na=False)
  assert set(z.feature)==set(pres.index[pres[ds]])
  for col in z.columns[1:]:
   isid=z[col].astype(str).str.fullmatch(r'ENSG\d+(?:\.\d+)?')
   if isid.any():
    meta_fields.append(dict(dataset=ds,column=col,Ensembl_rows=int(isid.sum())))
    for v in z.loc[isid,['feature',col]].itertuples(index=False,name=None):rawids[(ds,v[0])].add(str(v[1]));rawproof[(ds,v[0])].append(f'{ds}_feature_metadata.csv.gz:{col}')
 rows=[]
 for ds in sources:
  for symbol in pres.index[pres[ds]]:
   names=set(ix.get(symbol,{}));ids=rawids.get((ds,symbol),set());baseids={x.split('.')[0] for x in ids};id_candidates=set().union(*(set(ix.get(x,{})) for x in baseids)) if baseids else set()
   issues=[];chosen='';status=''
   if len(baseids)>1:issues.append('multiple_original_IDs_for_object_symbol')
   if len(names)>1:issues.append('symbol_matches_multiple_HGNC_IDs')
   if len(baseids)==1 and len(id_candidates)==1:
    chosen=next(iter(id_candidates));status='original_ID_supported'
    if names and chosen not in names:issues.append('original_ID_disagrees_with_symbol');chosen='';status='ID_symbol_conflict'
   elif len(baseids)>1:status='original_ID_collision'
   elif len(names)==1:
    chosen=next(iter(names));status='unique_symbol_candidate_only'
    if baseids:issues.append('original_ID_not_in_HGNC_snapshot')
   elif len(names)>1:status='ambiguous_symbol'
   else:status='unresolved'
   d=byid.get(chosen,{})
   if chosen and 'symbol' in ix.get(symbol,{}).get(chosen,set()):match='approved_symbol'
   elif chosen:match=';'.join(sorted(ix.get(symbol,{}).get(chosen,set()))) or 'original_ID_only'
   else:match='unresolved'
   rows.append(dict(dataset=ds,source_symbol=symbol,original_ids=';'.join(sorted(ids)),original_id_file=';'.join(sorted(set(rawproof.get((ds,symbol),[])))),original_id_available=bool(ids),candidate_HGNC_IDs=';'.join(sorted(names|id_candidates)),candidate_count=len(names|id_candidates),status=status,chosen_HGNC_ID=chosen,approved_symbol=d.get('symbol',''),HGNC_Ensembl_ID=d.get('ensembl_gene_id',''),match_type=match,issues=';'.join(issues),in_exact_common=symbol in g.index and bool(g.loc[symbol,'in_common'])))
 x=pd.DataFrame(rows);x['within_source_same_ID_rows']=0
 good=x.chosen_HGNC_ID.ne('');x.loc[good,'within_source_same_ID_rows']=x[good].groupby(['dataset','chosen_HGNC_ID']).source_symbol.transform('size').astype(int)
 # No source ID = candidate only, never a certified raw-feature rename. Conflicts not auto-resolved.
 x['one_to_one_candidate']=good&x.within_source_same_ID_rows.eq(1)&~x.issues.str.contains('original_ID_disagrees|multiple_original_IDs|original_ID_not_in_HGNC',regex=True)&(x.candidate_count.eq(1)|x.status.eq('original_ID_supported'))
 x.to_csv(T/'all_source_gene_ID_audit.csv.gz',index=False,compression='gzip')
 conflict=x[(x.candidate_count>1)|(x.within_source_same_ID_rows>1)|x.issues.ne('')].copy();conflict.to_csv(T/'gene_ID_conflicts.csv',index=False)
 x[x.chosen_HGNC_ID.eq('')].to_csv(T/'unresolved_genes.csv.gz',index=False,compression='gzip')
 x.groupby(['dataset','status','one_to_one_candidate']).size().rename('rows').reset_index().to_csv(T/'gene_mapping_summary.csv',index=False)
 pd.DataFrame(rawsumm).to_csv(T/'original_feature_ID_files.csv',index=False)
 # Potential intersections are an audit projection, not a modified matrix.
 sets={ds:set(x.loc[(x.dataset==ds)&x.one_to_one_candidate,'chosen_HGNC_ID']) for ds in sources}
 allcommon=set.intersection(*sets.values());major=set.intersection(*(sets[ds] for ds in ['GSE314596','GSE131778','GSE198750','GSE317680']))
 main=x[x.dataset=='GSE314596'].copy();main['potential_four_source_common']=main.chosen_HGNC_ID.isin(major)&main.one_to_one_candidate;main['potential_five_source_common']=main.chosen_HGNC_ID.isin(allcommon)&main.one_to_one_candidate
 main=main.join(g[['total_UMI','detected_cells']],on='source_symbol')
 recovered=main[~main.in_exact_common & main.potential_five_source_common].copy()
 for ds in sources:
  mapper=x[(x.dataset==ds)&x.one_to_one_candidate].set_index('chosen_HGNC_ID').source_symbol.to_dict();recovered[ds+'_observed_symbol']=recovered.chosen_HGNC_ID.map(mapper)
 recovered.to_csv(T/'potential_recovered_main_source_rows_NOT_APPLIED.csv',index=False)
 main.to_csv(T/'main_source_gene_loss_with_ID_evidence.csv.gz',index=False,compression='gzip')
 panel=pd.read_csv(ROOT/'results/tables/LUO_SINGLE_COHORT_v1/marker_contract.csv');grid=panel.assign(_key=1).merge(pd.DataFrame({'dataset':sources,'_key':1}),on='_key').drop(columns='_key');coverage=grid.merge(x,left_on=['gene','dataset'],right_on=['source_symbol','dataset'],how='left',validate='many_to_one');coverage['present_in_source']=coverage.source_symbol.notna();coverage.to_csv(T/'paper_marker_gene_ID_coverage.csv',index=False)
 verify_inputs(lock)
 report=dict(status='GENE_ID_AUDIT_COMPLETE',HGNC_snapshot='2026-09-09 file, retrieved 2026-09-11, reused SHA-verified',HGNC_sha256=sha(hp),HGNC_records=len(docs),source_rows=len(x),original_ID_rows=int(x.original_id_available.sum()),source_original_ID_coverage=x.groupby('dataset').original_id_available.sum().astype(int).to_dict(),feature_metadata_ID_fields=meta_fields,conflict_rows=len(conflict),unresolved_rows=int(x.chosen_HGNC_ID.eq('').sum()),projected_common_unique_HGNC_IDs=len(allcommon),projected_major_unique_HGNC_IDs=len(major),potential_recovered_main_rows=len(recovered),potential_recovered_expressed_rows=int(recovered.detected_cells.gt(0).sum()),potential_recovered_UMI=int(recovered.total_UMI.sum()),all_main_UMI=int(g.total_UMI.sum()),lost_main_UMI=int(g.loc[~g.in_common,'total_UMI'].sum()),within_source_duplicate_ID_rows=int((x.within_source_same_ID_rows>1).sum()),objects_unchanged=True,renames_applied=0,limitation='HGNC candidate matching is not proof of original alignment reference; no many-to-one merge or matrix update')
 dump(R/'gene_summary.json',report);print(json.dumps(report,ensure_ascii=False,indent=2))

def boundary():
 assert json.loads((R/'local_preflight.json').read_text())['status']=='PASS'
 D=ROOT/'results/LUO_TNK_PARENT_v1/run01/collected_final';old=ROOT/'results/tables/LUO_CD8_ENTRY_PREVIEW_v1'
 paths=[D/'diagnostics/cell_crosswalk.csv.gz',D/'context_raw_panel.csv.gz',D/'ADT_cells.csv.gz',old/'all55719_cell_review.csv.gz',ROOT/'results/tables/LUO_MEMORY_ENTRY_AUDIT_v1/ADT_sample_reference_quantiles.csv',ROOT/'results/tables/LUO_CD4_BOUNDARY_v1/candidate642.csv',ROOT/'results/tables/atlas_CD8_gate01_cell_decisions.csv',ROOT/'results/tables/atlas_CD8_entry_reviewed_v1.csv',D/'parent_QC_fields.csv.gz']
 lock=input_lock(paths,'boundary')
 x=pd.read_csv(paths[0]).set_index('barcode',verify_integrity=True);rna=pd.read_csv(paths[1]).set_index('barcode',verify_integrity=True).loc[x.index];adt=pd.read_csv(paths[2]).set_index('barcode',verify_integrity=True);prior=pd.read_csv(paths[3]).set_index('barcode',verify_integrity=True).loc[x.index];refs=pd.read_csv(paths[4]).set_index('sample_batch',verify_integrity=True);c642=pd.read_csv(paths[5]).set_index('barcode',verify_integrity=True);gate=pd.read_csv(paths[6]).set_index('barcode',verify_integrity=True);qc=pd.read_csv(paths[8]).set_index('barcode',verify_integrity=True)
 assert len(x)==55719 and len(adt)==45820 and len(c642)==642 and x.index.equals(rna.index)
 assert (adt.dataset=='GSE314596').all() and (adt.sample_batch==x.loc[adt.index,'sample_batch']).all()
 for f,gg in [('T_lineage_hits',['CD3D','CD3E','TRAC']),('CD8_hits',['CD8A','CD8B']),('CD4_hits',['CD4']),('gammadelta_hits',['TRDC','TRGC1','TRGC2'])]:
  hits=rna[gg].gt(0).sum(axis=1);assert np.array_equal(hits.loc[gate.index],gate[f]);x['RNA_'+f]=hits
 x=x.join(rna.add_prefix('RNAcounts_'));x=x.join(adt[[c for c in adt if c.startswith(('counts_','CLR_'))]+['ADT_UMI','author_cell_type']]);x['has_ADT']=x.index.isin(adt.index)
 fields=['relative_CD8_protein_review','ADT_reference_available','previous_642','proposed_add_priority','review_category','reason','full_legacy_panel_available','legacy_RNA_no_conflict_T_supported','two_arm_compatible_context']
 x=x.join(prior[fields]);ref=refs.reindex(x.sample_batch).set_axis(x.index)
 replay=x.has_ADT&ref.reference_evaluable.eq(True)&ref.reference_direction_ok.eq(True)&x['CLR_CD8A.1'].ge(ref['CD8_CD8A.1_q50'])&x['CLR_CD4.1'].le(ref['CD8_CD4.1_q75'])&x['CLR_CD3D.1'].ge(ref['CD8_CD3D.1_q25'])
 assert np.array_equal(replay,x.relative_CD8_protein_review)
 baseline=x.old_entry.eq('KEEP');legacy642=baseline&x.has_ADT&x.ADT_UMI.ge(50)&x['CLR_CD4.1'].ge(1.5)&x['CLR_CD8A.1'].lt(1)
 assert set(x.index[legacy642])==set(c642.index)
 assert np.allclose(x.loc[c642.index,['CLR_CD3D.1','CLR_CD4.1','CLR_CD8A.1']],c642[['CLR_CD3D.1','CLR_CD4.1','CLR_CD8A.1']],atol=1e-10)
 # Quantiles of the SAME antibody within the SAME sample: descriptive distances, no new gates.
 for f in ['CD3D.1','CD4.1','CD8A.1','CCR7.1','SELL.1','IL7R.1','CD45RA']:
  for typ in ['CD8','CD4']:x[f'{f}_delta_from_{typ}_sample_median']=x['CLR_'+f]-ref[typ+'_'+f+'_q50']
 for col in ['scrublet_score','doublet_call','percent.mt']:
  if col in qc:x['QC_'+col]=qc[col].reindex(x.index)
 x['audit_action']='EVIDENCE_ONLY_NO_FORMAL_CHANGE'
 x['identity_limit']=np.where(x.has_ADT,'CD8A protein only; no CD8B protein; RNA-derived references are not gold standard','no matched ADT in existing parent export; not protein negative')
 x.to_csv(T/'all55719_RNA_ADT_boundary_evidence.csv.gz',compression='gzip')
 x[x.previous_642].to_csv(T/'existing642_rechecked_NO_NEW_EXCLUSION.csv',encoding='utf-8-sig')
 x[x.proposed_add_priority].to_csv(T/'existing6_rechecked_NO_NEW_ADDITION.csv',encoding='utf-8-sig')
 x[~baseline&x.relative_CD8_protein_review].to_csv(T/'outside_old_KEEP_protein_review_SIGNALS_ONLY.csv.gz',compression='gzip')
 for keys,n in [(['dataset','sample_batch','old_entry'],'sample_boundary_flow'),(['human_cluster','mouse_cluster','old_entry'],'two_arm_cluster_boundary'),(['H30','old_entry'],'H30_boundary')]:
  z=x.groupby(keys,dropna=False).agg(cells=('old_entry','size'),has_ADT=('has_ADT','sum'),prior_CD8_protein_review=('relative_CD8_protein_review','sum'),existing642=('previous_642','sum'),existing6=('proposed_add_priority','sum'),RNA_CD8A_or_B=('RNA_CD8_hits',lambda v:int((v>0).sum())),RNA_CD4_detected=('RNA_CD4_hits',lambda v:int((v>0).sum()))).reset_index();z.to_csv(T/(n+'.csv'),index=False)
 # Cluster-level medians cannot serve as all-cell identity gates; show reference OLD KEEP vs other members.
 profiles=[];sampleprofiles=[]
 for arm in ['human','mouse']:
  for cl,q in x.groupby(arm+'_cluster'):
   for group,z in [('all',q),('old_KEEP',q[q.old_entry=='KEEP']),('outside_old_KEEP',q[q.old_entry!='KEEP'])]:
    if len(z)==0:continue
    row=dict(arm=arm,cluster=int(cl),group=group,n=len(z),sources=z.dataset.nunique(),samples=z.sample_batch.nunique(),ADT_n=int(z.has_ADT.sum()),old642=int(z.previous_642.sum()),prior_CD8_protein_review=int(z.relative_CD8_protein_review.sum()))
    for g in ['CD3D','CD3E','TRAC','CD8A','CD8B','CD4','TCF7','LEF1','CCR7','SELL','CD44','NKG7','GZMK','GZMB','TRDC','TRGC1','TRGC2','FOXP3','IL2RA','KLRD1','GNLY']:row[g+'_RNA_pct']=float(z['RNAcounts_'+g].gt(0).mean()*100)
    for f in ['CD3D.1','CD4.1','CD8A.1','CCR7.1','SELL.1','CD45RA']:row[f+'_median_CLR']=z['CLR_'+f].median()
    profiles.append(row)
    for sample,ss in z[z.has_ADT].groupby('sample_batch'):
     sr=dict(arm=arm,cluster=int(cl),group=group,sample_batch=sample,n=len(ss))
     for f in ['CD3D.1','CD4.1','CD8A.1','CCR7.1','SELL.1','CD45RA']:sr[f+'_median_CLR']=ss['CLR_'+f].median()
     for g in ['CD8A','CD8B','CD4','TCF7','CCR7','SELL']:sr[g+'_RNA_pct']=float(ss['RNAcounts_'+g].gt(0).mean()*100)
     sampleprofiles.append(sr)
 pd.DataFrame(profiles).to_csv(T/'TNK_cluster_RNA_protein_evidence.csv',index=False);pd.DataFrame(sampleprofiles).to_csv(T/'TNK_cluster_sample_protein_evidence.csv',index=False)
 focus=[]
 for group,mask in [('all_old_KEEP',baseline),('existing642',x.previous_642),('old_KEEP_CD8_RNA_double_undetected',baseline&x.RNA_CD8_hits.eq(0)),('old_H30_C7',baseline&x.H30.eq(7)),('old_H30_C9',baseline&x.H30.eq(9)),('existing6',x.proposed_add_priority)]:
  z=x[mask];row=dict(group=group,n=len(z),ADT_n=int(z.has_ADT.sum()),samples=z.sample_batch.nunique(),sources=z.dataset.nunique(),RNA_CD8_both_undetected=int(z.RNA_CD8_hits.eq(0).sum()),RNA_CD4_detected=int(z.RNA_CD4_hits.gt(0).sum()),prior_CD8_protein_review=int(z.relative_CD8_protein_review.sum()),existing642=int(z.previous_642.sum()))
  for f in ['CD3D.1','CD4.1','CD8A.1','CCR7.1','SELL.1','CD45RA']:row[f+'_median_CLR']=float(z['CLR_'+f].median()) if z.has_ADT.any() else None
  focus.append(row)
 pd.DataFrame(focus).to_csv(T/'key_group_boundary_evidence.csv',index=False)
 verify_inputs(lock)
 report=dict(status='PARENT_BOUNDARY_AUDIT_COMPLETE',cells=len(x),RNA_gate_hit_replay=49783,ADT_cells=len(adt),no_ADT=len(x)-len(adt),reference_batches=len(refs),evaluable_reference_batches=int(refs.reference_evaluable.sum()),prior_strict_CD8_protein_hits=int(replay.sum()),legacy642_replayed=int(legacy642.sum()),prior6_replayed=int(x.proposed_add_priority.sum()),outside_KEEP_hits_by_old_status=x[~baseline&replay].old_entry.value_counts().to_dict(),key_groups=focus,inputs_unchanged=True,new_cell_gates=False,formal_changes=0,limitations=['strict prior protein screen is not exclusion rule','CD8B ADT unavailable','protein evidence only GSE314596','RNA used for references, not independent gold standard','raw CD4 RNA zero is selection-dependent','no new clustering or UMAP'])
 dump(R/'boundary_summary.json',report);print(json.dumps(report,ensure_ascii=False,indent=2))
if __name__=='__main__':globals()[sys.argv[1]]()

"""Clinical-table and frozen-CD8 metadata integration only; no expression read."""
from pathlib import Path
import csv,io,json,hashlib,shutil,datetime
import pandas as pd
from g314596_control import ROOT,RUN,sha,put

def save(d,n):d.to_csv(RUN/'tables'/n,index=False,encoding='utf-8-sig',na_rep='NA')
raw=list(csv.reader((RUN/'inputs/clinical_author.csv').open(encoding='utf-8-sig',newline='')))
assert len(raw)==30 and set(map(len,raw))=={35}
lib=json.loads((RUN/'receipts/library_read.json').read_text(encoding='utf-8'))['results'][0]
lr=list(csv.reader(io.StringIO(lib['content'][1])))
assert [r[1:] for r in lr[1:]]==raw[1:], 'Library/local content mismatch'
c=pd.DataFrame(raw[2:],columns=raw[1]);assert c['Seurat sampleID'].is_unique and c.Label.is_unique
assert c['HF etiology'].value_counts().to_dict()=={'ICM':12,'NICM':11,'Donor':5}
assert (c.MI=='1').sum()==8 and set(c.MI)=={'0','1'}
assert c.set_index('Seurat sampleID').loc['sample31','Date of Tx']=='21/19/3'
assert c.set_index('Seurat sampleID').loc['sample31','BMI']=='29/16'
expected={'sample19':'T1068','sample26':'D23-01-21','sample37':'T1117','sample47':'T1131','sample10':'T1049','sample11':'T1053','sample20':'T1071','sample48':'T1133'}
assert all(c.set_index('Seurat sampleID').loc[k,'Label']==v for k,v in expected.items())
m=pd.read_csv(RUN/'inputs/entry_metadata.csv',low_memory=False)
m=m[m.dataset=='GSE314596'].copy();assert len(m)==13330 and m.barcode.is_unique and m.sampleID.nunique()==26
rv=pd.read_csv(RUN/'inputs/reviewed_metadata.csv',low_memory=False);rv=rv[rv.dataset=='GSE314596']
assert set(rv.barcode)==set(m.barcode) and (rv.set_index('barcode').loc[m.barcode,'sample_id'].to_numpy()==m.sampleID.to_numpy()).all()
geo_src=ROOT/'results/GSE314596_14unit_independence_review_20261015/geo_technical_units.csv'
shutil.copy2(geo_src,RUN/'inputs/geo_technical_units.csv')
manifest=json.loads((RUN/'receipts/input_manifest.json').read_text(encoding='utf-8'))
if not any(x['source']==str(geo_src) for x in manifest):manifest.append(dict(source=str(geo_src),staged='inputs/geo_technical_units.csv',bytes=geo_src.stat().st_size,sha256=sha(geo_src)))
put(RUN/'receipts/input_manifest.json',manifest)
g=pd.read_csv(geo_src,dtype=str,keep_default_na=False)
gex=g[g.modality.str.contains('GEX|RNA|Gene',case=False,regex=True)]
print('GEO_MODALITIES',g.modality.unique().tolist(),'GEX_UNITS',gex.unit.nunique())
counts=m.groupby('sampleID').size().rename('n_frozen_CD8').reset_index()
old=m.groupby('sampleID').HF.agg(lambda s:';'.join(sorted(set(s.astype(str))))).rename('legacy_object_HF').reset_index()
u=sorted(set(c['Seurat sampleID'])|set(m.sampleID)|set(gex.unit)|{'sample45','sample49'})
match=pd.DataFrame({'Seurat sampleID':u}).merge(c,on='Seurat sampleID',how='left',validate='one_to_one').merge(counts,left_on='Seurat sampleID',right_on='sampleID',how='left',validate='one_to_one').drop(columns='sampleID').merge(old,left_on='Seurat sampleID',right_on='sampleID',how='left',validate='one_to_one').drop(columns='sampleID')
match['n_frozen_CD8']=match.n_frozen_CD8.fillna(0).astype(int)
match['in_author_attachment']=match.Label.notna();match['in_frozen_CD8']=match.n_frozen_CD8>0
match['in_scoped_GEO_GEX_evidence']=match['Seurat sampleID'].map(lambda x: True if x in set(gex.unit) else pd.NA)
match['GEO_evidence_scope']='Prior 14-unit scoped review; not a complete GEO sample list; NA means not checked here'
match['handoff_reported_GEO_GEX_only']=match['Seurat sampleID'].isin(['sample45','sample49'])
match['match_status']=['EXACT_AUTHOR_SAMPLEID_MATCH' if a and b else 'AUTHOR_ATTACHMENT_ONLY_NO_FROZEN_CD8' if a else 'NO_AUTHOR_CLINICAL_LABEL_RETAIN_RNA_IF_PRESENT' for a,b in zip(match.in_author_attachment,match.in_frozen_CD8)]
match['patient_relation']='AUTHOR_SAMPLEID_TO_UNIQUE_LABEL';match.loc[~match.in_author_attachment,'patient_relation']='UNRESOLVED'
match['HF_changed_from_legacy']=match.in_frozen_CD8&match.in_author_attachment&(match['HF etiology']!=match.legacy_object_HF)
match['clinical_source']='Junedh Amrute supplied Supplementary_Table_1_with_Seurat_SampleIDs.csv'
save(match,'sample_clinical_match.csv')
cols=['barcode','dataset','sampleID','sample_batch','nCount_RNA','nFeature_RNA','cd8_only_cluster','cd8_provisional_annotation','HF']
cells=m[cols].rename(columns={'barcode':'cell_key','HF':'legacy_object_HF'}).merge(c,left_on='sampleID',right_on='Seurat sampleID',how='left',validate='many_to_one',sort=False)
assert len(cells)==13330 and cells.cell_key.is_unique and cells.Label.notna().all()
cells['clinical_match_status']='EXACT_AUTHOR_SAMPLEID_MATCH';cells['patient_unit']=cells.Label
cells['rule_transfer_status']='NOT_RUN_EXPRESSION_UNAVAILABLE';cells['new_ABCU_label']=pd.NA
cells['source_entry']='FROZEN_REVIEWED_ATLAS_GSE314596_CD8_SUBSET_NO_MEMBER_CHANGE'
save(cells,'cell_clinical_overlay.csv')
pc=match[match.in_frozen_CD8][['Seurat sampleID','Label','HF etiology','MI','n_frozen_CD8','legacy_object_HF','HF_changed_from_legacy','match_status']].copy()
pc['n_A']=pd.NA;pc['n_B']=pd.NA;pc['n_C']=pd.NA;pc['n_U']=pd.NA;pc['ABCU_status']='NOT_RUN_NOT_ZERO'
save(pc,'patient_CD8_coverage.csv')
gc=pc.groupby('HF etiology').agg(n_samples=('Seurat sampleID','size'),n_author_patient_labels=('Label','nunique'),n_frozen_CD8=('n_frozen_CD8','sum')).reset_index()
save(gc,'HF_group_CD8_counts.csv')
save(pc.groupby(['HF etiology','MI']).agg(n_samples=('Label','size'),n_frozen_CD8=('n_frozen_CD8','sum')).reset_index(),'HF_by_MI_coverage.csv')
save(c,'author_clinical_28x35_parsed.csv')
params=[
('entry','GSE246315 author nonMAIT CD8 12818','GSE314596 existing reviewed atlas subset 13330; no new filtering','INPUT_ADAPTATION'),
('patient bridge','GSE246315 frozen study patient units','Exact author sampleID -> Label; 26 unique matched labels','INPUT_ADAPTATION'),
('normalization','log1p(10000 * raw_count / full_gene_library)','SAME; raw RNA counts required','PRESERVED_NOT_RUN'),
('gene scaling','All cohort entry cells; cell-weighted mean; sample SD ddof=1','SAME on GSE314596 fixed entry','PRESERVED_NOT_RUN'),
('quantiles','Within patient ALL entry; linear/type7; 0.5 and 0.75','SAME; not hard discovery expression cutoffs','PRESERVED_NOT_RUN'),
('rules','Frozen memory8/memory4/terminal2/effector4/cytotoxic4; A before B before C then U','Exact assign_layers implementation staged','PRESERVED_NOT_RUN'),
('candidate/reference','A+B versus C+U; U-only sensitivity','SAME arm semantics; background issue below','PRESERVED_NOT_RUN'),
('primary background','GSE253903 C1; GSE246315 author IL7R+ Naive CD8 T cell','No exact corresponding author label in current GSE314596 metadata; cannot silently call full CD8 the same background','UNRESOLVED_INPUT_ADAPTATION'),
('old coverage','At least 5 candidate and 10 reference per unit; at least 6 paired units','Existing limits recorded; no additional threshold introduced','NOT_EVALUATED'),
('edgeR model','~ patient_unit + candidate_status; reference baseline','SAME','PRESERVED_NOT_RUN'),
('filterByExpr','group=arm,min.count=10,min.total.count=15,large.n=10,min.prop=.7; primary mask retained across branches','SAME; count of evaluable genes data-dependent','PRESERVED_NOT_RUN'),
('normalization model','TMM on full filtered counts before target restriction','SAME','PRESERVED_NOT_RUN'),
('QL fit','dispersion=NULL,robust=TRUE,legacy=FALSE,abundance.trend=TRUE,winsor.tail.p=c(.05,.10); top.proportion=chooseLowessSpan(nfeatures*sqrt(residual_df),small.n=20,min.span=.02)','SAME','PRESERVED_NOT_RUN'),
('QL test','Full fitted object glmQLFTest before subsetting target rows','Use final v1b correction, not superseded pre-subset implementation','PRESERVED_NOT_RUN'),
('gene universe','Fixed853 nondefinition endpoints; unique mapping and new expression filter','New-cohort evaluable intersection to be measured; never assume 827','PRESERVED_NOT_RUN'),
('gene DE BH','p.adjust(PValue,BH,n=853)','SAME','PRESERVED_NOT_RUN'),
('rank','All evaluable signed logFC descending; source_feature_id tie-break; no P/FC cutoff','SAME','PRESERVED_NOT_RUN'),
('41 set hash','00e03d6278efe0d4f4744d45c3180fc0038947f47223129c94e893caaa254336','SAME file verified','VERIFIED'),
('fgsea','fgseaSimple,nperm=10000,minSize=5,maxSize=500,scoreType=std,gseaParam=1,seed=25390341,SerialParam per branch','SAME','PRESERVED_NOT_RUN'),
('software','edgeR4.8.2,limma3.66.0,statmod1.5.2,fgsea1.36.2','Server live preflight not reached; local version substitution not made','NOT_VERIFIED'),
('program families','All41 retained incl NA; BH among evaluable all41; separate BH among evaluable discovery17; compare signs','SAME; no new significance threshold','PRESERVED_NOT_RUN'),
('grades','Same-direction primary/supplementary q<.05; exploratory q<.25 or p<.05; direction-only; opposite; NA','SAME final grade() code','PRESERVED_NOT_RUN')]
save(pd.DataFrame(params,columns=['parameter','frozen_source','this_task','status']),'frozen_parameter_comparison.csv')
integrity=[]
for z in manifest:
 p=Path(z['source']);q=RUN/z['staged'];integrity.append(dict(source=z['source'],sha256_pre=z['sha256'],sha256_post=sha(p),staged_sha256=sha(q),unchanged=sha(p)==sha(q)==z['sha256']))
assert all(x['unchanged'] for x in integrity);save(pd.DataFrame(integrity),'frozen_inputs_pre_post.csv')
assert sha(RUN/'inputs/gene_sets41.json')=='00e03d6278efe0d4f4744d45c3180fc0038947f47223129c94e893caaa254336'
receipt=dict(task='HUMAN-GSE314596-FROZEN-AB-PROGRAM-01',utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),status='CLINICAL_MAPPING_COMPLETE_EXPRESSION_ANALYSIS_BLOCKED',clinical_rows=28,clinical_columns=35,library_local_all_fields_equal=True,clinical_SHA256=sha(RUN/'inputs/clinical_author.csv'),entry_cells=13330,entry_samples=26,matched_samples=26,matched_cells=13330,matched_unique_author_labels=26,group_counts=gc.to_dict('records'),legacy_HF_changes=pc[pc.HF_changed_from_legacy][['Seurat sampleID','legacy_object_HF','HF etiology']].to_dict('records'),RNA_cells_dropped=0,new_rule_labels_computed=False,new_edgeR_fits=0,new_fgsea_runs=0,scientific_results_modified=False,protected_inputs_unchanged=len(integrity),remote_attempts=1,connection_failure_stage='DNS_BEFORE_AUTHENTICATION',server_expression_read=False,blockers=['SSH could not resolve biotrainee.cn; connection STOP receipt retained; no alternative access attempted','Local exact known GSE314596 RNA object paths absent','Primary IL7R background in old replication has no exact label in this existing metadata; background adaptation must be explicit before comparable DE'])
put(RUN/'receipts/completion_receipt.json',receipt)
print(json.dumps(receipt,ensure_ascii=False,indent=2))

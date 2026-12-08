"""Read-only audit of frozen entry evidence. No new cell decisions or clustering."""
from pathlib import Path
import os, sys, json, hashlib, platform, io
os.environ.update(OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1')
ROOT=Path(__file__).resolve().parents[2]
RUN=ROOT/'results/LUO_MEMORY_ENTRY_AUDIT_v1/run01'
TAB=ROOT/'results/tables/LUO_MEMORY_ENTRY_AUDIT_v1'
def dump(p,x):
 p.parent.mkdir(parents=True,exist_ok=True);p.write_text(json.dumps(x,ensure_ascii=False,indent=2),encoding='utf-8')
def sha(p):
 with p.open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def preflight():
 import pandas as pd,numpy as np
 a=pd.read_csv(io.StringIO('barcode,cluster,T,CD8,CD4\na,5,2,0,0\nb,5,3,1,0\nc,12,2,0,1\n'))
 b=pd.DataFrame({'barcode':['c','a','b'],'status':['HOLD','HOLD','KEEP']})
 z=a.merge(b,on='barcode',validate='one_to_one');assert z.status.tolist()==['HOLD','KEEP','HOLD']
 assert ((a.T if False else a['T'])>=2).all()
 assert np.log1p(np.array([0.,2.])/2).tolist()==[0.,np.log(2.)]
 RUN.mkdir(parents=True,exist_ok=False);TAB.mkdir(parents=True,exist_ok=False)
 dump(RUN/'environment_preflight.json',dict(status='PASS',python=sys.version,executable=sys.executable,pandas=pd.__version__,numpy=np.__version__,platform=platform.platform(),synthetic_only=True,threads=1,code_sha256=sha(Path(__file__))))
 print('PREFLIGHT_PASS')
def rna():
 import pandas as pd,numpy as np
 assert json.loads((RUN/'environment_preflight.json').read_text())['status']=='PASS'
 paths=[ROOT/'results/tables'/n for n in ['atlas_CD8_gate01_cell_decisions.csv','atlas_CD8_entry_reviewed_v1.csv','atlas_CD8_gate01_marker_availability.csv','atlas_CD8_entry_reviewed_v1_cluster_decisions.csv']]
 paths += [ROOT/'scripts/audit/freeze_cd8_entry_reviewed_v1.R',ROOT/'scripts/atlas/06_cd8_gate.R',ROOT/'results/HUMAN_GSE314596_ADT_RNA_01_v1/remote/inventory/source_metadata_for_matching.csv']
 before=[dict(path=str(p.relative_to(ROOT)),bytes=p.stat().st_size,sha256=sha(p)) for p in paths];dump(RUN/'input_manifest.json',before)
 x=pd.read_csv(paths[0],keep_default_na=False);e=pd.read_csv(paths[1],keep_default_na=False)
 assert len(x)==49783 and x.barcode.is_unique and e.barcode.is_unique
 d=x.merge(e[['barcode','CD8_entry_reviewed_v1','CD8_entry_reason_v1']],on='barcode',validate='one_to_one');assert len(d)==len(x)
 # Exact frozen gate replay, only to audit agreement; never save revised entry labels.
 hard=d.candidate_exclude.eq(True);cl=d.cluster
 support=(d.CD8_hits>=2)|((d.CD8_hits==1)&((d.naive_memory_hits>=2)|(d.cytotoxic_hits>=2)|(d.T_lineage_hits>=3)))
 clean=(d.CD4_hits<1)&(d.gammadelta_hits<2)&(d.MAIT_like_hits<2)&(d.myeloid_contamination_hits<2)
 core=cl.isin([0,2,4,11]);mixed=cl.isin([5,12,13,14])
 replay=np.full(len(d),'DROP',dtype=object);replay[(core|mixed)&~hard]='HOLD';replay[(cl==8)&~hard]='HOLD_MAIT'
 replay[(core&~hard&clean&((d.T_lineage_hits>=2)|(d.CD8_hits>=1)))|(mixed&~hard&clean&(d.T_lineage_hits>=2)&support)]='KEEP'
 assert np.array_equal(replay,d.CD8_entry_reviewed_v1.to_numpy())
 flags={'block_CD4':d.CD4_hits>=1,'block_gammadelta':d.gammadelta_hits>=2,'block_MAIT':d.MAIT_like_hits>=2,'block_myeloid':d.myeloid_contamination_hits>=2,'insufficient_T':d.T_lineage_hits<2,'CD8_both_undetected':d.CD8_hits==0,'insufficient_CD8_support':~support,'hard_exclude':hard}
 for k,v in flags.items():d[k]=v
 d['clean_competing_lineage']=clean
 d['block_pattern']=[';'.join(k for k in flags if bool(d.at[i,k])) or 'none' for i in d.index]
 d['audit_bucket']=np.select([hard,d.CD8_entry_reviewed_v1.eq('KEEP'),~clean,clean&(d.T_lineage_hits<2),clean&(d.T_lineage_hits>=2)&d.CD8_hits.eq(0),clean&(d.T_lineage_hits>=2)&~support],['hard_exclude','KEEP','competing_RNA_signal','clean_insufficient_T','clean_T_CD8_both_undetected','clean_T_CD8_support_insufficient'],default='other_frozen_status')
 for g in ['CD3D','CD3E','TRAC','CD8A','CD8B','TCF7','LEF1','CCR7','SELL','IL7R','LTB','MAL','NKG7','GZMB']:
  d['RNA_detect_'+g]=d.support_markers.fillna('').str.split(';').apply(lambda z:g in z)
 d['RNA_detect_CD4']=d.CD4_hits.ge(1)
 # Support strings are source-exported RNA>0 detection, not recomputed expression.
 src=pd.read_csv(paths[-1],keep_default_na=False);assert src.source_cell_key.is_unique
 s=d.loc[d.dataset.eq('GSE314596'),['barcode','sample_batch']].copy();s['source_cell_key']=s.barcode.str.replace('atlas_GSE314596_','',regex=False)
 s=s.merge(src,on='source_cell_key',validate='one_to_one',how='left',indicator=True)
 assert s._merge.eq('both').all();assert s.sample_batch.eq('GSE314596_'+s.sampleID).all()
 s=s.drop(columns=['_merge','sample_batch']);d=d.merge(s,on='barcode',validate='one_to_one',how='left')
 focus=d.loc[d.cluster.isin([5,12])].copy()
 focus.to_csv(TAB/'focus_cell_evidence.csv.gz',index=False,encoding='utf-8-sig')
 cols=['barcode','dataset','sample_batch','cluster','CD8_entry_reviewed_v1','audit_bucket','source_cell_key']
 d[cols].to_csv(RUN/'all_T_context.csv',index=False)
 for fields,name in [(['cluster','reviewed_v1_subtype','CD8_entry_reviewed_v1'],'entry_by_cluster'),(['cluster','dataset','CD8_entry_reviewed_v1'],'entry_by_source'),(['cluster','sample_batch','CD8_entry_reviewed_v1'],'entry_by_sample')]:
  z=d.groupby(fields,dropna=False).size().rename('n').reset_index();z.to_csv(TAB/(name+'.csv'),index=False)
 for fields,name in [(['cluster','audit_bucket'],'focus_reasons'),(['cluster','dataset','audit_bucket'],'focus_reasons_by_source'),(['cluster','sample_batch','audit_bucket'],'focus_reasons_by_sample'),(['cluster','CD8_entry_reviewed_v1','block_pattern'],'focus_block_combinations'),(['cluster','CD8_entry_reviewed_v1','cell.type'],'focus_author_labels')]:
  focus.groupby(fields,dropna=False).size().rename('n').reset_index().to_csv(TAB/(name+'.csv'),index=False)
 markers=[c for c in d if c.startswith('RNA_detect_')]
 profiles=[]
 for (cl,b),q in focus.groupby(['cluster','audit_bucket']):
  row=dict(cluster=int(cl),audit_bucket=b,n=len(q),sources=q.dataset.nunique(),sample_batches=q.sample_batch.nunique())
  for col in ['nCount_RNA','nFeature_RNA','percent_mt']:
   a=pd.to_numeric(q[col],errors='coerce');row[col+'_median']=a.median();row[col+'_missing']=int(a.isna().sum())
  for c in markers:row[c+'_pct']=100*q[c].mean()
  profiles.append(row)
 pd.DataFrame(profiles).to_csv(TAB/'focus_RNA_QC_profiles.csv',index=False)
 paired=[]
 for (cl,sample),q in focus.groupby(['cluster','sample_batch']):
  ref=q[q.audit_bucket.eq('KEEP')]
  for bucket,z in q.groupby('audit_bucket'):
   if bucket=='KEEP':continue
   row=dict(cluster=int(cl),sample_batch=sample,dataset=q.dataset.iloc[0],hold_bucket=bucket,n_keep=len(ref),n_hold=len(z),evaluable_min10=len(ref)>=10 and len(z)>=10)
   for c in ['nCount_RNA','nFeature_RNA','percent_mt']:
    a=pd.to_numeric(ref[c],errors='coerce');b=pd.to_numeric(z[c],errors='coerce')
    row[c+'_keep']=a.median();row[c+'_hold']=b.median();row[c+'_hold_minus_keep']=b.median()-a.median()
   for c in markers:row[c+'_hold_minus_keep_pct']=100*(z[c].mean()-ref[c].mean())
   paired.append(row)
 pd.DataFrame(paired).to_csv(TAB/'within_sample_hold_vs_keep.csv',index=False)
 # Request only this source's existing T cells and controls; ADT does not alter entry.
 d.loc[d.dataset.eq('GSE314596'),['barcode','source_cell_key','sample_batch','cluster','CD8_entry_reviewed_v1','audit_bucket']].to_csv(RUN/'ADT_requested_cells.csv',index=False)
 assert all(sha(ROOT/i['path'])==i['sha256'] for i in before)
 summary=dict(status='RNA_ENTRY_AUDIT_COMPLETE',cells=len(d),gate_replay_agreement=int((replay==d.CD8_entry_reviewed_v1).sum()),focus_cells=len(focus),focus_status=focus.CD8_entry_reviewed_v1.value_counts().to_dict(),buckets=focus.audit_bucket.value_counts().to_dict(),focus_source=focus.dataset.value_counts().to_dict(),GSE314596_T_match=len(s),input_unchanged=True,scope='read-only; no membership or annotation changes')
 dump(RUN/'RNA_receipt.json',summary);print(json.dumps(summary,ensure_ascii=False,indent=2))
def adt():
 import pandas as pd,numpy as np
 x=pd.read_csv(ROOT/'results/tables/atlas_CD8_gate01_cell_decisions.csv',keep_default_na=False,low_memory=False)
 a=pd.read_csv(RUN/'ADT/ADT_cells.csv.gz',keep_default_na=False)
 d=a.merge(x.drop(columns=['cluster','sample_batch']),on='barcode',validate='one_to_one')
 assert len(d)==41401 and d.dataset.eq('GSE314596').all()
 d['ref_CD8']=d.cluster.isin([0,2,4,11])&d.CD8_entry_reviewed_v1.eq('KEEP')&d.T_lineage_hits.ge(2)&d.CD8_hits.eq(2)
 d['ref_CD4']=d.reviewed_v1_lineage.eq('CD4_T')&d.T_lineage_hits.ge(2)&d.CD4_hits.ge(1)&d.CD8_hits.eq(0)
 markers=['CD3D.1','CD4.1','CD8A.1','CCR7.1','SELL.1','IL7R.1','CD45RA']
 refs=[]
 for sample,q in d.groupby('sample_batch'):
  row={'sample_batch':sample}
  for typ in ['CD8','CD4']:
   z=q[q['ref_'+typ]];row['n_ref_'+typ]=len(z)
   for g in markers:
    for p in [.25,.5,.75]:row[f'{typ}_{g}_q{int(p*100)}']=z['CLR_'+g].quantile(p)
  row['reference_evaluable']=row['n_ref_CD8']>=20 and row['n_ref_CD4']>=20
  row['reference_direction_ok']=(row['CD8_CD8A.1_q50']>row['CD4_CD8A.1_q50']) and (row['CD4_CD4.1_q50']>row['CD8_CD4.1_q50'])
  refs.append(row)
 refs=pd.DataFrame(refs);refs.to_csv(TAB/'ADT_sample_reference_quantiles.csv',index=False)
 f=d[d.cluster.isin([5,12])].merge(refs,on='sample_batch',validate='many_to_one')
 f['relative_CD8_protein_support']=f['CLR_CD8A.1'].ge(f['CD8_CD8A.1_q50'])&f['CLR_CD4.1'].le(f['CD8_CD4.1_q75'])&f['CLR_CD3D.1'].ge(f['CD8_CD3D.1_q25'])&f.reference_evaluable
 f['priority_review_only']=f.audit_bucket.eq('clean_T_CD8_both_undetected')&f.naive_memory_hits.ge(2)&f.relative_CD8_protein_support
 f['priority_interpretation']=np.where(f.priority_review_only,'relative_protein_evidence_for_manual_review_NOT_RESCUE','not_in_priority_screen_NOT_EXCLUSION')
 f.to_csv(TAB/'focus_RNA_ADT_cell_evidence.csv.gz',index=False,encoding='utf-8-sig')
 cols=['barcode','source_cell_key','sample_batch','cluster','CD8_entry_reviewed_v1','audit_bucket','naive_memory_hits','support_markers','conflict_markers','nCount_RNA','nFeature_RNA','percent_mt','author_cell_type','high_nFeature_flag','low_complexity_flag','reference_direction_ok','priority_interpretation']+[c for c in f if c.startswith('CLR_')]
 f.loc[f.priority_review_only,cols].to_csv(TAB/'priority_review_NOT_recovered_cells.csv',index=False,encoding='utf-8-sig')
 rows=[];sample_rows=[]
 for (cl,b),q in f.groupby(['cluster','audit_bucket']):
  row=dict(cluster=int(cl),audit_bucket=b,n=len(q),sample_batches=q.sample_batch.nunique(),n_reference_evaluable=int(q.reference_evaluable.sum()),relative_CD8_protein_support_n=int(q.relative_CD8_protein_support.sum()),priority_review_only_n=int(q.priority_review_only.sum()),author_non_T_n=int(q.author_cell_type.ne('TCells').sum()))
  for g in markers:row[g+'_median_CLR']=q['CLR_'+g].median()
  rows.append(row)
  for sample,z in q.groupby('sample_batch'):
   sr=dict(cluster=int(cl),audit_bucket=b,sample_batch=sample,n=len(z),reference_evaluable=bool(z.reference_evaluable.iloc[0]),reference_direction_ok=bool(z.reference_direction_ok.iloc[0]),n_priority_review=int(z.priority_review_only.sum()))
   for g in markers:
    sr[g+'_median_CLR']=z['CLR_'+g].median()
    for typ in ['CD8','CD4']:sr[g+'_minus_'+typ+'_reference_median']=sr[g+'_median_CLR']-z[f'{typ}_{g}_q50'].iloc[0]
   sample_rows.append(sr)
 pd.DataFrame(rows).to_csv(TAB/'focus_ADT_profiles.csv',index=False)
 pd.DataFrame(sample_rows).to_csv(TAB/'focus_ADT_by_sample.csv',index=False)
 rna_focus=pd.read_csv(TAB/'focus_cell_evidence.csv.gz',keep_default_na=False,low_memory=False)
 ov=[]
 for cl,q in rna_focus.groupby('cluster'):
  h=q[q.CD8_entry_reviewed_v1.eq('HOLD')]
  for c in ['block_CD4','block_gammadelta','block_MAIT','block_myeloid','insufficient_T','CD8_both_undetected','insufficient_CD8_support']:ov.append(dict(cluster=int(cl),reason=c,n=int(h[c].sum()),n_HOLD=len(h),nonexclusive=True))
 pd.DataFrame(ov).to_csv(TAB/'HOLD_reason_overlap.csv',index=False)
 # No general statement about all excluded cells: this audit only covers these two parent clusters.
 summary=dict(status='ADT_AUDIT_COMPLETE',all_T_ADT_matched=len(d),focus_ADT_matched=len(f),focus_no_ADT_this_audit=len(rna_focus)-len(f),reference_samples=len(refs),reference_evaluable_samples=int(refs.reference_evaluable.sum()),reference_direction_ok_samples=int(refs.reference_direction_ok.sum()),priority_review_only=int(f.priority_review_only.sum()),priority_samples=int(f.loc[f.priority_review_only,'sample_batch'].nunique()),priority_by_cluster={str(k):int(v) for k,v in f.groupby('cluster').priority_review_only.sum().items()},clean_double_undetected_ADT_n=int(f.audit_bucket.eq('clean_T_CD8_both_undetected').sum()),priority_is_not_recovery=True,formal_changes=0)
 dump(RUN/'ADT_analysis_receipt.json',summary);print(json.dumps(summary,indent=2))
if __name__=='__main__':globals()[sys.argv[1]]()

"""Frozen-scope descriptive summaries from sealed mapping and existing canonical sidecar only."""
from pathlib import Path
import json,csv,hashlib
import pandas as pd
import numpy as np
ROOT=Path(__file__).resolve().parents[2];RUN=ROOT/'results/HUMAN_CD8_REFERENCE_MAP_01_v1/run01';OUT=RUN/'tables'
csv.field_size_limit(16*1024*1024)
MARKERS='TCF7 LEF1 CCR7 SELL IL7R GZMK PDCD1 TOX TIGIT HAVCR2 LAG3 CTLA4 GZMB GNLY PRF1 FOS JUN HLA-DRA MKI67 ISG15'.split()
def write(df,name):
 p=OUT/name;assert not p.exists();df.to_csv(p,index=False,na_rep='NA')
if __name__=='__main__':
 assert json.loads((RUN/'mapping/sealed.json').read_text())['status']=='M1_COMPLETE'
 pred=pd.read_csv(RUN/'mapping/author_predictions.csv',keep_default_na=False,dtype={'barcode':str})
 side=pd.read_csv(ROOT/'results/HUMAN_TPEX_CLUSTER_REVIEW_01_v1/run01/resume01/tables/descriptive_anchor.csv',keep_default_na=False,dtype=str)
 mem=pd.read_csv(ROOT/'results/HUMAN_TPEX_CLUSTER_REVIEW_01_v1/run01/m1_ir1/tables/legacy_membership_crosswalk.csv',keep_default_na=False,dtype=str)
 for frame in [pred,side,mem]:assert len(frame)==16323 and frame.barcode.is_unique
 assert set(pred.barcode)==set(side.barcode)==set(mem.barcode)
 cells=pred.merge(side,on='barcode',validate='one_to_one',sort=False).merge(mem[['barcode','legacy_membership']],on='barcode',validate='one_to_one',sort=False)
 assert list(cells.barcode)==list(pred.barcode) and cells.cluster.nunique()==11
 assert cells.legacy_membership.value_counts().to_dict()=={'neither':15723,'supporting473':473,'candidate127':127}
 nums=['author_confidence','top1_support','top2_support','margin','reference_distance_min','reference_distance_mean','reference_distance_median']
 for col in nums:cells[col]=pd.to_numeric(cells[col],errors='coerce')
 cells['top_tie']=cells.top_tie.astype(str).str.upper().eq('TRUE')
 cells['unit_known']=~cells.working_unit_id.isin(['','NA','UNKNOWN','UNRESOLVED'])
 cells['descriptive_unit_key']=cells.dataset+'::'+cells.working_unit_id.where(cells.unit_known,'UNKNOWN_AGGREGATE_NOT_SAMPLE')
 labels=list(json.loads((RUN/'mapping/support_semantics.json').read_text())['label_order']);assert len(labels)==7
 labels=labels+['NA'];assert set(cells.author_label).issubset(labels)
 support=pd.read_csv(RUN/'mapping/class_support.csv');assert list(support.barcode)==list(cells.barcode)
 assert np.allclose(support[labels[:-1]].sum(axis=1),1,atol=1e-12)
 assert np.allclose(support[labels[:-1]].max(axis=1),cells.top1_support,atol=1e-12)
 assert np.array_equal(cells.author_label.eq('NA'),cells.top1_support.lt(.2))
 write(cells,'cell_reference_predictions.csv')
 groups={'cluster':'cluster','cohort':'dataset','working_unit':'descriptive_unit_key','legacy_membership':'legacy_membership'}
 all_rows=[];diagnostics=[]
 for scope,col in groups.items():
  for key,part in cells.groupby(col,sort=True,dropna=False):
   assigned=int(part.author_label.ne('NA').sum());n=len(part)
   for label in labels:
    count=int(part.author_label.eq(label).sum());all_rows.append(dict(scope=scope,group=str(key),author_label=label,n=count,total_input_n=n,assigned_n=assigned,proportion_all=count/n,proportion_assigned=(count/assigned if assigned and label!='NA' else np.nan),unit_interpretation='UNKNOWN_AGGREGATE_NOT_SAMPLE' if scope=='working_unit' and not part.unit_known.all() else 'DESCRIPTIVE_NOT_DONOR_INFERENCE'))
   record=dict(scope=scope,group=str(key),n=n,NA_n=n-assigned,NA_fraction=(n-assigned)/n,tie_n=int(part.top_tie.sum()),tie_fraction=float(part.top_tie.mean()))
   for c in nums:
    a=part[c].dropna();record[c+'_available_n']=len(a)
    for q,name in [(0,'min'),(.25,'q25'),(.5,'median'),(.75,'q75'),(1,'max')]:record[c+'_'+name]=a.quantile(q) if len(a) else np.nan
   diagnostics.append(record)
 summaries=pd.DataFrame(all_rows);diag=pd.DataFrame(diagnostics)
 assert all(g.n.sum()==g.total_input_n.iloc[0] for _,g in summaries.groupby(['scope','group']))
 write(summaries[summaries.scope.eq('cluster')],'cluster_label_summary.csv')
 write(summaries[summaries.scope.isin(['cohort','working_unit'])],'cohort_unit_label_summary.csv')
 write(summaries[summaries.scope.eq('legacy_membership')],'legacy_membership_mapping.csv')
 write(diag,'prediction_diagnostics.csv')
 previous=pd.read_csv(ROOT/'results/HUMAN_CD8_STATE_REFERENCE_01_v1/run01/tables/cluster_state_summary.csv',dtype={'cluster':str},keep_default_na=False)
 rows=[]
 for _,old in previous.iterrows():
  g=summaries[(summaries.scope=='cluster')&(summaries.group==old.cluster)].sort_values('n',ascending=False)
  r=old.to_dict();r.update(reference_label_distribution=json.dumps(dict(zip(g.author_label,g.n)),ensure_ascii=False),largest_reference_label=g.author_label.iloc[0],largest_reference_label_fraction=g.proportion_all.iloc[0],mapping_interpretation='参考依赖工作分类；原注释及普通memory/activation等竞争解释保持，不升级整个cluster或127名单。',OOD_status='NOT_CALIBRATED');rows.append(r)
 write(pd.DataFrame(rows),'competing_interpretation_by_cluster.csv')
 # Reuse only the 20 predefined genes from the accepted 93-gene long table.
 source=ROOT/'results/HUMAN_TPEX_CLUSTER_REVIEW_01_v1/run01/m1_ir1/interface_revision02/staging/remote/I1/bundle/canonical_cell_values.csv.gz'
 parts=[]
 for part in pd.read_csv(source,chunksize=150000):parts.append(part[part.gene.isin(MARKERS)])
 exp=pd.concat(parts,ignore_index=True);assert not exp.duplicated(['barcode','gene']).any()
 exp=exp.merge(cells[['barcode','author_label','cluster']],on='barcode',validate='many_to_one')
 er=[]
 for scope in ['author_label','cluster']:
  for (group,gene),part in exp.groupby([scope,'gene'],dropna=False):
   n_total=int(cells[scope].eq(group).sum());measured=int(part['counts'].notna().sum());det=int(part['counts'].gt(0).sum())
   er.append(dict(scope=scope,group=str(group),gene=gene,total_cells=n_total,counts_measured_n=measured,counts_detected_n=det,detection_fraction=det/measured if measured else np.nan,data_measured_n=int(part['data'].notna().sum()),mean_data=part['data'].mean(),median_data=part['data'].median(),scale='existing canonical RNA counts detection / normalized data',source=str(source),new_scores=False))
 write(pd.DataFrame(er),'expression_support_descriptive.csv')
 qc={'mapping_n':len(cells),'clusters':11,'roles':cells.legacy_membership.value_counts().to_dict(),'all_labels':labels,'barcode_zero_loss_gain':True,'NA_n':int(cells.author_label.eq('NA').sum()),'tie_n':int(cells.top_tie.sum()),'unknown_unit_cells':int((~cells.unit_known).sum()),'support_sum_one':True,'expression_genes':sorted(exp.gene.unique()),'RDS_reads_this_script':0,'new_scoring':False,'p_values':False}
 (RUN/'logs/m2_summary.json').write_text(json.dumps(qc,ensure_ascii=False,indent=2))
 print(json.dumps(qc,ensure_ascii=False))

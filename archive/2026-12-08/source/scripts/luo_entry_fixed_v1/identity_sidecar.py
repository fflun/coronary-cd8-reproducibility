from pathlib import Path
import sys,json
ROOT=Path(__file__).resolve().parents[2];sys.path.insert(0,str(ROOT/'results/LUO_SINGLE_COHORT_v1/run01/local_site'))
import pandas as pd
R=ROOT/'results/LUO_ENTRY_FIXED_v1/run01';T=ROOT/'results/tables/LUO_ENTRY_FIXED_v1'
x=pd.read_csv(ROOT/'results/tables/LUO_MAPPING_FIXED_v1/parent55719_cell_review_decisions.csv.gz',low_memory=False).set_index('barcode')
rows=[]
for arm,file in [('BASE','baseline_members.csv'),('MINUS642','MINUS642_members.csv'),('PLUS6','PLUS6_members.csv')]:
 ids=pd.read_csv(R/file).barcode;z=x.loc[ids]
 for sample,q in [('ALL',z)]+list(z.groupby('sample_batch')):
  rows.append({'arm':arm,'sample_batch':sample,'cells':len(q),'RNA_T_at_least2':int(q.RNA_T_lineage_hits.ge(2).sum()),'RNA_CD8_detected':int(q.RNA_CD8_hits.gt(0).sum()),'RNA_CD8_both_undetected':int(q.RNA_CD8_hits.eq(0).sum()),'RNA_CD4_detected':int(q.RNA_CD4_hits.gt(0).sum()),'existing642_flag':int(q.previous_642.sum()),'prior_CD8_protein_review':int(q.relative_CD8_protein_review.sum()),'CLR_CD4_median':float(q['CLR_CD4.1'].median()),'CLR_CD8A_median':float(q['CLR_CD8A.1'].median()),'all_have_ADT':bool(q.has_ADT.all())})
pd.DataFrame(rows).to_csv(T/'identity_by_arm_sample.csv',index=False)
summary=[v for v in rows if v['sample_batch']=='ALL'];(R/'identity_summary.json').write_text(json.dumps({'descriptive_only':True,'not_independent_purity_estimate':True,'groups':summary},ensure_ascii=False,indent=2),encoding='utf-8');print(json.dumps(summary,ensure_ascii=False,indent=2))

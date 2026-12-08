"""Clarify evaluable LOO denominator only; preserve original LOO and all effects."""
from pathlib import Path
import pandas as pd,numpy as np,json
ROOT=Path(__file__).resolve().parents[2];OUT=ROOT/'results/HUMAN_ADT_COMPARE_01_v1/run01';T=OUT/'tables'
u=pd.read_csv(T/'unit_effects.csv');old=pd.read_csv(T/'leave_one_unit_out.csv');rows=[]
for a in old.itertuples():
    g=u[(u.view==a.view)&(u.comparison==a.comparison)&(u.marker==a.marker)]
    omitted=g[g.unit_id==a.omitted_unit].unit_effect.iloc[0]
    remaining=g[g.unit_id!=a.omitted_unit].unit_effect.dropna();valid=pd.notna(omitted) and len(remaining)>0
    med=remaining.median() if valid else np.nan
    rows.append(dict(view=a.view,comparison=a.comparison,marker=a.marker,omitted_unit=a.omitted_unit,omitted_unit_evaluable=pd.notna(omitted),remaining_units=len(remaining),LOO_evaluable=valid,median=med,original_median=a.original_median,direction_changed=(np.sign(med)!=np.sign(a.original_median)) if valid else 'NA',NA_reason='OMITTED_UNIT_HAS_NO_EFFECT' if pd.isna(omitted) else 'NO_REMAINING_EVALUABLE_UNIT' if not len(remaining) else 'NA'))
d=pd.DataFrame(rows);p=T/'leave_one_unit_out_evaluable_v2.csv';assert not p.exists();d.to_csv(p,index=False,na_rep='NA')
summ=[]
for keys,g in d.groupby(['view','comparison','marker']):
    good=g[g.LOO_evaluable];summ.append(dict(view=keys[0],comparison=keys[1],marker=keys[2],LOO_requested=len(g),LOO_evaluable_n=len(good),direction_changed_n=int(good.direction_changed.eq(True).sum()) if len(good) else np.nan,LOO_minimum=good['median'].min(),LOO_maximum=good['median'].max(),status='EVALUABLE' if len(good) else 'NOT_EVALUABLE'))
pd.DataFrame(summ).to_csv(T/'LOO_evaluable_summary_v2.csv',index=False,na_rep='NA')
(OUT/'logs/LOO_QA_correction.json').write_text(json.dumps(dict(scope='LOO evaluability metadata and display denominator; no base estimates recomputed',original_preserved='leave_one_unit_out.csv',all_requested_rows=len(d),evaluable_rows=int(d.LOO_evaluable.sum()),same_cluster_N='NOT_EVALUABLE after removing sole unit',change_of_scientific_rule=False),indent=2))
print('LOO evaluability clarified:',len(d),int(d.LOO_evaluable.sum()))

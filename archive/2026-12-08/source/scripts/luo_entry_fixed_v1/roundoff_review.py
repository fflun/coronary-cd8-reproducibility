"""Re-summarize numerical zeros without repeating fits or distance calculations."""
from pathlib import Path
import sys,json,shutil
ROOT=Path(__file__).resolve().parents[2];sys.path.insert(0,str(ROOT/'results/LUO_SINGLE_COHORT_v1/run01/local_site'))
import pandas as pd
R=ROOT/'results/LUO_ENTRY_FIXED_v1/run01';T=ROOT/'results/tables/LUO_ENTRY_FIXED_v1'
archive=R/'assessment_before_roundoff_review';archive.mkdir(exist_ok=False)
for p in [T/'paired_boundary_changes.csv',T/'boundary_change_summary.csv',R/'assessment.json']:shutil.copy2(p,archive/p.name)
x=pd.read_csv(T/'paired_boundary_changes.csv');x['raw_delta_cross']=x.cross_fraction_after-x.cross_fraction_before;x['raw_delta_silhouette']=x.silhouette_after-x.silhouette_before
x['delta_cross']=x.raw_delta_cross.where(x.raw_delta_cross.abs()>1e-12,0.0);x['delta_silhouette']=x.raw_delta_silhouette.mask(x.raw_delta_silhouette.abs()<=1e-12,0.0)
x.to_csv(T/'paired_boundary_changes.csv',index=False)
rows=[]
for (name,sp,pair),q in x.groupby(['comparison','space','pair'],sort=False):rows.append({'comparison':name,'space':sp,'pair':pair,'samples':len(q),'median_delta_cross':float(q.delta_cross.median()),'decreased':int(q.delta_cross.lt(0).sum()),'increased':int(q.delta_cross.gt(0).sum()),'ties':int(q.delta_cross.eq(0).sum()),'median_delta_silhouette':float(q.delta_silhouette.median()) if q.delta_silhouette.notna().any() else None})
pd.DataFrame(rows).to_csv(T/'boundary_change_summary.csv',index=False)
s=json.loads((R/'assessment.json').read_text());s['sample_boundaries']=rows;s['numerical_roundoff_tolerance']=1e-12
(R/'assessment.json').write_text(json.dumps(s,ensure_ascii=False,indent=2),encoding='utf-8')
rec={'status':'PASS','reason':'Prevent floating point residuals near 1e-17 from being counted as biological direction; preserve raw differences','absolute_arithmetic_zero_tolerance':1e-12,'scientific_thresholds_changed':False,'upstream_rerun':False,'distance_rerun':False,'original_summary_preserved':True}
(R/'roundoff_review.json').write_text(json.dumps(rec,indent=2),encoding='utf-8');print(json.dumps(rec))

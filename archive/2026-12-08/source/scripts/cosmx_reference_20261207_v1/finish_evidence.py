from pathlib import Path
import json,hashlib
import numpy as np,pandas as pd
from scipy.stats import mannwhitneyu,spearmanr
ROOT=Path(__file__).resolve().parents[2];RUN=ROOT/'results/COSMX_REFERENCE_20261207_v1/run01';TAB=ROOT/'results/tables/COSMX_REFERENCE_20261207_v1';SUB=TAB/'conditional_CD8';B=ROOT/'reports/CD127前置与空间参考映射_20261207_v1/build'
p=pd.read_csv(SUB/'T06_spatial_predictions_blind.csv.gz');s=pd.read_csv(SUB/'T11_severe_strict_CD8_region_predictions.csv');z=s[s.section_id.eq(3)];rows=[]
for region,d in z.groupby('blind_zone'):
 u=d[d.is_UltraClean_CD8.eq(1)];rows.append({'region':region,'n':len(d),'median_UMI':float(d.shared_panel_UMI.median()),'candidate_n':int(d.C2_predicted.sum()),'candidate_with_parent_warning':int((d.C2_predicted&d.parent_nonCD8_warning).sum()),'candidate_high_confidence_n':int(d.C2_score50.sum()),'UltraClean_n':len(u),'UltraClean_candidate_n':int(u.C2_predicted.sum()),'UltraClean_score50_n':int(u.C2_score50.sum()),'candidate_fovs':';'.join(map(str,sorted(d.loc[d.C2_predicted,'fov'].unique()))),'median_C2_score':float(d['prediction.score.C2'].median())})
pd.DataFrame(rows).to_csv(SUB/'T14_region_depth_and_fixed_entry_sensitivity.csv',index=False)
p[p.is_Strict_CD8.eq(1)&p.C2_predicted].to_csv(SUB/'T15_individual_C2_candidates_with_lineage_counterevidence.csv',index=False)
arms=[]
for prefix,title in [('', 'Full T/NK, original reference depth'),('depthmatch_','Full T/NK, depth matched'),('conditional_','Frozen CD8 only, depth matched')]:
 d=json.loads((RUN/f'{prefix}identity_evidence_frozen.json').read_text());arms.append({'arm':prefix or 'full_TNK','description':title,**d['heldout_validation'],'Severe_candidates':next(x['C2_predicted'] for x in d['per_donor'] if x['sample'].startswith('Severe'))})
pd.DataFrame(arms).to_csv(TAB/'T16_mapping_method_comparison.csv',index=False)
dm=json.loads((RUN/'conditional_identity_evidence_frozen.json').read_text());reg=json.loads((RUN/'conditional_regional_summary.json').read_text())
markers=pd.read_csv(SUB/'T09_measured_marker_consistency.csv');validation=pd.read_csv(SUB/'T04_heldout_validation_metrics.csv')
data={'identity':dm,'regional':reg,'mapping_comparison':arms,'region_sensitivity':rows,'validation_by_donor':validation.astype(object).where(pd.notnull(validation),None).to_dict('records'),'marker_consistency':markers.to_dict('records'),'candidate_count':int((p.is_Strict_CD8.eq(1)&p.C2_predicted).sum()),'candidate_parent_warning_count':int((p.is_Strict_CD8.eq(1)&p.C2_predicted&p.parent_nonCD8_warning).sum())}
(B/'spatial_evidence.json').write_text(json.dumps(data,ensure_ascii=False,indent=2),encoding='utf-8')
print(json.dumps({'region_sensitivity':rows,'validation_by_donor':data['validation_by_donor']},ensure_ascii=False,indent=2))

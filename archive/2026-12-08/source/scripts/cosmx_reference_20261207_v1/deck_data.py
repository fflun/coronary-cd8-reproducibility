from pathlib import Path
import pandas as pd,numpy as np,json,hashlib
ROOT=Path(__file__).resolve().parents[2];B=ROOT/'reports/CD127前置与空间参考映射_20261207_v1/build';T=ROOT/'results/tables/C2_CD127_STATE_SPECIFICITY_20261206_v1'
def clean(d):return d.astype(object).where(pd.notnull(d),None).to_dict('records')
data={}
for key,file in [('patients','T02_patient_comparison_and_eligibility.csv'),('effects','T05_primary_effects_and_direct_interaction.csv'),('loo','T08_leave_one_patient_out.csv'),('composition','T12_composition_sensitivity_effects.csv'),('background','T22_archived_normalization_and_background_checks.csv')]:data[key]=clean(pd.read_csv(T/file))
data['files']=[{'path':str(p),'sha256':hashlib.sha256(p.read_bytes()).hexdigest()} for p in T.glob('*.csv')]
data['source_ppt_sha256']=hashlib.sha256((ROOT/'reports/C2主线汇报与定义对齐_20261205_v1/output/冠脉Stemlike_CD8_C2主线核对版_20261205.pptx').read_bytes()).hexdigest()
(B/'clinical_evidence.json').write_text(json.dumps(data,ensure_ascii=False,indent=2),encoding='utf-8')
print('Frozen CD127 evidence prepared for presentation; no recomputation')

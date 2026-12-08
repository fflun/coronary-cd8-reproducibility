from common import *
import pandas as pd
lock=RUN/'threshold_lock.json';cfg=json.loads(lock.read_text(encoding='utf-8'));assert cfg['locked'] and not (RUN/'group_join_receipt.json').exists()
for v in cfg['source_tables']:assert sha(v['path'])==v['sha256']
p=ROOT/'results/tables/HUMAN-GSE253903-PATIENT-METADATA-REVIEW-01_patient_mapping_reviewed_v1.csv'
pr=json.loads((RUN/'patient_identity_verified.json').read_text());assert sha(p)==pr['sha256']
groups=pd.read_csv(p,usecols=['gsm','author_sample_id','file_prefix','patient_unit_id','symptom'],keep_default_na=False)
groups['group']=groups.symptom.str.strip().str.lower();assert set(groups['group'])=={'symptomatic','asymptomatic'}
assert len(groups)==12 and groups.patient_unit_id.nunique()==12 and groups.groupby('group').size().to_dict()=={'asymptomatic':6,'symptomatic':6}
groups.to_csv(RUN/'isolated_keys/reviewed_patient_groups.csv',index=False)
key=pd.read_csv(RUN/'isolated_keys/cell_key.csv');pk=key[['patient','gsm','author_sample']].drop_duplicates();assert len(pk)==12
q=pd.read_csv(TAB/'T06_blind_8_10_eligibility.csv');q=q[q.minimum_cells==cfg['C2_minimum_cells']].merge(pk,on='patient',validate='one_to_one').merge(groups,on='gsm',validate='one_to_one')
assert (q.author_sample==q.author_sample_id).all()
q['ineligible_reason']=q.apply(lambda r:'NONE' if r.paired_eligible else ('C2_BELOW_LOCKED_MINIMUM' if r.C2_n<cfg['C2_minimum_cells'] else 'GZMK_BELOW_LOCKED_MINIMUM'),axis=1)
q.to_csv(TAB/'T12_locked_patient_eligibility_with_groups.csv',index=False)
out=q.groupby('group').agg(total_patients=('patient','size'),C2_only_eligible_n=('C2_only_eligible','sum'),paired_eligible_n=('paired_eligible','sum')).reset_index();out['C2_only_ge4']=out.C2_only_eligible_n>=4;out['paired_ge4']=out.paired_eligible_n>=4
out.to_csv(TAB/'T13_group_coverage_counts.csv',index=False)
d=pd.read_csv(TAB/'T03_all2698_blind_predictions_and_markers.csv.gz');d=d.merge(key.drop(columns='patient'),on='cell_key',validate='one_to_one');d.to_csv(TAB/'T11_all2698_predictions_original_keys.csv.gz',index=False)
dump(RUN/'group_join_receipt.json',dict(time=now(),threshold_lock_sha256=sha(lock),group_source=str(p),group_source_sha256=sha(p),fields_read=list(groups.columns),group_counts=out.to_dict('records'),both_C2_only_groups_ge4=bool(out.C2_only_ge4.all()),both_paired_groups_ge4=bool(out.paired_ge4.all()),expression_joined_to_group=False,stage_C_started=False,stop='Stage B complete; Stage C not authorized regardless of coverage'))
print(out.to_string(index=False))

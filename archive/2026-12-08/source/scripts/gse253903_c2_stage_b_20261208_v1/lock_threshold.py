from common import *
import pandas as pd
assert not (RUN/'threshold_lock.json').exists() and not (RUN/'group_join_receipt.json').exists()
s=pd.read_csv(TAB/'T05_patient_state_counts_scores_depth_coverage.csv');e=pd.read_csv(TAB/'T06_blind_8_10_eligibility.csv')
a=e[e.minimum_cells==8].set_index('patient');b=e[e.minimum_cells==10].set_index('patient');assert a[['C2_only_eligible','paired_eligible']].equals(b[['C2_only_eligible','paired_eligible']])
selected=s[(s['mode']=='primary_score_ge0.5')&(s.state=='C2')&s.n.ge(10)]
assert len(selected)==5
reason='匿名覆盖显示≥8与≥10保留完全相同的5位患者，且每位两状态均达到门槛；保留者C2为15–36细胞，聚合原始UMI为72332–167612、检测共有基因6037–8260。选择≥10不牺牲患者覆盖，并维持同一数量标准。未读取症状字段、疾病表达效应或P值；全T/NK冲突只记录，不加入新资格硬阈值。'
sources=[TAB/'T05_patient_state_counts_scores_depth_coverage.csv',TAB/'T06_blind_8_10_eligibility.csv',TAB/'T14_original_ID_and_symbol_gene_coverage.csv',TAB/'T07_observed_marker_identity.csv',TAB/'T16_seven_gene_patient_and_total_denominators.csv']
dump(RUN/'threshold_lock.json',dict(locked=True,time=now(),C2_minimum_cells=10,GZMK_minimum_cells=10,confidence=0.5,candidate_thresholds=[8,10],same_eligible_patients=True,C2_only_anonymous_eligible=5,paired_anonymous_eligible=5,reason=reason,source_tables=[dict(path=str(p),sha256=sha(p)) for p in sources],symptom_labels_loaded=False,disease_effects_viewed=False,extra_hard_thresholds_added=False,stage_C_started=False))
print('BLIND THRESHOLD LOCKED >=10; FIVE PATIENTS',flush=True)

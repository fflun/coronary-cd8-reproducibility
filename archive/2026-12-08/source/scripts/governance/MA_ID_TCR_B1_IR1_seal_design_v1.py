"""Seal engineering restart addendum without running B1."""
from pathlib import Path
import hashlib,json
R=Path(__file__).resolve().parents[2]
paths=['reports/tasks/MA-ID-TCR-B1_executor_task_v1.md','results/tables/MA-ID-TCR-B1_task_freeze_v1.json','results/tables/MA-ID-TCR-B1_input_manifest_v1.json','scripts/governance/MA_ID_TCR_B1_executor_v1.py','scripts/governance/MA_ID_TCR_INPUT_01_executor_v1.py',
 'reports/MA-ID-TCR-B1_return_adjudication_v1.md','results/tables/MA-ID-TCR-B1_return_review_checks_v1.json','scripts/audit/MA_ID_TCR_B1_return_review_v1.py','STATUS.md']
paths += ['results/MA_ID_TCR_B1_v1/run01/'+f for f in ['output_manifest.csv','execution_seal.json','active.log','sealed.log','error.log','rna_state_contract.csv','rna_state_prelock.csv','rna_canonical_hash.csv']]
def rec(p):return {'path':p,'bytes':(R/p).stat().st_size,'sha256':hashlib.sha256((R/p).read_bytes()).hexdigest()}
task=rec('reports/tasks/MA-ID-TCR-B1-IR1_executor_task_v1.md')
out=R/'results/tables/MA-ID-TCR-B1-IR1_task_freeze_v1.json'
with out.open('x',encoding='utf-8') as f:json.dump({'task':'MA-ID-TCR-B1-IR1','status':'AUTHORIZED FOR BOUNDED IMPLEMENTATION REPAIR AND ORIGINAL B1 RESTART / NOT STARTED / NOT DISPATCHED','taskbook':task,'parent_preservation_and_controls':[rec(p) for p in paths],'script':rec('scripts/governance/MA_ID_TCR_B1_IR1_seal_design_v1.py'),'scientific_rule_changes':False,'analysis_executed':False,'STATUS_policy':'Administrative snapshot only; subsequent explicit Controller updates recorded separately'},f,indent=2)
print(json.dumps(task))

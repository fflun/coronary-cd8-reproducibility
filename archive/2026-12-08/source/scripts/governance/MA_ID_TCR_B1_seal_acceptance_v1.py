"""Seal accepted evidence and restricted closure; no analysis dispatch."""
from pathlib import Path
import json,hashlib
R=Path(__file__).resolve().parents[2]
def rec(p):return {'path':p,'bytes':(R/p).stat().st_size,'sha256':hashlib.sha256((R/p).read_bytes()).hexdigest()}
base='results/MA_ID_TCR_B1_v1/run02/'
files=['reports/MA-ID-TCR-B1_controller_acceptance_v1.md','results/tables/MA-ID-TCR-B1_controller_checks_v1.json','scripts/audit/MA_ID_TCR_B1_IR1_acceptance_checks_v1.py',
 'reports/tasks/MA-ID-TCR-B1_executor_task_v1.md','reports/tasks/MA-ID-TCR-B1-IR1_executor_task_v1.md','STATUS.md']
files += [base+p for p in ['output_manifest.csv','execution_seal.json','mapping_denominators.csv','receptor_cell_qc.csv','source_clonotype_group_summary.csv','Wang8_joint_cell_evidence.csv','unit_clone_sensitivity.csv','pair_robustness_gate.csv','evidence_grade_target_readiness.csv','incremental_value_and_stop.csv']]
out=R/'results/tables/MA-ID-TCR-B1_reviewed_freeze_v1.json'
with out.open('x',encoding='utf-8') as f:json.dump({'task':'MA-ID-TCR-B1','implementation':'IR1 IMPLEMENTATION PASS','verdict':'ACCEPT WITH LIMITATIONS / NO ADDITIONAL TARGET DISCRIMINATION / COMPLETE','TARGET_IDENTITY':'NOT_ESTABLISHED','TPEX_READY':False,'membership_or_annotation_changed':False,'further_executor_work_required_for_this_task':False,'downstream_authorized':False,'artifacts':[rec(p) for p in files],'STATUS_role':'POINT_IN_TIME_CONTROLLER_CLOSURE'},f,indent=2)
print(json.dumps(rec(str(out.relative_to(R)))))

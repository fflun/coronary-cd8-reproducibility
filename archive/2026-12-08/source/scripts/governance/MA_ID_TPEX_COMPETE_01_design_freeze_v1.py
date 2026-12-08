"""Freeze a design and exact existing inputs only. No cell/score analysis."""
import csv,hashlib,json
from pathlib import Path
from datetime import datetime,timezone
R=Path(__file__).resolve().parents[2]
TASK='MA-ID-TPEX-COMPETE-01'
def sha(p):
    with Path(p).open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
paths={
 'reports/tasks/MA-ID-TPEX-COMPETE-01_executor_task_v1.md':'TASKBOOK',
 'reports/MA-ID-TPEX-POSITION-01_controller_memo_v1.md':'CONTROLLER_SCOPE_AND_EVIDENCE_CEILING',
 'reports/tasks/MA-S1_executor_task_v1.md':'ORIGINAL_RULES_NOT_EXECUTION_AUTHORITY',
 'reports/tasks/MA-ID-TCR-B1_executor_task_v1.md':'FROZEN_N_M_A_ROLE_DEFINITIONS_NO_TCR_EXECUTION',
 'reports/tasks/MA-ID-ADT-EXPLORATORY-01_executor_task_v1.md':'COMPARISON_ROLE_AND_ADT_BOUNDARY',
 'results/MA_S1_v1/run01/tables/cell_program_scores.csv':'EXISTING_RNA_SCORES_ONLY',
 'results/MA_S1_v1/run01/tables/cell_marker_evidence.csv':'EXISTING_MARKER_EXPORT_EIGHT_GENE_SCOPE',
 'results/MA_S1_v1/run01/tables/panel_interpretability.csv':'MEASUREMENT_SCOPE_GDT_SUPERSEDED',
 'results/MA_S1_v1/run01/tables/native_feature_program_coverage.csv':'FEATURE_SCOPE_GDT_SUPERSEDED',
 'results/MA_R2_v1/run01/tables/S1_flags_readonly.csv':'FROZEN_RNA_ROLES',
 'results/MA_R2_v1/run01/tables/program_consistency_class.csv':'QUOTE_EXISTING_RESULTS_ONLY',
 'results/MA_R2_v1/run01/tables/shared_gene_sensitivity.csv':'QUOTE_EXISTING_RESULTS_ONLY',
 'results/MA_R2_v1/run01/tables/evidence_independence.csv':'HISTORICAL_EVIDENCE_LAYER_NOT_CURRENT_ADT_STATUS',
 'results/tables/MA-S1_mouse_programs_v1.tsv':'PROGRAM_DEFINITIONS_NO_RESCORING',
 'results/MA_GDT_ALIAS_TR1_v1/run02/tables/layer_membership_v1.csv':'CURRENT_FROZEN_LAYER_MEMBERSHIP',
 'results/MA_GDT_ALIAS_TR1_v1/run02/tables/CD8_boundary_shadow.csv':'GDT_AND_ENTRY_REVIEW_OVERLAY',
 'results/MA_GDT_ALIAS_TR1_v1/run02/tables/controller_impact_summary.csv':'FROZEN_GDT_SUMMARY',
 'results/tables/MA-GDT-ALIAS-TR1_reviewed_freeze_v1.json':'GDT_REVIEW_AUTHORITY',
 'results/MA_U1_v1/run01/MA_U1_v1_source_mapping.csv':'UNIT_SOURCE_SEMANTICS',
 'results/MA_U1_v1/run01/MA_U1_v1_comparability_units.csv':'UNIT_INDEPENDENCE_LIMITS',
 'results/tables/MA-U1_source_identifier_overlay_v1.csv':'SOURCE_ALIAS_AUTHORITY',
 'reports/MA-U1_controller_acceptance_v1.md':'UNIT_ROLE_AUTHORITY',
 'reports/MA-R2_controller_acceptance_v1.md':'EXISTING_RNA_EVIDENCE_BOUNDARY',
 'reports/MA-ID-TCR-B1_controller_acceptance_v1.md':'QUOTE_EXISTING_TCR_NO_REANALYSIS',
 'reports/MA-ID-ADT-EXPLORATORY-01_controller_acceptance_v1.md':'ADT_FINAL_INTERPRETATION_AUTHORITY',
 'results/tables/MA-ID-ADT-EXPLORATORY-01_reviewed_freeze_v1.json':'ADT_REVIEW_AUTHORITY'
}
for n in ['target_reference_availability','cell_role_prelock','evidence_grade_interpretive_overlay','normalization_sensitivity','lane_sensitivity','joint2_cases']:
    paths[f'results/MA_ID_ADT_EXPLORATORY_01_v1/run01/tables/{n}.csv']='REUSE_EXACT_ADT_RESULT_NO_RECALCULATION'
rows=[]
for s,role in paths.items():
    p=R/s
    assert p.is_file(),s
    rows.append(dict(path=s,bytes=p.stat().st_size,sha256=sha(p),role=role))
status_before=sha(R/'STATUS.md')
out=R/'results/tables'/f'{TASK}_input_manifest_v1.csv'
with out.open('x',encoding='utf-8',newline='') as f:
    w=csv.DictWriter(f,fieldnames=['path','bytes','sha256','role']);w.writeheader();w.writerows(rows)
freeze={'task':TASK,'version':'v1','utc':datetime.now(timezone.utc).isoformat(),'state':'DESIGN_FROZEN_NOT_EXECUTED_NOT_DISPATCHED','execution_requires_explicit_start':True,'taskbook_path':rows[0]['path'],'taskbook_sha256':rows[0]['sha256'],'manifest_path':str(out.relative_to(R)),'manifest_sha256':sha(out),'input_count':len(rows),'scientific_numerical_analysis_started':False,'target_identity':'NOT_ESTABLISHED','new_membership':False,'downstream_authorized':False,'STATUS_unchanged':status_before==sha(R/'STATUS.md'),'STATUS_point_in_time_sha256':status_before,'scope':'Existing small-table RNA contrasts and evidence-dependency accounting only; ADT/TCR results linked without recomputation.'}
fp=R/'results/tables'/f'{TASK}_task_freeze_v1.json'
with fp.open('x',encoding='utf-8') as f:json.dump(freeze,f,indent=2,ensure_ascii=False)
print(json.dumps({'taskbook_sha256':rows[0]['sha256'],'freeze_sha256':sha(fp),'input_files':len(rows),'STATUS_unchanged':freeze['STATUS_unchanged']},ensure_ascii=False))

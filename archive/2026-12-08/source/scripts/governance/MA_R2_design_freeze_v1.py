"""Seal MA-R2 design and exact inputs; no expression analysis or dispatch."""
from pathlib import Path
import csv, hashlib, json
ROOT=Path(__file__).resolve().parents[2]
TAB=ROOT/'results/tables'
def sha(p):
    h=hashlib.sha256()
    with p.open('rb') as f:
        for x in iter(lambda:f.read(1024*1024),b''): h.update(x)
    return h.hexdigest()
def rows(p,delimiter=','):
    with p.open(encoding='utf-8-sig',newline='') as f: return list(csv.DictReader(f,delimiter=delimiter))
def rec(rel,role):
    p=ROOT/rel
    return dict(relative_path=rel,path=str(p),location='local',bytes=p.stat().st_size,sha256=sha(p),role=role)
def save(path,data):
    with path.open('x',encoding='utf-8',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(data[0]));w.writeheader();w.writerows(data)
for p in ['MA-R2_input_manifest_v1.csv','MA-R2_task_freeze_v1.csv','MA-R2_design_checks_v1.json']:
    assert not (TAB/p).exists(),f'Do not overwrite {p}'
panels={r['program']:set(r['genes'].split(';')) for r in rows(TAB/'MA-S1_mouse_programs_v1.tsv','\t')}
split=rows(TAB/'MA-R2_split_design_v1.tsv','\t')
assert len(split)==10 and len({r['program'] for r in split})==10
for r in split:
    a=set(r['half_A'].split(';'));b=set(r['half_B'].split(';'))
    assert not a&b and a|b==panels[r['program']] and len(a)>=2 and len(b)>=2
base='results/MA_S1_v1/run01'
manifest=rows(ROOT/base/'output_manifest.csv')
assert sha(ROOT/base/'output_manifest.csv')=='d9c678d3fefb98d5d0293e087082d52b6aa7b865cfe782beef926276fc22e400'
expected={r['relative_path']:r for r in manifest}
paths=[
 ('reports/MA-S1_controller_acceptance_v1.md','reviewed_state_authority'),
 ('results/tables/MA-S1_reviewed_freeze_v1.csv','reviewed_evidence_index'),
 ('reports/MA-U1_controller_acceptance_v1.md','unit_semantics_authority'),
 ('results/tables/MA-U1_source_identifier_overlay_v1.csv','source_identifier_overlay'),
 ('reports/MOUSE-AORTA-META-ATLAS-01_POST-IR2-ROADMAP_v1.md','route'),
 ('reports/tasks/MA-S1_executor_task_v1.md','unchanged_S1_rules'),
 ('results/tables/MA-S1_mouse_programs_v1.tsv','unchanged_S1_panels'),
 ('reports/MA-S1_program_evidence_v1.md','mouse_evidence_boundary'),
 (f'{base}/output_manifest.csv','S1_artifact_hash_index'),
 (f'{base}/report/MA-S1_executor_evidence.md','accepted_execution_evidence'),
 ('results/A1_TR1_IR2_v2_run03/tables/all_cell_membership.csv','frozen_entry'),
 ('results/A1_TR1_IR2_v2_run03/tables/targeted_70_keys.csv','KEEP_boundary_flags'),
 ('results/A1_TR1_IR2_v2_run03/tables/targeted_9_keys.csv','HOLD_excluded_keys'),
]
for name in ['cell_marker_evidence','cell_program_scores','thresholds_and_working_flags',
             'panel_interpretability','native_feature_program_coverage','original_partition_embedding',
             'object_schema','cohort_thresholds','prespecified_sensitivity','pattern_representation']:
    rel=f'tables/{name}.csv';p=ROOT/base/rel;e=expected[rel]
    assert p.stat().st_size==int(e['bytes']) and sha(p)==e['sha256']
    paths.append((f'{base}/{rel}','frozen_single_cell_sidecar_not_new_expression'))
for name in ['comparability_units','unit_denominators','source_mapping','biological_membership',
             'comparability_contrasts','allowed_roles']:
    paths.append((f'results/MA_U1_v1/run01/MA_U1_v1_{name}.csv','reviewed_unit_metadata'))
data=[rec(*r) for r in paths]
data.append(dict(relative_path='results/A1_TR1_IR2_v2_run03/objects/IR2_v2_CD8.rds',
 path='/home/data/t130627/mouse_aorta_meta_atlas/google38_flash_a1/results/A1_TR1_IR2_v2_run03/objects/IR2_v2_CD8.rds',
 location='remote',bytes=22419160,sha256='bc8be22782439ed1933e4e9cffa764058b063ba179a146b0a44cd10eabfdc179',
 role='provenance_hash_only_do_not_open_RDS_for_this_task'))
save(TAB/'MA-R2_input_manifest_v1.csv',data)
check=dict(status='DESIGN_FROZEN_NOT_EXECUTED',split_programs=10,split_disjoint_and_exact=True,
           source_inputs=len(data),S1_export_hash_verified=10,human_input_opened=False,
           target_expression_statistics_computed=False,server_analysis_started=False,
           execution_authorized=False,planned_workers=4,planned_inner_threads=1)
with (TAB/'MA-R2_design_checks_v1.json').open('x',encoding='utf-8') as f:json.dump(check,f,indent=2)
controls=[('reports/tasks/MA-R2_executor_task_v1.md','DESIGN_FROZEN_START_REQUIRES_AUTHORIZATION'),
 ('results/tables/MA-R2_split_design_v1.tsv','FIXED_SPLIT_RULES_NOT_NEW_S1_SIGNATURE'),
 ('results/tables/MA-R2_input_manifest_v1.csv','INPUT_FREEZE'),
 ('results/tables/MA-R2_design_checks_v1.json','DESIGN_CHECKS'),
 ('scripts/governance/MA_R2_design_freeze_v1.py','CONTROLLER_SEAL'),
 ('STATUS.md','POINT_IN_TIME_DESIGN_LEDGER_SNAPSHOT')]
save(TAB/'MA-R2_task_freeze_v1.csv',[rec(*r) for r in controls])
print(json.dumps(check))
print('TASK_SHA256='+sha(ROOT/'reports/tasks/MA-R2_executor_task_v1.md'))
print('FREEZE_SHA256='+sha(TAB/'MA-R2_task_freeze_v1.csv'))

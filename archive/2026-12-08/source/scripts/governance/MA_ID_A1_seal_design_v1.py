"""Seal design documents and metadata input permissions; does not execute MA-ID-A1."""
from pathlib import Path
import hashlib, json
from datetime import datetime, timezone

R = Path(__file__).resolve().parents[2]
def sha(p): return hashlib.sha256(p.read_bytes()).hexdigest()
def record(rel,role):
    p=R/rel
    assert p.is_file(), rel
    return dict(path=rel,bytes=p.stat().st_size,sha256=sha(p),read_role=role)

control = [
 'reports/reviews/2026-09-08_mouse_target_identity_research_proposal_v1.md',
 'reports/MA-ID_direction_adjudication_v1.md',
 'reports/MA-F1_controller_closure_v1.md',
 'reports/MA-L1_run02_controller_acceptance.md',
 'reports/MA-U1_controller_acceptance_v1.md',
 'reports/MA-S1_controller_acceptance_v1.md',
 'reports/MA-R2_controller_acceptance_v1.md',
 'reports/MA-REPORT-01_controller_acceptance_v1.md',
 'results/tables/MA-F1_reviewed_freeze_v1.json',
]
meta = [
 'results/MA_U1_v1/run01/MA_U1_v1_source_accession_publication_map.csv',
 'results/MA_U1_v1/run01/MA_U1_v1_source_mapping.csv',
 'results/MA_U1_v1/run01/MA_U1_v1_biological_membership.csv',
 'results/MA_U1_v1/run01/MA_U1_v1_unit_denominators.csv',
 'results/MA_U1_v1/run01/MA_U1_v1_source_manifest.csv',
 'results/tables/MA-U1_source_identifier_overlay_v1.csv',
 'results/MA_L1_v1/run02/MA_L1_v1_feature_read_scope.csv',
 'results/MA_L1_v1/run02/MA_L1_v1_barcode_crosswalk.csv',
 'results/MA_L1_v1/run02/MA_L1_v1_delivery_manifest.csv',
 'results/MA_L1_v1/run02/MA_L1_v1_output_manifest.csv',
 'results/tables/MA-S1_input_manifest_v1.csv',
]
entries = [record(p,'CONTROL') for p in control] + [record(p,'SOURCE_METADATA') for p in meta]
member=record('results/A1_TR1_IR2_v2_run03/tables/all_cell_membership.csv','KEY_COLUMNS_ONLY')
member['allowed_columns']=['cell_key','source_barcode','dataset','accession','biological_unit','condition_strata','platform','enrichment','T_status','CD8_status','working_lineage','ambiguous_author_compound_ir2']
entries += [member,record('STATUS.md','POINT_IN_TIME_STATUS')]
assert entries[0]['sha256']=='1481272b35753e27876790db2a9de46b99205520a24df3bf165ec1885eef47eb'
# Reuse the immediately preceding report source seal for unchanged shared authorities.
previous=json.loads((R/'reports/MA-REPORT-01/source_manifest_v1.json').read_text(encoding='utf-8'))
baseline={x['path']:x for x in previous}
verified=0
for e in entries:
    if e['path'] in baseline:
        assert e['sha256']==baseline[e['path']]['sha256'] and e['bytes']==baseline[e['path']]['bytes']
        verified+=1
inputs_rel='results/tables/MA-ID-A1_input_manifest_v1.json'
freeze_rel='results/tables/MA-ID-A1_task_freeze_v1.json'
assert not (R/inputs_rel).exists() and not (R/freeze_rel).exists(), 'Design already sealed; do not overwrite'
(R/inputs_rel).write_text(json.dumps(entries,ensure_ascii=False,indent=2)+'\n',encoding='utf-8')
freeze=dict(task_id='MA-ID-A1',status='DESIGN FROZEN / NOT AUTHORIZED FOR EXECUTION / NOT DISPATCHED',
    created_utc=datetime.now(timezone.utc).isoformat(),
    taskbook=record('reports/tasks/MA-ID-A1_executor_task_v1.md','DESIGN'),
    input_manifest=record(inputs_rel,'INPUT_PERMISSION_INDEX'),
    adjudication=record('reports/MA-ID_direction_adjudication_v1.md','CONTROLLER_DECISION'),
    design_script=record('scripts/governance/MA_ID_A1_seal_design_v1.py','DOCUMENT_SEAL_ONLY'),
    input_count=len(entries),shared_authorities_rechecked=verified,
    science_executed=False,executor_dispatched=False,
    preserves='MA-F1 target identity NOT ESTABLISHED; mouse1757/8clusters/29units/70/9/13 and human16323/127/473 unchanged',
    next_permission='Explicit execution authorization for MA-ID-A1 only; numeric VDJ/ADT inputs require separate exact input addendum')
(R/freeze_rel).write_text(json.dumps(freeze,ensure_ascii=False,indent=2)+'\n',encoding='utf-8')
for e in entries: assert sha(R/e['path'])==e['sha256']
print(json.dumps({'taskbook':freeze['taskbook'],'freeze_sha256':sha(R/freeze_rel),'inputs':len(entries),'shared_authorities_rechecked':verified,'science_executed':False},ensure_ascii=False))

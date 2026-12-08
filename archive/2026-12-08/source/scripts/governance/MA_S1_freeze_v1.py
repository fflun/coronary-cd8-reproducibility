"""Controller-only task/input sealing. No expression matrices are opened."""
from pathlib import Path
import csv, hashlib, json

ROOT = Path(__file__).resolve().parents[2]
TAB = ROOT / 'results/tables'
def digest(p):
    h = hashlib.sha256()
    with p.open('rb') as f:
        for block in iter(lambda: f.read(1024 * 1024), b''):
            h.update(block)
    return h.hexdigest()
def row(rel, role):
    p = ROOT / rel
    if not p.is_file():
        raise FileNotFoundError(p)
    return dict(path=str(p), relative_path=rel, location='local', bytes=p.stat().st_size,
                sha256=digest(p), role=role)
def write_csv(p, rows):
    with p.open('x', encoding='utf-8', newline='') as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader(); w.writerows(rows)

outputs = [TAB/'MA-S1_input_manifest_v1.csv', TAB/'MA-S1_task_freeze_v1.csv',
           TAB/'MA-S1_design_checks_v1.json']
assert not any(p.exists() for p in outputs), 'Do not overwrite a task freeze'
paths = [
 ('reports/MOUSE-AORTA-META-ATLAS-01_POST-IR2-ROADMAP_v1.md','route'),
 ('reports/MOUSE-AORTA-META-ATLAS-01-A1-TR1-IR2_v2_controller_acceptance.md','entry_authority'),
 ('reports/MA-L1_run02_controller_acceptance.md','ADT_boundary_only'),
 ('reports/MA-U1_controller_acceptance_v1.md','unit_authority'),
 ('results/tables/MA-U1_reviewed_freeze_v1.csv','unit_freeze_index'),
 ('results/tables/MA-U1_source_identifier_overlay_v1.csv','identifier_overlay'),
 ('results/A1_TR1_IR2_v2_run03/tables/all_cell_membership.csv','frozen_entry'),
 ('results/A1_TR1_IR2_v2_run03/tables/targeted_70_keys.csv','KEEP_ambiguity_flag'),
 ('results/A1_TR1_IR2_v2_run03/tables/targeted_9_keys.csv','HOLD_exclusion'),
 ('results/A1_TR1_IR2_v2_run03/tables/object_propagation.csv','object_hash_authority'),
 ('results/A1_TR1_IR2_v2_run03/delivery_review/delivery_manifest.csv','entry_delivery_index'),
 ('reports/MOUSE-TPEX-NATIVE-01_literature_evidence_review.md','literature_only_no_old_route'),
 ('results/tables/MOUSE-TPEX-NATIVE-01_marker_program_evidence_table.csv','mouse_evidence_only'),
 ('results/MA_U1_v1/run01/MA_U1_v1_output_manifest.csv','metadata_delivery_index'),
]
for suffix in ['comparability_units','unit_denominators','source_mapping','biological_membership',
               'comparability_contrasts','allowed_roles','field_provenance','source_accession_publication_map']:
    paths.append((f'results/MA_U1_v1/run01/MA_U1_v1_{suffix}.csv','reviewed_metadata'))
inputs = [row(*x) for x in paths]
inputs.append(dict(path='/home/data/t130627/mouse_aorta_meta_atlas/google38_flash_a1/results/A1_TR1_IR2_v2_run03/objects/IR2_v2_CD8.rds',
 relative_path='results/A1_TR1_IR2_v2_run03/objects/IR2_v2_CD8.rds',location='remote_star u06_server'.replace(' ',''),
 bytes=22419160,sha256='bc8be22782439ed1933e4e9cffa764058b063ba179a146b0a44cd10eabfdc179',
 role='sole_expression_live_SSH_hash_verified_2026-09-07'))
with (ROOT/'results/A1_TR1_IR2_v2_run03/tables/all_cell_membership.csv').open(encoding='utf-8-sig') as f:
    membership = list(csv.DictReader(f))
keep = [r for r in membership if r['CD8_status']=='KEEP']
assert len(membership)==15593 and len(keep)==1757 and len({r['cell_key'] for r in keep})==1757
assert all(r['T_status']=='KEEP' for r in keep)
with (ROOT/'results/MA_U1_v1/run01/MA_U1_v1_unit_denominators.csv').open(encoding='utf-8-sig') as f:
    units=list(csv.DictReader(f))
assert len(units)==29 and sum(int(r['n_CD8_KEEP']) for r in units)==1757
with (TAB/'MA-S1_mouse_programs_v1.tsv').open(encoding='utf-8') as f:
    panels=list(csv.DictReader(f,delimiter='\t'))
assert len(panels)==18 and len({r['program'] for r in panels})==18
assert all(len(r['genes'].split(';'))>=int(r['min_features']) for r in panels)
checks = dict(status='DESIGN_AND_INPUT_SEAL_PASS_NOT_ANALYSIS_PASS',
              expression_opened=False, human_signature_opened=False, membership_n=15593,
              CD8_n=1757, unit_n=29, program_n=18,
              remote_rds_hash_basis='Controller live SSH sha256sum before seal',
              executor_analysis_started=False)
with outputs[2].open('x',encoding='utf-8') as f: json.dump(checks,f,ensure_ascii=False,indent=2)
write_csv(outputs[0],inputs)
controls = [
 ('reports/tasks/MA-S1_executor_task_v1.md','AUTHORITATIVE_EXECUTOR_TASK'),
 ('results/tables/MA-S1_mouse_programs_v1.tsv','FROZEN_MOUSE_PROGRAMS'),
 ('reports/MA-S1_program_evidence_v1.md','EVIDENCE_BOUNDARIES'),
 ('results/tables/MA-S1_input_manifest_v1.csv','INPUT_MANIFEST'),
 ('results/tables/MA-S1_design_checks_v1.json','DESIGN_QC'),
 ('scripts/governance/MA_S1_freeze_v1.py','CONTROLLER_SEAL_SCRIPT'),
 ('STATUS.md','AUTHORIZATION_POINT_IN_TIME_SNAPSHOT_NOT_IMMUTABLE_LEDGER'),
]
write_csv(outputs[1],[row(*x) for x in controls])
print(json.dumps(checks,ensure_ascii=False))
print('TASK_SHA256='+digest(ROOT/'reports/tasks/MA-S1_executor_task_v1.md'))
print('FREEZE_SHA256='+digest(outputs[1]))

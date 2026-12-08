"""Controller administrative acceptance freeze; no RDS deserialization or analysis."""
from pathlib import Path
import json, hashlib, datetime

ROOT = Path(__file__).resolve().parents[2]
RUN = ROOT / 'results/HUMAN_CD8_STATE_REFERENCE_01_v1/run01'

def sha(p):
    h = hashlib.sha256()
    with p.open('rb') as f:
        for b in iter(lambda: f.read(1048576), b''):
            h.update(b)
    return h.hexdigest()

def js(p):
    return json.loads(p.read_text(encoding='utf-8'))

final = js(ROOT/'results/tables/HUMAN-CD8-STATE-REFERENCE-01_controller_final_checks_v1.json')
sem = js(ROOT/'results/tables/HUMAN-CD8-STATE-REFERENCE-01_controller_semantic_checks_v2.json')
assert not final['failures'] and not sem['failures']
manifest = js(RUN/'output_manifest.json')
assert len(manifest['artifacts']) == 131
for x in manifest['artifacts']:
    p = Path(x['path'])
    assert p.stat().st_size == x['bytes'] and sha(p) == x['sha256'], p
pre = js(RUN/'input_pre.json')['inputs']
old_status = next(x for x in pre if Path(x['path']).resolve() == (ROOT/'STATUS.md').resolve())
for x in pre:
    p = Path(x['path'])
    if p.resolve() == (ROOT/'STATUS.md').resolve():
        continue  # Controller-authorized administrative update AFTER completed pre/post review.
    assert sha(p) == x['sha256'] and p.stat().st_size == x['bytes'], p
files = [
    ROOT/'STATUS.md', ROOT/'AGENTS.md',
    ROOT/'reports/HUMAN-CD8-STATE-REFERENCE-01_controller_acceptance_v1.md',
    ROOT/'reports/HUMAN-CD8-STATE-REFERENCE-01_packaging_recovery_authorization_v1.md',
    ROOT/'reports/HUMAN-CD8-STATE-REFERENCE-01_controller_source_review_v1.md',
    ROOT/'reports/tasks/HUMAN-CD8-STATE-REFERENCE-01_executor_task_v1.md',
    ROOT/'results/tables/HUMAN-CD8-STATE-REFERENCE-01_input_freeze_v1.json',
    ROOT/'results/tables/HUMAN-CD8-STATE-REFERENCE-01_controller_prechecks_v1.json',
    ROOT/'results/tables/HUMAN-CD8-STATE-REFERENCE-01_controller_semantic_checks_v1.json',
    ROOT/'results/tables/HUMAN-CD8-STATE-REFERENCE-01_controller_semantic_checks_v2.json',
    ROOT/'results/tables/HUMAN-CD8-STATE-REFERENCE-01_controller_final_checks_v1.json',
    RUN/'output_manifest.json', RUN/'terminal_verification.json',
    RUN/'final_phase_status_v2.json', RUN/'中文综合报告.md', RUN/'executor_evidence.md',
    RUN/'future_mapping_plan_DRAFT.md',
]
files.extend(sorted((ROOT/'scripts/governance').glob('HUMAN_CD8_STATE_REFERENCE_01*')))
records = [dict(path=str(p), bytes=p.stat().st_size, sha256=sha(p)) for p in dict.fromkeys(files) if p.is_file()]
out = dict(
    task='HUMAN-CD8-STATE-REFERENCE-01', role='Controller', created_utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),
    verdict='PASS WITH DESCRIPTIVE AND REFERENCE-APPLICABILITY LIMITATIONS / CLOSED FOR AUTHORIZED SCOPE',
    target_identity='NOT UPGRADED', human_cd8=16323, frozen_clusters=11, candidate=127, supporting=473,
    project_RDS_reads_in_task=0, reference_RDS_reads_in_task=1,
    query_mapping='NOT EXECUTED / NOT AUTHORIZED', future_plan='DRAFT ONLY',
    mouse_and_C1='PREVIOUS CLOSURE / PAUSE UNCHANGED', executor='STOPPED / IDLE observed through app completion receipt',
    output_manifest_sha256=sha(RUN/'output_manifest.json'), output_artifacts=131,
    administrative_STATUS_update=dict(execution_prepost_sha256=old_status['sha256'], acceptance_sha256=sha(ROOT/'STATUS.md'), note='Controller append after complete input/output acceptance; original execution pre/post and frozen taskbook not rewritten'),
    source_limitations=['TIL rather than coronary domain','No explicit activation-memory/cycling/ISG classes','20 source units not certified independent donors','870 reference cells unresolved GSE route and all donor/reuse independence unknown','Mapping runtime/calibration untested','Cohort/Type/Sorted values not exported; their fields exist'],
    verification=dict(input_prepost=53, supplemental_observations=25, controller_semantic_groups=23, controller_final_checks=len(final['checks']), note='Technical check counts overlap and are not independent biological evidence'),
    artifacts=records,
)
dest = ROOT/'results/tables/HUMAN-CD8-STATE-REFERENCE-01_controller_acceptance_freeze_v1.json'
with dest.open('x', encoding='utf-8') as f:
    json.dump(out, f, ensure_ascii=False, indent=2)
print(json.dumps({'verdict': out['verdict'], 'freeze': str(dest), 'sha256': sha(dest), 'bound_artifacts': len(records), 'STATUS_sha256': sha(ROOT/'STATUS.md')}, ensure_ascii=False))

"""Seal Controller acceptance and input permission; no network or modality reads."""
from pathlib import Path
import hashlib
import json
from datetime import datetime, timezone

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / 'results/tables'
def record(rel):
    p = ROOT / rel
    return {'path': rel, 'bytes': p.stat().st_size,
            'sha256': hashlib.sha256(p.read_bytes()).hexdigest()}
def save(name, data):
    with (OUT / name).open('x', encoding='utf-8', newline='\n') as f:
        json.dump(data, f, ensure_ascii=False, indent=2)
        f.write('\n')

paths = [
 'reports/MA-ID-A1_controller_acceptance_v1.md',
 'results/tables/MA-ID-A1_controller_checks_v1.json',
 'reports/MA-ID-A1_executor_evidence_v1.md',
 'reports/tasks/MA-ID-A1_executor_task_v1.md',
 'results/MA_ID_A1_v1/run01/execution_seal.json',
 'results/MA_ID_A1_v1/run01/tables/output_manifest.csv',
 'results/MA_ID_A1_v1/run01/tables/permitted_CD8_key_projection.csv',
 'results/MA_U1_v1/run01/MA_U1_v1_source_mapping.csv',
 'results/MA_ID_A1_v1/run01/source_cache/Wang_figshare_live.json',
 'results/MA_ID_A1_v1/run01/source_cache/Wang_methods_live.xml',
 'STATUS.md',
]
manifest_name = 'MA-ID-TCR-INPUT-01_input_manifest_v1.json'
freeze_name = 'MA-ID-TCR-INPUT-01_task_freeze_v1.json'
acceptance_name = 'MA-ID-A1_reviewed_freeze_v1.json'
for name in [manifest_name, freeze_name, acceptance_name]:
    if (OUT / name).exists():
        raise RuntimeError(f'Preserve existing artifact: {name}')
inputs = [record(p) for p in paths]
task = record('reports/tasks/MA-ID-TCR-INPUT-01_executor_task_v1.md')
save(manifest_name, {
 'task': 'MA-ID-TCR-INPUT-01', 'inputs': inputs,
 'STATUS_policy': 'Point-in-time administrative snapshot; inspect subsequent Controller authorization changes separately.',
 'external_payload': {'figshare_article': 21900735, 'version': 2,
  'file_id': 38847804, 'name': 'contig_annotations.zip', 'bytes': 443469,
  'publisher_computed_md5': '652a13ff813500da686c6cb4c66a6434',
  'sha256': None, 'payload_acquired': False,
  'url': 'https://ndownloader.figshare.com/files/38847804'}
})
save(freeze_name, {
 'task': 'MA-ID-TCR-INPUT-01', 'version': 1,
 'frozen_at_utc': datetime.now(timezone.utc).isoformat(),
 'status': 'INPUT SCOPE AUTHORIZED / EXECUTION HELD THIS TURN / NOT STARTED / NOT DISPATCHED',
 'taskbook': task, 'input_manifest': record('results/tables/' + manifest_name),
 'seal_script': record('scripts/governance/MA_ID_TCR_INPUT_01_seal_design_v1.py'),
 'analysis_authorized': False, 'execution_started': False,
 'next_start_requires_explicit_user_instruction': True
})
save(acceptance_name, {
 'task': 'MA-ID-A1',
 'verdict': 'PASS WITH LIMITATIONS / EVIDENCE AVAILABILITY GATE COMPLETE',
 'role': 'CONTROLLER ACCEPTANCE; NOT BLINDED INDEPENDENT REVIEW',
 'report': inputs[0], 'checks': inputs[1],
 'checker': record('scripts/audit/MA_ID_A1_controller_review_v1.py'),
 'source_manifest': record('results/MA_ID_A1_v1/run01/tables/output_manifest.csv'),
 'next_task_freeze': record('results/tables/' + freeze_name),
 'STATUS_snapshot': inputs[-1]
})
for name in [manifest_name, freeze_name, acceptance_name]:
    print(json.dumps(record('results/tables/' + name), ensure_ascii=False))
print(json.dumps(task, ensure_ascii=False))

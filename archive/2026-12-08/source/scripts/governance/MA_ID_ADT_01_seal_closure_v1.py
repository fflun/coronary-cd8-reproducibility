"""Seal new Controller closure only; never change upstream artifacts."""
from pathlib import Path
import hashlib,json
ROOT=Path(__file__).resolve().parents[2]
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
run=ROOT/'results/MA_ID_ADT_01_v1/run01'
manifest=json.loads((run/'output_manifest.json').read_text())
for e in manifest['artifacts']:
    p=ROOT/e['path'];assert sha(p)==e['sha256'] and p.stat().st_size==e['bytes']
freeze=json.loads((ROOT/'results/tables/MA-ID-ADT-01_task_freeze_v1.json').read_text())
for e in freeze['inputs']:
    if e['path']!='STATUS.md':assert sha(ROOT/e['path'])==e['sha256']
checks=json.loads((ROOT/'results/tables/MA-ID-ADT-01_controller_checks_v1.json').read_text())
assert len(checks['checks'])==14 and all(e['pass_check'] for e in checks['checks'])
paths=['reports/MA-ID-ADT-01_controller_closure_v1.md',
 'reports/tasks/MA-ID-ADT-01_executor_task_v1.md','results/tables/MA-ID-ADT-01_task_freeze_v1.json',
 'results/tables/MA-ID-ADT-01_controller_checks_v1.json','results/MA_ID_ADT_01_v1/run01/output_manifest.json',
 'scripts/audit/MA_ID_ADT_01_controller_checks_v1.py','scripts/governance/MA_ID_ADT_01_seal_closure_v1.py']
artifact=[dict(path=p,bytes=(ROOT/p).stat().st_size,sha256=sha(ROOT/p)) for p in paths]
out=dict(task='MA-ID-ADT-01',technical='VERIFIED',discrimination_input_gate='NOT_PASSED_REFERENCE_COVERAGE',
 conclusion='NO ADDITIONAL TARGET DISCRIMINATION / COVERAGE-LIMITED / CLOSED',evidence_grade='F',
 TARGET_IDENTITY='NOT_ESTABLISHED',identity_improved=False,numerical_ADT_read=False,
 new_protein_biological_results=False,downstream_authorized=False,
 current_status_snapshot_sha256=sha(ROOT/'STATUS.md'),status_is_mutable_ledger=True,
 frozen_input_count=21,nonSTATUS_input_current_count=20,gate_artifact_count=len(manifest['artifacts']),
 controller_checks=14,artifacts=artifact)
target=ROOT/'results/tables/MA-ID-ADT-01_reviewed_freeze_v1.json'
with target.open('x',encoding='utf-8') as f:json.dump(out,f,ensure_ascii=False,indent=2)
print(json.dumps(dict(status=out['conclusion'],reviewed_freeze_sha256=sha(target),artifacts=len(artifact))))

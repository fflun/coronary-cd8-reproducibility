"""Design packaging only: hashes and existing count eligibility; no score statistics."""
import csv
import hashlib
import json
from datetime import datetime
from pathlib import Path
from zoneinfo import ZoneInfo

ROOT = Path(__file__).resolve().parents[2]
TASK = 'HUMAN-GSE253903-PATIENT-SYMPTOM-PROGRAM-01'
OLD = 'HUMAN-GSE253903-PATIENT-SYMPTOM-ASSOCIATION-01'
DESIGN = ROOT / 'results/HUMAN_GSE253903_PATIENT_SYMPTOM_PROGRAM_01_v1/design'
TABLES = ROOT / 'results/tables'

def digest(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()

def rec(path, role):
    p = ROOT / path
    return dict(path=path, bytes=p.stat().st_size, sha256=digest(p), role=role)

def save(path, obj):
    with path.open('x', encoding='utf-8', newline='\n') as f:
        json.dump(obj, f, ensure_ascii=False, indent=2)
        f.write('\n')

def main():
    taskbook = f'reports/tasks/{TASK}_executor_task_v1.md'
    old_path = TABLES / f'{OLD}_input_manifest_v1.json'
    old = json.loads(old_path.read_text(encoding='utf-8-sig'))
    inputs = []
    for item in old['scientific_inputs']:
        actual = rec(item['path'], item['role'])
        assert actual['sha256'] == item['sha256'], f"Old scientific hash conflict: {item['path']}"
        assert actual['bytes'] == item['bytes'], item['path']
        inputs.append(actual)
    for path, role in [
        (f'results/tables/{OLD}_patient_endpoint_table_v2.csv', 'frozen patient counts and symptom groups'),
        (f'results/tables/{OLD}_patient_cluster_program_description_v1.csv', 'existing program medians to reconcile, not new results'),
        ('scripts/atlas/HUMAN_GSE253903_PATIENT_SYMPTOM_ASSOCIATION_01_v1.R', 'historical algorithm only; proportion constraints must not carry into program scores'),
        (f'reports/tasks/{OLD}_executor_task_v1.md', 'historical proportion protocol, not new execution authority'),
    ]:
        inputs.append(rec(path, role))
    with (TABLES / f'{OLD}_patient_endpoint_table_v2.csv').open(encoding='utf-8-sig', newline='') as f:
        rows = list(csv.DictReader(f))
    assert len(rows) == 12 and sum(int(r['n_AB']) for r in rows) == 312
    eligibility = []
    for r in rows:
        eligibility.append({k: r[k] for k in ['patient_unit_id','gsm','author_sample_id','symptom','n_core','n_AB']})
        eligibility[-1].update(primary_ge5=int(r['n_AB']) >= 5, sensitivity_ge3=int(r['n_AB']) >= 3)
    for threshold, expected in [(5,(4,5,303)),(3,(5,6,310))]:
        chosen = [r for r in rows if int(r['n_AB']) >= threshold]
        got = (sum(r['symptom']=='Symptomatic' for r in chosen), sum(r['symptom']=='Asymptomatic' for r in chosen), sum(int(r['n_AB']) for r in chosen))
        assert got == expected, (threshold, got)
    destinations = [TABLES/f'{TASK}_input_manifest_v1.json', TABLES/f'{TASK}_design_freeze_v1.json', TABLES/f'{TASK}_design_eligibility_v1.csv']
    assert not DESIGN.exists() and not any(p.exists() for p in destinations), 'Do not overwrite a frozen design'
    DESIGN.mkdir(parents=True)
    for name in ['PROJECT_CURRENT.md','STATUS.md']:
        with (DESIGN / f'{name}.before').open('xb') as f:
            f.write((ROOT/name).read_bytes())
    timestamp = datetime.now(ZoneInfo('Asia/Hong_Kong')).isoformat()
    manifest = dict(task_id=TASK, created_at=timestamp, status='DESIGN_FROZEN_NOT_STARTED_NOT_DISPATCHED', scientific_inputs=inputs, historical_manifest=rec(str(old_path.relative_to(ROOT)).replace('\\','/'),'prior hash authority'))
    save(destinations[0], manifest)
    with destinations[2].open('x', encoding='utf-8-sig', newline='') as f:
        w = csv.DictWriter(f, fieldnames=list(eligibility[0]))
        w.writeheader(); w.writerows(eligibility)
    freeze = dict(task_id=TASK, created_at=timestamp, status=manifest['status'], taskbook=rec(taskbook,'frozen executor protocol'), input_manifest=rec(str(destinations[0].relative_to(ROOT)).replace('\\','/'),'exact scientific inputs'), design_eligibility=rec(str(destinations[2].relative_to(ROOT)).replace('\\','/'),'existing counts only; no outcomes computed'), packaging_script=rec(str(Path(__file__).relative_to(ROOT)).replace('\\','/'),'design-only freezer'), protected_input_count=len(inputs), historical_hashes_verified=len(old['scientific_inputs']), main_threshold=5, sensitivity_threshold=3, ge10_authorized=False, actual_environment_preflight='NOT_EXECUTED', scientific_analysis='NOT_EXECUTED', dispatch='NOT_DISPATCHED', admin_before={name:rec(name,'administrative snapshot; not immutable scientific input') for name in ['PROJECT_CURRENT.md','STATUS.md']})
    save(destinations[1], freeze)
    save(DESIGN/'design_receipt.json', dict(task_id=TASK, created_at=timestamp, freeze=rec(str(destinations[1].relative_to(ROOT)).replace('\\','/'),'freeze record'), scientific_analysis='NOT_EXECUTED'))
    print(json.dumps({'taskbook':freeze['taskbook'], 'protected_inputs':len(inputs), 'main':'4 vs 5', 'sensitivity':'5 vs 6', 'analysis':'NOT_EXECUTED'}, ensure_ascii=False))

if __name__ == '__main__':
    main()

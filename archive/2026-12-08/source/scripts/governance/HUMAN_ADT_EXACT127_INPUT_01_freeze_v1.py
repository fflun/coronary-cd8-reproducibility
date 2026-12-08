"""Controller task freeze only; no server connection, RDS or extraction."""
import hashlib
import json
from pathlib import Path
from datetime import datetime, timezone

root = Path(__file__).resolve().parents[2]
task = root / 'reports/tasks/HUMAN-ADT-EXACT127-INPUT-01_executor_task_v1.md'
out = root / 'results/tables/HUMAN-ADT-EXACT127-INPUT-01_task_freeze_v1.json'
assert not out.exists(), 'Preserve existing freeze'
def entry(p):
    assert p.suffix.lower() != '.rds' and p.stat().st_size < 25_000_000
    return {'path': p.relative_to(root).as_posix(), 'bytes': p.stat().st_size,
            'sha256': hashlib.sha256(p.read_bytes()).hexdigest()}

import csv
ledger = root / 'results/tables/human_ADT_exact127_feasibility01_input_integrity.csv'
with ledger.open(encoding='utf-8-sig', newline='') as f:
    prior = list(csv.DictReader(f))
files = {}
for row in prior:
    e = entry(root / row['path'])
    assert e['sha256'] == row['post_sha256'] and e['bytes'] == int(row['bytes']), row['path']
    files[e['path']] = e
manifest_path = root / 'results/tables/human_ADT_exact127_feasibility01_output_manifest.json'
prior_manifest = json.loads(manifest_path.read_text(encoding='utf-8'))
for row in prior_manifest['artifacts']:
    e = entry(root / row['path'])
    assert e == row, row['path']
    files[e['path']] = e
for p in [task, manifest_path, Path(__file__).resolve(), root / 'AGENTS.md']:
    e = entry(p)
    files[e['path']] = e
freeze = {
    'task_id': 'HUMAN-ADT-EXACT127-INPUT-01', 'status': 'AUTHORIZED / DESIGN FROZEN / NOT YET DISPATCHED',
    'frozen_utc': datetime.now(timezone.utc).isoformat(),
    'authorization_source_thread': '01a08a08-526e-70d1-b7ea-88036c3bc9eb',
    'controller_thread': '019fae29-d509-7622-93ed-00d8a1163e1c',
    'sole_executor_thread': '01a03e7a-e3f0-74a3-8091-640df910f5b5',
    'taskbook': entry(task), 'inputs': list(files.values()),
    'authorized_RDS': {'path': '/home/data/t130627/coronary_Tcell/GSE314596_CD8_purified.rds',
        'historical_expected_bytes': 619846545, 'historical_expected_md5': 'c50a5dab489cba5480310782128843c5',
        'current_live_verification': 'REQUIRED BEFORE READ; NOT PERFORMED BY CONTROLLER'},
    'query_counts': {'candidate':127,'supporting_excluded_from_reference':473,'primary':126,'unmatched':1,
        'fixed_reference':630,'exact_strata':60,'N':500,'M':2343,'A':8284,'union':11265,
        'GSE314596_source_query':8735,'M_intersect_A':74},
    'protein_marker_scope': ['CD8A','CD4','CD45RA','CD45RO','CCR7','SELL','IL7R','CD27','CD28','PDCD1',
        'TIGIT','LAG3','HAVCR2','CTLA4','TNFRSF9','KLRD1','KLRF1','NCAM1','NCR1','SLAMF6'],
    'expected_absent_marker': 'NCR1',
    'resources': {'total_CPU_max':2,'process_tree_GiB_max':8,'RDS_reader_workers':1,'internal_threads':1,
        'post_extraction_QA_workers_max':2,'parallel_QA_only_if_measurably_useful':True},
    'protein_comparisons_authorized':False,'identity_calling_authorized':False,'Mouse_authorized':False,
    'STATUS_modification_authorized_to_executor':False,
    'note':'Task freeze is point-in-time authorization, not a scientific result. Dispatch/receipt logged separately.'
}
with out.open('x',encoding='utf-8') as f:
    json.dump(freeze,f,ensure_ascii=False,indent=2)
print(json.dumps({'taskbook':entry(task),'freeze':entry(out),'inputs':len(files)},ensure_ascii=True))

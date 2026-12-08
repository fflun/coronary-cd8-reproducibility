"""Local final package seal; preserves original RETURN and all raw results."""
from pathlib import Path
import json,hashlib,csv
ROOT=Path(__file__).resolve().parents[2]
OLD=ROOT/'results/HUMAN_ADT_EXACT127_INPUT_01_v1/run02/delivery_recovery02'
OUT=OLD/'writer_scope_v2'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def save(p,obj):
    with p.open('x',encoding='utf-8') as f:json.dump(obj,f,indent=2)
post=[]
for a in json.loads((OUT/'input_pre.json').read_text()):
    p=ROOT/a['path'];post.append(dict(path=a['path'],bytes=p.stat().st_size,sha256=sha(p),unchanged=p.stat().st_size==a['bytes'] and sha(p)==a['sha256']))
assert all(a['unchanged'] for a in post);save(OUT/'input_post_final.json',post)
olditems=json.loads((OLD/'manifest.json').read_text())['artifacts']
for a in olditems:
    p=Path(a['path']);assert p.stat().st_size==a['bytes'] and sha(p)==a['sha256']
save(OUT/'old_return_package_preservation.json',dict(artifacts_verified=len(olditems),manifest_sha256=sha(OLD/'manifest.json'),unchanged=True))
correction=ROOT/'reports/tasks/HUMAN-ADT-EXACT127-INPUT-01_delivery_recovery02_writer_scope_correction_v1.md'
assert sha(correction)=='d4266db0e389eef2b7cd94040b8462e9e973865db6a333ee32263227c7725463'
save(OUT/'correction_input_integrity.json',dict(path=str(correction),sha256=sha(correction),frozen_match=True))
rows=[]
for d in [OLD/'transport/attempt01',OUT/'transport/attempt02',OUT/'transport/attempt03']:
    a=json.loads((d/'receipt.json').read_text());rows.append(dict(attempt=d.name,**{k:a[k] for k in ['start','end','elapsed_monotonic','ssh_exit','wrapper_exit','timeout']},receipt=str(d/'receipt.json'),backoff_seconds=180 if (d/'backoff.json').exists() else 0))
with (OUT/'combined_attempt_ledger.csv').open('x',newline='') as f:
    w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
refs=[OLD/'manifest.json',correction,ROOT/'reports/tasks/HUMAN-ADT-EXACT127-INPUT-01_delivery_recovery02_executor_task_v1.md',ROOT/'reports/PROJECT-SSH-DELIVERY-RECOVERY-PROTOCOL-v1.md']
save(OUT/'dependency_manifest.json',[dict(path=str(p),bytes=p.stat().st_size,sha256=sha(p)) for p in refs])
paths=[p for p in OUT.rglob('*') if p.is_file()]+[ROOT/'reports/HUMAN-ADT-EXACT127-INPUT-01_delivery_recovery02_executor_evidence_v2.md']+[ROOT/'scripts/atlas'/('HUMAN_ADT_EXACT127_INPUT_01_delivery_recovery02_'+n) for n in ['remote_v2.py','transport_v2.py','qa_v1.py','summary_v1.py','seal_v2.py']]
assert len(paths)==len(set(paths))
items=[dict(path=str(p.resolve()),bytes=p.stat().st_size,sha256=sha(p)) for p in sorted(paths)]
save(OUT/'manifest_complete.json',dict(status='DELIVERY RECOVERED / INPUT PACKAGE COMPLETE / AWAITING CONTROLLER REVIEW',self_reference='manifest_complete excluded and written last',artifacts=items))
for a in items:
    p=Path(a['path']);assert p.stat().st_size==a['bytes'] and sha(p)==a['sha256']
print(json.dumps(dict(artifacts=len(items),preservation=len(post),old_return_artifacts=len(olditems),manifest_sha256=sha(OUT/'manifest_complete.json'))))

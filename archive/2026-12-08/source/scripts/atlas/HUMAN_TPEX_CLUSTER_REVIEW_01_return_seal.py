"""Seal failure evidence only; does not import or run either M0 implementation."""
import json,hashlib,csv,datetime
from pathlib import Path
root=Path(__file__).resolve().parents[2]
run=root/'results/HUMAN_TPEX_CLUSTER_REVIEW_01_v1/run01'
def digest(p):
    with p.open('rb') as f:h=hashlib.file_digest(f,'sha256').hexdigest()
    return dict(path=p.relative_to(root).as_posix(),bytes=p.stat().st_size,sha256=h)
def save(p,o):
    with p.open('x',encoding='utf-8') as f:json.dump(o,f,ensure_ascii=False,indent=2)
pre=json.loads((run/'input_manifest.json').read_text(encoding='utf-8'))['inputs']
rows=[]
for x in pre:
    d=digest(root/x['path']);rows.append(dict(path=x['path'],pre_sha256=x['sha256'],post_sha256=d['sha256'],pre_bytes=x['bytes'],post_bytes=d['bytes'],unchanged=x==d))
assert all(r['unchanged'] for r in rows)
with (run/'tables/input_hashes_pre_post.csv').open('x',encoding='utf-8',newline='') as f:
    w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
save(run/'phase_status.json',dict(status='RETURN / INPUT OR IMPLEMENTATION CONFLICT',M0='PARTIAL_IMPLEMENTATION_CONFLICT',M1='NOT_EXECUTED',M2='NOT_EXECUTED',M3='NOT_EXECUTED',M4='NOT_EXECUTED',SSH_connections=0,readRDS=0,controller_resume_required=True))
save(run/'logs/return_seal_receipt.json',dict(utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),input_prepost_unchanged=len(rows),frozen_local_inputs=51,initial_M0_exit=1,retry01_exit=1,science_results='NOT_EXECUTED',historical_error_records_preserved=True))
paths=[p for p in run.rglob('*') if p.is_file()]+[root/'scripts/atlas'/n for n in ['HUMAN_TPEX_CLUSTER_REVIEW_01_m0.py','HUMAN_TPEX_CLUSTER_REVIEW_01_m0_retry01.py','HUMAN_TPEX_CLUSTER_REVIEW_01_return_seal.py']]
assert len(paths)==len(set(paths))
save(run/'manifest.json',dict(task='HUMAN-TPEX-CLUSTER-REVIEW-01',status='RETURN / INPUT OR IMPLEMENTATION CONFLICT',self_excluded=True,artifacts=[digest(p) for p in sorted(paths)]))
print(json.dumps(dict(artifacts=len(paths),inputs_unchanged=len(rows),status='RETURN',manifest_sha256=digest(run/'manifest.json')['sha256'])))

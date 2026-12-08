"""Local-only seal for a bounded RETURN. Does not connect or read scientific values."""
from pathlib import Path
import json,csv,hashlib
ROOT=Path(__file__).resolve().parents[2]
OUT=ROOT/'results/HUMAN_ADT_EXACT127_INPUT_01_v1/run02/delivery_recovery02'
def h(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def write(name,rows):
    with (OUT/name).open('x',newline='',encoding='utf-8') as f:
        w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
pre=json.loads((OUT/'input_pre.json').read_text());post=[]
for a in pre:
    p=ROOT/a['path'];post.append(dict(path=a['path'],bytes=p.stat().st_size,sha256=h(p),unchanged=p.stat().st_size==a['bytes'] and h(p)==a['sha256']))
assert len({str((ROOT/a['path']).resolve()) for a in pre})==len(pre)
assert all(a['unchanged'] for a in post)
with (OUT/'input_post_final.json').open('x') as f:json.dump(post,f,indent=2)
ledger=[]
for d in sorted((OUT/'transport').glob('attempt*')):
    a=json.loads((d/'receipt.json').read_text());ledger.append(dict(attempt=d.name,**{k:a[k] for k in ['start','end','elapsed_monotonic','ssh_exit','wrapper_exit','timeout']},backoff='NOT_NEEDED_NONTRANSIENT_REMOTE_ERROR',receipt=str((d/'receipt.json').resolve())))
write('attempt_ledger.csv',ledger)
write('technical_QC_recovery.csv',[dict(check=k,status=v,evidence=e) for k,v,e in [
('frozen_task_protocol','PASS','bytes/hash checked'),('frozen_old55_and_relevant_preservation','PASS',str(len(post))+' unique files unchanged'),('single_session_budget','PASS','1 of 3; no retry for remote error'),('early_error_receipt_collection','PASS','9 original files bytes/hash verified'),('supervisor_StopIteration','CONFIRMED','original stderr line21'),('current_writer_closure','UNRESOLVED','same UID permissions unknown relevance'),('RDS_deserialization','NOT_EXECUTED','new_readRDS_calls=0'),('protein_comparison','NOT_EXECUTED','0'),('source_post','NOT_EXECUTED','stopped before hash'),('independent_101_484','NOT_EXECUTED','formal tables not collected'),('input_package_complete','NO','RETURN')]])
write('missing_delivery_evidence.csv',[dict(item=x,status='NOT_EVALUATED',reason='Stopped at writer permission gate; no table/source read') for x in ['two_snapshots_2seconds','source_post','original_exit_code','original_table_manifest','independent_crosswalk','19protein_layer_NA_zero_checks','original_value_probe_comparison','population_unit_marker_coverage','same_unit_availability']])
paths=[p for p in OUT.rglob('*') if p.is_file()]+list((ROOT/'scripts/atlas').glob('HUMAN_ADT_EXACT127_INPUT_01_delivery_recovery02_*v1.py'))+[ROOT/'reports/HUMAN-ADT-EXACT127-INPUT-01_delivery_recovery02_executor_evidence_v1.md']
assert len(paths)==len(set(paths))
items=[dict(path=str(p.resolve()),bytes=p.stat().st_size,sha256=h(p)) for p in sorted(paths)]
with (OUT/'manifest.json').open('x') as f:json.dump(dict(status='RETURN / SPECIFIC INPUT-IMPLEMENTATION CONFLICT',self_reference='manifest excluded; written last',artifacts=items),f,indent=2)
print(json.dumps(dict(artifacts=len(items),preserved=len(post),status='RETURN')))

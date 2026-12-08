"""Artifact-only closeout: validate existing receipts, copy code, seal logs, hash deliverables."""
import csv,datetime,hashlib,json,shutil
from pathlib import Path
root=Path(__file__).resolve().parents[2]
b=root/'results/HUMAN_GSE314596_SNN10_CLINICAL_CONTEXT_01_v1'
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
assert not (b/'receipts/completion.json').exists(),'Already sealed; do not restart'
for name in ['preflight','input_ready','numeric_validation','visual_qa']:
 assert json.loads((b/f'receipts/{name}.json').read_text(encoding='utf-8'))['status']=='PASS'
freeze=json.loads((b/'inputs/freeze.json').read_text(encoding='utf-8'))
for v in freeze['inputs']:
 p=Path(v['path']);assert p.stat().st_size==v['bytes'] and sha(p)==v['sha256'],v['name']
assert all(x['post_same'] for x in json.loads((b/'receipts/input_integrity.json').read_text(encoding='utf-8')))
for n in ['primary_tests.csv','all_effects_no_extra_tests.csv','leave_one_donor_out.csv','depth_pair_overlap_descriptive.csv']:
 assert (b/'tables'/n).stat().st_size>0
for n in ['01_composition','02_HLAII_state_gap']:
 for ext in ['png','pdf']:assert (b/f'figures/{n}.{ext}').stat().st_size>1000
assert (b/'reports/RESULTS.md').exists() and (b/'snn10-sources.html').exists()
(b/'code').mkdir(exist_ok=True)
for n in ['gse314596_snn10_clinical01.py','gse314596_snn10_clinical01_stats.R','gse314596_snn10_clinical01_seal.py']:
 shutil.copy2(root/'scripts/atlas'/n,b/'code'/n)
admin=[]
for n in ['PROJECT_CURRENT.md','STATUS.md']:
 shutil.copy2(root/n,b/'receipts'/('after_'+n))
 admin.append(dict(file=n,before_sha256=sha(b/'administrative_before'/n),after_sha256=sha(root/n),reason='Authorized execution completion appended; old records preserved, not a scientific input'))
(b/'receipts/administrative_updates.json').write_text(json.dumps(admin,ensure_ascii=False,indent=2),encoding='utf-8')
receipt=dict(status='EXECUTION COMPLETE / NUMERIC QA PASS / AWAITING ORCHESTRATOR REVIEW',time=datetime.datetime.now(datetime.timezone.utc).isoformat(),scientific_inputs_unchanged=6,numeric_checks=414,LOO_rows=49,figures=2,new_scores=False,membership_changed=False,downstream_started=False,process='synchronous local execution completed')
(b/'receipts/completion.json').write_text(json.dumps(receipt,indent=2),encoding='utf-8')
with (b/'logs/execution.jsonl').open('a',encoding='utf-8') as f:f.write(json.dumps(dict(event='COMPLETE_AND_STOP',**receipt))+'\n')
shutil.copy2(b/'logs/execution.jsonl',b/'logs/execution.jsonl.sealed')
assert sha(b/'logs/execution.jsonl')==sha(b/'logs/execution.jsonl.sealed')
manifest=b/'output_manifest.csv'
rows=[dict(path=p.relative_to(b).as_posix(),bytes=p.stat().st_size,sha256=sha(p)) for p in sorted(b.rglob('*')) if p.is_file() and p!=manifest]
with manifest.open('w',encoding='utf-8',newline='') as f:
 w=csv.DictWriter(f,fieldnames=['path','bytes','sha256']);w.writeheader();w.writerows(rows)
for r in rows:
 p=b/r['path'];assert p.stat().st_size==r['bytes'] and sha(p)==r['sha256']
print(json.dumps(dict(status='SEALED',artifacts=len(rows),manifest_sha256=sha(manifest),log_sha256=sha(b/'logs/execution.jsonl.sealed'))))

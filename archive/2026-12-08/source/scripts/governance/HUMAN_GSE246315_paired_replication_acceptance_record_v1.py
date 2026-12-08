"""Administrative acceptance record and integrity verification only; no statistical calculations."""
from pathlib import Path
import json,csv,hashlib
from datetime import datetime,timezone
root=Path(__file__).resolve().parents[2]
task='HUMAN-GSE246315-PATIENT-PAIRED-REPLICATION-01'
review=root/'results/HUMAN_GSE246315_PATIENT_PAIRED_REPLICATION_01_v1/controller_review_v1'
run=root/'results/HUMAN_GSE246315_PATIENT_PAIRED_REPLICATION_01_v1/run01'
def sha(p):
 with p.open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
manifest=root/f'results/tables/{task}_output_manifest_v1a.csv'
with manifest.open(encoding='utf-8-sig') as f:items=list(csv.DictReader(f))
for x in items:
 p=root/x['path'];assert p.stat().st_size==int(x['bytes']) and sha(p)==x['sha256']
inputs=json.loads((run/'input_post_v1a.json').read_text(encoding='utf-8'))
for x in inputs:assert sha(root/x['path'])==x['sha256']
assert sha(root/'STATUS.md')==sha(review/'STATUS.before.md')
report=root/f'reports/{task}_controller_acceptance_v1.md'
record=dict(at=datetime.now(timezone.utc).isoformat(),verdict='ACCEPT WITH LIMITATIONS / PARTIAL TRANSCRIPTIONAL REPLICATION SUPPORT / CLOSED',scope='Existing results and integrity only; no new model or statistical calculation',executor_manifest_records=len(items),executor_manifest_sha256=sha(manifest),frozen_inputs_unchanged=len(inputs),STATUS_unchanged=True,artifacts=[dict(path=p.relative_to(root).as_posix(),sha256=sha(p),bytes=p.stat().st_size) for p in [report,root/'PROJECT_CURRENT.md',Path(__file__)]],new_analysis_authorized=False,manuscript_files_modified=False)
with (review/'controller_acceptance_receipt.json').open('x',encoding='utf-8') as f:json.dump(record,f,ensure_ascii=False,indent=2)
print(json.dumps(record,ensure_ascii=False,indent=2))

from pathlib import Path
import hashlib,json,csv,shutil
R=Path(__file__).resolve().parents[2];N='HUMAN-GSE246315-PATIENT-PAIRED-REPLICATION-01';W=R/'results/HUMAN_GSE246315_PATIENT_PAIRED_REPLICATION_01_v1/run01'
def sha(p):
 with p.open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
assert json.loads((W/'preflight_hold_receipt.json').read_text(encoding='utf-8'))['real_DE_started'] is False
assert not (W/'preflight_output_manifest.csv').exists()
shutil.copy2(R/'PROJECT_CURRENT.md',W/'PROJECT_CURRENT.md.preflight_hold')
shutil.copy2(W/'execution.jsonl',W/'execution.preflight_hold.sealed.jsonl')
files=[p for p in W.rglob('*') if p.is_file()]+[R/f'reports/{N}_preflight_hold_v1.md',R/'scripts/atlas/HUMAN_GSE246315_paired_replication_v1.R',R/'scripts/atlas/HUMAN_GSE246315_paired_replication_control_v1.py',R/'scripts/atlas/HUMAN_GSE246315_paired_replication_subset_diagnostic_v1.R',R/'scripts/governance/HUMAN_GSE246315_paired_replication_preflight_hold_v1.py',Path(__file__).resolve()]
manifest=W/'preflight_output_manifest.csv'
with manifest.open('w',encoding='utf-8',newline='') as f:
 writer=csv.DictWriter(f,fieldnames=['path','bytes','sha256']);writer.writeheader()
 for p in files:writer.writerow(dict(path=p.relative_to(R).as_posix(),bytes=p.stat().st_size,sha256=sha(p)))
with manifest.open(encoding='utf-8') as f:
 rows=list(csv.DictReader(f))
assert all((R/x['path']).stat().st_size==int(x['bytes']) and sha(R/x['path'])==x['sha256'] for x in rows)
(W/'preflight_manifest_verification.json').write_text(json.dumps(dict(records=len(rows),PASS=True,manifest_sha256=sha(manifest),scope='PREFLIGHT HOLD evidence only; no patient-model results'),indent=2)+'\n',encoding='utf-8')
print('PREFLIGHT EVIDENCE SEALED',len(rows),sha(manifest))

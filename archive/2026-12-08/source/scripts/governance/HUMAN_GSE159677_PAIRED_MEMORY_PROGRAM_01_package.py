"""Seal completed artifacts and administrative updates; no scoring."""
import csv,hashlib,json
from datetime import datetime,timezone
from pathlib import Path
ROOT=Path(__file__).resolve().parents[2];P='HUMAN-GSE159677-PAIRED-MEMORY-PROGRAM-01_v1_';T=ROOT/'results/tables'
R=ROOT/'results/HUMAN_GSE159677_PAIRED_MEMORY_PROGRAM_01_v1/run01'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
assert json.loads((R/'second_implementation_QA.json').read_text())['status']=='PASS'
with (T/(P+'input_integrity.csv')).open(encoding='utf-8-sig') as f: ins=list(csv.DictReader(f))
assert all(sha(ROOT/x['path'])==x['sha256'] for x in ins)
admin=[dict(path=n,pre_sha256=sha(R/(n+'.before')),post_sha256=sha(ROOT/n),change='authorized administrative append; old bytes preserved') for n in ['PROJECT_CURRENT.md','STATUS.md']]
(R/'administrative_update_receipt.json').write_text(json.dumps(admin,indent=2),encoding='utf-8')
with (R/'execution.jsonl').open('a',encoding='utf-8') as f:f.write(json.dumps(dict(time=datetime.now(timezone.utc).isoformat(),action='package_closeout',scientific_inputs_unchanged=True,new_analysis_started=False))+'\n')
(R/'execution.jsonl.sealed').write_bytes((R/'execution.jsonl').read_bytes())
files=list(T.glob(P+'*.csv'))+list(R.iterdir())+list((ROOT/'scripts/governance').glob('HUMAN_GSE159677_PAIRED_MEMORY_PROGRAM_01*.py'))
files += [ROOT/'reports/HUMAN-GSE159677-PAIRED-MEMORY-PROGRAM-01_completion_v1.md',ROOT/'reports/tasks/HUMAN-GSE159677-PAIRED-MEMORY-PROGRAM-01_executor_task_v1.md']
files=[p for p in sorted(set(files)) if p.is_file() and p.name!=P+'output_manifest.csv']
rows=[dict(path=p.relative_to(ROOT).as_posix(),bytes=p.stat().st_size,sha256=sha(p)) for p in files]
with (T/(P+'output_manifest.csv')).open('w',encoding='utf-8-sig',newline='') as f:
    w=csv.DictWriter(f,fieldnames=['path','bytes','sha256']);w.writeheader();w.writerows(rows)
assert all(sha(ROOT/x['path'])==x['sha256'] for x in rows)
print(json.dumps(dict(manifest_entries=len(rows),hashes_verified=True,scientific_inputs_preserved=len(ins),log_sealed=True)))

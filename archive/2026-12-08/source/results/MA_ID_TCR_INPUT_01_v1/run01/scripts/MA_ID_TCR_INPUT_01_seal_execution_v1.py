"""Seal completed technical evidence; no analysis or frozen-input mutation."""
import csv, hashlib, json, shutil
from pathlib import Path
from datetime import datetime, timezone

ROOT = Path(__file__).resolve().parents[2]
RUN = ROOT / 'results/MA_ID_TCR_INPUT_01_v1/run01'
def sha(p):
    h = hashlib.sha256()
    with p.open('rb') as f:
        for b in iter(lambda: f.read(1048576), b''): h.update(b)
    return h.hexdigest()
def rows(p):
    with p.open(encoding='utf-8-sig', newline='') as f: return list(csv.DictReader(f))

assert not (RUN/'execution_seal.json').exists()
for name in ['qc_checks.csv','independent_qc.csv']:
    rr=rows(RUN/name)
    assert rr and all(r.get('passed',r.get('pass','')).lower()=='true' for r in rr), name
for r in rows(RUN/'input_pre_post.csv'):
    p=Path(r['path'])
    assert sha(p)==r['post_sha256'] and p.stat().st_size==int(r['post_bytes']), str(p)
snap=RUN/'scripts'; snap.mkdir(exist_ok=False)
scripts=[ROOT/'scripts/governance'/n for n in ['MA_ID_TCR_INPUT_01_executor_v1.py','MA_ID_TCR_INPUT_01_finish_v1.py','MA_ID_TCR_INPUT_01_QA_v1.py','MA_ID_TCR_INPUT_01_seal_execution_v1.py']]
for p in scripts: shutil.copyfile(p,snap/p.name)
utc=datetime.now(timezone.utc).isoformat()
with (RUN/'active.log').open('a',encoding='utf-8') as f:
    f.write(f'{utc} M4 complete; INPUT PARTIAL / MAPPING UNRESOLVED; EXECUTION COMPLETE / AWAITING CONTROLLER REVIEW; no downstream analysis\n')
shutil.copyfile(RUN/'active.log',RUN/'sealed.log')
report=ROOT/'reports/MA-ID-TCR-INPUT-01_executor_evidence_v1.md'
payload=ROOT/'data/raw/MA_ID_TCR_INPUT_01/figshare_21900735_v2/contig_annotations.zip'
files=sorted(p for p in RUN.rglob('*') if p.is_file())+scripts+[report,payload]
records=[dict(path=str(p.resolve()),bytes=p.stat().st_size,sha256=sha(p)) for p in files]
manifest=RUN/'output_manifest.csv'
with manifest.open('x',encoding='utf-8',newline='') as f:
    w=csv.DictWriter(f,fieldnames=['path','bytes','sha256']);w.writeheader();w.writerows(records)
seal=dict(task_id='MA-ID-TCR-INPUT-01',utc=utc,executor_status='INPUT PARTIAL / MAPPING UNRESOLVED',completion='EXECUTION COMPLETE / AWAITING CONTROLLER REVIEW',manifest_path=str(manifest),manifest_bytes=manifest.stat().st_size,manifest_sha256=sha(manifest),manifest_records=len(records),scientific_acceptance=False,downstream_started=False)
with (RUN/'execution_seal.json').open('x',encoding='utf-8') as f: json.dump(seal,f,ensure_ascii=False,indent=2)
for r in records: assert sha(Path(r['path']))==r['sha256']
print(json.dumps(seal,ensure_ascii=False))

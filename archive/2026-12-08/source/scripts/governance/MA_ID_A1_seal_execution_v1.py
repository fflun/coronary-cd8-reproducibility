"""Seal the completed metadata evidence package; no downstream computation."""
from pathlib import Path
import csv,json,hashlib
from datetime import datetime,timezone
R=Path(__file__).resolve().parents[2];O=R/'results/MA_ID_A1_v1/run01';T=O/'tables'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
for row in json.loads((T/'input_pre_snapshot.json').read_text(encoding='utf-8')):
    assert sha(R/row['path'])==row['pre_sha256']
with (T/'source_manifest.csv').open(encoding='utf-8-sig',newline='') as f:
    for row in csv.DictReader(f):
        if row['path']:
            p=Path(row['path']);p=p if p.is_absolute() else R/p
            assert p.stat().st_size==int(row['bytes']) and sha(p)==row['sha256'],str(p)
with (T/'qc_checks.csv').open(encoding='utf-8-sig',newline='') as f:qc=list(csv.DictReader(f))
assert not [x for x in qc if x['status']=='FAIL']
log=O/'logs/active.log'
with log.open('a',encoding='utf-8') as f:
    f.write(datetime.now(timezone.utc).isoformat()+' METHODS_REVIEW_AND_SYNTHESIS COMPLETE; QC14PASS_3WARN; scope numeric_reads=FALSE; supplementary filename-only check found no standalone local contig/vdj/clonotype paths\n')
    f.write(datetime.now(timezone.utc).isoformat()+' EXECUTION COMPLETE / AWAITING CONTROLLER REVIEW; B NOT STARTED; STOP\n')
sealed=O/'logs/sealed.log';assert not sealed.exists();sealed.write_bytes(log.read_bytes())
paths=sorted(p for p in O.rglob('*') if p.is_file())
paths += [R/'reports/MA-ID-A1_executor_evidence_v1.md',R/'reports/tasks/MA-ID-A1_execution_authorization_v1.md',R/'reports/tasks/MA-ID-A1_executor_task_v1.md',R/'results/tables/MA-ID-A1_task_freeze_v1.json']
paths += [R/'scripts/governance'/n for n in ['MA_ID_A1_collect_v1.py','MA_ID_A1_inspect_sources_v1.py','MA_ID_A1_finish_v1.py','MA_ID_A1_seal_execution_v1.py']]
manifest=[]
for p in paths:
    n='NA'
    if p.suffix=='.csv':
        with p.open(encoding='utf-8-sig',newline='') as f:n=sum(1 for _ in csv.DictReader(f))
    manifest.append(dict(path=str(p.relative_to(R)).replace('\\','/'),bytes=p.stat().st_size,sha256=sha(p),rows=n))
out=T/'output_manifest.csv';assert not out.exists()
with out.open('w',encoding='utf-8-sig',newline='') as f:
    w=csv.DictWriter(f,fieldnames=['path','bytes','sha256','rows']);w.writeheader();w.writerows(manifest)
seal=dict(task='MA-ID-A1',run='run01',status='EXECUTION COMPLETE / AWAITING CONTROLLER REVIEW',
    proposed_route='B_DESIGN_CONDITIONAL_ON_EXACT_INPUT_PERMISSION',manifest_sha256=sha(out),artifact_count=len(manifest),
    log_sha256=sha(log),sealed_log_sha256=sha(sealed),source_inputs_unchanged=22,downstream_started=False)
(O/'execution_seal.json').write_text(json.dumps(seal,ensure_ascii=False,indent=2)+'\n',encoding='utf-8')
for x in manifest:assert sha(R/x['path'])==x['sha256'] and (R/x['path']).stat().st_size==x['bytes']
print(json.dumps(seal,ensure_ascii=False))

"""Final design integrity check and administrative receipt. No scientific analysis."""
from pathlib import Path
import csv, hashlib, json
from datetime import datetime, timezone

R=Path(__file__).resolve().parents[2]
N='HUMAN-GSE246315-PATIENT-PAIRED-REPLICATION-01'
T=R/'results/tables'
D=R/'results/HUMAN_GSE246315_PATIENT_PAIRED_REPLICATION_01_v1/design'
def h(p):
    x=hashlib.sha256()
    with p.open('rb') as f:
        for b in iter(lambda:f.read(8*1024*1024),b''): x.update(b)
    return x.hexdigest()
def read(p):
    with p.open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def put(p,ob):
    if p.exists():raise FileExistsError(p)
    p.write_text(json.dumps(ob,ensure_ascii=False,indent=2)+'\n',encoding='utf-8')
assert not (D/'delivery_receipt.json').exists(),'Already delivered; inspect, do not repeat'
freeze=T/f'{N}_design_freeze_v1.json'
f=json.loads(freeze.read_text(encoding='utf-8'))
checks=[]
def ck(name,ok):
    checks.append(dict(check=name,PASS=bool(ok)))
    assert ok,name
for r in f['control_artifacts']+read(T/f'{N}_design_inputs_v1.csv'):
    p=R/r['path'];ck(r['path'],p.is_file() and p.stat().st_size==int(r['bytes']) and h(p)==r['sha256'])
book=R/f'reports/tasks/{N}_executor_task_v1.md'
s=book.read_text(encoding='utf-8')
for token in ['1578','636','1550','605','1520','1471','624','12 fits','n=853','~patient_unit + candidate_status','NOT STARTED','不重新','低表达','LOO']:
    ck('book_required:'+token,token in s)
ck('taskbook_hash_matches',h(book)==f['taskbook_sha256'])
ck('new_run_not_created',not (D.parent/'run01').exists())
ck('STATUS_preserved',h(R/'STATUS.md')==h(D/'STATUS.md.before'))
ck('current_state_matches',f['taskbook_sha256'] in (R/'PROJECT_CURRENT.md').read_text(encoding='utf-8') and N in (R/'PROJECT_CURRENT.md').read_text(encoding='utf-8'))
oldmanifest=T/'HUMAN-GSE246315-FROZEN-RULE-TRANSFER-01_output_manifest_v1.csv'
ck('parent_manifest_unchanged',h(oldmanifest)=='3b783da00102396913b5796c0a2da450c4ae674b339bc18bcf86183d0f576114')
date=datetime.now(timezone.utc).isoformat()
put(D/'delivery_receipt.json',dict(at=date,task=N,status='DESIGN FROZEN / NOT STARTED',checks=checks,taskbook_sha256=h(book),design_freeze_sha256=h(freeze),administrative_change={'PROJECT_CURRENT_before':h(D/'PROJECT_CURRENT.md.before'),'PROJECT_CURRENT_after':h(R/'PROJECT_CURRENT.md'),'STATUS_unchanged':True},science_executed=False))
log=R/f'logs/{N}_design.log'
assert not log.exists()
log.write_text('\n'.join([f'{date} DESIGN DELIVERY',f'task={N}',f'taskbook_sha256={h(book)}',f'design_freeze_sha256={h(freeze)}',f'checks={len(checks)} all PASS','readiness accepted; 142 prior outputs verified in review; no expression recomputation','status=DESIGN FROZEN / NOT STARTED / EXECUTION NOT AUTHORIZED','DE=NOT_RUN; SSH=NOT_RUN; candidate_rescoring=NOT_RUN','PROJECT_CURRENT updated; STATUS and prior package preserved'])+'\n',encoding='utf-8')
files=[book,R/f'reports/{N}_readiness_acceptance_and_design_v1.md',*sorted(T.glob(f'{N}_*')),D/'review_receipt.json',D/'delivery_receipt.json',D/'sources_receipt.json',D/'PROJECT_CURRENT.md.before',D/'STATUS.md.before',log,R/'scripts/governance/HUMAN_GSE246315_paired_replication_design_v1.py',Path(__file__).resolve()]
manifest=T/f'{N}_design_output_manifest_v1.csv'
assert not manifest.exists()
with manifest.open('w',encoding='utf-8',newline='') as out:
    w=csv.DictWriter(out,fieldnames=['path','bytes','sha256']);w.writeheader()
    for p in dict.fromkeys(files):w.writerow(dict(path=p.relative_to(R).as_posix(),bytes=p.stat().st_size,sha256=h(p)))
ck('delivery_manifest_verified',all((R/r['path']).stat().st_size==int(r['bytes']) and h(R/r['path'])==r['sha256'] for r in read(manifest)))
print(json.dumps(dict(checks=len(checks),all_pass=True,taskbook_sha256=h(book),manifest_sha256=h(manifest),records=len(read(manifest)),status='DESIGN FROZEN / NOT STARTED'),ensure_ascii=False))

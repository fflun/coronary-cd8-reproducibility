"""Freeze, then run two isolated local R workers. No network and no background fit."""
from pathlib import Path
import csv,json,hashlib,subprocess,os,datetime,concurrent.futures,sys
ROOT=Path(__file__).resolve().parents[2]
OUT=ROOT/'results/HUMAN_FIXED19_INDEPENDENT_ANCHOR_RESOURCE_FIT_01_v1/bashore_context'
R='C:/Program Files/R/R-4.6.1/bin/Rscript.exe'
SCRIPT=ROOT/'scripts/governance/fixed19_bashore_context.R'
TASK=ROOT/'reports/tasks/HUMAN-GSE253902-FIXED19-PROTEIN-CONTEXT-01_executor_task_v1.md'
def sha(p):
 h=hashlib.sha256()
 with p.open('rb') as f:
  for chunk in iter(lambda:f.read(8*1024*1024),b''):h.update(chunk)
 return h.hexdigest()
def rows(p):
 with p.open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def dump(p,x):p.write_text(json.dumps(x,indent=2,ensure_ascii=False),encoding='utf-8')
OUT.mkdir(parents=True,exist_ok=True)
assert json.loads((OUT/'preflight.json').read_text())['all_pass']
assert not (OUT/'completion_receipt.json').exists(),'Existing complete run must not restart'
mapping=ROOT/'results/HUMAN_GSE253902_TPEX_ORTHOGONAL_INPUT_FEASIBILITY_01_v1/sample_mapping.json'
samples=json.loads(mapping.read_text(encoding='utf-8-sig'))
expected={str((ROOT/r['path']).resolve()):r['sha256'] for r in rows(ROOT/'results/tables/HUMAN-GSE253902-TPEX-ORTHOGONAL-INPUT-FEASIBILITY-01_input_manifest_v1.csv')}
expected.update({str((ROOT/r['path']).resolve()):r['sha256'] for r in rows(ROOT/'results/tables/HUMAN-GSE253902-RNA-ADT-COMPETING-PHENOTYPE-01_output_manifest_v1a.csv')})
inputs=[TASK,SCRIPT,Path(__file__),mapping,ROOT/'STATUS.md']
for s in samples:
 inputs += [ROOT/'results/HUMAN_GSE253902_TPEX_ORTHOGONAL_INPUT_FEASIBILITY_01_v1/input'/u.rsplit('/',1)[1] for u in s['urls']]
 inputs += [ROOT/'results/HUMAN_GSE253902_RNA_ADT_COMPETING_PHENOTYPE_01_v1/run01/resume01/patients'/s['patient']/'cell_RNA_ADT_evidence.csv.gz']
pre=[]
for p in inputs:
 h=sha(p);e=expected.get(str(p.resolve()))
 assert e is None or h==e,(p,'canonical hash mismatch')
 pre.append(dict(path=str(p),bytes=p.stat().st_size,sha256=h,canonical_expected=e))
dump(OUT/'freeze_record.json',dict(time_utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),taskbook_sha256=sha(TASK),script_sha256=sha(SCRIPT),inputs=pre,workers=2,threads_per_worker=1,memory_budget_GiB=8,endpoint_values_seen_before_freeze=False))
env=dict(os.environ,OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1')
def run(i):
 p=OUT/f'worker_{i}';start=datetime.datetime.now(datetime.timezone.utc).isoformat()
 with p.with_suffix('.stdout').open('w',encoding='utf-8') as so,p.with_suffix('.stderr').open('w',encoding='utf-8') as se:
  x=subprocess.run([R,str(SCRIPT),'patient',str(i)],cwd=ROOT,env=env,stdout=so,stderr=se)
 return dict(patient=samples[i-1]['patient'],start_utc=start,end_utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),exit_code=x.returncode)
with concurrent.futures.ThreadPoolExecutor(max_workers=2) as pool:
 receipts=list(pool.map(run,range(1,7)))
dump(OUT/'worker_receipts.json',receipts)
if any(x['exit_code'] for x in receipts):
 print(json.dumps(receipts));sys.exit(1)
with (OUT/'aggregate.stdout').open('w') as so,(OUT/'aggregate.stderr').open('w') as se:
 result=subprocess.run([R,str(SCRIPT),'aggregate'],cwd=ROOT,env=env,stdout=so,stderr=se)
post=[dict(**r,sha256_post=sha(Path(r['path'])),unchanged=r['sha256']==sha(Path(r['path']))) for r in pre]
dump(OUT/'input_post_integrity.json',post)
assert result.returncode==0 and all(r['unchanged'] for r in post)
print((OUT/'completion_receipt.json').read_text())

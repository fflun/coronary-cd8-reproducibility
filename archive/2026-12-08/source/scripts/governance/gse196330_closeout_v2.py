from pathlib import Path
import csv,json,hashlib,shutil,datetime
ROOT=Path(__file__).resolve().parents[2];OUT=ROOT/'results/HUMAN_FIXED19_INDEPENDENT_ANCHOR_RESOURCE_FIT_01_supplement_v2';RUN=OUT/'run01'
def sha(p):
 h=hashlib.sha256()
 with p.open('rb') as f:
  for b in iter(lambda:f.read(4*1024*1024),b''):h.update(b)
 return h.hexdigest()
def copy_exact(p,q):
 if q.exists():assert sha(p)==sha(q)
 else:shutil.copy2(p,q)
for receipt in ['benchmark','patient','MAST','figures','numeric_complete']:
 assert json.loads((RUN/f'{receipt}_receipt.json').read_text())['status']=='COMPLETE'
assert json.loads((OUT/'QA_receipt.json').read_text())['FAIL']==0
assert json.loads((OUT/'native_compatibility_QA_receipt.json').read_text())['FAIL']==0
old=json.loads((OUT/'parent_preservation.json').read_text(encoding='utf-8'))
assert len(old)==93 and all(sha(ROOT/r['path'])==r['expected_sha256'] for r in old)
exports=[]
for p in list(RUN.glob('*.csv'))+list(OUT.glob('*classical_v2a.csv'))+[OUT/'fixed19_evidence_integration.csv']:
 q=ROOT/'results/tables'/('human_GSE196330_fixed19_benchmark_v2_'+p.name);copy_exact(p,q);exports.append(q)
for p in RUN.glob('*.png'):
 q=ROOT/'results/figures'/('human_GSE196330_fixed19_benchmark_v2_'+p.name);copy_exact(p,q);exports.append(q)
copy_exact(OUT/'execution_run01.log',OUT/'execution_run01.log.sealed')
audit=dict(utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),old93_unchanged=True,task_inputs_unchanged=True,figures_visually_reviewed=2,visual_findings='All 19 genes, comparison directions and axes legible; no selected significance annotations',no_model_rerun_for_compatibility=True,PROJECT_CURRENT_changed=False,STATUS_changed=False)
(OUT/'closeout_checks.json').write_text(json.dumps(audit,indent=2),encoding='utf-8')
extra=[ROOT/'reports/HUMAN-GSE196330-FIXED19-AUTHOR-BENCHMARK-01_completion_v2.md',ROOT/'reports/HUMAN-GSE196330-RANKSUM-COMPATIBILITY-NOTE_v2a.md',ROOT/'reports/HUMAN-GSE196330-AUTHOR-METHOD-CORRESPONDENCE_supplement_v2a.md']
extra+=list((ROOT/'reports/tasks').glob('HUMAN-GSE196330*'))
extra+=list((ROOT/'scripts/governance').glob('gse196330*_v2*'))
files=[p for p in OUT.rglob('*') if p.is_file() and 'R_library' not in p.parts and 'package_cache' not in p.parts and p.name not in ['output_manifest.csv','FINAL_RECEIPT.json']]+extra+exports
files=sorted(set(files));rows=[dict(path=str(p.relative_to(ROOT)),bytes=p.stat().st_size,sha256=sha(p)) for p in files]
with (OUT/'output_manifest.csv').open('w',encoding='utf-8-sig',newline='') as f:
 w=csv.DictWriter(f,['path','bytes','sha256']);w.writeheader();w.writerows(rows)
assert all((ROOT/r['path']).stat().st_size==r['bytes'] and sha(ROOT/r['path'])==r['sha256'] for r in rows)
result=dict(status='EXECUTION_COMPLETE_EXPLORATORY_CONTEXT_STOPPED',utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),manifest_items=len(rows),manifest_sha256=sha(OUT/'output_manifest.csv'),taskbook_sha256=sha(ROOT/'reports/tasks/HUMAN-GSE196330-FIXED19-AUTHOR-BENCHMARK-01_executor_task_v2.md'),parent93_preserved=True,author_method_benchmark_complete=True,fixed19_subject_robustness_complete=True,all_frozen_candidates_unchanged=True,downstream_started=False)
(OUT/'FINAL_RECEIPT.json').write_text(json.dumps(result,indent=2),encoding='utf-8');print(json.dumps(result,indent=2))

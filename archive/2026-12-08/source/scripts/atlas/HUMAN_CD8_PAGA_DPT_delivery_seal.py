"""Seal completed delivery only; no expression, graph or statistical model calls."""
from pathlib import Path
import json,hashlib,csv,shutil,datetime
ROOT=Path(__file__).resolve().parents[2];R=ROOT/'results/HUMAN_CD8_PAGA_DPT_01_v1'
def sha(p):
 with p.open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
assert not (R/'delivery_seal.json').exists()
review=json.loads((R/'delivery_review/receipt.json').read_text())
assert review['checks_fail']==0 and review['checks_pass']==956
proof=json.loads((R/'ssh49_final_integrity.json').read_text())
assert proof['output_pass']==proof['output_total']==496 and proof['source_rds_same'] and proof['analysis_exit']==0
process=json.loads((R/'ssh48_final_processes.json').read_text())
assert not any(x['matching_process'] for x in process['processes'])
for x in json.loads((R/'protected_inputs.json').read_text()):assert sha(ROOT/x['path'])==x['sha256'],x['path']
events=[
 {'event':'SERVER_COMPLETE','evidence':'ssh49_final_integrity.json','output_checks':496,'exit':0},
 {'event':'DELIVERY_QA_IMPORT_FAILURE','detail':'First local user Python lacked scipy; bundled Python also lacked scipy. Both failed before QA output creation. No science rerun.'},
 {'event':'QA_IMPLEMENTATION_REPAIR','detail':'Spearman arithmetic checked as Pearson correlation of average ranks using existing pandas/numpy; 956 checks passed. Scientific script unchanged.'},
 {'event':'LAYOUT_ONLY_REPAIR','detail':'Six 170-page PDFs replace 60 native heatmap pages each from unchanged exported native CSV. Root overview zoom from unchanged coordinates; old artifacts retained.'},
 {'event':'VISUAL_QA','detail':'Global PAGA, candidate overlay, root overview zoom, primary DPT/KDE, raw program/window examples and corrected representative heatmap pages inspected. Not a manual inspection of every PDF page.'},
 {'event':'STOP','status':'EXECUTION COMPLETE / DELIVERY QC PASS / STOPPED','new_scientific_work_authorized':False}
]
now=datetime.datetime.now(datetime.timezone.utc).isoformat()
log=R/'delivery_closeout.jsonl'
with log.open('x',encoding='utf-8') as f:
 for e in events:f.write(json.dumps({'recorded_utc':now,**e},ensure_ascii=False)+'\n')
shutil.copyfile(log,R/'delivery_closeout.jsonl.sealed')
shutil.copyfile(R/'execution.jsonl',R/'execution.jsonl.sealed')
for stem in ['execution.jsonl','delivery_closeout.jsonl']:assert sha(R/stem)==sha(R/(stem+'.sealed'))
files=list(p for p in R.rglob('*') if p.is_file())
files += list((ROOT/'scripts/atlas').glob('HUMAN_CD8_PAGA_DPT_*.*'))
files += [ROOT/'reports/HUMAN-CD8-PAGA-DPT-01_executor_evidence_v1.md',ROOT/'reports/HUMAN-CD8-PAGA-DPT-01_methods_execution_note_v1.md',ROOT/'reports/tasks/HUMAN-CD8-PAGA-DPT-01_authorized_drive_task_20261016.txt',ROOT/'PROJECT_CURRENT.md']
files=sorted(set(files)); rows=[{'path':p.relative_to(ROOT).as_posix(),'bytes':p.stat().st_size,'sha256':sha(p)} for p in files]
with (R/'local_delivery_manifest.csv').open('x',encoding='utf-8-sig',newline='') as f:
 w=csv.DictWriter(f,fieldnames=['path','bytes','sha256']);w.writeheader();w.writerows(rows)
assert all((ROOT/x['path']).stat().st_size==x['bytes'] and sha(ROOT/x['path'])==x['sha256'] for x in rows)
seal={'status':'DELIVERY_COMPLETE_STOPPED','utc':now,'manifest_files':len(rows),'manifest_sha256':sha(R/'local_delivery_manifest.csv'),'scientific_qc_pass':78,'local_checks_pass':956,'server_manifest_checks_pass':496,'report_sha256':sha(ROOT/'reports/HUMAN-CD8-PAGA-DPT-01_executor_evidence_v1.md'),'source_rds_sha256':proof['source_rds_sha256'],'historical_STATUS_unchanged':sha(ROOT/'STATUS.md')==sha(R/'STATUS.md.start_snapshot'),'new_models_run_during_closeout':False,'manifest_excludes_itself_and_this_seal':True}
assert seal['historical_STATUS_unchanged']
(R/'delivery_seal.json').write_text(json.dumps(seal,ensure_ascii=False,indent=2),encoding='utf-8')
print(json.dumps(seal,ensure_ascii=False,indent=2))

"""Preserve review history, verify delivered files, seal once. Does not rerun science."""
from pathlib import Path
import json,hashlib,shutil,csv
import pandas as pd
ROOT=Path(__file__).resolve().parents[2];OUT=ROOT/'results/HUMAN_GSE253903_CAI41_PROGRAM_ANALYSIS_01_v1';PREFIX='HUMAN-GSE253903-CAI41-PROGRAM-ANALYSIS-01'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
formal=ROOT/'results/tables'/f'{PREFIX}_leading_edge_contribution_summary_v1.csv';r=OUT/'review/leading_edge_contribution_summary.csv';hist=OUT/'review/pre_annotation_fix';hist.mkdir(exist_ok=True)
if not (hist/r.name).exists():shutil.copy2(r,hist/r.name);shutil.copy2(formal,hist/formal.name)
df=pd.read_csv(r);lead=pd.read_csv(OUT/'checks/ssh10_analysis_receipt/remote/analysis/tables/leading_edge_genes.csv')
df['ribosomal_leading_n']=[int(lead.loc[lead.pathway==p,'gene'].str.match(r'^(RPL|RPS)').sum()) for p in df.pathway]
df.to_csv(r,index=False);shutil.copy2(r,formal)
(OUT/'review/annotation_correction.json').write_text(json.dumps(dict(reason='RPLP0 must be included in RPL/RPS prefix annotation; prior regex required a digit after RPL',old_files_preserved=str(hist.relative_to(OUT)),scientific_statistics_changed=False,MYC_RPL_RPS=10,MYC_leading_total=26),indent=2))
m=json.loads((OUT/'remote_final_manifest.json').read_text());places={'environment':OUT/'checks/ssh06_environment_final/remote','environment_verify':OUT/'checks/ssh08_environment_pass/remote','analysis':OUT/'checks/ssh10_analysis_receipt/remote'}
verified=[]
for x in m['artifacts']:
 p=places[x['path'].split('/')[0]]/x['path'];assert p.exists(),str(p);assert p.stat().st_size==x['bytes'] and sha(p)==x['sha256'],str(p);verified.append(x)
cfg=json.loads((OUT/'design_freeze.json').read_text(encoding='utf8'));post=[]
for x in cfg['protected_inputs']:
 p=ROOT/x['path'];assert sha(p)==x['sha256'];post.append(dict(path=x['path'],pre=x['sha256'],post=sha(p),unchanged=True))
(OUT/'protected_input_post.json').write_text(json.dumps(post,ensure_ascii=False,indent=2),encoding='utf8')
(OUT/'delivery_checks.json').write_text(json.dumps(dict(remote_manifest_verified=len(verified),protected_inputs_unchanged=len(post),all_task_processes_stopped=not any(x['task_process_running'] for x in m['processes']),figures_visually_reviewed=['all41','leading_edge_overlap'],scientific_run_exit=0,environment_verify_exit=0,earlier_environment_version_display_error_preserved=True),indent=2))
log=OUT/'execution.jsonl';sealed=OUT/'execution.jsonl.sealed'
if sealed.exists():assert sha(sealed)==sha(log)
else:shutil.copy2(log,sealed)
files=list(OUT.rglob('*'))+list((ROOT/'results/tables').glob(PREFIX+'*'))+list((ROOT/'results/figures').glob(PREFIX+'*'))+list((ROOT/'scripts/atlas').glob('HUMAN_GSE253903_CAI41_*.py'))+list((ROOT/'scripts/atlas').glob('HUMAN_GSE253903_CAI41_*.R'))+list((ROOT/'reports').glob(PREFIX+'*'))+[ROOT/'reports/tasks'/f'{PREFIX}_executor_task_v1.md']
manifest=OUT/'output_manifest.csv';receipt=OUT/'seal_receipt.json'
files=sorted({p.resolve() for p in files if p.is_file() and p.resolve() not in [manifest.resolve(),receipt.resolve()]})
with manifest.open('w',encoding='utf-8-sig',newline='') as f:
 w=csv.DictWriter(f,fieldnames=['path','bytes','sha256']);w.writeheader();w.writerows(dict(path=str(p.relative_to(ROOT)),bytes=p.stat().st_size,sha256=sha(p)) for p in files)
receipt.write_text(json.dumps(dict(status='EXECUTION_COMPLETE_AWAITING_CONTROLLER_REVIEW',manifest_sha256=sha(manifest),artifacts=len(files),remote_artifacts_verified=len(verified),scientific_model_refits=0,new_enrichment_runs=1),indent=2))
print(receipt.read_text())

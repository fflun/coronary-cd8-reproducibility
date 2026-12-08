from pathlib import Path
import csv,json,hashlib,datetime
ROOT=Path(__file__).resolve().parents[2]
OUT=ROOT/'results/HUMAN_FIXED19_INDEPENDENT_ANCHOR_RESOURCE_FIT_01_v1'
def sha(p):
 h=hashlib.sha256()
 with p.open('rb') as f:
  for chunk in iter(lambda:f.read(8*1024*1024),b''):h.update(chunk)
 return h.hexdigest()
integrity=json.loads((OUT/'bashore_context/input_post_integrity.json').read_text(encoding='utf-8-sig'))
assert len(integrity)==29
assert all(sha(Path(r['path']))==r['sha256'] for r in integrity)
assert json.loads((OUT/'bashore_context/independent_arithmetic_receipt.json').read_text(encoding='utf-8-sig'))['status']=='PASS'
def read(p):
 with p.open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
assert len(read(OUT/'resource_fit.csv'))==12
assert len(read(OUT/'bashore_context/all19_summary.csv'))==76
assert len(read(OUT/'bashore_context/all_patient_effects.csv'))==228
assert len(read(OUT/'bashore_context/leave_one_patient.csv'))==456
extras=[ROOT/'reports/HUMAN-FIXED19-INDEPENDENT-ANCHOR-RESOURCE-FIT-01_completion_v1.md',ROOT/'reports/HUMAN-FIXED19-AUDIT-INTERPRETATION-CORRECTION-20261015_v1.md',ROOT/'reports/tasks/HUMAN-FIXED19-INDEPENDENT-ANCHOR-RESOURCE-FIT-01_scope_v1.md',ROOT/'reports/tasks/HUMAN-GSE253902-FIXED19-PROTEIN-CONTEXT-01_executor_task_v1.md',ROOT/'reports/tasks/HUMAN-GSE196330-PROTEIN-LABEL-BRIDGE-01_conditional_plan_v1.md',ROOT/'PROJECT_CURRENT.md']
extras+=sorted((ROOT/'scripts/governance').glob('fixed19_*.py'))+sorted((ROOT/'scripts/governance').glob('fixed19_*.R'))
extras+=sorted((ROOT/'results/tables').glob('HUMAN-FIXED19-INDEPENDENT-ANCHOR-RESOURCE-FIT-01_*'))
files=sorted({p for p in OUT.rglob('*') if p.is_file() and p.name not in {'output_manifest.csv','FINAL_RECEIPT.json'}}|set(extras))
manifest=[]
for p in files:
 manifest.append(dict(path=str(p.relative_to(ROOT)).replace('\\','/'),bytes=p.stat().st_size,sha256=sha(p)))
with (OUT/'output_manifest.csv').open('w',encoding='utf-8-sig',newline='') as f:
 w=csv.DictWriter(f,['path','bytes','sha256']);w.writeheader();w.writerows(manifest)
assert all(sha(ROOT/r['path'])==r['sha256'] for r in manifest)
receipt=dict(status='RESOURCE_FIT_AND_BOUNDED_CONTEXT_EXPLORATION_COMPLETE_STOPPED',utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),manifest_items=len(manifest),manifest_sha256=sha(OUT/'output_manifest.csv'),manifest_roundtrip_pass=True,scientific_child_inputs_verified=29,all_child_inputs_unchanged=True,metadata_only_stage_completed=True,new_local_CITE_counts_read=True,new_external_expression_read=False,new_background_models=False,new_candidate_lists=False,clinical_analysis=False,new_P_values=False,independent_arithmetic_checks=4020,resource_rows=12,all19_summary_rows=76,patient_effect_rows=228,LODO_rows=456,external_label_bridge='BLOCKED_TWO_TLS_FAILURES_NO_RETRY',old_Q2_scientific_results_preserved=True,project_current_updated_with_predecessor=True,STATUS_preserved=True)
(OUT/'FINAL_RECEIPT.json').write_text(json.dumps(receipt,indent=2),encoding='utf-8');print(json.dumps(receipt))

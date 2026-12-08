"""Administrative acceptance freeze only; no scientific calculations."""
from pathlib import Path
import json,hashlib,datetime
R=Path(__file__).resolve().parents[2]
P=R/'results/HUMAN_REFERENCE18_ADT_COVERAGE_01_v1/run01'
O=P.parent/'controller_review_v1'
def sha(p):
    with p.open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def js(p):return json.loads(p.read_text(encoding='utf-8-sig'))
required=js(P/'required_artifact_manifest.json');m=js(P/'output_manifest_v2.json')
assert len(required)==19 and len({r['path'] for r in required})==19
md={r['path']:r for r in m['files']}
assert len(md)==21 and set(md)=={p.name for p in P.iterdir() if p.is_file()}-{'output_manifest_v2.json'}
for r in required:assert r['path'] in md and r['sha256']==md[r['path']]['sha256']
for n,r in md.items():assert sha(P/n)==r['sha256'] and (P/n).stat().st_size==r['bytes']
for mf,key in [('output_manifest.json','script'),('output_manifest_v2.json','closeout_script')]:
    x=js(P/mf);assert sha(Path(x[key]))==x[key+'_sha256']
assert js(P/'actual_execution_exit.json')['exit_code']==0
checks=js(O/'controller_checks_v1.json');assert checks['all_pass']
assert checks['status_before_controller_update_sha256']=='8e060149962f1f270363d0a699ca30ea9ed972803e1efa1f66b3637e3862c104'
for r in js(P/'input_pre.json')['inputs']:
    if Path(r['path'])!=R/'STATUS.md':assert sha(Path(r['path']))==r['sha256']
paths=[R/'reports/HUMAN-REFERENCE18-ADT-COVERAGE-01_controller_acceptance_v1.md',R/'reports/HUMAN-REFERENCE18-ADT-COVERAGE-01_public_panel_review_v1.md',R/'reports/HUMAN-REFERENCE18-ADT-COVERAGE-01_8cell_comparison_plan_v1.md',R/'reports/tasks/HUMAN-REFERENCE18-ADT-COVERAGE-01_executor_task_v1.md',R/'results/tables/HUMAN-REFERENCE18-ADT-COVERAGE-01_task_freeze_record_v1.json',R/'STATUS.md',Path(__file__).resolve(),R/'scripts/governance/HUMAN_REFERENCE18_ADT_COVERAGE_01_controller_check_v1.py',R/'scripts/governance/HUMAN_REFERENCE18_ADT_COVERAGE_01_panel_source_audit_v1.py',Path(m['closeout_script']),Path(js(P/'output_manifest.json')['script']),P/'output_manifest_v2.json']
paths+=sorted(p for p in O.iterdir() if p.is_file())
record={'task_id':'HUMAN-REFERENCE18-ADT-COVERAGE-01','decision_date_utc':datetime.datetime.now(datetime.timezone.utc).isoformat(),'verdict':'PASS WITH COVERAGE / SOURCE-PROVENANCE LIMITATIONS / CLOSED FOR AUTHORIZED AUDIT SCOPE','executor_output_manifest_sha256':sha(P/'output_manifest_v2.json'),'executor_outputs_verified':21,'required_verified':19,'frozen_input_pre_post_verified':37,'executor_QC_pass':35,'controller_semantic_audit':str((O/'controller_checks_v1.json').relative_to(R)),'human_CD8':16323,'clusters':11,'candidate127':127,'supporting473':473,'reference_TPEX_working_labels':18,'reference18_all_neither':True,'existing_ADT_cells':8,'source_units':5,'panel_features':279,'prior_exported_features':19,'additional_extraction_authorized':False,'new_protein_comparisons_authorized':False,'next_executor_dispatched':False,'TARGET_IDENTITY':'NOT UPGRADED','RDS_reads_this_task':0,'SSH_calls_this_task':0,'status_administrative_update_only':True,'executor_period_STATUS_sha256':checks['status_before_controller_update_sha256'],'artifacts':[{'path':p.relative_to(R).as_posix(),'bytes':p.stat().st_size,'sha256':sha(p)} for p in paths]}
f=R/'results/tables/HUMAN-REFERENCE18-ADT-COVERAGE-01_controller_acceptance_freeze_v1.json'
assert not f.exists(),'Preserve prior freeze'
f.write_text(json.dumps(record,ensure_ascii=False,indent=2),encoding='utf-8')
print(json.dumps({'freeze':str(f),'sha256':sha(f),'report_sha256':sha(paths[0]),'plan_sha256':sha(paths[2]),'status_sha256':sha(R/'STATUS.md'),'required':19,'outputs':21},ensure_ascii=False,indent=2))

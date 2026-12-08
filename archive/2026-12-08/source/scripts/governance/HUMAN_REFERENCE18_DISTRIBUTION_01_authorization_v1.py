"""Bind the authorized local metadata task to actual existing inputs; no analysis."""
from pathlib import Path
import csv,json,hashlib,datetime
R=Path(__file__).resolve().parents[2]
def sha(p):
    with p.open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def rows(p):
    with p.open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
paths=['AGENTS.md','STATUS.md','reports/tasks/HUMAN-REFERENCE18-DISTRIBUTION-01_executor_task_v1.md','reports/HUMAN-CD8-REFERENCE-MAP-01_controller_acceptance_v1.md','results/tables/HUMAN-CD8-REFERENCE-MAP-01_controller_acceptance_freeze_v1.json','reports/CD8-METADATA-GATE-01_orchestrator_acceptance_and_freeze.md','results/tables/atlas_CD8_metadata_gate01_orchestrator_freeze_v1.csv','results/tables/atlas_CD8_metadata_gate01_reviewed_v1_manifest.csv','results/HUMAN_CD8_REFERENCE_MAP_01_v1/run01/tables/cell_reference_predictions.csv','results/HUMAN_REFERENCE18_ADT_COVERAGE_01_v1/run01/cell_coverage_trace.csv','results/tables/atlas_CD8_B0_distribution01_sample_coverage.csv','results/tables/atlas_CD8_B0_distribution01_donor_pool_coverage.csv']
for s in ['cell_metadata','sample_manifest','donor_manifest','condition_dictionary','analysis_eligibility']:
    paths.append('results/tables/atlas_CD8_metadata_gate01_reviewed_v1_'+s+'.csv')
manifest=R/'results/tables/atlas_CD8_metadata_gate01_reviewed_v1_manifest.csv'
assert sha(manifest)==rows(R/'results/tables/atlas_CD8_metadata_gate01_orchestrator_freeze_v1.csv')[0]['source_manifest_sha256']
source_manifest={x['file']:x for x in rows(manifest)}
inputs=[]
for rel in paths:
    p=R/rel;h=sha(p);size=p.stat().st_size
    if p.name in source_manifest:
        old=source_manifest[p.name];assert h==old['sha256'] and size==int(old['bytes'])
    if p.name=='cell_reference_predictions.csv':assert h=='bf9f00b5a4f8135d18affa837f2ec2247f078729a6565c529c8e3b6bc2c66ab5'
    if p.name=='cell_coverage_trace.csv':assert h=='32ea52df2ca02cd909f65bba8a7919d9c681326e88b6fdf17e90dbb7c1ceb135'
    inputs.append(dict(path=str(p),relative_path=rel,bytes=size,sha256=h))
obj={'task':'HUMAN-REFERENCE18-DISTRIBUTION-01','status':'AUTHORIZED / AWAITING EXECUTOR START','created_utc':datetime.datetime.now(datetime.timezone.utc).isoformat(),'authorization':'User via coordination thread 01a08a08-526e-70d1-b7ea-88036c3bc9eb explicitly authorized execution through delivery and Controller acceptance','executor_thread':'01a03e7a-e3f0-74a3-8091-640df910f5b5','taskbook_sha256':sha(R/'reports/tasks/HUMAN-REFERENCE18-DISTRIBUTION-01_executor_task_v1.md'),'inputs':inputs,'metadata_freeze_manifest_chain_verified':True,'author_labels_frozen':18,'human_CD8':16323,'candidate':127,'supporting':473,'scientific_expression_reads_authorized':False,'SSH_authorized':False,'significance_tests_authorized':False,'downstream_authorized':False}
p=R/'results/tables/HUMAN-REFERENCE18-DISTRIBUTION-01_authorization_freeze_v1.json'
assert not p.exists();p.write_text(json.dumps(obj,ensure_ascii=False,indent=2),encoding='utf-8')
print(json.dumps({'inputs_verified':len(inputs),'taskbook_sha256':obj['taskbook_sha256'],'freeze_sha256':sha(p),'freeze_path':str(p)},ensure_ascii=False))

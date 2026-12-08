from pathlib import Path
import hashlib,json,datetime
R=Path(__file__).resolve().parents[2]
def sha(p):
    with p.open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
P=R/'results/HUMAN_REFERENCE18_ADT_COVERAGE_01_v1/run01'
S=R/'results/HUMAN_ADT_EXACT127_INPUT_01_v1/run02/delivery_recovery02/writer_scope_v2/collected/original/tables'
task=R/'reports/tasks/HUMAN-REFERENCE18-ADT-DESCRIBE-01_executor_task_v1.md'
assert sha(task)=='3495b9ee2d4ad2140182d7c7cd5842f5fb829e41cd8b95f8c760849a59958616'
plan=R/'reports/HUMAN-REFERENCE18-ADT-COVERAGE-01_8cell_comparison_plan_v1.md'
assert sha(plan)=='f0b780e0bb76ed5d8c75f066a1262770364ebe91636889b04d3fb72eebdebd28'
mf=P/'output_manifest_v2.json';assert sha(mf)=='e7a229b2106f7eb46836b7bf2f3ca46c92abfb9b63412ba7feaa0d6195c4ea42'
files=[task,plan,mf,R/'AGENTS.md',R/'STATUS.md',R/'reports/HUMAN-REFERENCE18-ADT-COVERAGE-01_controller_acceptance_v1.md',R/'results/tables/HUMAN-REFERENCE18-ADT-COVERAGE-01_controller_acceptance_freeze_v1.json',R/'results/HUMAN_CD8_REFERENCE_MAP_01_v1/run01/tables/cell_reference_predictions.csv']
for n in ['cell_coverage_trace.csv','existing_8cell_values_audit.csv','reference_barcode_index.csv','reference_availability_by_unit_state.csv','unit_summary.csv','required_artifact_manifest.json']:
    p=P/n;m=next(x for x in json.loads(mf.read_text())['files'] if x['path']==n)
    assert sha(p)==m['sha256'] and p.stat().st_size==m['bytes'];files.append(p)
for n,h in [('protein_counts_long.csv','149d6bc4f7e0d5ed5d2ef3f9ad6f81d2047baf5716edeaf1ca3e774fd259dd4a'),('protein_data_long.csv','8de94a511078bd62149e1cd3f7f30e5880047853329c49f34e62c61958d5a8dd')]:
    p=S/n;assert sha(p)==h;files.append(p)
files+=[S/n for n in ['exact_cell_crosswalk.csv','panel_and_layer_inventory.csv','normalization_and_QC_provenance.csv']]
dst=R/'results/tables/HUMAN-REFERENCE18-ADT-DESCRIBE-01_authorization_freeze_v1.json'
assert not dst.exists()
rec={'task_id':'HUMAN-REFERENCE18-ADT-DESCRIBE-01','status':'AUTHORIZED / AWAITING EXECUTOR START','created_utc':datetime.datetime.now(datetime.timezone.utc).isoformat(),'user_authorization':'可以，那先去比一下这个方案; relayed by coordination thread 01a08a08-526e-70d1-b7ea-88036c3bc9eb','taskbook_sha256':sha(task),'executor':'01a03e7a-e3f0-74a3-8091-640df910f5b5','effect_computation_authorized':True,'SSH':False,'readRDS':False,'new_extraction':False,'new_normalization':False,'new_membership':False,'candidate':127,'supporting':473,'reference_labels':18,'existing_ADT_cases':8,'units':5,'markers':19,'views':['N','M','A','SAME_FROZEN_CLUSTER'],'expected_effect_rows':608,'inputs':[{'path':str(p),'bytes':p.stat().st_size,'sha256':sha(p)} for p in files]}
dst.write_text(json.dumps(rec,ensure_ascii=False,indent=2),encoding='utf-8')
print(json.dumps({'verified_inputs':len(files),'taskbook_sha256':sha(task),'freeze_path':str(dst),'freeze_sha256':sha(dst)},ensure_ascii=False))

"""Verify final delivery; or seal the separately authored Controller decision."""
from pathlib import Path
import json, hashlib, datetime, sys, csv
ROOT=Path(__file__).resolve().parents[2]
RUN=ROOT/'results/HUMAN_REFERENCE18_ADT_DESCRIBE_01_v1/run01'
REVIEW=RUN.parent/'controller_review_v1'
def sha(p):
    with p.open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def js(p):return json.loads(p.read_text(encoding='utf-8-sig'))
def record(p):return {'path':str(p),'bytes':p.stat().st_size,'sha256':sha(p)}
def save(p,obj):
    assert not p.exists(),str(p)
    p.write_text(json.dumps(obj,ensure_ascii=False,indent=2),encoding='utf-8')
if sys.argv[1]=='check':
    m=js(RUN/'output_manifest.json'); listed=m['files']; d={r['path']:r for r in listed}
    assert len(d)==len(listed)==28
    actual={p.relative_to(RUN).as_posix() for p in RUN.rglob('*') if p.is_file()}
    assert actual==set(d)|{'output_manifest.json'}
    for r in listed:
        p=RUN/r['path'];assert p.resolve().is_relative_to(RUN.resolve())
        assert record(p)['sha256']==r['sha256'] and p.stat().st_size==r['bytes']
    for r in m['scripts']:
        p=Path(r['path']);assert sha(p)==r['sha256'] and p.stat().st_size==r['bytes']
    required=js(RUN/'required_artifact_manifest.json')
    req={r['path']:r for r in required};assert len(req)==len(required)==26
    assert set(req)==set(d)-{'required_artifact_manifest.json','logs/toy_export.png'}
    for k,r in req.items():assert r['sha256']==d[k]['sha256']
    needed=['target_index','reference_index','comparison_reference_trace','cell_marker_view_deltas','counts_context','existing_values_trace','role_overlap','background_cluster_composition','unit_descriptive_deltas','equal_unit_summary','cell_combination_interpretation','figure01_CLR_matrix','figure02_point_trace']
    assert all('tables/'+n+'.csv' in d for n in needed)
    e={}
    with (RUN/'tables/cell_marker_view_deltas.csv').open(encoding='utf-8-sig',newline='') as f:
        for r in csv.DictReader(f):e[(r['cell_label'],r['marker'],r['view'])]=r
    with (RUN/'tables/cell_combination_interpretation.csv').open(encoding='utf-8-sig',newline='') as f: notes=list(csv.DictReader(f))
    assert len(notes)==8
    # Check every exact displayed number in the eight-cell evidence strings.
    for r in notes:
        for s in r['evidence_values'].split(' | '):
            marker=s.split(' CLR=')[0];n=e[(r['cell_label'],marker,'N')]
            expected=marker+' CLR='+f'{float(n["cell_CLR"]):.3f}'+'; delta(N/M/A/S)='+ '/'.join(f'{float(e[(r["cell_label"],marker,v)]["delta_CLR"]):+.3f}' for v in ['N','M','A','SAME_FROZEN_CLUSTER'])
            assert s==expected
    inputs=js(ROOT/'results/tables/HUMAN-REFERENCE18-ADT-DESCRIBE-01_authorization_freeze_v1.json')['inputs']
    for r in inputs:
        p=Path(r['path']);assert sha(p)==r['sha256'] and p.stat().st_size==r['bytes']
    assert js(RUN/'logs/actual_worker_exit.json')['exit_code']==0
    assert js(RUN/'logs/final_QC.json')['status']=='PASS_FOR_EXECUTOR_DELIVERY'
    assert js(RUN/'final_phase_status.json')['status']=='EXECUTION COMPLETE / AWAITING CONTROLLER REVIEW'
    result={'status':'FINAL_DELIVERY_CHECK_PASS','utc':datetime.datetime.now(datetime.timezone.utc).isoformat(),'outputs':28,'required_artifacts':26,'scripts':2,'inputs_current_pre_acceptance':19,'numeric_review':record(REVIEW/'controller_numeric_checks_v1.json'),'all_eight_cell_evidence_strings_match_tables':True,'executor_manifest':record(RUN/'output_manifest.json'),'executor_report':record(RUN/'executor_evidence_report_zh.md'),'status_before_controller_update':record(ROOT/'STATUS.md'),'visual_QA':'Both PNGs actually viewed by Controller; no PDF generated; no new figure changes','process_receipt':'PID28944/exit0; combined tool output captured, stderr not separately redirected; Executor thread completed/idle confirmed.'}
    save(REVIEW/'controller_delivery_checks_v1.json',result)
    print(json.dumps(result,ensure_ascii=False))
elif sys.argv[1]=='seal':
    c=js(REVIEW/'controller_delivery_checks_v1.json');assert c['status']=='FINAL_DELIVERY_CHECK_PASS'
    for r in js(ROOT/'results/tables/HUMAN-REFERENCE18-ADT-DESCRIBE-01_authorization_freeze_v1.json')['inputs']:
        p=Path(r['path'])
        if p.name!='STATUS.md':assert sha(p)==r['sha256'] and p.stat().st_size==r['bytes']
    for r in js(RUN/'output_manifest.json')['files']:
        p=RUN/r['path'];assert sha(p)==r['sha256'] and p.stat().st_size==r['bytes']
    artifacts=[ROOT/'reports/HUMAN-REFERENCE18-ADT-DESCRIBE-01_controller_acceptance_v1.md',RUN/'output_manifest.json',RUN/'executor_evidence_report_zh.md',REVIEW/'controller_delivery_checks_v1.json',REVIEW/'controller_numeric_checks_v1.json',ROOT/'STATUS.md',Path(__file__).resolve(),ROOT/'scripts/governance/HUMAN_REFERENCE18_ADT_DESCRIBE_01_controller_check_v1.py']
    result={'task':'HUMAN-REFERENCE18-ADT-DESCRIBE-01','verdict':'PASS WITH DESCRIPTIVE AND REFERENCE-DEPENDENCE LIMITATIONS / CLOSED FOR AUTHORIZED SCOPE','utc':datetime.datetime.now(datetime.timezone.utc).isoformat(),'target_identity':'NOT UPGRADED','human_CD8':16323,'frozen_clusters':11,'candidate127':127,'supporting473':473,'reference_TPEX_working_labels':18,'reference_labels_are_candidates':False,'existing_ADT_cases':8,'source_working_units':5,'proteins':19,'delta_rows':608,'reference_neither':1952,'input_preservation_except_controller_STATUS':True,'STATUS_before_administrative_acceptance':c['status_before_controller_update'],'scientific_outcome':'Heterogeneous memory/checkpoint/activation phenotypes; insufficient additional Tpex-specific discrimination; neither confirms nor excludes Tpex.','next_stage_authorized':False,'further_executor_work_required':False,'artifacts':[record(p) for p in artifacts]}
    p=ROOT/'results/tables/HUMAN-REFERENCE18-ADT-DESCRIBE-01_controller_acceptance_freeze_v1.json';save(p,result)
    print(json.dumps(record(p),ensure_ascii=False))
else:raise ValueError('check or seal')

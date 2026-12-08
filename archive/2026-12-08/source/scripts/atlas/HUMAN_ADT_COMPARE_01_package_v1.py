"""Delivery-only child validation + parent actual exit receipt + last-write manifest."""
from pathlib import Path
import sys,json,hashlib,subprocess,datetime
ROOT=Path(__file__).resolve().parents[2];O=ROOT/'results/HUMAN_ADT_COMPARE_01_v1/run01';L=O/'logs'
def now():return datetime.datetime.now(datetime.timezone.utc).isoformat()
def sh(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def put(n,x):
    with (L/n).open('x',encoding='utf-8') as f:json.dump(x,f,ensure_ascii=False,indent=2)
if '--verify-delivery' in sys.argv:
    for a in json.loads((L/'input_pre.json').read_text()):
        p=ROOT/a['path'];assert p.stat().st_size==a['bytes'] and sh(p)==a['sha256']
    inv=json.loads((L/'figure_inventory_final_v2.json').read_text());assert sum(a['final_use'] for a in inv)==9
    for a in inv:assert (ROOT/a['path']).exists()
    for f in ['cohort_summary.csv','candidate_marker_effects.csv','unit_effects.csv','leave_one_unit_out_evaluable_v2.csv','LOO_evaluable_summary_v2.csv','question_evidence_grade.csv','population_unit_marker_denominators.csv']:
        assert (O/'tables'/f).stat().st_size>0
    print(json.dumps(dict(status='DELIVERY_CHECKS_COMPLETE',utc=now(),science_recomputed=False,figures_rerendered=False)));sys.exit(0)
assert not (O/'manifest.json').exists(),'Already sealed; no overwrite'
start=now();p=subprocess.run([sys.executable,str(Path(__file__).resolve()),'--verify-delivery'],capture_output=True,text=True)
put('packaging_process_receipt.json',dict(start=start,end=now(),argv=[sys.executable,str(Path(__file__).resolve()),'--verify-delivery'],actual_exit_code=p.returncode,stdout=p.stdout,stderr=p.stderr,previous_figure_LOO_v2_exit=1,previous_error_preserved=True))
if p.returncode:sys.exit(p.returncode)
fig=O/'figures/04_reference_sensitivity_v2.png'
put('delivery_recovery_completion.json',dict(status='DELIVERY_ONLY_COMPLETE',utc=now(),existing_v2_figure=dict(path=fig.relative_to(ROOT).as_posix(),bytes=fig.stat().st_size,sha256=sh(fig)),original_figure_script_exit_code=1,packaging_verification_actual_exit_code=0,render_reexecuted=False,analysis_reexecuted=False))
deps=[ROOT/'reports/HUMAN-ADT-COMPARE-01_LOO_delivery_controller_adjudication_v1.md',ROOT/'reports/HUMAN-ADT-COMPARE-01_LOO_delivery_chain_review_v1.md']
put('delivery_adjudication_dependencies.json',[dict(path=q.relative_to(ROOT).as_posix(),bytes=q.stat().st_size,sha256=sh(q)) for q in deps])
put('executor_terminal.json',dict(status='EXECUTION COMPLETE / AWAITING ORCHESTRATOR REVIEW',utc=now(),SSH=0,RDS_reads=0,scientific_gate='AWAITING_ORCHESTRATOR_REVIEW',identity_upgraded=False,STATUS_modified=False))
paths=[q for q in O.rglob('*') if q.is_file()]+list((ROOT/'scripts/atlas').glob('HUMAN_ADT_COMPARE_01_*.py'))+[ROOT/'reports/HUMAN-ADT-COMPARE-01_executor_evidence_v1.md']+deps
assert len(paths)==len(set(paths));items=[]
for q in sorted(paths):
    rel=q.relative_to(ROOT).as_posix();role='FINAL_EVIDENCE_OR_SOURCE'
    if q.name in ['leave_one_unit_out.csv','04_reference_sensitivity.png']:role='HISTORICAL_NOT_FINAL_STABILITY_BASIS'
    if q.name=='HUMAN_ADT_COMPARE_01_figure_LOO_v2.py':role='HISTORICAL_RENDER_THEN_EXIT1_IMPLEMENTATION'
    items.append(dict(path=rel,bytes=q.stat().st_size,sha256=sh(q),role=role))
with (O/'manifest.json').open('x',encoding='utf-8') as f:json.dump(dict(task_id='HUMAN-ADT-COMPARE-01',status='EXECUTION COMPLETE / AWAITING ORCHESTRATOR REVIEW',self_reference='Excluded; manifest written after closed logs/receipts',artifacts=items),f,ensure_ascii=False,indent=2)
for a in items:
    q=ROOT/a['path'];assert q.stat().st_size==a['bytes'] and sh(q)==a['sha256']
print(json.dumps(dict(artifacts=len(items),manifest_sha256=sh(O/'manifest.json'),status='SEALED')))

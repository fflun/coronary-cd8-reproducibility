"""Seal already-computed feasibility deliverables and a NOT-STARTED next design."""
import csv, hashlib, json, shutil, sys
from datetime import datetime, timezone
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
RUN=ROOT/'results/HUMAN_GSE253903_FUNCTION_INPUT_REFERENCE_01_v1/run01'
ID='HUMAN-GSE253903-FUNCTION-INPUT-REFERENCE-01'
NEXT='HUMAN-GSE253903-PATIENT-STATE-FUNCTION-01'
def now():return datetime.now(timezone.utc).isoformat()
def sha(p):
    with p.open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def info(p):return dict(path=p.relative_to(ROOT).as_posix(),bytes=p.stat().st_size,sha256=sha(p))
def save(p,obj):
    assert not p.exists(),p
    with p.open('x',encoding='utf-8') as f:json.dump(obj,f,ensure_ascii=False,indent=2)
def csvread(p):
    with p.open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def freeze_next():
    task=ROOT/f'reports/tasks/{NEXT}_executor_task_v1.md'
    inp=json.loads((RUN/'inputs.json').read_text(encoding='utf-8'))
    source=json.loads((RUN/'remote/analysis/receipt.json').read_text())
    qa=json.loads((RUN/'verification/receipt.json').read_text())
    assert source['status']=='COMPLETE_WITH_REFERENCE_LIMITATIONS' and qa['status']=='INDEPENDENT_TABLE_AND_PROVENANCE_CHECK_PASS'
    av=csvread(RUN/'remote/analysis/patient_cluster_reference_availability.csv')
    pairs=[dict(patient_unit_id=x['patient_unit_id'],gsm=x['gsm'],cluster=x['cluster'],candidate_n=int(x['n_AB']),reference_n=int(x['n_potential_reference'])) for x in av if x['cluster']=='1' and int(x['n_AB'])>=5 and int(x['n_potential_reference'])>=10]
    assert len(pairs)==7 and sum(x['candidate_n'] for x in pairs)==143 and sum(x['reference_n'] for x in pairs)==467
    extra=[ROOT/f'results/tables/{ID}_{stem}_v1.csv' for stem in ['analysis_metadata_sidecar','patient_cluster_reference_availability','candidate_reference_coverage','depth_overlap_descriptive','reference_role_limitations','selection_evidence_feature_inventory','patient_function_readiness','full_gene_feature_inventory']]
    f=dict(task_id=NEXT,version='v1',frozen_at_utc=now(),status='DESIGN_FROZEN_AWAITING_CONTROLLER_REVIEW_NOT_AUTHORIZED_NOT_STARTED',taskbook=info(task),parent_scientific_inputs=inp['scientific_inputs'],new_feasibility_inputs=[info(p) for p in extra],source_RDS=inp['source'],primary_comparison=dict(state='C1',candidate='FROZEN_A_OR_B',reference='SAME_PATIENT_C1_NON_A_B',candidate_min=5,reference_min=10,minimum_independent_patient_pairs=6,expected_pairs=pairs,expected_candidates=143,expected_references=467,replicate_unit='PATIENT',meaning='EXPLORATORY_CONDITIONAL_TRANSCRIPTOMIC_ASSOCIATION_NOT_IDENTITY_VALIDATION'),boundaries=dict(core=2698,A=90,B=222,C6=20,partition='phaseB_cluster_res0.4',new_candidate_selection=False,exact_matching=False,Mouse=False,clinical_comparison=False,enrichment=False),authorization=dict(execute=False,server_connect=False,DE=False,pseudobulk=False),scientific_state='PLAN_NOT_RESULT')
    dest=ROOT/f'results/tables/{NEXT}_design_freeze_v1.json';save(dest,f)
    save(RUN/'next_task_freeze_receipt.json',dict(taskbook=info(task),freeze_record=info(dest),analysis_started=False))
    print(json.dumps(dict(task=NEXT,sha256=sha(task),status=f['status']),ensure_ascii=False))

def seal_delivery():
    cfg=json.loads((RUN/'inputs.json').read_text(encoding='utf-8'))
    for x in cfg['scientific_inputs']:
        p=ROOT/x['path'];assert p.stat().st_size==x['bytes'] and sha(p)==x['sha256']
    logs=ROOT/'logs';active=logs/f'{ID}.log';sealed=logs/f'{ID}.log.sealed'
    assert not active.exists() and not sealed.exists()
    parts=['TASK '+ID,'EXECUTION COMPLETE / COMPLETE_WITH_REFERENCE_LIMITATIONS / AWAITING CONTROLLER REVIEW', 'No DE, enrichment, scoring, matching or pseudobulk performed.']
    parts.append((RUN/'execution.jsonl').read_text(encoding='utf-8'))
    for stage in ['M0','analysis']:
        w=RUN/'remote'/stage
        for n in ['run.stdout','run.stderr','exit.json','receipt.json']:parts.append(stage+'/'+n+'\n'+(w/n).read_text(encoding='utf-8'))
    parts.append('Independent verification\n'+(RUN/'verification/receipt.json').read_text())
    parts.append('Administrative closeout updated PROJECT_CURRENT and STATUS; start snapshots preserved; no frozen scientific inputs changed.')
    parts.append('STOPPED_AT_FEASIBILITY_DELIVERY_NO_NEXT_ANALYSIS_STARTED')
    active.write_text('\n\n'.join(parts)+'\n',encoding='utf-8');shutil.copyfile(active,sealed)
    admin=[]
    for n in ['PROJECT_CURRENT.md','STATUS.md']:
        before=RUN/(n+'.start_snapshot');after=ROOT/n
        admin.append(dict(path=n,start_snapshot=info(before),current=info(after),changed=sha(before)!=sha(after),meaning='AUTHORIZED_ADMINISTRATIVE_STATUS_UPDATE_NOT_SCIENTIFIC_DRIFT'))
    save(RUN/'administrative_closeout.json',dict(time=now(),files=admin))
    data_sources=dict(task_id=ID,sources=[dict(id='core_RDS',kind='server_readonly_RDS',path=cfg['source']['path'],sha256=cfg['source']['sha256'],grain='36601 features by 2698 frozen CD8 cells'),dict(id='frozen_sidecars',kind='local_csv_json_md',count=len(cfg['scientific_inputs']),grain='barcode/state/patient/selection inventory',checks='28 pre/post hashes unchanged'),dict(id='actual_run',kind='execution_receipts',path=str(RUN/'remote_output_manifest.json'),checks='115 server/local files matched; one RDS read'),dict(id='methods_only',kind='official_documentation',urls=['https://bioconductor.org/books/3.21/OSCA.multisample/multi-sample-comparisons.html','https://bioconductor.org/packages/release/bioc/manuals/edgeR/man/edgeR.pdf'],use='NEXT_TASK_DESIGN_ONLY_NO_ANALYSIS')])
    save(ROOT/f'results/tables/{ID}_data_sources_receipt_v1.json',data_sources)
    files=list(RUN.rglob('*'))+list((ROOT/'results/tables').glob(ID+'_*'))+list((ROOT/'results/tables').glob(NEXT+'_*'))
    files += [ROOT/f'reports/{ID}_executor_evidence_v1.md',ROOT/f'reports/tasks/{NEXT}_executor_task_v1.md',active,sealed]
    files += [ROOT/'scripts/atlas'/n for n in ['HUMAN_GSE253903_FUNCTION_INPUT_REFERENCE_01_v1.R','HUMAN_GSE253903_function_input_transport_v1.py','HUMAN_GSE253903_function_input_verify_deliver_v1.py','HUMAN_GSE253903_function_input_package_v1.py']]
    rows=[info(p) for p in sorted(set(p for p in files if p.is_file()),key=lambda p:str(p))]
    manifest=ROOT/f'results/tables/{ID}_output_manifest_v1.json'
    result=dict(task=ID,time=now(),status='EXECUTION_COMPLETE_AWAITING_CONTROLLER_REVIEW',feasibility_verdict='COMPLETE_WITH_REFERENCE_LIMITATIONS',artifacts=rows,next_analysis_started=False,clinical_analysis=False,Mouse=False)
    save(manifest,result)
    for x in rows:
        p=ROOT/x['path'];assert p.stat().st_size==x['bytes'] and sha(p)==x['sha256']
    checks=dict(status='DELIVERY_VERIFIED',manifest=info(manifest),verified_files=len(rows),frozen_inputs_unchanged=len(cfg['scientific_inputs']),next_taskbook_sha256=sha(ROOT/f'reports/tasks/{NEXT}_executor_task_v1.md'),active_sealed_log_equal=sha(active)==sha(sealed),science_started_next=False)
    save(RUN/'delivery_receipt.json',checks)
    print(json.dumps(checks,ensure_ascii=False,indent=2))

if __name__=='__main__':
    if sys.argv[1]=='freeze_next':freeze_next()
    elif sys.argv[1]=='seal_delivery':seal_delivery()

"""Package completed input checks and explicit NOT_RUN coverage; no expression analysis."""
import csv, hashlib, json
from collections import Counter
from datetime import datetime, timezone
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
RUN=ROOT/'results/HUMAN_GSE253903_INPUT_CD8_FEASIBILITY_01_v1/run01'
TABLE=ROOT/'results/tables'; PREFIX='HUMAN-GSE253903-INPUT-CD8-FEASIBILITY-01'
def sha(p):
    with p.open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def readj(p):return json.loads(p.read_text(encoding='utf-8'))
def csvout(suffix,rows):
    p=TABLE/(PREFIX+'_'+suffix+'_v1.csv')
    with p.open('x',encoding='utf-8-sig',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
    return p
design=list(csv.DictReader((TABLE/(PREFIX+'_sample_design_v1.csv')).open(encoding='utf-8-sig')))
smalls=readj(RUN/'remote/small_inputs/small_input_manifest.json');byfile={r['file']:r for r in smalls}
matrices=readj(RUN/'remote/small_inputs/matrix_download_inventory.json');byGSM={r['gsm']:r for r in matrices}
assert len(design)==12 and len(set(r['gsm'] for r in design))==12
assert len(smalls)==24 and all(r['ok'] and r['gzip_integrity'] for r in smalls)
assert Counter(r['symptom'] for r in design)=={'Symptomatic':6,'Asymptomatic':6}
coverage=[];filemanifest=[]
for r in design:
    gsm=r['gsm'];fs=r['files'].split(';')
    b=byfile[next(f for f in fs if '_barcodes.' in f)]; f=byfile[next(f for f in fs if '_features.' in f)];m=byGSM[gsm]
    assert b['n_lines']==b['unique_barcodes'] and f['n_lines']==f['unique_feature_ids']
    if m.get('header_only'):assert (m['n_features_header'],m['n_barcodes_header'])==(f['n_lines'],b['n_lines'])
    coverage.append(dict(gsm=gsm,author_sample=r['author_sample'],file_prefix=r['file_prefix'],symptom=r['symptom'],age=r['age'],sex=r['sex'],biological_unit_basis=r['biological_unit_basis'],clinical_patient_id=r['clinical_patient_id'],barcode_file_entries=b['n_lines'],barcode_unique=True,feature_file_rows=f['n_lines'],feature_ID_unique=True,matrix_header_barcodes=m.get('n_barcodes_header','NA_NOT_OBSERVED'),full_matrix_cells_read='NA_NOT_RUN',matrix_integrity='NOT_VERIFIED_INCOMPLETE_DOWNLOAD',matrix_expected_bytes=m.get('expected_bytes','NA'),matrix_partial_bytes=m.get('actual_bytes','NA_NOT_DOWNLOADED'),QC_retained='NA_NOT_RUN',QC_removed='NA_NOT_RUN',provisional_T='NA_NOT_RUN',provisional_CD8='NA_NOT_RUN',identity_uncertain='NA_NOT_RUN',CD8_over_T='NA_NOT_RUN',doublet_status='NOT_RUN',annotation_status='NOT_RUN',input_layer='GEO_PROCESSED_MATRIX_DECLARED; filtering stage not independently verified',limitation='Barcode counts are not QC-retained cells or T/CD8 counts'))
    for a in [b,f]:
        filemanifest.append(dict(gsm=gsm,file=a['file'],kind=a['kind'],source_url=a['url'],status='COMPLETE_GZIP_VALID',expected_bytes=a.get('expected_bytes',a['bytes']),actual_bytes=a['bytes'],sha256=a['sha256'],hash_scope='COMPLETE_FILE',start_utc=datetime.fromtimestamp(a['start'],timezone.utc).isoformat(),end_utc=datetime.fromtimestamp(a['end'],timezone.utc).isoformat(),local_or_remote_path='remote input/GSE253903/'+a['file'],note=a['transport']))
    filemanifest.append(dict(gsm=gsm,file=m['file'],kind='matrix',source_url=m['url'],status='PARTIAL_PRESERVED' if m.get('actual_bytes') else 'NOT_DOWNLOADED',expected_bytes=m.get('expected_bytes','NA'),actual_bytes=m.get('actual_bytes','NA'),sha256=m.get('partial_sha256','NA'),hash_scope='PARTIAL_ONLY_NOT_SOURCE_HASH' if m.get('partial_sha256') else 'NOT_AVAILABLE',start_utc=datetime.fromtimestamp(m['download_receipt']['start'],timezone.utc).isoformat() if m.get('download_receipt') else 'NA',end_utc=datetime.fromtimestamp(m['download_receipt']['end'],timezone.utc).isoformat() if m.get('download_receipt') else 'NA',local_or_remote_path='remote input/GSE253903/'+m.get('preserved_as',m['file']),note='Header only where available; numeric entries and complete gzip stream not assessed'))
csvout('input_CD8_coverage',coverage);csvout('input_manifest',filemanifest)
groups=[]
for g in ['Symptomatic','Asymptomatic']:
    rs=[r for r in coverage if r['symptom']==g]
    groups.append(dict(symptom=g,GEO_reported_subject_design=6,source_sample_keys=len(rs),linked_supplement_patient_ids=0,male=sum(r['sex']=='Male' for r in rs),female=sum(r['sex']=='Female' for r in rs),registered_barcodes=sum(r['barcode_file_entries'] for r in rs),QC_eligible_units='NA_NOT_RUN',CD8_positive_units='NA_NOT_RUN',CD8_total='NA_NOT_RUN',CD8_concentration='NA_NOT_RUN',clinical_inference_authorized=False))
csvout('group_input_status',groups)
proc=readj(RUN/'remote_final_process_check.json');assert not any(p['task_process_still_running'] for p in proc['phases'])
assert not proc['real_QC_directory_exists'] and not proc['real_coarse_directory_exists'] and not proc['new_rds']
env=readj(RUN/'remote/environment_resume/receipt.json');assert env['status']=='ENVIRONMENT_PASS' and env['synthetic_only']
lock=readj(RUN/'method_input_lock_before_expression.json')
assert sha(ROOT/'reports/tasks'/f'{PREFIX}_method_lock_v1.md')==lock['method_lock_sha256']
assert all(sha(ROOT/r['path'])==r['sha256'] for r in lock['codes'])
checks=[
 ('official_sample_design','VERIFIED','12 GSM/sample/prefix/symptom links; 6+6; source-derived, not filled from expectation'),
 ('small_inputs','VERIFIED','24/24 gzip integrity; 12 unique barcode lists and 12 unique feature-ID lists'),
 ('partial_matrix_headers','VERIFIED_LIMITED','7/7 available headers agree with corresponding barcode/features row counts; not full matrix validation'),
 ('count_values','NOT_EVALUATED','No complete matrix read; integer/nonnegative/finite entries not verified'),
 ('matrix_integrity','BLOCKED','0/12 complete matrices; first four reached 600-second cap, queued bulk stream stopped'),
 ('environment','VERIFIED_SYNTHETIC_ONLY','Official Scrublet0.2.3 and Seurat5.5.1 synthetic preflight passed; not real-cell QC'),
 ('real_QC_doublets_lineage','NOT_RUN','No new-cohort expression/QC or annotation stage started'),
 ('clinical_patient_bridge','UNRESOLVED','Series subject design supported; supplement patient keys/handling batches not linked'),
 ('source_independence','LIMITED','No established local prior input inclusion found; secondary-resource independence not fully audited'),
 ('ADT_scope','VERIFIED_LIMITED','253902 metadata/panel only; no ADT matrix or signal read/assignment to 253903'),
 ('scientific_lock','UNCHANGED','Method and future QC/coarse script hashes equal pre-expression lock'),
 ('task_processes','STOPPED','8/8 task-owned child processes no longer running; exits retained'),
 ('old_objects','NOT_TOUCHED_BY_TASK','No old RDS read/write or large-object rehash; do not call this a fresh full-project integrity audit'),
]
csvout('verification_checks',[dict(check=a,status=b,evidence=c) for a,b,c in checks])
decision=dict(task=PREFIX,time=datetime.now(timezone.utc).isoformat(),status='PARTIAL EXECUTION / HOLD_INPUT_DOWNLOAD / CD8_FEASIBILITY_NOT_EVALUATED',sample_design='VERIFIED_WITH_CLINICAL_LINK_LIMITATIONS',source_design_subjects=12,source_symptom_groups={'Symptomatic':6,'Asymptomatic':6},barcode_lists_complete=12,features_lists_complete=12,registered_barcodes=sum(r['barcode_file_entries'] for r in coverage),complete_matrices=0,input_usability='SOURCE_LINKS_VALID; FULL_COUNT_INPUT_NOT_YET_VERIFIED',CD8_next_stage='NOT_EVALUATED; NO CD8 STATE ANALYSIS AUTHORIZATION',clinical_inference='NOT_AUTHORIZED; actual CD8 coverage, donor/sample repeat semantics, batch and clinical covariate linkage still needed',real_expression_analysis_started=False,synthetic_environment_pass=True,all_task_processes_stopped=True,frozen_coronary_mouse_results='NOT_MODIFIED_BY_THIS_TASK',next_action='Acquire exact official GSE253903_RAW.tar or missing matrix files; verify integrity, reuse metadata/environment, then resume this same feasibility task only')
with (RUN/'controller_decision.json').open('x',encoding='utf-8') as f:json.dump(decision,f,ensure_ascii=False,indent=2)
print(json.dumps(decision,ensure_ascii=False,indent=2));print(json.dumps(groups,ensure_ascii=False,indent=2))

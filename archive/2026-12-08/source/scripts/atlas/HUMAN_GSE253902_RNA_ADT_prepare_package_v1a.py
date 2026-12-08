"""Evidence-only packaging after authorized numerical continuation and visual review.
No scientific analysis, model calls, or process termination.
"""
import csv, json, os, subprocess, sys
from HUMAN_GSE253902_RNA_ADT_resume_v1a import ROOT, RUN, TASK, record, save, log

def read(p):
    with p.open(encoding='utf-8-sig',newline='') as f:
        return list(csv.DictReader(f))

os.chdir(ROOT)
T = ROOT/'results/tables'
continuation = RUN/'primary_only_continuation01'
assert json.loads((RUN/'numeric_stages_complete.json').read_text())['model_reruns']==0
preserved=json.loads((continuation/'preserved_patient_artifacts_post.json').read_text())
assert preserved['all_unchanged'] and preserved['checked']==106
for r in preserved['records']:
    now=record(ROOT/r['path'])
    assert now['sha256']==r['sha256'] and now['bytes']==r['bytes'],r['path']
checks=[]
for suffix,field,n in [('independent_full_checks','pass_check',306),('independent_result_checks','passed',14),('computation_QC','pass',9)]:
    p=T/f'{TASK}_{suffix}_v1a.csv';rows=read(p)
    assert len(rows)==n and all(r[field].upper()=='TRUE' for r in rows)
    checks.append(dict(**record(p),checks=n,passed=n))
models=[]
for patient in ['carotid_5','carotid_7','carotid_8','carotid_10','carotid_11','carotid_12']:
    p=RUN/'patients'/patient/'M2_receipt.json'
    r=json.loads(p.read_text());assert r['finite_model_entries']==0
    assert r['effective_pseudocount']==1 and r['define.pseudocount'] is False
    reason='NOT_COMPLETED_USER_AUTHORIZED_TERMINATION' if patient=='carotid_10' else 'no available data for fitting'
    assert r['model_error']==reason
    models.append(dict(patient=patient,reason=reason,**record(p)))
ps = "Get-CimInstance Win32_Process | Where-Object { $_.Name -match '^(Rscript|Rterm|R|python|pythonw)\\.exe$' -and $_.ProcessId -ne " + str(os.getpid()) + " -and $_.CommandLine -match 'HUMAN_GSE253902_RNA_ADT_' } | Select-Object ProcessId,ParentProcessId,CreationDate,CommandLine | ConvertTo-Json -Depth 4 -Compress"
r=subprocess.run(['powershell','-NoProfile','-Command',ps],capture_output=True,text=True,encoding='utf-8',errors='replace',timeout=30)
assert r.returncode==0,r.stderr
found=json.loads(r.stdout) if r.stdout.strip() else []
if isinstance(found,dict):found=[found]
assert not found, 'Task-related process still running; do not seal'
save(RUN/'process_stop_receipt.json',dict(relevant_running_processes=0,checked_command_and_executable=True,excluded_current_packaging_pid=os.getpid(),query=ps,returncode=r.returncode,original_stop_receipt='diagnostics/authorized_stop01_attempt02/stop_receipt.json',processes=found,no_process_termination_in_this_step=True))
figures=[]
for name,note in [
 ('01_lineage_coverage','Patient domains and overlapping flags legible; no certified target claim'),
 ('02_protein_background','Six-patient raw/CLR panels legible; model panels explicitly NA; zero is not negative'),
 ('03_RNA_protein_relationships','Twelve panels checked; fixed RNA horizontal-axis labels now visible; no target gate'),
 ('04_patient_competition_sensitivity','A-panel legend only Spearman; partial-rank limited to frozen M/X relations; sparse contrasts explicit')]:
    p=ROOT/'results/figures'/f'{TASK}_{name}_v1a.png'
    figures.append(dict(**record(p),reviewed=True,review_method='Controller direct view_image inspection of final PNG',notes=note))
save(RUN/'visual_QA_v1a.json',dict(figures=figures,only_display_repairs=True,numerical_tables_changed=False,prior_figures='primary_only_continuation01/visual_before'))
save(continuation/'packaging_checks.json',dict(checks=checks,preserved_patient_artifacts=106,models=models,model_available_patients=0,models_rerun=0,figures_reviewed=4,proposed_scientific_grade='UNRESOLVED_COVERAGE_OR_BACKGROUND'))
log('DISPLAY_ONLY_REPAIR_AND_REVIEW',script='scripts/atlas/HUMAN_GSE253902_RNA_ADT_plot_labels_v1a.R',returncode=0,repairs=['Figure 03 margins and explicit x labels','Figure 04 remove non-prespecified A partial-rank legend'],warnings=['LC_COLLATE=C.UTF-8 failed','LC_CTYPE=C.UTF-8 failed','LC_MONETARY=C.UTF-8 failed','LC_TIME=C.UTF-8 failed'],warnings_nonfatal=True,models_called=0,figures_reviewed=4)
log('EVIDENCE_PACKAGE_PREPARED',independent_full_checks=306,independent_result_checks=14,computation_checks=9,preserved_patient_artifacts=106,active_scientific_processes=0,proposed_scientific_grade='UNRESOLVED_COVERAGE_OR_BACKGROUND',controller_acceptance_pending=True)
print(json.dumps(dict(status='READY_FOR_SEAL',checks=329,models_rerun=0,active_task_processes=0),indent=2))

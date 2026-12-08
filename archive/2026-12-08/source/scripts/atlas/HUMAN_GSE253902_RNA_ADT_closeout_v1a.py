"""Seal authorized continuation after numerical and visual review; no scientific computation."""
import csv,json,pathlib,datetime,hashlib,shutil
from HUMAN_GSE253902_RNA_ADT_resume_v1a import ROOT,RUN,TASK,sha,record,save,log

def read(p):
    with p.open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
T=ROOT/'results/tables';R=ROOT/'reports'
active=ROOT/'logs'/f'{TASK}_v1a.log';sealed=active.with_suffix(active.suffix+'.sealed')
manifest=T/f'{TASK}_output_manifest_v1a.csv'
for p in [active,sealed,manifest,RUN/'completion_receipt.json']:
    assert not p.exists(), 'Already sealed or partial closeout: inspect before continuing '+str(p)
numeric=json.loads((RUN/'numeric_stages_complete.json').read_text())
assert numeric['model_reruns']==0 and numeric['background_model_available_patients']==0
assert numeric['other_five_patients_recomputed'] is False
prepared=json.loads((RUN/'primary_only_continuation01/packaging_checks.json').read_text())
assert prepared['models_rerun']==0 and prepared['figures_reviewed']==4
for p in ['competing_explanation_evidence_v1a.csv']:
    assert (T/f'{TASK}_{p}').exists()
assert json.loads((RUN/'aggregation_receipt.json').read_text())['status']=='AGGREGATION_COMPLETE'
for suffix,field in [('independent_full_checks','pass_check'),('independent_result_checks','passed'),('computation_QC','pass')]:
    rows=read(T/f'{TASK}_{suffix}_v1a.csv');assert all(x[field].upper()=='TRUE' for x in rows)
qa=json.loads((RUN/'visual_QA_v1a.json').read_text());assert len(qa['figures'])==4 and all(r['reviewed'] for r in qa['figures'])
assert json.loads((RUN/'process_stop_receipt.json').read_text())['relevant_running_processes']==0
for name in ['integrated_report','methods','figure_legends']:
    assert (R/f'{TASK}_{name}_v1a.md').exists()
pre=json.loads((RUN/'input_pre.json').read_text());post=[]
for r in pre:
    p=ROOT/r['path'];now=record(p);ok=now['sha256']==r['sha256'] and now['bytes']==r['bytes'];assert ok,r['path']
    post.append(dict(**now,pre_sha256=r['sha256'],unchanged=ok,role=r.get('role','')))
save(T/f'{TASK}_input_post_integrity_v1a.json',post)
old=read(T/f'{TASK}_M0_output_manifest_v1.csv')
for r in old:
    p=ROOT/r['path'];assert p.stat().st_size==int(r['bytes']) and sha(p)==r['sha256'],r['path']
freeze=json.loads((T/f'{TASK}_erratum_freeze_v1a.json').read_text())
for key in ['old_taskbook','old_specification','taskbook','specification','old_evidence_manifest']:
    r=freeze[key];assert sha(ROOT/r['path'])==r['sha256'],key
oldspec=json.loads((ROOT/freeze['old_specification']['path']).read_text());new=json.loads((ROOT/freeze['specification']['path']).read_text())
assert oldspec['ADT_sensitivity']['default_pseudocount']==10 and new['ADT_sensitivity']['default_pseudocount']==1
new['ADT_sensitivity']['default_pseudocount']=10;assert new==oldspec
administrative=dict(PROJECT_CURRENT_before=record(RUN/'PROJECT_CURRENT.md.before'),PROJECT_CURRENT_after=record(ROOT/'PROJECT_CURRENT.md'),STATUS_unchanged=sha(ROOT/'STATUS.md')==sha(RUN/'STATUS.md.before'),scope='Authorized current navigation update; not a scientific-input change')
assert administrative['STATUS_unchanged']
save(RUN/'administrative_change_v1a.json',administrative)
completion=dict(task=TASK,version='v1a',status='EXECUTION COMPLETE / EVIDENCE AWAITING CONTROLLER REVIEW',input_rows_unchanged=len(post),distinct_input_files=len({x['path'] for x in post}),old_M0_artifacts_unchanged=len(old),only_authorized_erratum='Effective pseudocount 10 -> 1; native FALSE call unchanged',new_target_membership=False,old_memberships_changed=False,no_cell_p_values=True,no_cell_bootstrap=True,server_operations=0,downstream_started=False,completed_at=datetime.datetime.now(datetime.timezone.utc).isoformat())
completion.update(authorized_continuation='carotid_10 fixed CLR and original M3/M4 only; other five patients reused',background_model_available_patients=0,background_native_error_patients=5,background_user_stopped_patients=1,new_background_model_calls=0,model_NA_not_zero=True,proposed_scientific_grade='UNRESOLVED_COVERAGE_OR_BACKGROUND',preserved_patient_artifacts_unchanged=106)
save(RUN/'completion_receipt.json',completion);log('COMPLETE_STOP',**completion)
assert not active.exists() and not sealed.exists()
shutil.copyfile(RUN/'execution.jsonl',active);shutil.copyfile(active,sealed)
assert sha(active)==sha(sealed)
files=list(RUN.rglob('*'))
files+=[p for p in T.glob(f'{TASK}_*v1a.*')]
files+=list(R.glob(f'{TASK}_*v1a.md'))
files+=list((ROOT/'results/figures').glob(f'{TASK}_*v1a.png'))
files+=list((ROOT/'reports/tasks').glob(f'{TASK}_*v1a.*'))
files+=list((ROOT/'scripts/atlas').glob('HUMAN_GSE253902_RNA_ADT_*v1a.*'))
files+=[active,sealed]
files=sorted({p.resolve() for p in files if p.is_file() and '__pycache__' not in p.parts})
assert not manifest.exists()
rows=[record(p) for p in files if p!=manifest]
with manifest.open('x',encoding='utf-8',newline='') as f:
    w=csv.DictWriter(f,fieldnames=['path','bytes','sha256']);w.writeheader();w.writerows(rows)
for r in read(manifest):assert sha(ROOT/r['path'])==r['sha256'] and (ROOT/r['path']).stat().st_size==int(r['bytes'])
print(json.dumps(dict(**completion,output_artifacts=len(rows),manifest_sha256=sha(manifest),active_sealed_log_sha256=sha(active)),ensure_ascii=False,indent=2))

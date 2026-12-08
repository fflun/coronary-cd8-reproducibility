"""Bounded authorized continuation; stages are whitelisted and no model is started."""
import csv,datetime,json,os,pathlib,shutil,subprocess,sys,hashlib
from HUMAN_GSE253902_RNA_ADT_resume_v1a import ROOT,RUN,TASK,RS,save,log,run_r

C=RUN/'primary_only_continuation01'
def fingerprint(p):
    h=hashlib.sha256()
    with p.open('rb') as f:
        for block in iter(lambda:f.read(8*1024*1024),b''):h.update(block)
    return dict(path=p.relative_to(ROOT).as_posix(),bytes=p.stat().st_size,sha256=h.hexdigest())
def verify(records):
    for r in records:
        x=fingerprint(ROOT/r['path'])
        assert x['bytes']==int(r['bytes']) and x['sha256']==r['sha256'],r['path']
def r_primary(mode):
    assert mode in ('continuation-preflight','primary-only-4')
    cmd=[RS,'--vanilla','scripts/atlas/HUMAN_GSE253902_RNA_ADT_primary_only_v1a.R',mode]
    env=os.environ.copy()
    for k in list(env):
        if k.startswith('LC_') or k in ('LANG','LANGUAGE'):env.pop(k,None)
    env.update(OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1')
    log('PRIMARY_ONLY_START',command=cmd,model_call=False)
    with (C/(mode+'.stdout')).open('xb') as o,(C/(mode+'.stderr')).open('xb') as e:
        p=subprocess.Popen(cmd,env=env,stdout=o,stderr=e);save(C/(mode+'_pid.json'),dict(pid=p.pid));rc=p.wait()
    log('PRIMARY_ONLY_EXIT',stage=mode,returncode=rc,new_background_model_calls=0)
    assert rc==0,(mode,rc)
def main():
    os.chdir(ROOT)
    C.mkdir(exist_ok=False)
    save(C/'authorization.json',dict(time=datetime.datetime.now(datetime.timezone.utc).isoformat(),authorization='User explicitly authorized stop-report minimal continuation; no background rerun or rule changes',scope='carotid_10 fixed CLR -> existing M3/M4 -> aggregation and deterministic checks',resources=dict(workers=1,internal_threads=1,memory_budget_GiB=8),old_tail_restarted=False))
    shutil.copyfile(ROOT/'PROJECT_CURRENT.md',C/'PROJECT_CURRENT.before.md')
    verify(json.loads((RUN/'input_pre.json').read_text()))
    freeze=json.loads((ROOT/f'results/tables/{TASK}_erratum_freeze_v1a.json').read_text())
    verify([freeze[k] for k in ('old_taskbook','old_specification','taskbook','specification','old_evidence_manifest')])
    with (ROOT/f'results/tables/{TASK}_M0_output_manifest_v1.csv').open(encoding='utf-8-sig') as f:verify(list(csv.DictReader(f)))
    preserved=[]
    for patient in ('carotid_5','carotid_7','carotid_8','carotid_11','carotid_12'):
        pp=RUN/'patients'/patient
        for s in ('M1','M2','M3','M4'):assert (pp/f'{s}_receipt.json').exists(),(patient,s)
        preserved += [fingerprint(p) for p in sorted(pp.rglob('*')) if p.is_file()]
    p10=RUN/'patients/carotid_10'
    preserved += [fingerprint(p) for p in sorted(p10.iterdir()) if p.is_file()]
    preserved += [fingerprint(ROOT/p) for p in ('STATUS.md','scripts/atlas/HUMAN_GSE253902_RNA_ADT_v1.R','scripts/atlas/HUMAN_GSE253902_RNA_ADT_execute_v1a.R','scripts/atlas/HUMAN_GSE253902_RNA_ADT_resume_v1a.py','scripts/atlas/HUMAN_GSE253902_RNA_ADT_tail_v1a.py')]
    save(C/'preserved_patient_artifacts_pre.json',preserved)
    save(C/'implementation_freeze.json',[fingerprint(pathlib.Path(__file__).resolve()),fingerprint(ROOT/'scripts/atlas/HUMAN_GSE253902_RNA_ADT_primary_only_v1a.R')])
    log('PRIMARY_ONLY_CONTINUATION_AUTHORIZED',protected_input_records=52,reused_patients=5,background_model_reruns=0)
    r_primary('continuation-preflight')
    r_primary('primary-only-4')
    run_r('gate','M2')
    run_r('scores','4')
    run_r('comparisons','4')
    run_r('collect')
    for script,extra in [('HUMAN_GSE253902_RNA_ADT_verify_v1a.py',['full']),('HUMAN_GSE253902_RNA_ADT_verify_results_v1a.py',[])]:
        cmd=[sys.executable,'scripts/atlas/'+script]+extra
        with (C/(script+'.stdout')).open('xb') as o,(C/(script+'.stderr')).open('xb') as e:rc=subprocess.call(cmd,stdout=o,stderr=e)
        log('INDEPENDENT_CHECK_EXIT',command=cmd,returncode=rc)
        assert rc==0,script
    verify(preserved)
    save(C/'preserved_patient_artifacts_post.json',dict(checked=len(preserved),all_unchanged=True,records=preserved))
    save(RUN/'numeric_stages_complete.json',dict(status='M0-M4 NUMERICAL OUTPUTS COMPLETE / VISUAL AND CONTROLLER REVIEW PENDING',time=datetime.datetime.now(datetime.timezone.utc).isoformat(),background_models_completed=0,background_model_available_patients=0,carotid_10_disposition='USER_AUTHORIZED_TERMINATION / MODEL_NA',model_reruns=0,other_five_patients_recomputed=False,downstream_started=False))
    log('PRIMARY_ONLY_NUMERICAL_CHAIN_COMPLETE',model_reruns=0,old_patient_artifacts_unchanged=len(preserved))
    print('NUMERICAL_CHAIN_COMPLETE; visual QA and controller interpretation pending',flush=True)
if __name__=='__main__':
    try:main()
    except Exception as e:
        log('PRIMARY_ONLY_CONTINUATION_RETURN',error=str(e),model_reruns=0)
        if C.exists():save(C/'return.json',dict(error=str(e),time=datetime.datetime.now(datetime.timezone.utc).isoformat()))
        raise

"""Continue only the already-authorized remaining stages after the existing model exits.

Does not start/retry the model, change parameters, or issue scientific acceptance.
"""
import json,os,sys,time,subprocess,datetime
from HUMAN_GSE253902_RNA_ADT_resume_v1a import ROOT,RUN,run_r,save,log

os.chdir(ROOT)
sentinel=RUN/'tail_continuation_started.json'
save(sentinel,dict(pid=os.getpid(),started_at=datetime.datetime.now(datetime.timezone.utc).isoformat(),scope='Existing background patient 4 -> remaining M3/M4 -> deterministic QA; no new model call'))
try:
    native_pid=json.loads((RUN/'background_4_pid.json').read_text())['pid']
    receipt=RUN/'patients/carotid_10/M2_receipt.json'
    log('TAIL_WAIT_EXISTING_NATIVE_MODEL',native_pid=native_pid,new_model_call=False)
    # Wait for the wrapper's EXIT record, not merely a partially-written receipt.
    while True:
        events=[json.loads(s) for s in (RUN/'execution.jsonl').read_text(encoding='utf-8').splitlines() if s.strip()]
        done=[e for e in events if e['event']=='EXIT' and e.get('stage')=='background' and e.get('args')==['4']]
        if done:
            assert done[-1]['returncode']==0 and receipt.exists(),'Native process ended without an applicable receipt'
            break
        time.sleep(20)
    for stage,args,expected in [('gate',['M2'],RUN/'M2_all_pass.json'),('scores',['4'],RUN/'patients/carotid_10/M3_receipt.json'),('comparisons',['4'],RUN/'patients/carotid_10/M4_receipt.json'),('collect',[],RUN/'aggregation_receipt.json')]:
        if not expected.exists():run_r(stage,*args)
    for script,arg in [('HUMAN_GSE253902_RNA_ADT_verify_v1a.py','full'),('HUMAN_GSE253902_RNA_ADT_verify_results_v1a.py',None)]:
        command=[sys.executable,'scripts/atlas/'+script]+([arg] if arg else [])
        tag=script.removesuffix('.py')+('_'+arg if arg else '')
        with (RUN/(tag+'.stdout')).open('xb') as o,(RUN/(tag+'.stderr')).open('xb') as e:
            rc=subprocess.call(command,stdout=o,stderr=e)
        log('INDEPENDENT_CHECK_EXIT',command=command,returncode=rc)
        assert rc==0,script
    save(RUN/'numeric_stages_complete.json',dict(status='M0-M4 NUMERICAL OUTPUTS COMPLETE / VISUAL AND CONTROLLER REVIEW PENDING',time=datetime.datetime.now(datetime.timezone.utc).isoformat(),downstream_started=False))
    log('TAIL_COMPLETE_STOP',scientific_acceptance=False)
except Exception as e:
    log('TAIL_RETURN_ENGINEERING_CHECK_REQUIRED',error=str(e))
    save(RUN/'tail_return.json',dict(status='RETURN / CONTINUATION NOT COMPLETE',error=str(e)))
    raise

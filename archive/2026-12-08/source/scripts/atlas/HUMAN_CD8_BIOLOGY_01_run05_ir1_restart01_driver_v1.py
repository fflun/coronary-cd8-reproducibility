"""Path/provenance adapter only; calls immutable IR1 v2 numerical and delivery code."""
from pathlib import Path
import sys,json,base64,time
sys.dont_write_bytecode=True
import HUMAN_CD8_BIOLOGY_01_run05_ir1_workflow_v2 as w
import HUMAN_CD8_BIOLOGY_01_run05_ir1_io_v1 as io
ROOT=w.ROOT;OLD=w.PRE;NEW=ROOT/w.REL/'resume01_ir1_restart01'
AUTH=ROOT/'results/tables/HUMAN-CD8-BIOLOGY-01-RESUME-01-IR1_restart01_authorization_freeze_v1.json'
w.PRE=NEW
w.REPORT=ROOT/'reports/HUMAN-CD8-BIOLOGY-01_run05_ir1_restart01_executor_evidence_v1.md'
def prepare():
    assert not NEW.exists() and not w.REPORT.exists()
    f=w.read(AUTH);book=ROOT/f['taskbook']['path'];assert io.sha(book)==f['taskbook']['sha256']=='e1fdf346fd25a1f54d84fa6134369dc4a22f362d11b1346f9d43c8b455ed40cf'
    lock=OLD/'implementation_lock.json';assert io.sha(lock)==f['implementation_lock_sha256']
    for x in w.read(lock)['files']:
        p=ROOT/x['path'];assert p.stat().st_size==x['bytes'] and io.sha(p)==x['sha256']
    records=[]
    for x in w.read(OLD/'input_pre.json'):
        p=ROOT/x['path']
        if x['path']=='STATUS.md':
            a=f['status_transition'];assert x['sha256']==a['previous_execution_sha256'];assert io.sha(p)==a['current_sha256'] and p.stat().st_size==a['current_bytes'];records.append(w.rec(p))
        else:
            assert io.sha(p)==x['sha256'] and p.stat().st_size==x['bytes'];records.append(x)
    # Preserve sealed packages and the executed recheck, without re-auditing science.
    for mp in [OLD/'return_manifest.json',ROOT/'reports/diagnostics/2026-09-10_connection_recheck01/manifest.json']:
        for x in w.read(mp):
            p=ROOT/x['path'];assert io.sha(p)==x['sha256'] and p.stat().st_size==x['bytes']
    NEW.mkdir()
    records += [w.rec(AUTH),w.rec(book)]
    io.save(NEW/'input_pre.json',records);io.save(NEW/'STATUS_authorized_transition.json',f['status_transition'])
    io.save(NEW/'implementation_lock.json',w.read(lock));io.save(NEW/'preflight_pass.json',w.read(OLD/'preflight_pass.json'))
    io.save(NEW/'driver_pre_numeric_lock.json',dict(driver=w.rec(Path(__file__).resolve()),adopted_lock_sha256=io.sha(lock),scope='PATH_AND_ADMINISTRATIVE_PROVENANCE_ONLY',locked_code_modified=False,report=w.REPORT.relative_to(ROOT).as_posix(),restart_freeze=w.rec(AUTH)))
    print('MINIMAL LOCAL PATH/STATUS ADOPTION PASS')
def refresh_launch():
    assert io.sha(Path(__file__).resolve())==w.read(NEW/'driver_pre_numeric_lock.json')['driver']['sha256']
    paths=[NEW/'implementation_lock.json',NEW/'preflight_pass.json']
    payload=[dict(name=p.name,data=base64.b64encode(p.read_bytes()).decode(),sha256=io.sha(p)) for p in paths]
    contract=w.read(ROOT/w.REL/'e2e_ir1_preflight01/logs/remote_invocation_contract.json')
    code=w.HEADER+'FILES='+repr(payload)+'\nCONTRACT='+repr(contract)+'\n'+r'''
import time,subprocess
from HUMAN_CD8_BIOLOGY_01_run05_ir1_io_v1 import stage_file,sha
from HUMAN_CD8_BIOLOGY_01_run05_ir1_remote_v2 import related,launch,RUN
assert not RUN.exists() and not related(),'UNKNOWN_RUN_OR_PROCESS_STOP'
for n in ['supervisor.stdout','supervisor.stderr']:
 assert not (pre/n).exists(),'SUPERVISOR_OUTPUT_CONFLICT'
for x in FILES:stage_file(pre/x['name'],base64.b64decode(x['data']),x['sha256'])
lock=json.loads((pre/'implementation_lock.json').read_text())
for x in lock['files']:
 p=root/x['path'];assert p.stat().st_size==x['bytes'] and sha(p)==x['sha256']
snap=root/'results/HUMAN_CD8_BIOLOGY_01_v1/run02/local_pre.json'
records=json.loads(snap.read_text());assert len(records)==49
for x in records:
 p=root/'results/HUMAN_CD8_BIOLOGY_01_v1/run02/inputs'/x['path'].replace('\\','/')
 assert p.suffix.lower()!='.rds' and p.stat().st_size==x['bytes'] and sha(p)==x['sha256']
available=int(next(x.split()[1] for x in pathlib.Path('/proc/meminfo').read_text().splitlines() if x.startswith('MemAvailable:')))*1024
assert available>32*1024**3 and len(os.sched_getaffinity(0))>=4,'RESOURCE_HOLD'
env=dict(os.environ,OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1',VECLIB_MAXIMUM_THREADS='1',NUMEXPR_NUM_THREADS='1')
p=subprocess.run(CONTRACT['argv'],cwd=root,env=env,capture_output=True,text=True)
assert p.returncode==0 and p.stdout==CONTRACT['stdout'] and p.stderr==CONTRACT['stderr'],'ENVIRONMENT_DRIFT'
started=launch()
for i in range(30):
 if (RUN/'logs/receipt.json').exists():break
 time.sleep(.1)
result=dict(refresh='PASS',host=socket.gethostname(),snapshot49_verified=True,implementation12_verified=True,environment_verified=True,MemAvailable=available,load=os.getloadavg(),supervisor=started)
for n in ['receipt.json','stage_M0.json','stage_RDS.json','exit.json']:
 p=RUN/'logs'/n
 if p.exists():result[n]=json.loads(p.read_text())
print(json.dumps(result))
'''
    result=w.request(code,'01_refresh_launch',60)
    io.save(NEW/'actual_launch_response.json',result)
    if 'receipt.json' in result:io.save(NEW/'science_receipt.json',result['receipt.json'])
    print(json.dumps(result))
if __name__=='__main__':
    cmd=sys.argv[1]
    if cmd=='prepare':prepare()
    elif cmd=='launch':refresh_launch()
    elif cmd=='status':w.status(sys.argv[2])
    elif cmd=='collect':w.collect()
    elif cmd=='render':w.render()
    elif cmd=='finalize':w.finalize()
    elif cmd=='return':w.seal_return(sys.argv[2])

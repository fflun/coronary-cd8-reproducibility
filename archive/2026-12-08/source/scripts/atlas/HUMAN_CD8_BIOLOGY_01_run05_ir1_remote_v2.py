"""Allowlisted server phases; no auto-retry; preflight never opens/hashes RDS."""
from pathlib import Path
import os,json,socket,hashlib,subprocess,base64,time
from HUMAN_CD8_BIOLOGY_01_run05_ir1_io_v1 import sha,save,process_identity
ROOT=Path('/home/data/t130627/coronary_Tcell/atlas')
PRE=ROOT/'results/HUMAN_CD8_BIOLOGY_01_v1/resume01_ir1_preflight';RUN=ROOT/'results/HUMAN_CD8_BIOLOGY_01_v1/run05'
def export(paths):return [dict(path=p.relative_to(ROOT).as_posix(),bytes=p.stat().st_size,sha256=sha(p),data=base64.b64encode(p.read_bytes()).decode()) for p in paths]
def related():
    result=[]
    for p in Path('/proc').glob('[0-9]*/cmdline'):
        try:
            b=p.read_bytes()
            if b'HUMAN_CD8_BIOLOGY_01_run05' in b and p.parent.name!=str(os.getpid()):result.append(p.parent.name)
        except OSError:pass
    return result
def preflight(contract):
    assert socket.gethostname()=='staru06-server' and Path.cwd()==ROOT
    assert not RUN.exists() and not related(),'UNKNOWN_RUN_OR_PROCESS'
    available=int(next(x.split()[1] for x in Path('/proc/meminfo').read_text().splitlines() if x.startswith('MemAvailable:')))*1024
    assert available>32*1024**3 and len(os.sched_getaffinity(0))>=4,'RESOURCE_HOLD'
    snap=ROOT/'results/HUMAN_CD8_BIOLOGY_01_v1/run02/local_pre.json'
    assert sha(snap)=='6f69dab379d3f8f0e383c494c491c76bcb2a4e7a1aafc8e194d4fae07859e781'
    records=json.loads(snap.read_text());assert len(records)==49
    for x in records:
        p=ROOT/'results/HUMAN_CD8_BIOLOGY_01_v1/run02/inputs'/x['path'].replace('\\','/')
        assert p.suffix.lower()!='.rds' and p.stat().st_size==x['bytes'] and sha(p)==x['sha256'],str(p)
    env=dict(os.environ,**{k:'1' for k in ['OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','VECLIB_MAXIMUM_THREADS','NUMEXPR_NUM_THREADS']})
    p=subprocess.run(contract['argv'],cwd=ROOT,env=env,capture_output=True,text=True)
    save(PRE/'environment_v2.json',dict(argv=contract['argv'],exit_code=p.returncode,stdout=p.stdout,stderr=p.stderr))
    assert p.returncode==0 and p.stdout==contract['stdout'] and p.stderr==contract['stderr'],'ENVIRONMENT_DRIFT'
    argv=['/usr/local/bin/Rscript','-e','source("scripts/atlas/HUMAN_CD8_BIOLOGY_01_run05_ir1_toy_v2.R",encoding="UTF-8")']
    p=subprocess.run(argv,cwd=ROOT,env=env,capture_output=True)
    (PRE/'toy_v2.stdout').write_bytes(p.stdout);(PRE/'toy_v2.stderr').write_bytes(p.stderr);save(PRE/'toy_exit_v2.json',dict(exit_code=p.returncode,argv=argv))
    assert p.returncode==0,'TOY_FAIL'
    result=dict(status='PASS',host=socket.gethostname(),science_snapshots=49,RDS_reads=0,MemAvailable=available,load=os.getloadavg(),toy=json.loads((PRE/'parallel_toy_result_v2.json').read_text()))
    save(PRE/'remote_preflight_v2.json',result)
    return dict(result=result,artifacts=export([p for p in PRE.iterdir() if p.is_file()]))
def launch():
    assert not RUN.exists() and not related(),'EXISTING_OR_UNKNOWN_RUN_NO_POPEN'
    lock=json.loads((PRE/'implementation_lock.json').read_text())
    for x in lock['files']:
        if x.get('location')=='local_only':continue
        p=ROOT/x['path'];assert p.stat().st_size==x['bytes'] and sha(p)==x['sha256']
    assert json.loads((PRE/'preflight_pass.json').read_text())['status']=='PASS'
    out=(PRE/'supervisor.stdout').open('xb');err=(PRE/'supervisor.stderr').open('xb')
    p=subprocess.Popen(['python3','scripts/atlas/HUMAN_CD8_BIOLOGY_01_run05_ir1_supervise_v2.py'],cwd=ROOT,stdin=subprocess.DEVNULL,stdout=out,stderr=err,start_new_session=True)
    return dict(supervisor_pid=p.pid,started=True)
def status():
    z=dict(run_exists=RUN.exists(),related_processes=related())
    for n in ['receipt.json','exit.json','completion.json','resource_summary.json']:
        p=RUN/'logs'/n
        if p.exists():z[n]=json.loads(p.read_text())
    for n in ['process.stdout','process.stderr']:
        p=RUN/'logs'/n
        if p.exists():z[n]=p.read_text(errors='replace')[-5000:]
    z['tables']=len(list((RUN/'tables').glob('*.csv')))
    return z
def collect():
    receipt=json.loads((RUN/'logs/receipt.json').read_text());ended=json.loads((RUN/'logs/exit.json').read_text());process_identity(receipt,ended)
    # The owned supervisor exits after writing resource summary. No active scientific writer may remain.
    assert (RUN/'logs/resource_summary.json').exists()
    paths=[p for p in RUN.rglob('*') if p.is_file()]
    assert not any(p.suffix.lower()=='.rds' for p in paths)
    before=[(str(p),p.stat().st_size,p.stat().st_mtime_ns) for p in paths]
    files=export(paths)
    assert before==[(str(p),p.stat().st_size,p.stat().st_mtime_ns) for p in paths],'FILE_CHANGED_DURING_COLLECTION'
    return dict(process=process_identity(receipt,ended),files=files)

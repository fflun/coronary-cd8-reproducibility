"""Allowlisted original endpoint; bounded stage/preflight/launch/status/collection, no credentials."""
from pathlib import Path
import sys,json,hashlib,subprocess,base64,difflib
sys.dont_write_bytecode=True
ROOT=Path(__file__).resolve().parents[2];PRE=ROOT/'results/HUMAN_CD8_BIOLOGY_01_v1/resume01_preflight'
REMOTE='/home/data/t130627/coronary_Tcell/atlas'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def save(p,x):
    with p.open('x',encoding='utf-8') as f:json.dump(x,f,ensure_ascii=False,indent=2)
def ssh(code,label,timeout=60):
    assert not (PRE/(label+'.stdout')).exists(),'No blind duplicate invocation'
    p=subprocess.run(['ssh','-p','8061','-o','BatchMode=yes','-o','ConnectTimeout=12','-o','ServerAliveInterval=10','t130627@biotrainee.cn','python3 -'],input=code.encode(),capture_output=True,timeout=timeout)
    (PRE/(label+'.stdout')).write_bytes(p.stdout);(PRE/(label+'.stderr')).write_bytes(p.stderr)
    save(PRE/(label+'.json'),{'exit_code':p.returncode});print(p.stdout.decode(errors='replace'));print(p.stderr.decode(errors='replace'))
    assert p.returncode==0,'Remote failure: inspect evidence, never blindly relaunch'
    return json.loads(p.stdout)
HEADER="""
import pathlib,os,json,socket,hashlib,base64,subprocess,time
root=pathlib.Path('/home/data/t130627/coronary_Tcell/atlas');pre=root/'results/HUMAN_CD8_BIOLOGY_01_v1/resume01_preflight';run=root/'results/HUMAN_CD8_BIOLOGY_01_v1/run05'
assert socket.gethostname()=='staru06-server'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def save(p,x):
 with p.open('x') as f:json.dump(x,f,indent=2)
"""
def stage_preflight():
    files=list((ROOT/'scripts/atlas').glob('HUMAN_CD8_BIOLOGY_01_run05_*'))
    records=[{'path':p.relative_to(ROOT).as_posix(),'bytes':p.stat().st_size,'sha256':sha(p)} for p in files]
    payload=[dict(x,data=base64.b64encode((ROOT/x['path']).read_bytes()).decode()) for x in records]
    contract=json.loads((ROOT/'results/HUMAN_CD8_BIOLOGY_01_v1/e2e_ir1_preflight01/logs/remote_invocation_contract.json').read_text())
    code=HEADER+'\nFILES='+repr(payload)+'\nCONTRACT='+repr(contract)+'\n'+r'''
assert not pre.exists() and not run.exists(),'Existing remote output STOP'
active=[]
for p in pathlib.Path('/proc').glob('[0-9]*/cmdline'):
 try:
  b=p.read_bytes()
  if b'HUMAN_CD8_BIOLOGY_01_run05_' in b:active.append(p.parent.name)
 except OSError:pass
assert not active,active
available=int(next(x.split()[1] for x in pathlib.Path('/proc/meminfo').read_text().splitlines() if x.startswith('MemAvailable:')))*1024
assert available>32*1024**3 and len(os.sched_getaffinity(0))>=4,'RESOURCE_HOLD'
pre.mkdir()
for x in FILES:
 p=root/x['path'];assert not p.exists()
 with p.open('xb') as f:f.write(base64.b64decode(x['data']))
 assert p.stat().st_size==x['bytes'] and sha(p)==x['sha256']
snap=root/'results/HUMAN_CD8_BIOLOGY_01_v1/run02/local_pre.json'
assert sha(snap)=='6f69dab379d3f8f0e383c494c491c76bcb2a4e7a1aafc8e194d4fae07859e781'
records=json.loads(snap.read_text());assert len(records)==49
for x in records:
 p=root/'results/HUMAN_CD8_BIOLOGY_01_v1/run02/inputs'/x['path'].replace('\\','/')
 assert p.suffix.lower()!='.rds' and p.stat().st_size==x['bytes'] and sha(p)==x['sha256'],str(p)
env=dict(os.environ,**{k:'1' for k in ['OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','VECLIB_MAXIMUM_THREADS','NUMEXPR_NUM_THREADS']})
p=subprocess.run(CONTRACT['argv'],cwd=root,env=env,capture_output=True,text=True)
save(pre/'environment_probe.json',dict(argv=CONTRACT['argv'],stdout=p.stdout,stderr=p.stderr,exit_code=p.returncode))
assert p.returncode==0 and p.stdout==CONTRACT['stdout'] and p.stderr==CONTRACT['stderr'],'ENVIRONMENT_DRIFT'
argv=['/usr/local/bin/Rscript','-e','source("scripts/atlas/HUMAN_CD8_BIOLOGY_01_run05_toy_v1.R",encoding="UTF-8")']
p=subprocess.run(argv,cwd=root,env=env,capture_output=True)
(pre/'parallel_toy.stdout').write_bytes(p.stdout);(pre/'parallel_toy.stderr').write_bytes(p.stderr)
save(pre/'parallel_toy_exit.json',dict(exit_code=p.returncode,argv=argv))
assert p.returncode==0,'TOY_FAIL'
toy=json.loads((pre/'parallel_toy_result.json').read_text());assert toy['status']=='PASS'
result=dict(status='REMOTE_PREFLIGHT_PASS',frozen_science_inputs=49,RDS_reads=0,MemAvailable=available,load=os.getloadavg(),actual_toy=toy,staged=[{k:v for k,v in x.items() if k!='data'} for x in FILES])
save(pre/'remote_preflight.json',result)
print(json.dumps(dict(result=result,artifacts=[dict(path=p.name,data=base64.b64encode(p.read_bytes()).decode(),sha256=sha(p)) for p in pre.iterdir() if p.is_file()])))
'''
    result=ssh(code,'stage_preflight',90)
    for x in result['artifacts']:
        p=PRE/('remote_'+x['path']);p.write_bytes(base64.b64decode(x['data']));assert sha(p)==x['sha256']
    lock={'status':'IMPLEMENTATION_LOCK_BEFORE_REAL_VALUES','files':records,'authority_sha256':'a80b39cb001bddbc8c4079f0c9949390b2b067db5265c8d2a118c4d46fd6872f','workers':4,'internal_threads':1,'memory_limit':16*1024**3,'no_science_rule_change':True}
    save(PRE/'implementation_lock.json',lock)
    save(PRE/'preflight_pass.json',{'status':'PASS','remote_result':result['result']['status'],'local_API_parse':'PASS','RDS_reads':0})
def launch():
    assert json.loads((PRE/'preflight_pass.json').read_text())['status']=='PASS'
    paths=[PRE/'implementation_lock.json',PRE/'preflight_pass.json',ROOT/'reports/tasks/HUMAN-CD8-BIOLOGY-01-RESUME-01_executor_task_v1.md',ROOT/'results/tables/HUMAN-CD8-BIOLOGY-01-RESUME-01_authorization_freeze_v1.json']
    payload=[dict(name=p.name,data=base64.b64encode(p.read_bytes()).decode(),sha256=sha(p)) for p in paths]
    code=HEADER+'\nFILES='+repr(payload)+'\n'+r'''
assert not run.exists()
for x in FILES:
 p=pre/x['name'];assert not p.exists()
 with p.open('xb') as f:f.write(base64.b64decode(x['data']))
 assert sha(p)==x['sha256']
out=(pre/'supervisor.stdout').open('xb');err=(pre/'supervisor.stderr').open('xb')
p=subprocess.Popen(['python3','scripts/atlas/HUMAN_CD8_BIOLOGY_01_run05_supervise_v1.py'],cwd=root,stdin=subprocess.DEVNULL,stdout=out,stderr=err,start_new_session=True)
print(json.dumps(dict(supervisor_pid=p.pid,launched=True,run05=str(run))))
'''
    ssh(code,'launch',30)
def status(label):
    code=HEADER+r'''
z={}
for name in ['receipt.json','exit.json','completion.json','resource_summary.json']:
 p=run/'logs'/name
 if p.exists():z[name]=json.loads(p.read_text())
for name in ['process.stdout','process.stderr']:
 p=run/'logs'/name
 if p.exists():z[name]=p.read_text(errors='replace')[-5000:]
z['tables']=len(list((run/'tables').glob('*.csv')))
print(json.dumps(z))
'''
    return ssh(code,label,30)
if __name__=='__main__':
    if sys.argv[1]=='preflight':stage_preflight()
    elif sys.argv[1]=='launch':launch()
    elif sys.argv[1]=='status':status(sys.argv[2])

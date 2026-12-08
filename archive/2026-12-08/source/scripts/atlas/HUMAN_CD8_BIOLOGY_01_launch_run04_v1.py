"""One authorized science launch after local ENTRY/PKEY checks; no input staging."""
import pathlib,json,hashlib,subprocess
ROOT=pathlib.Path(__file__).resolve().parents[2];RUN=ROOT/'results/HUMAN_CD8_BIOLOGY_01_v1/run04';LOG=RUN/'logs'
assert json.loads((LOG/'fixture_preflight.json').read_text(encoding='utf-8'))['exit_code']==0
script=ROOT/'scripts/atlas/HUMAN_CD8_BIOLOGY_01_executor_run04_v1.R'
code=script.read_text(encoding='utf-8');assert hashlib.sha256(script.read_bytes()).hexdigest()==json.loads((LOG/'entry_arguments.json').read_text(encoding='utf-8'))['science_sha256']
assert not (LOG/'launch.stdout').exists()
remote=r'''
import pathlib,os,json,socket,subprocess,hashlib
root=pathlib.Path('/home/data/t130627/coronary_Tcell/atlas');run=root/'results/HUMAN_CD8_BIOLOGY_01_v1/run04'
assert socket.gethostname()=='staru06-server'
assert not run.exists(),'Existing remote run04: RETURN'
active=[]
for p in pathlib.Path('/proc').glob('[0-9]*/cmdline'):
 try:
  b=p.read_bytes()
  if b'HUMAN_CD8_BIOLOGY_01_executor_run' in b and b'Rscript' in b:active.append(p.parent.name)
 except (OSError,PermissionError):pass
assert not active,('conflicting processes',active)
script=root/'scripts/atlas/HUMAN_CD8_BIOLOGY_01_executor_run04_v1.R';assert not script.exists()
logs=run/'logs';logs.mkdir(parents=True)
with script.open('x',encoding='utf-8',newline='') as f:f.write(CODE)
def record(p):return dict(path=str(p),bytes=p.stat().st_size,sha256=hashlib.sha256(p.read_bytes()).hexdigest())
prior=[record(p) for d in ['tables','logs'] for p in (root/'results/HUMAN_CD8_BIOLOGY_01_v1/run02'/d).rglob('*') if p.is_file()]
with (logs/'old_remote_run02_pre.json').open('x') as f:json.dump(prior,f,indent=2)
with (logs/'launch_environment.json').open('x') as f:json.dump(dict(host=socket.gethostname(),workers=1,internal_threads=1,memory_budget_GB=8,reason='Small extracted matrices; sequential dependency and shared server load; no duplicate RDS load',load=os.getloadavg(),input_run='run02',output_run='run04',staging=False),f,indent=2)
out=(logs/'analysis.stdout').open('xb');err=(logs/'analysis.stderr').open('xb')
p=subprocess.Popen(['/usr/bin/time','-v','Rscript','--vanilla',str(script)],stdin=subprocess.DEVNULL,stdout=out,stderr=err,start_new_session=True,env=dict(os.environ,OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1'))
receipt=dict(pid=p.pid,script_sha256=record(script)['sha256'],science_started=True)
with (logs/'launch_receipt.json').open('x') as f:json.dump(receipt,f,indent=2)
print(json.dumps(receipt))
'''
payload='CODE='+repr(code)+'\n'+remote
with (LOG/'launch.stdout').open('xb') as out,(LOG/'launch.stderr').open('xb') as err:
 p=subprocess.run(['ssh','-o','BatchMode=yes','-o','ConnectTimeout=10','-o','ServerAliveInterval=10','-o','ServerAliveCountMax=2','-p','8061','t130627@biotrainee.cn','python3 -'],input=payload.encode('utf-8'),stdout=out,stderr=err,timeout=60)
with (LOG/'local_launch_result.json').open('x',encoding='utf-8') as f:json.dump(dict(returncode=p.returncode),f)
print((LOG/'launch.stdout').read_text(encoding='utf-8'));print((LOG/'launch.stderr').read_text(encoding='utf-8'))
assert p.returncode==0,'Launch response uncertain or failed: read-only diagnosis; DO NOT RERUN'

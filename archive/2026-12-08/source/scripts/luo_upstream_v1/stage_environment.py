from pathlib import Path
import base64,json,hashlib,shutil
from transport import ROOT,RUN,request
RUN.mkdir(parents=True,exist_ok=True)
snap=RUN/'administrative_before';snap.mkdir(exist_ok=False)
for fn in ['PROJECT_CURRENT.md','STATUS.md']:shutil.copy2(ROOT/fn,snap/fn)
payload={}
for p in [ROOT/'scripts/luo_upstream_v1/environment.R',*(RUN/'package_cache').iterdir()]:
 if p.is_file():
  name=p.name if p.suffix=='.R' else 'package_cache/'+p.name
  payload[name]={'data':base64.b64encode(p.read_bytes()).decode(),'sha256':hashlib.sha256(p.read_bytes()).hexdigest()}
code="""import os,socket,json,base64,hashlib,subprocess
from pathlib import Path
assert socket.gethostname()=='staru06-server' and os.getuid()==1280
r=Path('/home/data/t130627/coronary_Tcell/atlas/results/LUO_UPSTREAM_RECOMPUTE_v1/run01')
assert not r.exists(),'EXISTING_RUN_CHECK_RECEIPTS_NO_RESTART'
r.mkdir(parents=True)
payload=PAYLOAD
for name,x in payload.items():
 p=r/name;p.parent.mkdir(parents=True,exist_ok=True);b=base64.b64decode(x['data']);assert hashlib.sha256(b).hexdigest()==x['sha256'];p.write_bytes(b)
supervisor='''import os,subprocess,json,time,resource
from pathlib import Path
r=Path(__file__).parent
resource.setrlimit(resource.RLIMIT_AS,(16*1024**3,16*1024**3))
env=dict(os.environ,OMP_NUM_THREADS='2',OPENBLAS_NUM_THREADS='2',MKL_NUM_THREADS='2',NUMBA_NUM_THREADS='1',MAKEFLAGS='-j2')
with (r/'environment_stdout.log').open('x') as o,(r/'environment_stderr.log').open('x') as e:
 p=subprocess.Popen(['/usr/local/bin/Rscript',str(r/'environment.R'),str(r)],stdout=o,stderr=e,env=env,cwd=r)
 (r/'environment_pid.json').write_text(json.dumps({'pid':p.pid,'start':time.time()}))
 rc=p.wait()
(r/'environment_exit.json').write_text(json.dumps({'exit_code':rc,'end':time.time()}))
'''
(r/'environment_supervisor.py').write_text(supervisor)
with (r/'environment_supervisor_stdout.log').open('x') as o,(r/'environment_supervisor_stderr.log').open('x') as e:
 p=subprocess.Popen(['/usr/bin/python3',str(r/'environment_supervisor.py')],stdout=o,stderr=e,cwd=r,start_new_session=True)
(r/'environment_launch.json').write_text(json.dumps({'pid':p.pid,'environment_only':True}))
print(json.dumps({'supervisor_pid':p.pid,'environment_only':True,'run':str(r)}))
""".replace('PAYLOAD',repr(payload))
out=request('stage_environment01',code,180)
(RUN/'stage_environment_receipt.json').write_bytes(out)
print(out.decode())

"""Upload named files and start a single, bounded stage with exclusive receipts."""
from pathlib import Path
import base64,json,hashlib,sys
from transport import ROOT,RUN,request
spec=json.loads(Path(sys.argv[1]).read_text(encoding='utf-8'))
payload={}
for dst,src in spec['files'].items():
 p=ROOT/src;b=p.read_bytes();payload[dst]={'data':base64.b64encode(b).decode(),'sha256':hashlib.sha256(b).hexdigest()}
code="""import os,socket,json,base64,hashlib,subprocess
from pathlib import Path
assert socket.gethostname()=='staru06-server' and os.getuid()==1280
r=Path('/home/data/t130627/coronary_Tcell/atlas/results/LUO_HARMONY_MARKER_STABILITY_v1/run01')
assert r.is_dir()
spec=SPEC
phase=spec['phase'];assert not (r/(phase+'_launch.json')).exists(),'EXISTING_STAGE_NO_RESTART'
if spec.get('requires'):
 for n in spec['requires']:assert (r/n).exists(),n
payload=PAYLOAD
for name,x in payload.items():
 p=r/name;b=base64.b64decode(x['data']);assert hashlib.sha256(b).hexdigest()==x['sha256']
 if p.exists():assert p.read_bytes()==b,'EXISTING_FILE_DIFFERS '+name
 else:p.parent.mkdir(parents=True,exist_ok=True);p.write_bytes(b)
supervisor='''import os,subprocess,json,time,resource
from pathlib import Path
r=Path(__file__).parent
resource.setrlimit(resource.RLIMIT_AS,(24*1024**3,24*1024**3))
os.sched_setaffinity(0,sorted(os.sched_getaffinity(0))[:4])
env=dict(os.environ,OMP_NUM_THREADS='4',OPENBLAS_NUM_THREADS='4',MKL_NUM_THREADS='4',NUMBA_NUM_THREADS='1',MAKEFLAGS='-j2',RETICULATE_PYTHON='/home/data/t130627/coronary_Tcell/atlas/results/HUMAN_CD8_PAGA_DPT_01_v1/private_env/bin/python')
phase=PHASE_VALUE
with (r/(phase+'_stdout.log')).open('x') as o,(r/(phase+'_stderr.log')).open('x') as e:
 p=subprocess.Popen(COMMAND,stdout=o,stderr=e,env=env,cwd=r)
 (r/(phase+'_pid.json')).write_text(json.dumps({'pid':p.pid,'start':time.time()}))
 rc=p.wait()
(r/(phase+'_exit.json')).write_text(json.dumps({'exit_code':rc,'end':time.time()}))
'''.replace('PHASE_VALUE',repr(phase)).replace('COMMAND',repr(spec['command']))
(r/(phase+'_supervisor.py')).write_text(supervisor)
with (r/(phase+'_supervisor_stdout.log')).open('x') as o,(r/(phase+'_supervisor_stderr.log')).open('x') as e:
 p=subprocess.Popen(['/usr/bin/python3',str(r/(phase+'_supervisor.py'))],stdout=o,stderr=e,cwd=r,start_new_session=True)
(r/(phase+'_launch.json')).write_text(json.dumps({'pid':p.pid,'phase':phase}))
print(json.dumps({'supervisor_pid':p.pid,'phase':phase,'files':{k:v['sha256'] for k,v in payload.items()}}))
""".replace('SPEC',repr(spec)).replace('PAYLOAD',repr(payload))
out=request(spec['label'],code,180);(RUN/(spec['label']+'_receipt.json')).write_bytes(out);print(out.decode())

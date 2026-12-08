import base64,json
from pathlib import Path
from HUMAN_CD8_LUO_function_transport import ROOT,RUN,REMOTE,request
files={'environment.R':(ROOT/'scripts/atlas/HUMAN_CD8_LUO_function_environment.R').read_bytes(),'metadata.csv':(ROOT/'results/HUMAN_CD8_LUO_STATE_ANNOTATION_REPLICATION_01_v1/run01/remote/cell_scores.csv').read_bytes(),'parent_config.json':(ROOT/'results/HUMAN_CD8_LUO_STATE_ANNOTATION_REPLICATION_01_v1/run01/config.json').read_bytes(),'taskbook.md':(RUN/'inputs/HUMAN-CD8-LUO-TARGET-FUNCTION-COMPARISON-01_executor_task.md').read_bytes()}
payload='FILES='+repr({k:base64.b64encode(v).decode() for k,v in files.items()})+'\nREMOTE='+repr(REMOTE)+'\n'+r'''
import os,socket,subprocess,json,base64
from pathlib import Path
assert socket.gethostname()=='staru06-server'
r=Path(REMOTE);r.mkdir(parents=True,exist_ok=False)
for name,b in FILES.items():(r/name).write_bytes(base64.b64decode(b))
supervisor="""import subprocess,json,os\nfrom pathlib import Path\nr=Path(__file__).parent\nos.environ.update(OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1')\nwith (r/'environment_stdout.log').open('w') as o,(r/'environment_stderr.log').open('w') as e:\n p=subprocess.Popen(['/usr/local/bin/Rscript',str(r/'environment.R'),str(r)],stdout=o,stderr=e,cwd=r)\n (r/'environment_pid.json').write_text(json.dumps({'pid':p.pid}))\n rc=p.wait()\n(r/'environment_exit.json').write_text(json.dumps({'exit_code':rc}))\n"""
(r/'environment_supervisor.py').write_text(supervisor)
with (r/'environment_supervisor_stdout.log').open('x') as o,(r/'environment_supervisor_stderr.log').open('x') as e:
 p=subprocess.Popen(['python3',str(r/'environment_supervisor.py')],stdout=o,stderr=e,cwd=r,start_new_session=True)
receipt={'status':'ENVIRONMENT_PREPARATION_STARTED','pid':p.pid,'science_started':False}
(r/'environment_launch.json').write_text(json.dumps(receipt));print(json.dumps(receipt))
'''
out=request('environment_stage01',payload,90);(RUN/'environment_launch.json').write_bytes(out);print(out.decode())

import base64,json,hashlib
from HUMAN_CD8_LUO_transport import ROOT,RUN,request
code=(ROOT/'scripts/atlas/HUMAN_CD8_LUO_run.R').read_bytes()
payload='CODE='+repr(base64.b64encode(code).decode())+'\n'+r'''
import os,json,socket,subprocess,base64,resource
from pathlib import Path
assert socket.gethostname()=='staru06-server'
run=Path('/home/data/t130627/coronary_Tcell/atlas/results/HUMAN_CD8_LUO_STATE_ANNOTATION_REPLICATION_01_v1/run01')
assert not (run/'launch.json').exists() and not (run/'science_started.json').exists(),'Already launched'
(run/'run_preflight_v1.R').write_bytes((run/'run.R').read_bytes())
(run/'run.R').write_bytes(base64.b64decode(CODE))
p=subprocess.run(['/usr/local/bin/Rscript',str(run/'run.R'),'preflight',str(run)],capture_output=True,text=True,timeout=45)
(run/'preflight_v2_stdout.log').write_text(p.stdout);(run/'preflight_v2_stderr.log').write_text(p.stderr)
assert p.returncode==0,(p.stdout,p.stderr)
supervisor="""import subprocess,json,resource,os\nfrom pathlib import Path\nr=Path(__file__).parent\nos.environ.update(OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1')\nresource.setrlimit(resource.RLIMIT_AS,(8*1024**3,8*1024**3))\nwith (r/'compute_stdout.log').open('w') as o,(r/'compute_stderr.log').open('w') as e:\n p=subprocess.Popen(['/usr/local/bin/Rscript',str(r/'run.R'),'compute',str(r)],stdout=o,stderr=e,cwd=r)\n (r/'model_pid.json').write_text(json.dumps({'pid':p.pid}))\n rc=p.wait()\n(r/'exit.json').write_text(json.dumps({'exit_code':rc}))\n"""
(run/'supervisor.py').write_text(supervisor)
with (run/'supervisor_stdout.log').open('x') as so,(run/'supervisor_stderr.log').open('x') as se:
 p=subprocess.Popen(['python3',str(run/'supervisor.py')],stdout=so,stderr=se,cwd=run,start_new_session=True)
receipt=dict(pid=p.pid,status='LAUNCHED',preflight='PASS')
(run/'launch.json').write_text(json.dumps(receipt));print(json.dumps(receipt))
'''
(RUN/'execution_code_freeze.json').write_text(json.dumps(dict(script_sha256=hashlib.sha256(code).hexdigest(),config_sha256=hashlib.sha256((RUN/'config.json').read_bytes()).hexdigest(),note='Independent QA formula adapted to inspected UCell 2.14 statistic before scientific run; official model unchanged.'),indent=2))
out=request('launch01',payload,90);(RUN/'launch_receipt.json').write_bytes(out);print(out.decode())

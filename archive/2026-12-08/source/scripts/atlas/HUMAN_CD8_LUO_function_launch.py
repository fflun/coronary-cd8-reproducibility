import sys,json,base64,hashlib
from HUMAN_CD8_LUO_function_transport import ROOT,RUN,REMOTE,request
phase,label=sys.argv[1:3]
assert phase in ['preflight','compute']
bb=(ROOT/'scripts/atlas/HUMAN_CD8_LUO_function_run.R').read_bytes()
payload='PHASE='+repr(phase)+'\nREMOTE='+repr(REMOTE)+'\nCODE='+repr(base64.b64encode(bb).decode())+'\n'+r'''
import os,json,base64,subprocess,socket,hashlib
from pathlib import Path
assert socket.gethostname()=='staru06-server';r=Path(REMOTE)
assert (r/'environment_exit.json').exists() and json.loads((r/'environment_exit.json').read_text())['exit_code']==0,'Environment not ready'
code=base64.b64decode(CODE)
if PHASE=='preflight':
 assert not (r/'preflight_launch.json').exists() and not (r/'science_started.json').exists(),'Existing preflight/science'
 (r/'run.R').write_bytes(code)
else:
 pfexit=r/('preflight_resume_exit.json' if (r/'preflight_resume_exit.json').exists() else 'preflight_exit.json')
 assert (r/'preflight.json').exists() and json.loads(pfexit.read_text())['exit_code']==0,'Preflight not passed'
 assert (r/'run.R').read_bytes()==code,'Changed science code after preflight'
 assert not (r/'launch.json').exists() and not (r/'science_started.json').exists(),'Already launched'
prefix='preflight' if PHASE=='preflight' else 'compute'
supervisor="""import subprocess,json,resource,os\nfrom pathlib import Path\nr=Path(__file__).parent\nos.environ.update(OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1')\nresource.setrlimit(resource.RLIMIT_AS,(8*1024**3,8*1024**3))\nwith (r/NAME_OUT).open('x') as o,(r/NAME_ERR).open('x') as e:\n p=subprocess.Popen(['/usr/local/bin/Rscript',str(r/'run.R'),PHASE_VALUE,str(r)],stdout=o,stderr=e,cwd=r)\n (r/PID_NAME).write_text(json.dumps({'pid':p.pid}))\n rc=p.wait()\n(r/EXIT_NAME).write_text(json.dumps({'exit_code':rc}))\n"""
supervisor=supervisor.replace('NAME_OUT',repr(prefix+'_stdout.log')).replace('NAME_ERR',repr(prefix+'_stderr.log')).replace('PHASE_VALUE',repr(PHASE)).replace('PID_NAME',repr('preflight_pid.json' if PHASE=='preflight' else 'model_pid.json')).replace('EXIT_NAME',repr('preflight_exit.json' if PHASE=='preflight' else 'exit.json'))
(r/(prefix+'_supervisor.py')).write_text(supervisor)
with (r/(prefix+'_supervisor_stdout.log')).open('x') as o,(r/(prefix+'_supervisor_stderr.log')).open('x') as e:
 p=subprocess.Popen(['python3',str(r/(prefix+'_supervisor.py'))],stdout=o,stderr=e,cwd=r,start_new_session=True)
receipt={'status':PHASE.upper()+'_LAUNCHED','pid':p.pid,'script_sha256':hashlib.sha256(code).hexdigest()}
(r/('preflight_launch.json' if PHASE=='preflight' else 'launch.json')).write_text(json.dumps(receipt));print(json.dumps(receipt))
'''
out=request(label,payload,90);(RUN/(label+'_receipt.json')).write_bytes(out);print(out.decode())

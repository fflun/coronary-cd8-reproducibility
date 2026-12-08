import base64,json
from HUMAN_CD8_LUO_function_transport import ROOT,RUN,REMOTE,request
files={n:(ROOT/'scripts/atlas'/p).read_bytes() for n,p in [('run.R','HUMAN_CD8_LUO_function_run.R'),('preflight_resume.R','HUMAN_CD8_LUO_function_preflight_resume.R')]}
payload='REMOTE='+repr(REMOTE)+'\nFILES='+repr({k:base64.b64encode(v).decode() for k,v in files.items()})+'\n'+r'''
import socket,json,base64,subprocess
from pathlib import Path
assert socket.gethostname()=='staru06-server';r=Path(REMOTE)
assert json.loads((r/'preflight_exit.json').read_text())['exit_code']==1
assert not (r/'science_started.json').exists() and not (r/'preflight_resume_exit.json').exists()
(r/'run_preflight_v1.R').write_bytes((r/'run.R').read_bytes())
for n,b in FILES.items():(r/n).write_bytes(base64.b64decode(b))
p=subprocess.run(['/usr/local/bin/Rscript',str(r/'preflight_resume.R'),str(r)],capture_output=True,timeout=45)
(r/'preflight_resume_stdout.log').write_bytes(p.stdout);(r/'preflight_resume_stderr.log').write_bytes(p.stderr)
(r/'preflight_resume_exit.json').write_text(json.dumps({'exit_code':p.returncode}))
print(json.dumps({'exit':p.returncode,'stdout':p.stdout.decode(errors='replace'),'stderr':p.stderr.decode(errors='replace'),'receipt':(r/'preflight.json').read_text() if (r/'preflight.json').exists() else None}))
'''
out=request('preflight_resume01',payload,65);(RUN/'preflight_resume_receipt.json').write_bytes(out);print(out.decode())

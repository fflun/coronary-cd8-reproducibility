"""Scoped R-startup diagnosis/repair; no scientific parameter changes."""
import json, sys, base64
import shutil
import HUMAN_GSE253903_C1_reference_composition_transport_v1 as c

def diagnose():
    payload=r'''
import subprocess,json,os
env=os.environ.copy();env.update(OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1')
code='print(Sys.getenv(c("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","R_LIBS_USER")));print(.libPaths());print(extSoftVersion()["BLAS"]);print(requireNamespace("RhpcBLASctl",quietly=TRUE))'
rows=[]
for opt in [[],['--vanilla']]:
 p=subprocess.run(['/usr/local/bin/Rscript']+opt+['-e',code],capture_output=True,text=True,env=env,timeout=20)
 rows.append(dict(options=opt,exit=p.returncode,stdout=p.stdout,stderr=p.stderr))
print(json.dumps(rows))
'''
    r=json.loads(c.t.request('ssh05_thread_diagnosis',payload));c.t.save(c.RUN/'thread_diagnosis.json',r);print(json.dumps(r,indent=2))

def launch(stage,label):
    assert stage in ['M0','analysis']
    if stage=='analysis':assert json.loads((c.RUN/'remote/M0/receipt.json').read_text())['status']=='ACTUAL_ENVIRONMENT_PASS'
    script=c.t.ROOT/f'scripts/atlas/HUMAN_GSE253903_C1_reference_composition_{stage}_v1.R'
    cfg=dict(root=c.REMOTE,stage=stage,script=script.name,data=base64.b64encode(script.read_bytes()).decode(),sha256=c.t.sha(script))
    payload='cfg='+repr(cfg)+'\n'+r'''
import os,json,time,subprocess,hashlib,base64
from pathlib import Path
root=Path(cfg['root']).resolve();w=root/cfg['stage']
if cfg['stage']=='M0':
 old=w;archive=root/'M0_startup_override_failed'
 assert old.resolve().parent==root and archive.resolve().parent==root
 assert json.loads((old/'exit.json').read_text())['exit']==1 and not archive.exists()
 pid=json.loads((old/'pid.json').read_text())['pid'];proc=Path('/proc')/str(pid)/'cmdline'
 assert not proc.exists() or str(old) not in proc.read_bytes().decode().replace('\x00',' ')
 old.rename(archive)
assert not w.exists(),'Existing stage; do not repeat'
w.mkdir();b=base64.b64decode(cfg['data']);assert hashlib.sha256(b).hexdigest()==cfg['sha256'];s=w/cfg['script'];s.write_bytes(b)
cmd=['/usr/local/bin/Rscript','--vanilla',str(s),str(root)]
supervisor=w/'supervisor.py'
supervisor.write_text("import os,subprocess,json,time\nfrom pathlib import Path\nw=Path(__file__).resolve().parent\nenv=os.environ.copy();env.update(OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1',R_LIBS_USER='/home/data/t130627/R_libs')\ncmd="+repr(cmd)+"\n(w/'start.json').write_text(json.dumps(dict(time=time.time(),command=cmd,supervisor_pid=os.getpid(),R_startup='--vanilla',R_LIBS_USER=env['R_LIBS_USER'])))\nwith (w/'run.stdout').open('wb') as o,(w/'run.stderr').open('wb') as e:\n p=subprocess.Popen(cmd,cwd=w,env=env,stdout=o,stderr=e)\n (w/'pid.json').write_text(json.dumps(dict(pid=p.pid)))\n rc=p.wait()\n(w/'exit.json').write_text(json.dumps(dict(exit=rc,time=time.time())))\n")
with (w/'supervisor.stdout').open('xb') as o,(w/'supervisor.stderr').open('xb') as e:p=subprocess.Popen(['python3',str(supervisor)],cwd=w,stdout=o,stderr=e,start_new_session=True)
r=dict(stage=cfg['stage'],supervisor_pid=p.pid,script_sha256=cfg['sha256'],command=cmd,time=time.time(),technical_repair='Bypass startup overrides with --vanilla; retain frozen package library; internal threads=1; no scientific change')
(w/'launch.json').write_text(json.dumps(r,indent=2));print(json.dumps(r))
'''
    r=json.loads(c.t.request(label,payload));c.t.save(c.RUN/(label+'.json'),r)
    if stage=='M0':
        old=c.RUN/'remote/M0';archive=c.RUN/'remote/M0_startup_override_failed'
        assert old.resolve().parent==(c.RUN/'remote').resolve() and not archive.exists()
        old.rename(archive)
    event=dict(r);event['remote_time']=event.pop('time')
    c.t.log('PHASE_LAUNCHED_VANILLA',**event);print(json.dumps(r,indent=2))

if __name__=='__main__':
    if sys.argv[1]=='diagnose':diagnose()
    elif sys.argv[1]=='launch':launch(sys.argv[2],sys.argv[3])

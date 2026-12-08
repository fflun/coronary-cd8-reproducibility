import HUMAN_GSE246315_paired_replication_control_v1a as c
import base64,json
s=c.ROOT/'scripts/atlas/HUMAN_GSE246315_paired_replication_v1b.R'
cfg=dict(root=c.REMOTE,script=s.name,data=base64.b64encode(s.read_bytes()).decode(),sha=c.sha(s))
payload='cfg='+repr(cfg)+'\n'+r'''
import os,json,subprocess,base64,hashlib,time,shutil
from pathlib import Path
r=Path(cfg['root']);assert json.loads((r/'exit.json').read_text())['exit']==1
assert 'invalid connection' in (r/'analysis.stderr').read_text()
assert not list((r/'analysis').iterdir()),'No model rerun allowed'
# Isolated synthetic gzip IO regression; no real model.
e=os.environ.copy();e.update(R_LIBS_USER='/home/data/t130627/R_libs',OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1')
test="p<-tempfile(fileext='.gz');z<-gzfile(p,'wt');writeLines(c('id,x','g1,3'),z);close(z);con<-gzfile(p,'rt');d<-read.csv(con);close(con);stopifnot(d$x==3);cat('SYNTHETIC_GZIP_IO_PASS')"
t=subprocess.run(['/usr/local/bin/Rscript','--vanilla','-e',test],capture_output=True,env=e,timeout=10);assert t.returncode==0
a=r/'execution_attempt1_io_failure';a.mkdir()
for n in ['analysis','analysis.stdout','analysis.stderr','supervisor.py','supervisor.stdout','supervisor.stderr','process.json','exit.json']: (r/n).rename(a/n)
b=base64.b64decode(cfg['data']);assert hashlib.sha256(b).hexdigest()==cfg['sha'];(r/cfg['script']).write_bytes(b)
receipt=dict(change='Explicitly open gzip connection rt before read.csv and close; no numeric rules changed',test_stdout=t.stdout.decode(),script_sha256=cfg['sha'],old_attempt_preserved=True,models_previously_started=0)
(r/'io_repair_v1b.json').write_text(json.dumps(receipt,indent=2))
cmd=['/usr/local/bin/Rscript','--vanilla',str(r/cfg['script']),str(r),'analysis']
s=r/'supervisor.py';s.write_text("import subprocess,os,json,time\nfrom pathlib import Path\nr=Path(__file__).resolve().parent\ne=os.environ.copy();e.update(OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1',R_LIBS_USER='/home/data/t130627/R_libs')\ncmd="+repr(cmd)+"\nwith (r/'analysis.stdout').open('xb') as o,(r/'analysis.stderr').open('xb') as err:\n p=subprocess.Popen(cmd,stdout=o,stderr=err,env=e,cwd=r)\n (r/'process.json').write_text(json.dumps(dict(pid=p.pid,command=cmd,start=time.time())))\n rc=p.wait()\n(r/'exit.json').write_text(json.dumps(dict(exit=rc,end=time.time())))\n")
with (r/'supervisor.stdout').open('xb') as o,(r/'supervisor.stderr').open('xb') as err:p=subprocess.Popen(['python3',str(s)],stdout=o,stderr=err,start_new_session=True)
print(json.dumps(dict(receipt=receipt,supervisor_pid=p.pid)))
'''
r=json.loads(c.t.request('ssh04_io_repair_resume',payload));c.put(c.RUN/'io_repair_v1b.json',r);c.t.log('IO_REPAIR_RESUME',**r);print(json.dumps(r,indent=2))

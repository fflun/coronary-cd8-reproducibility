"""One explicitly authorized normal reconnect to the original host; no retry."""
import subprocess,json,datetime,time
from pathlib import Path
from g314596_control import RUN,put
out=RUN/'recovery01';out.mkdir(exist_ok=False)
payload=r'''import os,json,subprocess
from pathlib import Path
b=Path('/home/data/t130627/coronary_Tcell')
paths=[b/'atlas/objects/atlas_CD8_only_provisional_v1.rds',b/'GSE314596_CD8_purified.rds',b/'atlas/results/HUMAN_GSE314596_FROZEN_AB_PROGRAM_01_v1']
code=".libPaths(c('/home/data/t130627/coronary_Tcell/atlas/results/HUMAN_GSE253903_CAI41_PROGRAM_ANALYSIS_01_v1/Rlib','/home/data/t130627/R_libs',.libPaths()));cat(R.version.string,'\\n');for(p in c('SeuratObject','Matrix','edgeR','limma','statmod','fgsea','BiocParallel','jsonlite','digest'))cat(p,if(requireNamespace(p,quietly=TRUE))as.character(packageVersion(p))else 'MISSING','\\n')"
e=os.environ.copy();e.update(OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1',R_LIBS_USER='/home/data/t130627/R_libs')
p=subprocess.run(['/usr/local/bin/Rscript','--vanilla','-e',code],capture_output=True,text=True,env=e,timeout=35)
print(json.dumps(dict(host=os.uname().nodename,paths=[dict(path=str(x),exists=x.exists(),bytes=x.stat().st_size if x.exists() else None) for x in paths],load=os.getloadavg(),cpu=os.cpu_count(),R_exit=p.returncode,stdout=p.stdout,stderr=p.stderr)))
'''
cmd=['ssh','-vv','-p','8061','-o','BatchMode=yes','-o','ConnectionAttempts=1','-o','ConnectTimeout=15','-o','StrictHostKeyChecking=yes','-o','UpdateHostKeys=no','t130627@biotrainee.cn','python3 -']
begin=datetime.datetime.now(datetime.timezone.utc).isoformat()
try:
 p=subprocess.run(cmd,input=payload.encode(),capture_output=True,timeout=55);stdout,stderr,rc=p.stdout,p.stderr,p.returncode;timeout=False
except subprocess.TimeoutExpired as e:
 stdout,stderr,rc=e.stdout or b'',e.stderr or b'',None;timeout=True
(out/'stdout.log').write_bytes(stdout);(out/'stderr.log').write_bytes(stderr)
s=stderr.decode(errors='replace');stage='REMOTE_EXEC' if 'Sending command:' in s else 'AUTHENTICATED' if 'Authenticated to ' in s else 'TCP' if 'Connection established' in s else 'DNS' if 'Could not resolve hostname' in s else 'UNKNOWN'
rec=dict(start=begin,end=datetime.datetime.now(datetime.timezone.utc).isoformat(),command=cmd,exit=rc,timeout=timeout,stage=stage,attempts=1,retry=False,prior_stop_preserved=True,explicit_denial=any(z in s for z in ['Permission denied','Host key verification failed','REMOTE HOST IDENTIFICATION HAS CHANGED']),expression_read=False)
if rc==0:rec['remote']=json.loads(stdout)
put(out/'receipt.json',rec);print(json.dumps(rec,ensure_ascii=False,indent=2))

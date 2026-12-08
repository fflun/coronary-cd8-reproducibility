"""Task-isolated reuse of approved transport; no existing analysis relaunch."""
import sys,json,base64,hashlib
from pathlib import Path
import HUMAN_GSE253903_feasibility_transport as t
ROOT=Path(__file__).resolve().parents[2]
RUN=ROOT/'results/HUMAN_GSE253903_CAI41_PROGRAM_ANALYSIS_01_v1'
REMOTE='/home/data/t130627/coronary_Tcell/atlas/results/HUMAN_GSE253903_CAI41_PROGRAM_ANALYSIS_01_v1'
RUN.mkdir(exist_ok=True);t.RUN=RUN;t.REMOTE=REMOTE
if __name__=='__main__':
    action=sys.argv[1]
    if action=='dependencies':
        code='cat(R.version.string,"\\n");for(p in c("Rcpp","BH","data.table","BiocParallel","ggplot2","cowplot","fastmatch","Matrix","scales","SeuratObject","jsonlite","digest")) cat(p,if(requireNamespace(p,quietly=TRUE)) as.character(packageVersion(p)) else "MISSING","\\n")'
        payload='code='+repr(code)+'\n'+'''import subprocess,json,shutil
r=subprocess.run(['/usr/local/bin/Rscript','-e',code],capture_output=True,text=True,timeout=35)
print(json.dumps(dict(exit=r.returncode,stdout=r.stdout,stderr=r.stderr,compiler=shutil.which('g++'))))
'''
        r=t.request('ssh02_dependency_probe',payload);(RUN/'dependencies.json').write_text(r);print(r)
    elif action=='stage':
        files=list((RUN/'inputs').glob('*'))+[RUN/'design_freeze.json',RUN/'resources/fgsea_1.36.2.tar.gz',RUN/'resources/fastmatch_1.1-8.tar.gz',RUN/'dependency_source_receipt.json']
        rows=[dict(path=str(p.relative_to(RUN)).replace('\\','/'),sha256=t.sha(p),data=base64.b64encode(p.read_bytes()).decode()) for p in files]
        payload='rootpath='+repr(REMOTE)+'\nrows='+repr(rows)+'\n'+'''import json,hashlib,base64
from pathlib import Path
root=Path(rootpath);out=[]
for x in rows:
 p=root/x['path'];p.parent.mkdir(parents=True,exist_ok=True);b=base64.b64decode(x['data']);assert hashlib.sha256(b).hexdigest()==x['sha256']
 if p.exists():assert p.read_bytes()==b
 else:p.write_bytes(b)
 out.append(dict(path=x['path'],bytes=len(b),sha256=x['sha256']))
print(json.dumps(out))
'''
        r=t.request('ssh03_stage_inputs_environment',payload);(RUN/'staging_receipt.json').write_text(r);print(r)
    elif action=='phase':t.phase(*sys.argv[2:])
    elif action=='final':
        payload='rootpath='+repr(REMOTE)+'\n'+'''import json,hashlib,time
from pathlib import Path
root=Path(rootpath);procs=[];art=[]
for phase in ['environment','environment_verify','analysis']:
 w=root/phase;pid=json.loads((w/'pid.json').read_text())['pid'];p=Path('/proc')/str(pid)/'cmdline';cmd=p.read_bytes().decode().replace('\\x00',' ') if p.exists() else ''
 procs.append(dict(phase=phase,pid=pid,task_process_running=str(w) in cmd,exit=json.loads((w/'exit.json').read_text())))
 for f in sorted(w.rglob('*')):
  if f.is_file():art.append(dict(path=str(f.relative_to(root)),bytes=f.stat().st_size,sha256=hashlib.file_digest(f.open('rb'),'sha256').hexdigest()))
assert not any(x['task_process_running'] for x in procs)
print(json.dumps(dict(time=time.time(),processes=procs,artifacts=art)))
'''
        r=t.request('ssh11_final_process_manifest',payload);(RUN/'remote_final_manifest.json').write_text(r);obj=json.loads(r);print(json.dumps(dict(processes=obj['processes'],artifacts=len(obj['artifacts']))))
    elif action=='status':t.status(sys.argv[2],sys.argv[3],len(sys.argv)>4 and sys.argv[4]=='collect')
    elif action=='snapshot':
        assert not (RUN/'CONNECTION_STOP.json').exists()
        t.RUN=RUN/'checks'/sys.argv[3];t.RUN.mkdir(parents=True,exist_ok=False)
        try:t.status(sys.argv[2],sys.argv[3],len(sys.argv)>4 and sys.argv[4]=='collect')
        except Exception:
            if (t.RUN/'CONNECTION_STOP.json').exists():
                (RUN/'CONNECTION_STOP.json').write_bytes((t.RUN/'CONNECTION_STOP.json').read_bytes())
            raise
    elif action=='probe':
        payload=r'''import os,json,subprocess,hashlib
from pathlib import Path
p=Path('/home/data/t130627/coronary_Tcell/atlas/results/HUMAN_GSE253903_CD8_ENTRY_STATE_01_v1/phase_b_run01/analysis/GSE253903_CD8_core_broad_working_v1.rds')
code='cat(R.version.string,"\\n");for(p in c("SeuratObject","Matrix","jsonlite","digest","fgsea","BiocParallel","data.table")) cat(p,if(requireNamespace(p,quietly=TRUE)) as.character(packageVersion(p)) else "MISSING","\\n")'
r=subprocess.run(['/usr/local/bin/Rscript','-e',code],capture_output=True,text=True,timeout=35)
print(json.dumps(dict(source_exists=p.exists(),bytes=p.stat().st_size if p.exists() else None,sha256=hashlib.file_digest(p.open('rb'),'sha256').hexdigest() if p.exists() else None,R_exit=r.returncode,R_stdout=r.stdout,R_stderr=r.stderr,load=os.getloadavg(),memory_available=[x for x in Path('/proc/meminfo').read_text().splitlines() if x.startswith('MemAvailable:')],no_expression_read=True)))
'''
        response=t.request('ssh01_environment_source_probe',payload)
        (RUN/'environment_source_probe.json').write_text(response,encoding='utf-8');print(response)

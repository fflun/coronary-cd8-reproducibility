"""Task-scoped transport. One SSH retry for temporary connection failure only."""
import base64, hashlib, json, os, shutil, subprocess, sys, time
from datetime import datetime, timezone
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
RUN = ROOT / 'results/HUMAN_GSE253903_INPUT_CD8_FEASIBILITY_01_v1/run01'
REMOTE = '/home/data/t130627/coronary_Tcell/atlas/results/HUMAN_GSE253903_INPUT_CD8_FEASIBILITY_01_v1/run01'
SSH = ['ssh','-vv','-p','8061','-o','BatchMode=yes','-o','ConnectionAttempts=1','-o','ConnectTimeout=15','-o','StrictHostKeyChecking=yes','-o','UpdateHostKeys=no','t130627@biotrainee.cn','python3 -']
sys.stdout.reconfigure(encoding='utf-8')
def now(): return datetime.now(timezone.utc).isoformat()
def sha(p):
    with Path(p).open('rb') as f: return hashlib.file_digest(f, 'sha256').hexdigest()
def save(p, x):
    with Path(p).open('x', encoding='utf-8') as f: json.dump(x, f, ensure_ascii=False, indent=2)
def log(event, **kwargs):
    r = dict(time=now(), event=event, **kwargs)
    with (RUN/'execution.jsonl').open('a',encoding='utf-8') as f: f.write(json.dumps(r,ensure_ascii=False)+'\n')
    print(json.dumps(r,ensure_ascii=False), flush=True)
def start():
    RUN.mkdir(parents=True,exist_ok=False)
    rows=[]
    for rel in ['AGENTS.md','PROJECT_CURRENT.md','STATUS.md','reports/HUMAN-OTHER-ARTERY-DATASET-INVENTORY-01.md']:
        p=ROOT/rel; rows.append(dict(path=rel,bytes=p.stat().st_size,sha256=sha(p)))
        if p.name in ['AGENTS.md','PROJECT_CURRENT.md','STATUS.md']: shutil.copy2(p,RUN/(p.name+'.start_snapshot'))
    save(RUN/'administrative_baseline.json',dict(time=now(),files=rows))
    log('START',analysis_started=False)
def request(label,payload):
    assert not (RUN/'CONNECTION_STOP.json').exists(), 'Connection attempts stopped; user recovery required'
    d=RUN/label; d.mkdir(exist_ok=False)
    for attempt in [1,2]:
        t=time.monotonic(); begin=now(); timedout=False
        try:
            p=subprocess.run(SSH,input=payload.encode(),capture_output=True,timeout=55)
            out,err,rc=p.stdout,p.stderr,p.returncode
        except subprocess.TimeoutExpired as e:
            out,err,rc=e.stdout or b'',e.stderr or b'',None; timedout=True
        (d/f'attempt{attempt}.stdout').write_bytes(out); (d/f'attempt{attempt}.stderr').write_bytes(err)
        s=err.decode(errors='replace'); stage='REMOTE_EXEC' if 'Sending command:' in s else 'AUTHENTICATED' if 'Authenticated to ' in s else 'KEX' if 'SSH2_MSG_KEXINIT' in s else 'TCP' if 'Connection established' in s else 'UNKNOWN'
        r=dict(start=begin,end=now(),seconds=time.monotonic()-t,argv=SSH,payload_sha256=hashlib.sha256(payload.encode()).hexdigest(),exit=rc,timeout=timedout,stage=stage)
        save(d/f'attempt{attempt}.json',r); log('CONNECTION',label=label,attempt=attempt,**r)
        if rc==0: return out.decode()
        if stage=='REMOTE_EXEC' and not timedout and rc!=255:
            raise RuntimeError('Remote command error; not a connection failure. Inspect saved output before repair.')
        hard=any(x in s for x in ['Permission denied','Host key verification failed','REMOTE HOST IDENTIFICATION HAS CHANGED'])
        temporary=timedout or any(x in s.lower() for x in ['connection closed','connection reset','connection timed out','maxstartups'])
        if hard or not temporary or attempt==2:
            save(RUN/'CONNECTION_STOP.json',r); raise RuntimeError('STOP connection/transport; user check required')
        log('RETRY_WAIT',seconds=60); time.sleep(60)
def probe():
    payload=r'''import os,json,subprocess,shutil
from pathlib import Path
base=Path('/home/data/t130627/coronary_Tcell')
code='cat(R.version.string,"\\n"); for(p in c("Seurat","SeuratObject","Matrix","scDblFinder","SingleCellExperiment","scuttle","BiocParallel","jsonlite","digest","ggplot2")) cat(p,if(requireNamespace(p,quietly=TRUE)) as.character(packageVersion(p)) else "MISSING","\\n")'
p=subprocess.run(['/usr/local/bin/Rscript','-e',code],capture_output=True,text=True,timeout=35)
print(json.dumps(dict(host=os.uname().nodename,R_exit=p.returncode,R_stdout=p.stdout,R_stderr=p.stderr,load=os.getloadavg(),memory=Path('/proc/meminfo').read_text(),disk=shutil.disk_usage(base)._asdict(),processes=subprocess.check_output(['ps','-u',str(os.getuid()),'-o','pid=,etime=,args='],text=True),existing=[str(x) for x in base.glob('**/*253903*')][:150])))
'''
    r=json.loads(request('ssh01_probe',payload)); save(RUN/'remote_probe.json',r)
    print(json.dumps(r,ensure_ascii=False,indent=2))
def stop_slow_prepare():
    payload='rootpath='+repr(REMOTE)+'\n'+r'''
import os,json,time,signal
from pathlib import Path
root=Path(rootpath);w=root/'prepare';pid=json.loads((w/'pid.json').read_text())['pid']
cmd=Path('/proc')/str(pid)/'cmdline';text=cmd.read_bytes().decode().replace('\x00',' ') if cmd.exists() else ''
assert str(w/'HUMAN_GSE253903_prepare.py') in text,'Wrong process; no signal sent'
os.kill(pid,signal.SIGTERM)
for i in range(30):
 if (w/'exit.json').exists():break
 time.sleep(.1)
p=root/'input/GSE253903_RAW.tar';partial=root/'input/GSE253903_RAW.tar.slow_download_partial'
assert not partial.exists();p.rename(partial)
r=dict(reason='Observed approximately 5 MB in >4 minutes. Routine transport adaptation, not source or scientific change.',pid=pid,cmd=text,preserved_partial=str(partial),bytes=partial.stat().st_size,scientific_started=False,time=time.time())
(w/'transport_adaptation.json').write_text(json.dumps(r,indent=2));print(json.dumps(r))
'''
    r=json.loads(request('ssh08_stop_slow_download',payload));save(RUN/'download_transport_adaptation.json',r);print(r)

def stop_bounded_triples():
    payload='rootpath='+repr(REMOTE)+'\n'+r'''
import os,json,time,signal,hashlib
from pathlib import Path
root=Path(rootpath);w=root/'triples';pid=json.loads((w/'pid.json').read_text())['pid']
proc=Path('/proc')/str(pid)/'cmdline'
cmd=proc.read_bytes().decode().replace('\x00',' ') if proc.exists() else ''
assert str(w/'HUMAN_GSE253903_triples.py') in cmd,'Wrong or ended process; inspect instead'
failed=[json.loads(p.read_text()) for p in w.glob('*.receipt.json') if not json.loads(p.read_text()).get('ok',False)]
# The completed per-file receipts and stdout, not a presumed network diagnosis, justify this stop.
assert '600-second bounded download exceeded' in (w/'run.stdout').read_text(),'No documented bounded failure'
os.kill(pid,signal.SIGTERM)
for i in range(40):
 if (w/'exit.json').exists(): break
 time.sleep(.1)
r=dict(time=time.time(),reason='First-wave matrix downloads exceeded the recorded 600-second file budget; stop remaining bulk work, preserve partials. No QC or expression analysis started.',pid=pid,cmd=cmd,exit=json.loads((w/'exit.json').read_text()) if (w/'exit.json').exists() else None,files=[])
for p in sorted((root/'input/GSE253903').glob('*')):
 if p.is_file():
  with p.open('rb') as f:h=hashlib.file_digest(f,'sha256').hexdigest()
  r['files'].append(dict(file=p.name,bytes=p.stat().st_size,sha256=h))
(w/'bounded_stop.json').write_text(json.dumps(r,indent=2));print(json.dumps(r))
'''
    r=json.loads(request('ssh23_stop_bounded_triples',payload));save(RUN/'bounded_download_stop.json',r);print(json.dumps(r,indent=2))
def phase(phase,script_rel,interpreter,label):
    source=ROOT/script_rel; b=source.read_bytes()
    cfg=dict(root=REMOTE,phase=phase,script=source.name,data=base64.b64encode(b).decode(),sha256=sha(source),interpreter=interpreter)
    payload='cfg='+repr(cfg)+'\n'+r'''
import os,json,time,base64,hashlib,subprocess
from pathlib import Path
root=Path(cfg['root']);root.mkdir(parents=True,exist_ok=True)
work=root/cfg['phase'];assert not work.exists(),'Phase already exists; inspect instead of relaunch'
work.mkdir();script=work/cfg['script'];b=base64.b64decode(cfg['data']);assert hashlib.sha256(b).hexdigest()==cfg['sha256'];script.write_bytes(b)
supervisor=work/'supervisor.py'
supervisor.write_text("import os,subprocess,json,time\nfrom pathlib import Path\nw=Path(__file__).resolve().parent\nenv=os.environ.copy()\nenv.update(OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1')\ncmd="+repr([cfg['interpreter'],str(script),str(root)])+"\n(w/'start.json').write_text(json.dumps(dict(time=time.time(),command=cmd,supervisor_pid=os.getpid())))\nwith (w/'run.stdout').open('wb') as o,(w/'run.stderr').open('wb') as e:\n p=subprocess.Popen(cmd,stdout=o,stderr=e,env=env,cwd=w)\n (w/'pid.json').write_text(json.dumps(dict(pid=p.pid)))\n rc=p.wait()\n(w/'exit.json').write_text(json.dumps(dict(exit=rc,time=time.time())))\n")
with (work/'supervisor.stdout').open('xb') as o,(work/'supervisor.stderr').open('xb') as e:
 p=subprocess.Popen(['python3',str(supervisor)],stdout=o,stderr=e,start_new_session=True,cwd=work)
(work/'launch.json').write_text(json.dumps(dict(supervisor_pid=p.pid,time=time.time(),script_sha256=cfg['sha256'])))
print(json.dumps(dict(phase=cfg['phase'],supervisor_pid=p.pid,remote=str(work))))
'''
    r=json.loads(request(label,payload));save(RUN/(label+'.json'),r);log('PHASE_LAUNCHED',**r)
def status(phase,label,collect=False):
    payload='rootpath='+repr(REMOTE)+'\nphase='+repr(phase)+'\ncollect='+repr(collect)+'\n'+r'''
import json,base64,hashlib,subprocess,os
from pathlib import Path
work=Path(rootpath)/phase;r=dict(phase=phase,exists=work.exists(),files=[])
r['staged_input_sizes']=[dict(file=p.name,bytes=p.stat().st_size) for p in (Path(rootpath)/'input').glob('*') if p.is_file()]
r['triple_file_sizes']=[dict(file=p.name,bytes=p.stat().st_size) for p in (Path(rootpath)/'input/GSE253903').glob('*') if p.is_file()]
for n in ['launch.json','start.json','pid.json','exit.json','receipt.json']:
 p=work/n
 if p.exists():r[n]=json.loads(p.read_text())
for n in ['run.stdout','run.stderr','supervisor.stderr']:
 p=work/n
 if p.exists():r[n]=p.read_text(errors='replace')[-12000:]
if collect:
 for p in work.rglob('*'):
  if p.is_file() and p.suffix not in ['.rds','.gz','.mtx'] and p.stat().st_size<12000000:
   b=p.read_bytes();r['files'].append(dict(path=str(p.relative_to(work)),bytes=len(b),sha256=hashlib.sha256(b).hexdigest(),data=base64.b64encode(b).decode()))
print(json.dumps(r))
'''
    r=json.loads(request(label,payload));rows=r.pop('files')
    for row in rows:
        p=RUN/'remote'/phase/row['path'];p.parent.mkdir(parents=True,exist_ok=True);b=base64.b64decode(row['data']);assert hashlib.sha256(b).hexdigest()==row['sha256']
        if p.exists():assert p.read_bytes()==b,'Do not overwrite changed phase output'
        else:p.write_bytes(b)
    save(RUN/(label+'.json'),r);print(json.dumps(r,ensure_ascii=False,indent=2));print('collected',len(rows))

def final_process_check():
    payload='rootpath='+repr(REMOTE)+'\n'+r'''
import json,os,time
from pathlib import Path
root=Path(rootpath);phases=[]
for p in sorted(root.glob('*/pid.json')):
 w=p.parent;pid=json.loads(p.read_text())['pid'];proc=Path('/proc')/str(pid)/'cmdline'
 cmd=proc.read_bytes().decode().replace('\x00',' ') if proc.exists() else ''
 phases.append(dict(phase=w.name,pid=pid,task_process_still_running=str(w) in cmd,command_if_running=cmd if str(w) in cmd else None,exit=json.loads((w/'exit.json').read_text()) if (w/'exit.json').exists() else None))
r=dict(time=time.time(),host=os.uname().nodename,phases=phases,real_QC_directory_exists=(root/'qc').exists(),real_coarse_directory_exists=(root/'coarse').exists(),new_rds=[str(p.relative_to(root)) for p in root.rglob('*.rds')])
print(json.dumps(r))
'''
    r=json.loads(request('ssh28_final_task_processes',payload));save(RUN/'remote_final_process_check.json',r);print(json.dumps(r,indent=2))
if __name__=='__main__':
    a=sys.argv[1:]
    if a[0]=='start':start()
    elif a[0]=='probe':probe()
    elif a[0]=='stop_slow_prepare':stop_slow_prepare()
    elif a[0]=='stop_bounded_triples':stop_bounded_triples()
    elif a[0]=='final_process_check':final_process_check()
    elif a[0]=='phase':phase(*a[1:])
    elif a[0]=='status':status(a[1],a[2],len(a)>3 and a[3]=='collect')

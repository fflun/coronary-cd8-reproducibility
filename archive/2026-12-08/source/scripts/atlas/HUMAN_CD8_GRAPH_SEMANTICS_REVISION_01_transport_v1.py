"""Single executor bounded SSH; no scientific restart on transport failure."""
import sys,os,json,hashlib,subprocess,time,shutil,base64
from pathlib import Path
from datetime import datetime,timezone
ROOT=Path(__file__).resolve().parents[2]
RUN=ROOT/'results/HUMAN_CD8_GRAPH_SEMANTICS_REVISION_01_v1/run01'
REMOTE='/home/data/t130627/coronary_Tcell/atlas/results/HUMAN_CD8_GRAPH_SEMANTICS_REVISION_01_v1/run01'
SSH=['ssh','-vv','-p','8061','-o','BatchMode=yes','-o','ConnectionAttempts=1','-o','ConnectTimeout=15','-o','StrictHostKeyChecking=yes','-o','UpdateHostKeys=no','t130627@biotrainee.cn','python3 -']
sys.stdout.reconfigure(encoding='utf-8')
def now():return datetime.now(timezone.utc).isoformat()
def sha(p):
    with Path(p).open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def save(p,d):
    with Path(p).open('x',encoding='utf-8') as f:json.dump(d,f,ensure_ascii=False,indent=2)
def log(event,**kw):
    r=dict(time=now(),event=event,**kw)
    with (RUN/'execution.jsonl').open('a',encoding='utf-8') as f:f.write(json.dumps(r,ensure_ascii=False)+'\n')
    print(json.dumps(r,ensure_ascii=False),flush=True)
def start():
    RUN.mkdir(parents=True,exist_ok=False)
    log('START',pid=os.getpid(),workers=1,threads=1,run=str(RUN),scientific_started=False)
    f=ROOT/'results/tables/HUMAN-CD8-GRAPH-SEMANTICS-REVISION-01_task_freeze_v1.json'
    freeze=json.loads(f.read_text(encoding='utf-8-sig'))
    checked=[]
    for r in freeze['files']:
        p=ROOT/r['path'];h=sha(p);assert h==r['sha256'] and p.stat().st_size==r['bytes'],str(p)
        checked.append(dict(**r,verified=True))
    save(RUN/'local_input_pre.json',dict(time=now(),files=checked,freeze_sha256=sha(f)))
    for name in ['AGENTS.md','PROJECT_CURRENT.md']:
        shutil.copy2(ROOT/name,RUN/(name+'.start_snapshot'))
    log('LOCAL_INPUT_LOCK_PASS',n=len(checked),taskbook_sha256=freeze['taskbook_sha256'])
def request(label,payload):
    assert not (RUN/'CONNECTION_STOP.json').exists(),'Connection budget exhausted; requires explicit user recovery'
    d=RUN/label;d.mkdir(exist_ok=False)
    for attempt in (1,2):
        begin=now();t=time.monotonic();timeout=False
        try:
            p=subprocess.run(SSH,input=payload.encode(),capture_output=True,timeout=55)
            out,err,code=p.stdout,p.stderr,p.returncode
        except subprocess.TimeoutExpired as e:out,err,code=e.stdout or b'',e.stderr or b'',None;timeout=True
        (d/f'attempt{attempt}.stdout').write_bytes(out);(d/f'attempt{attempt}.stderr').write_bytes(err)
        s=err.decode(errors='replace');stage='REMOTE_EXEC' if 'Sending command:' in s else 'AUTHENTICATED' if 'Authenticated to ' in s else 'KEX' if 'SSH2_MSG_KEXINIT' in s else 'TCP' if 'Connection established' in s else 'UNKNOWN'
        receipt=dict(start=begin,end=now(),seconds=time.monotonic()-t,argv=SSH,payload_sha256=hashlib.sha256(payload.encode()).hexdigest(),exit=code,timeout=timeout,stage=stage)
        save(d/f'attempt{attempt}.json',receipt);log('CONNECTION',label=label,attempt=attempt,**receipt)
        if code==0:return out.decode()
        hard=any(x in s for x in ['Permission denied','Host key verification failed','REMOTE HOST IDENTIFICATION HAS CHANGED'])
        temporary=timeout or any(x in s.lower() for x in ['connection closed','connection reset','connection timed out','maxstartups'])
        if hard or not temporary or stage=='REMOTE_EXEC' or attempt==2:
            save(RUN/'CONNECTION_STOP.json',receipt);raise RuntimeError('STOP: bounded connection failure; no alternate entry or restart')
        log('RETRY_WAIT',seconds=60);time.sleep(60)
def probe():
    payload="""import os,json,subprocess
from pathlib import Path
root=Path('/home/data/t130627/coronary_Tcell/atlas')
run=root/'results/HUMAN_CD8_GRAPH_SEMANTICS_REVISION_01_v1/run01'
cmd=['/usr/local/bin/Rscript','-e','cat(R.version.string, "\\\\n"); for(p in c("Seurat","SeuratObject","Matrix","RcppAnnoy","igraph","jsonlite","digest")) cat(p,as.character(packageVersion(p)),find.package(p),"\\\\n")']
p=subprocess.run(cmd,capture_output=True,text=True,timeout=35)
print(json.dumps(dict(hostname=os.uname().nodename,uid=os.getuid(),remote_run_exists=run.exists(),remote_files=[str(x) for x in run.glob('*')] if run.exists() else [],processes=subprocess.check_output(['ps','-u',str(os.getuid()),'-o','pid=,etime=,args='],text=True),R_command=cmd,R_exit=p.returncode,R_stdout=p.stdout,R_stderr=p.stderr)))
"""
    result=request('connection01',payload);save(RUN/'remote_probe.json',json.loads(result));print(result)
def runphase(phase,action,label):
    files={}
    if action=='launch':
        for dest,src in [(('executor.R' if phase=='toy' else 'executor_science.R'),'HUMAN_CD8_GRAPH_SEMANTICS_REVISION_01_executor_v1.R'),(('supervisor.py' if phase=='toy' else 'supervisor_science.py'),'HUMAN_CD8_GRAPH_SEMANTICS_REVISION_01_supervisor_v1.py')]:
            files[dest]=base64.b64encode((ROOT/'scripts/atlas'/src).read_bytes()).decode()
        if phase=='science':
            files['partition.csv']=base64.b64encode((ROOT/'results/tables/atlas_CD8_only_reviewed_partition_v1.csv').read_bytes()).decode()
            config=ROOT/'results/HUMAN_TPEX_CLUSTER_REVIEW_01_v1/run01/resume01/input_config.json'
            genes=json.loads(config.read_text(encoding='utf-8'))['fixed_genes'];assert len(genes)==93
            files['genes.txt']=base64.b64encode(('\n'.join(genes)+'\n').encode()).decode()
            log('EXTRA_INPUT',path=str(config.relative_to(ROOT)),sha256=sha(config))
        if phase=='recovery01':
            files={name:base64.b64encode((ROOT/'scripts/atlas'/src).read_bytes()).decode() for name,src in [('recover.R','HUMAN_CD8_GRAPH_SEMANTICS_REVISION_01_recover_v1.R'),('supervisor_recovery.py','HUMAN_CD8_GRAPH_SEMANTICS_REVISION_01_supervisor_v1.py')]}
            log('TECHNICAL_FIX',reason='Exact command key replaces erroneous assumption of one inherited FindNeighbors entry. Resume saved small NN graph only, original RDS read total remains one.',scientific_changes=False)
        if phase=='embedding':
            auth=ROOT/'results/tables/HUMAN-CD8-GRAPH-SEMANTICS-REVISION-01_embedding_export_exception_v1.json'
            assert sha(auth)=='3a4c06688187dffb6a7fade7db065895a50490a8f9145a4b691b40965965001d'
            log('EMBEDDING_EXCEPTION_AUTHORIZED',path=str(auth.relative_to(ROOT)),sha256=sha(auth),source_reads_will_total=2)
            files={name:base64.b64encode((ROOT/'scripts/atlas'/src).read_bytes()).decode() for name,src in [('embedding.R','HUMAN_CD8_GRAPH_SEMANTICS_REVISION_01_embedding_v1.R'),('supervisor_embedding.py','HUMAN_CD8_GRAPH_SEMANTICS_REVISION_01_supervisor_v1.py')]}
    cfg=dict(root=REMOTE,phase=phase,action=action,files=files)
    payload='cfg='+repr(cfg)+'\n'+r'''
import os,json,subprocess,base64,hashlib,time
from pathlib import Path
root=Path(cfg['root']);phase=cfg['phase'];work=root/phase
if cfg['action']=='launch':
    root.mkdir(parents=True,exist_ok=True)
    assert not (root/(phase+'_launch.json')).exists() and not work.exists(),'Existing phase: query only; do not restart'
    for name,b64 in cfg['files'].items():
        p=root/name;b=base64.b64decode(b64)
        if p.exists():assert p.read_bytes()==b,'Code changed: stage versioned script, preserve earlier source'
        else:p.write_bytes(b)
    with (root/(phase+'_supervisor.stdout')).open('xb') as out,(root/(phase+'_supervisor.stderr')).open('xb') as err:
        p=subprocess.Popen(['python3',str(root/({'toy':'supervisor.py','science':'supervisor_science.py','recovery01':'supervisor_recovery.py','embedding':'supervisor_embedding.py'}[phase])),phase],stdout=out,stderr=err,start_new_session=True,cwd=root)
    (root/(phase+'_launch.json')).write_text(json.dumps(dict(time=time.time(),supervisor_pid=p.pid)))
end=time.monotonic()+18
while not (work/'exit.json').exists() and time.monotonic()<end:time.sleep(.5)
result=dict(phase=phase,done=(work/'exit.json').exists(),files=[])
for name in ['start.json','exit.json','environment_receipt.json']:
    p=work/name
    if p.exists():result[name]=json.loads(p.read_text())
if result['done']:
    for p in sorted(work.rglob('*')):
        if p.is_file():
            b=p.read_bytes();result['files'].append(dict(path=str(p.relative_to(root)),sha256=hashlib.sha256(b).hexdigest(),data=base64.b64encode(b).decode()))
print(json.dumps(result))
'''
    result=json.loads(request(label,payload));items=result.pop('files')
    for r in items:
        b=base64.b64decode(r['data']);assert hashlib.sha256(b).hexdigest()==r['sha256']
        p=RUN/'remote'/r['path'];p.parent.mkdir(parents=True,exist_ok=True)
        if p.exists():assert p.read_bytes()==b
        else:p.write_bytes(b)
    save(RUN/(label+'_result.json'),result);log('REMOTE_PHASE_OBSERVATION',**result);print('collected',len(items))
def collect_runtime():
    payload='rootpath='+repr(REMOTE)+'\n'+r'''
import json,subprocess,hashlib,base64,os
from pathlib import Path
root=Path(rootpath)
r='suppressPackageStartupMessages(library(Seurat)); cat(jsonlite::toJSON(list(R=R.version.string,session=capture.output(sessionInfo()),GroupSingletons=capture.output(print(Seurat:::GroupSingletons)),files=lapply(c(system.file("libs/Seurat.so",package="Seurat"),system.file("R/Seurat.rdb",package="Seurat"),system.file("DESCRIPTION",package="Seurat")),function(p)list(path=p,sha256=digest::digest(file=p,algo="sha256")))),auto_unbox=TRUE))'
p=subprocess.run(['/usr/local/bin/Rscript','-e',r],capture_output=True,text=True,timeout=30)
result=dict(R_exit=p.returncode,R_stdout=p.stdout,R_stderr=p.stderr,files=[],processes=subprocess.check_output(['ps','-u',str(os.getuid()),'-o','pid=,args='],text=True))
for f in root.iterdir():
 if f.is_file() and f.suffix in ['.R','.py','.json']:
  b=f.read_bytes();result['files'].append(dict(name=f.name,sha256=hashlib.sha256(b).hexdigest(),data=base64.b64encode(b).decode()))
src=Path('/home/data/t130627/coronary_Tcell/atlas/objects/atlas_CD8_only_provisional_v1.rds')
with src.open('rb') as f:result['final_source_sha256']=hashlib.file_digest(f,'sha256').hexdigest() if hasattr(hashlib,'file_digest') else ''
print(json.dumps(result))
'''
    result=json.loads(request('connection07_final_runtime',payload));rows=result.pop('files');dest=RUN/'executed_remote_sources';dest.mkdir(exist_ok=False)
    for r in rows:
        b=base64.b64decode(r.pop('data'));assert hashlib.sha256(b).hexdigest()==r['sha256'];(dest/r['name']).write_bytes(b)
    result['source_files']=rows;save(RUN/'runtime_final_receipt.json',result);assert result['R_exit']==0
    save(RUN/'runtime_components.json',json.loads(result['R_stdout']));log('RUNTIME_AND_EXECUTED_SOURCES_COLLECTED',source_files=len(rows),R_exit=result['R_exit'])
if __name__=='__main__':
    if sys.argv[1]=='start':start()
    elif sys.argv[1]=='probe':probe()
    elif sys.argv[1]=='phase':runphase(*sys.argv[2:5])
    elif sys.argv[1]=='runtime':collect_runtime()

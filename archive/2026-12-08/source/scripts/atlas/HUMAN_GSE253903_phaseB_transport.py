"""Authorized Phase B only; reuse bounded, logged single-executor SSH transport."""
import base64, hashlib, json, shutil, sys
from pathlib import Path
import HUMAN_GSE253903_feasibility_transport as t
ROOT=t.ROOT
RUN=ROOT/'results/HUMAN_GSE253903_CD8_ENTRY_STATE_01_v1/phase_b_run01'
REMOTE='/home/data/t130627/coronary_Tcell/atlas/results/HUMAN_GSE253903_CD8_ENTRY_STATE_01_v1/phase_b_run01'
PARENT='/home/data/t130627/coronary_Tcell/atlas/results/HUMAN_GSE253903_INPUT_CD8_FEASIBILITY_01_v1/run01'
t.RUN=RUN;t.REMOTE=REMOTE
FREEZE='results/tables/HUMAN-GSE253903-CD8-ENTRY-STATE-01_entry_reviewed_v1_freeze.json'

def start():
    f=json.loads((ROOT/FREEZE).read_text(encoding='utf-8'))
    assert t.sha(ROOT/FREEZE)=='b4c558f46f5c92fc14bb10875aa5fa6cfdb62772b2cfd33e209a33f7128d86b5'
    items=[dict(path=FREEZE,sha256=t.sha(ROOT/FREEZE),bytes=(ROOT/FREEZE).stat().st_size)]
    items += [f['controller_acceptance'],f['rules'],f['parent_manifest'],f['Phase_B']['task_plan']]
    for a in f['sets'].values(): items += [a['csv'],a['ordered_keys']]
    rel='results/tables/HUMAN-GSE253903-CD8-ENTRY-STATE-01_entry_cell_decisions_reviewed_v1.csv'
    items.append(dict(path=rel,sha256=t.sha(ROOT/rel),bytes=(ROOT/rel).stat().st_size))
    for x in items:
        p=ROOT/x['path'];assert p.stat().st_size==x['bytes'] and t.sha(p)==x['sha256'],x['path']
    RUN.mkdir(parents=True,exist_ok=False)
    for n in ['AGENTS.md','PROJECT_CURRENT.md','STATUS.md']:shutil.copy2(ROOT/n,RUN/(n+'.start_snapshot'))
    cfg=dict(task='HUMAN-GSE253903-CD8-ENTRY-STATE-01_PHASE_B',authorized_user_text='批准按Phase B计划开展独立CD8宽状态分析',authorization_time_utc=t.now(),source=f['source_RDS'],parent=PARENT,scientific_inputs=items,resources=dict(max_workers=4,threads_per_worker=1,cpu_total_limit=8,memory_GB_limit=60,main_sequential=True),scope=dict(core=2698,extended=4088,boundary=617,main_resolution=0.4,sensitivity_resolutions=[0.2,0.6],seed=20260920,new_QC=False,new_normalization=False,new_Tpex_call=False,Mouse=False,clinical_comparison=False))
    t.save(RUN/'inputs.json',cfg)
    t.log('USER_AUTHORIZED_PHASE_B',plan_sha256=f['Phase_B']['task_plan']['sha256'],analysis_started=False)
    blobs=[dict(name=Path(x['path']).name,sha256=x['sha256'],data=base64.b64encode((ROOT/x['path']).read_bytes()).decode()) for x in items]
    payload='rootpath='+repr(REMOTE)+'\ncfg='+repr(cfg)+'\nblobs='+repr(blobs)+'\n'+r'''
import os,json,base64,hashlib,subprocess,time
from pathlib import Path
root=Path(rootpath)
assert not root.exists(),'Existing Phase B directory: inspect instead of duplicate launch'
processes=subprocess.check_output(['ps','-u',str(os.getuid()),'-o','pid=,etime=,args='],text=True)
assert not any('Rscript' in line and ('phaseB' in line or 'phase_b_run01' in line) for line in processes.splitlines()),'Existing Phase B process'
p=Path(cfg['source']['path']);assert p.stat().st_size==cfg['source']['bytes']
with p.open('rb') as q: sh=hashlib.file_digest(q,'sha256').hexdigest()
assert sh==cfg['source']['sha256'],'Source conflict'
root.mkdir();(root/'inputs').mkdir()
for x in blobs:
 b=base64.b64decode(x['data']);assert hashlib.sha256(b).hexdigest()==x['sha256'];(root/'inputs'/x['name']).write_bytes(b)
(root/'inputs.json').write_text(json.dumps(cfg,ensure_ascii=False,indent=2))
mem=Path('/proc/meminfo').read_text();avail=int([a.split()[1] for a in mem.splitlines() if a.startswith('MemAvailable:')][0])
assert avail>16*1024*1024,'Insufficient available RAM; do not launch'
r=dict(host=os.uname().nodename,time=time.time(),load=os.getloadavg(),memory=mem,source_sha256=sh,source_bytes=p.stat().st_size,processes=processes,inputs_staged=len(blobs),source_RDS_read=False)
(root/'probe.json').write_text(json.dumps(r,indent=2));print(json.dumps(r))
'''
    r=json.loads(t.request('ssh01_stage_and_probe',payload));t.save(RUN/'remote_probe.json',r)
    print(json.dumps({k:v for k,v in r.items() if k not in ['processes','memory']},indent=2))

def collect(stage,label):
    payload='rootpath='+repr(REMOTE)+'\nstage='+repr(stage)+'\n'+r'''
import json,base64,hashlib
from pathlib import Path
w=Path(rootpath)/stage;r=dict(stage=stage,files=[])
for n in ['launch.json','start.json','pid.json','exit.json','receipt.json']:
 p=w/n
 if p.exists():r[n]=json.loads(p.read_text())
pid=r.get('pid.json',{}).get('pid');proc=Path('/proc')/str(pid)/'cmdline'
cmd=proc.read_bytes().decode().replace('\x00',' ') if proc.exists() else ''
r['task_process_running']=str(w) in cmd
for n in ['run.stdout','run.stderr','supervisor.stderr']:
 p=w/n
 if p.exists():r[n]=p.read_text(errors='replace')[-4500:]
if (w/'exit.json').exists():
 for p in sorted(w.rglob('*')):
  if p.is_file() and p.suffix.lower() not in ['.rds'] and p.stat().st_size<18000000:
   b=p.read_bytes();r['files'].append(dict(path=str(p.relative_to(w)),bytes=len(b),sha256=hashlib.sha256(b).hexdigest(),data=base64.b64encode(b).decode()))
print(json.dumps(r))
'''
    r=json.loads(t.request(label,payload));files=r.pop('files')
    for x in files:
        p=RUN/'remote'/stage/x['path'];p.parent.mkdir(parents=True,exist_ok=True)
        b=base64.b64decode(x['data']);assert len(b)==x['bytes'] and hashlib.sha256(b).hexdigest()==x['sha256']
        if p.exists():assert p.read_bytes()==b,'Changed existing output; preserve and inspect'
        else:p.write_bytes(b)
    t.save(RUN/(label+'.json'),r);print(json.dumps(r,ensure_ascii=False,indent=2));print('collected',len(files))

def seal_remote():
    payload='rootpath='+repr(REMOTE)+'\n'+r'''
import json,hashlib,os,time
from pathlib import Path
r=Path(rootpath);rows=[];procs=[]
for stage in ['M0','analysis','figures','figures_fix01','finalize']:
 w=r/stage;exit=json.loads((w/'exit.json').read_text());assert exit['exit']==0,stage
 pid=json.loads((w/'pid.json').read_text())['pid'];cp=Path('/proc')/str(pid)/'cmdline';cmd=cp.read_bytes().decode().replace('\x00',' ') if cp.exists() else ''
 running=str(w) in cmd;assert not running,stage
 procs.append(dict(stage=stage,pid=pid,exit=exit['exit'],task_process_running=running))
 for p in sorted(w.rglob('*')):
  if p.is_file():
   with p.open('rb') as f:h=hashlib.file_digest(f,'sha256').hexdigest()
   rows.append(dict(path=str(p.relative_to(r)),bytes=p.stat().st_size,sha256=h,role='SERVER_ONLY_WORKING_RDS' if p.suffix=='.rds' else 'EVIDENCE_OR_EXECUTION'))
inputs=json.loads((r/'inputs.json').read_text())['scientific_inputs'];post=[]
for x in inputs:
 p=r/'inputs'/Path(x['path']).name
 with p.open('rb') as f:h=hashlib.file_digest(f,'sha256').hexdigest()
 assert h==x['sha256'];post.append(dict(path=x['path'],sha256=h,unchanged=True))
result=dict(status='REMOTE_EXECUTION_STOPPED_ARTIFACTS_SEALED',time=time.time(),host=os.uname().nodename,processes=procs,inputs=post,artifacts=rows)
dest=r/'remote_output_manifest.json';assert not dest.exists();dest.write_text(json.dumps(result,indent=2));print(json.dumps(result))
'''
    r=json.loads(t.request('ssh13_seal_remote',payload));t.save(RUN/'remote_output_manifest.json',r)
    print(json.dumps(dict(status=r['status'],artifacts=len(r['artifacts']),processes=r['processes']),indent=2))

if __name__=='__main__':
    a=sys.argv[1:]
    if a[0]=='start':start()
    elif a[0]=='launch':
        assert a[1] in ['M0','analysis','figures','figures_fix01','finalize']
        t.phase(a[1],a[2],'/usr/local/bin/Rscript',a[3])
    elif a[0]=='collect':collect(a[1],a[2])
    elif a[0]=='seal_remote':seal_remote()

"""Only M0 + Phase A; reuse the established bounded SSH transport, never Phase B."""
import base64, hashlib, json, shutil, sys
from pathlib import Path
import HUMAN_GSE253903_feasibility_transport as t

ROOT=t.ROOT
RUN=ROOT/'results/HUMAN_GSE253903_CD8_ENTRY_STATE_01_v1/run01'
REMOTE='/home/data/t130627/coronary_Tcell/atlas/results/HUMAN_GSE253903_CD8_ENTRY_STATE_01_v1/run01'
PARENT='/home/data/t130627/coronary_Tcell/atlas/results/HUMAN_GSE253903_INPUT_CD8_FEASIBILITY_01_v1/run01'
t.RUN=RUN;t.REMOTE=REMOTE
FREEZE=ROOT/'results/tables/HUMAN-GSE253903-CD8-ENTRY-STATE-01_task_freeze_v1.json'

def start():
    assert not RUN.exists(),'Inspect existing run; do not restart'
    lock=json.loads(FREEZE.read_text(encoding='utf-8'))
    items=[lock['taskbook']]+lock['inputs']
    for row in items:
        p=ROOT/row['path'];assert p.stat().st_size==row['bytes'] and t.sha(p)==row['sha256'],row['path']
    RUN.mkdir(parents=True)
    for rel in ['AGENTS.md','PROJECT_CURRENT.md','STATUS.md']:
        shutil.copy2(ROOT/rel,RUN/(Path(rel).name+'.start_snapshot'))
    shutil.copy2(FREEZE,RUN/'task_freeze.start_snapshot.json')
    shutil.copy2(ROOT/lock['taskbook']['path'],RUN/'executor_task.start_snapshot.md')
    t.save(RUN/'authorization.json',dict(time=t.now(),authorized='M0_PLUS_PHASE_A_ONLY',user_request='执行冻结任务M0与Phase A后停止；不执行Phase B',phase_b=False,inputs=items))
    t.log('LOCAL_INPUT_LOCK_PASS',n_inputs=len(items),phase_b=False)
    cfg=dict(parent=PARENT,root=REMOTE,taskbook_sha256=lock['taskbook']['sha256'],source=lock['remote_expression_input'],max_workers=4)
    source=ROOT/'scripts/atlas/HUMAN_GSE253903_cd8_entry_state01_M0.R'
    blobs={'inputs.json':json.dumps(cfg).encode(),'executor_task.md':(ROOT/lock['taskbook']['path']).read_bytes(),'M0_source.R':source.read_bytes()}
    payload='cfg='+repr(cfg)+'\nblobs='+repr({k:base64.b64encode(v).decode() for k,v in blobs.items()})+'\n'+r'''
import os,json,base64,time,subprocess
from pathlib import Path
root=Path(cfg['root']);parent=Path(cfg['parent'])
assert not root.exists(),'Existing remote run must be inspected'
assert Path(cfg['source']['path']).is_file(),'Source missing'
active=[]
for d in [parent,root]:
 for p in d.glob('*/pid.json'):
  pid=json.loads(p.read_text())['pid'];c=Path('/proc')/str(pid)/'cmdline'
  if c.exists() and str(p.parent).encode() in c.read_bytes():active.append(dict(pid=pid,path=str(p.parent)))
assert not active,'Existing task computation active'
root.mkdir(parents=True)
for name,b in blobs.items():(root/name).write_bytes(base64.b64decode(b))
r=dict(time=time.time(),host=os.uname().nodename,active_related=active,source_bytes=Path(cfg['source']['path']).stat().st_size,load=os.getloadavg(),memory=Path('/proc/meminfo').read_text())
(root/'initial_probe.json').write_text(json.dumps(r,indent=2));print(json.dumps(r))
'''
    r=json.loads(t.request('ssh01_start_probe',payload));t.save(RUN/'initial_probe.json',r);print(json.dumps(r,indent=2))

def launch(stage,script,label):
    assert stage in ['M0','phase_a'],'Phase B is not authorized'
    if stage=='phase_a':
        r=json.loads((RUN/'remote/M0/receipt.json').read_text());assert r['status']=='M0_ENVIRONMENT_AND_SOURCE_PASS'
    t.phase(stage,script,'/usr/local/bin/Rscript',label)

def collect(stage,label):
    assert stage in ['M0','phase_a']
    payload='workpath='+repr(REMOTE+'/'+stage)+'\n'+r'''
import os,json,base64,hashlib
from pathlib import Path
w=Path(workpath);r=dict(stage=w.name,files=[],exit=json.loads((w/'exit.json').read_text()) if (w/'exit.json').exists() else None)
pid=json.loads((w/'pid.json').read_text())['pid'] if (w/'pid.json').exists() else -1
c=Path('/proc')/str(pid)/'cmdline';r['pid']=pid;r['alive']=c.exists() and str(w).encode() in c.read_bytes()
for name in ['run.stdout','run.stderr']:
 p=w/name;r[name]=p.read_text(errors='replace')[-4000:] if p.exists() else None
if r['exit'] is not None:
 for p in sorted(w.rglob('*')):
  if p.is_file() and p.suffix.lower() not in ['.rds'] and p.stat().st_size<15000000:
   b=p.read_bytes();r['files'].append(dict(path=str(p.relative_to(w)),bytes=len(b),sha256=hashlib.sha256(b).hexdigest(),data=base64.b64encode(b).decode()))
print(json.dumps(r))
'''
    r=json.loads(t.request(label,payload));files=r.pop('files')
    for row in files:
        p=RUN/'remote'/stage/row['path'];p.parent.mkdir(parents=True,exist_ok=True)
        b=base64.b64decode(row['data']);assert hashlib.sha256(b).hexdigest()==row['sha256']
        if p.exists():assert p.read_bytes()==b,'Preserve prior output, do not overwrite'
        else:p.write_bytes(b)
        row.pop('data')
    t.save(RUN/(label+'.json'),r);t.save(RUN/(label+'_download_manifest.json'),files)
    print(json.dumps(r,indent=2));print('FILES_COLLECTED',len(files))

if __name__=='__main__':
    a=sys.argv[1:]
    if a[0]=='start':start()
    elif a[0]=='launch':launch(*a[1:])
    elif a[0]=='collect':collect(*a[1:])

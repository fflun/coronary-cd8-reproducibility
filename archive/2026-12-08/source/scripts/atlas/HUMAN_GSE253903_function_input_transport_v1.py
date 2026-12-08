"""One bounded read-only input/reference run; no functional analysis or RDS writes."""
import base64, hashlib, json, shutil, sys
from pathlib import Path
import HUMAN_GSE253903_feasibility_transport as t

ROOT=t.ROOT
RUN=ROOT/'results/HUMAN_GSE253903_FUNCTION_INPUT_REFERENCE_01_v1/run01'
REMOTE='/home/data/t130627/coronary_Tcell/atlas/results/HUMAN_GSE253903_FUNCTION_INPUT_REFERENCE_01_v1/run01'
t.RUN=RUN; t.REMOTE=REMOTE
FREEZE='results/tables/HUMAN-GSE253903-FUNCTION-INPUT-REFERENCE-01_design_freeze_v1.json'
SCRIPT='scripts/atlas/HUMAN_GSE253903_FUNCTION_INPUT_REFERENCE_01_v1.R'

def start():
    f=json.loads((ROOT/FREEZE).read_text(encoding='utf-8'))
    items=[f['taskbook']]+f['local_readonly_inputs']
    for x in items:
        p=ROOT/x['path']; assert p.stat().st_size==x['bytes'] and t.sha(p)==x['sha256'], x['path']
    auxiliary='results/HUMAN_GSE253903_CD8_ENTRY_STATE_01_v1/phase_b_run01/remote/analysis/feature_symbol_lookup.csv.gz'
    parent=json.loads((ROOT/'results/HUMAN_GSE253903_CD8_ENTRY_STATE_01_v1/phase_b_run01/remote_output_manifest.json').read_text(encoding='utf-8'))
    row=next(x for x in parent['artifacts'] if x['path']=='analysis/feature_symbol_lookup.csv.gz')
    p=ROOT/auxiliary
    assert p.stat().st_size==row['bytes'] and t.sha(p)==row['sha256']
    items.append(dict(path=auxiliary,bytes=row['bytes'],sha256=row['sha256'],role='PRIOR_SEALED_FEATURE_IDS_ONLY_NO_NEW_MARKERS'))
    items.append(dict(path=FREEZE,bytes=(ROOT/FREEZE).stat().st_size,sha256=t.sha(ROOT/FREEZE),role='HISTORICAL_DESIGN_SNAPSHOT_CURRENT_USER_AUTHORIZES_EXECUTION'))
    for i,x in enumerate(items): x['staged_name']=f'{i:02d}__{Path(x["path"]).name}'
    RUN.mkdir(parents=True,exist_ok=False)
    for n in ['AGENTS.md','PROJECT_CURRENT.md','STATUS.md']: shutil.copy2(ROOT/n,RUN/(n+'.start_snapshot'))
    cfg=dict(task=f['task_id'],authorization_time_utc=t.now(),user_authorization='Execute input and reference feasibility only; no DE/enrichment/marker reselection. Similar-state reference feasibility permitted, not automatic matching.',source=f['remote_object'],scientific_inputs=items,resources=dict(workers=2,threads_per_worker=1,total_CPU=2,memory_GiB_budget=4),implementation_lock=dict(exact_primary=['patient_unit_id','cluster'],potential_reference='core AND not A/B AND cluster != 6',similar_state_clusters=['0','3','4'],similar_state_reason='Only these share the identical frozen base GZMK_memory_effector_like label; overlays remain different. Separate feasibility only; not selected controls.',similar_state_action='NO_AUTOMATIC_RELAXATION_OR_REFERENCE_SELECTION',depth_variables=['log1p(nCount)','nFeature'],overlap='closed observed min/max ranges and IQR intersection; no cutoffs, tests, pruning or balance gate',pseudobulk='Availability only, no count aggregation',seed=20260920,real_RDS_read_budget=1))
    t.save(RUN/'inputs.json',cfg)
    tar=Path('C:/Users/CYZ20/Downloads/GSE253903_RAW.tar')
    tr=dict(path=str(tar),exists=tar.exists(),used=False)
    if tar.exists():
        tr.update(bytes=tar.stat().st_size,sha256=t.sha(tar))
        assert tr['bytes']==415416320 and tr['sha256']=='688d00054b572a9cb65c4ba80227c99bea01e7dd5238e695804d44f613bc31ec'
    t.save(RUN/'backup_tar_presence_hash.json',tr)
    t.log('USER_AUTHORIZED_BOUNDED_FEASIBILITY',inputs=len(items),taskbook_sha256=f['taskbook']['sha256'],analysis_started=False)
    blobs=[dict(name=x['staged_name'],sha256=x['sha256'],data=base64.b64encode((ROOT/x['path']).read_bytes()).decode()) for x in items]
    payload='rootpath='+repr(REMOTE)+'\ncfg='+repr(cfg)+'\nblobs='+repr(blobs)+'\n'+r'''
import os,json,base64,hashlib,subprocess,time
from pathlib import Path
root=Path(rootpath)
assert not root.exists(),'Existing task run: inspect, do not relaunch'
procs=subprocess.check_output(['ps','-u',str(os.getuid()),'-o','pid=,etime=,args='],text=True)
assert not any('R' in l and 'FUNCTION_INPUT_REFERENCE_01' in l for l in procs.splitlines()),'Existing task process'
p=Path(cfg['source']['path']);assert p.stat().st_size==cfg['source']['bytes']
with p.open('rb') as q: sh=hashlib.file_digest(q,'sha256').hexdigest()
assert sh==cfg['source']['sha256'],'Source identity conflict'
mem=Path('/proc/meminfo').read_text();avail=int([l.split()[1] for l in mem.splitlines() if l.startswith('MemAvailable:')][0])
assert avail>4*1024*1024,'Insufficient available RAM'
root.mkdir(parents=True);(root/'inputs').mkdir()
for x in blobs:
 b=base64.b64decode(x['data']);assert hashlib.sha256(b).hexdigest()==x['sha256'];(root/'inputs'/x['name']).write_bytes(b)
(root/'inputs.json').write_text(json.dumps(cfg,ensure_ascii=False,indent=2))
r=dict(host=os.uname().nodename,time=time.time(),load=os.getloadavg(),cpu_count=os.cpu_count(),memory=mem,source_sha256=sh,source_bytes=p.stat().st_size,processes=procs,inputs_staged=len(blobs),source_RDS_read=False)
(root/'probe.json').write_text(json.dumps(r,indent=2));print(json.dumps(r))
'''
    r=json.loads(t.request('ssh01_stage_probe',payload));t.save(RUN/'remote_probe.json',r)
    print(json.dumps({k:v for k,v in r.items() if k not in ['memory','processes']},indent=2))

def collect(stage,label):
    payload='rootpath='+repr(REMOTE)+'\nstage='+repr(stage)+'\n'+r'''
import json,base64,hashlib
from pathlib import Path
w=Path(rootpath)/stage;r=dict(stage=stage,files=[])
for n in ['launch.json','start.json','pid.json','exit.json','receipt.json']:
 p=w/n
 if p.exists():r[n]=json.loads(p.read_text())
pid=r.get('pid.json',{}).get('pid');cp=Path('/proc')/str(pid)/'cmdline'
cmd=cp.read_bytes().decode().replace('\x00',' ') if cp.exists() else ''
r['task_process_running']=str(w) in cmd
for n in ['run.stdout','run.stderr','supervisor.stderr']:
 p=w/n
 if p.exists():r[n]=p.read_text(errors='replace')[-7000:]
if (w/'exit.json').exists():
 for p in sorted(w.rglob('*')):
  if p.is_file() and p.suffix.lower()!='.rds' and p.stat().st_size<18000000:
   b=p.read_bytes();r['files'].append(dict(path=str(p.relative_to(w)),bytes=len(b),sha256=hashlib.sha256(b).hexdigest(),data=base64.b64encode(b).decode()))
print(json.dumps(r))
'''
    r=json.loads(t.request(label,payload));files=r.pop('files')
    for x in files:
        p=RUN/'remote'/stage/x['path'];p.parent.mkdir(parents=True,exist_ok=True)
        b=base64.b64decode(x['data']);assert len(b)==x['bytes'] and hashlib.sha256(b).hexdigest()==x['sha256']
        if p.exists():assert p.read_bytes()==b,'Preserve changed output; do not overwrite'
        else:p.write_bytes(b)
    t.save(RUN/(label+'.json'),r);print(json.dumps(r,ensure_ascii=False,indent=2));print('collected',len(files))

def seal():
    payload='rootpath='+repr(REMOTE)+'\n'+r'''
import os,json,hashlib,time
from pathlib import Path
root=Path(rootpath);cfg=json.loads((root/'inputs.json').read_text());rows=[];post=[];procs=[]
for stage in ['M0','analysis']:
 w=root/stage;ex=json.loads((w/'exit.json').read_text());assert ex['exit']==0
 pid=json.loads((w/'pid.json').read_text())['pid'];cp=Path('/proc')/str(pid)/'cmdline';cmd=cp.read_bytes().decode().replace('\x00',' ') if cp.exists() else ''
 assert str(w) not in cmd;procs.append(dict(stage=stage,exit=ex['exit'],pid=pid,task_process_running=False))
 for p in sorted(w.rglob('*')):
  if p.is_file():
   with p.open('rb') as f:h=hashlib.file_digest(f,'sha256').hexdigest()
   rows.append(dict(path=str(p.relative_to(root)),bytes=p.stat().st_size,sha256=h))
for x in cfg['scientific_inputs']:
 p=root/'inputs'/x['staged_name']
 with p.open('rb') as f:h=hashlib.file_digest(f,'sha256').hexdigest()
 assert h==x['sha256'];post.append(dict(path=x['path'],sha256=h,pre_post_same=True))
p=Path(cfg['source']['path'])
with p.open('rb') as f:h=hashlib.file_digest(f,'sha256').hexdigest()
assert h==cfg['source']['sha256'] and p.stat().st_size==cfg['source']['bytes']
result=dict(status='REMOTE_EXECUTION_STOPPED',host=os.uname().nodename,time=time.time(),processes=procs,inputs=post,source_post_sha256=h,new_RDS_files=[str(p) for p in root.rglob('*.rds')],artifacts=rows)
assert not result['new_RDS_files'];dest=root/'remote_output_manifest.json';assert not dest.exists();dest.write_text(json.dumps(result,indent=2));print(json.dumps(result))
'''
    r=json.loads(t.request('ssh06_seal',payload));t.save(RUN/'remote_output_manifest.json',r)
    print(json.dumps(dict(status=r['status'],files=len(r['artifacts']),inputs=len(r['inputs']),processes=r['processes']),indent=2))

if __name__=='__main__':
    a=sys.argv[1:]
    if a[0]=='start':start()
    elif a[0]=='launch':
        assert a[1] in ['M0','analysis']
        if a[1]=='analysis':assert json.loads((RUN/'remote/M0/receipt.json').read_text())['status']=='ACTUAL_ENVIRONMENT_PASS'
        t.phase(a[1],SCRIPT,'/usr/local/bin/Rscript',a[2])
    elif a[0]=='collect':collect(a[1],a[2])
    elif a[0]=='seal':seal()

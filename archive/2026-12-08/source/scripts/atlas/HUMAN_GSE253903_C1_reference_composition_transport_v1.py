"""Single-authorized-run transport; reuse bounded SSH and preservation helpers."""
import base64
import json
import shutil
import sys
from pathlib import Path
import HUMAN_GSE253903_feasibility_transport as t
import HUMAN_GSE253903_function_input_transport_v1 as parent

P = 'HUMAN-GSE253903-C1-REFERENCE-COMPOSITION-SENSITIVITY-01'
RUN = t.ROOT/'results/HUMAN_GSE253903_C1_REFERENCE_COMPOSITION_SENSITIVITY_01_v1/run01'
REMOTE = '/home/data/t130627/coronary_Tcell/atlas/results/HUMAN_GSE253903_C1_REFERENCE_COMPOSITION_SENSITIVITY_01_v1/run01'
t.RUN=RUN; t.REMOTE=REMOTE; parent.RUN=RUN; parent.REMOTE=REMOTE

def start():
    assert not RUN.exists(), 'Existing run: inspect, do not restart'
    freeze=t.ROOT/f'results/tables/{P}_design_freeze_v1.json'
    f=json.loads(freeze.read_text(encoding='utf-8'))
    items=f['inputs']+[f['taskbook'],dict(path=str(freeze.relative_to(t.ROOT)),bytes=freeze.stat().st_size,sha256=t.sha(freeze))]
    for rel in ['scripts/atlas/HUMAN_GSE253903_C1_reference_composition_transport_v1.py','scripts/atlas/HUMAN_GSE253903_C1_reference_composition_M0_v1.R','scripts/atlas/HUMAN_GSE253903_C1_reference_composition_analysis_v1.R']:
        p=t.ROOT/rel;items.append(dict(path=rel,bytes=p.stat().st_size,sha256=t.sha(p),role='FROZEN_EXECUTION_ADAPTER'))
    for i,x in enumerate(items):
        p=t.ROOT/x['path']
        assert p.stat().st_size==x['bytes'] and t.sha(p)==x['sha256'],x['path']
        x['staged_name']=f'{i:02d}__{p.name}'
    RUN.mkdir(parents=True)
    for n in ['AGENTS.md','PROJECT_CURRENT.md','STATUS.md']:shutil.copy2(t.ROOT/n,RUN/(n+'.start_snapshot'))
    cfg=dict(task=P,authorization_time=t.now(),user_authorization='Start after logic/code review; fix ordinary technical issues, preserve frozen scientific rules. Complete bounded comparison then stop.',source=f['source_rds'],patients=f['patients'],scientific_inputs=items,resources=f['analysis_lock'],software_expected={'R':'4.5.3','Seurat':'5.5.1','SeuratObject':'5.4.0','Matrix':'1.7.4','edgeR':'4.8.2','limma':'3.66.0','statmod':'1.5.2'})
    t.save(RUN/'inputs.json',cfg)
    review=dict(status='READY_FOR_ENVIRONMENT_PREFLIGHT',date=t.now(),scientific_change=False,findings=[
      'Original LOO_5 is six-patient 136/452 baseline, not the seven-patient main fit.',
      'No existing script implements U restriction; a scoped adapter is required, not execution of the old seven-patient driver.',
      'Freeze 864 fit features / 853 test family; no new expression filtering; all-zero features remain NA with BH n=853.',
      'S_depth must be computed from U, not inherited C+U overlap flags; six-patient eligibility precedes new effects.',
      'Persisting direction alone is not a new identity or independent evidence grade.',
      'No effects are consulted to choose patients, depth cutoffs, or analysis branches.'
    ],local_compile='PASS',old_models_rerun=False)
    t.save(RUN/'prelaunch_logic_code_review.json',review)
    t.log('USER_AUTHORIZED_EXECUTION',task=P,prelaunch_review=review['status'])
    blobs=[dict(name=x['staged_name'],sha256=x['sha256'],data=base64.b64encode((t.ROOT/x['path']).read_bytes()).decode()) for x in items]
    payload='rootpath='+repr(REMOTE)+'\ncfg='+repr(cfg)+'\nblobs='+repr(blobs)+'\n'+r'''
import os,json,base64,hashlib,time
from pathlib import Path
root=Path(rootpath);assert not root.exists(),'Existing remote run: inspect, do not relaunch'
p=Path(cfg['source']['path']);assert p.stat().st_size==cfg['source']['bytes']
with p.open('rb') as q:h=hashlib.file_digest(q,'sha256').hexdigest()
assert h==cfg['source']['sha256'],'Source RDS identity conflict'
mem=Path('/proc/meminfo').read_text();avail=int([l.split()[1] for l in mem.splitlines() if l.startswith('MemAvailable:')][0])
assert avail>4*1024*1024,'Insufficient free memory'
load=os.getloadavg();cpu=os.cpu_count()
root.mkdir(parents=True);(root/'inputs').mkdir()
for x in blobs:
 b=base64.b64decode(x['data']);assert hashlib.sha256(b).hexdigest()==x['sha256'];(root/'inputs'/x['name']).write_bytes(b)
cfg['available_workers']=2 if load[0]<cpu-2 else 1
(root/'inputs.json').write_text(json.dumps(cfg,indent=2))
r=dict(host=os.uname().nodename,time=time.time(),load=load,cpu_count=cpu,available_memory_KiB=avail,workers=cfg['available_workers'],source_sha256=h,source_bytes=p.stat().st_size,inputs_staged=len(blobs),real_RDS_read=False)
(root/'probe.json').write_text(json.dumps(r,indent=2));print(json.dumps(r))
'''
    r=json.loads(t.request('ssh01_stage_probe',payload));t.save(RUN/'remote_probe.json',r);print(json.dumps(r,indent=2))

if __name__=='__main__':
    a=sys.argv[1:]
    if a[0]=='start':start()
    elif a[0]=='launch':
        stage=a[1];assert stage in ['M0','analysis']
        if stage=='analysis':
            assert json.loads((RUN/'remote/M0/receipt.json').read_text())['status']=='ACTUAL_ENVIRONMENT_PASS'
        script=f'scripts/atlas/HUMAN_GSE253903_C1_reference_composition_{stage}_v1.R'
        t.phase(stage,script,'/usr/local/bin/Rscript',a[2])
    elif a[0]=='collect':parent.collect(a[1],a[2])
    elif a[0]=='seal':parent.seal()

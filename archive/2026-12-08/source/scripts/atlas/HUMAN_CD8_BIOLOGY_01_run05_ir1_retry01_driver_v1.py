"""Single authorized summary checkpoint recovery and unchanged delivery calls."""
from pathlib import Path
import sys,json,base64,difflib
sys.dont_write_bytecode=True
import HUMAN_CD8_BIOLOGY_01_run05_ir1_restart01_driver_v1 as restart
w=restart.w;ROOT=w.ROOT;NEW=restart.NEW;CONTROL=NEW/'retry01_control'
w.RUN=ROOT/w.REL/'run05_retry01'
FILES=[w.PREFIX+'retry01_'+x for x in ['core_v1.R','summary_v1.R','supervise_v1.py','driver_v1.py']]
def launch():
    assert not CONTROL.exists() and not w.RUN.exists()
    a=(ROOT/(w.PREFIX+'core_v1.R')).read_text(encoding='utf-8');b=(ROOT/FILES[0]).read_text(encoding='utf-8')
    import re
    recovered=re.sub(r'as.numeric\((sum\(x\$[^,]+,na.rm=TRUE\))\)',r'\1',b)
    assert recovered==a,'SIX_STORAGE_CASTS_ONLY'
    CONTROL.mkdir();(CONTROL/'six_storage_casts.diff').write_text(''.join(difflib.unified_diff(a.splitlines(True),b.splitlines(True))),encoding='utf-8')
    lock=w.read(NEW/'implementation_lock.json');lock['files'] += [w.rec(ROOT/p) for p in FILES]
    lock['scope']='ONE_AUTHORIZED_SUMMARY_ONLY_RECOVERY';lock['workers_this_summary']=1;lock['original_rank_effect_workers']=4
    w.io.save(CONTROL/'implementation_lock.json',lock);w.io.save(CONTROL/'preflight_pass.json',dict(status='PASS',scope='CHECKPOINT_RECOVERY_ONLY',original_environment_and_parallel_toy='REUSED',six_type_casts_only=True))
    payload=[dict(w.rec(ROOT/p),data=base64.b64encode((ROOT/p).read_bytes()).decode()) for p in FILES]
    controls=[CONTROL/'implementation_lock.json',CONTROL/'preflight_pass.json',NEW/'failed_run05_checkpoint_manifest.json']
    payload += [dict(w.rec(p),data=base64.b64encode(p.read_bytes()).decode()) for p in controls]
    code=w.HEADER+'FILES='+repr(payload)+'\n'+r'''
import time,subprocess
from HUMAN_CD8_BIOLOGY_01_run05_ir1_io_v1 import stage_file,sha
from HUMAN_CD8_BIOLOGY_01_run05_ir1_remote_v2 import related
run=root/'results/HUMAN_CD8_BIOLOGY_01_v1/run05_retry01'
assert not run.exists() and not related(),'EXISTING_RETRY_OR_PROCESS'
for x in FILES:stage_file(root/x['path'],base64.b64decode(x['data']),x['sha256'])
control=root/'results/HUMAN_CD8_BIOLOGY_01_v1/resume01_ir1_restart01/retry01_control'
out=(control/'supervisor.stdout').open('xb');err=(control/'supervisor.stderr').open('xb')
p=subprocess.Popen(['python3','scripts/atlas/HUMAN_CD8_BIOLOGY_01_run05_ir1_retry01_supervise_v1.py'],cwd=root,stdin=subprocess.DEVNULL,stdout=out,stderr=err,start_new_session=True)
for i in range(30):
 if (run/'logs/receipt.json').exists():break
 time.sleep(.1)
z=dict(supervisor_pid=p.pid,scope='SUMMARY_ONLY_NO_RDS_RELOAD_NO_RANK_NO_EFFECTS')
if (run/'logs/receipt.json').exists():z['receipt']=json.loads((run/'logs/receipt.json').read_text())
print(json.dumps(z))
'''
    z=w.request(code,'04_retry01_summary_launch',30);w.io.save(CONTROL/'actual_launch.json',z);print(z)
def status(label):
    z=w.request(w.HEADER+"from HUMAN_CD8_BIOLOGY_01_run05_ir1_remote_v2 import status\nimport HUMAN_CD8_BIOLOGY_01_run05_ir1_remote_v2 as m\nm.RUN=root/'results/HUMAN_CD8_BIOLOGY_01_v1/run05_retry01'\nprint(json.dumps(status()))\n",label,30);print(z)
def collect():
    z=w.request(w.HEADER+"import HUMAN_CD8_BIOLOGY_01_run05_ir1_remote_v2 as m\nm.RUN=root/'results/HUMAN_CD8_BIOLOGY_01_v1/run05_retry01'\nprint(json.dumps(m.collect()))\n",'06_retry01_collect',180)
    assert not w.RUN.exists();w.RUN.mkdir();manifest=[]
    for x in z['files']:
        p=(ROOT/x['path']).resolve();assert p.is_relative_to(w.RUN.resolve())
        w.io.stage_file(p,base64.b64decode(x['data']),x['sha256']);assert p.stat().st_size==x['bytes'];manifest.append({k:v for k,v in x.items() if k!='data'})
    w.io.save(NEW/'retry01_collection_manifest.json',manifest)
    w.io.save(w.RUN/'logs/implementation_lock.json',w.read(CONTROL/'implementation_lock.json'))
    print('RECOVERY COLLECTED',len(manifest))
if __name__=='__main__':
    if sys.argv[1]=='launch':launch()
    elif sys.argv[1]=='status':status(sys.argv[2])
    elif sys.argv[1]=='collect':collect()
    elif sys.argv[1]=='render':w.render()
    elif sys.argv[1]=='finalize':w.finalize()

"""Local frozen-input receipts and bounded R execution; no network or RDS."""
import os,sys,json,csv,hashlib,subprocess,shutil,time
from pathlib import Path
from datetime import datetime,timezone
ROOT=Path(__file__).resolve().parents[2]
TASK='HUMAN-GSE253903-PATIENT-SYMPTOM-ASSOCIATION-01'
RUN=ROOT/'results/HUMAN_GSE253903_PATIENT_SYMPTOM_ASSOCIATION_01_v1/run01'
RSCRIPT=Path('C:/Program Files/R/R-4.6.1/bin/Rscript.exe')
SCRIPT=ROOT/'scripts/atlas/HUMAN_GSE253903_PATIENT_SYMPTOM_ASSOCIATION_01_v1.R'
def now():return datetime.now(timezone.utc).isoformat()
def sha(p):
    with open(p,'rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def save(p,obj):
    with open(p,'x',encoding='utf-8') as f:json.dump(obj,f,ensure_ascii=False,indent=2)
def event(kind,**kw):
    item=dict(time=now(),event=kind,**kw)
    with open(RUN/'active.jsonl','a',encoding='utf-8') as f:f.write(json.dumps(item,ensure_ascii=False)+'\n')
    print(json.dumps(item,ensure_ascii=False),flush=True)
def start():
    RUN.mkdir(parents=True,exist_ok=False)
    event('ACTUAL_START',pid=os.getpid(),authorization='User explicitly approved frozen task execution, environment/input preflight first, then patient comparison and preset sensitivities; stop for Controller',workers=1,threads=1,RAM_budget_bytes=2*1024**3,SSH=False,RDS=False)
    freeze_path=ROOT/f'results/tables/{TASK}_design_freeze_v1.json'
    freeze=json.loads(freeze_path.read_text(encoding='utf-8-sig'))
    records=[freeze['taskbook'],freeze['input_manifest']]+freeze['scientific_input_integrity']
    checked=[]
    for r in records:
        p=ROOT/r['path'];h=sha(p);ok=h==r['sha256'] and p.stat().st_size==r['bytes']
        checked.append(dict(path=r['path'],bytes=p.stat().st_size,pre_sha256=h,expected_sha256=r['sha256'],passed=ok))
    save(RUN/'input_pre.json',dict(time=now(),files=checked,design_freeze_sha256=sha(freeze_path)))
    assert all(r['passed'] for r in checked),'HOLD INPUT HASH CONFLICT'
    with open(RUN/'input_pre.csv','x',encoding='utf-8-sig',newline='') as f:
        w=csv.DictWriter(f,fieldnames=checked[0]);w.writeheader();w.writerows(checked)
    for n in ['AGENTS.md','PROJECT_CURRENT.md','STATUS.md']:shutil.copy2(ROOT/n,RUN/(n+'.start_snapshot'))
    event('INPUT_BYTE_PREFLIGHT',frozen_scientific_inputs=18,taskbook_manifest=2,all_match=True)
def run(mode,label=None):
    label=label or mode
    assert (RUN/'input_pre.json').exists()
    if mode!='environment':assert (RUN/'M0_environment_PASS.txt').exists()
    out=RUN/(label+'.stdout.log');err=RUN/(label+'.stderr.log');assert not out.exists()
    env=os.environ.copy()
    for k in list(env):
        if k.startswith('LC_') or k=='LANG':env.pop(k)
    env['LANG']='en_US.UTF-8'
    for k in ['OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','VECLIB_MAXIMUM_THREADS','NUMEXPR_NUM_THREADS']:env[k]='1'
    env['R_MAX_VSIZE']='2G'
    argv=[str(RSCRIPT),'--vanilla',SCRIPT.relative_to(ROOT).as_posix(),mode,'.',RUN.relative_to(ROOT).as_posix()]
    shutil.copy2(SCRIPT,RUN/(label+'.executed.R'))
    begin=now();t=time.monotonic()
    with open(out,'xb') as fo,open(err,'xb') as fe:
        p=subprocess.Popen(argv,stdout=fo,stderr=fe,env=env,cwd=ROOT)
        event('R_START',phase=mode,pid=p.pid,argv=argv,script_sha256=sha(SCRIPT),executable_sha256=sha(RSCRIPT))
        code=p.wait()
    save(RUN/(label+'.receipt.json'),dict(start=begin,end=now(),seconds=time.monotonic()-t,pid=p.pid,argv=argv,exit_code=code,script_sha256=sha(SCRIPT),internal_threads=1,RAM_budget_bytes=2*1024**3,locale='LANG=en_US.UTF-8; inherited LC_* removed for this child only; ASCII relative arguments'))
    event('R_EXIT',phase=mode,pid=p.pid,exit_code=code)
    print(out.read_text(encoding='utf-8',errors='replace')[-5000:]);print(err.read_text(encoding='utf-8',errors='replace')[-5000:])
    assert code==0,'Technical phase failed; preserve and diagnose'
if __name__=='__main__':
    sys.stdout.reconfigure(encoding='utf-8')
    if sys.argv[1]=='start':start()
    else:run(sys.argv[1],sys.argv[2] if len(sys.argv)>2 else None)

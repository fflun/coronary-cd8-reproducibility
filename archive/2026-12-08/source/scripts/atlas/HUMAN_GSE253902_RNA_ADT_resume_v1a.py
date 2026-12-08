"""Authorized one-field erratum and isolated continuation of the frozen task."""
import csv,datetime,json,os,pathlib,shutil,subprocess,sys,threading,concurrent.futures,time
ROOT=pathlib.Path(__file__).resolve().parents[2]
TASK='HUMAN-GSE253902-RNA-ADT-COMPETING-PHENOTYPE-01'
PARENT=ROOT/'results/HUMAN_GSE253902_RNA_ADT_COMPETING_PHENOTYPE_01_v1/run01'
RUN=PARENT/'resume01'
RS='C:/Program Files/R/R-4.6.1/bin/x64/Rscript.exe'
import hashlib
def sha(p):return hashlib.sha256(pathlib.Path(p).read_bytes()).hexdigest()
def record(p):return dict(path=p.relative_to(ROOT).as_posix(),bytes=p.stat().st_size,sha256=sha(p))
lock=threading.Lock()
def log(event,**data):
    with lock:
        with (RUN/'execution.jsonl').open('a',encoding='utf-8') as f:f.write(json.dumps(dict(time=datetime.datetime.now(datetime.timezone.utc).isoformat(),event=event,**data),ensure_ascii=False)+'\n')
def save(p,obj):
    with p.open('x',encoding='utf-8') as f:json.dump(obj,f,ensure_ascii=False,indent=2)
def init():
    RUN.mkdir(exist_ok=False)
    for n in ['PROJECT_CURRENT.md','STATUS.md']:shutil.copy2(ROOT/n,RUN/(n+'.before'))
    b=ROOT/f'reports/tasks/{TASK}_executor_task_v1.md';s=ROOT/f'reports/tasks/{TASK}_program_specification_v1.json'
    assert sha(b)=='4f99d8a99889afa070d825098518a8b07d750bffec5a238b13dab74c88de7e8f'
    assert sha(s)=='f00d0bbeeaa8069fa20c6b125ebfd77a3e0db0dd548a7befcd8785dbe5a7f981'
    bt=b.read_text(encoding='utf-8');assert bt.count('（包固定默认10）')==1
    newb=b.with_name(b.name.replace('_v1.md','_v1a.md'));news=s.with_name(s.name.replace('_v1.json','_v1a.json'))
    newtext=bt.replace('（包固定默认10）','（dsb2.0.1原生FALSE分支的有效伪计数为1；按2026-09-26授权勘误）')
    newtext += '\n\n## 2026-09-26 v1a授权勘误与续行\n\n用户授权保留dsb2.0.1原生FALSE调用，把有效伪计数记录由10勘误为1。旧版不覆盖；仅修正此前文字及规范字段，不改函数、种子、面板、锚点、范围、统计单位或结论门槛。顶部NOT STARTED为原设计时点，不覆盖本次执行授权。规范使用同名program_specification_v1a.json。旧M0停止证据完整保留，环境回执复用；新执行写run01/resume01以免覆盖旧封包。M0补齐后按原M1至M4继续，完成即停。\n'
    with newb.open('x',encoding='utf-8',newline='\n') as f:f.write(newtext)
    sp=json.loads(s.read_text());assert sp['ADT_sensitivity']['default_pseudocount']==10
    sp['ADT_sensitivity']['default_pseudocount']=1
    save(news,sp)
    old=json.loads(s.read_text());compare=json.loads(news.read_text());compare['ADT_sensitivity']['default_pseudocount']=10;assert compare==old
    pre=json.loads((PARENT/'input_integrity_pre.json').read_text())
    for r in pre:assert sha(ROOT/r['path'])==r['sha256'],r['path']
    save(RUN/'input_pre.json',pre)
    # Reuse successful synthetic tests, verify stored installed package manifests.
    assert json.loads((PARENT/'M0_environment_receipt.json').read_text())['status']=='M0_ENVIRONMENT_PASS'
    assert all(r['pass']=='TRUE' for r in csv.DictReader((PARENT/'M0_synthetic_checks.csv').open()))
    freeze=dict(task=TASK,status='ERRATUM FROZEN / EXECUTION AUTHORIZED',authorized_at=datetime.datetime.now(datetime.timezone.utc).isoformat(),change='ADT_sensitivity.default_pseudocount 10 -> 1 only; original define.pseudocount=FALSE retained',old_taskbook=record(b),old_specification=record(s),taskbook=record(newb),specification=record(news),old_evidence_manifest=record(ROOT/f'results/tables/{TASK}_M0_output_manifest_v1.csv'),environment_reused=True,new_result_directory=RUN.relative_to(ROOT).as_posix(),other_scientific_rules_unchanged=True,real_expression_read_before_freeze=False)
    save(ROOT/f'results/tables/{TASK}_erratum_freeze_v1a.json',freeze)
    log('ERRATUM_FROZEN',**freeze)
    print(json.dumps(freeze,ensure_ascii=False,indent=2))
def run_r(stage,*args):
    tag='_'.join([stage,*args]);out=RUN/(tag+'.stdout');err=RUN/(tag+'.stderr')
    if out.exists():
        attempt=2
        while (RUN/(tag+f'_attempt{attempt}.stdout')).exists():attempt+=1
        tag+=f'_attempt{attempt}';out=RUN/(tag+'.stdout');err=RUN/(tag+'.stderr')
    env=os.environ.copy()
    for k in list(env):
        if k.startswith('LC_') or k in ['LANG','LANGUAGE']:env.pop(k,None)
    env.update(OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1')
    script='scripts/atlas/HUMAN_GSE253902_RNA_ADT_collect_v1a.R' if stage=='collect' else 'scripts/atlas/HUMAN_GSE253902_RNA_ADT_execute_v1a.R'
    cmd=[RS,'--vanilla',script,stage,*args]
    log('START',command=cmd)
    with out.open('wb') as o,err.open('wb') as e:
        p=subprocess.Popen(cmd,env=env,stdout=o,stderr=e);save(RUN/(tag+'_pid.json'),dict(pid=p.pid,stage=stage));rc=p.wait()
    log('EXIT',stage=stage,args=args,returncode=rc)
    print(tag,rc,flush=True)
    if rc:print(err.read_text(errors='replace'));raise RuntimeError('R failure '+tag)
if __name__=='__main__':
    os.chdir(ROOT)
    if sys.argv[1]=='init':init()
    elif sys.argv[1]=='parallel':
        with concurrent.futures.ThreadPoolExecutor(max_workers=2) as ex:list(ex.map(lambda i:run_r(sys.argv[2],str(i)),range(1,7)))
    else:run_r(*sys.argv[1:])

"""Bounded recovery only. Never deserializes RDS or performs scientific analysis."""
import os,sys,json,hashlib,tarfile,subprocess,traceback,socket
from pathlib import Path,PurePosixPath
from datetime import datetime,timezone
REL=Path('results/HUMAN_CD8_BIOLOGY_01_v1')
RROOT=Path('/home/data/t130627/coronary_Tcell/atlas')
ARCHIVE_SHA='1bd0b5d5f324ca17a69b2bd044d66f8894375ca46f3dfddb63da521ea4c95b45'
PRE_SHA='6f69dab379d3f8f0e383c494c491c76bcb2a4e7a1aafc8e194d4fae07859e781'
RDS_SHA='52cf5371482f82c5d12d9af7dd782252395f3ef00e100611893b40808a134634'
TASK='HUMAN-CD8-BIOLOGY-01-STAGING-RECOVERY-01'
def utc():return datetime.now(timezone.utc).isoformat()
def digest_stream(f,algorithm='sha256'):
    f.seek(0);h=hashlib.new(algorithm)
    for b in iter(lambda:f.read(1048576),b''):h.update(b)
    return h.hexdigest()
def sha(p):
    with p.open('rb') as f:return digest_stream(f)
def record(p):return dict(path=str(p),bytes=p.stat().st_size,sha256=sha(p))
def save(p,x):
    with p.open('x',encoding='utf-8') as f:json.dump(x,f,ensure_ascii=False,indent=2)
def check(v,message):
    if not v:raise RuntimeError(message)
def archive_validate(path):
    # The same descriptor verifies whole archive before AND after reading all members.
    with path.open('rb') as f:
        check(os.fstat(f.fileno()).st_size==42117120 and digest_stream(f)==ARCHIVE_SHA,'archive hash/bytes')
        f.seek(0)
        with tarfile.open(fileobj=f,mode='r:') as tar:
            members=tar.getmembers();names=[m.name for m in members]
            check(len(names)==len(set(names)),'duplicate archive members')
            for m in members:
                p=PurePosixPath(m.name)
                check(not p.is_absolute() and '..' not in p.parts and '\\' not in m.name and ':' not in m.name,'unsafe archive path')
                check(m.isfile() or m.isdir(),'nonordinary archive member')
            pm=tar.getmember('local_pre.json');check(pm.isfile(),'local_pre not regular')
            pb=tar.extractfile(pm).read();check(hashlib.sha256(pb).hexdigest()==PRE_SHA,'local_pre hash')
            rows=json.loads(pb);check(len(rows)==49 and len({r['path'] for r in rows})==49,'49 unique snapshots')
            expected={'inputs/'+r['path']:r for r in rows}
            expected['local_pre.json']=dict(bytes=len(pb),sha256=PRE_SHA)
            dirs=set()
            for n in expected:
                dirs.update(str(p) for p in PurePosixPath(n).parents if str(p)!='.')
            check({m.name for m in members if m.isfile()}==set(expected),'file member closure')
            check({m.name for m in members if m.isdir()}==dirs,'directory member closure')
            payload={};audit=[]
            for m in members:
                if m.isdir():continue
                b=tar.extractfile(m).read();e=expected[m.name];h=hashlib.sha256(b).hexdigest()
                check(len(b)==e['bytes'] and h==e['sha256'],'member hash '+m.name)
                payload[m.name]=b;audit.append(dict(path=m.name,bytes=len(b),sha256=h,regular=True,safe=True))
        check(digest_stream(f)==ARCHIVE_SHA,'archive mutated during validation')
    return payload,audit,rows
def extract_validated(payload,target):
    # target was created exclusively by this invocation, and contains only recovery.
    for name,b in payload.items():
        dest=target/name
        check(dest.resolve().is_relative_to(target.resolve()),'destination escape')
        for parent in dest.parents:
            if parent==target:break
            check(not parent.is_symlink(),'destination symlink')
        dest.parent.mkdir(parents=True,exist_ok=True)
        with dest.open('xb') as f:f.write(b)
    return [record(target/name) for name in sorted(payload)]
def old_inventory(root):
    return [dict(path=str(p.relative_to(root)),type='dir' if p.is_dir() else 'file',size=p.stat().st_size if p.is_file() else None,sha256=sha(p) if p.is_file() else None) for p in sorted(root.rglob('*'))]
def processes():
    result=[]
    for proc in Path('/proc').iterdir():
        if not proc.name.isdigit() or int(proc.name) in [os.getpid(),os.getppid()]:continue
        try:
            cmd=(proc/'cmdline').read_bytes().replace(b'\0',b' ').decode(errors='replace')
            comm=(proc/'comm').read_text().strip()
            if comm in ['R','Rscript','python','python3'] and ('HUMAN_CD8_BIOLOGY' in cmd or 'human_cd8_recovery' in cmd):result.append(dict(pid=int(proc.name),comm=comm,command=cmd))
        except (OSError,PermissionError):pass
    return result
def remote_state():
    import pwd
    old=RROOT/REL/'run01';new=RROOT/REL/'run02';rds=RROOT/'objects/atlas_CD8_only_provisional_v1.rds'
    check(socket.gethostname()=='staru06-server' and pwd.getpwuid(os.getuid()).pw_name=='t130627','host/user mismatch')
    a=record(old/'transport/input_bundle.tar');r=record(rds)
    with rds.open('rb') as f:r['md5']=digest_stream(f,'md5')
    check(a['bytes']==42117120 and a['sha256']==ARCHIVE_SHA,'remote archive mismatch')
    check(r['bytes']==212601105 and r['sha256']==RDS_SHA and r['md5']=='43e1d7f3fd37b75de44a2062cea99570','RDS raw hash mismatch')
    return dict(host=socket.gethostname(),user='t130627',archive=a,rds=r,run01=old_inventory(old),run02_exists=new.exists(),processes=processes())
def remote(mode):
    new=RROOT/REL/'run02';old=RROOT/REL/'run01'
    if mode=='query':
        receipt=new/'recovery/remote_receipt.json'
        print(json.dumps(dict(processes=processes(),files=old_inventory(new) if new.exists() else [],receipt=json.loads(receipt.read_text()) if receipt.exists() else None)));return
    pre=remote_state();check(not pre['run02_exists'] and not pre['processes'],'remote path/process conflict')
    if mode=='preflight':print(json.dumps(pre));return
    check(mode=='extract','unknown mode')
    payload,audit,rows=archive_validate(old/'transport/input_bundle.tar')
    new.mkdir(exist_ok=False);recovery=new/'recovery';recovery.mkdir()
    save(recovery/'remote_started.json',dict(utc=utc(),pid=os.getpid(),mode='stdin_one_write_call',helper_sha256=hashlib.sha256(HELPER_SOURCE.encode()).hexdigest()))
    with (recovery/'helper.py').open('x',encoding='utf-8') as f:f.write(HELPER_SOURCE)
    try:
        extraction=extract_validated(payload,new)
        for a in audit:
            p=new/a['path'];check(p.stat().st_size==a['bytes'] and sha(p)==a['sha256'],'extraction post hash')
        post=remote_state()
        check(pre['run01']==post['run01'] and pre['rds']==post['rds'],'remote preservation failure')
        check(not post['processes'],'conflicting process after extraction')
        check({p.name for p in new.iterdir()}=={'inputs','local_pre.json','recovery'},'unexpected scientific directory')
        receipt=dict(status='RECOVERY_EXTRACTION_COMPLETE',utc=utc(),pid=os.getpid(),pre=pre,post=post,archive_member_audit=audit,extraction_manifest=extraction,scientific_steps='NOT_EXECUTED',expression_read=False)
        save(recovery/'remote_receipt.json',receipt)
        print(json.dumps(receipt),flush=True)
    except Exception:
        with (recovery/'remote_error.log').open('x',encoding='utf-8') as f:f.write(traceback.format_exc())
        raise
def local_preservation(root):
    old=root/REL/'run01';mf=old/'tables/output_manifest.csv'
    import csv
    check(sha(mf)=='b674e2772612b912f14da790530bdef2fd0de1543331a68bb41347ebff6425f9','run01 manifest')
    check(sha(old/'logs/seal.json')=='05a74207fbcd5ae0e09690ecc107e09360bed4699965122cb9a27e76689d0de8','run01 seal')
    with mf.open(encoding='utf-8-sig',newline='') as f:rr=list(csv.DictReader(f))
    check(len(rr)==59,'59 outputs')
    for r in rr:
        p=root/r['path'];check(p.stat().st_size==int(r['bytes']) and sha(p)==r['sha256'],'old output '+str(p))
    result=[record(root/r['path']) for r in rr]+[record(mf),record(old/'logs/seal.json')]
    rows=json.loads((old/'transport/local_pre.json').read_text(encoding='utf-8'))
    for r in rows:
        for p in [root/r['path'],old/'inputs'/r['path']]:
            check(p.stat().st_size==r['bytes'] and sha(p)==r['sha256'],'49 source/copy '+str(p));result.append(record(p))
    return result
def local():
    root=Path(__file__).resolve().parents[2];new=root/REL/'run02';old=root/REL/'run01'
    report=root/'reports/HUMAN-CD8-BIOLOGY-01_STAGING-RECOVERY-01_executor_evidence_v1.md'
    check(not new.exists() and not report.exists(),'local target/report exists')
    fr=root/'results/tables/HUMAN-CD8-BIOLOGY-01-STAGING-RECOVERY-01_task_freeze_v1.json'
    check(sha(fr)=='15211fa1ebc06f277257f9bb54bc8cff870ea28ad18fd76193bac89c27d34656','recovery freeze')
    freeze=json.loads(fr.read_text(encoding='utf-8'))
    for r in freeze['artifacts']:
        p=root/r['path'];check(p.stat().st_size==r['bytes'] and sha(p)==r['sha256'],'recovery control')
    science=json.loads((root/'results/tables/HUMAN-CD8-BIOLOGY-01_task_freeze_v1.json').read_text())
    for k in ['taskbook','manifest','programs','controller_memo','builder']:
        r=science[k];p=root/r['path'];check(p.stat().st_size==r['bytes'] and sha(p)==r['sha256'],'science control '+k)
    pre=local_preservation(root);payload,audit,rows=archive_validate(old/'transport/input_bundle.tar')
    new.mkdir(exist_ok=False);rec=new/'recovery';rec.mkdir()
    source=Path(__file__).read_text(encoding='utf-8');request_source='HELPER_SOURCE = '+repr(source)+'\n'+source
    save(rec/'local_pre.json',pre);save(rec/'local_archive_audit.json',audit)
    controls=[fr,Path(__file__).resolve()]+[root/r['path'] for r in freeze['artifacts']]
    save(rec/'control_manifest.json',[record(p) for p in controls])
    save(rec/'execution_plan.json',dict(transport='stdin helper; remote archive reused; no retransmission',max_preflight=2,max_write=1,max_postfailure_query=1,workers=1,memory_limit_GB=1,helper_sha256=hashlib.sha256(source.encode()).hexdigest()))
    calls=[]
    def call(mode,label):
        request=dict(label=label,mode=mode,start=utc(),helper_sha256=hashlib.sha256(source.encode()).hexdigest())
        save(rec/(label+'_request.json'),request)
        cmd=['ssh','-o','BatchMode=yes','-o','ConnectTimeout=10','-o','ServerAliveInterval=10','-o','ServerAliveCountMax=2','-p','8061','t130627@biotrainee.cn','python3 - '+mode]
        with (rec/(label+'.stdout')).open('xb') as out,(rec/(label+'.stderr')).open('xb') as err:
            try:code=subprocess.run(cmd,input=request_source.encode(),stdout=out,stderr=err,timeout=180).returncode
            except subprocess.TimeoutExpired:code='TIMEOUT'
        request.update(end=utc(),returncode=code);calls.append(request);save(rec/(label+'_result.json'),request)
        return code
    status='RETURN / TRANSPORT INTERRUPTED OR INTEGRITY CONFLICT';problem=None
    try:
        rc=call('preflight','preflight_1')
        if rc in [255,'TIMEOUT']:rc=call('preflight','preflight_2')
        check(rc==0,'readonly preflight unsuccessful')
        rc=call('extract','extract_once')
        if rc in [255,'TIMEOUT']:
            call('query','post_interruption_readonly');raise RuntimeError('Write confirmation interrupted; no write retry')
        check(rc==0,'remote extraction returned conflict')
        receipt=json.loads((rec/'extract_once.stdout').read_text(encoding='utf-8'))
        check(receipt['status']=='RECOVERY_EXTRACTION_COMPLETE' and len(receipt['extraction_manifest'])==50,'receipt incomplete')
        check(receipt['archive_member_audit']==audit,'local/remote member audit mismatch')
        save(rec/'remote_receipt_copy.json',receipt)
        # Local counterpart uses the identical fully validated archive bytes, not a restaging upload.
        extraction=extract_validated(payload,new)
        for a in audit:check(sha(new/a['path'])==a['sha256'],'local extraction hash')
        save(rec/'local_extraction_manifest.json',extraction)
        post=local_preservation(root);check(pre==post,'local preservation drift')
        save(rec/'preservation_pre_post.json',dict(unchanged=True,records=len(pre),pre=pre,post=post))
        status='STAGING RECOVERY COMPLETE / PROPOSED RECOVERY PASS / AWAITING CONTROLLER REVIEW'
    except Exception:
        problem=traceback.format_exc()
        with (rec/'error.log').open('x',encoding='utf-8') as f:f.write(problem)
        try:save(rec/'preservation_after_return.json',dict(unchanged=pre==local_preservation(root)))
        except Exception:save(rec/'preservation_after_return.json',dict(unchanged=False,error=traceback.format_exc()))
    save(rec/'recovery_QC.json',dict(status=status,problem=problem,call_history=calls,scientific_steps='NOT_EXECUTED',expression_read=False,scientific_gate_passed=False))
    with report.open('x',encoding='utf-8') as f:
        f.write('# HUMAN-CD8-BIOLOGY-01-STAGING-RECOVERY-01 EXECUTOR EVIDENCE\n\n'+status+'\n\n')
        f.write('仅执行传输恢复，原run01、科学任务书和STATUS均受pre/post保护。使用原已上传tar，标准输入helper，一次远端写入调用；无RDS反序列化，无比例/功能/匹配/Mouse分析。\n\n')
        f.write('成功标准：本地及远端同一已打开归档先验证50普通成员（49 snapshots+local_pre）及10祖先目录，再排他写入run02；前后hash闭合。拒绝路径穿越、重复、链接和特殊成员。成功receipt及逐文件hash见run02/recovery/remote_receipt_copy.json与local_extraction_manifest.json。\n\n')
        f.write('本次终态：'+status+'。'+('检查全部闭合；正式恢复PASS仍需Controller确认。' if problem is None else '发生停止条件；详情见recovery/error.log，不重试写入。')+'\n\n')
        f.write('产物目录：`'+str(rec)+'`；stdout/stderr、request/result、control manifest、成员审核、pre/post保护、receipt、QC及output manifest/seal均独立保留。远端原run01目录及tar与RDS原始文件bytes/MD5/SHA在receipt中前后对照。新run02不含科学tables/figures/logs。\n\n')
        f.write('RDS层、16323 barcodes、127/473、126/630/60与程序覆盖科学M0：NOT_EXECUTED。文件完整性不代表科学门禁通过。1worker串行，无并行收益，不修改科学规则。\n\n建议下一步指令：请Controller验收恢复receipt并决定恢复门禁；本执行者保持停止，不自动启动正式分析。\n')
    for name in ['active.log','sealed.log']:
        with (rec/name).open('x',encoding='utf-8') as f:f.write(utc()+' '+status+'; scientific_steps=NOT_EXECUTED\n')
    out=[record(p) for p in sorted(new.rglob('*')) if p.is_file()]+[record(report),record(Path(__file__).resolve())]
    save(rec/'output_manifest.json',out)
    save(rec/'seal.json',dict(status=status,manifest_sha256=sha(rec/'output_manifest.json'),output_records=len(out),scientific_steps='NOT_EXECUTED'))
    print(json.dumps(dict(status=status,outputs=len(out),manifest_sha256=sha(rec/'output_manifest.json'))))
if __name__=='__main__':
    if len(sys.argv)>1:remote(sys.argv[1])
    else:local()

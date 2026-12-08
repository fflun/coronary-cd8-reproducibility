"""One engineering workspace; no true analysis launch and no RDS access."""
import pathlib,json,hashlib,difflib,subprocess,inspect
from HUMAN_CD8_BIOLOGY_01_e2e_runtime_v1 import sha,save,r_command,THREAD_ENV,PACKAGES
ROOT=pathlib.Path(__file__).resolve().parents[2];OUT=ROOT/'results/HUMAN_CD8_BIOLOGY_01_v1/e2e_ir1_preflight01'
assert not OUT.exists(),'EXISTING_ENGINEERING_OUTPUT: RETURN'
records={}
prior=ROOT/'results/HUMAN_CD8_BIOLOGY_01_v1/run04/logs'
for x in json.loads((prior/'preservation_pre.json').read_text(encoding='utf-8')):records[x['path']]=dict(path=x['path'],bytes=x['bytes'],sha256=x['sha256'])
for mp,seal in [(prior/'output_manifest.json',prior/'seal.json'),(ROOT/'results/HUMAN_CD8_BIOLOGY_01_v1/e2e_review01/audit_manifest.json',ROOT/'results/HUMAN_CD8_BIOLOGY_01_v1/e2e_review01/audit_seal.json')]:
    raw=json.loads(mp.read_text(encoding='utf-8'))
    entries=raw if isinstance(raw,list) else raw.get('files',raw.get('records',[]))
    for x in entries:
        if 'path' in x:
            p=pathlib.Path(x['path']);p=p if p.is_absolute() else ROOT/p
            assert p.is_file() and sha(p)==x['sha256'],str(p)
            n=p.relative_to(ROOT).as_posix();records[n]=dict(path=n,bytes=p.stat().st_size,sha256=sha(p))
    for p in [mp,seal]:
        n=p.relative_to(ROOT).as_posix();records[n]=dict(path=n,bytes=p.stat().st_size,sha256=sha(p))
for n in ['reports/tasks/HUMAN-CD8-BIOLOGY-01-E2E-IR1_revision_plan_v1.md','reports/HUMAN-CD8-BIOLOGY-01_E2E_REVIEW_01_controller_report_v1.md','results/tables/HUMAN-CD8-BIOLOGY-01_E2E_REVIEW_01_requirement_matrix_v1.csv']:
    p=ROOT/n;records[n]=dict(path=n,bytes=p.stat().st_size,sha256=sha(p))
for x in records.values():assert sha(ROOT/x['path'])==x['sha256'] and (ROOT/x['path']).stat().st_size==x['bytes']
OUT.mkdir()
for d in ['logs','tables','figures','packaging_tests']:(OUT/d).mkdir()
save(OUT/'logs/protection_pre.json',list(records.values()))
save(OUT/'logs/current_authorization.json',dict(scope='USER_AUTHORIZED_E2E_ENGINEERING_AND_SYNTHETIC_ONLY',RDS_reads_allowed=0,human_new_scoring_allowed=0,server_science_launches_allowed=0,plan_original_status='PROPOSED; superseded only by direct current user implementation authorization',STATUS_changed=False))
old=ROOT/'scripts/atlas/HUMAN_CD8_BIOLOGY_01_executor_run04_v1.R';new=ROOT/'scripts/atlas/HUMAN_CD8_BIOLOGY_01_executor_e2e_candidate_v1.R'
(OUT/'logs/science_candidate.diff').write_text(''.join(difflib.unified_diff(old.read_text(encoding='utf-8').splitlines(True),new.read_text(encoding='utf-8').splitlines(True),fromfile=old.name,tofile=new.name)),encoding='utf-8')
argv=['C:/Program Files/R/R-4.6.1/bin/x64/Rscript.exe','--vanilla','scripts/atlas/HUMAN_CD8_BIOLOGY_01_e2e_synthetic_v1.R']
save(OUT/'logs/local_invocation_contract.json',dict(argv=argv,cwd=str(ROOT),ASCII_argv=all(a.isascii() for a in argv),mode='local_vanilla_only',env_allowlist=THREAD_ENV,real_science=False))
# Read-only package probe uses the same command builder as the future default-mode launcher.
remote=inspect.getsource(r_command)+'\n'+r'''
import json,os,socket,shutil,subprocess
cwd='/home/data/t130627/coronary_Tcell/atlas'
assert socket.gethostname()=='staru06-server'
binary=shutil.which('Rscript');assert binary
env=dict(os.environ,**THREAD_ENV)
expression='cat(R.version.string,"\\n");cat(paste(.libPaths(),collapse="|"),"\\n");'+''.join('cat("'+p+'",requireNamespace("'+p+'",quietly=TRUE),if(requireNamespace("'+p+'",quietly=TRUE)) as.character(packageVersion("'+p+'")) else "NA","\\n");' for p in PACKAGES)
argv=r_command(binary,expression)
p=subprocess.run(argv,cwd=cwd,env=env,capture_output=True,text=True)
print(json.dumps(dict(host=socket.gethostname(),binary=binary,cwd=cwd,mode='default_Rscript',argv=argv,env_allowlist=THREAD_ENV,stdout=p.stdout,stderr=p.stderr,exit_code=p.returncode,probe_passed=p.returncode==0 and all((name+' TRUE') in p.stdout for name in PACKAGES),RDS_reads=0,server_science_launches=0)))
'''
payload='THREAD_ENV='+repr(THREAD_ENV)+'\nPACKAGES='+repr(PACKAGES)+'\n'+remote
with (OUT/'logs/remote_probe.stdout').open('xb') as stdout,(OUT/'logs/remote_probe.stderr').open('xb') as stderr:
    p=subprocess.run(['ssh','-o','BatchMode=yes','-o','ConnectTimeout=10','-p','8061','t130627@biotrainee.cn','python3 -'],input=payload.encode(),stdout=stdout,stderr=stderr,timeout=60)
assert p.returncode==0,'REMOTE_READONLY_PROBE_FAILED_STOP'
contract=json.loads((OUT/'logs/remote_probe.stdout').read_text(encoding='utf-8'));save(OUT/'logs/remote_invocation_contract.json',contract)
assert contract['probe_passed'],'REMOTE_DEPENDENCY_CONTRACT_FAILED_STOP'
with (OUT/'logs/synthetic.stdout').open('xb') as stdout,(OUT/'logs/synthetic.stderr').open('xb') as stderr:
    import os
    p=subprocess.run(argv,cwd=ROOT,env=dict(os.environ,**THREAD_ENV),stdout=stdout,stderr=stderr)
save(OUT/'logs/synthetic_process_exit.json',dict(exit_code=p.returncode,RDS_reads=0,real_science_launched=False))
print((OUT/'logs/synthetic.stdout').read_text(encoding='utf-8'));print((OUT/'logs/synthetic.stderr').read_text(encoding='utf-8'))
assert p.returncode==0,'SYNTHETIC_IMPLEMENTATION_CONFLICT_STOP'

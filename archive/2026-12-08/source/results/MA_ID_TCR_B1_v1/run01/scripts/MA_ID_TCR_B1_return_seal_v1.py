"""Read-only post-stop verification and additive failure sealing; never open ZIP."""
import csv,json,hashlib,shutil,importlib.util
from pathlib import Path
from datetime import datetime,timezone
ROOT=Path(__file__).resolve().parents[2];RUN=ROOT/'results/MA_ID_TCR_B1_v1/run01'
spec=importlib.util.spec_from_file_location('b1',ROOT/'scripts/governance/MA_ID_TCR_B1_executor_v1.py');b=importlib.util.module_from_spec(spec);spec.loader.exec_module(b)
assert not (RUN/'execution_seal.json').exists()
post=[];checks=[]
for r in b.read(RUN/'input_pre.csv'):
    p=Path(r['path']);h=b.sha(p);sz=p.stat().st_size;ok=h==r['pre_sha256'] and sz==int(r['pre_bytes'])
    post.append(dict(**r,post_sha256=h,post_bytes=sz,unchanged=ok));checks.append(dict(check='post '+str(p),passed=ok,kind='post_stop_integrity'))
    assert ok,str(p)
b.write('input_pre_post.csv',post)
locked=b.read(RUN/'rna_state_prelock.csv');cross=b.read(ROOT/'results/MA_ID_TCR_INPUT_01_v1/run01/cell_key_crosswalk.csv')
for name,ok in [('prelocked566',len(locked)==566 and len({r['cell_key'] for r in locked})==566),('prelocked8joint',sum(b.tri(r['joint_flag']) is True for r in locked)==8),('crosswalk unchanged keys',{r['cell_key'] for r in locked}=={r['cell_key'] for r in cross})]:
    checks.append(dict(check=name,passed=ok,kind='post_stop_computed'));assert ok
old=ROOT/'scripts/governance/MA_ID_TCR_INPUT_01_executor_v1.py';new=ROOT/'scripts/governance/MA_ID_TCR_B1_executor_v1.py'
code_old=old.read_text(encoding='utf-8');code_new=new.read_text(encoding='utf-8')
assert 'enumerate(reader,2)' in code_old and 'enumerate(rr,1)' in code_new
checks.append(dict(check='source row key at F_ATLO row27',passed=False,kind='actual_failed_execution; traceback retained'))
checks.append(dict(check='header-inclusive numbering implementation consistent',passed=False,kind='static cause: prior2 versus current1'))
b.synthetic();checks.extend(b.CHECKS)
b.write('qc_checks.csv',checks)
b.write('failure_scope_and_outputs.csv',[dict(stage='B0',status='COMPLETED',evidence='input_pre; RNA prelock and canonical hash'),dict(stage='B1 source key',status='FAILED',evidence='error.log; row27 mismatch; off-by-one implementation'),dict(stage='receptor/group/8joint/sensitivity/grades',status='NOT_EXECUTED',evidence='stop before first new receptor projection; analytical tables absent'),dict(stage='frozen integrity',status='UNCHANGED',evidence='input_pre_post.csv'),dict(stage='authorization',status='CURRENT_USER_EXPLICIT',evidence='active.log records user instruction; no claim of independent platform audit')])
b.write('execution_parameters.csv',[dict(parameter='execution',value='local serial; CPU<=2; planned memory<=2GB; no server'),dict(parameter='restart',value='NONE; failed code retained'),dict(parameter='RNA/new sources',value='no expression/RDS/ADT/human or new source access'),dict(parameter='scope statement',value='code/log based; not system-wide OS forensic audit')])
b.log('Failure sealed: RETURN / INPUT OR IMPLEMENTATION CONFLICT; EXECUTION COMPLETE / AWAITING CONTROLLER REVIEW. No retry; no downstream.')
shutil.copyfile(RUN/'active.log',RUN/'sealed.log')
snap=RUN/'scripts';snap.mkdir(exist_ok=False)
scripts=[new,Path(__file__).resolve()]
for p in scripts:shutil.copyfile(p,snap/p.name)
report=ROOT/'reports/MA-ID-TCR-B1_executor_evidence_v1.md'
files=sorted(p for p in RUN.rglob('*') if p.is_file())+scripts+[report]
records=[dict(path=str(p.resolve()),bytes=p.stat().st_size,sha256=b.sha(p)) for p in files]
b.write('output_manifest.csv',records)
mp=RUN/'output_manifest.csv'
seal=dict(task='MA-ID-TCR-B1',utc=datetime.now(timezone.utc).isoformat(),executor_status='RETURN / INPUT OR IMPLEMENTATION CONFLICT',completion_suffix='EXECUTION COMPLETE / AWAITING CONTROLLER REVIEW',requested_analysis_complete=False,QC_pass=False,manifest_path=str(mp),manifest_bytes=mp.stat().st_size,manifest_sha256=b.sha(mp),output_records=len(records),frozen_inputs_unchanged=True,downstream_started=False)
with (RUN/'execution_seal.json').open('x',encoding='utf-8') as f:json.dump(seal,f,ensure_ascii=False,indent=2)
for r in records:assert b.sha(Path(r['path']))==r['sha256']
print(json.dumps(seal,ensure_ascii=False))

"""Seal a stopped M0 evidence package; no scientific expression reads."""
import csv,datetime,json,pathlib,shutil
from HUMAN_GSE253902_RNA_ADT_runtime_v1 import ROOT,RUN,TASK,sha,log,dump
def table(p,rows):
    with p.open('x',encoding='utf-8-sig',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
base=ROOT/'results/tables'
before=json.loads((RUN/'input_integrity_pre.json').read_text(encoding='utf-8'))
post=[]
for r in before:
    p=ROOT/r['path'];s=sha(p)
    post.append(dict(path=r['path'],bytes=p.stat().st_size,sha256=s,pre_post_same=s==r['sha256'] and p.stat().st_size==r['bytes'],role=r['role']))
assert all(r['pre_post_same'] for r in post)
table(base/f'{TASK}_M0_input_integrity_post_v1.csv',post)
checks=list(csv.DictReader((RUN/'M0_synthetic_checks.csv').open(encoding='utf-8')))
qc=[dict(check=r['check'],status='PASS',evidence_scope='SYNTHETIC_INTERFACE_ONLY',detail=r['detail']) for r in checks]
qc += [dict(check='protected_inputs_pre_post',status='PASS',evidence_scope='FILE_HASH',detail='52 records,44 distinct files'),
       dict(check='native_default_equals_one_not_ten',status='PASS',evidence_scope='SYNTHETIC_DIAGNOSIS',detail='maxdiff: 0 versus 2.37258996892874'),
       dict(check='frozen_background_parameter_consistency',status='BLOCKER',evidence_scope='METHOD_SPECIFICATION',detail='define.pseudocount FALSE implies1; frozen default_pseudocount states10'),
       dict(check='scientific_M0_release',status='RETURN',evidence_scope='STAGE_GATE',detail='No real expression interpretation or M1-M4 execution')]
table(base/f'{TASK}_M0_QC_v1.csv',qc)
dump('sources_receipt.json',dict(local_authority=[r['path'] for r in before],method_source='dsb_ModelNegativeADTnorm_canonical_source.R from installed CRAN dsb2.0.1',official_manual='https://cran.r-project.org/web/packages/dsb/refman/dsb.html',source_conflict='Manual calls default10; installed native ModelNegativeADTnorm FALSE branch adds1',real_data_read='bytes for hashes only',memory_used='navigation only; current files and native code verified',evidence_levels=dict(verified='hashes,environment,synthetic behavior',unverified='new patient lineage/background/phenotype',plan='minimal controller method-record clarification,not applied')))
log('M0_TERMINAL',status='RETURN_INPUT_OR_METHOD_CONFLICT',scientific_gate_pass=False,real_expression_read=False,old_memberships_changed=False,post_hashes_unchanged=len(post))
dump('administrative_change.json',dict(before_path=str((RUN/'PROJECT_CURRENT.md.before').relative_to(ROOT)),before_sha256=sha(RUN/'PROJECT_CURRENT.md.before'),after_path='PROJECT_CURRENT.md',after_sha256=sha(ROOT/'PROJECT_CURRENT.md'),reason='Latest authorized task execution and concrete M0 method stop; historical records preserved'))
logfile=ROOT/'logs'/f'{TASK}.log'
assert not logfile.exists()
shutil.copy2(RUN/'runtime.jsonl',logfile)
shutil.copy2(logfile,logfile.with_suffix('.log.sealed'))
paths=[p for p in RUN.iterdir() if p.is_file()]
paths += [ROOT/'scripts/atlas'/n for n in ['HUMAN_GSE253902_RNA_ADT_runtime_v1.py','HUMAN_GSE253902_RNA_ADT_v1.R','HUMAN_GSE253902_RNA_ADT_launch_v1.py','HUMAN_GSE253902_RNA_ADT_M0_closeout_v1.py']]
paths += list(base.glob(f'{TASK}_M0_*_v1.csv'))
paths += [ROOT/f'reports/{TASK}_M0_execution_report_v1.md',logfile,logfile.with_suffix('.log.sealed')]
paths=list(dict.fromkeys(paths))
rows=[dict(path=p.relative_to(ROOT).as_posix(),bytes=p.stat().st_size,sha256=sha(p),scope='M0_STOP_EVIDENCE_NOT_SCIENTIFIC_RESULT') for p in paths]
mp=base/f'{TASK}_M0_output_manifest_v1.csv';table(mp,rows)
assert all((ROOT/r['path']).stat().st_size==r['bytes'] and sha(ROOT/r['path'])==r['sha256'] for r in rows)
print(json.dumps(dict(status='M0_RETURN_SEALED',input_records_unchanged=len(post),output_manifest_records=len(rows),manifest_sha256=sha(mp),log_sha256=sha(logfile)),indent=2))

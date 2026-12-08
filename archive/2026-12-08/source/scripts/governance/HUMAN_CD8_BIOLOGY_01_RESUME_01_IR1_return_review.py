"""Local Controller receipt/integrity adjudication. No RDS or network access."""
from pathlib import Path
import datetime
import hashlib
import json
import csv
import sys

ROOT=Path(__file__).resolve().parents[2]
PRE=ROOT/'results/HUMAN_CD8_BIOLOGY_01_v1/resume01_ir1_preflight'
OUT=ROOT/'results/HUMAN_CD8_BIOLOGY_01_v1/resume01_ir1_controller_return_review01'


def read(p):return json.loads(p.read_text(encoding='utf-8-sig'))


def sha(p):
    assert p.suffix.lower()!='.rds'
    return hashlib.sha256(p.read_bytes()).hexdigest()


def main():
    assert not OUT.exists()
    manifest=read(PRE/'return_manifest.json');seal=read(PRE/'return_seal.json')
    assert sha(PRE/'return_manifest.json')==seal['manifest']['sha256']
    assert (PRE/'return_manifest.json').stat().st_size==seal['manifest']['bytes']
    assert len(manifest)==len({x['path'] for x in manifest})==77
    for x in manifest:
        p=(ROOT/x['path']).resolve();assert p.is_relative_to(ROOT.resolve())
        assert p.stat().st_size==x['bytes'] and sha(p)==x['sha256'],x['path']
    post=read(PRE/'return_input_pre_post.json')
    assert len(post)==69 and len({x['path'] for x in post})==69
    for x in post:
        p=ROOT/x['path'];assert x['unchanged'] and p.stat().st_size==x['bytes']
        assert sha(p)==x['sha256']==x['post_sha256'],x['path']
    lock=read(PRE/'implementation_lock.json')
    for x in lock['files']:
        p=ROOT/x['path'];assert p.stat().st_size==x['bytes'] and sha(p)==x['sha256']
    receipt=read(PRE/'transport/02_launch/transport_receipt.json')
    protocol=(PRE/'transport/02_launch/stderr_vv.txt').read_text(encoding='utf-8')
    assert receipt['exit_code']==255 and receipt['attempts']==1
    assert 'banner line 0: Exceeded MaxStartups' in protocol
    assert 'Authenticated to' not in protocol and 'Sending command:' not in protocol
    assert (PRE/'transport/02_launch/stdout.txt').stat().st_size==0
    toy=read(PRE/'remote_parallel_toy_result_v2.json')
    assert toy['status']=='PASS' and toy['real_RDS_reads']==0
    with (PRE/'remote_parallel_toy_trace_v2.csv').open(encoding='utf-8') as f:
        rows=[r for r in csv.DictReader(f) if r['scheduled_workers']=='4' and float(r['output_workload'])>0]
    overlap=any(x['pid']!=y['pid'] and float(x['start_epoch'])<float(y['end_epoch']) and float(x['end_epoch'])>float(y['start_epoch']) for x in rows for y in rows)
    assert overlap
    result=dict(status='RETURN ACCEPTED / PREFLIGHT PRESERVED / REAL RUN BLOCKED BY SSH PRE-AUTH ADMISSION',
                utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),return_artifacts_verified=77,
                input_pre_post_current_verified=69,implementation_files_verified=len(lock['files']),
                manifest_sha256=sha(PRE/'return_manifest.json'),implementation_lock_sha256=sha(PRE/'implementation_lock.json'),
                launch_receipt=receipt,protocol_maxstartups_verified=True,authentication_or_exec_observed=False,
                this_attempt_can_launch_science=False,remote_future_state='NOT_PROBED_AFTER_RETURN',
                toy_pass=True,toy_overlapping_nonempty_jobs=overlap,toy_unique_pids=len({r['pid'] for r in rows}),
                actual_science_parallelism='NOT_EXECUTED',controller_RDS_reads=0,controller_network_calls=0,
                historical_transport_root_cause='NOT_INFERRED',
                root_STATUS_before_administrative_update=sha(ROOT/'STATUS.md'))
    OUT.mkdir()
    with (OUT/'controller_checks.json').open('x',encoding='utf-8') as f:json.dump(result,f,ensure_ascii=False,indent=2)
    print(json.dumps({k:result[k] for k in ['status','return_artifacts_verified','input_pre_post_current_verified','implementation_files_verified','controller_RDS_reads','controller_network_calls']},ensure_ascii=False))


def seal():
    checks=read(OUT/'controller_checks.json')
    paths=[
        'reports/HUMAN-CD8-BIOLOGY-01-RESUME-01-IR1_controller_return_adjudication_v1.md',
        'results/HUMAN_CD8_BIOLOGY_01_v1/resume01_ir1_controller_return_review01/controller_checks.json',
        'scripts/governance/HUMAN_CD8_BIOLOGY_01_RESUME_01_IR1_return_review.py',
        'results/HUMAN_CD8_BIOLOGY_01_v1/resume01_ir1_preflight/return_manifest.json',
        'results/HUMAN_CD8_BIOLOGY_01_v1/resume01_ir1_preflight/return_seal.json',
        'STATUS.md']
    records=[dict(path=n,bytes=(ROOT/n).stat().st_size,sha256=sha(ROOT/n)) for n in paths]
    obj=dict(status='CONTROLLER_RETURN_ACCEPTED / PREFLIGHT_PRESERVED / BLOCKED_PRE_AUTH',
             utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),artifacts=records,
             real_scientific_result='NOT_EXECUTED_RUN05',mouse_paused=True,
             old_STATUS_sha256=checks['root_STATUS_before_administrative_update'],
             new_STATUS_sha256=sha(ROOT/'STATUS.md'),
             status_transition='Controller administrative update after input pre/post and package verification; historical records unchanged',
             automatic_retry_authorized=False,server_configuration_change_authorized=False)
    path=ROOT/'results/tables/HUMAN-CD8-BIOLOGY-01-RESUME-01-IR1_controller_return_freeze_v1.json'
    with path.open('x',encoding='utf-8') as f:json.dump(obj,f,ensure_ascii=False,indent=2)
    print(json.dumps(dict(path=path.relative_to(ROOT).as_posix(),sha256=sha(path)),ensure_ascii=False))


if __name__=='__main__':
    if sys.argv[1:] == ['--seal']:seal()
    else:main()

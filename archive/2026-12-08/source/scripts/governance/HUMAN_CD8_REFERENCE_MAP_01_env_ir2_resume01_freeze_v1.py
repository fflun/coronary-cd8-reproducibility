"""Freeze user-authorized resume and new single-retry connection policy; no SSH/RDS."""
from pathlib import Path
import json,hashlib,datetime
ROOT=Path(__file__).resolve().parents[2]
def rec(p):
    p=Path(p);b=p.read_bytes();return dict(path=str(p),bytes=len(b),sha256=hashlib.sha256(b).hexdigest(),mode='read_only')
old_path=ROOT/'results/tables/HUMAN-CD8-REFERENCE-MAP-01-ENV-IR2_controller_freeze_v1.json'
old=json.loads(old_path.read_text(encoding='utf-8-sig'));rows={};updates=[]
for r in old['inputs']:
    p=Path(r['path']);n=rec(p)
    if n['sha256']!=r['sha256']:
        assert p in (ROOT/'AGENTS.md',ROOT/'STATUS.md'),f'Unexpected drift: {p}'
        updates.append(dict(path=str(p),prior_sha256=r['sha256'],current_sha256=n['sha256'],reason='Explicit user single-retry policy / Controller technical return and new resume authorization'))
    rows[str(p)]=n
assert len(rows)==202 and len(updates)==2
task=ROOT/'reports/tasks/HUMAN-CD8-REFERENCE-MAP-01-ENV-IR2_resume01_authorization_v1.md'
extras=[old_path,task,Path(__file__),ROOT/'reports/PROJECT-SSH-DELIVERY-RECOVERY-PROTOCOL-v2.md',
 ROOT/'reports/HUMAN-CD8-REFERENCE-MAP-01-ENV-IR2_controller_return_adjudication_v1.md',
 ROOT/'results/tables/HUMAN-CD8-REFERENCE-MAP-01-ENV-IR2_controller_return_freeze_v1.json',
 ROOT/'results/tables/HUMAN-CD8-REFERENCE-MAP-01-ENV-IR2_controller_return_checks_v1.json']
base=ROOT/'results/HUMAN_CD8_REFERENCE_MAP_01_v1/run01/env_ir2'
manifest=base/'output_manifest.json';extras.append(manifest)
for r in json.loads(manifest.read_text())['files']:
    p=base/r['path'];n=rec(p);assert n['sha256']==r['sha256'] and n['bytes']==r['bytes'];extras.append(p)
probe=ROOT/'reports/diagnostics/2026-09-11_connection_recheck01'
for r in json.loads((probe/'manifest.json').read_text()):
    p=probe/r['path'];n=rec(p);assert n['sha256']==r['sha256'];extras.append(p)
extras.append(probe/'manifest.json')
for p in extras:rows[str(p)]=rec(p)
out=ROOT/'results/tables/HUMAN-CD8-REFERENCE-MAP-01-ENV-IR2_resume01_freeze_v1.json'
result=dict(task='HUMAN-CD8-REFERENCE-MAP-01-ENV-IR2 resume01',utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),
 status='AUTHORIZED / AWAITING EXECUTOR START',taskbook=rec(task),administrative_updates=updates,inputs=list(rows.values()),
 connection_policy=dict(max_attempts_per_connection_operation=2,retry_after_failure=1,retry_delay_seconds=60,stop_after_second_failure='STOP_AWAITING_USER_CHECK',new_user_direction_required_to_resume=True),
 science_parameters_changed=False,prior_results_preserved=True,RDS_reads=0,SSH=0)
with out.open('x',encoding='utf-8') as f:json.dump(result,f,ensure_ascii=False,indent=2)
print(json.dumps(dict(taskbook=rec(task),freeze=rec(out),inputs=len(rows)),ensure_ascii=False))

"""Freeze the authorized recovery inputs without installing or reading RDS objects."""
from pathlib import Path
import hashlib, json, datetime

ROOT=Path(__file__).resolve().parents[2]
RUN=ROOT/'results/HUMAN_CD8_REFERENCE_MAP_01_v1/run01'
OLD=ROOT/'results/tables/HUMAN-CD8-REFERENCE-MAP-01_input_freeze_v1.json'
AUDIT=ROOT/'results/tables/HUMAN-CD8-REFERENCE-MAP-01-ENV-IR2_local_artifact_review_v1.json'
TASK=ROOT/'reports/tasks/HUMAN-CD8-REFERENCE-MAP-01-ENV-IR2_executor_addendum_v1.md'
def record(p):
    p=Path(p); raw=p.read_bytes()
    return dict(path=str(p),bytes=len(raw),sha256=hashlib.sha256(raw).hexdigest(),mode='read_only')
old=json.loads(OLD.read_text(encoding='utf-8-sig'))
audit=json.loads(AUDIT.read_text(encoding='utf-8-sig'))
rows={};changes=[]
for item in old['inputs']:
    p=Path(item['path']);r=record(p)
    if r['sha256']!=item['sha256']:
        assert p in (ROOT/'AGENTS.md',ROOT/'STATUS.md'),f'Unexpected drift: {p}'
        changes.append(dict(path=str(p),original_sha256=item['sha256'],current_sha256=r['sha256'],reason='User environment rule / Controller return and ENV-IR2 authorization; old freeze unchanged'))
    rows[str(p)]=r
assert len(old['inputs'])==160 and len(changes)==2
extras=[OLD,AUDIT,TASK,Path(__file__),
 ROOT/'scripts/governance/HUMAN_CD8_REFERENCE_MAP_01_env_ir2_local_artifact_review_v1.py',
 ROOT/'reports/HUMAN-CD8-REFERENCE-MAP-01_environment_return_controller_adjudication_v1.md',
 ROOT/'results/tables/HUMAN-CD8-REFERENCE-MAP-01_environment_return_controller_freeze_v1.json',
 RUN/'preflight/gene_name_adaptation_lock.csv',RUN/'preflight/gene_name_adaptation_lock.json',
 RUN/'preflight/full_feature_names_lock.csv',
 ROOT/'scripts/atlas/HUMAN_CD8_REFERENCE_MAP_01_pipeline.R',
 ROOT/'scripts/atlas/HUMAN_CD8_REFERENCE_MAP_01_supervise.py',
 RUN/'logs/transport_followup01/snapshot/logs/pipeline_exit.json']
for item in audit['packages']:
    r=record(item['path'])
    assert r['sha256']==item['sha256'] and r['bytes']==item['bytes']
    extras.extend([Path(item['path']),Path(item['official_receipt_path'])])
for folder in ['sources/dependencies','env_ir1/sources']:
    extras.extend(p for p in (RUN/folder).rglob('*') if p.is_file())
extras.append(RUN/'sources/ProjecTILs_pinned.tar.gz')
for p in extras:
    rows[str(p)]=record(p)
result=dict(task='HUMAN-CD8-REFERENCE-MAP-01-ENV-IR2',created_utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),
 authorization='AUTHORIZED / USER-SUPPLIED SAME-VERSION DEPENDENCIES / ENVIRONMENT THEN ORIGINAL MAPPING',
 taskbook=record(TASK),original_taskbook=old['taskbook'],original_freeze=record(OLD),
 administrative_changes=changes,inputs=list(rows.values()),RDS_reads=0,downloads=0,ssh=0,
 user_package_originals_preserved=True,scientific_parameters_changed=False,
 executor_thread='01a03e7a-e3f0-74a3-8091-640df910f5b5',environment_preflight_required_before_science=True)
out=ROOT/'results/tables/HUMAN-CD8-REFERENCE-MAP-01-ENV-IR2_controller_freeze_v1.json'
with out.open('x',encoding='utf-8') as f:json.dump(result,f,ensure_ascii=False,indent=2)
print(json.dumps(dict(taskbook=record(TASK),freeze=record(out),input_n=len(rows),changed_administrative_only=changes),ensure_ascii=False))

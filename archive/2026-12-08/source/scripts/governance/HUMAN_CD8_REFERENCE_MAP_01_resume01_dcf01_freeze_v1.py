"""Controller evidence binding only; no SSH, install, RDS, or scientific execution."""
from pathlib import Path
import hashlib,json,datetime
root=Path(__file__).resolve().parents[2]
base=root/'results/HUMAN_CD8_REFERENCE_MAP_01_v1/run01/env_ir2/resume01'
task=root/'reports/tasks/HUMAN-CD8-REFERENCE-MAP-01-ENV-IR2_resume01_dcf01_authorization_v1.md'
def rec(p):
    p=Path(p);b=p.read_bytes()
    return dict(path=str(p),bytes=len(b),sha256=hashlib.sha256(b).hexdigest())
dag=json.loads((base/'logs/launch01/attempt2/snapshot/preflight/dependency_dag_audit.json').read_text())
assert len(dag['issues'])==3 and dag['RDS_reads']==0
rc=json.loads((base/'logs/launch01/attempt2/snapshot/logs/pipeline_exit.json').read_text())
assert rc['exit']==1 and rc['actual_exit_observed']
paths=[task,Path(__file__),root/'reports/PROJECT-SSH-DELIVERY-RECOVERY-PROTOCOL-v2.md',root/'results/tables/HUMAN-CD8-REFERENCE-MAP-01-ENV-IR2_resume01_freeze_v1.json',root/'scripts/atlas/HUMAN_CD8_REFERENCE_MAP_01_env_ir2_prepare.py',base.parent/'sources/package_manifest.json',base/'fixture/receipt.json',base/'scripts/audit.R',base/'scripts/driver.R',base/'scripts/science.R',base/'preflight/science.diff',base/'logs/launch01/attempt1/receipt.json',base/'logs/launch01/attempt2/receipt.json',base/'logs/launch01/attempt2/snapshot/preflight/dependency_dag_audit.json',base/'logs/launch01/attempt2/snapshot/preflight/path_repair.json',base/'logs/launch01/attempt2/snapshot/logs/pipeline_exit.json',base/'logs/launch01/attempt2/snapshot/logs/driver_error.json']
out=root/'results/tables/HUMAN-CD8-REFERENCE-MAP-01_resume01_dcf01_freeze_v1.json'
payload=dict(task='ENV-IR2 resume01 DCF01',status='TARGETED ENGINEERING REPAIR AUTHORIZED',utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),inputs=[rec(p) for p in paths],dag_issues=dag['issues'],science_parameters_changed=False,controller_SSH=0,controller_RDS_reads=0)
with out.open('x',encoding='utf-8') as f:json.dump(payload,f,ensure_ascii=False,indent=2)
print(json.dumps(dict(taskbook=rec(task),freeze=rec(out)),ensure_ascii=False))

"""Bind the Controller return decision and post-acceptance administrative state."""
from pathlib import Path
import hashlib,json,datetime
ROOT=Path(__file__).resolve().parents[2]
def rec(p):
    p=ROOT/p;b=p.read_bytes()
    return dict(path=str(p),bytes=len(b),sha256=hashlib.sha256(b).hexdigest())
files=['reports/HUMAN-CD8-REFERENCE-MAP-01-ENV-IR2_controller_return_adjudication_v1.md',
 'results/tables/HUMAN-CD8-REFERENCE-MAP-01-ENV-IR2_controller_return_checks_v1.json',
 'results/tables/HUMAN-CD8-REFERENCE-MAP-01-ENV-IR2_controller_freeze_v1.json',
 'reports/tasks/HUMAN-CD8-REFERENCE-MAP-01-ENV-IR2_executor_addendum_v1.md',
 'results/HUMAN_CD8_REFERENCE_MAP_01_v1/run01/env_ir2/output_manifest.json',
 'results/HUMAN_CD8_REFERENCE_MAP_01_v1/run01/env_ir2/final_phase_status.json',
 'scripts/governance/HUMAN_CD8_REFERENCE_MAP_01_env_ir2_return_review_v1.py',
 'scripts/governance/HUMAN_CD8_REFERENCE_MAP_01_env_ir2_return_freeze_v1.py',
 'reports/diagnostics/2026-09-11_local_ssh_process01/report.md','AGENTS.md','STATUS.md']
result=dict(task='HUMAN-CD8-REFERENCE-MAP-01-ENV-IR2',utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),
 verdict='TECHNICAL RETURN ACCEPTED / ENVIRONMENT PRECHECK BLOCKED / SCIENCE NOT STARTED',
 artifacts=[rec(p) for p in files],source_results_modified=False,next_cycle_authorized=False,
 executor_ended=True,execution_period_status_sha256='0a71a2c1f454df451ef4a240b67ff671197b8f2bb0229e423b0e895dbdb1bd0a',
 status_update='Controller administrative closeout only; historical pre/post unchanged')
out=ROOT/'results/tables/HUMAN-CD8-REFERENCE-MAP-01-ENV-IR2_controller_return_freeze_v1.json'
with out.open('x',encoding='utf-8') as f:json.dump(result,f,ensure_ascii=False,indent=2)
print(json.dumps(dict(freeze=rec(out.relative_to(ROOT)),report=result['artifacts'][0],verdict=result['verdict']),ensure_ascii=False))

"""Freeze Controller clarification only; does not run scientific calculations."""
from pathlib import Path
from datetime import datetime, timezone
import json, hashlib

root=Path(__file__).resolve().parents[2]
dest=root/'results/tables/HUMAN-SCRUBLET-RESTORE-01_run02_freeze_v1.json'
assert not dest.exists()
old=json.loads((root/'results/tables/HUMAN-SCRUBLET-RESTORE-01_task_freeze_v1.json').read_text(encoding='utf-8-sig'))
return_manifest=root/'results/HUMAN_SCRUBLET_RESTORE_01_v1/run01/logs/output_manifest.json'
ret=json.loads(return_manifest.read_text(encoding='utf-8-sig'))
def rec(rel):
    p=root/rel
    assert p.is_file() and p.suffix.lower()!='.rds', rel
    return {'path':rel,'bytes':p.stat().st_size,'sha256':hashlib.sha256(p.read_bytes()).hexdigest()}
for r in old['inputs']+ret['required_artifacts']:
    assert rec(r['path'])=={k:r[k] for k in ('path','bytes','sha256')}, r['path']
addendum='reports/tasks/HUMAN-SCRUBLET-RESTORE-01_run02_clarification_v1.md'
paths={r['path'] for r in old['inputs']+ret['required_artifacts']}
paths.update({addendum,'results/tables/HUMAN-SCRUBLET-RESTORE-01_task_freeze_v1.json',str(return_manifest.relative_to(root)).replace('\\','/'),
 'scripts/governance/HUMAN_SCRUBLET_RESTORE_01_run02_freeze_v1.py',
 'scripts/governance/HUMAN_SCRUBLET_RESTORE_01_contract_review_v1.py',
 'reports/reviews/HUMAN-SCRUBLET-RESTORE-01_contract_checks_v1.json',
 'reports/reviews/HUMAN-SCRUBLET-RESTORE-01_full_chain_adjudication_v1.md'})
assert not (root/'results/HUMAN_SCRUBLET_RESTORE_01_v1/run02').exists()
out={'task_id':'HUMAN-SCRUBLET-RESTORE-01','status':'RUN02 AUTHORIZED / NOT STARTED','frozen_at_utc':datetime.now(timezone.utc).isoformat(),
 'original_taskbook':old['taskbook'],'controlling_addendum':rec(addendum),
 'authorized_executor_thread':old['authorized_executor_thread'],'source_authorization_thread':old['source_authorization_thread'],
 'output_root':'results/HUMAN_SCRUBLET_RESTORE_01_v1/run02','local_workers':1,'internal_threads':1,'memory_budget_gib':4,
 'SSH_authorized_now':False,'RDS_reads_authorized':0,'Scrublet_runs_authorized':0,'boundary':old['boundary'],
 'only_recomputed_view':old['only_recomputed_view'],'features_per_recomputed_view':13,
 'original_all_unit_keys':14773,'original_scrublet_keys':2249,'applicable_mutable_effect_keys':1287,'immutable_NA_scrublet_keys':962,
 'summary_total_keys':1530,'scrublet_summary_keys':234,'mutable_summary_keys':52,'claims_total_keys':234,'mutable_claim_keys':52,
 'inputs':[rec(p) for p in sorted(paths)],'preservation':'All inputs including old taskbook/RETURN/STATUS remain unchanged. No new feature/view key.'}
with dest.open('x',encoding='utf-8') as f: json.dump(out,f,ensure_ascii=False,indent=2)
print(json.dumps({'addendum':rec(addendum),'freeze':rec(str(dest.relative_to(root)).replace('\\','/')),'n_inputs':len(out['inputs'])},ensure_ascii=False))

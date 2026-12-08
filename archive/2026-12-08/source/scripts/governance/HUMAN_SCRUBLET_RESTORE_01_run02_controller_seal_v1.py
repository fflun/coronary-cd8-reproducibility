"""Seal accepted overlay and explicit post-review STATUS administrative update."""
from pathlib import Path
from datetime import datetime,timezone
import json,hashlib
root=Path(__file__).resolve().parents[2]
dest=root/'results/tables/HUMAN-SCRUBLET-RESTORE-01_run02_controller_acceptance_freeze_v1.json'
assert not dest.exists()
def rec(rel):
    p=root/rel;assert p.is_file() and p.suffix.lower()!='.rds'
    return {'path':rel,'bytes':p.stat().st_size,'sha256':hashlib.sha256(p.read_bytes()).hexdigest()}
run='results/HUMAN_SCRUBLET_RESTORE_01_v1/run02'
manifest=json.loads((root/run/'logs/output_manifest.json').read_text(encoding='utf-8-sig'))
for r in manifest['required_artifacts']:assert rec(r['path'])==r
prior=json.loads((root/'results/tables/HUMAN-SCRUBLET-RESTORE-01_run02_freeze_v1.json').read_text(encoding='utf-8-sig'))
for r in prior['inputs']:
    if r['path']!='STATUS.md':assert rec(r['path'])==r,r['path']
old_status=next(r for r in prior['inputs'] if r['path']=='STATUS.md')
assert old_status['sha256']=='de85410fe0cf5d3786485b3e7a0f7bb98be4dcdc5992ea9b30648d9ba913371c'
paths=['STATUS.md',
 'reports/HUMAN-SCRUBLET-RESTORE-01_run02_controller_acceptance_v1.md',
 'reports/reviews/HUMAN-SCRUBLET-RESTORE-01_run02_controller_checks_v1.json',
 'scripts/governance/HUMAN_SCRUBLET_RESTORE_01_run02_controller_review_v1.py',
 'scripts/governance/HUMAN_SCRUBLET_RESTORE_01_run02_controller_seal_v1.py',
 'results/tables/HUMAN-SCRUBLET-RESTORE-01_run02_freeze_v1.json',run+'/logs/output_manifest.json']
paths += [run+'/tables/'+n+'.csv' for n in ['score_sidecar','reference_role_repaired','reviewed_metadata_repaired','all_unit_effects','cohort_direction_summary','claim_evidence_table','compact_axis_comparison','all13_scrublet_comparison','score_coverage_technical_errata']]
out={'task_id':'HUMAN-SCRUBLET-RESTORE-01','run':'run02','controller_status':'PASS / CLOSED','human_status':'PASS WITH DESCRIPTIVE LIMITATIONS','frozen_at_utc':datetime.now(timezone.utc).isoformat(),
 'accepted_scope':'exact technical score overlay plus original13-feature fixed Scrublet sensitivity and dependencies only',
 'membership':{'CD8':16323,'clusters':11,'candidate':127,'supporting':473,'primary':126,'reference':630,'strata':60},
 'old_status_verified_during_execution_and_controller_review':old_status,
 'status_administrative_update':'Controller appended accepted overlay after verifying original104 pre/post. Old manifests and task inputs retain their historical hash.',
 'old_preserved_inputs_except_status':103,'executor_artifacts_unchanged':47,
 'bindings':[rec(p) for p in paths],
 'subsequent_analysis_authorized':False,'identity_upgrade':False,'disease_inference':False,'Mouse_resume':False,
 'limitations':['score cutoff is sensitivity not singlet proof','author Scrublet implementation parameters not confirmed','GSE314596 working unit not donor','existing matching depth cluster and reference limits remain']}
with dest.open('x',encoding='utf-8') as f:json.dump(out,f,ensure_ascii=False,indent=2)
print(json.dumps({'freeze':rec(str(dest.relative_to(root)).replace('\\','/')),'bindings':len(paths),'STATUS':rec('STATUS.md')},ensure_ascii=False))

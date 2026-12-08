"""Seal reviewable design supplement; does not execute the drafted science task."""
from pathlib import Path
import hashlib,json
from datetime import datetime,timezone
R=Path(__file__).resolve().parents[2]
OUT=R/'results/tables/HUMAN-TPEX-PARALLEL-ANNOTATION-DESIGN-02_design_freeze_v2.json'
if OUT.exists():raise SystemExit('STOP: do not overwrite existing design snapshot')
def rec(p):
 p=Path(p);p=p if p.is_absolute() else R/p
 assert p.suffix.lower() not in {'.rds','.h5ad','.h5','.mtx'}
 b=p.read_bytes();return {'path':str(p),'bytes':len(b),'sha256':hashlib.sha256(b).hexdigest()}
def read(p):return json.loads((R/p).read_text(encoding='utf-8-sig'))
old=read('results/tables/HUMAN-TPEX-PARALLEL-ANNOTATION-DESIGN-01_design_freeze_v1.json')
for a in old['artifacts']:
 assert rec(a['path'])=={k:a[k] for k in ('path','bytes','sha256')},a['path']
for a in old['preserved_against_prior_verified_snapshot']:
 assert rec(a['path'])['sha256']==a['sha256'],a['path']
facts=read('results/tables/HUMAN-TPEX-PARALLEL-ANNOTATION-DESIGN-02_existing_input_facts_v1.json')
for a in facts['inputs']:
 assert rec(a['path'])=={k:a[k] for k in ('path','bytes','sha256')},a['path']
outside=Path('C:/Users/CYZ20/Documents/Codex/2026-09-10/realtime-voice-chat-2/outputs')
source_docs=[outside/n for n in ['人体Tpex识别_优化路线与论文逐步对照_讨论版v2.md','人体Tpex识别_优化路线v2_定向审查.md','人体Tpex识别_执行前需补充清单_v1.md']]
artifacts=[
 'reports/tasks/HUMAN-TPEX-PARALLEL-ANNOTATION-DESIGN-02_design_v2.md',
 'reports/tasks/HUMAN-TPEX-CLUSTER-REVIEW-01_executor_task_DRAFT_v1.md',
 'reports/HUMAN-TPEX-PARALLEL-ANNOTATION-DESIGN-02_checklist_resolution_v1.md',
 'reports/HUMAN-TPEX-PARALLEL-ANNOTATION-DESIGN-02_paper_step_addendum_v1.md',
 'results/tables/HUMAN-TPEX-PARALLEL-ANNOTATION-DESIGN-02_existing_input_facts_v1.json',
 'scripts/governance/HUMAN_TPEX_PARALLEL_DESIGN_02_inventory.py',
 'scripts/governance/HUMAN_TPEX_PARALLEL_DESIGN_02_seal.py',
]
for p in artifacts[:4]:
 t=(R/p).read_text(encoding='utf-8');assert '\ufffd' not in t and t.count('```')%2==0,p
check=(R/artifacts[2]).read_text(encoding='utf-8')
assert all(f'| {i} |' in check for i in range(1,9))
task=(R/artifacts[1]).read_text(encoding='utf-8')
assert 'NOT AUTHORIZED / NOT DISPATCHED / NOT EXECUTED' in task
assert '2worker' in task and '8GiB' in task and '5058' in task
result={
 'task':'HUMAN-TPEX-PARALLEL-ANNOTATION-DESIGN-02',
 'sealed_at_utc':datetime.now(timezone.utc).isoformat(),
 'status':'DESIGN SUPPLEMENT COMPLETE / REVIEWABLE SNAPSHOT / SCIENCE NOT AUTHORIZED',
 'next_task':'HUMAN-TPEX-CLUSTER-REVIEW-01',
 'next_task_status':'DRAFT_NOT_AUTHORIZED_NOT_DISPATCHED',
 'design_checklist_rows':8,
 'future_execution_tests_status':'NOT_EXECUTED',
 'design_inventory_scope':'existing file headers/keys/hash/availability only; no new state effects or annotations',
 'artifact_manifest':[rec(p) for p in artifacts],
 'discussion_sources_current_snapshot':[rec(p) for p in source_docs],
 'prior_design_freeze':rec('results/tables/HUMAN-TPEX-PARALLEL-ANNOTATION-DESIGN-01_design_freeze_v1.json'),
 'prior_v1_artifacts_unchanged':len(old['artifacts']),
 'prior_protected_controls_and_CSV_unchanged':len(old['preserved_against_prior_verified_snapshot']),
 'inventory_inputs_unchanged':len(facts['inputs']),
 'frozen_human_boundary':[16323,127,473],
 'STATUS_modified':False,'RDS_reads':0,'new_DE_or_scoring':False,
 'real_shadow_or_mapping_executed':False,'new_ADT_comparison':False,
 'mouse_production':'PAUSED_UNCHANGED',
 'unresolved':[
  '93-gene raw/data extraction and exact HVG list not obtained in this task.',
  'Synthetic and real rule-shadow calculations are specifications only.',
  'Reference RDS, actual labels/source coverage and calibration not inspected or executed.',
  'Whole-atlas ADT new subgroup coverage and comparisons not executed; old-query scope inspected only.',
 ],
}
with OUT.open('x',encoding='utf-8',newline='\n') as f:json.dump(result,f,ensure_ascii=False,indent=2);f.write('\n')
for a in result['artifact_manifest']:assert rec(a['path'])==a
print(json.dumps({'freeze':rec(OUT),'artifacts':len(artifacts),'checklist_design_rows':8,
 'old_v1_preserved':result['prior_v1_artifacts_unchanged'],
 'inventory_inputs_unchanged':result['inventory_inputs_unchanged'],
 'taskbook':rec(artifacts[1]),'status':result['status']},ensure_ascii=False))

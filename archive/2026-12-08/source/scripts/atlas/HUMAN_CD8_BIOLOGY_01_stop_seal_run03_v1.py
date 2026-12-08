"""Seal local preflight-entry failure; never invokes R or SSH."""
from pathlib import Path
import hashlib,json
ROOT=Path(__file__).resolve().parents[2];RUN=ROOT/'results/HUMAN_CD8_BIOLOGY_01_v1/run03';LOG=RUN/'logs'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def save(p,obj):
 with p.open('x',encoding='utf-8',newline='\n') as f:json.dump(obj,f,ensure_ascii=False,indent=2);f.write('\n')
protected=json.loads((LOG/'old_run02_preservation_pre.json').read_text(encoding='utf-8'))
for x in protected:
 p=ROOT/x['path'];x['post_sha256']=sha(p);x['post_bytes']=p.stat().st_size;x['unchanged']=x['post_sha256']==x['sha256'] and x['post_bytes']==x['bytes']
save(LOG/'old_run02_preservation_post.json',protected)
controls=[]
snapshot=json.loads((ROOT/'results/HUMAN_CD8_BIOLOGY_01_v1/run02/local_pre.json').read_text(encoding='utf-8'))
for x in snapshot:
 for base in [ROOT,ROOT/'results/HUMAN_CD8_BIOLOGY_01_v1/run02/inputs']:
  p=base/x['path'];controls.append(dict(path=str(p),sha256=sha(p),unchanged=sha(p)==x['sha256']))
for name,h in [('reports/tasks/HUMAN-CD8-BIOLOGY-01-PKEY-IR1_executor_task_v1.md','72153d5f213298885cdfa5d1e909d9c1048260e49e028e00aa0d6dbd3ba0ef08'),('results/tables/HUMAN-CD8-BIOLOGY-01-PKEY-IR1_task_freeze_v1.json','d1e0ce834f4b5ef93a137a2b5d7866d44ab708539606fdf8149c22daa2d84d36')]:
 p=ROOT/name;controls.append(dict(path=name,sha256=sha(p),unchanged=sha(p)==h))
save(LOG/'control_post.json',controls)
assert all(x['unchanged'] for x in protected+controls)
save(LOG/'failure_summary.json',dict(status='RETURN / INPUT OR IMPLEMENTATION CONFLICT',cause='Local R preflight entry cannot decode Chinese project path from commandArgs',fixtures='NOT_EXECUTED',real54_check='NOT_EXECUTED',scientific_launches=0,RDS_reads=0,SSH_connections=0,staging_attempts=0,old_run02_records_unchanged=len(protected),controls_unchanged=len(controls),scientific_conclusions='NONE',auto_retry=False))
files=list(LOG.glob('*'))+[ROOT/'reports/HUMAN-CD8-BIOLOGY-01_executor_evidence_run03_v1.md']
files+=list((ROOT/'scripts/atlas').glob('HUMAN_CD8_BIOLOGY_01_*run03_v1.*'))
records=[dict(path=p.relative_to(ROOT).as_posix(),bytes=p.stat().st_size,sha256=sha(p)) for p in sorted(files) if p.is_file()]
mp=LOG/'output_manifest.json';save(mp,records)
save(LOG/'seal.json',dict(status='RETURN / INPUT OR IMPLEMENTATION CONFLICT',manifest_sha256=sha(mp),records=len(records),awaiting_controller=True))
assert all(sha(ROOT/x['path'])==x['sha256'] for x in records)
print(json.dumps(dict(records=len(records),manifest_sha256=sha(mp),protected=len(protected),controls=len(controls))))

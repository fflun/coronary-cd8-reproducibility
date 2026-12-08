"""Seal entry-pass / remote-dependency-failure; no R/SSH execution."""
import json,hashlib,csv
from pathlib import Path
ROOT=Path(__file__).resolve().parents[2];RUN=ROOT/'results/HUMAN_CD8_BIOLOGY_01_v1/run04';LOG=RUN/'logs'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def save(p,x):
 with p.open('x',encoding='utf-8',newline='\n') as f:json.dump(x,f,ensure_ascii=False,indent=2);f.write('\n')
records=json.loads((LOG/'preservation_pre.json').read_text(encoding='utf-8'))
for x in records:
 p=ROOT/x['path'];x['post_sha256']=sha(p);x['post_bytes']=p.stat().st_size;x['unchanged']=x['sha256']==x['post_sha256'] and x['bytes']==x['post_bytes']
assert all(x['unchanged'] for x in records)
save(LOG/'preservation_post.json',records)
with (LOG/'PKEY_fixture_results.csv').open(encoding='utf-8-sig',newline='') as f:fixtures=list(csv.DictReader(f))
assert len(fixtures)==13 and all(x['pass']=='TRUE' for x in fixtures)
audit=json.loads((LOG/'remote_post_audit.json').read_text(encoding='utf-8'))
assert all(x['unchanged'] for x in audit['inputs_post']+audit['old_remote_run02_post'])
assert audit['RDS_post']['sha256']=='52cf5371482f82c5d12d9af7dd782252395f3ef00e100611893b40808a134634'
assert audit['script']['sha256']==sha(ROOT/'scripts/atlas/HUMAN_CD8_BIOLOGY_01_executor_run04_v1.R')
with (LOG/'analysis.sealed.stdout').open('xb') as f:f.write((LOG/'analysis.stdout').read_bytes())
save(LOG/'failure_summary.json',dict(status='RETURN / INPUT OR IMPLEMENTATION CONFLICT',local_fixture_checks=13,local_fixture_passed=13,local_fixture_launches=1,remote_science_launches=1,remote_exit=1,remote_M0='NOT_EXECUTED',RDS_reads=0,staging=0,science_completed=False,implementation_deviation='Local --vanilla flag also applied to remote Rscript',observed_error='jsonlite not visible under actual remote invocation',global_package_absence='NOT_ESTABLISHED',local_protected_records=len(records),post_integrity=True,remote_completion_file_exists=False))
files=[p for p in LOG.rglob('*') if p.is_file()]
files += [ROOT/'reports/HUMAN-CD8-BIOLOGY-01_executor_evidence_run04_v1.md']
files += list((ROOT/'scripts/atlas').glob('HUMAN_CD8_BIOLOGY_01_*run04_v1.*'))
manifest=[dict(path=p.relative_to(ROOT).as_posix(),bytes=p.stat().st_size,sha256=sha(p)) for p in sorted(files)]
mp=LOG/'output_manifest.json';save(mp,manifest)
save(LOG/'seal.json',dict(status='RETURN / INPUT OR IMPLEMENTATION CONFLICT',manifest_sha256=sha(mp),records=len(manifest),awaiting_controller=True))
assert all(sha(ROOT/x['path'])==x['sha256'] for x in manifest)
print(json.dumps(dict(records=len(manifest),manifest_sha256=sha(mp),protected=len(records))))

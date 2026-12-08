"""Minimal existing-key diagnostic and immutable failed-run delivery manifest. No science retry."""
import csv, json, hashlib
from pathlib import Path
from collections import Counter
ROOT=Path(__file__).resolve().parents[2]
RUN=ROOT/'results/HUMAN_CD8_BIOLOGY_01_v1/run02'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def rows(p):
 with p.open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def save(p,x):
 if p.exists():
  assert json.loads(p.read_text(encoding='utf-8'))==x
  return
 with p.open('x',encoding='utf-8',newline='\n') as f:json.dump(x,f,ensure_ascii=False,indent=2);f.write('\n')
cells=rows(RUN/'tables/reference_role_prelock.csv')
samples=rows(RUN/'inputs/results/tables/atlas_CD8_metadata_gate01_reviewed_v1_sample_manifest.csv')
count=Counter((x['dataset'],x['sample_id']) for x in cells)
cand=Counter((x['dataset'],x['sample_id']) for x in cells if x['candidate_full127'].upper() in ('TRUE','1'))
keys=Counter((x['dataset'],x['sample_id']) for x in samples)
check=dict(diagnostic_only=True,used_to_restart=False,sample_id_unique=len(keys)==len(samples),all_cell_sample_id_keys_registered=all(k in keys for k in count),all_54_counts_close_by_existing_dataset_sample_id=all(count[(x['dataset'],x['sample_id'])]==int(x['n_cd8']) and cand[(x['dataset'],x['sample_id'])]==int(x['n_candidate127']) for x in samples),mapping=[dict(sample_id=x['sample_id'],cell_sample_batch=sorted({c['sample_batch'] for c in cells if c['dataset']==x['dataset'] and c['sample_id']==x['sample_id']}),manifest_sample_batch=x['sample_batch'],n_cd8=int(x['n_cd8'])) for x in samples if x['dataset']=='GSE131778'])
save(RUN/'logs/existing_sample_id_diagnostic.json',check)
audit=json.loads((RUN/'logs/failure_remote_post_audit.json').read_text(encoding='utf-8'))
assert audit['RDS_post']['sha256']=='52cf5371482f82c5d12d9af7dd782252395f3ef00e100611893b40808a134634'
assert audit['script']['sha256']=='8d6758586cfa8cdca1d1c4226457ee775cce55c7dc1d3d42ef5f8d9ebb1c58a8'
sealed=RUN/'logs/analysis.sealed.log'
if sealed.exists():assert sealed.read_bytes()==(RUN/'logs/analysis.stdout').read_bytes()
else:
 with sealed.open('xb') as f:f.write((RUN/'logs/analysis.stdout').read_bytes())
qc=rows(RUN/'tables/failure_QC.csv')
summary=dict(status='RETURN / INPUT OR IMPLEMENTATION CONFLICT',science_completed=False,QC_passed=sum(x['passed']=='TRUE' for x in qc),QC_failed=[x['check'] for x in qc if x['passed']!='TRUE'],failed_check='54 sample counts reviewed closure',frozen_key_diagnosis=check,no_restart=True,no_staging=True,no_functional_scores=True,no_plots_due_stop=True,run01_and_recovery_not_written=True,RDS_post=audit['RDS_post'],input_remote_post_passed=all(x['match'] for x in audit['inputs_post']),input_local_post_passed=all(x['match'] for x in json.loads((RUN/'logs/failure_local_post_audit.json').read_text(encoding='utf-8'))),sealed_log_sha256=sha(sealed))
save(RUN/'logs/executor_failure_summary.json',summary)
files=[p for sub in ('tables','figures','logs') for p in (RUN/sub).rglob('*') if p.is_file()]
files += [ROOT/'reports/HUMAN-CD8-BIOLOGY-01_executor_evidence_run02_v1.md']
files += [ROOT/'scripts/atlas'/n for n in ('HUMAN_CD8_BIOLOGY_01_executor_run02_v1.R','HUMAN_CD8_BIOLOGY_01_launch_run02_v1.py','HUMAN_CD8_BIOLOGY_01_failure_collect_run02_v1.py','HUMAN_CD8_BIOLOGY_01_failure_seal_run02_v1.py')]
manifest=[dict(path=p.relative_to(ROOT).as_posix(),bytes=p.stat().st_size,sha256=sha(p)) for p in sorted(files)]
mp=RUN/'logs/science_failure_output_manifest.json';save(mp,manifest)
save(RUN/'logs/science_failure_seal.json',dict(status=summary['status'],manifest_sha256=sha(mp),manifest_records=len(manifest),formal_acceptance=False,stop=True))
assert all(sha(ROOT/x['path'])==x['sha256'] for x in manifest)
print(json.dumps(dict(summary=summary,manifest_records=len(manifest),manifest_sha256=sha(mp)),ensure_ascii=False,indent=2))

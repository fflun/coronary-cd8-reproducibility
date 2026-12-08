"""Seal Controller acceptance only; no execution or membership changes."""
from pathlib import Path
import hashlib,json,csv
R=Path(__file__).resolve().parents[2]
def sha(p):
    with p.open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
run=R/'results/MA_ID_ADT_EXPLORATORY_01_v1/run01'
paths=['reports/MA-ID-ADT-EXPLORATORY-01_controller_acceptance_v1.md','scripts/audit/MA_ID_ADT_EXPLORATORY_01_controller_checks_v1.py','results/tables/MA-ID-ADT-EXPLORATORY-01_controller_checks_v1.json','reports/tasks/MA-ID-ADT-EXPLORATORY-01_executor_task_v1.md','results/MA_ID_ADT_EXPLORATORY_01_v1/run01/output_manifest.csv','results/MA_ID_ADT_EXPLORATORY_01_v1/run01/execution_seal.json','reports/MA-ID-ADT-EXPLORATORY-01_executor_evidence_v1.md']
with (run/'remote/raw_pre_post.csv').open(encoding='utf-8-sig',newline='') as f:raw=list(csv.DictReader(f))
assert len(raw)==9 and all(r['pre_sha256']==r['post_sha256'] and r['bytes']==r['post_bytes'] for r in raw)
checks=json.loads((R/paths[2]).read_text(encoding='utf-8'));assert checks['all_pass']
record={'task':'MA-ID-ADT-EXPLORATORY-01','controller_review_date':'2026-09-09','verdict':'PASS_WITH_DESCRIPTIVE_LIMITATIONS','stage':'EXPLORATORY_PHENOTYPE_COMPLETE','TARGET_IDENTITY':'NOT_ESTABLISHED','TPEX_READY':False,'downstream_authorized':False,'frozen_membership_modified':False,'controller_checks_passed':len(checks['checks']),'source_authority':'run01 numeric outputs; final_descriptive_evidence_grade subject to Controller local/illustrative/non-diagnostic restrictions','remote_raw_verification':'9 sealed pre/post records; not current live hashes','artifacts':[{'path':s,'bytes':(R/s).stat().st_size,'sha256':sha(R/s)} for s in paths],'STATUS_point_in_time_sha256':sha(R/'STATUS.md')}
out=R/'results/tables/MA-ID-ADT-EXPLORATORY-01_reviewed_freeze_v1.json'
with out.open('x',encoding='utf-8') as f:json.dump(record,f,ensure_ascii=False,indent=2)
print(json.dumps({'path':str(out),'sha256':sha(out),'checks':len(checks['checks']),'verdict':record['verdict']}))

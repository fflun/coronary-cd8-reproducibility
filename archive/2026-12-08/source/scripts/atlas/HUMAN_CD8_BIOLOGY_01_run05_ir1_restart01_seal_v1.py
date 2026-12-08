"""Local final handoff index; never contacts the server or recomputes science."""
from pathlib import Path
import json,hashlib
ROOT=Path(__file__).resolve().parents[2];REL='results/HUMAN_CD8_BIOLOGY_01_v1/'
NEW=ROOT/REL/'resume01_ir1_restart01';RUN=ROOT/REL/'run05_retry01';PARENT=ROOT/REL/'run05'
def sha(p):
    assert p.suffix.lower()!='.rds';return hashlib.sha256(p.read_bytes()).hexdigest()
def read(p):return json.loads(p.read_text(encoding='utf-8'))
def save(p,x):
    with p.open('x',encoding='utf-8') as f:json.dump(x,f,ensure_ascii=False,indent=2)
def rec(p):return dict(path=p.relative_to(ROOT).as_posix(),bytes=p.stat().st_size,sha256=sha(p))
final=read(RUN/'logs/executor_final_receipt.json');assert final['evidence_package_complete'] and final['controller_pass'] is False
for x in read(RUN/'logs/final_output_manifest.json'):
    p=RUN/x['path'];assert p.stat().st_size==x['bytes'] and sha(p)==x['sha256']
for x in read(NEW/'failed_run05_checkpoint_manifest.json'):
    p=ROOT/x['path'];assert p.stat().st_size==x['bytes'] and sha(p)==x['sha256']
render=read(NEW/'local_render_manifest.json')
companion=RUN/'descriptive_companion.md'
save(NEW/'post_render_interpretation_provenance.json',{'initial_render_manifest':'local_render_manifest.json','initial_companion_sha256':next(x['sha256'] for x in render if x['path'].endswith('descriptive_companion.md')),'final_companion_sha256':sha(companion),'reason':'Actual numeric/coverage/depth/Scrublet and recovery-limit interpretation added before QA/final seal; initial render receipt is historical, not final binding','numeric_tables_modified':False,'images_modified_after_QA':False})
preserved={}
for manifest in [ROOT/REL/'resume01_preflight/return_manifest.json',ROOT/REL/'resume01_ir1_preflight/return_manifest.json',ROOT/'reports/diagnostics/2026-09-10_connection_recheck01/manifest.json']:
    for x in read(manifest):
        p=ROOT/x['path'];assert p.stat().st_size==x['bytes'] and sha(p)==x['sha256'];preserved[x['path']]=x
save(NEW/'old_sealed_packages_post.json',list(preserved.values()))
files=[p for base in [NEW,RUN,PARENT] for p in base.rglob('*') if p.is_file()]
files += [ROOT/'reports/HUMAN-CD8-BIOLOGY-01_run05_ir1_restart01_executor_evidence_v1.md',ROOT/'reports/reviews/HUMAN-CD8-BIOLOGY-01_run05_summary_recovery_adjudication_v1.md',ROOT/'reports/tasks/HUMAN-CD8-BIOLOGY-01-RESUME-01-IR1_restart01_authorization_v1.md',ROOT/'results/tables/HUMAN-CD8-BIOLOGY-01-RESUME-01-IR1_restart01_authorization_freeze_v1.json']
files += [ROOT/x['path'] for x in read(NEW/'retry01_control/implementation_lock.json')['files']]
files += [ROOT/'scripts/atlas/HUMAN_CD8_BIOLOGY_01_run05_ir1_restart01_driver_v1.py',Path(__file__).resolve()]
files=sorted(set(files));records=[rec(p) for p in files]
save(NEW/'evidence_package_manifest.json',records)
save(NEW/'evidence_package_seal.json',{'manifest':rec(NEW/'evidence_package_manifest.json'),'registered_files':len(records),'status':'EXECUTION COMPLETE / PROPOSED PASS WITH DESCRIPTIVE LIMITATIONS / AWAITING CONTROLLER REVIEW','strict_delivery':rec(RUN/'logs/executor_final_receipt.json'),'self_referential_exclusions':['evidence_package_manifest.json','evidence_package_seal.json'],'controller_pass':False,'science_recovery':'PARENT_FAILED_EXIT1_PLUS_SUMMARY_ONLY_RETRY_EXIT0','parallel_evidence':'CONTROLLER_ACCEPTED_PROCESS_LEVEL_SUBSTITUTE; precise job trace NOT_RECORDED','figures_origin':'LOCAL; no remote synchronization claimed'})
print('EVIDENCE_PACKAGE_FILES',len(records));print('MANIFEST_SHA256',sha(NEW/'evidence_package_manifest.json'))

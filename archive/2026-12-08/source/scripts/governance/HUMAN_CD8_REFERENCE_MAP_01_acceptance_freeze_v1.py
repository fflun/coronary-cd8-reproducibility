"""Seal Controller acceptance after package QA and administrative STATUS append."""
from pathlib import Path
import hashlib,json,datetime

ROOT=Path(__file__).resolve().parents[2]
RUN=ROOT/'results/HUMAN_CD8_REFERENCE_MAP_01_v1/run01'
OUT=ROOT/'results/tables/HUMAN-CD8-REFERENCE-MAP-01_controller_acceptance_freeze_v1.json'
assert not OUT.exists()
def sha(p):
    h=hashlib.sha256()
    with p.open('rb') as f:
        for b in iter(lambda:f.read(1048576),b''):h.update(b)
    return h.hexdigest()
def read(p):return json.loads(p.read_text(encoding='utf-8-sig'))
review=read(ROOT/'results/tables/HUMAN-CD8-REFERENCE-MAP-01_controller_final_package_review_v1.json')
assert review['result']=='PASS' and review['output_manifest_n']==797 and review['input_n']==246
assert sha(RUN/'output_manifest.json')==review['output_manifest_sha256']=='3006ae85ca2ed063a2424c5e40ea94a891a9bc06d26eed50de46e324c3753d46'
assert sha(RUN/'executor_evidence_report_zh.md')=='c54d8319d13033da9fad52a616119bfb248d25069abd0d4df937e79863bb6dbc'
assert sha(RUN/'final_phase_status.json')=='a58876dc11469f1cdbdd93f08a730d6d585afb7fd19801fca875f9fc7f81cb2e'
previous=read(ROOT/'results/tables/HUMAN-CD8-REFERENCE-MAP-01-ENV-IR2_resume01_freeze_v1.json')
changed=[]
for r in previous['inputs']:
    p=Path(r['path'])
    if sha(p)!=r['sha256'] or p.stat().st_size!=r['bytes']:changed.append(str(p.relative_to(ROOT)))
assert changed==['STATUS.md'],changed
assert 'Human参考映射正式验收收口' in (ROOT/'STATUS.md').read_text(encoding='utf-8')
paths=[
    'AGENTS.md','STATUS.md',
    'reports/PROJECT-SSH-DELIVERY-RECOVERY-PROTOCOL-v2.md',
    'reports/HUMAN-CD8-REFERENCE-MAP-01_controller_acceptance_v1.md',
    'reports/tasks/HUMAN-CD8-REFERENCE-MAP-01_executor_task_v1.md',
    'reports/tasks/HUMAN-CD8-REFERENCE-MAP-01-ENV-IR2_resume01_authorization_v1.md',
    'reports/tasks/HUMAN-CD8-REFERENCE-MAP-01-ENV-IR2_resume01_dcf01_authorization_v1.md',
    'reports/tasks/HUMAN-CD8-REFERENCE-MAP-01-ENV-IR2_resume01_version01_authorization_v1.md',
    'reports/tasks/HUMAN-CD8-REFERENCE-MAP-01-CLASS-EXPORT-IR1_executor_addendum_v1.md',
    'results/tables/HUMAN-CD8-REFERENCE-MAP-01-ENV-IR2_resume01_freeze_v1.json',
    'results/tables/HUMAN-CD8-REFERENCE-MAP-01_controller_prediction_review_v1.json',
    'results/tables/HUMAN-CD8-REFERENCE-MAP-01_controller_m2_review_v1.json',
    'results/tables/HUMAN-CD8-REFERENCE-MAP-01_controller_m2_review_v2.json',
    'results/tables/HUMAN-CD8-REFERENCE-MAP-01_controller_final_package_review_v1.json',
    'scripts/governance/HUMAN_CD8_REFERENCE_MAP_01_prediction_review_v1.py',
    'scripts/governance/HUMAN_CD8_REFERENCE_MAP_01_m2_review_v1.py',
    'scripts/governance/HUMAN_CD8_REFERENCE_MAP_01_m2_review_v2.py',
    'scripts/governance/HUMAN_CD8_REFERENCE_MAP_01_final_package_review_v1.py',
    'scripts/governance/HUMAN_CD8_REFERENCE_MAP_01_acceptance_freeze_v1.py',
]
paths += [str((RUN/n).relative_to(ROOT)) for n in ['output_manifest.json','required_artifact_manifest.json','script_manifest.json','input_post_current_authority.json','executor_evidence_report_zh.md','final_phase_status.json','mapping/sealed.json','implementation_and_input_lock.json','input/source_pre.json','input/source_post.json','figures/figure_manifest_v2.json','figures/visual_QA.json','figures/figure_legends.md','logs/actual_science_exit.json','logs/delivery_qc.json']]
assert len(paths)==len(set(paths))
artifacts=[dict(path=str(ROOT/p),bytes=(ROOT/p).stat().st_size,sha256=sha(ROOT/p)) for p in paths]
result={
    'task':'HUMAN-CD8-REFERENCE-MAP-01',
    'utc':datetime.datetime.now(datetime.timezone.utc).isoformat(),
    'controller_verdict':'PASS WITH DESCRIPTIVE AND REFERENCE-APPLICABILITY LIMITATIONS / CLOSED FOR AUTHORIZED SCOPE',
    'freeze_scope':'Reference-dependent mapping sidecars, summaries, final figure route and interpretation; original atlas/annotations/membership NOT replaced',
    'frozen_human':{'CD8':16323,'clusters':11,'candidate':127,'supporting':473,'neither':15723},
    'reference':{'cells':10045,'label_count':7,'reference_TPEX_query_working_labels':18,'all_TPEX_in_original_neither':True,'candidate127_reference_TPEX_n':0},
    'identity_upgraded':False,'next_stage_authorized':False,'Mouse_reopened':False,'C1_authorized':False,
    'executor_work_remaining':'NONE_IN_CURRENT_AUTHORIZED_SCOPE',
    'new_connection_policy':'One retry after first connection failure; after second failure stop persistently and ask user; retain each attempt log; no bypass or computation restart',
    'output_package':{'path':str(RUN),'manifest_sha256':review['output_manifest_sha256'],'files_verified':797,'required_artifacts':75,'input_pre_post_verified':246,'formal_PNG_pages':9},
    'STATUS_change':{'when':'Controller after successful final QA; no Executor change','execution_sha256':review['STATUS_execution_hash'],'after_acceptance_sha256':sha(ROOT/'STATUS.md'),'only_input_changed_since_execution':changed,'old_manifest_rewritten':False},
    'artifacts':artifacts,
    'hash_closure':'Self hash reported externally; executor full file list bound by immutable output manifest; Controller does not rewrite executor package',
}
with OUT.open('x',encoding='utf-8') as f:json.dump(result,f,ensure_ascii=False,indent=2)
print(json.dumps({'status':result['controller_verdict'],'artifacts':len(artifacts),'freeze_path':str(OUT),'freeze_sha256':sha(OUT),'report_sha256':sha(ROOT/'reports/HUMAN-CD8-REFERENCE-MAP-01_controller_acceptance_v1.md'),'STATUS_after_sha256':sha(ROOT/'STATUS.md')},ensure_ascii=False))

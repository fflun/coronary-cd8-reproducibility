"""Controller input/authorization seal only. No expression read or scientific execution."""
from pathlib import Path
import hashlib, json, csv
from datetime import datetime, timezone

R = Path(__file__).resolve().parents[2]
OUT = R / 'results/tables/HUMAN-TPEX-CLUSTER-REVIEW-01_input_freeze_v1.json'
if OUT.exists():
    raise SystemExit('STOP: existing execution freeze must not be overwritten')

def rec(path):
    p = Path(path)
    if not p.is_absolute(): p = R / p
    assert p.suffix.lower() not in {'.rds', '.h5ad', '.h5', '.mtx'}
    b = p.read_bytes()
    return dict(path=str(p), relative_path=str(p.relative_to(R)).replace('\\','/'),
                bytes=len(b), sha256=hashlib.sha256(b).hexdigest())

def obj(path): return json.loads((R / path).read_text(encoding='utf-8-sig'))

v2path='results/tables/HUMAN-TPEX-PARALLEL-ANNOTATION-DESIGN-02_design_freeze_v2.json'
assert rec(v2path)['sha256']=='9563f88ff3d6ff782d45affa130f1f10301244d6f917f140172d71cea9b652ab'
v2=obj(v2path)
for a in v2['artifact_manifest']:
    now=rec(a['path']); assert all(now[k]==a[k] for k in ('bytes','sha256')), a['path']
v1path='results/tables/HUMAN-TPEX-PARALLEL-ANNOTATION-DESIGN-01_design_freeze_v1.json'
v1=obj(v1path)
for a in v1['artifacts']:
    now=rec(a['path']); assert all(now[k]==a[k] for k in ('bytes','sha256')), a['path']
facts_path='results/tables/HUMAN-TPEX-PARALLEL-ANNOTATION-DESIGN-02_existing_input_facts_v1.json'
facts=obj(facts_path)
for a in facts['inputs']:
    now=rec(a['path']); assert all(now[k]==a[k] for k in ('bytes','sha256')),a['path']
genes=facts['prospective_canonical_readout_union']['genes']
assert len(genes)==len(set(genes))==93

table_names=[
 'atlas_CD8_only_reviewed_partition_v1.csv',
 'atlas_CD8_only_reviewed_partition_v1_cluster_decisions.csv',
 'atlas_CD8_only_reviewed_partition_v1_manifest.csv',
 'atlas_CD8_only_provisional_v1_metadata.csv',
 'atlas_CD8_only_provisional_v1_cluster_markers.csv',
 'atlas_CD8_only_provisional_v1_cluster_x_marker.csv',
 'atlas_CD8_only_provisional_v1_cluster_module_scores.csv',
 'atlas_CD8_only_provisional_v1_cluster_x_dataset.csv',
 'atlas_CD8_only_provisional_v1_cluster_x_sample.csv',
 'atlas_CD8_only_provisional_v1_cluster_concentration.csv',
 'atlas_CD8_state01_cell_program_scores.csv',
 'atlas_CD8_state01_marker_program_dictionary.csv',
 'atlas_CD8_state01_marker_availability.csv',
 'atlas_CD8_identity01_candidate_cell_working_classes.csv',
 'atlas_CD8_target01_cell_proposed_status.csv',
 'atlas_CD8_target01_orchestrator_freeze_v1.csv',
 'atlas_CD8_B1_input_stage01_manifest.csv',
]
paths=['results/tables/'+n for n in table_names]
paths += [
 'AGENTS.md','STATUS.md', v1path,v2path,facts_path,
 'reports/tasks/HUMAN-TPEX-CLUSTER-REVIEW-01_executor_task_v1.md',
 'reports/tasks/HUMAN-TPEX-CLUSTER-REVIEW-01_executor_task_DRAFT_v1.md',
 'reports/tasks/HUMAN-TPEX-PARALLEL-ANNOTATION-DESIGN-01_design_v1.md',
 'reports/tasks/HUMAN-TPEX-PARALLEL-ANNOTATION-DESIGN-02_design_v2.md',
 'reports/PROJECT-SSH-DELIVERY-RECOVERY-PROTOCOL-v1.md',
 'reports/HUMAN-TPEX-PARALLEL-ANNOTATION-DESIGN-01_interpretation_erratum_v1.md',
 'reports/HUMAN-TPEX-PARALLEL-ANNOTATION-DESIGN-02_checklist_resolution_v1.md',
 'reports/HUMAN-TPEX-PARALLEL-ANNOTATION-DESIGN-02_paper_step_addendum_v1.md',
 'results/HUMAN_SCRUBLET_RESTORE_01_v1/run02/tables/reviewed_metadata_repaired.csv',
 'results/HUMAN_SCRUBLET_RESTORE_01_v1/run02/tables/reference_role_repaired.csv',
 'results/HUMAN_SCRUBLET_RESTORE_01_v1/run02/logs/output_manifest.json',
 'results/HUMAN_CD8_BIOLOGY_01_v1/run05_retry01/tables/new_axis_cell_scores.csv',
 'results/HUMAN_CD8_BIOLOGY_01_v1/run05_retry01/tables/reference_role_prelock.csv',
 'reports/HUMAN-SCRUBLET-RESTORE-01_run02_controller_acceptance_v1.md',
 'reports/HUMAN-ADT-EXACT127-INPUT-01_delivery_recovery02_controller_acceptance_v1.md',
 'reports/HUMAN-ADT-COMPARE-01_controller_acceptance_v1.md',
 'reports/HUMAN-RNA-ADT-JOINT-01_controller_acceptance_v1.md',
 'reports/HUMAN-RNA-ADT-JOINT-01_joint_interpretation_v1.md',
 'scripts/atlas/07_cd8_only_atlas.R',
 'scripts/atlas/08_cd8_state01.R',
 'scripts/atlas/09_cd8_identity01.R',
 'scripts/atlas/10_cd8_target01.R',
 'scripts/governance/HUMAN_TPEX_CLUSTER_REVIEW_01_freeze.py',
]
base='results/HUMAN_ADT_EXACT127_INPUT_01_v1/run02/delivery_recovery02/writer_scope_v2/'
paths += [base+'manifest_complete.json']
paths += [base+'collected/original/tables/'+n for n in [
 'exact_cell_crosswalk.csv','panel_and_layer_inventory.csv','protein_counts_long.csv',
 'protein_data_long.csv','normalization_and_QC_provenance.csv']]
assert len(paths)==len(set(paths))
inputs=[rec(p) for p in paths]
with (R/'results/tables/atlas_CD8_B1_input_stage01_manifest.csv').open(encoding='utf-8-sig',newline='') as f:
    rds=next(r for r in csv.DictReader(f) if r['input_id']=='rds')
assert rds['expected_sha256']=='52cf5371482f82c5d12d9af7dd782252395f3ef00e100611893b40808a134634'
assert rds['expected_md5']=='43e1d7f3fd37b75de44a2062cea99570'
task=rec('reports/tasks/HUMAN-TPEX-CLUSTER-REVIEW-01_executor_task_v1.md')
draft=rec('reports/tasks/HUMAN-TPEX-CLUSTER-REVIEW-01_executor_task_DRAFT_v1.md')
assert draft['sha256']=='7aafac24ad9847b20add318dc757aaa13b20c675539d7f8bc11605f5070dbc6e'
assert not (R/'results/HUMAN_TPEX_CLUSTER_REVIEW_01_v1/run01').exists()
result={
 'task':'HUMAN-TPEX-CLUSTER-REVIEW-01',
 'sealed_at_utc':datetime.now(timezone.utc).isoformat(),
 'status':'AUTHORIZED / AWAITING EXECUTOR START',
 'controller_thread':'019fae29-d509-7622-93ed-00d8a1163e1c',
 'executor_thread':'01a03e7a-e3f0-74a3-8091-640df910f5b5',
 'authorization_basis':'User limited-execution delegation via original coordination thread plus current interrupted-task continuation; only formal taskbook scope authorized.',
 'taskbook':task,'prior_draft':draft,'inputs':inputs,
 'input_count':len(inputs),'prior_v1_preserved':len(v1['artifacts']),
 'prior_v2_preserved':len(v2['artifact_manifest']),'prior_inventory_preserved':len(facts['inputs']),
 'administrative_STATUS_before_sha256':'c77b19d08de52aab7cdea4c44f714fba5efa91a7f202a65cba8f5f898d61b2d5',
 'administrative_STATUS_after':rec('STATUS.md'),
 'status_change_scope':'Controller authorization prepend only; earlier execution-period snapshots unchanged; executor must not edit STATUS',
 'remote_expression_expected':dict(path=rds['path'],bytes=int(rds['expected_bytes']),md5=rds['expected_md5'],sha256=rds['expected_sha256'],live_verified_in_this_freeze=False,read_authorization='One canonical readRDS only after live integrity and membership preflight'),
 'fixed_genes':genes,'fixed_gene_count':93,
 'frozen_boundary':dict(CD8=16323,clusters=11,candidate=127,supporting=473),
 'resources':dict(max_workers=2,internal_threads=1,total_cpu=2,process_tree_memory_GiB=8,network_sessions_concurrent=1),
 'run_relative':'results/HUMAN_TPEX_CLUSTER_REVIEW_01_v1/run01',
 'controller_freeze_RDS_reads':0,'science_started':False,
 'forbidden':['new_reference_download','reference_mapping','new_DE','new_program_scoring','reclustering','new_ADT_comparison','membership_edit','disease','Mouse','C1'],
}
with OUT.open('x',encoding='utf-8',newline='\n') as f:
    json.dump(result,f,ensure_ascii=False,indent=2); f.write('\n')
for a in inputs:
    assert rec(a['path'])==a
print(json.dumps(dict(freeze=rec(OUT),taskbook=task,input_count=len(inputs),status=result['status']),ensure_ascii=False))

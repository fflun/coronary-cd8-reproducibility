"""Design-only provenance sealing. No expression, cell analysis or server access."""
import csv, json, hashlib
from pathlib import Path
from datetime import datetime, timezone
ROOT=Path(__file__).resolve().parents[2]
def sha(p):
    h=hashlib.sha256()
    with p.open('rb') as f:
        for b in iter(lambda:f.read(1048576),b''):h.update(b)
    return h.hexdigest()
def artifact(path,role):
    p=ROOT/path
    return dict(path=path,role=role,bytes=p.stat().st_size,sha256=sha(p))
def write_new(path,obj):
    with (ROOT/path).open('x',encoding='utf-8') as f:json.dump(obj,f,ensure_ascii=False,indent=2)

dictionary='results/tables/atlas_CD8_B1_function01_program_definitions.csv'
with (ROOT/dictionary).open(encoding='utf-8-sig',newline='') as f:records=list(csv.DictReader(f))
selection=sorted({r['marker'] for r in records});programs=sorted({r['program'] for r in records})
assert len(programs)==12
gmt='references/functional_programs/HUMAN-CD8-BIOLOGY-01_hallmark_2025.1.Hs_selected.gmt'
axes=[]
for line in (ROOT/gmt).read_text(encoding='utf-8').splitlines():
    name,url,*genes=line.split('\t')
    assert len(genes)==len(set(genes)) and name in ['HALLMARK_GLYCOLYSIS','HALLMARK_OXIDATIVE_PHOSPHORYLATION','HALLMARK_APOPTOSIS']
    axes.append(dict(name='definition_depleted_'+name,original_set=name,source=url,original_genes=genes,excluded_definition_genes=sorted(set(genes)&set(selection)),primary_requested_genes=[g for g in genes if g not in selection],minimum_measured_genes=10,minimum_fraction_of_depleted_requested=0.60,effect_direction_preselected=False,interpretation='same-RNA transcriptional description; not pathway enrichment or functional flux'))
assert len(axes)==3
axes.append(dict(name='tissue_retention_associated',source='https://pmc.ncbi.nlm.nih.gov/articles/PMC5646692/',original_genes=['ITGA1','ITGAE','CXCR6'],primary_requested_genes=['ITGA1','ITGAE','CXCR6'],minimum_measured_genes=3,minimum_fraction_of_depleted_requested=1.0,effect_direction_preselected=False,interpretation='exploratory RNA panel; not tissue residency identity'))
assert not (set(axes[-1]['primary_requested_genes'])&set(selection))
program_path='results/tables/HUMAN-CD8-BIOLOGY-01_program_freeze_v1.json'
write_new(program_path,dict(task_id='HUMAN-CD8-BIOLOGY-01',design_only=True,resource_release='MSigDB 2025.1.Hs',resource_source='https://data.broadinstitute.org/gsea-msigdb/msigdb/release/2025.1.Hs/h.all.v2025.1.Hs.symbols.gmt',resource_attribution='MSigDB Hallmark; Liberzon et al.; original membership preserved and definition-depleted derivative explicitly named',source_artifact=artifact(gmt,'FIXED_OFFICIAL_THREE_SET_RESOURCE'),selection_source=artifact(dictionary,'ALL_TWELVE_PROGRAM_DEFINITION_BARRIER'),definition_gene_union=selection,definition_programs=programs,axes=axes,gene_only=[dict(gene=g,evidence='DEFINITION_ASSOCIATED' if g in selection else 'SAME_RNA_SUPPLEMENTARY') for g in ['CCR7','SELL','KLF2','S1PR1']],score_rule='mean over measured genes of (average rank within frozen full cohort CD8 - 0.5)/cohort N; ties retained; fixed baseline for sensitivity',actual_expression_coverage='NOT_EVALUATED_DESIGN_ONLY'))

files={
'TASKBOOK':['reports/tasks/HUMAN-CD8-BIOLOGY-01_executor_task_v1.md'],
'CONTROLLER_DECISION':['reports/HUMAN-CD8-BIOLOGY-01_design_adjudication_v1.md','reports/CD8-TARGET-01_orchestrator_freeze.md','reports/CD8-METADATA-GATE-01_orchestrator_acceptance_and_freeze.md','reports/B0-CD8-CANDIDATE-DISTRIBUTION-01_orchestrator_acceptance.md','reports/B1-MATCH-TR1_orchestrator_acceptance_and_B1_freeze.md','reports/MA-ID-TPEX-COMPETE-01-IR1_controller_acceptance_v1.md'],
'MEMBERSHIP':['results/tables/atlas_CD8_target01_orchestrator_freeze_v1.csv','results/tables/atlas_CD8_target01_cell_proposed_status.csv','results/tables/atlas_CD8_only_reviewed_partition_v1.csv','results/tables/atlas_CD8_only_reviewed_partition_v1_cluster_decisions.csv'],
'REVIEWED_METADATA':['results/tables/atlas_CD8_metadata_gate01_reviewed_v1_'+s+'.csv' for s in ['cell_metadata','sample_manifest','donor_manifest','condition_dictionary','analysis_eligibility','candidate127_coverage','scrublet_sensitivity','manifest']],
'B0_REUSE':['results/tables/atlas_CD8_B0_distribution01_'+s+'.csv' for s in ['dataset_coverage','sample_coverage','donor_pool_coverage','technical_covariates','scrublet_sensitivity','concentration_metrics','orchestrator_decision_v1']],
'B1_REUSE':['results/tables/atlas_CD8_B1_function01_'+s+'.csv' for s in ['candidate_reference_membership','program_definitions','program_unit_effects','program_effect_summary','matching_balance','biological_comparator_summary','robustness_sensitivity','pseudobulk_eligibility','pseudobulk_DE','input_manifest']],
'TR1_SENSITIVITY_ONLY':['results/tables/atlas_CD8_B1_match_tr1_matching_balance.csv'],
'OLD_SCORES':['results/tables/atlas_CD8_state01_cell_program_scores.csv'],
'DEFINITION_PROVENANCE_READ_NOT_RUN':['scripts/atlas/'+s for s in ['08_cd8_state01.R','09_cd8_identity01.R','10_cd8_target01.R','17_b1_cd8_function01_matched_reference.R']],
'NEW_RESOURCE':[gmt,program_path],
'PRIOR_REMOTE_VALIDATION':['results/tables/atlas_CD8_B1_input_stage01_manifest.csv'],
}
inputs=[artifact(p,role) for role,paths in files.items() for p in paths]
remote=dict(path='/home/data/t130627/coronary_Tcell/atlas/objects/atlas_CD8_only_provisional_v1.rds',bytes=212601105,md5='43e1d7f3fd37b75de44a2062cea99570',sha256='52cf5371482f82c5d12d9af7dd782252395f3ef00e100611893b40808a134634',verification='CANONICAL_PRIOR_RECORD_ONLY; LIVE_HASH_REQUIRED_AT_EXECUTION; not read during design')
manifest_path='results/tables/HUMAN-CD8-BIOLOGY-01_input_manifest_v1.json'
write_new(manifest_path,dict(task_id='HUMAN-CD8-BIOLOGY-01',local_inputs=inputs,remote_expression=remote,scope='Only named paths; referenced manifests do not authorize all transitive historical objects',status_snapshot=artifact('STATUS.md','POINT_IN_TIME_ADMINISTRATIVE_STATE_NOT_BIOLOGICAL_INPUT')))
freeze_path='results/tables/HUMAN-CD8-BIOLOGY-01_task_freeze_v1.json'
freeze=dict(task_id='HUMAN-CD8-BIOLOGY-01',status='DESIGN_FROZEN_NOT_STARTED_NOT_DISPATCHED',created_utc=datetime.now(timezone.utc).isoformat(),taskbook=artifact(files['TASKBOOK'][0],'FROZEN_TASKBOOK'),manifest=artifact(manifest_path,'FROZEN_INPUT_MANIFEST'),programs=artifact(program_path,'FROZEN_PROGRAMS'),controller_memo=artifact(files['CONTROLLER_DECISION'][0],'CONTROLLER_MEMO'),builder=artifact('scripts/governance/HUMAN_CD8_BIOLOGY_01_design_freeze_v1.py','DESIGN_SEALING_ONLY'),human_cells=16323,candidate=127,supporting=473,primary_matched=126,reference=630,unmatched=1,strata=60,new_disease_inference_authorized=False,new_pseudobulk_authorized=False,mouse_identity_branch='CLOSED',new_expression_analysis_executed=False,actual_new_program_expression_coverage='NOT_EVALUATED',authorization='USER START REQUIRED; no automatic dispatch')
write_new(freeze_path,freeze)
print(json.dumps(dict(taskbook_sha256=freeze['taskbook']['sha256'],local_input_records=len(inputs),definition_genes=len(selection),resource_gene_counts={a['name']:len(a['primary_requested_genes']) for a in axes},freeze_sha256=sha(ROOT/freeze_path)),ensure_ascii=False))

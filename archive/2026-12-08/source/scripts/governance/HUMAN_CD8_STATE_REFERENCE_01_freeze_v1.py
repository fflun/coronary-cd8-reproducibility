from pathlib import Path
import hashlib, json, datetime

ROOT=Path(__file__).resolve().parents[2]
TASK='HUMAN-CD8-STATE-REFERENCE-01'
parent=ROOT/'results/HUMAN_TPEX_CLUSTER_REVIEW_01_v1/run01/resume01'
ir1=parent.parent/'m1_ir1'
sources=ROOT/'reports/sources/HUMAN-TPEX-METHOD-COMPARISON-01_v1'
refsrc=ROOT/'reports/sources/HUMAN-TPEX-PARALLEL-ANNOTATION-DESIGN-01_v1'
paths=[ROOT/'AGENTS.md',ROOT/'STATUS.md',ROOT/f'reports/tasks/{TASK}_executor_task_v1.md',
 ROOT/'reports/HUMAN-TPEX-CLUSTER-REVIEW-01-M1-IR1_controller_acceptance_v1.md',
 ROOT/'results/tables/HUMAN-TPEX-CLUSTER-REVIEW-01-M1-IR1_controller_acceptance_freeze_v1.json',
 ROOT/'reports/HUMAN-TPEX-METHOD-COMPARISON-01_controller_review_v1.md',
 ROOT/'reports/HUMAN-TPEX-PARALLEL-ANNOTATION-DESIGN-01_paper_routes_v1.md',
 ROOT/'reports/tasks/HUMAN-TPEX-PARALLEL-ANNOTATION-DESIGN-02_design_v2.md',
 ROOT/'reports/PROJECT-SSH-DELIVERY-RECOVERY-PROTOCOL-v1.md',Path(__file__)]
for rel in ['manifest.json','input_config.json','tables/descriptive_anchor.csv','canonical/expected_barcodes_clusters.csv','tables/historical_positive_HVG_markers.csv','tables/historical_57_gene_cluster_summary.csv','tables/existing_program_cluster_distributions.csv','tables/existing_program_unit_distributions.csv','tables/source_and_depth_context.csv','tables/source_concentration.csv','isolation/legacy_membership_preservation_only.csv']:
 paths.append(parent/rel)
for rel in ['manifest.json','summaries/canonical_cluster_summary.csv','summaries/canonical_unit_cluster_summary.csv','pairs/same_cell_pair_descriptions.csv','pairs/same_cell_pair_unit_descriptions.csv','tables/feature_test_ledger.csv','tables/unknown_unit_source_coverage.csv','tables/cluster_interpretation_proposed.csv','tables/definition_and_independence_ledger.csv','tables/legacy_membership_crosswalk.csv']:
 paths.append(ir1/rel)
bundle=ir1/'interface_revision02/staging/remote/I1/bundle'
for rel in ['canonical_cell_values.csv.gz','HVG_full_list.csv','RNA_feature_catalog.csv','feature_inventory.csv','original_commands_dput.txt','assay_metadata.json','R_sessionInfo.txt','canonical_manifest.json']:
 paths.append(bundle/rel)
for rel in ['source_manifest.json','PMC8137700.xml','PMC9729230.xml','PMC8137700_sections.txt','PMC9729230_sections.txt','carmonalab_ProjecTILs__R__main.R','carmonalab_ProjecTILs__README.md','carmonalab_ProjecTILs__DESCRIPTION']:
 paths.append(sources/rel)
for rel in ['human_reference_figshare_v1.json','source_manifest.json','construction_README.md','construction_1-QC_CD8_atlas.Rmd','construction_3-Clustering_annotation.Rmd']:
 paths.append(refsrc/rel)
paths.append(Path('C:/Users/CYZ20/Desktop/project/参考文献PDF_汇总/2023 Liu Progenitor-like exhausted SPRY1+CD8+ T cells potentiate responsiveness to neoadjuvant PD-1 blockade in esophageal squamous cell carcinoma.pdf'))
missing=[str(p) for p in paths if not p.is_file()]
if missing: raise RuntimeError({'missing_inputs':missing})
assert len(set(map(str,paths)))==len(paths)
def rec(p):
 h=hashlib.sha256()
 with p.open('rb') as f:
  for b in iter(lambda:f.read(1024*1024),b''):h.update(b)
 return {'path':str(p),'bytes':p.stat().st_size,'sha256':h.hexdigest(),'mode':'read_only'}
records=[rec(p) for p in paths]
obj={'task':TASK,'created_utc':datetime.datetime.now(datetime.timezone.utc).isoformat(),'status':'AUTHORIZED_NOT_STARTED','inputs':records,'frozen_boundaries':{'human_cd8':16323,'clusters':11,'candidate':127,'supporting':473,'project_RDS_reads_allowed':0,'query_mapping_authorized':False,'mouse_authorized':False},'reference_authorized':{'doi':'10.6084/m9.figshare.23608308.v1','filename':'CD8T_human_ref_v1.rds','bytes':257797783,'md5':'524d9a554241f18ad3bb976c88c6a179','url':'https://ndownloader.figshare.com/files/41414556','license_expected':'CC BY 4.0','body_read':'structure_metadata_and_compatibility_only','backup_Xue':'metadata_only'},'resource_budget':{'max_workers':2,'internal_threads':1,'cpu':2,'memory_bytes':8589934592},'executor_thread':'01a03e7a-e3f0-74a3-8091-640df910f5b5','controller_thread':'019fae29-d509-7622-93ed-00d8a1163e1c'}
out=ROOT/f'results/tables/{TASK}_input_freeze_v1.json'
with out.open('x',encoding='utf-8',newline='\n') as f:json.dump(obj,f,ensure_ascii=False,indent=2); f.write('\n')
assert all(rec(Path(r['path']))==r for r in records)
print(json.dumps({'inputs':len(records),'taskbook':next(r for r in records if r['path'].endswith('_executor_task_v1.md')),'freeze':rec(out)},ensure_ascii=False))

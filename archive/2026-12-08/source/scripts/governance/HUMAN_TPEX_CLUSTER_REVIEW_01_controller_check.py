"""Bounded independent acceptance checks; existing CSV/receipt only, no RDS or scoring."""
from pathlib import Path
import os,hashlib,json,csv,math
os.environ['OMP_NUM_THREADS']=os.environ['OPENBLAS_NUM_THREADS']='1'
import pandas as pd
R=Path(__file__).resolve().parents[2]
RUN=R/'results/HUMAN_TPEX_CLUSTER_REVIEW_01_v1/run01/resume01'
T=RUN/'tables'
OUT=R/'results/tables/HUMAN-TPEX-CLUSTER-REVIEW-01_controller_checks_v1.json'
assert not OUT.exists()
C=[]
def check(k,ok,detail=''):
 C.append(dict(check=k,passed=bool(ok),detail=detail))
def digest(p):
 with Path(p).open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def rd(p):return pd.read_csv(p,float_precision='round_trip',low_memory=False)
def js(p):return json.loads(Path(p).read_text(encoding='utf-8-sig'))
fr=js(R/'results/tables/HUMAN-TPEX-CLUSTER-REVIEW-01_input_freeze_v1.json')
for a in fr['inputs']:
 p=R/a['relative_path'];check('input:'+a['relative_path'],p.stat().st_size==a['bytes'] and digest(p)==a['sha256'])
parent=js(R/'results/HUMAN_TPEX_CLUSTER_REVIEW_01_v1/run01/manifest.json')
for a in parent['artifacts']:
 p=R/a['path'];check('parent:'+a['path'],p.stat().st_size==a['bytes'] and digest(p)==a['sha256'])
ad=js(R/'results/tables/HUMAN-TPEX-CLUSTER-REVIEW-01_resume01_checkpoint_adoption_freeze_v1.json')
for a in ad['artifacts']:
 p=R/a['relative_path'];check('adopted:'+a['relative_path'],p.stat().st_size==a['bytes'] and digest(p)==a['sha256'])
anchor=rd(T/'descriptive_anchor.csv').set_index('barcode')
part=rd(R/'results/tables/atlas_CD8_only_reviewed_partition_v1.csv').set_index('barcode')
check('anchor_exact',len(anchor)==16323 and anchor.index.is_unique and set(anchor.index)==set(part.index))
check('anchor_clusters',anchor.cluster.eq(part.cd8_partition_reviewed_v1.reindex(anchor.index)).all())
check('anchor_membership_blind',not any('candidate' in c.lower() or 'supporting' in c.lower() for c in anchor))
meta=rd(R/'results/HUMAN_SCRUBLET_RESTORE_01_v1/run02/tables/reviewed_metadata_repaired.csv').set_index('barcode')
check('known_unit_preservation',anchor.working_unit_id.fillna('__NA__').equals(meta.working_unit_id.reindex(anchor.index).fillna('__NA__')))
check('unknown_unit_2611',anchor.working_unit_id.isna().sum()==2611)
state=rd(R/'results/tables/atlas_CD8_state01_cell_program_scores.csv').set_index('barcode')
bio=rd(R/'results/HUMAN_CD8_BIOLOGY_01_v1/run05_retry01/tables/new_axis_cell_scores.csv').set_index('barcode')
dist=rd(T/'existing_program_cluster_distributions.csv')
check('all11_cluster_distribution',set(dist.cluster)==set(range(11)))
for cl in [0,2,4,6,8,10]:
 keys=anchor.index[anchor.cluster.eq(cl)]
 for feature in ['score_memory_preserving_candidate','hits_activation_dysfunction_context','score_GZMK_transitional','score_cycling','score_IFN_response']:
  v=state.loc[keys,feature];o=dist.loc[dist.cluster.eq(cl)&dist.feature.eq(feature)].iloc[0]
  expected={'n_total':len(v),'n_measured':v.notna().sum(),'mean':v.mean(),'median':v.median(),'q25':v.quantile(.25),'q75':v.quantile(.75),'observed_value_zero_n':v.eq(0).sum()}
  check(f'descriptive_probe:{cl}:{feature}',all(math.isclose(float(o[k]),float(x),rel_tol=0,abs_tol=1e-10) for k,x in expected.items()))
unit=rd(T/'existing_program_unit_distributions.csv')
check('no_pseudo_unknown_unit',not unit.working_unit_id.isna().any())
source=rd(T/'source_and_depth_context.csv')
check('source_all_cells_retained',source.n_cells.sum()==16323)
check('source_unknown_preserved',source.loc[source.working_unit_id.isna(),'n_cells'].sum()==2611)

# Independent literal expression of original10 common gate using frozen08 values and frozen09 classes.
identity=rd(R/'results/tables/atlas_CD8_identity01_candidate_cell_working_classes.csv').set_index('barcode')
wc=identity.working_class.reindex(state.index)
def flag(p,s,h):return state['score_'+p].ge(s)&state['hits_'+p].ge(h)
main=state.candidate_flag_main
common=main & state.main_rule_candidate_tier.isin(['candidate_context_supported','candidate_memory_preserving_only'])
common &= flag('T_CD8_identity',.40,2)&flag('memory_preserving_candidate',.60,3)&flag('activation_dysfunction_context',.55,3)
for p,s,h in [('cytotoxic_terminal',.70,3),('NK_like_boundary',.70,2),('cycling',.70,2),('IFN_response',.70,2),('immediate_early_stress',.70,2),('competing_lineage_contamination',.70,2),('GZMK_transitional',.60,3)]:common &= ~flag(p,s,h)
common &= ~(state.cluster.eq(6)&state.main_rule_naive_reference)
allowed=['activated_CD8_overlap','memory_preserving_candidate_context_sparse']
legacy=common & wc.isin(allowed)
shadow=common & wc.isin(allowed+['dysfunction_exhaustion_associated_context_only'])
strict=shadow & state.candidate_flag_strict & flag('activation_dysfunction_context',.70,4)
m3=T/'M3_revision01'
out=rd(m3/'rule_reachability_shadow.csv').set_index('barcode').reindex(state.index)
target=rd(R/'results/tables/atlas_CD8_target01_cell_proposed_status.csv').set_index('barcode').reindex(state.index)
check('legacy_exact_independent',legacy.eq(target.target_multi_axis_gate).all() and legacy.eq(out.legacy_multi_axis).all())
ev=wc.notna()
check('shadow_exact_independent',shadow[ev].eq(out.loc[ev,'rule_reachability_shadow']).all())
check('strict_exact_independent',strict[ev].eq(out.loc[ev,'strict_context_shadow']).all())
check('shadow_unknown_kept_NA',out.loc[~ev,['rule_reachability_shadow','strict_context_shadow']].isna().all().all())
check('M3_tests',len(rd(m3/'synthetic_rule_tests.csv'))==12 and rd(m3/'synthetic_rule_tests.csv').passed.all())
check('activation_hits_probes',rd(m3/'activation_hits_boundary_tests.csv').passed.all())
check('M3_repair_zero_actual_change',not rd(m3/'actual_impact_comparison.csv').any_result_changed.any())

# Coverage, not protein effects. Compare all keys/value-status directly against frozen original long inputs.
base=R/'results/HUMAN_ADT_EXACT127_INPUT_01_v1/run02/delivery_recovery02/writer_scope_v2/collected/original/tables'
cross=rd(base/'exact_cell_crosswalk.csv').set_index('barcode')
cov=rd(T/'ADT_whole_atlas_existing_coverage.csv')
check('ADT_full_keys',len(cov)==16323*19*2 and not cov.duplicated(['barcode','source_feature','layer_kind']).any() and set(cov.barcode)==set(anchor.index))
check('ADT_query_outside',set(cov.loc[cov.coverage_status.eq('NOT_EVALUATED_IN_PRIOR_QUERY'),'barcode'])==set(anchor.index)-set(cross.index))
for layer in ['counts','data']:
 original=rd(base/('protein_'+layer+'_long.csv')).set_index(['barcode','source_feature'])
 selected=cov.loc[cov.layer_kind.eq(layer)].set_index(['barcode','source_feature'])
 key=original.index
 check('ADT_value_available:'+layer,selected.loc[key,'value_available'].eq(original.value.notna()).all())
 check('ADT_observed_zero:'+layer,selected.loc[key,'coverage_status'].eq('OBSERVED_ZERO').eq(original.value.eq(0)).all())
 check('ADT_mapped_cell_n:'+layer,selected.loc[selected.value_available].reset_index().barcode.nunique()==7149)
check('ADT_no_new_values_or_effects','value' not in cov.columns)

query=js(RUN/'logs/query01_result.json')
check('M1_API_error_documented',query['reader_exit_receipt.json']['exit_code']==1 and 'slot' in query['reader_stderr.log'] and 'defunct' in query['reader_stderr.log'])
check('M1_one_actual_read_log',query['reader_stdout.log'].count('ONE_READ_RDS_BEGIN')==1 and query['reader_stdout.log'].count('ONE_READ_RDS_RETURNED')==1)
check('M1_source_preserved',query['RDS_post.json']['sha256']==fr['remote_expression_expected']['sha256'] and query['RDS_post.json']['bytes']==212601105)
check('M1_no_canonical_values',not (RUN/'canonical/collected/canonical_cell_values.csv.gz').exists())
result=dict(task='HUMAN-TPEX-CLUSTER-REVIEW-01',scope='Independent bounded acceptance; CSV/receipts only; no RDS or scoring',checks=C,passed=sum(c['passed'] for c in C),failed=sum(not c['passed'] for c in C),expected_shadow_multi=int(shadow.sum()),expected_shadow_strict=int(strict.sum()),changed_vs_legacy=int((shadow & ~legacy).sum()),canonical_branch='BLOCKED_API_AFTER_SINGLE_READ',scientific_identity='NOT_UPGRADED',output_manifest_check='SEPARATE_FINAL_PACKAGE_CHECK_REQUIRED',figure_QA='SEPARATE_FINAL_VISUAL_CHECK_REQUIRED')
with OUT.open('x',encoding='utf-8',newline='\n') as f:json.dump(result,f,ensure_ascii=False,indent=2);f.write('\n')
print(json.dumps({k:v for k,v in result.items() if k!='checks'},ensure_ascii=False))
print(json.dumps([c for c in C if not c['passed']],ensure_ascii=False))

"""File-only final seal. Preserve all failed/checkpoint versions and completed science."""
import csv,gzip,json,hashlib,os
from pathlib import Path
from HUMAN_TPEX_CLUSTER_REVIEW_01_M1_IR1_local_lock import ROOT,RUN,sha,save,now
def table(p,items):
 with Path(p).open('x',encoding='utf-8',newline='') as f:
  w=csv.DictWriter(f,fieldnames=list(items[0]));w.writeheader();w.writerows(items)
def filemeta(p):
 rows=None;cols=None
 if p.name.endswith(('.csv','.csv.gz')):
  op=gzip.open if p.name.endswith('.gz') else open
  with op(p,'rt',encoding='utf-8-sig',newline='') as f:
   reader=csv.reader(f);header=next(reader);cols=len(header);rows=0
   for row in reader:assert len(row)==cols,(str(p),rows);rows+=1
 elif p.suffix=='.json':json.loads(p.read_text(encoding='utf-8-sig'))
 return dict(path=str(p.resolve()),relative_path=p.relative_to(ROOT).as_posix(),bytes=p.stat().st_size,sha256=sha(p),data_rows=rows,columns=cols)
def status(p):
 s=p.relative_to(RUN).as_posix()
 if 'expected_negative_' in s:return 'EXPECTED_NEGATIVE_TEST_RETAINED'
 if ('staging/remote/I0/' in s and 'interface_revision02/' not in s) or 'interface_revision01/' in s:return 'SUPERSEDED_OR_FAILED_I0_HISTORY_RETAINED'
 if '/I1/bundle/' in s:return 'VERIFIED_CANONICAL_ORIGINAL_VALUE_EXPORT'
 if 'representative_57_checks' in s:return '108_EVALUABLE_PASS_AND_12_NOT_EVALUABLE'
 return 'DELIVERY_OR_PROVENANCE; consult phase and semantic index'
def main():
 started=now();assert not (RUN/'manifest.json').exists()
 inputpre=json.loads((RUN/'input_pre.json').read_text(encoding='utf-8'))['inputs'];post=[]
 for x in inputpre:
  p=ROOT/x['relative_path'];ok=p.stat().st_size==x['bytes'] and sha(p)==x['sha256'];assert ok,x['relative_path']
  post.append(dict(path=x['relative_path'],sha256=sha(p),bytes=p.stat().st_size,unchanged=True))
 save(RUN/'logs/final_input_preservation.json',dict(time=now(),inputs=post,checked=189,unchanged=189))
 save(RUN/'logs/visual_QA.json',dict(time=now(),reviewer='Executor direct image inspection; Controller independently reported direct inspection',images=['figures/01_fixed93_canonical_summary.png','figures/02_fixed8_pair_detection.png'],all_fixed_markers_pairs_visible=True,NA_and_zero_separate=True,axes_legends_readable=True,no_observed_clipping=True,common_original_data_color_scale=True,denominators_visible=True,redraw_required=False,color_vision_simulation='NOT_PERFORMED'))
 save(RUN/'logs/tool_execution_records.json',dict(record_type='POSTHOC_INDEX_OF_ACTUAL_TOOL_RECEIPTS_NOT_FABRICATED_LIVE_LOG',records=[
  dict(stage='I0_v1_transport',tool_chunk='8bbd55',exit=0,remote_pid=1895908),
  dict(stage='I0_revision01_transport',tool_chunk='687c47',exit=0,remote_R_exit=1,remote_pid=1900556),
  dict(stage='I0_revision02_transport',tool_chunk='b2e672',exit=0,remote_R_exit=0,remote_pid=1904843),
  dict(stage='I1_transport',tool_chunk='7d468e',exit=0,remote_R_exit=0,remote_pid=1906682),
  dict(stage='I2_initial',tool_chunk='02ff56',exit=1,reason='Empty historical marker intersection assertion; valid summaries retained'),
  dict(stage='I2_resume01',tool_chunk='e6161d',exit=0,pid=6344),
  dict(stage='I3_interpretation',tool_chunk='9c7397',exit=0,pid=3156),
  dict(stage='figures',tool_chunk='7e850e',exit=0),dict(stage='QA',tool_chunk='c08253',exit=0)],incidental_cli_diagnostics='An initial PowerShell rg wildcard failed after local lock succeeded, and a quoted python inspection failed syntax before execution; subsequent literal scoped reads succeeded. Neither was a scientific run or source change.'))
 final='EXECUTION COMPLETE / READOUT REPAIR AWAITING CONTROLLER'
 save(RUN/'final_phase_status.json',dict(task='HUMAN-TPEX-CLUSTER-REVIEW-01-M1-IR1',time=now(),status=final,I0='18_CHECKS_PASS_INTERFACE_REVISION02',I1='EXACT_ONE_ADDITIONAL_READ_EXPORT_SEALED_EXIT0',I2='COMPLETE_WITH_12_NO_HISTORICAL_MARKER_NA_AND_2_ABSENT_FEATURES',I3='DESCRIPTIVE_SUPPLEMENT_COMPLETE',candidate_membership_changed=False,target_identity_upgraded=False,root_STATUS_changed=False,additional_readRDS_actual=1,historical_failed_readRDS_in_this_repair_chain=1,third_read_authorized=False,STOP=True))
 b='interface_revision02/staging/remote/I1/bundle/';i0='interface_revision02/staging/remote/I0/'
 groups=[
 ('01_inputs','COMPLETE',['input_pre.json','tables/input_hashes_pre_post.csv','logs/final_input_preservation.json'],'189 inputs preserved, old administrative STATUS values stay historical'),
 ('02_interface','COMPLETE',['I0_production_implementation_lock.json',i0+'I0_PASS.json',i0+'preflight_checks.csv',i0+'preflight_sessionInfo.txt','I0_revision01_chain_review.md'],'18 checks; all adapter/base/wrapper/config bound; old failures retained'),
 ('03_canonical','COMPLETE',['interface_revision02/staging/remote/I1/start_receipt.json','interface_revision02/staging/remote/I1/exit_receipt.json',b+'canonical_manifest.json',b+'canonical_cell_values.csv.gz'],'1518039 requested keys; additional read exactly1; 91 present / 2 absent'),
 ('04_HVG_environment','COMPLETE',[b+'HVG_full_list.csv',b+'RNA_feature_catalog.csv',b+'assay_metadata.json',b+'original_commands_dput.txt',b+'R_sessionInfo.txt'],'3000 original HVG; no transforms or scale.data value extraction'),
 ('05_feature_test','COMPLETE_WITH_APPLICABILITY_LIMITS',['tables/feature_test_ledger.csv',b+'feature_inventory.csv'],'Candidate HVG test scope only; original3307 statistics referenced not rerun'),
 ('06_summaries','COMPLETE_WITH_FEATURE_NA',['summaries/canonical_cluster_summary.csv','summaries/canonical_unit_cluster_summary.csv','tables/unknown_unit_source_coverage.csv'],'2046 cluster-layer-gene / 55800 unit-layer-gene rows; 2611 unknown-unit cells not fabricated'),
 ('07_representative','COMPLETE_WITH_12_NOT_EVALUABLE',['tables/representative_57_checks.csv','I2_empty_intersection_chain_review.md','logs/I2_resume01_receipt.json'],'108 comparable metrics PASS;12 empty historical intersections NA not PASS'),
 ('08_pairs','COMPLETE',['pairs/same_cell_pair_descriptions.csv','pairs/same_cell_pair_unit_descriptions.csv','pairs/same_cell_pair_continuous_values.csv.gz'],'88 cluster /2400 unit /130584 cell-pair rows; technical detection only'),
 ('09_proposal','COMPLETE_PROPOSED_ONLY',['tables/cluster_interpretation_proposed.csv','tables/definition_and_independence_ledger.csv','logs/proposal_seal.json'],'All11 clusters; independent reference not evaluated; no identity upgrade'),
 ('10_legacy','COMPLETE_UNCHANGED',['tables/legacy_membership_crosswalk.csv','logs/I3_interpretation_receipt.json'],'127/473 unchanged; sealed before membership values opened'),
 ('11_inherited_results','REFERENCED_NOT_RERUN',['executor_evidence.md'],'Old M0/35 quantities/M3revision01/M4 and 2 old figures remain in parent accepted package'),
 ('12_figures','COMPLETE',['figures/01_fixed93_canonical_summary.png','figures/02_fixed8_pair_detection.png','logs/visual_QA.json'],'2 new static figures only, all fixed genes/pairs and NA displayed'),
 ('13_report_QA_seal','COMPLETE',['executor_evidence.md','final_phase_status.json','tables/delivery_QA.csv','tables/file_level_QA.csv','manifest.json'],'4829 delivery checks, not independent biological evidence; manifest excludes its own hash')]
 future={'tables/file_level_QA.csv','manifest.json'}
 for _,_,files,_ in groups:
  for f in files:assert f in future or (RUN/f).is_file(),f
 table(RUN/'tables/semantic_output_groups.csv',[dict(group=g,status=s,paths=';'.join(p),limitation=l) for g,s,p,l in groups])
 save(RUN/'logs/final_seal_receipt.json',dict(pid=os.getpid(),start=started,time=now(),action='Serial file/row/hash seal only; no new numerical work',new_SSH=0,new_RDS_reads=0,source_inputs_unchanged=189,peak_local_memory='NOT_MEASURED; remote object-stage resources retained'))
 files=sorted(p for p in RUN.rglob('*') if p.is_file());records=[]
 for p in files:
  x=filemeta(p);x['semantic_status']=status(p);records.append(x)
 table(RUN/'tables/file_level_QA.csv',[dict(relative_path=x['relative_path'],bytes=x['bytes'],data_rows=x['data_rows'],columns=x['columns'],status=x['semantic_status']) for x in records])
 q=filemeta(RUN/'tables/file_level_QA.csv');q['semantic_status']='FILE_SHAPE_QA_ONLY';records.append(q)
 scripts=sorted(p for p in (ROOT/'scripts/atlas').glob('HUMAN_TPEX_CLUSTER_REVIEW_01_M1_IR1*') if p.is_file() and p.suffix in ('.py','.R'))
 for p in scripts:
  x=filemeta(p);x['semantic_status']='SOURCE_CURRENT_OR_RETAINED_VERSION';records.append(x)
 assert len({x['relative_path'] for x in records})==len(records)
 manifest=dict(task='HUMAN-TPEX-CLUSTER-REVIEW-01-M1-IR1',status=final,sealed_utc=now(),run=str(RUN),artifact_count=len(records),run_files=len(files)+1,source_scripts=len(scripts),semantic_groups=13,manifest_self_excluded=True,artifacts=records)
 save(RUN/'manifest.json',manifest)
 print(json.dumps(dict(status=final,artifacts=len(records),run_files=len(files)+1,scripts=len(scripts),manifest_sha256=sha(RUN/'manifest.json'),report_sha256=sha(RUN/'executor_evidence.md')),ensure_ascii=True))
if __name__=='__main__':main()

"""Final immutable PARTIAL delivery seal; file checks only, no scientific work."""
import os,csv,json,datetime,hashlib
from pathlib import Path
ROOT=Path(__file__).resolve().parents[2];RUN=ROOT/'results/HUMAN_TPEX_CLUSTER_REVIEW_01_v1/run01/resume01';T=RUN/'tables'
def now():return datetime.datetime.now(datetime.timezone.utc).isoformat()
def sha(p):
    h=hashlib.sha256()
    with Path(p).open('rb') as f:
        for b in iter(lambda:f.read(1048576),b''):h.update(b)
    return h.hexdigest()
def js(p,x):
    with Path(p).open('x',encoding='utf-8') as f:json.dump(x,f,ensure_ascii=False,indent=2)
def tab(p,records):
    with Path(p).open('x',encoding='utf-8',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(records[0]));w.writeheader();w.writerows(records)
def record(p,role):return dict(path=str(p.resolve()),relative_path=p.relative_to(ROOT).as_posix(),bytes=p.stat().st_size,sha256=sha(p),role=role)
def main():
    start=now();assert not (RUN/'manifest.json').exists()
    pre=json.loads((RUN/'logs/closeout_inputs_pre.json').read_text(encoding='utf-8'))['inputs']
    preserved=[]
    for x in pre:
        p=ROOT/x['path'];ok=p.stat().st_size==x['bytes'] and sha(p)==x['sha256'];assert ok,x['path']
        preserved.append(dict(path=x['path'],pre_sha256=x['sha256'],final_sha256=sha(p),bytes=p.stat().st_size,unchanged=True))
    js(RUN/'logs/final_preservation_check.json',dict(time=now(),checks=preserved,n=len(preserved),all_unchanged=True,scope='151 pre-existing inputs/checkpoints only; newly authored outputs separately sealed; original phase_status remains historical M0'))
    groups=[
      ('01_input_keys','COMPLETE',['input_manifest.json','tables/key_and_version_QC.csv','tables/input_hashes_pre_post.csv'],'51 frozen inputs plus preserved history; current units retain NA'),
      ('02_label_overlay','COMPLETE',['tables/old_annotation_to_reviewed_overlay.csv'],'Reviewed labels retained; original names not rewritten'),
      ('03_canonical_manifest','NOT_EVALUABLE',['canonical/canonical_readout_manifest.json','canonical/canonical_readout_status.json','canonical/collected/reader_stderr.log','canonical/collected/RDS_post.json'],'Manifest describes 12 error/provenance files, not raw values; one read used; canonical_cell_values/HVG/commands NOT_GENERATED'),
      ('04_feature_test_ledger','COMPLETE_ACCOUNTING_VALUES_NOT_EVALUABLE',['tables/canonical_feature_test_ledger.csv'],'93 x 11; no complete test universe or inferred absence'),
      ('05_historical_positive_HVG','COMPLETE_HISTORICAL_ONLY',['tables/historical_positive_HVG_markers.csv','tables/historical_57_gene_cluster_summary.csv'],'3307 returned-positive rows only; 627 historical summaries are not current extraction'),
      ('06_cluster_unit_canonical','NOT_EVALUABLE',['tables/canonical_cluster_summary.csv','tables/canonical_unit_cluster_summary.csv','tables/canonical_unknown_unit_coverage.csv','tables/readout_QC.csv'],'Known metadata denominators only; measurements/detection/statistics NA'),
      ('07_existing_programs','COMPLETE',['tables/existing_program_cluster_distributions.csv','tables/existing_program_unit_distributions.csv','tables/source_and_depth_context.csv','tables/source_concentration.csv'],'Existing 12 programs/hits + 4 axes + 7 ranks; no new scoring'),
      ('08_pairs','NOT_EVALUABLE',['tables/same_cell_pair_descriptions.csv','tables/same_cell_pair_unit_descriptions.csv'],'8 x 11 plus known-unit groups; missing raw values, not observed negative'),
      ('09_interpretation_dependency','COMPLETE_DESCRIPTIVE_PROPOSAL',['tables/cluster_interpretation_proposed.csv','tables/definition_and_independence_ledger.csv','logs/M2_interpretation_proposal_seal.json'],'55 proposal rows / 220 dependency rows; target specificity NOT_EVALUABLE'),
      ('10_shadow','COMPLETE_RULE_DIAGNOSTIC',['tables/M3_revision01/synthetic_rule_tests.csv','tables/M3_revision01/activation_hits_boundary_tests.csv','tables/M3_revision01/legacy_reproduction_QC.csv','tables/M3_revision01/rule_reachability_shadow.csv','tables/M3_revision01/shadow_change_reasons.csv','tables/M3_revision01/actual_impact_comparison.csv'],'Corrected version authoritative; old version retained; 132/2/5 not membership'),
      ('11_ADT','COMPLETE_COVERAGE_ONLY',['tables/ADT_whole_atlas_existing_coverage.csv','tables/ADT_cluster_unit_coverage.csv','tables/old_ADT_result_scope.csv','tables/minimal_remaining_input_gaps.csv'],'620274 keys; 5058 outside query retained; no new effects or mapping'),
      ('12_legacy_crosswalk','COMPLETE_PRESERVATION_ONLY',['tables/legacy_membership_crosswalk.csv','tables/legacy_membership_cluster_counts.csv','logs/legacy_crosswalk_receipt.json'],'Proposal sealed before reading isolated values; exact 127/473 unchanged'),
      ('13_report_QA_delivery','COMPLETE_PARTIAL_PACKAGE',['executor_evidence.md','tables/delivery_QA.csv','figures/01_existing_STATE_program_distributions.png','figures/02_source_and_ADT_coverage.png','final_phase_status.json','tables/file_level_QA.csv','manifest.json'],'Manifest last; excludes its own self-hash. Explicit PARTIAL; no scientific PASS')]
    future={'final_phase_status.json','tables/file_level_QA.csv','manifest.json'}
    group_records=[]
    for group,status,files,reason in groups:
        for p in files:
            assert p in future or (RUN/p).is_file(),p
        group_records.append(dict(group=group,status=status,artifact_paths=';'.join(files),limitation=reason))
    tab(T/'semantic_output_groups.csv',group_records)
    js(RUN/'logs/visual_QA01.json',dict(time=now(),reviewer='Executor direct image inspection; Controller also reported direct inspection',figures=['figures/01_existing_STATE_program_distributions.png','figures/02_source_and_ADT_coverage.png'],checks=dict(labels_readable=True,no_observed_clipping=True,zero_baseline_counts=True,all_11_clusters_visible=True,raw_rank_NA_limits_visible=True,range_not_CI_explicit=True),color_vision_simulation='NOT_PERFORMED',redraw_required=False))
    js(RUN/'logs/closeout_tool_exit_records.json',dict(record_type='POSTHOC_FROM_ACTUAL_TOOL_RECORDS_NOT_ORIGINAL_LIVE_LOG',records=[
      dict(script='closeout_tables01.py',tool_chunk='0eb0fd',exit_code=0,pid=18024),
      dict(script='figures01.py',tool_chunk='ea5994',exit_code=0,pid=36812),
      dict(script='delivery_QA01.py',tool_chunk='eb2111',exit_code=0),
      dict(script='reconnect_check01.py',tool_chunk='468fa9',exit_code=1,ssh_exit=0,reason='GBK stdout encoding only; result saved before print; no repeat SSH'),
      dict(script='read-only JSON probe',exit_code=1,reason='Default encoding parse failed; explicit UTF-8 read succeeded; no analysis launched')]))
    js(RUN/'final_phase_status.json',dict(task='HUMAN-TPEX-CLUSTER-REVIEW-01',time=now(),executor_status='PARTIAL / SPECIFIED BRANCH NOT EVALUABLE',review='AWAITING_CONTROLLER_REVIEW',M0='COMPLETE_ACCEPTED_CHECKPOINT_REUSED',M1='NOT_EVALUABLE_SINGLE_READ_API_FAILURE',M2='EXISTING_DESCRIPTIONS_COMPLETE_RAW_PAIRS_NOT_EVALUABLE',M3='COMPLETE_RULE_DIAGNOSTIC_REVISION01',M4='COMPLETE_EXISTING_COVERAGE_ONLY',delivery='COMPLETE_PARTIAL_EVIDENCE_PACKAGE',current_phase_authority='final_phase_status.json',historical_phase_record='phase_status.json remains unmodified M0',new_RDS_reads_during_closeout=0,new_SSH_during_closeout=0,identity_upgraded=False,membership_changed=False,root_STATUS_changed=False,STOP=True))
    js(RUN/'logs/final_seal_receipt.json',dict(pid=os.getpid(),start=start,sealing_time=now(),actual_action='File-only seal; assertions completed before manifest creation',scientific_jobs_started=0,resource_policy='Serial file hashing/CSV counting, no parallelism benefit; peak memory not measured for this seal',historical_scope='Old run01 RETURN and unused recovery01 preserved; resume01 is sole effective new run'))
    # Enumerate actual CSV rows with csv parser, no interpretation or calculations.
    files=sorted(p for p in RUN.rglob('*') if p.is_file())
    fileqa=[]
    for p in files:
        n='NOT_TABULAR';cols='NOT_TABULAR'
        if p.suffix.lower()=='.csv':
            with p.open(encoding='utf-8-sig',newline='') as f:
                reader=csv.reader(f);header=next(reader);cols=len(header);n=0
                for row in reader:
                    assert len(row)==cols,(p,n);n+=1
        elif p.suffix.lower()=='.json':json.loads(p.read_text(encoding='utf-8-sig'))
        fileqa.append(dict(path=p.relative_to(RUN).as_posix(),bytes=p.stat().st_size,data_rows=n,columns=cols,parse_status='PASS_OR_NON_TABULAR',scope='File shape only; NA branch remains not evaluated'))
    tab(T/'file_level_QA.csv',fileqa)
    files=sorted(p for p in RUN.rglob('*') if p.is_file())
    scripts=sorted(p for p in (ROOT/'scripts/atlas').glob('HUMAN_TPEX_CLUSTER_REVIEW_01*') if p.is_file() and p.suffix in ('.py','.R'))
    artifacts=[record(p,'ACTIVE_RUN_ARTIFACT_INCLUDING_RETAINED_FAILURE_HISTORY') for p in files]
    artifacts += [record(p,'SOURCE_SCRIPT_CURRENT_OR_RETAINED_VERSION') for p in scripts]
    assert len({x['relative_path'] for x in artifacts})==len(artifacts)
    manifest=dict(task='HUMAN-TPEX-CLUSTER-REVIEW-01',run=str(RUN),sealed_utc=now(),executor_status='PARTIAL / SPECIFIED BRANCH NOT EVALUABLE',effective_phase_status='final_phase_status.json',artifact_count=len(artifacts),run_artifact_count=len(files),source_script_count=len(scripts),semantic_output_groups=13,prior_input_preservation_count=len(preserved),manifest_self_excluded=True,excluded_self_reason='No recursive self hash; externally report final manifest SHA256',artifacts=artifacts)
    js(RUN/'manifest.json',manifest)
    print(json.dumps(dict(status=manifest['executor_status'],artifact_count=len(artifacts),run_artifact_count=len(files),source_script_count=len(scripts),manifest_sha256=sha(RUN/'manifest.json')),ensure_ascii=True))
if __name__=='__main__':main()

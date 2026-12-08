from common import *
import pandas as pd,numpy as np,re,urllib.parse,shutil,subprocess,sys
assert not (RUN/'completion_receipt.json').exists()
repairs=[
 dict(issue='Historical local raw archive absent; only 1572864-byte partial present',action='Read-only SHA verified existing server frozen archive; original 36 file sizes/SHA matched; extracted only frozen2698 cells and transferred15MB to new task directory',verification='Exact core set/order; every UMI/nFeature equals prior QC; local transferred ZIP SHA matches remote receipt',scientific_method_changed=False),
 dict(issue='First recovery file glob included sidecar receipts; failed assertion before count read',evidence='ssh02_core_recovery/attempt1.stderr',action='Restrict original files to *.gz; preserve failed attempt',verification='All36 exact expected source hashes verified',scientific_method_changed=False),
 dict(issue='Healthy remote extraction exceeded inherited55s foreground deadline after five printed samples; ZIP had six completed samples',evidence='ssh03_core_recovery_fix/attempt1.json; recovery_status_after_timeout.json',action='Stopped pending automatic relaunch; status-only inspection after wait confirmed closed partial ZIP; resumed only missing sample members using240s runtime limit and no automatic retry',verification='Recovered2698 cells/12 samples;36 expected source hashes; closed ZIP SHA verified locally',scientific_method_changed=False),
 dict(issue='New prepare.py unmatched closing parenthesis',evidence='logs/prepare.log',action='Removed one extra closing parenthesis; retained failure log',verification='prepare_02 passed all12 sample exact UMI/nFeature comparisons',scientific_method_changed=False),
 dict(issue='Inherited R startup locale warnings',evidence='logs/verify_01.log',action='Kept existing environment; warnings do not affect arithmetic interfaces',verification='R380 independent arithmetic checks pass; formal mapping exit0',scientific_method_changed=False),
 dict(issue='Initial coverage figure dense scale and colliding patient labels',action='Separate C2/GZMK axes and use fixed display offsets only',verification='All6 figure sets visually inspected; no counts/labels/criteria changes',scientific_method_changed=False)
]
dump(RUN/'technical_repairs.json',dict(time=now(),items=repairs,network_connection_failure_observed=False,remote_command_deadline_observed=True,scientific_definition_or_parameter_changes=False))
subprocess.run([sys.executable,str(SCRIPT/'report.py')],check=True)
d=pd.read_csv(TAB/'T11_all2698_predictions_original_keys.csv.gz');core=pd.read_csv(RUN/'isolated_keys/core_original_snapshot.csv');dg=pd.read_csv(TAB/'T15_seven_gene_diagnostic_all_cells_full_predictions.csv.gz');q=pd.read_csv(TAB/'T12_locked_patient_eligibility_with_groups.csv');g=pd.read_csv(TAB/'T13_group_coverage_counts.csv');lock=json.loads((RUN/'threshold_lock.json').read_text(encoding='utf-8'));join=json.loads((RUN/'group_join_receipt.json').read_text(encoding='utf-8'));ver=json.loads((RUN/'independent_R_verification.json').read_text());rec=json.loads((RUN/'input_recovery_receipt.json').read_text())
checks=dict(exact2698_keys=len(d)==2698 and set(d.original_cell_key)==set(core.cell_key),unique2698_keys=d.original_cell_key.nunique()==2698,patients12=d.patient.nunique()==12,independent_R380=ver['pass'] and ver['checks']==380,raw_UMI_exact=json.loads((RUN/'prepared.json').read_text())['raw_UMI_nFeature_prior_exact'],both_mappings=all(json.loads((RUN/b/'mapping_done.json').read_text())['pass'] for b in ['full_TNK','conditional_CD8']),environment_pass=json.loads((RUN/'environment_reuse_receipt.json').read_text())['pass_'],threshold10=lock['C2_minimum_cells']==lock['GZMK_minimum_cells']==10,lock_precedes_join=lock['time']<join['time'],lock_sha_matches_join=sha(RUN/'threshold_lock.json')==join['threshold_lock_sha256'],lock_sources_unchanged=all(sha(v['path'])==v['sha256'] for v in lock['source_tables']),group_6_6=g.total_patients.tolist()==[6,6],C2_3_2=g.C2_only_eligible_n.tolist()==[3,2],paired_3_2=g.paired_eligible_n.tolist()==[3,2],C2_primary141=d.state_primary.eq('C2').sum()==141,GZMK_primary2388=d.state_primary.eq('GZMK').sum()==2388,low_confidence4=(~d.high_confidence).sum()==4,diagnostic_evaluable2698=dg.seven_gene_evaluable.sum()==2698,diagnostic_condition16=dg.seven_gene_condition.sum()==16,diagnostic_GZMK1=(dg.seven_gene_condition&dg['cd8_predicted.id'].eq('GZMK')).sum()==1,no_group_in_expression=not any(re.search(r'symptom|disease|^group$',c,re.I) for c in d.columns),restored_zip_sha=sha(RUN/'inputs/frozen_core_original_features.zip')==rec['sha256'])
post=[]
for v in json.loads((RUN/'protected_sources_pre.json').read_text(encoding='utf-8')):
 h=sha(v['path']);checks['protected_'+Path(v['path']).name]=h==v['sha256'];post.append(dict(path=v['path'],before_sha256=v['sha256'],after_sha256=h,unchanged=h==v['sha256']))
dump(RUN/'protected_sources_post.json',post)
# Verify reused prior outputs against their own completed manifest, without rerunning them.
old=ROOT/'results/GSE309462_C2_STAGE_B_20261208_v1/run01';om=json.loads((old/'delivery_manifest.json').read_text(encoding='utf-8'));expected={x['path'].replace('\\','/'):x['sha256'] for x in om['files']}
for rel in ['full_TNK/query_predictions.csv','conditional_CD8/query_predictions.csv','threshold_lock.json','delivery_QA.json','r_preflight.json']:
 p=old/rel;key=p.relative_to(ROOT).as_posix();checks['previous309462_'+rel]=sha(p)==expected[key]
figs=['F01_patient_coverage','F02_observed_marker_dotplot','F03_full_TNK_competition','F04_patient_C2_marker_dotplot','F05_seven_gene_diagnostic','F06_scores_UMI_nFeature']
for stem in figs:
 for ext in ['png','svg','pdf']:checks[stem+'_'+ext]=(FIG/(stem+'.'+ext)).stat().st_size>1000
report=REP/'00_阶段B结果入口.html';doc=report.read_text(encoding='utf-8')
for uri in re.findall(r'(?:href|src)="([^"]+)"',doc):
 if uri.endswith(('delivery_QA.json','completion_receipt.json')):continue
 checks['report_link_'+uri]=(REP/urllib.parse.unquote(uri)).exists()
checks={k:bool(v) for k,v in checks.items()};assert all(checks.values()),[k for k,v in checks.items() if not v]
sources=[]
for p in (ROOT/'scripts/gse309462_c2_stage_b_20261208_v1').glob('*'):
 if p.is_file() and p.suffix in ['.py','.R']:
  shutil.copy2(p,RUN/'source_snapshot'/('reused309462_'+p.name));sources.append(dict(path=str(p),sha256=sha(p)))
dump(RUN/'code_provenance.json',dict(time=now(),adapted_sources=sources,current_code=[dict(path=str(p),sha256=sha(p)) for p in SCRIPT.glob('*') if p.is_file()],algorithm='Installed Seurat5.5.1 FindTransferAnchors/TransferData unmodified',adaptations=['Exact frozen GSE253903 core key extraction','Preserve raw IDs and submitted feature symbols; separate administrative columns','Seven-gene descriptive diagnostic and both denominator modes','Matched13762-gene fixed holdout validation','Group metadata read only after blind threshold lock']))
qa=dict(time=now(),status='STAGE_B_COMPLETE_COVERAGE_NOT_MET_STOPPED',pass_=True,delivery_integrity_pass=True,coverage_gate_pass=False,checks_n=len(checks),checks=checks,fixed_core=2698,reference_TNK=45820,reference_CD8=15973,reference_C2=2153,shared_genes=13762,query_C2_primary=141,query_GZMK_primary=2388,query_C2_allwinner=int(d['cd8_predicted.id'].eq('C2').sum()),query_GZMK_allwinner=int(d['cd8_predicted.id'].eq('GZMK').sum()),minimum_cells_locked=10,C2_only_eligible_by_group={'symptomatic':2,'asymptomatic':3},paired_eligible_by_group={'symptomatic':2,'asymptomatic':3},both_groups_ge4_C2_only=False,both_groups_ge4_paired=False,seven_gene_evaluable_n=2698,seven_gene_condition_n=16,seven_gene_GZMK_allwinner_n=1,seven_gene_GZMK_score_ge0_5_n=1,stage_C_started=False,symptom_expression_test_performed=False,symptom_program_comparison_performed=False,enrichment_performed=False,labels_changed_by_diagnostic=False,figure_visual_review='All six PNGs inspected; six PNG/SVG/PDF sets; coverage display adjusted',scientific_inputs_changed=False,old_results_verified_unchanged=True,technical_repairs='technical_repairs.json')
dump(RUN/'delivery_QA.json',qa);shutil.copy2(RUN/'delivery_QA.json',REP/'delivery_QA.json')
admin=[];msg=(REP/'project_current_entry.md').read_text(encoding='utf-8')
for n in ['PROJECT_CURRENT.md','STATUS.md']:
 p=ROOT/n;shutil.copy2(p,RUN/'source_snapshot'/(n+'.before_complete'));before=sha(p)
 if n=='PROJECT_CURRENT.md':p.write_bytes(msg.encode('utf-8')+p.read_bytes())
 else:
  with p.open('ab') as f:f.write(('\n\n'+msg).encode('utf-8'))
 admin.append(dict(path=n,before_sha256=before,after_sha256=sha(p),administrative_only=True))
dump(RUN/'complete_administrative_receipt.json',dict(time=now(),files=admin,scientific_inputs_changed=False))
dump(RUN/'execution_receipt.json',dict(time=now(),formal_mapping_exit_code=0,independent_verification_exit_code=0,workers=1,internal_threads=2,max_CPU_budget=4,memory_budget_GiB=10,peak_memory_measured=False,environment_preflight='PASS before counts',server_used_for='Read-only restore of existing frozen raw core; no server scientific mapping',new_public_downloads=0,formal_scientific_runs_per_branch=1,fixed_holdout_runs_per_branch=1,stage_C_started=False))
files=[]
for base in [RUN,TAB,FIG,REP,SCRIPT]:
 for p in base.rglob('*'):
  if p.is_file() and '__pycache__' not in p.parts and p.name not in ['delivery_manifest.json','completion_receipt.json']:
   files.append(dict(path=str(p.relative_to(ROOT)),bytes=p.stat().st_size,sha256=sha(p)))
dump(RUN/'delivery_manifest.json',dict(time=now(),n_files=len(files),files=files))
dump(RUN/'completion_receipt.json',dict(time=now(),status=qa['status'],delivery_QA_sha256=sha(RUN/'delivery_QA.json'),manifest_sha256=sha(RUN/'delivery_manifest.json'),report=str(report.relative_to(ROOT)),fixed_core=2698,C2_primary=141,GZMK_primary=2388,coverage={'symptomatic':2,'asymptomatic':3},seven_gene_condition=16,seven_gene_GZMK=1,stage_C_started=False,symptom_expression_test_performed=False,symptom_program_comparison_performed=False,enrichment_performed=False,stop='Stage B complete; no further analysis authorized'))
print('STAGE B COMPLETE; COVERAGE NOT MET; STOPPED',len(checks),'delivery checks;',len(files),'files',flush=True)

from common import *
import pandas as pd,numpy as np,shutil,re,urllib.parse,sys,subprocess,importlib.metadata as im
assert not (RUN/'completion_receipt.json').exists()
checks={}
checks['independent_R299']=json.loads((RUN/'independent_R_verification.json').read_text(encoding='utf-8'))['checks']==299
checks['raw_counts_exact']=json.loads((RUN/'raw_coverage_verified.json').read_text(encoding='utf-8'))['raw_UMI_exact']
checks['mapping_pass']=json.loads((RUN/'mapping_done.json').read_text(encoding='utf-8'))['pass']
checks['both_branches']=all(json.loads((RUN/b/'mapping_done.json').read_text(encoding='utf-8'))['pass'] for b in ['full_TNK','conditional_CD8'])
prot=json.loads((RUN/'protected_sources_pre.json').read_text(encoding='utf-8'));post=[]
for v in prot:
 p=Path(v['path']);h=sha(p);checks['protected_'+p.name]=h==v['sha256'];post.append(dict(path=str(p),sha256_before=v['sha256'],sha256_after=h,unchanged=h==v['sha256']))
dump(RUN/'protected_sources_post.json',post)
for v in json.loads((RUN/'input_manifest.json').read_text(encoding='utf-8')):checks['archive_'+Path(v['path']).name]=sha(v['path'])==v['sha256']
lock=json.loads((RUN/'threshold_lock.json').read_text(encoding='utf-8'));join=json.loads((RUN/'group_join_receipt.json').read_text(encoding='utf-8'))
checks['lock_unchanged_before_group_join']=sha(RUN/'threshold_lock.json')==join['threshold_lock_sha256']
checks['lock_precedes_join']=lock['time']<join['time'];checks['blind_sources_unchanged']=all(sha(v['path'])==v['sha256'] for v in lock['source_tables'])
q=pd.read_csv(TAB/'T12_locked_patient_eligibility_with_groups.csv');checks['12_patients']=len(q)==12
g=pd.read_csv(TAB/'T13_group_coverage_counts.csv');checks['groups_6_6']=g.total_patients.tolist()==[6,6];checks['C2_only_0_1']=g.C2_only_eligible_n.tolist()==[0,1];checks['paired_0_1']=g.paired_eligible_n.tolist()==[0,1]
d=pd.read_csv(TAB/'T11_all3999_predictions_original_keys.csv.gz');core=pd.read_csv(ROOT/'results/tables/HUMAN-GSE309462-INDEPENDENT-QC-CD8-ENTRY-01_CD8_core_v1.csv',encoding='utf-8-sig');checks['exact3999_final_keys']=len(d)==3999 and set(d.canonical_cell_key)==set(core.canonical_cell_key)
checks['no_symptom_in_expression_table']=not any(re.search('symptom|disease|^group$',c,re.I) for c in d)
checks['C2_primary47']=int((d.state_primary=='C2').sum())==47;checks['C2_all49']=int((d['cd8_predicted.id']=='C2').sum())==49;checks['low_confidence2']=int((~d.high_confidence).sum())==2;checks['GZMK_primary3859']=int((d.state_primary=='GZMK').sum())==3859
for stem in ['F01_patient_coverage','F02_observed_marker_dotplot','F03_full_TNK_competition','F04_patient_C2_marker_dotplot']:
 for ext in ['png','svg','pdf']:checks[stem+'_'+ext]=(FIG/(stem+'.'+ext)).stat().st_size>1000
report=REP/'00_阶段B结果入口.html';doc=report.read_text(encoding='utf-8')
for uri in re.findall(r'(?:href|src)="([^"]+)"',doc):
 if uri.endswith('delivery_QA.json'):continue
 if not uri.startswith(('http:','https:')):checks['report_link_'+uri]=(REP/urllib.parse.unquote(uri)).exists()
assert all(checks.values()),[k for k,v in checks.items() if not v]
for n in ['map.R','conditional.R','prepare.R','preflight.R','remote_export.R']:
 p=ROOT/'scripts/gse253902_c2_20261208_v1'/n;shutil.copy2(p,RUN/'source_snapshot'/('reused_source_'+n))
dump(RUN/'code_provenance.json',dict(time=now(),adapted_sources=[dict(path=str(p),sha256=sha(p)) for p in (ROOT/'scripts/gse253902_c2_20261208_v1').glob('*') if p.is_file() and p.suffix in ['.R','.py']],current_code=[dict(path=str(p),sha256=sha(p)) for p in SCRIPT.glob('*') if p.is_file()],core_algorithm='Installed Seurat5.5.1 FindTransferAnchors and TransferData, no algorithm changes',adaptations=['GSE309462 archive reader and exact core-key join','stable anonymous query IDs','new exact unique shared genes13769','fixed previous holdout queries in new gene space','technical UTF8/relative paths/column parsing']))
dump(RUN/'execution_receipt.json',dict(time=now(),environment_preflight='PASS before real counts',formal_mapping_exit_code=0,independent_verification_exit_code=0,workers=1,internal_threads=2,max_CPU_budget=4,memory_budget_GiB=10,observed_working_set_GiB_approx=5.24,working_set_note='One sampled working set, not a measured peak',remote_connections=0,new_downloads=0,stage_C_started=False))
qa=dict(time=now(),status='STAGE_B_COMPLETE_COVERAGE_NOT_MET_STOPPED',pass_=True,delivery_integrity_pass=True,coverage_gate_pass=False,checks=checks,checks_n=len(checks),fixed_core=3999,reference_CD8=15973,reference_C2=2153,query_C2_primary=47,query_GZMK_primary=3859,minimum_cells_locked=10,C2_only_eligible_by_group={'symptomatic':1,'asymptomatic':0},paired_eligible_by_group={'symptomatic':1,'asymptomatic':0},both_groups_ge4_C2_only=False,both_groups_ge4_paired=False,stage_C_started=False,symptom_expression_test_performed=False,symptom_program_comparison_performed=False,enrichment_performed=False,figure_visual_review='All four PNGs inspected; tables and labels visible; PNG SVG PDF saved',scientific_inputs_changed=False,original_results_changed=False,technical_repairs='technical_repairs.json')
dump(RUN/'delivery_QA.json',qa);shutil.copy2(RUN/'delivery_QA.json',REP/'delivery_QA.json')
subprocess.run([sys.executable,str(SCRIPT/'admin.py'),'complete'],check=True)
files=[]
for base in [RUN,TAB,FIG,REP,SCRIPT]:
 for p in base.rglob('*'):
  if p.is_file() and '__pycache__' not in p.parts and p.name not in ['delivery_manifest.json','completion_receipt.json']:
   files.append(dict(path=str(p.relative_to(ROOT)),bytes=p.stat().st_size,sha256=sha(p)))
dump(RUN/'delivery_manifest.json',dict(time=now(),files=files,n_files=len(files)))
dump(RUN/'completion_receipt.json',dict(time=now(),status=qa['status'],delivery_QA_sha256=sha(RUN/'delivery_QA.json'),manifest_sha256=sha(RUN/'delivery_manifest.json'),report=str(report.relative_to(ROOT)),stage_C_started=False,symptom_expression_test_performed=False,enrichment_performed=False,stop='Completed Stage B; no further computation authorized'))
print('STAGE B COMPLETE; COVERAGE NOT MET; STOPPED',len(checks),'delivery checks',len(files),'manifest files')

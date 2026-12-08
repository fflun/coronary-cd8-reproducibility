"""Seal documentation deliverables; verify original files, do not alter science."""
from pathlib import Path
import pandas as pd,json,hashlib,datetime,concurrent.futures
ROOT=Path.cwd();T=ROOT/'results/tables';TASK='HUMAN-CD8-END-TO-END-EVIDENCE-AUDIT-AND-RESULTS-INTEGRATION-01';OUT=ROOT/'results/HUMAN_CD8_END_TO_END_EVIDENCE_AUDIT_AND_RESULTS_INTEGRATION_01_v1'
def sha(p):
 h=hashlib.sha256()
 with p.open('rb') as f:
  for b in iter(lambda:f.read(8*1024*1024),b''):h.update(b)
 return h.hexdigest()
def save(rows,name):pd.DataFrame(rows).to_csv(T/f'{TASK}_{name}_v1.csv',index=False,encoding='utf-8-sig')
snap=pd.read_csv(T/f'{TASK}_input_snapshot_v1.csv')
def verify(x):
 p=ROOT/x['path'];now=sha(p) if p.is_file() else 'MISSING'
 return dict(path=x['path'],bytes_before=x['bytes'],bytes_after=p.stat().st_size if p.exists() else None,sha256_before=x['sha256'],sha256_after=now,status='AUTHORIZED_NAVIGATION_UPDATE' if p.name=='PROJECT_CURRENT.md' else ('UNCHANGED' if now==x['sha256'] and p.stat().st_size==x['bytes'] else 'FAIL'))
with concurrent.futures.ThreadPoolExecutor(max_workers=4) as ex:post=list(ex.map(verify,snap.to_dict('records')))
save(post,'protected_post_integrity')
assert not any(x['status']=='FAIL' for x in post)
sets=[('coronary_whole',262773,'4primary','canonical frozen manifest; not reread RDS'),('coronary_T',49783,'4primary+184073T','separate from carotid'),('coronary_CD8',16323,'11official NN states','local reviewed metadata unique'),('coronary_operational_candidate',127,'not carotid A/B','local target status exact'),('coronary_supporting',473,'disjoint127','preserved'),('carotid_entry_core',2698,'subset extended','five-stage barcode and state exact'),('carotid_extended',4088,'includes2698','not additive'),('carotid_boundary',617,'disjoint extended','audit only'),('carotid_A',90,'source-relative','disjointB; prior rules exact'),('carotid_B',222,'nonA','frozen rules exact'),('carotid_C1_primary_candidate',143,'7patients','not all312'),('carotid_C1_primary_reference',467,'same7patients/sameC1','disjoint candidate'),('carotid_C6',20,'HOLD','never primary candidate')]
save([dict(set=k,n=n,semantics=s,verification=v) for k,n,s,v in sets],'atlas_core_candidate_audit')
genes=[('full_gene_count_features',36601,'Frozen allgene raw pseudobulk columns14; no new aggregation'),('low_expression_pass',864,'filterByExpr original group-based filter'),('definition_or_prior_program_inventory',25,'frozen before DE'),('definition_features_passing_filter_excluded',11,'864-11=853; all25 absent from primary family'),('primary_family',853,'uniqueID/symbol; BH only within853; complete rank saved'),('report_genes',19,'FDR<.05 and abslogFC>=.5;4UP/15DOWN'),('S1_report19_same_direction',19,'15FDR<.05;14alsoeffectthreshold'),('LOO_report19_same_direction',19,'7/7 omissions each6patients'),('external_locatable_853',845,'8 missing IDs; not full853 replication'),('external_fixed_module',19,'4UP15DOWN; not19independent tests')]
save([dict(item=k,n=n,interpretation=v) for k,n,v in genes],'gene_input_audit')
decision=dict(task=TASK,date='2026-09-22',stage_A='PASS_WITH_DOCUMENTATION_CORRECTIONS',stage_B='RESULTS_STRUCTURE_COMPLETE',blocking_issues=0,scientific_results_changed=False,candidate_membership_changed=False,report19_changed=False,pathway_results_changed=False,external_role='PASS_FOR_DIRECTIONAL_MODULE_CONTEXT_SUPPORT',new_scientific_analysis=False,remote_RDS_rehashed=False,status_file_changed_this_turn=False,next_task='HUMAN-CD8-MANUSCRIPT-WRITING-LAYOUT-01',next_execution_authorized=False,taskbook_sha256=sha(ROOT/'reports/tasks/HUMAN-CD8-MANUSCRIPT-WRITING-LAYOUT-01_executor_task_v1.md'),closed_utc=datetime.datetime.now(datetime.timezone.utc).isoformat())
(T/f'{TASK}_controller_decision_v1.json').write_text(json.dumps(decision,ensure_ascii=False,indent=2),encoding='utf-8')
qc=[]
def ck(k,v,d=''):qc.append(dict(check=k,status='PASS' if v else 'FAIL',detail=d))
for suffix,fields in [('stage_audit_matrix',['input_version','formal_output']),('figure_order',['existing_files']),('supplement_table_order',['evidence_files']),('issues_and_severity',['evidence_path']),('claim_to_evidence',['result_file'])]:
 d=pd.read_csv(T/f'{TASK}_{suffix}_v1.csv');missing=[]
 for f in fields:
  for txt in d[f].dropna():
   for p in txt.split(';'):
    if p.startswith(('reports/','results/','scripts/')) and not (ROOT/p).exists():missing.append(p)
 ck(suffix+'_source_links',not missing,';'.join(missing))
ck('53_deterministic_checks',pd.read_csv(T/f'{TASK}_deterministic_checks_v1.csv').status.eq('PASS').all())
ck('original1571_non_navigation_files_unchanged',sum(x['status']=='UNCHANGED' for x in post)==1571)
ck('STATUS_unchanged',next(x for x in post if x['path']=='STATUS.md')['status']=='UNCHANGED')
ck('no_BLOCKER',not pd.read_csv(T/f'{TASK}_issues_and_severity_v1.csv').severity.eq('BLOCKER').any())
ck('20_redteam_items',len(pd.read_csv(T/f'{TASK}_cross_stage_redteam_risks_v1.csv'))==20)
ck('14_stage_rows',len(pd.read_csv(T/f'{TASK}_stage_audit_matrix_v1.csv'))==14)
ck('9_claims',len(pd.read_csv(T/f'{TASK}_claim_to_evidence_v1.csv'))==9)
save(qc,'delivery_qc');assert all(x['status']=='PASS' for x in qc),qc
log='''HUMAN-CD8-END-TO-END-EVIDENCE-AUDIT-AND-RESULTS-INTEGRATION-01
2026-09-22 UTC; local read-only scientific review and new documentation.
Audit started 05:52:30 UTC; bounded scientific review concluded by 06:21:14 UTC; subsequent work documentation and delivery verification.
No server connection. No RDS read. No scientific execution rerun.
Hashing:4 local workers, isolated readers; one output writer. No parallel scientific computation.
Initial audit-tool issues preserved in tool transcript: full Hallmark table mistakenly selected instead of four primary FDR hits; legacy manifest fields/server_path and basename paths not handled. Corrected review implementation only. Recheck53PASS.
Document builder missing stage11 count argument caused TypeError; corrected only documentation assembly, no data or rule changed.
One wrong documentary source path corrected to the existing nested Methods-correction report. Dynamic dependency tool unavailable; existing bundled runtime successfully rendered source receipt; no environment changes.
Manifest review:1419MATCH/13remote canonical-only/2historical administrative changes. New navigation update explicit and pre-state preserved.
Protected inputs postcheck:1571UNCHANGED;1authorized PROJECT_CURRENT navigation update. STATUS unchanged.
Four central scientific PNGs visually reviewed; no claim of all historical figures/full paper layout QA.
Result:PASS_WITH_DOCUMENTATION_CORRECTIONS; stageB Results structure/figure order/claim matrix complete. Next writing task design only, NOT STARTED.
'''
(ROOT/'logs'/f'{TASK}.log').write_text(log,encoding='utf-8')
items=set()
for folder in ['reports','results/tables','logs']:
 items.update(p for p in (ROOT/folder).glob(TASK+'*') if p.is_file() and 'output_manifest' not in p.name)
items.update(OUT.glob('*'))
items={p for p in items if p.is_file() and p.name!='delivery_seal.json'}
items.add(ROOT/'reports/tasks/HUMAN-CD8-MANUSCRIPT-WRITING-LAYOUT-01_executor_task_v1.md')
items.update((ROOT/'scripts/governance').glob('HUMAN_CD8_END_TO_END_*.py'))
items.add(ROOT/'PROJECT_CURRENT.md')
manifest=[]
for p in sorted(items):
 row=dict(path=str(p.relative_to(ROOT)),bytes=p.stat().st_size,sha256=sha(p),rows='NA')
 if p.suffix=='.csv':row['rows']=len(pd.read_csv(p))
 manifest.append(row)
mp=T/f'{TASK}_output_manifest_v1.csv';pd.DataFrame(manifest).to_csv(mp,index=False,encoding='utf-8-sig')
assert all((ROOT/r['path']).stat().st_size==r['bytes'] and sha(ROOT/r['path'])==r['sha256'] for r in manifest)
seal=dict(manifest=str(mp.relative_to(ROOT)),manifest_sha256=sha(mp),artifacts=len(manifest),manifest_self_excluded=True,verification='ALL_BYTES_SHA_MATCH',decision=decision['stage_A'],new_taskbook_sha256=decision['taskbook_sha256'])
(OUT/'delivery_seal.json').write_text(json.dumps(seal,indent=2),encoding='utf-8')
print(json.dumps(seal,indent=2));print('DELIVERY QC',len(qc),'PASS')

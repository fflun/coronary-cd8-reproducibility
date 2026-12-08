"""Independent readback checks and packaging; never executes future validation."""
import json,csv,hashlib,collections,gzip,re
from pathlib import Path
import HUMAN_GSE246315_READINESS_01 as a
R,T,W,S=a.ROOT,a.TABLE,a.WORK,a.SOURCE
Q=[]
def check(k,ok,detail=''):Q.append(dict(check=k,result='PASS' if ok else 'FAIL',detail=detail))
cov=a.rows(T/f'{a.TASK}_patient_CD8_state_coverage_v1.csv')
ann=a.rows(S/'author_Annotations.csv')
checks=a.rows(T/f'{a.TASK}_inventory_acceptance_checks_v1.csv')
check('inventory36_manifest_and_row_and_taskbook39',len(checks)==39 and all(r['result']=='PASS' for r in checks))
for suff in ['master_inventory','roles']:
    rr=a.rows(T/f'{a.OLD}_{suff}_v1.csv')
    check(suff+'_50_unique',len(rr)==50 and len({r['dataset_id'] for r in rr})==50)
master=a.rows(T/f'{a.OLD}_master_inventory_v1.csv');roles=a.rows(T/f'{a.OLD}_roles_v1.csv')
check('inventory_roles_join', {r['dataset_id']:r['primary_role'] for r in master}=={r['dataset_id']:r['primary_role'] for r in roles})
check('inventory_required_fields',all(k in master[0] for k in ['independent_patients','technical_and_specimen_units','full_raw_counts','gsm_to_patient','same_patient_candidate_reference','primary_PMID','primary_DOI']))
oldsource=a.rows(a.CACHE/'source_file_manifest.csv')
if oldsource:
    print('Old source manifest fields',list(oldsource[0]))
new=[r for r in ann if r['sample'].startswith('GSM8393')]
check('author69442_unique',len(ann)==69442 and len({(r['sample'],r['barcode']) for r in ann})==69442)
check('new53026',len(new)==53026 and len({r['sample'] for r in new})==12)
check('new13840_authorCD8',sum(r['annotation_major']=='CD8 T cell' for r in new)==13840)
check('newMAIT1022_separate',sum(r['annotation_major']=='CD8 T cell' and 'MAIT' in r['annotation_fine'] for r in new)==1022)
check('coverage_closure',sum(int(r['n_author_postQC_cells']) for r in cov)==53026 and sum(int(r['n_author_CD8']) for r in cov)==13840)
check('core_C1_AB_NA',all(r['n_project_core_CD8']==r['n_project_C1']==r['n_project_AB_candidate']=='NA' for r in cov))
bc=a.rows(T/f'{a.TASK}_barcode_closure_v1.csv')
check('barcode12_zero_loss',len(bc)==12 and all(int(r['lost'])==0 and int(r['barcode_duplicate'])==0 for r in bc))
head=a.rows(T/f'{a.TASK}_matrix_header_audit_v1.csv')
check('headers12_integer_dimensions',len(head)==12 and all(r['integer_declared']=='True' and r['feature_barcode_dimension_match']=='True' for r in head))
check('full_matrix_not_claimed',all(r['full_payload_downloaded']=='False' and r['full_numeric_integrity']=='NOT_EVALUATED' for r in head) and not list(S.glob('*matrix.mtx.gz')))
mapping=a.rows(T/f'{a.TASK}_paper_series_patient_sample_run_map_v1.csv');nr=[r for r in mapping if r['gse']=='GSE246315']
check('new_patient_library_run1224',len(nr)==24 and len({r['patient_unit'] for r in nr})==12 and len({r['gsm'] for r in nr})==12 and len({r['biosample'] for r in nr})==12 and len({r['srx'] for r in nr})==12 and len({r['srr'] for r in nr})==24)
check('all_new2runs',set(collections.Counter(r['gsm'] for r in nr).values())=={2})
old=[r for r in mapping if r['gse']!='GSE246315' and r['modality']=='scRNA_GEX']
check('reused11libs10patients',len({r['gsm'] for r in old})==11 and len({r['patient_unit'] for r in old})==10)
check('old_run_resolved',all(r['srr']!='NA' and r['srp']!='NA' for r in old))
check('new_clinical8plus4',collections.Counter(r['condition_author'] for r in cov)=={'Type_2':8,'No_diabetes':4})
genes=a.rows(T/f'{a.TASK}_gene_coverage_v1.csv');groups={k:[r for r in genes if r['family']==k] for k in ['definition_25','tested_853','reported_19']}
check('gene_family_sizes',[len(groups[k]) for k in groups]==[25,853,19])
check('25_unique_present',all(r['mapping_status']=='EXACT_UNIQUE_SYMBOL' for r in groups['definition_25']))
check('853_exact845',sum(r['feature_present']=='True' for r in groups['tested_853'])==845)
check('19_ID_symbol_unique',all(r['mapping_status']=='EXACT_ID_SYMBOL_CONCORDANT' for r in groups['reported_19']))
check('19_updown4_15',collections.Counter(r['frozen_effect_direction'] for r in groups['reported_19'])=={'UP':4,'DOWN':15})
check('detection_not_fabricated',all(r['nonzero_all_cells']==r['nonzero_author_CD8']=='NA' for r in genes))
ref=a.rows(T/f'{a.TASK}_patient_candidate_reference_readiness_v1.csv')
check('candidate_reference_all_NA',all(r['candidate_n']==r['same_patient_same_state_noncandidate_n']=='NA' and r['paired_candidate_pseudobulk_ready']=='False' for r in ref))
features=list(S.glob('*features.tsv.gz')); fd=[gzip.open(p,'rt').read() for p in features]
check('12_identical_feature_dictionaries',len(features)==12 and len(set(fd))==1)
f=[l.split('\t') for l in fd[0].splitlines()]
check('33538_unique_ensembl',len(f)==33538 and len({r[0] for r in f})==33538)
check('24_duplicated_symbols_flagged',sum(v>1 for v in collections.Counter(r[1] for r in f).values())==24)
states=a.rows(T/f'{a.TASK}_author_CD8_substate_coverage_v1.csv'); per=collections.defaultdict(collections.Counter)
for r in states:per[r['patient_unit']][r['author_state']]=int(r['n'])
module=[]
for unit,cc in per.items():
    n=cc['IL7R+ Naïve CD8 T cell']+cc['LEF1+ Naïve CD8 T cell']; m=cc['GZMK+ EM CD8 T cell']
    module.append(dict(patient_unit=unit,author_naive_n=n,author_GZMK_EM_n=m,both20=(n>=20 and m>=20),project_AB_or_C1='NOT_MAPPED',actual_module_value='NOT_CALCULATED'))
check('module11eligible',sum(x['both20'] for x in module)==11)
a.out('module_comparison_coverage',module)
# Verify downloaded author blobs against the exact public git tree, not only our own hashes.
tree=json.loads((S/'github_checkpoint_tree.json').read_text()); look={x['path']:x for x in tree['tree'] if x['type']=='blob'}
for p in S.glob('author_*'):
    name=p.name.removeprefix('author_');key='README.md' if name=='README.md' else 'Human_carotid_plaque_scRNAseq/R_scripts/'+name
    b=p.read_bytes();g=hashlib.sha1(b'blob '+str(len(b)).encode()+b'\0'+b).hexdigest()
    check('public_git_blob_'+name,g==look[key]['sha'])
# Actual scientific/control pre/post checks; administrative nav is intentionally separately tracked.
before=json.loads((W/'protected_inputs_before.json').read_text(encoding='utf-8'))
unique={r['path']:r for r in before}; integ=[]
for r in unique.values():
    p=R/r['path'];h=a.sha(p);same=h==r['sha256'] and p.stat().st_size==r['bytes']
    admin=r['path']=='PROJECT_CURRENT.md'
    integ.append(dict(**r,post_bytes=p.stat().st_size,post_sha256=h,unchanged=same,scope='ADMIN_NAV_WITH_BACKUP' if admin else 'PROTECTED_INPUT'))
    if not admin:check('protected_'+r['path'],same)
a.out('input_integrity',integ)
decision=dict(task=a.TASK,date=a.now(),verdict='PASS_FOR_MODULE_VALIDATION_ONLY',scope='Readiness only; limited independent author-state module comparison, not candidate/C1 replication',independent_new_patient_units=12,author_CD8=13840,author_nonMAIT_proxy=12818,module_primary_units_by_author_counts=11,paired_candidate_validation_ready=False,candidate_pair_counts='NA',feature_19=19,feature_853_exact_id=845,nonzero_CD8_gene_coverage='NOT_EVALUATED',full_matrix_numeric_integrity='NOT_EVALUATED',formal_validation_run=False,pathway_run=False,Mouse_run=False,inventory_closed='ACCEPT_WITH_DOCUMENTED_COMPLETENESS_LIMITATIONS',next_task='HUMAN-GSE246315-MODULE-VALIDATION-01',next_status='DESIGN_FROZEN_NOT_STARTED')
(T/f'{a.TASK}_controller_decision_v1.json').write_text(json.dumps(decision,ensure_ascii=False,indent=2),encoding='utf-8')
a.out('readiness_gates',[
    dict(gate='independent_new_units',result='PASS',evidence='12 paper/author units,12GSM/12SRX/24SRR; no accession reuse found; private-ID dedup not available'),
    dict(gate='author_annotation_barcode',result='PASS',evidence='53026/53026 exact; CD8=13840 incl MAIT1022'),
    dict(gate='counts_input_readiness',result='PASS_WITH_NUMERIC_PREFLIGHT_REQUIRED',evidence='12 integer-declared MatrixMarket headers and full dictionaries verified; no full payload read'),
    dict(gate='frozen_AB_C1_direct_transfer',result='NOT_READY',evidence='source-relative quantiles; no fixed transferable state/candidate classifier'),
    dict(gate='paired_candidate_validation',result='NOT_READY',evidence='candidate/reference counts NA, not zero; no paired external candidate model'),
    dict(gate='limited_author_state_module',result='PASS_FOR_MODULE_VALIDATION_ONLY',evidence='19/19 feature and 11 patient state pairs; M0 numeric integrity remains future prerequisite'),
    dict(gate='clinical_patient_inference',result='NOT_AUTHORIZED',evidence='diabetes author8/4; symptoms and prediabetes individual status missing; no disease analysis'),
])
# Freeze scientific planning artifacts without touching historical taskbook.
plans=[R/'reports/tasks'/f'{a.TASK}_authorization_addendum_v1.md',R/'reports/tasks/HUMAN-GSE246315-MODULE-VALIDATION-01_executor_task_v1.md']
for p in plans:
    fn='readiness_authorization_freeze' if 'addendum' in p.name else 'next_task_freeze'
    record=dict(task=a.TASK if 'addendum' in p.name else 'HUMAN-GSE246315-MODULE-VALIDATION-01',path=str(p.relative_to(R)),bytes=p.stat().st_size,sha256=a.sha(p),created=a.now(),status='AUTHORIZED_READINESS_ONLY' if 'addendum' in p.name else 'DESIGN_FROZEN_NOT_DISPATCHED_NOT_STARTED')
    dest=T/f'{a.TASK}_{fn}_v1.json'
    if dest.exists():
        previous=json.loads(dest.read_text())
        assert previous['sha256']==record['sha256'] and previous['bytes']==record['bytes'], 'FROZEN_TASK_DRIFT'
    else:dest.write_text(json.dumps(record,indent=2),encoding='utf-8')
a.out('qc_checks',Q)
if any(q['result']=='FAIL' for q in Q):
    print([q for q in Q if q['result']=='FAIL']);raise SystemExit(2)
a.log(f'READINESS_COMPLETE {len(Q)} PASS. PASS_FOR_MODULE_VALIDATION_ONLY. No scores, DE, validation or pathways executed. Full matrices not downloaded.')
# Material limitations remain a separate explicit table, not concealed by engineering PASS counts.
a.out('limitations',[
 dict(id='L1',limitation='No frozen external AB/C1 mapping',impact='Blocks exact paired candidate validation; no new candidate calling'),
 dict(id='L2',limitation='Counts headers only; no complete numeric payload audit or gene detection',impact='Future module M0 mandatory; feature coverage is not expression evidence'),
 dict(id='L3',limitation='Author CD8 includes MAIT; author labels not current core',impact='MAIT separate; no transplanted project entry claim'),
 dict(id='L4',limitation='Private patient IDs/genotypes unavailable',impact='Study-level independence accepted, no absolute cross-study person dedup claim'),
 dict(id='L5',limitation='853 background has8 absent IDs and13 symbol changes',impact='No complete853 ranking validation; preserve missing list'),
 dict(id='L6',limitation='Publisher supplemental xlsx SSL failed twice',impact='No claim of supplement read; symptoms and exact prediabetes identity remainNA'),
 dict(id='L7',limitation='Old Sample3A code-key/CITE sample documentation discrepancies; paper20-cell count typo',impact='Old10 excluded from new12; actual new annotation keys verified; no old-source repair'),
 dict(id='L8',limitation='Future author-state contrast differs from within-C1 candidate contrast',impact='Only external module context, not original estimand/identity replication'),
])
source=[]
for p in sorted(S.iterdir()):
    if p.is_file():source.append(dict(path=str(p.relative_to(R)),bytes=p.stat().st_size,sha256=a.sha(p),scope='COMPRESSED_MATRIX_PREFIX_ONLY' if '.prefix' in p.name else 'SMALL_METADATA_OR_DICTIONARY'))
a.out('source_manifest',source)
# Freeze the reused source snapshots by reference (no copying old sealed packages).
used=[a.CACHE/'parsed_geo_metadata.json',a.CACHE/'sources/PMC11634783.xml',T/f'{a.OLD}_output_manifest_v1.csv',T/'HUMAN-GSE253903-CD8-ENTRY-STATE-01_PhaseCD_gene_standardization_baseline.csv']
a.out('reused_source_manifest',[dict(path=str(p.relative_to(R)),bytes=p.stat().st_size,sha256=a.sha(p)) for p in used])
print(json.dumps(dict(qc_PASS=len(Q),sources=len(source),decision=decision),ensure_ascii=False))

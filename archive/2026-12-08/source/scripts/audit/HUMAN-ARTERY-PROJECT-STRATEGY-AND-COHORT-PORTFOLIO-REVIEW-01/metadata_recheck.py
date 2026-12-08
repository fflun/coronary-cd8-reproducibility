"""Bounded audit: existing metadata and published summary tables only; no expression reads."""
from pathlib import Path
from collections import Counter, defaultdict
import csv, json

ROOT = Path(__file__).resolve().parents[3]
OUT = ROOT / 'reports/audits/HUMAN-ARTERY-PROJECT-STRATEGY-AND-COHORT-PORTFOLIO-REVIEW-01'
OUT.mkdir(parents=True, exist_ok=True)
T = ROOT / 'results/tables'
def rows(path):
    with path.open(encoding='utf-8-sig', newline='') as f:
        return list(csv.DictReader(f))
def yn(v): return str(v).lower() == 'true'
def num(v): return int(float(v)) if v not in ['', None, 'NA'] else None
checks = []
def check(name, condition):
    checks.append({'check':name, 'passed':bool(condition)})
    assert condition, name

prefix = 'HUMAN-ARTERY-SINGLECELL-DATASET-INVENTORY-ROLE-AUDIT-01'
inventory = rows(T / (prefix + '_master_inventory_v1.csv'))
roles = rows(T / (prefix + '_roles_v1.csv'))
check('50_resource_entries_not_studies', len(inventory) == len(roles) == 50 and len({r['dataset_id'] for r in inventory}) == 50)
check('inventory_role_key_equality', {r['dataset_id'] for r in inventory} == {r['dataset_id'] for r in roles})

base = ROOT / 'results/HUMAN_GSE247238_GSE294291_PAIRED_CD8_FEASIBILITY_01_v1'
obs = rows(base / 'author_obs.csv')
cd8 = [r for r in obs if r['final_low_level_celltype'] in {'CD8_TEM', 'CD8_TEFF'}]
t_cells = [r for r in obs if r['final_high_level_celltype'] == 'T-cell']
check('author_obs_key_and_domain_counts', len(obs)==14641 and len({r['_index'] for r in obs})==14641 and len(t_cells)==4401 and len(cd8)==1894)
check('author_patient_tissue_key', all(r['original_sample']==r['patient']+'_'+r['condition'] for r in obs))
by_tissue = defaultdict(list)
for r in obs: by_tissue[r['original_sample']].append(r)
check('33_tissues_17_patients', len(by_tissue)==33 and len({r['patient'] for r in obs})==17)
check('metadata_single_valued_within_tissue', all(len({r[f] for r in rr})==1 for rr in by_tissue.values() for f in ['patient','condition','batch','preparation_kit','seq_facility']))
cd8n = Counter(r['original_sample'] for r in cd8)
closure = 'HUMAN-GSE247238-GSE294291-SOURCE-VERSION-CLOSURE-01'
source = rows(T / (closure + '_author_tissue_source_decision_v1.csv'))
paired = rows(T / (closure + '_paired_design_coverage_v1.csv'))
check('source_tissue_counts_reconcile_to_obs', len(source)==33 and all(num(r['n_all'])==len(by_tissue[r['original_sample']]) and num(r['n_author_CD8'])==cd8n[r['original_sample']] for r in source))
supported = {r['original_sample'] for r in source if r['mapping_status']=='BARCODE_OVERLAP_SUPPORTED_SAMPLE_BRIDGE'}
check('24_supported_9_unresolved_none_certified', len(supported)==24 and sum(not yn(r['exact_cell_level_GSM_link_certified']) for r in source)==33)
check('doublet_score_flag_not_reclassification', sum(float(r['scDblFinder.score'])>.5 for r in cd8)==241)

computed = []
for patient in sorted({r['patient'] for r in obs}, key=lambda x:int(x[3:])):
    early, late = patient+'_Control', patient+'_Plaque'
    paired_ok = early in by_tissue and late in by_tissue
    a, b = cd8n[early] if early in by_tissue else None, cd8n[late] if late in by_tissue else None
    minimum = min(a,b) if paired_ok else None
    same = paired_ok and by_tissue[early][0]['batch']==by_tissue[late][0]['batch']
    item = {'patient':patient,'early_author_CD8':a,'plaque_author_CD8':b,'paired':paired_ok,'ge20':paired_ok and minimum>=20,'ge50':paired_ok and minimum>=50,'both_source_supported':early in supported and late in supported,'same_batch':same}
    computed.append(item)
    delivered = next(r for r in paired if r['patient']==patient)
    check('coverage_'+patient, num(delivered['early_n_author_CD8'])==a and num(delivered['plaque_n_author_CD8'])==b and yn(delivered['author_CD8_both_ge20'])==item['ge20'] and yn(delivered['same_recorded_batch'])==same and yn(delivered['barcode_supported_both_sides'])==item['both_source_supported'])
ge20 = [r for r in computed if r['ge20']]
pair_summary = {
 'patients':17,'tissues':33,'paired_patients':sum(r['paired'] for r in computed),
 'author_CD8':len(cd8),'early_author_CD8':sum(r['condition']=='Control' for r in cd8),
 'plaque_author_CD8':sum(r['condition']=='Plaque' for r in cd8),
 'paired_author_CD8':sum((r['early_author_CD8']+r['plaque_author_CD8']) for r in computed if r['paired']),
 'pairs_ge20':len(ge20),'pairs_ge50':sum(r['ge50'] for r in computed),
 'ge20_both_source_supported':[r['patient'] for r in ge20 if r['both_source_supported']],
 'ge20_same_batch':[r['patient'] for r in ge20 if r['same_batch']],
 'ge20_supported_and_same_batch':[r['patient'] for r in ge20 if r['both_source_supported'] and r['same_batch']],
 'project_core_CD8':None,'source_certified_tissues':0,
}
run_rows = rows(ROOT / 'results/HUMAN_GSE247238_GSE294291_SOURCE_VERSION_CLOSURE_01_v1/geo_ena_run_crosswalk.csv')
check('run_library_patient_grains', len(run_rows)==len({r['run_accession'] for r in run_rows})==118 and len({r['gsm'] for r in run_rows})==33 and len({r['experiment_accession'] for r in run_rows})==33 and len({r['patient'] for r in run_rows})==17)

symptoms = rows(T / 'HUMAN-GSE253903-PATIENT-SYMPTOM-ASSOCIATION-01_patient_endpoint_table_v2.csv')
design = rows(T / 'HUMAN-GSE253903-PATIENT-STATE-FUNCTION-01_primary_library_design_v1.csv')
module = rows(T / 'HUMAN-GSE246315-MODULE-VALIDATION-01_patient_effects_v1.csv')
adt = rows(T / 'HUMAN-GSE253902-RNA-ADT-COMPETING-PHENOTYPE-01_patient_reference_coverage_v1a.csv')
om = [r for r in adt if r['domain']=='L_clear_working' and r['anchor']=='OM_anchor']
check('GSE253903_12_patient_metadata', len(symptoms)==len({r['patient_unit_id'] for r in symptoms})==12 and Counter(r['symptom'] for r in symptoms)=={'Symptomatic':6,'Asymptomatic':6})
check('GSE253903_C1_7_paired_patients', len(design)==14 and len({r['patient_unit_id'] for r in design})==7 and all({r['candidate_status'] for r in design if r['patient_unit_id']==p}=={'Candidate','Reference'} for p in {r['patient_unit_id'] for r in design}))
check('GSE253903_C1_cell_totals', sum(num(r['n_cells']) for r in design if r['candidate_status']=='Candidate')==143 and sum(num(r['n_cells']) for r in design if r['candidate_status']=='Reference')==467)
check('GSE246315_12_new_11_module_patients', len(module)==len({r['patient_unit'] for r in module})==12 and sum(yn(r['eligible']) for r in module)==11)
check('GSE253902_ordinary_memory_comparator_gap', len(om)==6 and sum(num(r['n']) for r in om)==8 and min(num(r['n']) for r in om)==0 and max(num(r['n']) for r in om)==3)

def soft_samples(path):
    out=[]; current=None
    for line in path.read_text(encoding='utf-8-sig').splitlines():
        if line.startswith('^SAMPLE = '):
            current={'gsm':line.split(' = ',1)[1]};out.append(current)
        elif current is not None and line.startswith('!Sample_') and ' = ' in line:
            k,v=line.split(' = ',1);current.setdefault(k,[]).append(v)
    return out
metadata_scope={}
for accession in ['GSE196943','GSE245373','GSE309462','GSE328800']:
    sample = soft_samples(ROOT / f'results/HUMAN_ARTERY_SINGLECELL_INVENTORY_ROLE_AUDIT_01_v1/sources/{accession}_metadata.txt')
    metadata_scope[accession]={'archived_as_of':'2026-09-22','GSM':len(sample),'unique_GSM':len({r['gsm'] for r in sample}), 'species':dict(Counter((r.get('!Sample_organism_ch1') or ['UNKNOWN'])[0] for r in sample))}
    if accession=='GSE328800':
        field = lambda r, k: (r.get('!Sample_'+k) or ['UNKNOWN'])[0]
        entry = metadata_scope[accession]
        entry['title_modality'] = dict(Counter(field(r,'title').split(',')[-1].strip() for r in sample))
        entry['library_strategy'] = dict(Counter(field(r,'library_strategy') for r in sample))
        entry['molecule'] = dict(Counter(field(r,'molecule_ch1') for r in sample))
        specimen = defaultdict(list)
        for r in sample:
            specimen[field(r,'title').split(',')[1].strip()].append({'gsm':r['gsm'],'title':field(r,'title'),'library_strategy':field(r,'library_strategy')})
        entry['unique_title_specimen_labels'] = len(specimen)
        entry['not_one_RNA_one_ATAC_by_title'] = {k:v for k,v in specimen.items() if Counter(x['library_strategy'] for x in v)!=Counter({'RNA-Seq':1,'ATAC-seq':1})}
        entry['inventory_recorded_technical_units'] = next(r['technical_and_specimen_units'] for r in inventory if r['dataset_id']==accession)
        entry['finding'] = 'CONFIRMED_INVENTORY_SUMMARY_ERROR: archived GEO has 46 RNA and 48 ATAC sample records, not 47+47; actual deposited matrix coverage and donor count not tested.'
        check('328800_strategy_molecule_title_agree', entry['title_modality']=={'ATAC':48,'RNA':46} and entry['library_strategy']=={'ATAC-seq':48,'RNA-Seq':46} and entry['molecule']=={'genomic DNA':48,'nuclear RNA':46})
        check('328800_46_title_pairs_2_ATAC_only', len(specimen)==48 and len(entry['not_one_RNA_one_ATAC_by_title'])==2)

result={'scope':'existing small metadata and summary tables; no expression or scientific estimates recomputed','checks':checks,'all_passed':all(r['passed'] for r in checks),'inventory_resource_rows':50,'independent_study_total_from_50':'NOT_ESTABLISHED_DO_NOT_EQUATE_ACCESSIONS_TO_STUDIES','paired_resource':pair_summary,'paired_patient_details':computed,'C1_function':{'studies':1,'patients':7,'pseudobulk_columns':14,'candidate_cells':143,'reference_cells':467},'symptom':{'studies':1,'patients':12,'groups':{'Symptomatic':6,'Asymptomatic':6}},'external_module':{'studies':1,'new_patients':12,'eligible_patients':11,'strict_same_candidate_replication':False},'ADT_companion':{'same_study_as_GSE253903':True,'patients':6,'ordinary_memory_counts':{r['patient']:num(r['n']) for r in om}},'archived_resource_metadata':metadata_scope,'large_expression_reads':0,'new_analysis':False}
(OUT/'metadata_recheck.json').write_text(json.dumps(result,ensure_ascii=False,indent=2,sort_keys=True),encoding='utf-8')
print(json.dumps({k:v for k,v in result.items() if k not in ['checks','paired_patient_details']},ensure_ascii=True,indent=2))

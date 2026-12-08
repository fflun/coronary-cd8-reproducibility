"""Read-only clinical resource audit: existing small tables and cached GEO SOFT only.
No expression objects, statistical fits, network requests, or project-state edits.
"""
from pathlib import Path
import csv, gzip, hashlib, json, re
from collections import Counter, defaultdict
from datetime import datetime, timezone

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / 'reports/planning/HUMAN_CLINICAL_RESOURCE_NEXTSTEP_20261017_v1'
assert not OUT.exists(), 'Never overwrite an existing planning delivery'
OUT.mkdir(parents=True)
sources = {}

def read(path):
    p = ROOT / path
    b = p.read_bytes()
    sources[path] = {'path': path, 'bytes': len(b), 'sha256': hashlib.sha256(b).hexdigest()}
    return b

def table(path):
    return list(csv.DictReader(read(path).decode('utf-8-sig').splitlines()))

def write_csv(name, rows):
    with (OUT/name).open('w', encoding='utf-8-sig', newline='') as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)

protected = {p: hashlib.sha256(read(p)).hexdigest() for p in ['PROJECT_CURRENT.md', 'STATUS.md']}
geo_paths = {
 'GSE253903':'results/HUMAN_GSE253903_METADATA_REVIEW_01_v1/sources/GSE253903_family.soft.gz',
 'GSE246315':'results/HUMAN_ARTERY_SINGLECELL_INVENTORY_ROLE_AUDIT_01_v1/sources/GSE246315_family.soft.gz',
 'GSE314596':'results/HUMAN_ARTERY_SINGLECELL_INVENTORY_ROLE_AUDIT_01_v1/sources/GSE314596_family.soft.gz'}
geo = {g:gzip.decompress(read(p)).decode('utf-8') for g,p in geo_paths.items()}
sets = {g:{'GSM':set(re.findall(r'^\^SAMPLE = (GSM\d+)',s,re.M)),
           'BioSample':set(re.findall(r'SAM[NED]\d+',s))} for g,s in geo.items()}
overlap=[]
for kind in ['GSM','BioSample']:
    common=sorted(sets['GSE253903'][kind]&sets['GSE314596'][kind])
    overlap.append({'identifier':kind,'GSE253903_n':len(sets['GSE253903'][kind]),
                    'GSE314596_series_n':len(sets['GSE314596'][kind]),'intersection_n':len(common),
                    'intersection':';'.join(common),'limit':'Series technical records; not a cross-study private donor identity test'})
write_csv('public_accession_overlap.csv',overlap)

m=table('results/tables/HUMAN-GSE253903-PATIENT-METADATA-REVIEW-01_patient_mapping_reviewed_v1.csv')
e=table('results/tables/HUMAN-GSE253903-PATIENT-SYMPTOM-ASSOCIATION-01_patient_endpoint_table_v2.csv')
md={r['patient_unit_id']:r for r in m}
assert len(md)==len(e)==12 and set(md)=={r['patient_unit_id'] for r in e}
rows=[]
for r in e:
    q=md[r['patient_unit_id']]
    assert all(r[k]==q[k] for k in ['gsm','author_sample_id','symptom','n_core'])
    out={k:r[k] for k in ['patient_unit_id','gsm','author_sample_id','symptom','n_core','n_A','n_B','n_AB','p_A','p_B','p_AB']}
    out.update({k:q[k] for k in ['age_years','sex','biosample','symptom_definition','stenosis_degree','clinical_patient_id','external_patient_link']})
    rows.append(out)
assert sum(int(r['n_A']) for r in rows)==90 and sum(int(r['n_B']) for r in rows)==222
write_csv('GSE253903_existing_12patient_AB_clinical.csv', rows)

a=table('results/HUMAN_GSE246315_EXTERNAL_VALIDATION_READINESS_01_v1/sources/author_metadata_updated_02092023.csv')
ad={r['sample']:r['conditions'] for r in a}
c=table('results/tables/HUMAN-GSE246315-FROZEN-RULE-TRANSFER-01_patient_state_layer_coverage_v1.csv')
ready=table('results/tables/HUMAN-GSE246315-FROZEN-RULE-TRANSFER-01_patient_comparison_readiness_v1.csv')
rr={(r['patient_unit'],r['contrast']):r for r in ready}
totals=defaultdict(Counter)
for r in c:
    for k in ['author_total','A','B','C','U','AB']:totals[r['patient_unit']][k]+=int(r[k])
rows=[]
for patient, counts in sorted(totals.items()):
    rows.append({'patient_unit':patient,'condition_author':ad[patient],**counts,
        'P8_primary_eligible':rr[(patient,'primary')]['eligible'],
        'U7_eligible':rr[(patient,'U_sensitivity')]['eligible'],
        'symptom':'NOT_AVAILABLE_IN_CONFIRMED_METADATA','age':'NOT_AVAILABLE_IN_CONFIRMED_METADATA',
        'sex':'NOT_AVAILABLE_IN_CONFIRMED_METADATA'})
assert len(rows)==12 and sum(r['author_total'] for r in rows)==12818
assert Counter(r['condition_author'] for r in rows)=={'Type_2':8,'No_diabetes':4}
coverage={s:dict(Counter(r['condition_author'] for r in rows if r[s]=='True')) for s in ['P8_primary_eligible','U7_eligible']}
assert coverage=={'P8_primary_eligible':{'Type_2':6,'No_diabetes':2},'U7_eligible':{'Type_2':6,'No_diabetes':1}}
write_csv('GSE246315_12patient_resource_map.csv',rows)

clinical=table('results/HUMAN_GSE314596_FROZEN_AB_PROGRAM_01_v1/tables/sample_clinical_match.csv')
cl=[r for r in clinical if r['in_frozen_CD8']=='True']
reg=table('results/HUMAN_GSE314596_CLINICAL_REGRESSION_01_v1/inputs/regression_input.csv')
rd={r['sampleID']:r for r in reg}
assert len(cl)==len(rd)==26 and len({r['Label'] for r in cl})==26
assert {r['Seurat sampleID'] for r in cl}==set(rd)
for r in cl:
    q=rd[r['Seurat sampleID']]
    assert r['Label']==q['patient'] and r['HF etiology']==q['HF']
write_csv('GSE314596_26patient_clinical_resource_map.csv',[
 {'sampleID':r['Seurat sampleID'],'patient':r['Label'],'HF':r['HF etiology'],'Age':r['Age'],'Sex':r['Sex'],
  'EF_author':r['EF'],'EF_percent_frozen':rd[r['Seurat sampleID']]['EF_percent'],
  **{k:r[k] for k in ['MI','HTN','DM','Stent','CABG','CKD','Smoker','BMI']},
  'n_frozen_CD8':r['n_frozen_CD8'],'source':r['clinical_source']} for r in cl])
fieldrows=[]
for k in ['Age','Sex','HF etiology','EF','MI','HTN','DM','Stent','CABG','CKD','Smoker','BMI']:
    vals=[r[k] for r in cl]
    fieldrows.append({'cohort':'GSE314596','field':k,'n':26,'nonempty':sum(bool(x.strip()) for x in vals),
                      'value_counts':json.dumps(dict(Counter(vals)),ensure_ascii=False),
                      'source_class':'AUTHOR_SUPPLIED_SAMPLEID_BRIDGE','warning':'Nonempty does not guarantee numeric validity (BMI 29/16 remains unresolved)'})
write_csv('GSE314596_field_coverage.csv',fieldrows)

reports=[
'reports/HUMAN-GSE253903-PATIENT-METADATA-REVIEW-01_controller_decision_v1.md',
'reports/HUMAN-GSE253903-PATIENT-SYMPTOM-ASSOCIATION-01_integrated_report_v1.md',
'reports/HUMAN-GSE253903-PATIENT-SYMPTOM-PROGRAM-01_executor_evidence_v1.md',
'reports/HUMAN-GSE253903-C1-SYMPTOM-CONTRAST-01_completion_v1.md',
'reports/HUMAN-GSE246315-EXTERNAL-VALIDATION-READINESS-01_integrated_report_v1.md',
'reports/HUMAN-GSE246315-FROZEN-RULE-TRANSFER-01_executor_evidence_v1.md',
'reports/HUMAN-GSE246315-FROZEN41-PROGRAM-REPLICATION-01_executor_evidence_v1.md',
'results/HUMAN_GSE314596_CLINICAL_REGRESSION_01_v1/reports/DIAGNOSTIC_REVIEW.md',
'results/HUMAN_GSE314596_CLINICAL_REGRESSION_01_v1/reports/METHODS_AND_ADAPTATIONS.md',
'results/HUMAN_GSE314596_CLINICAL_REGRESSION_01_v1/receipts/independent_QC.json',
'results/HUMAN_GSE314596_CLINICAL_REGRESSION_01_v1/tables/all_24_indicator_effects.csv',
'reports/GSE314596_14unit_independence_review_20261015.md',
'reports/HUMAN-CD8-CLINICAL-ROUTE-REVIEW-20261015.md']
for p in reports:read(p)
write_csv('sources_sha256.csv',list(sources.values()))
assert all(hashlib.sha256((ROOT/p).read_bytes()).hexdigest()==h for p,h in protected.items())
assert all(hashlib.sha256((ROOT/p).read_bytes()).hexdigest()==r['sha256'] for p,r in sources.items())
(OUT/'read_only_receipt.json').write_text(json.dumps({
 'status':'PASS_READ_ONLY_RESOURCE_JOIN','time_utc':datetime.now(timezone.utc).isoformat(),
 'GSE253903_patient_rows':12,'GSE246315_patient_rows':12,'GSE314596_patient_rows':26,
 'GSE246315_existing_paired_coverage':coverage,
 'new_models':0,'expression_objects_read':0,'server_connections':0,
 'protected_project_state_sha256':protected,'all_read_source_hashes_unchanged':True,
 'scope':'Metadata joins, descriptive counts and source inventory only; no new clinical inference'},ensure_ascii=False,indent=2),encoding='utf-8')
print(str(OUT));print(json.dumps(coverage));print('PASS; all read sources and project state unchanged')

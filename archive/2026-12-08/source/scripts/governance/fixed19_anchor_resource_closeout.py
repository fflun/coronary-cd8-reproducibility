"""Metadata/schema-only closeout. No network, expression values, RDS or models."""
from pathlib import Path
import csv, json, gzip, hashlib, datetime, collections, xml.etree.ElementTree as ET

ROOT=Path(__file__).resolve().parents[2]
OUT=ROOT/'results/HUMAN_FIXED19_INDEPENDENT_ANCHOR_RESOURCE_FIT_01_v1'
AUDIT=Path('C:/Users/CYZ20/Documents/Codex/2026-10-15/task-2/audit_v2')
PAT=ROOT/'results/HUMAN_GSE253902_RNA_ADT_COMPETING_PHENOTYPE_01_v1/run01/resume01/patients'
def readcsv(p):
    with p.open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def writecsv(name,rows):
    keys=list(dict.fromkeys(k for r in rows for k in r))
    with (OUT/name).open('w',encoding='utf-8-sig',newline='') as f:
        w=csv.DictWriter(f,fieldnames=keys);w.writeheader();w.writerows(rows)
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def chars(s):return dict(t.split(': ',1) for t in s.split(' || ') if ': ' in t)

inputs=[OUT/'sample_metadata.csv',OUT/'series_metadata.json',OUT/'metadata_source_manifest.csv',OUT/'metadata_requests.jsonl',OUT/'sidecar_requests.jsonl',OUT/'sources/PMC9729230.xml',AUDIT/'INDEPENDENT_AUDIT_REPORT.md',AUDIT/'REPORT_CORRECTION.md',AUDIT/'FINAL_RECEIPT.json',AUDIT/'old_new_evidence_bridge_19.csv',ROOT/'STATUS.md',ROOT/'reports/HUMAN-GSE253902-RNA-ADT-COMPETING-PHENOTYPE-01_controller_acceptance_v1a.md',ROOT/'reports/tasks/HUMAN-GSE253902-RNA-ADT-COMPETING-PHENOTYPE-01_program_specification_v1a.json',ROOT/'results/tables/HUMAN-GSE253902-TPEX-ORTHOGONAL-INPUT-FEASIBILITY-01_actual_ADT_panel_v1.csv',ROOT/'results/tables/HUMAN-GSE253902-RNA-ADT-COMPETING-PHENOTYPE-01_patient_reference_coverage_v1a.csv']
inputs += sorted((OUT/'sources').glob('*.soft.gz'))
inputs += sorted(PAT.glob('*/feature_route.csv'))
inputs += sorted(PAT.glob('*/cell_RNA_ADT_evidence.csv.gz'))
inputs += sorted(PAT.glob('*/M2_receipt.json'))
before={str(p):sha(p) for p in inputs}
rows=readcsv(OUT/'sample_metadata.csv')
assert len(rows)==1925 and len({r['GSM'] for r in rows})==1925
assert collections.Counter(r['accession'] for r in rows)=={'GSE147395':12,'GSE126030':16,'GSE196330':1890,'GSE289253':7}
units=[]
for r in rows:
    c=chars(r['characteristics_ch1'])
    if r['accession']=='GSE147395':
        units.append(dict(accession=r['accession'],GSM=r['GSM'],donor=c['donor'],tissue='blood',state=c['cell type'],treatment=c['stimulation'],time='',epitope='',grain='sorted_bulk_library'))
    elif r['accession']=='GSE126030':
        units.append(dict(accession=r['accession'],GSM=r['GSM'],donor=c['donor'],tissue=c['tissue'],state='T_cells_CD8_annotation_bridge_not_loaded',treatment=c['stimulation'],time='',epitope='',grain='scRNA_library'))
    elif r['accession']=='GSE196330':
        units.append(dict(accession=r['accession'],GSM=r['GSM'],donor=c['subject'],tissue='blood',state='protein_phenotype_NA_pending_index_bridge',treatment='HCV_antigen_specific',time=c['dpi'],epitope=c['epitope'],grain='submitted_single_cell_record'))
writecsv('source_unit_mapping.csv',units)
counts=[]
for acc in ('GSE147395','GSE126030','GSE196330'):
    rr=[r for r in units if r['accession']==acc]
    for donor in sorted({r['donor'] for r in rr}):
        dr=[r for r in rr if r['donor']==donor]
        counts.append(dict(accession=acc,donor=donor,n_source_records=len(dr),grain=dr[0]['grain'],n_tissues=len({r['tissue'] for r in dr}),n_times=len({r['time'] for r in dr if r['time']}) if acc=='GSE196330' else 'NA',n_epitopes=len({r['epitope'] for r in dr if r['epitope']}) if acc=='GSE196330' else 'NA',protein_TMEM_count='NA',protein_TML_count='NA',counts_are_not_independent_patients=True))
writecsv('donor_record_coverage.csv',counts)
g147=[r for r in units if r['accession']=='GSE147395']
factorial=[]
for donor in sorted({r['donor'] for r in g147}):
    dr=[r for r in g147 if r['donor']==donor]
    combos={(r['state'],r['treatment']=='unstimulated') for r in dr}
    factorial.append(dict(donor=donor,n_libraries=len(dr),complete_two_state_two_treatment=len(combos)==4,stimulated_state_pair=all((s,False) in combos for s in ['TPEX','TSTEM'])))
assert sum(r['complete_two_state_two_treatment'] for r in factorial)==2
writecsv('GSE147395_factorial_coverage.csv',factorial)
g126=[r for r in units if r['accession']=='GSE126030']
pairs=[]
for donor,tissue in sorted({(r['donor'],r['tissue']) for r in g126}):
    rr=[r for r in g126 if r['donor']==donor and r['tissue']==tissue]
    pairs.append(dict(donor=donor,tissue=tissue,n_libraries=len(rr),control_stim_pair={r['treatment']=='none' for r in rr}=={True,False},CD8_state_counts='NA'))
assert len(pairs)==8 and len({r['donor'] for r in pairs})==4 and all(r['control_stim_pair'] for r in pairs)
writecsv('GSE126030_tissue_stimulation_pairs.csv',pairs)
g196=[r for r in units if r['accession']=='GSE196330']
assert len({r['donor'] for r in g196})==9

# Read published article text only; no gene expression matrix parsing.
xml=ET.parse(OUT/'sources/PMC9729230.xml')
excerpts=[]
for i,p in enumerate(xml.findall('.//p')):
    t=''.join(p.itertext())
    if any(k.lower() in t.lower() for k in ['index sort','Supplementary Data 3','1603','1,603','CD127','nine subjects']):
        excerpts.append(dict(paragraph_index=i,text=t,source='PMC9729230.xml'))
writecsv('GSE196330_article_evidence.csv',excerpts)

# Schema and existing coverage only, not expression values.
genes='RUNX3 RPS8 CD247 XCL2 XCL1 RGS1 ITM2C HOPX GZMA NSA2 HLA-DRB1 LDHB CD63 TRAC CCL4 KLF2 CST7 LGALS1 APOBEC3G'.split()
schema=[]
for p in sorted(PAT.glob('*/cell_RNA_ADT_evidence.csv.gz')):
    with gzip.open(p,'rt',encoding='utf-8-sig') as f:header=next(csv.reader(f))
    route={r['requested_symbol']:r for r in readcsv(p.parent/'feature_route.csv')}
    for gene in genes:
        schema.append(dict(patient=p.parent.name,gene=gene,in_bounded_RNA_feature_route=gene in route,in_cell_raw_export=f'RNA_raw_{gene}' in header,in_cell_log_export=f'RNA_log_{gene}' in header,not_cached_is_not_not_measured=True))
writecsv('Bashore_fixed19_cached_schema.csv',schema)
panel=readcsv(inputs[13])
selected={'CD3','CD8','CD45RA','CD45RO','CD197','CD62L','CD127','CD27','CD28','CD69','CD279','CD366','CD352','TIGIT','CD223','CD39'}
writecsv('Bashore_actual_relevant_protein_panel.csv',[r for r in panel if r['feature_id'] in selected])
cov=readcsv(inputs[14]);main=[r for r in cov if r['domain']=='L_clear_working']
writecsv('Bashore_existing_RNA_anchor_coverage.csv',main)
assert sum(int(r['n']) for r in main)==1326
assert len({r['patient'] for r in main})==6
summary=dict(metadata_rows=1925,heterogeneous_record_grains=True,GSE147395_donors=4,GSE147395_full_factorial_donors=2,GSE126030_donors=4,GSE126030_tissue_pairs=8,GSE196330_subjects=9,GSE196330_submitted_cell_records=1890,GSE196330_subject_epitope_dpi_strata=len({(r['donor'],r['epitope'],r['time']) for r in g196}),GSE196330_protein_cell_bridge='UNAVAILABLE_TWO_TLS_FAILURES_NO_RETRY',Bashore_L_clear=1326,Bashore_patients=6,Bashore_fixed19_exported_raw_genes=sorted({r['gene'] for r in schema if r['in_cell_raw_export']}),Bashore_fixed19_bounded_genes=sorted({r['gene'] for r in schema if r['in_bounded_RNA_feature_route']}),new_expression_values_read=False,new_scientific_model_run=False)
(OUT/'metadata_findings.json').write_text(json.dumps(summary,ensure_ascii=False,indent=2),encoding='utf-8')
writecsv('closeout_input_integrity.csv',[dict(path=p,sha256_pre=h,sha256_post=sha(Path(p)),unchanged=h==sha(Path(p))) for p,h in before.items()])
assert all(h==sha(Path(p)) for p,h in before.items())
(OUT/'metadata_closeout_receipt.json').write_text(json.dumps(dict(status='METADATA_AND_SCHEMA_VERIFIED',inputs_checked=len(before),all_unchanged=True,utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),expression_values_read=False,network_requests=0,scientific_models_run=0,scope='Fresh metadata counts and cached-column presence only; earlier model audit reused'),indent=2),encoding='utf-8')
print(json.dumps(summary,ensure_ascii=False))

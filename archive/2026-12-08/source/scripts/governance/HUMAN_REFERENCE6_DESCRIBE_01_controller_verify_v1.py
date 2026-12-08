"""Read-only equality audit of existing six-cell artifacts; no scientific recomputation."""
import csv
import gzip
import hashlib
import json
from collections import Counter
from datetime import datetime, timezone
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / 'results/HUMAN_REFERENCE6_DESCRIBE_01_v1/run01'
OUT = ROOT / 'results/tables/HUMAN-REFERENCE6-DESCRIBE-01_controller_acceptance_v1.json'

def sha(path):
    with path.open('rb') as handle:
        return hashlib.file_digest(handle, 'sha256').hexdigest()

def rows(path):
    path = ROOT / path
    opener = gzip.open if path.suffix == '.gz' else open
    with opener(path, 'rt', encoding='utf-8-sig', newline='') as handle:
        yield from csv.DictReader(handle)

def read(name):
    return list(rows(BASE / name))

def keyed(records, columns):
    data = {tuple(row[key] for key in columns): row for row in records}
    assert len(data) == len(records), 'duplicate source or output key'
    return data

manifest_path = BASE / 'output_manifest.json'
manifest_hash = sha(manifest_path)
assert manifest_hash == 'bdc075687232b4f4a73a93afed233cc629a3f83b52859f9655616a6a895616cc'
manifest = json.loads(manifest_path.read_text(encoding='utf-8'))
assert len(manifest['files']) == 23
for item in manifest['files']:
    p = ROOT / item['path']
    assert p.stat().st_size == item['bytes'] and sha(p) == item['sha256'], item['path']

prepost = json.loads((BASE / 'input_pre_post.json').read_text(encoding='utf-8'))
for item in prepost:
    assert item['unchanged'] and item['sha256'] == item['post_sha256']
    assert sha(ROOT / item['path']) == item['post_sha256'], item['path']

expected = {
    'C01': ('atlas_GSE198750_CCTAGCTAGGTCGGAT-1_5','GSE198750','GSM5956294','patient2','2',1,629),
    'C02': ('atlas_GSE198750_CGGTTAATCATCTGTT-1_10','GSE198750','GSM5956299','patient3','2',1,177),
    'C11': ('atlas_GSE317680_AGGGTTTGTATTAAGG-6_1','GSE317680','P4RCAD','P4','2',1,6),
    'C12': ('atlas_GSE198750_CCTCAGTGTTAAGATG-1_9','GSE198750','GSM5956298','patient3','4',2,170),
    'C13': ('atlas_GSE198750_GACTAACGTCTCCCTA-1_9','GSE198750','GSM5956298','patient3','4',2,170),
    'C16': ('atlas_GSE198750_TTGCCGTTCAGCTCGG-1_2','GSE198750','GSM5956291','patient1','8',1,641),
}
cells = read('cell_evidence.csv')
assert len(cells) == 6 and {r['cell_label'] for r in cells} == set(expected)
barcodes = {row[0] for row in expected.values()}
sources = [
    ('provenance_six_original.csv','results/HUMAN_REFERENCE18_DISTRIBUTION_01_v1/run01/delivery01/tables/reference18_provenance.csv',('barcode',)),
    ('mapping_six_original.csv','results/HUMAN_CD8_REFERENCE_MAP_01_v1/run01/tables/cell_reference_predictions.csv',('barcode',)),
    ('clinical_six_original.csv','results/HUMAN_CLINICAL_METADATA_TRACE_01_v1/run01/tables/reference18_clinical_provenance.csv',('barcode',)),
    ('ADT_six_original.csv','results/HUMAN_REFERENCE18_ADT_COVERAGE_01_v1/run01/cell_coverage_trace.csv',('barcode',)),
    ('existing_program_six_original.csv','results/tables/atlas_CD8_state01_cell_program_scores.csv',('barcode',)),
    ('RNA_six_original.csv','results/HUMAN_TPEX_CLUSTER_REVIEW_01_v1/run01/m1_ir1/interface_revision02/staging/remote/I1/bundle/canonical_cell_values.csv.gz',('barcode','gene')),
    ('pairs_six_original.csv','results/HUMAN_TPEX_CLUSTER_REVIEW_01_v1/run01/m1_ir1/pairs/same_cell_pair_continuous_values.csv.gz',('barcode','gene_a','gene_b')),
]
source_equality = []
for output, source, key in sources:
    original = [row for row in rows(source) if row['barcode'] in barcodes]
    delivered = read(output)
    assert keyed(original, key) == keyed(delivered, key), output
    source_equality.append({'output':output,'source':source,'rows':len(delivered),'all_fields_exact':True})

rna = keyed(read('RNA_six_original.csv'), ('barcode','gene'))
mapping = keyed(read('mapping_six_original.csv'), ('barcode',))
program = keyed(read('existing_program_six_original.csv'), ('barcode',))
adt = read('ADT_six_original.csv')
assert len(rna) == 558
for row in cells:
    barcode, dataset, sample, donor, cluster, n, total = expected[row['cell_label']]
    assert (row['barcode'], row['dataset'], row['sample'], row['patient_key'], row['cluster']) == (barcode,dataset,sample,dataset+'::'+donor,cluster)
    assert (int(row['sample_reference_label_n']),int(row['sample_CD8_N'])) == (n,total)
    assert abs(float(row['sample_n_over_N']) - n/total) < 1e-15
    pred = mapping[(barcode,)]
    for left,right in [('reference_support_raw','author_confidence'),('margin_raw','margin'),('second_reference_label','top2'),('original_state','cd8_state_reviewed_v1')]:
        assert row[left] == pred[right]
    assert row['legacy_membership'] == pred['legacy_membership'] == 'neither'
    assert row['reference_label'] == pred['author_label'] == 'CD8.TPEX'
    assert row['identity'] == 'NOT_UPGRADED'
    for part in row['RNA_counts_summary'].split('; '):
        gene,value = part.split('=')
        assert rna[(barcode,gene)]['counts'] == value
    for part in row['existing_program_values'].split('; '):
        field,value = part.split('=')
        assert program[(barcode,)][field] == value
    for gene in ('TCF7','CCR7','SELL'):
        assert rna[(barcode,gene)]['counts'] == '0'
    for gene in ('GZMK','NKG7'):
        assert float(rna[(barcode,gene)]['counts']) > 0
    for gene in ('CXCL13','TRAV1-2'):
        assert rna[(barcode,gene)]['counts'] == rna[(barcode,gene)]['data'] == 'NA'
assert all(r['recoverability'] == 'UNKNOWN_NO_AUTHORIZED_ROUTE' and r['ADT_counts_layer_cell'] == 'NA' and r['ADT_data_layer_cell'] == 'NA' for r in adt)

# Direct check of numeric statements in the readable narrative, not just exported summaries.
narrative_counts = {
    'C01':{'CD3D':1,'CD3E':1,'TRAC':1,'CD8A':0,'CD8B':0},
    'C02':{'IL7R':3,'LEF1':1,'PDCD1':1,'TOX':1},
    'C11':{'PDCD1':2,'TOX':2},
    'C12':{'BCL2':2},'C13':{'TOX':1,'LEF1':1},
    'C16':{'TOP2A':2,'STMN1':24,'MKI67':0},
}
for label, genes in narrative_counts.items():
    for gene,value in genes.items():
        assert float(rna[(expected[label][0],gene)]['counts']) == value

samples = read('sample_context_reused.csv')
patients = read('patient_context_reused.csv')
sample_source = list(rows('results/CD8_STATE_COMPARABILITY_01_v1/run01/final02/human/sample_comparability.csv'))
sample_source = [r for r in sample_source if r['dataset']=='GSE198750' or (r['dataset']=='GSE317680' and r['donor_id']=='P4')]
assert keyed(samples,('sample_key',)) == keyed(sample_source,('sample_key',))
patient_source = list(rows('results/HUMAN_REFERENCE18_DISTRIBUTION_01_v1/run01/delivery01/tables/donor_pool_distribution.csv'))
patient_source = [r for r in patient_source if r['dataset']=='GSE198750' or (r['dataset']=='GSE317680' and r['donor_id']=='P4')]
assert keyed(patients,('unit_key',)) == keyed(patient_source,('unit_key',))
patient_expected = {'GSE198750::patient1':(1,641),'GSE198750::patient2':(1,1293),'GSE198750::patient3':(3,347),'GSE317680::P4':(1,7)}
for patient in patients:
    group = [r for r in samples if (r['dataset'],r['donor_id']) == (patient['dataset'],patient['donor_id'])]
    assert (sum(int(r['n_reference_TPEX']) for r in group),sum(int(r['n_CD8']) for r in group)) == patient_expected[patient['unit_key']]
    assert patient['donor_level_inference_eligible'] == 'FALSE'
assert len({(r['dataset'],r['sample']) for r in cells}) == 5
assert Counter(r['patient_key'] for r in cells) == {'GSE198750::patient1':1,'GSE198750::patient2':1,'GSE198750::patient3':3,'GSE317680::P4':1}
qc = read('QC.csv')
assert len(qc)==101 and all(r['status']=='PASS' for r in qc)

record = {
    'task':'HUMAN-REFERENCE6-DESCRIBE-01',
    'controller_verdict':'PASS WITH EXPLORATORY / SOURCE / COVERAGE LIMITATIONS — CLOSED',
    'verified_at_utc':datetime.now(timezone.utc).isoformat(),
    'output_manifest_sha256':manifest_hash,'output_hashes_verified':23,
    'task_sha256':sha(ROOT/'reports/tasks/HUMAN-REFERENCE6-DESCRIBE-01_executor_task_v1.md'),
    'inputs_pre_post_records_verified_now':len(prepost),
    'source_equality':source_equality,
    'cells':6,'unique_samples_with_reference_label':5,'namespaced_patient_keys':4,
    'patient_reference_n_cd8_N':patient_expected,
    'ADT_unknown_no_authorized_route':6,
    'identity':'NOT_UPGRADED / REFERENCE_DEPENDENT_WORKING_LABEL_ONLY',
    'scientific_interpretation':'Different activation/memory and cycling backgrounds remain; no consistent six-cell target identity or independent protein confirmation established.',
    'limitations':[
        'Reference support is not a calibrated identity probability; TIL versus coronary domain and class limitations remain.',
        'Same-RNA counts/programs/pairs/reference output are not independent replications.',
        'Measured zero is not proven biological absence; missing RNA features and unknown ADT routes remain NA.',
        'C12/C13 share one sample denominator; GSE198750 has three source-reviewed patient keys, not five independent replicates.',
        'P4RCAD 1/6 and same-patient P4RCA 0/1 are case-level context, not a disease comparison.',
        'Input pre receipt was persisted after technical recovery, not before the first failed attempt; accepted source hashes and exact value comparisons verify the reused evidence.',
        'Historical AGENTS hash failure is an administrative-scope validation error, not scientific input drift; failure retained.'
    ],
    'boundaries':{'new_scientific_computations':0,'RDS_reads':0,'SSH_or_network':0,'membership_changes':0,'disease_statistics_authorized':False,'Mouse_authorized':False,'new_ID_followup_authorized':False},
    'status_md_unchanged_sha256':sha(ROOT/'STATUS.md'),
    'controller_script_sha256':sha(Path(__file__)),
    'next':'Stop after acceptance. ID gaps are with the advisor; no active follow-up or additional analysis.'
}
with OUT.open('x',encoding='utf-8') as handle:
    json.dump(record,handle,ensure_ascii=False,indent=2)
print(json.dumps({'verdict':record['controller_verdict'],'output_hashes':23,'source_equality':source_equality,'acceptance_record':str(OUT),'sha256':sha(OUT)},ensure_ascii=False))

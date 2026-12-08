"""Metadata-only reconciliation; no expression reads or disease comparisons."""
import csv
import gzip
import hashlib
import json
import re
from collections import Counter, defaultdict
from datetime import datetime, timezone
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
RUN = ROOT / 'results/HUMAN_GSE253903_METADATA_REVIEW_01_v1'
SRC = RUN / 'sources'
TABLE = ROOT / 'results/tables'
PREFIX = 'HUMAN-GSE253903-PATIENT-METADATA-REVIEW-01_'
TASK = 'HUMAN-GSE253903-PATIENT-METADATA-REVIEW-01'
OLD = ROOT / 'results/HUMAN_GSE253903_INPUT_CD8_FEASIBILITY_01_v1/run01/remote'

def digest(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()

def read_csv(p, delimiter=','):
    with p.open(encoding='utf-8-sig', newline='') as f:
        return list(csv.DictReader(f, delimiter=delimiter))

def save_csv(name, rows):
    p = TABLE / (PREFIX + name + '.csv')
    with p.open('x', encoding='utf-8-sig', newline='') as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    return p

def parse_soft(p):
    records = []
    current = None
    with gzip.open(p, 'rt', encoding='utf-8') as f:
        for line in f:
            line = line.rstrip('\n')
            if line.startswith('^'):
                entity, accession = line[1:].split(' = ', 1)
                current = {'entity': entity, 'accession': accession, 'fields': defaultdict(list)}
                records.append(current)
            elif current and line.startswith('!') and ' = ' in line:
                key, val = line[1:].split(' = ', 1)
                current['fields'][key].append(val)
    return records

def main():
    targets = list(TABLE.glob(PREFIX + '*.csv'))
    if targets or (RUN / 'review_summary.json').exists():
        raise SystemExit('Review artifacts exist: do not overwrite.')
    protected = [
        ROOT / 'PROJECT_CURRENT.md', ROOT / 'STATUS.md', ROOT / 'AGENTS.md',
        OLD / 'prepare/sample_design.csv', OLD / 'metadata_env/GSE253903_metadata.json',
        OLD / 'metadata_env/GSE253902_metadata.json', OLD / 'metadata_env/source_receipts.json',
        ROOT / 'results/tables/HUMAN-GSE253903-CD8-ENTRY-STATE-01_entry_reviewed_v1_freeze.json',
        ROOT / 'results/tables/HUMAN-GSE253903-CD8-ENTRY-STATE-01_entry_by_source_reviewed_v1.csv',
        ROOT / 'results/tables/HUMAN-GSE253903-CD8-ENTRY-STATE-01_PhaseB_reviewed_v1_freeze.json',
        ROOT / 'results/tables/HUMAN-GSE253903-CD8-ENTRY-STATE-01_PhaseCD_reviewed_exploratory_v1_freeze.json',
        ROOT / 'results/tables/HUMAN-GSE253903-CD8-ENTRY-STATE-01_PhaseCD_sample_metadata_disease_preparation.csv',
        ROOT / 'reports/tasks/HUMAN-GSE253903-CD8-ENTRY-STATE-01_PhaseCD_method_lock_v1.md',
    ]
    before = {str(p.relative_to(ROOT)): digest(p) for p in protected}
    checks = []
    def check(name, ok, detail):
        checks.append({'check': name, 'status': 'PASS' if ok else 'FAIL', 'detail': detail})
        if not ok:
            raise RuntimeError(f'{name}: {detail}')

    rec = parse_soft(SRC / 'GSE253903_family.soft.gz')
    series = next(r for r in rec if r['entity'] == 'SERIES')
    samples = [r for r in rec if r['entity'] == 'SAMPLE']
    design = series['fields']['Series_overall_design'][0]
    check('specific_series_design', '12 subjects (6 symptomatic)' in design, design)
    local = {r['gsm']: r for r in read_csv(OLD / 'prepare/sample_design.csv')}
    coverage = {r['gsm']: r for r in read_csv(ROOT / 'results/tables/HUMAN-GSE253903-CD8-ENTRY-STATE-01_entry_by_source_reviewed_v1.csv')}
    sample_keys = {r['accession'] for r in samples}
    check('GSM_unique_and_exact', len(samples) == len(sample_keys) == 12 and sample_keys == set(local) == set(coverage), '12/12 keys; zero loss and zero gain')
    old_receipts = json.loads((OLD / 'metadata_env/source_receipts.json').read_text())
    historic_hash = next(r['sha256'] for r in old_receipts if r.get('file') == 'GSE253903_family.soft.gz')
    check('fresh_GEO_matches_prior_source', digest(SRC / 'GSE253903_family.soft.gz') == historic_hash, historic_hash)
    runs = read_csv(SRC / 'SRP485269_run_report.tsv', '\t')
    check('ENA_run_unique', len(runs) == len({r['run_accession'] for r in runs}) == 27, '27 unique sequencing runs')
    check('ENA_libraries_match_GSM', {r['library_name'] for r in runs} == sample_keys, '12 distinct libraries, exact GSM names')
    check('ENA_experiments_and_samples_unique', len({r['experiment_accession'] for r in runs}) == len({r['sample_accession'] for r in runs}) == 12, '12 SRX and 12 BioSample identifiers; not 27 biological units')
    by_gsm = defaultdict(list)
    for r in runs:
        by_gsm[r['library_name']].append(r)
    out = []
    for s in sorted(samples, key=lambda x: x['accession']):
        gsm, f = s['accession'], s['fields']
        attrs = dict(v.split(': ', 1) for v in f['Sample_characteristics_ch1'])
        title = f['Sample_title'][0].split(',')[0]
        loc = local[gsm]
        check(gsm + '_metadata_consistency', all([
            title == loc['author_sample'], attrs['symptom presence'] == loc['symptom'],
            attrs['age'] == loc['age'], attrs['Sex'] == loc['sex'],
            attrs['tissue'] == 'Carotid artery', f['Sample_organism_ch1'] == ['Homo sapiens'],
        ]), 'Public title, symptom, age, sex, tissue and species agree with frozen input')
        relations = ' '.join(f['Sample_relation'])
        samn = re.search(r'SAMN\d+', relations).group()
        srx = re.search(r'SRX\d+', relations).group()
        rr = by_gsm[gsm]
        check(gsm + '_ENA_join', {r['sample_accession'] for r in rr} == {samn} and {r['experiment_accession'] for r in rr} == {srx}, 'All runs join to the same GEO BioSample and experiment')
        # GEO SOFT numbers these keys (_1/_2/_3); support both indexed and bare forms.
        supplementary = [u for k, values in f.items() if k.startswith('Sample_supplementary_file') for u in values]
        check(gsm + '_processed_matrix', len([u for u in supplementary if '_matrix.mtx.gz' in u]) == 1, 'One submitted processed matrix per GSM, reused without count duplication')
        out.append({
            'gsm': gsm, 'author_sample_id': title, 'file_prefix': loc['file_prefix'],
            'patient_unit_id': 'GSE253903::' + title,
            'patient_unit_status': 'ACCEPTED_STUDY_DECLARED_INDIVIDUAL_SUBJECT',
            'assignment_basis': 'GEO_specific_12_subject_design_plus_12_unique_titles_BioSamples_libraries_and_paper_individual_subject_analysis',
            'clinical_patient_id': 'NA_NOT_PUBLICLY_LINKED',
            'external_patient_link': 'NOT_ESTABLISHED',
            'pooling_status': 'NO_CROSS_PATIENT_POOL_INDICATED_BY_SUBMITTED_DESIGN',
            'explicit_unpooled_field': 'NOT_REPORTED',
            'technical_unit': srx, 'biosample': samn, 'library_id': gsm,
            'n_sequencing_runs': len(rr),
            'sequencing_runs': ';'.join(sorted(r['run_accession'] for r in rr)),
            'technical_run_relation': 'SAME_EXPERIMENT_LIBRARY_NOT_INDEPENDENT_SUBJECTS',
            'lane_or_resequencing_subtype': 'NA_NOT_RESOLVED',
            'separate_tissue_or_library_replicate': 'NOT_INDICATED_WITHIN_GSE253903',
            'symptom': attrs['symptom presence'],
            'symptom_definition': 'Stroke_or_TIA_within_6_months_before_surgery' if attrs['symptom presence'] == 'Symptomatic' else 'No_history_of_ischemic_events',
            'condition_comparison': 'SYMPTOMATIC_VS_ASYMPTOMATIC_CAROTID_PLAQUE_NOT_DISEASE_VS_HEALTHY',
            'age_years': attrs['age'], 'sex': attrs['Sex'], 'race_raw': attrs['race'],
            'processing_date': 'NA', 'event_subtype': 'NA', 'event_date': 'NA', 'ipsilateral_event': 'NA_NOT_VERIFIED',
            'medication': 'NA', 'stenosis_degree': 'NA',
            'n_core': int(coverage[gsm]['core']), 'n_extended': int(coverage[gsm]['extended']),
            'n_boundary': int(coverage[gsm]['boundary']),
            'patient_level_comparison_eligibility': 'ELIGIBLE_EXPLORATORY_WITH_RESTRICTIONS',
            'analysis_execution_authorized_this_turn': False,
            'pseudobulk_execution_authorized_this_turn': False,
            'geo_source': 'https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=' + gsm,
            'ena_source': 'https://www.ebi.ac.uk/ena/browser/view/' + srx,
        })
    check('patient_surrogate_unique', len({r['patient_unit_id'] for r in out}) == 12, 'Within-study surrogate only; no fabricated hospital ID')
    check('symptom_balance', Counter(r['symptom'] for r in out) == {'Symptomatic': 6, 'Asymptomatic': 6}, '6+6 plaque subjects')
    check('entry_counts_preserved', (sum(r['n_core'] for r in out), sum(r['n_extended'] for r in out), sum(r['n_boundary'] for r in out)) == (2698,4088,617), '2698/4088/617 from frozen sidecar; no expression read')
    cite = json.loads((OLD / 'metadata_env/GSE253902_metadata.json').read_text())
    cite_samples = [r for r in cite if r['entity'] == 'SAMPLE']
    cite_titles = {r['fields']['Sample_title'][0].split(',')[0] for r in cite_samples}
    check('separate_CITE_cohort', len(cite_samples) == 12 and len(cite_titles) == 6 and not cite_titles.intersection(r['author_sample_id'] for r in out), 'GSE253902 has 6 GEX/ADT subject pairs, not 12 new independent patients; no title overlap with this 12-subject scRNA cohort')
    integrity = []
    for p in protected:
        rel = str(p.relative_to(ROOT))
        after = digest(p)
        check('protected_unchanged_' + p.name, before[rel] == after, rel)
        integrity.append({'path': rel, 'sha256_before': before[rel], 'sha256_after': after, 'unchanged': before[rel] == after})
    artifacts = [save_csv('patient_mapping_reviewed_v1', out), save_csv('technical_runs_audit', runs), save_csv('protected_input_integrity', integrity), save_csv('qc_checks', checks)]
    summary = {
        'task_id': TASK, 'completed_utc': datetime.now(timezone.utc).isoformat(),
        'verdict': 'PASS_WITH_RESTRICTIONS',
        'scope': 'METADATA_ELIGIBILITY_NOT_DISEASE_RESULT_OR_EXECUTION_AUTHORIZATION',
        'n_gsm': 12, 'n_study_declared_patient_units': 12, 'n_BioSamples': 12, 'n_experiments': 12,
        'n_libraries': 12, 'n_runs': 27, 'n_multi_run_libraries': sum(r['n_sequencing_runs'] > 1 for r in out),
        'symptom_counts': dict(Counter(r['symptom'] for r in out)),
        'counts': {'core': 2698, 'extended': 4088, 'boundary': 617},
        'qc_pass': len(checks), 'qc_fail': 0,
        'limitations': [
            'Patient unit is accepted from author-declared design and consistent public sample lineage, not genotype or private clinical ID verification.',
            'Explicit no-pooling field and lane/resequencing subtype are not available.',
            'Supplementary patient table/PDF not retrieved: browser-verification page; EuropePMC XML returned HTTP500 twice. No circumventing or unlimited retry.',
            'Clinical event subtype/date/laterality, medication, collection and processing batch remain NA.',
            'A/B candidate membership is within-GSM relative-quantile-defined; no universal Tpex abundance inference.',
        ],
        'executed_expression_analysis': False, 'executed_disease_comparison': False,
        'modified_RDS': False, 'modified_STATE_OR_MEMBERSHIP': False, 'updated_PROJECT_CURRENT_or_STATUS': False,
        'outputs': [{'path':str(p.relative_to(ROOT)), 'bytes':p.stat().st_size, 'sha256':digest(p)} for p in artifacts],
    }
    (RUN / 'review_summary.json').write_text(json.dumps(summary, indent=2), encoding='utf-8')
    log = ROOT / ('logs/' + TASK + '.log')
    with log.open('x', encoding='utf-8') as f:
        f.write(json.dumps(summary, indent=2))
    print(json.dumps(summary, indent=2))

if __name__ == '__main__':
    main()

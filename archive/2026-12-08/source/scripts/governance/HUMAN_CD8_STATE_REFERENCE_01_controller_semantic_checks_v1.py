"""Independent join/denominator verification; no RDS, new score, or scientific rerun."""
from pathlib import Path
import json, datetime
import pandas as pd
import numpy as np

ROOT = Path(__file__).resolve().parents[2]
RUN = ROOT / 'results/HUMAN_CD8_STATE_REFERENCE_01_v1/run01'
T = RUN / 'tables'
PARENT = ROOT / 'results/HUMAN_TPEX_CLUSTER_REVIEW_01_v1/run01'
OLD = PARENT / 'resume01'
IR = PARENT / 'm1_ir1'
B = RUN / 'logs/transport03/snapshot/body'
checks = []

def read(p):
    return pd.read_csv(p, float_precision='round_trip')

def ck(name, ok, detail=None):
    checks.append(dict(check=name, passed=bool(ok), detail=detail))

def same(a, b):
    if pd.isna(a) and pd.isna(b):
        return True
    if isinstance(a, (int, float, np.number)) and isinstance(b, (int, float, np.number)):
        return bool(np.isclose(a, b, rtol=1e-10, atol=1e-12, equal_nan=True))
    return a == b

a = read(T / 'cluster_literature_evidence_v2.csv')
summary = read(T / 'cluster_state_summary.csv')
can = read(IR / 'summaries/canonical_cluster_summary.csv').set_index(['cluster', 'gene', 'layer'])
pairs = read(IR / 'pairs/same_cell_pair_descriptions.csv').set_index(['cluster', 'gene_a', 'gene_b'])
program = read(OLD / 'tables/existing_program_cluster_distributions.csv').set_index(['cluster', 'feature'])
units = read(OLD / 'tables/existing_program_unit_distributions.csv')
source = read(OLD / 'tables/source_concentration.csv').set_index('cluster')
anchor = read(OLD / 'tables/descriptive_anchor.csv')
hist = read(OLD / 'tables/historical_positive_HVG_markers.csv').set_index(['cluster', 'gene'])
ck('44_unique_cluster_explanations', len(a) == 44 and not a.duplicated(['cluster', 'explanation']).any() and a.groupby('cluster').size().eq(4).all())
ck('11_frozen_cluster_sizes', set(summary.cluster) == set(range(11)) and summary.n.sum() == 16323 and all(summary.set_index('cluster').n == anchor.groupby('cluster').size()))
errors = {k: [] for k in ['canonical', 'pair', 'program', 'unit', 'source', 'history', 'labels', 'boundary', 'all8pairs']}
for _, r in a.iterrows():
    cl = int(r.cluster)
    for x in json.loads(r.canonical_quantitative):
        c = can.loc[(cl, x['gene'], 'counts')]
        d = can.loc[(cl, x['gene'], 'data')]
        expected = dict(n_detected=c.n_detected, n_measured=c.n_measured, fraction=c.detection_fraction, counts_mean=c['mean'], data_mean=d['mean'])
        if not all(same(x[k], v) for k, v in expected.items()):
            errors['canonical'].append([cl, r.explanation, x['gene']])
    ga, gb = r.pair.split('+')
    p = pairs.loc[(cl, ga, gb)]
    if not (r.pair_both == p.n_both_detected and r.pair_denominator == p.n_pair_measured and r.pair_n_total == p.n_total):
        errors['pair'].append([cl, r.explanation])
    for x in json.loads(r.programs):
        p = program.loc[(cl, 'score_' + x['program'])]
        if not all(same(x[k], p[v]) for k, v in [('median', 'median'), ('q25', 'q25'), ('q75', 'q75'), ('n', 'n_measured'), ('scale', 'scale')]):
            errors['program'].append([cl, x['program']])
    for x in json.loads(r.unit_program_context):
        u = units[(units.cluster == cl) & (units.feature == 'score_' + x['program'])]
        if not (x['known_unit_rows'] == len(u) and same(x['median_min'], u['median'].min()) and same(x['median_max'], u['median'].max())):
            errors['unit'].append([cl, x['program']])
    s = source.loc[cl]
    if not all(same(r[k], s[k]) for k in ['largest_dataset', 'largest_dataset_fraction', 'known_units', 'unknown_unit_cells']):
        errors['source'].append(cl)
    for x in json.loads(r.historical_HVG_positive):
        h = hist.loc[(cl, x['gene'])]
        if not all(same(x[k], h[k]) for k in ['avg_log2FC', 'pct.1', 'pct.2']):
            errors['history'].append([cl, x['gene']])
    labels = anchor[anchor.cluster == cl].iloc[0]
    if r.frozen_label != labels.cd8_broad_annotation_reviewed_v1 or r.frozen_state != labels.cd8_state_reviewed_v1:
        errors['labels'].append(cl)
    for g, x in json.loads(r.terminal_cycling_IFN_boundary).items():
        c = can.loc[(cl, g, 'counts')]
        if not all(same(x[k], c[v]) for k, v in [('n_detected', 'n_detected'), ('n_measured', 'n_measured'), ('fraction', 'detection_fraction')]):
            errors['boundary'].append([cl, g])
for _, r in summary.iterrows():
    allpairs = json.loads(r.all_8_technical_pairs)
    if len(allpairs) != 8:
        errors['all8pairs'].append([int(r.cluster), 'row count'])
    for x in allpairs:
        p = pairs.loc[(r.cluster, x['gene_a'], x['gene_b'])]
        if not all(same(x[k], p[k]) for k in ['n_total', 'n_pair_measured', 'n_both_detected', 'joint_detected_fraction']):
            errors['all8pairs'].append([int(r.cluster), x['gene_a'], x['gene_b']])
for k, v in errors.items():
    ck('all_' + k + '_embeddings_reconcile_to_accepted_inputs', not v, v)
old_a = read(T / 'cluster_literature_evidence.csv')
ck('v2_traceability_only_A_revision', all(same(a.loc[i, c], old_a.loc[i, c]) for i in old_a.index for c in old_a.columns), '8 float serializations differ by about 1e-16; exact JSON evidence and other columns unchanged; numerical tolerance 1e-10/1e-12')
ck('A_no_independent_validation_claim', a.truly_independent_source.eq('NA_NOT_ESTABLISHED').all() and summary.independent_validation.eq('NA_NOT_ESTABLISHED').all())
ck('unknown_unit_cells_preserved', summary.unknown_unit_cells.sum() == 2611, int(summary.unknown_unit_cells.sum()))

ledger = read(T / 'canonical_vs_hvg_evidence_ledger.csv')
orig_ledger = read(IR / 'tables/feature_test_ledger.csv')
ck('canonical_ledger_full_93x11_and_original_columns', len(ledger) == 1023 and not ledger.duplicated(['cluster','gene']).any() and ledger[orig_ledger.columns].equals(orig_ledger))
absent = ledger[~ledger.feature_present]
ck('missing_project_features_NA_not_reference_rescued', len(absent) == 22 and set(absent.gene) == {'CXCL13', 'TRAV1-2'})

rf = read(B / 'reference_features.csv')
bundle = IR / 'interface_revision02/staging/remote/I1/bundle'
catalog = read(bundle / 'RNA_feature_catalog.csv')
hvg = read(bundle / 'HVG_full_list.csv')
dictionary = read(ROOT / 'results/tables/atlas_CD8_state01_marker_program_dictionary.csv')
assert list(catalog.columns) == ['gene']
sets = {'project_all_features': set(catalog['gene']), 'project_original_HVG': set(hvg['gene']), 'canonical93': set(ledger.gene)}
sets.update({'program:' + k: set(g.marker) for k, g in dictionary.groupby('program')})
coverage_errors = []
for _, r in read(T / 'reference_feature_coverage_v2.csv').iterrows():
    features = set(rf.loc[rf.assay == r.reference_assay, 'feature'])
    q = sets[r.feature_set]
    missing = set() if pd.isna(r['missing']) else set(r['missing'].split(';'))
    if not (r.requested_n == len(q) and r.present_n == len(q & features) and same(r.coverage, len(q & features)/len(q)) and missing == q - features):
        coverage_errors.append([r.reference_assay, r.feature_set])
ck('all_45_feature_coverage_rows_exact_name_only', not coverage_errors, coverage_errors)
reverse_errors = []
for _, r in read(T / 'reference_space_coverage.csv').iterrows():
    f = set(rf.loc[rf.assay == r.reference_assay, 'feature'])
    q = sets[r.query_list]
    missing = set() if pd.isna(r.missing_in_project) else set(r.missing_in_project.split(';'))
    if not (r.reference_n == len(f) and r.exact_shared_n == len(f & q) and missing == f - q):
        reverse_errors.append([r.reference_assay, r.query_list])
ck('reference_space_denominators', not reverse_errors, reverse_errors)

md = pd.read_csv(B / 'reference_public_metadata.csv', keep_default_na=False)
label_counts = read(T / 'reference_label_counts.csv').set_index('functional.cluster')['n']
ck('labels_aggregate_from_actual_metadata', label_counts.sort_index().equals(md.groupby('functional.cluster').size().sort_index()))
cov = pd.read_csv(T / 'reference_label_source_coverage.csv', keep_default_na=False)
cov_errors = []
for _, r in cov.iterrows():
    n = ((md['functional.cluster'] == r.label) & (md[r.source_field] == r.source_value)).sum()
    if n != r.n:
        cov_errors.append([r.label, r.source_field, r.source_value])
ck('label_by_source_values_and_NA_denominators', not cov_errors and cov.groupby('source_field').n.sum().eq(10045).all(), cov_errors)
st = pd.read_csv(T / 'reference_source_study_audit.csv', keep_default_na=False)
ck('source_study_units_cells', len(st) == 20 and st.n.sum() == 10045 and st.SampleLabel.is_unique)
resolved = st[st.study_comparison_status == 'NO_DOCUMENTED_OVERLAP']
unresolved = st[st.study_comparison_status == 'UNKNOWN']
ck('partial_study_resolution_preserved', len(resolved) == 17 and resolved.n.sum() == 9175 and len(unresolved) == 3 and unresolved.n.sum() == 870, {'resolved_cells': int(resolved.n.sum()), 'unresolved_cells': int(unresolved.n.sum())})
ov = read(T / 'reference_project_overlap.csv')
ck('no_complete_independence_overclaim', len(ov) == 5 and ov.overall_independence.eq('UNKNOWN').all() and ov.sample_donor_level.eq('UNKNOWN').all())

out = dict(task='HUMAN-CD8-STATE-REFERENCE-01', utc=datetime.datetime.now(datetime.timezone.utc).isoformat(), scope='All new tabular quantitative embeddings independently reconciled to accepted sidecars; bounded source/metadata arithmetic; no new science', checks=checks, failures=[x for x in checks if not x['passed']], verification_implementation_note='Initial checker assumed feature instead of actual gene column, then exact float equality flagged eight 1e-16 serialization differences; source columns inspected, checker corrected only; original v1 failed-check JSON retained. No executor source/output changed.', project_RDS_reads=0, reference_RDS_reads=0, query_mapping=False)
dest = ROOT / 'results/tables/HUMAN-CD8-STATE-REFERENCE-01_controller_semantic_checks_v2.json'
with dest.open('x', encoding='utf-8') as f:
    json.dump(out, f, ensure_ascii=False, indent=2)
print(json.dumps({'checks': len(checks), 'failures': out['failures'], 'file': str(dest)}, ensure_ascii=False))
if out['failures']:
    raise SystemExit(1)

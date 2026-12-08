"""Read-only evidence-package acceptance checks; no retrieval or scientific rerun."""
import csv
import hashlib
import json
from collections import Counter, defaultdict
from pathlib import Path
import re

ROOT = Path(__file__).resolve().parents[2]
RUN = ROOT / 'results/HUMAN_CLINICAL_METADATA_TRACE_01_v1/run01'
OLD = ROOT / 'results/HUMAN_REFERENCE18_DISTRIBUTION_01_v1/run01/delivery01/tables'
checks = []
def check(name, ok, detail=None):
    checks.append(dict(check=name, passed=bool(ok), detail=detail))
def read(path):
    with path.open(encoding='utf-8-sig', newline='') as f:
        return list(csv.DictReader(f))
def sha(path):
    with path.open('rb') as f:
        return hashlib.file_digest(f, 'sha256').hexdigest()
def load(path): return json.loads(path.read_text(encoding='utf-8-sig'))
def key(row): return (row['dataset'], row['sample_id'])

manifest_path = ROOT / 'results/tables/HUMAN-CLINICAL-METADATA-TRACE-01_output_manifest_v1.json'
manifest = load(manifest_path)
artifact_counts = {}
for group in ('files', 'scripts', 'external_dependencies', 'required_outputs'):
    rows = manifest[group]
    artifact_counts[group] = len(rows)
    check(group + '_paths_unique', len({r['path'] for r in rows}) == len(rows))
    for r in rows:
        p = ROOT / r['path']
        check(group + ':' + r['path'], p.is_file() and p.stat().st_size == r['bytes'] and sha(p) == r['sha256'])
auth = load(ROOT / 'results/tables/HUMAN-CLINICAL-METADATA-TRACE-01_authorization_freeze_v1.json')
for r in auth['inputs']:
    p = ROOT / r['path']
    check('frozen:' + r['path'], sha(p) == r['sha256'] and p.stat().st_size == r['bytes'])
integrity = read(RUN / 'tables/input_integrity_pre_post.csv')
for r in integrity:
    p = ROOT / r['path']
    check('pre_post:' + r['path'], r['pre_sha256'] == r['post_sha256'] == sha(p)
          and int(r['pre_bytes']) == int(r['post_bytes']) == p.stat().st_size)
old = read(OLD / 'sample_distribution.csv')
side = read(RUN / 'tables/sample_clinical_sidecar.csv')
overlay = read(RUN / 'tables/sample_distribution_clinical_overlay.csv')
old_by_key = {key(r): r for r in old}
side_by_key = {key(r): r for r in side}
over_by_key = {key(r): r for r in overlay}
check('54_unique_keys_exact', len(old) == len(side) == len(overlay) == 54
      and set(old_by_key) == set(side_by_key) == set(over_by_key)
      and len(side_by_key) == len(over_by_key) == 54)
counts = ('n_CD8', 'n_reference_label18', 'n_frozen_candidate127', 'n_frozen_supporting473')
check('totals_preserved', [sum(int(r[c]) for r in overlay) for c in counts] == [16323, 18, 127, 473])
for k, r in old_by_key.items():
    check('immutable_counts:' + str(k), all(r[c] == over_by_key[k][c] for c in counts))
    s = side_by_key[k]
    check('reviewed_clinical_preserved:' + str(k), s['condition_analysis'] == r['condition_analysis']
          and s['donor_id'] == (r['donor_id'] or 'UNKNOWN'))
check('zero_denominator_NA', sum(int(r['n_CD8']) == 0 for r in overlay) == 5
      and all(r['label_CD8_proportion'] == 'NA' for r in overlay if int(r['n_CD8']) == 0))

# Independent direct parsing of already obtained official GSM text; no network.
gsm_by_sample = defaultdict(dict)
gsm_record_count = 0
text = (RUN / 'sources/S02.payload').read_text(encoding='utf-8-sig')
for block in re.split(r'(?m)^\^SAMPLE = ', text)[1:]:
    accession = block.splitlines()[0].strip()
    title = re.search(r'(?m)^!Sample_title = (.+)$', block)
    if not title:
        continue
    m = re.fullmatch(r'CITE-seq, ([^,]+), (GEX|ADT)', title.group(1).strip())
    if m:
        sample, modality = m.groups()
        check('GSM_unique:' + sample + ':' + modality, modality not in gsm_by_sample[sample])
        gsm_by_sample[sample][modality] = accession
        gsm_record_count += 1
primary = [r for r in side if r['dataset'] == 'GSE314596']
primary_names = {r['sample_id'] for r in primary}
check('GEO_58_records_29_names', gsm_record_count == 58 and len(gsm_by_sample) == 29)
check('26_priority_scope', len(primary) == len(primary_names) == 26)
check('25_official_exact_links', len(primary_names & set(gsm_by_sample)) == 25)
check('unmatched_not_recovered', primary_names - set(gsm_by_sample) == {'sample10'})
check('official_only_not_included', set(gsm_by_sample) - primary_names == {'sample21', 'sample45', 'sample49', 'sample51'})
for r in primary:
    links = gsm_by_sample.get(r['sample_id'])
    check('official_accession:' + r['sample_id'],
          (r['geo_gex_accession'] == links['GEX'] and r['geo_adt_accession'] == links['ADT']) if links
          else r['geo_gex_accession'] == r['geo_adt_accession'] == 'UNRESOLVED')
    check('not_invented_clinical:' + r['sample_id'],
          r['donor_id'] == r['patient_id'] == r['condition_analysis'] == r['treatment'] == 'UNKNOWN')

cp = read(RUN / 'tables/reference18_clinical_provenance.csv')
prior_cp = read(OLD / 'reference18_provenance.csv')
# Source columns survive, with extra clinical fields only; identify actual barcode/C-key names.
barcode_fields = [c for c in prior_cp[0] if 'barcode' in c.lower() or c in ('cell_key', 'cell_id')]
id_fields = [c for c in prior_cp[0] if c.lower() in ('candidate_id', 'c_id', 'reference_id', 'reference_cell_id', 'reference18_id', 'c_label')]
check('provenance_barcode_fields_present', bool(barcode_fields), barcode_fields)
for c in barcode_fields + id_fields:
    check('18_provenance_identity:' + c, len(cp) == 18 and len({r[c] for r in cp}) == 18
          and {r[c] for r in cp} == {r[c] for r in prior_cp})
source_registry = {r['source_id']: r for r in read(RUN / 'tables/source_registry.csv')}
ev = read(RUN / 'tables/clinical_field_evidence.csv')
check('all_evidence_sample_keys', {r['sample_key'] for r in ev} == {r['sample_key'] for r in side})
check('evidence_sources_resolve', all(all(s in source_registry for s in r['source_id'].split(';')) for r in ev))
check('new_confirmed_source_is_only_GEO_link', all(r['field_name'] in ('geo_gex_accession', 'geo_adt_accession')
      for r in ev if r['evidence_grade'] in ('CONFIRMED_EXPLICIT', 'CONFIRMED_EXACT_LINK') and r['source_id'].startswith('S')))
check('unavailable_S04_not_evidence', source_registry['S04']['scientific_payload_valid'].lower() == 'false'
      and not any(r['evidence_grade'] in ('CONFIRMED_EXPLICIT', 'CONFIRMED_EXACT_LINK') and 'S04' in r['source_id'].split(';') for r in ev))

grouping = read(RUN / 'tables/clinical_grouping_descriptive.csv')
source_map = {r['source_unit_key']: r for r in old}
view_keys = defaultdict(list)
for r in grouping:
    kk = r['source_sample_keys'].split(';')
    view_keys[r['view']].extend(kk)
    check('group_count:' + r['view'] + ':' + r['group_key'], len(kk) == int(r['n_samples'])
          and all(sum(int(source_map[k][c]) for k in kk) == int(r[c]) for c in counts))
for v, kk in view_keys.items():
    check('within_view_disjoint:' + v, len(kk) == len(set(kk)))
    rows = [r for r in grouping if r['view'] == v]
    check('view_totals:' + v, all(int(r['view_covered_CD8']) == sum(int(source_map[k]['n_CD8']) for k in kk)
          and int(r['view_covered_labels']) == sum(int(source_map[k]['n_reference_label18']) for k in kk) for r in rows))
feas = read(RUN / 'tables/comparison_feasibility.csv')
check('9_routes_no_new_permission', len(feas) == 9 and all(all(r[c].lower() == 'false' for c in
      ('disease_test_authorized', 'pseudobulk_authorized', 'target_identity_upgraded')) for r in feas))
qc = read(RUN / 'tables/qc_checks.csv')
check('executor_QC_no_fail', all(r['status'] == 'PASS' for r in qc))
exit_receipt = load(RUN / 'logs/actual_assembly_exit.json')
check('actual_exit_zero', exit_receipt.get('exit_code') == 0, exit_receipt)
stop = load(RUN / 'logs/NETWORK_STOP.json')
check('network_stop_retained', stop.get('attempts') == 2 and stop.get('further_network_attempts_authorized') is False)
result = dict(task='HUMAN-CLINICAL-METADATA-TRACE-01',check_scope='existing package/source text only; no downloads/RDS/reanalysis',
              status='PASS' if all(r['passed'] for r in checks) else 'RETURN',checks=checks,
              artifact_counts=artifact_counts,executor_qc_count=len(qc),input_post_count=len(integrity),
              table_rows={p.name:len(read(p)) for p in sorted((RUN/'tables').glob('*.csv'))},
              final_manifest_sha256=sha(manifest_path),limitations=['Web-tool first/last attempt timestamps not exposed in two access rows; no invented times.',
              'No new confirmed patient/condition/treatment links. Study context is not sample-specific clinical coding.'])
output = ROOT / 'results/HUMAN_CLINICAL_METADATA_TRACE_01_v1/controller_review_v1/controller_check_v1.json'
output.parent.mkdir(parents=True,exist_ok=True)
with output.open('x',encoding='utf-8') as f: json.dump(result,f,ensure_ascii=False,indent=2)
print(json.dumps({k:v for k,v in result.items() if k!='checks'},ensure_ascii=False))
print(json.dumps([r for r in checks if not r['passed']],ensure_ascii=False))
raise SystemExit(0 if result['status']=='PASS' else 1)

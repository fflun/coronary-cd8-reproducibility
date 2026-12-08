"""Read-only reproduction check of blinded lineage materials, not annotation.

Only the 27 frozen lineage arrays are numerically decoded from old panels.
No reviewer decisions, HLA values, clinical statistics, or classifiers are read
or run. The only artifact written is a new exclusive-create audit receipt.
"""
from pathlib import Path
from collections import Counter, defaultdict
import csv
import datetime
import hashlib
import json
import math
import re
import sys

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / 'results/HUMAN_GSE260657_MINIMAL_CD8_COVERAGE_PREFLIGHT_01_v1'
OUT = ROOT / 'results/HUMAN_GSE260657_SMARTSEQ2_LINEAGE_ENTRY_REVISION_01_v1'
MATERIALS = OUT / 'review_materials'
RECEIPT = OUT / 'review/material_arithmetic_audit.json'
PRODUCER = ROOT / 'scripts/governance/gse260657_smartseq2_lineage_review01.py'
DESIGN = ROOT / 'reports/tasks/HUMAN-GSE260657-SMARTSEQ2-LINEAGE-ENTRY-REVISION-01_design_v1.md'
GROUPS = {
    'T': ['CD3D', 'CD3E', 'CD3G', 'TRAC', 'TRBC1', 'TRBC2'],
    'CD8_CD4': ['CD8A', 'CD8B', 'CD4'],
    'GD': ['TRDC', 'TRGC1', 'TRGC2'],
    'NK': ['NKG7', 'KLRD1', 'FCGR3A', 'TYROBP'],
    'MYELOID': ['LST1', 'LYZ', 'CD68', 'S100A8', 'S100A9'],
    'B': ['MS4A1', 'CD79A'], 'EC': ['PECAM1', 'VWF'],
    'MURAL': ['ACTA2', 'RGS5'],
}
GENES = [gene for genes in GROUPS.values() for gene in genes]
CHECKS = Counter()


def check(category, condition):
    if not condition:
        raise AssertionError('Material reproduction failed: ' + category)
    CHECKS[category] += 1


def read_json(path):
    return json.loads(Path(path).read_text(encoding='utf-8-sig'))


def record(path):
    path = Path(path)
    digest = hashlib.sha256()
    with path.open('rb') as stream:
        for chunk in iter(lambda: stream.read(1048576), b''):
            digest.update(chunk)
    return {'path': path.relative_to(ROOT).as_posix(),
            'bytes': path.stat().st_size, 'sha256': digest.hexdigest()}


def raw_members(text):
    """Index object values lexically without converting their numeric payload."""
    decoder = json.JSONDecoder()
    pos = 0
    size = len(text)

    def whitespace(index):
        while index < size and text[index].isspace():
            index += 1
        return index

    pos = whitespace(pos)
    if text[pos] != '{':
        raise ValueError('Expected JSON object')
    pos += 1
    result = {}
    while True:
        pos = whitespace(pos)
        if text[pos] == '}':
            if whitespace(pos + 1) != size:
                raise ValueError('Trailing JSON payload')
            return result
        key, pos = decoder.raw_decode(text, pos)
        if not isinstance(key, str) or key in result:
            raise ValueError('Invalid or repeated JSON member')
        pos = whitespace(pos)
        if text[pos] != ':':
            raise ValueError('Expected member separator')
        start = whitespace(pos + 1)
        pos = start
        depth = 0
        quoted = False
        while pos < size:
            char = text[pos]
            if quoted:
                if char == '\\':
                    pos += 2
                    continue
                if char == '"':
                    quoted = False
            elif char == '"':
                quoted = True
            elif char in '[{':
                depth += 1
            elif char in ']}':
                if depth == 0:
                    break
                depth -= 1
            elif char == ',' and depth == 0:
                break
            pos += 1
        result[key] = text[start:pos].strip()
        pos = whitespace(pos)
        if text[pos] == ',':
            pos += 1
        elif text[pos] != '}':
            raise ValueError('Invalid object delimiter')


def lineage_panel(path):
    members = raw_members(path.read_text(encoding='utf-8-sig'))
    row_spans = raw_members(members['gene_rows'])
    identifiers = json.loads(members['numeric_genes'])
    check('old_panel_42_identifiers', len(identifiers) == 42)
    check('old_panel_no_hla_identifier', not any(g.startswith('HLA') for g in identifiers))
    check('lineage_rows_present', set(GENES) <= set(row_spans))
    # Other arrays remain uninterpreted strings, never passed to a number parser.
    rows = {gene: json.loads(row_spans[gene]) for gene in GENES}
    return json.loads(members['gsm']), json.loads(members['cells']), rows


def independent_rank(values, value):
    if value is None:
        return None
    below = sum(item < value for item in values)
    ties = sum(item == value for item in values)
    return (below + 0.5 * ties) * 100.0 / len(values)


def independent_quantile(values, fraction):
    if not values:
        return None
    index = (len(values) - 1) * fraction
    low = math.floor(index)
    high = math.ceil(index)
    return values[low] * (high - index) + values[high] * (index - low) if low != high else values[low]


def numeric_equal(actual, expected):
    if expected is None:
        return actual is None
    return isinstance(actual, (int, float)) and math.isclose(actual, expected, rel_tol=1e-12, abs_tol=1e-12)


def run():
    check('receipt_not_preexisting', not RECEIPT.exists())
    check('frozen_27_unique_genes', len(GENES) == len(set(GENES)) == 27)
    # Synthetic lexer and rank checks do not access research data.
    fixture = raw_members('{"unused":[123.4,{"quoted":"a,}\\\"b"}],"needed":[0,null,7]}')
    check('synthetic_selective_json', json.loads(fixture['needed']) == [0, None, 7])
    check('synthetic_rank_ties', independent_rank([0, 0, 10, 100], 0) == 25)
    check('synthetic_missing_preserved', independent_rank([], None) is None)

    freeze = read_json(OUT / 'execution_freeze.json')
    amendment = read_json(OUT / 'implementation_receipt_v1a.json')
    protected = read_json(OUT / 'protected_before.json')
    derived = read_json(OUT / 'review_materials_manifest.json')
    old_manifest = {row['path']: row for row in read_json(BASE / 'output_manifest.json')}
    check('current_producer_matches_v1a', record(PRODUCER) == amendment['script'])
    check('previous_producer_chain', amendment['previous_script'] == freeze['script'])
    check('design_matches_original_freeze', record(DESIGN) == freeze['design'])
    check('amendment_no_rules_or_regeneration', amendment['scientific_rules_changed'] is False and amendment['evidence_regenerated'] is False)
    for row in protected:
        check('protected_input_hash_pre', record(ROOT / row['path']) == row)
    for row in derived:
        check('derived_material_hash_pre', record(ROOT / row['path']) == row)
    expected_derived = {record(OUT / 'private_join_do_not_review.json')['path']}
    expected_derived.update(record(path)['path'] for path in MATERIALS.rglob('*') if path.is_file())
    check('exact_material_manifest_scope', len(derived) == len(expected_derived) and {row['path'] for row in derived} == expected_derived)
    provenance_before = [record(PRODUCER), record(DESIGN), record(OUT / 'implementation_receipt_v1a.json'),
                         record(OUT / 'execution_freeze.json'), record(OUT / 'protected_before.json'),
                         record(OUT / 'review_materials_manifest.json')]

    old_targets = []
    values_by_key = {}
    distributions = defaultdict(lambda: {gene: [] for gene in GENES})
    plate_sources = defaultdict(set)
    source_records = []
    for panel_path in sorted((BASE / 'panel_values').glob('*.json')):
        calls_path = BASE / 'cell_calls' / panel_path.name
        for path in [panel_path, calls_path]:
            rec = record(path)
            check('source_matches_old_manifest', old_manifest[rec['path']] == rec)
            check('source_in_protected_set', rec in protected)
            source_records.append(rec)
        gsm, cells, rows = lineage_panel(panel_path)
        calls = read_json(calls_path)
        check('panel_calls_ordered_keys', cells == [call['cell'] for call in calls])
        check('panel_calls_gsm_identity', all(call['gsm'] == gsm for call in calls))
        for gene in GENES:
            check('panel_vector_length', len(rows[gene]) == len(cells))
        for index, call in enumerate(calls):
            key = (call['gsm'], call['cell'])
            check('source_key_unique', key not in values_by_key)
            values = {gene: rows[gene][index] for gene in GENES}
            values_by_key[key] = values
            plate_sources[call['plate']].add(gsm)
            for gene, value in values.items():
                check('source_lineage_value_valid', value is None or (isinstance(value, (int, float)) and math.isfinite(value) and value >= 0))
                if value is not None:
                    distributions[call['plate']][gene].append(value)
            if call['CD8B_support'] is True or call['CD8A_only_support'] is True:
                old_targets.append(dict(call))
    check('background_exact_7690_keys', len(values_by_key) == 7690)
    check('plate_not_mixed_across_sources', all(len(sources) == 1 for sources in plate_sources.values()))
    old_targets.sort(key=lambda row: (row['plate'], row['well'], row['gsm'], row['cell']))
    check('target_exact_456_keys', len(old_targets) == 456)
    for index, call in enumerate(old_targets, 1):
        call['review_id'] = f'R{index:04d}'
    private_join = read_json(OUT / 'private_join_do_not_review.json')
    check('private_join_all_original_fields_exact', private_join == old_targets)
    for call, copied in zip(old_targets, private_join):
        check('old_state_copied_exactly', copied['state_screen'] == call['state_screen'])
    for plate in distributions.values():
        for series in plate.values():
            series.sort()

    cards = read_json(MATERIALS / 'cards.json')
    check('cards_exact_456_ordered_ids', [card['review_id'] for card in cards] == [call['review_id'] for call in old_targets])
    top_keys = {'review_id', 'cell', 'plate', 'well', 'route', 'old_boundary_flags', 'genes'}
    gene_keys = {'reads', 'log1p', 'same_plate_midrank_percentile'}
    independently_derived = {}
    for call, card in zip(old_targets, cards):
        check('card_exact_blinded_schema', set(card) == top_keys)
        check('card_exact_lineage_allowlist_order', list(card['genes']) == GENES)
        check('card_source_identity', all(card[key] == call[key] for key in ['review_id', 'cell', 'plate', 'well']))
        route = 'CD8B' if call['CD8B_support'] is True else 'CD8A_only'
        check('card_old_route', card['route'] == route)
        check('card_old_flags', card['old_boundary_flags'] == call['boundary_flags'])
        independent = {}
        for gene in GENES:
            evidence = card['genes'][gene]
            value = values_by_key[(call['gsm'], call['cell'])][gene]
            rank = independent_rank(distributions[call['plate']][gene], value)
            check('card_gene_field_schema', set(evidence) == gene_keys)
            check('card_raw_value_exact', evidence['reads'] == value)
            check('card_log1p_correct', numeric_equal(evidence['log1p'], None if value is None else math.log1p(value)))
            check('card_rank_direct_count_correct', numeric_equal(evidence['same_plate_midrank_percentile'], rank))
            independent[gene] = (value, rank)
        independently_derived[call['review_id']] = independent

    target_plates = sorted({call['plate'] for call in old_targets})
    check('exact_plate_markdown_files', {path.name for path in MATERIALS.glob('plate_*.md')} == {f'plate_{plate}.md' for plate in target_plates})
    check('exact_distribution_files', {path.name for path in MATERIALS.glob('plate_*_distributions.json')} == {f'plate_{plate}_distributions.json' for plate in target_plates})
    expected_context = {}
    for plate in target_plates:
        saved_distribution = read_json(MATERIALS / f'plate_{plate}_distributions.json')
        check('plate_distributions_exact', saved_distribution == distributions[plate])
        calls = [call for call in old_targets if call['plate'] == plate]
        lines = (MATERIALS / f'plate_{plate}.md').read_text(encoding='utf-8-sig').splitlines()
        headers = [line for line in lines if line.startswith('### ')]
        check('markdown_card_headers_exact', headers == [f"### {call['review_id']} | {call['cell']} | {'CD8B' if call['CD8B_support'] else 'CD8A_only'} | old flags=" + ','.join(key for key, value in call['boundary_flags'].items() if value is True) for call in calls])
        check('markdown_no_clinical_or_state_labels', not re.search(r'(?i)\b(symptom|patient|MEMORY_ONLY|CYTOTOXIC_ONLY|STATE_UNRESOLVED|MIXED|HLA-[A-Z0-9]+)\b', '\n'.join(lines)))
        evidence_lines = [line for line in lines if any(line.startswith(group + ': ') for group in GROUPS)]
        expected_lines = []
        for call in calls:
            for group, genes in GROUPS.items():
                tokens = []
                for gene in genes:
                    value, rank = independently_derived[call['review_id']][gene]
                    tokens.append(f'{gene}=NA' if value is None else f'{gene}={value:g}({rank:.0f})')
                expected_lines.append(group + ': ' + ' '.join(tokens))
        check('markdown_all_evidence_tokens_exact', evidence_lines == expected_lines)
        for gene in GENES:
            series = distributions[plate][gene]
            positive = [value for value in series if value > 0]
            expected_context[(plate, gene)] = {
                'n': len(series), 'n_positive': len(positive),
                'p50': independent_quantile(series, .5), 'p90': independent_quantile(series, .9),
                'positive_p25': independent_quantile(positive, .25),
                'positive_p50': independent_quantile(positive, .5),
                'positive_p90': independent_quantile(positive, .9),
                'max': max(series) if series else None,
            }
    with (MATERIALS / 'same_gene_plate_context.csv').open(encoding='utf-8-sig', newline='') as stream:
        context_rows = list(csv.DictReader(stream))
    check('context_exact_unique_keys', len(context_rows) == len(expected_context) and {(row['plate'], row['gene']) for row in context_rows} == set(expected_context))
    for row in context_rows:
        check('context_blinded_schema', set(row) == {'plate', 'gene'} | set(expected_context[(row['plate'], row['gene'])]))
        for field, expected in expected_context[(row['plate'], row['gene'])].items():
            actual = None if row[field] == '' else float(row[field])
            check('context_quantile_correct', numeric_equal(actual, expected))
    index = read_json(MATERIALS / 'index.json')
    check('index_exact_gene_order', index['genes'] == GENES)
    check('index_exact_target_size', index['cells'] == 456)
    check('index_exact_plate_files', index['plate_files'] == [f'plate_{plate}.md' for plate in target_plates])

    for row in protected:
        check('protected_input_hash_post', record(ROOT / row['path']) == row)
    for row in derived:
        check('derived_material_hash_post', record(ROOT / row['path']) == row)
    for row in provenance_before:
        check('provenance_unchanged_during_audit', record(ROOT / row['path']) == row)
    result = {
        'status': 'READ_ONLY_MATERIAL_ARITHMETIC_PASS',
        'time_utc': datetime.datetime.now(datetime.timezone.utc).isoformat(),
        'scope': 'Evidence material reproducibility only; NOT annotation validation or independent biological validation.',
        'audit_script': record(__file__), 'python': sys.version,
        'producer_script': record(PRODUCER),
        'implementation_receipt': record(OUT / 'implementation_receipt_v1a.json'),
        'material_manifest': record(OUT / 'review_materials_manifest.json'),
        'protected_before_manifest': record(OUT / 'protected_before.json'),
        'lineage_gene_allowlist': GENES, 'old_panel_arrays_decoded_per_source': 27,
        'target_cards': 456, 'gene_evidence_entries': 456 * 27,
        'checks': dict(CHECKS), 'checks_passed': sum(CHECKS.values()),
        'protected_files_verified_pre_post': len(protected),
        'material_files_verified_pre_post': len(derived),
        'old_source_records': source_records,
        'old_states_reclassified': False, 'scientific_labels_assessed': False,
        'reviewer_decisions_read': False, 'hla_expression_read': False,
        'clinical_statistics_run': False, 'automatic_classifier_run': False,
        'finalization_run': False, 'old_or_material_files_written': False,
    }
    RECEIPT.parent.mkdir(parents=True, exist_ok=True)
    with RECEIPT.open('x', encoding='utf-8') as stream:
        json.dump(result, stream, ensure_ascii=False, indent=2)
        stream.write('\n')
    print(json.dumps({'status': result['status'], 'checks_passed': result['checks_passed'],
                      'target_cards': 456, 'gene_evidence_entries': 456 * 27,
                      'receipt': record(RECEIPT)}, ensure_ascii=False))


if __name__ == '__main__':
    run()

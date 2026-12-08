"""Text/receipt checks only; no expression objects, modelling, scoring or network."""
from pathlib import Path
import csv
import hashlib
import json
import re
from datetime import datetime
from zoneinfo import ZoneInfo

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / 'results/HUMAN_CD8_RESULTS_CLARIFICATION_20261002_v1'
PFX = 'HUMAN-CD8-MANUSCRIPT-WRITING-LAYOUT-01_'
ZH = 'HUMAN-CD8-END-TO-END-EVIDENCE-AUDIT-AND-RESULTS-INTEGRATION-01_Results_storyline_'

def read(p):
    return (ROOT / p).read_text(encoding='utf-8-sig')

def rows(p):
    with (ROOT / p).open(encoding='utf-8-sig', newline='') as f:
        return list(csv.DictReader(f))

def sha(p):
    return hashlib.sha256((ROOT / p).read_bytes()).hexdigest()

checks = []
def check(name, result, detail):
    checks.append({'check': name, 'pass': bool(result), 'detail': detail})

snapshot = json.loads(read('results/HUMAN_CD8_RESULTS_CLARIFICATION_20261002_v1/input_snapshot.json'))
integrity = []
for row in snapshot:
    actual = sha(row['path'])
    administrative = row['path'] == 'PROJECT_CURRENT.md'
    integrity.append({**row, 'post_sha256': actual, 'same': actual == row['sha256'], 'administrative_update_allowed': administrative})
    if not administrative:
        check('preserve:' + row['path'], actual == row['sha256'], 'Old drafts, frozen evidence and STATUS stay byte-identical.')
backup = 'results/HUMAN_CD8_RESULTS_CLARIFICATION_20261002_v1/PROJECT_CURRENT.before.md'
check('navigation_backup', sha(backup) == next(r['sha256'] for r in snapshot if r['path'] == 'PROJECT_CURRENT.md'), 'Exact prior navigation retained.')

f = 'results/tables/HUMAN-GSE253903-PATIENT-STATE-FUNCTION-01_'
all_effects = rows(f + 'primary_all_gene_effects_v1.csv')
family = [r for r in all_effects if r['primary_family'] == 'TRUE']
sig = [r for r in family if float(r['FDR']) < .05]
reported = [r for r in family if r['report_flag'] == 'TRUE']
check('transcribed_gene_counts', (len(family), len(sig), len(reported), sum(float(r['logFC']) > 0 for r in sig), sum(float(r['logFC']) > 0 for r in reported)) == (853, 33, 19, 17, 4), 'Counting existing frozen result rows; no DE or FDR recomputation.')
extra = [r for r in sig if r['report_flag'] != 'TRUE']
check('ribosomal_extra', len(extra) == 14 and sum(r['submitted_symbol'].startswith(('RPL', 'RPS')) for r in extra) == 12, 'Existing symbols transcribed, not enrichment.')
check('report_rule_preserved', all((r['report_flag'] == 'TRUE') == (float(r['FDR']) < .05 and abs(float(r['logFC'])) >= .5) for r in family), 'Original report rule unchanged.')

pt = rows('results/tables/HUMAN-GSE253903-PATIENT-SYMPTOM-ASSOCIATION-01_patient_endpoint_table_v2.csv')
libs = rows(f + 'primary_library_design_v1.csv')
by = {(r['patient_unit_id'].split('::')[-1], r['candidate_status']): int(r['n_cells']) for r in libs}
supp = read('reports/HUMAN-CD8-RESULTS-CLARIFICATION-20261002_v1.md')
for r in pt:
    unit = r['author_sample_id']
    a = by.get((unit, 'Candidate'), 0)
    b = by.get((unit, 'Reference'), 'NA')
    expected = f"|{unit}|{r['n_AB']}|{a}|{b}|"
    check('patient_transcription:' + unit, expected in supp, expected)

def sections(text, level='### '):
    parts = re.split(r'(?m)^' + re.escape(level), text)
    return {part.split('\n', 1)[0]: part.split('\n', 1)[1] if '\n' in part else '' for part in parts[1:]}

en1 = read('reports/' + PFX + 'manuscript_v1.md')
en2 = read('reports/' + PFX + 'manuscript_v2.md')
e1, e2 = sections(en1), sections(en2)
changed = {'Three data layers addressed distinct questions', 'Within-patient C1 comparisons identified candidate-associated transcript differences', 'Retained coronary graph semantics', 'Paired pseudobulk differential expression', 'Evidence hierarchy and reproducibility'}
for h in e1:
    if h not in changed:
        check('unchanged_section:' + h, e1[h] == e2[h], 'Unrelated manuscript section unchanged.')

fg1 = read('reports/' + PFX + 'figures_v1.md')
fg2 = read('reports/' + PFX + 'figures_v2.md')
fig1, fig2 = sections(fg1, '## '), sections(fg2, '## ')
for h in fig1:
    if not h.startswith('Fig. 3 |'):
        check('unchanged_figure_legend:' + h, fig1[h] == fig2[h], 'Existing figure panels and unrelated captions unchanged.')
check('image_links_unchanged', re.findall(r'!\[[^\]]*\]\(([^)]+)\)', fg1) == re.findall(r'!\[[^\]]*\]\(([^)]+)\)', fg2), 'No image substitution.')

outputs = [
    'reports/' + PFX + 'manuscript_v2.md',
    'reports/' + PFX + 'figures_v2.md',
    'reports/' + PFX + 'terminology_ledger_v2.md',
    'reports/' + ZH + 'v2.md',
    'reports/HUMAN-CD8-RESULTS-CLARIFICATION-20261002_v1.md',
]
for p in outputs:
    t = read(p)
    for target in re.findall(r'\]\(([^)]+)\)', t):
        if target.startswith(('http:', 'https:', '#')):
            continue
        check('local_link:' + p + ':' + target, ((ROOT / p).parent / target.split('#')[0]).exists(), 'Existing local target.')
    check('text_encoding:' + p, '\ufffd' not in t, 'No Unicode replacement characters.')

check('exact_coronary_arm', '249 cells, including 238 from GSE314596' in en2 and 'rather than the final 127-cell candidate set' in en2, 'Upstream arm not substituted for final exact set.')
check('figure_grey_semantics', 'does not mean all grey points are nonsignificant' in fg2, 'Figure caption distinguishes FDR-only points.')
check('external_module_stays_19', 'fixed 19-gene module' in en2, 'No external module redefinition.')

word_counts = []
for h in ('Three data layers addressed distinct questions', 'Within-patient C1 comparisons identified candidate-associated transcript differences'):
    word_counts.append({'language': 'English', 'section': h, 'measure': 'whitespace_tokens', 'before': len(e1[h].split()), 'after': len(e2[h].split())})
z1, z2 = sections(read('reports/' + ZH + 'v1.md'), '## '), sections(read('reports/' + ZH + 'v2.md'), '## ')
for h in z1:
    if h.startswith(('Results 1', 'Results 3')):
        word_counts.append({'language': 'Chinese', 'section': h, 'measure': 'nonwhitespace_characters', 'before': len(re.sub(r'\s', '', z1[h])), 'after': len(re.sub(r'\s', '', z2[h]))})

result = {
    'scope': 'Text transcription, links and version integrity only; no scientific analysis',
    'checked_at': datetime.now(ZoneInfo('Asia/Hong_Kong')).isoformat(),
    'pass': all(r['pass'] for r in checks),
    'checks': checks,
    'input_integrity': integrity,
    'word_counts': word_counts,
    'output_manifest': [{'path': p, 'bytes': (ROOT / p).stat().st_size, 'sha256': sha(p)} for p in outputs],
}
(OUT / 'text_qa_receipt.json').write_text(json.dumps(result, ensure_ascii=False, indent=2) + '\n', encoding='utf-8')
print(json.dumps({'pass': result['pass'], 'checks': len(checks), 'failures': [r for r in checks if not r['pass']], 'word_counts': word_counts}, ensure_ascii=False))
raise SystemExit(0 if result['pass'] else 1)

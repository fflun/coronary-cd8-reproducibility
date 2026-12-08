"""Read-only OOXML audit; no expression analysis or source modifications."""
from pathlib import Path
import csv, hashlib, json, posixpath, re, sys, zipfile
import xml.etree.ElementTree as ET

ROOT = Path(__file__).resolve().parents[2]
SRC = ROOT / 'results/HUMAN_GSE260657_SUPPLEMENT_DOWNLOAD_RECOVERY_01_v1'
OUT = ROOT / 'results/HUMAN_GSE260657_SUPPLEMENT_CELL_METADATA_CHECK_01_v1'
NS = {'m': 'http://schemas.openxmlformats.org/spreadsheetml/2006/main'}
RID = '{http://schemas.openxmlformats.org/officeDocument/2006/relationships}id'
KEYS = ROOT / 'results/HUMAN_GSE260657_AUTHOR_CELL_LABEL_QC_RECONCILIATION_01_v1/456_author_correspondence_unresolved.csv'
PAT = re.compile(r'101s|plate101|barcode|cell.?id|cell.?type|annotation|quality|\bQC\b|nFeature|nCount|retained|filtered|T[ _-]?cells?|lymphocyte|cluster', re.I)

def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()

protected = [KEYS, ROOT/'PROJECT_CURRENT.md', ROOT/'STATUS.md'] + sorted(SRC.glob('*.xlsx'))
before = {str(p.relative_to(ROOT)): sha(p) for p in protected}
with KEYS.open(encoding='utf-8-sig', newline='') as f:
    records = list(csv.DictReader(f))
ids = {r['cell'] for r in records}
result = {'scope': 'read-only workbook contents and exact source-cell ID correspondence; no analysis', 'source_rows': len(records), 'unique_cell_ids': len(ids), 'workbooks': []}

for p in sorted(SRC.glob('*.xlsx')):
    book = {'file': str(p.relative_to(ROOT)), 'bytes': p.stat().st_size, 'sha256': sha(p), 'sheets': [], 'extra_xml_keyword_hits': []}
    with zipfile.ZipFile(p) as z:
        shared = []
        if 'xl/sharedStrings.xml' in z.namelist():
            tree = ET.fromstring(z.read('xl/sharedStrings.xml'))
            shared = [''.join(t.text or '' for t in si.findall('.//m:t', NS)) for si in tree.findall('m:si', NS)]
        rels = ET.fromstring(z.read('xl/_rels/workbook.xml.rels'))
        targets = {x.attrib['Id']: x.attrib['Target'] for x in rels}
        wb = ET.fromstring(z.read('xl/workbook.xml'))
        for s in wb.findall('m:sheets/m:sheet', NS):
            target = targets[s.attrib[RID]]
            target = target.lstrip('/') if target.startswith('/') else posixpath.normpath('xl/'+target)
            st = ET.fromstring(z.read(target))
            dim = st.find('m:dimension', NS)
            rows, hits, exact, alias = [], [], [], []
            n_cells = 0
            for row in st.findall('m:sheetData/m:row', NS):
                preview = []
                for c in row.findall('m:c', NS):
                    typ = c.attrib.get('t', '')
                    if typ == 'inlineStr':
                        val = ''.join(t.text or '' for t in c.findall('.//m:t', NS))
                    else:
                        v = c.find('m:v', NS)
                        val = '' if v is None else (v.text or '')
                        if typ == 's' and val:
                            val = shared[int(val)]
                    if not val:
                        continue
                    n_cells += 1
                    if len(rows) < 4:
                        preview.append({'cell': c.attrib['r'], 'value': val[:350]})
                    if val in ids:
                        exact.append({'cell': c.attrib['r'], 'source_cell_id': val})
                    if PAT.search(val):
                        hits.append({'cell': c.attrib['r'], 'text': val[:500]})
                    if re.search(r'101s|plate101', val, re.I):
                        alias.append({'cell': c.attrib['r'], 'text': val})
                if preview:
                    rows.append(preview[:14])
            book['sheets'].append({'name': s.attrib['name'], 'visibility': s.attrib.get('state', 'visible'), 'dimension': dim.attrib.get('ref') if dim is not None else None, 'nonempty_cells': n_cells, 'first_rows': rows, 'keyword_hits': hits, 'exact_456_id_matches': exact, 'alias_hits': alias})
        for name in z.namelist():
            if name.endswith('.xml') and ('comments' in name or name == 'xl/workbook.xml'):
                text = z.read(name).decode('utf-8')
                found = sorted(set(m.group(0) for m in re.finditer(r'101snew|101s|plate101new|barcode|final.?QC', text, re.I)))
                if found:
                    book['extra_xml_keyword_hits'].append({'part': name, 'terms': found})
    result['workbooks'].append(book)
after = {str(p.relative_to(ROOT)): sha(p) for p in protected}
result['protected_pre_post'] = [{'file': k, 'sha256_before': v, 'sha256_after': after[k], 'unchanged': v == after[k]} for k,v in before.items()]
OUT.mkdir(exist_ok=True)
audit = OUT/'workbook_structure_and_cell_id_audit.json'
audit.write_text(json.dumps(result, ensure_ascii=False, indent=2), encoding='utf-8')
sys.stdout.reconfigure(encoding='utf-8')
for b in result['workbooks']:
    print('\nWORKBOOK', b['file'], 'SHEETS', len(b['sheets']))
    for s in b['sheets']:
        print(json.dumps({'name': s['name'], 'visibility': s['visibility'], 'dimension': s['dimension'], 'title': s['first_rows'][0] if s['first_rows'] else [], 'exact_matches': len(s['exact_456_id_matches']), 'alias_hits': s['alias_hits']}, ensure_ascii=False))
print('PROTECTED_UNCHANGED', all(x['unchanged'] for x in result['protected_pre_post']))
print('AUDIT', str(audit))

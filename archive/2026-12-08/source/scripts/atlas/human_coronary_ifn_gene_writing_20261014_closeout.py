"""Writing-only file checks and provenance; no scientific calculations."""
from pathlib import Path
import hashlib, json, re, difflib
from datetime import datetime, timezone

root = Path(__file__).resolve().parents[2]
run = root / 'results/HUMAN_CORONARY_IFN_GENE_WRITING_20261014'
expected = {
 'HUMAN-CD8-MANUSCRIPT-WRITING-LAYOUT-01_manuscript_v4d.md': '14A8CBA45A1B0CFFAA4B3C9F0C92F3F955444D0E70019DD1F8CA905A38D24FC6',
 'HUMAN-CORONARY-IFN-GENE-SUPPORT-01_completion_v1.md': 'F000AF3768AA754A0977DD820230A1ABA962741E43534DC302F9FCAEF4C77008',
 'HUMAN-CORONARY-WITHIN-UNIT-PROGRAM-01_completion_v1.md': 'EEC591D87FD073E52C03B8C5EAA782FD44E14BEB768B235B3CCA4316B314B6CE',
 'HUMAN-CORONARY-IFN-DEPTH-SENSITIVITY-01_completion_v1.md': '220C6BB4D25616296CE6E0938F32D85FC1F6DCE5CCEE9A17A9443193E274DA4D',
}
def sha(p): return hashlib.sha256(p.read_bytes()).hexdigest()
for name, h in expected.items():
    assert sha(root / 'reports' / name).upper() == h
old = root / 'reports/HUMAN-CD8-MANUSCRIPT-WRITING-LAYOUT-01_manuscript_v4d.md'
new = root / 'reports/HUMAN-CD8-MANUSCRIPT-WRITING-LAYOUT-01_manuscript_v4e.md'
addendum = root / 'reports/HUMAN-CD8-MANUSCRIPT-WRITING-LAYOUT-01_coronary_addendum_v4e.md'
a, b = old.read_text(encoding='utf-8'), new.read_text(encoding='utf-8')
assert a.split('## Table 3 |')[1].split('**Legend.**')[0] == b.split('## Table 3 |')[1].split('**Legend.**')[0]
assert b.count('### Coronary IFN differences') == 1
assert '[CL20]' in b and 'minority of matched cells' in b
for doc in [new, addendum]:
    for link in re.findall(r'\]\(([^)]+)\)', doc.read_text(encoding='utf-8')):
        if not link.startswith(('https:', 'http:', '#')):
            assert (doc.parent / link).exists(), (doc.name, link)
diff = '\n'.join(difflib.unified_diff(a.splitlines(), b.splitlines(), fromfile=old.name, tofile=new.name)) + '\n'
(run / 'writing.diff').write_text(diff, encoding='utf-8')
receipt = {'utc':datetime.now(timezone.utc).isoformat(), 'status':'WRITING COMPLETE / NO NEW ANALYSIS',
 'protected_report_hashes_unchanged':expected, 'table3_numeric_rows_unchanged':True,
 'relative_document_links_exist':True, 'expression_read':False, 'scientific_analysis_run':False,
 'administrative_update':{'file':'PROJECT_CURRENT.md','before':sha(run/'PROJECT_CURRENT.md.before'), 'after':sha(root/'PROJECT_CURRENT.md')},
 'STATUS_unchanged':sha(run/'STATUS.md.before') == sha(root/'STATUS.md')}
assert receipt['STATUS_unchanged']
(run / 'writing_receipt.json').write_text(json.dumps(receipt,ensure_ascii=False,indent=2),encoding='utf-8')
paths = [new, addendum, Path(__file__), *run.iterdir()]
manifest = [{'path':p.relative_to(root).as_posix(),'bytes':p.stat().st_size,'sha256':sha(p)} for p in paths if p.is_file()]
(run/'output_manifest.json').write_text(json.dumps(manifest,ensure_ascii=False,indent=2),encoding='utf-8')
print(json.dumps({'status':receipt['status'],'protected_reports':len(expected),'table3_unchanged':True,'links':'PASS','STATUS_unchanged':True,'files_recorded':len(manifest)}))

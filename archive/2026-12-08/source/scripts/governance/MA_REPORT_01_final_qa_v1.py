"""Document integrity checks only; never opens biological expression objects."""
from pathlib import Path
import hashlib, json, zipfile
from docx import Document
from lxml import etree
from pdf2image import pdfinfo_from_path

R = Path(__file__).resolve().parents[2]
O = R / 'reports/MA-REPORT-01'
def sha(p): return hashlib.sha256(p.read_bytes()).hexdigest()
sources = json.loads((O/'source_manifest_v1.json').read_text(encoding='utf-8'))
assert len(sources) == 32
for x in sources:
    p = R/x['path']
    assert sha(p) == x['sha256'] and p.stat().st_size == x['bytes'], str(p)
docpath = O/'小鼠主动脉CD8图谱导师阶段汇报_v1.docx'
d = Document(docpath)
assert len(d.inline_shapes) == 4 and len(d.tables) == 2
assert sum(int(r.cells[1].text) for r in d.tables[0].rows[1:]) == 1757
assert [int(r.cells[1].text) for r in d.tables[1].rows[1:]] == [754,308,176,139,136,120,92,32]
figs = [x for x in sources if x['role'] == 'FIGURE']
with zipfile.ZipFile(docpath) as z:
    embedded = [hashlib.sha256(z.read(n)).hexdigest() for n in z.namelist() if n.startswith('word/media/')]
    assert sorted(embedded) == sorted(x['sha256'] for x in figs)
    ns = {'w':'http://schemas.openxmlformats.org/wordprocessingml/2006/main'}
    for name in ['word/document.xml','word/styles.xml']:
        xml = etree.fromstring(z.read(name))
        assert not xml.xpath('//w:pBdr|//w:ins|//w:del', namespaces=ns)
    assert not any(n.startswith('word/comments') for n in z.namelist())
for shape,x in zip(d.inline_shapes,figs):
    assert abs(shape.width/shape.height - x['pixels'][0]/x['pixels'][1]) < 0.001
poppler = Path('C:/Users/CYZ20/.cache/codex-runtimes/codex-primary-runtime/dependencies/native/poppler/Library/bin')
assert pdfinfo_from_path(str(O/'render_final/report.pdf'),poppler_path=str(poppler))['Pages'] == 6
assert len(list((O/'render_final').glob('page-*.png'))) == 6
qa = dict(status='PASS',source_hashes_unchanged=32,embedded_original_images_exact=4,
    tables=2,cell_count_closure=1757,pages=6,all_final_pages_visually_reviewed=True,
    visual_review='Controller inspected final pages 1-6: no clipped content, orphan pages, table overflow or overlapping captions; original dense program labels retained at source resolution.',
    renderer='Microsoft Word read-only PDF export; bundled Poppler 180 dpi. Standard renderer unavailable because bundled LibreOffice was absent; no software installed.',
    scientific_scope='Report assembly only; no expression/RDS read or biological computation. Target identity remains NOT ESTABLISHED.',
    docx_sha256=sha(docpath),docx_bytes=docpath.stat().st_size)
(O/'qa_final_v1.json').write_text(json.dumps(qa,ensure_ascii=False,indent=2)+'\n',encoding='utf-8')
items=[docpath,O/'source_manifest_v1.json',O/'qa_final_v1.json',R/'reports/tasks/MA-REPORT-01_executor_task_v1.md',R/'reports/MA-REPORT-01_controller_acceptance_v1.md',R/'STATUS.md']
items += sorted((O/'render_final').glob('*'))
items += sorted((R/'scripts/governance').glob('MA_REPORT_01_*v1.*'))
manifest = [dict(path=str(p.relative_to(R)).replace('\\','/'),bytes=p.stat().st_size,sha256=sha(p),role='POINT_IN_TIME_STATUS' if p.name=='STATUS.md' else 'OUTPUT_OR_CONTROL') for p in items]
(O/'output_manifest_v1.json').write_text(json.dumps(manifest,ensure_ascii=False,indent=2)+'\n',encoding='utf-8')
print(json.dumps(qa,ensure_ascii=False))

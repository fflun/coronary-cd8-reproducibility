"""Document extraction only; no research data or scientific computation."""
import hashlib
import json
from pathlib import Path
from pypdf import PdfReader

root = Path(__file__).resolve().parents[2]
source = root / 'references/403007220014_罗仁飞_学位论文.pdf'
out = root / 'reports/HUMAN-CD8-LUO-METHOD-REPLICATION-REVIEW-01/evidence'
out.mkdir(parents=True, exist_ok=True)
reader = PdfReader(source)
pages = []
for i, page in enumerate(reader.pages, 1):
    text = page.extract_text() or ''
    pages.append({'id': f'PDF_P{i:03}', 'pdf_page': i, 'text': text})
    (out / f'page_{i:03}.txt').write_text(f'PDF page {i}\n\n{text}', encoding='utf-8')
(out / 'source_map.json').write_text(json.dumps({'source':str(source), 'sha256':hashlib.sha256(source.read_bytes()).hexdigest(), 'pages':pages}, ensure_ascii=False, indent=2), encoding='utf-8')
print(json.dumps({'pages':len(pages),'source_sha256':hashlib.sha256(source.read_bytes()).hexdigest(),'output':str(out)},ensure_ascii=False))

from pathlib import Path
from pdf2image import convert_from_path, pdfinfo_from_path
import json
R=Path(__file__).resolve().parents[2]
out=R/'reports/MA-REPORT-01/render_final'
poppler=Path('C:/Users/CYZ20/.cache/codex-runtimes/codex-primary-runtime/dependencies/native/poppler/Library/bin')
info=pdfinfo_from_path(str(out/'report.pdf'),poppler_path=str(poppler))
imgs=convert_from_path(str(out/'report.pdf'),dpi=180,poppler_path=str(poppler),thread_count=2)
for n,im in enumerate(imgs,1): im.save(out/f'page-{n}.png')
print(json.dumps({'pages':info['Pages'],'pngs':len(imgs),'renderer':'Microsoft Word read-only PDF export; bundled Poppler rasterization'},ensure_ascii=False))

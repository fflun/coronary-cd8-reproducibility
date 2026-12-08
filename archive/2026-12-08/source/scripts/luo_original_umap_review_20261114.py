"""Read-only evidence packaging; no cell objects, analysis fitting, or network access."""
from pathlib import Path
from html.parser import HTMLParser
from urllib.parse import unquote, urlsplit
import hashlib
import json
import sys
import pymupdf

sys.stdout.reconfigure(encoding="utf-8")
ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "reports/原始UMAP代码与论文原图复核_20261114_v1"
PAGE = OUT / "00_原图原因核查.html"
PDF = ROOT / "references/403007220014_罗仁飞_学位论文.pdf"

class Links(HTMLParser):
    def __init__(self):
        super().__init__()
        self.urls = []
    def handle_starttag(self, tag, attrs):
        self.urls += [v for k, v in attrs if k in ("href", "src")]

targets = [OUT / "罗论文相关页原文.txt", OUT / "核查来源与文件校验.json",
           OUT / "luo_pdf_p050.png", OUT / "luo_pdf_p059.png"]
assert not any(p.exists() for p in targets), "Existing evidence outputs: do not overwrite"
doc = pymupdf.open(PDF)
pages = [48, 49, 50, 58, 59]
text = "\n\n".join(f"PDF第{p}页\n{doc[p-1].get_text()}" for p in pages)
(OUT / "罗论文相关页原文.txt").write_text(text, encoding="utf-8")
for p in (50, 59):
    doc[p-1].get_pixmap(matrix=pymupdf.Matrix(1.4, 1.4)).save(OUT / f"luo_pdf_p{p:03d}.png")

parser = Links()
parser.feed(PAGE.read_text(encoding="utf-8"))
local = set()
missing = []
for url in parser.urls:
    parts = urlsplit(url)
    if parts.scheme or not parts.path:
        continue
    path = (OUT / unquote(parts.path)).resolve()
    if path.name == "核查来源与文件校验.json":
        continue
    if not path.is_file():
        missing.append(str(path))
    else:
        local.add(path)
assert not missing, missing
local.update([PDF, PAGE, Path(__file__).resolve(),
              ROOT / "results/HUMAN_CD8_GRAPH_SEMANTICS_REVISION_01_v1/run01/method_and_parameters.md"])
manifest = []
for p in sorted(local):
    manifest.append({"path": str(p.relative_to(ROOT)), "bytes": p.stat().st_size,
                     "sha256": hashlib.sha256(p.read_bytes()).hexdigest()})
receipt = {"date": "2026-11-14", "scope": "Read-only original-figure/code/literature review",
           "scientific_recomputation": False, "server_connected": False,
           "formal_annotations_changed": False, "project_status_changed": False,
           "pdf_pages_read": pages, "html_local_links_checked": len(local),
           "source_files": manifest,
           "web_sources": ["https://www.nature.com/articles/s44161-022-00208-4",
                           "https://umap-learn.readthedocs.io/en/latest/clustering.html"],
           "web_access_notes": "Nature figure URL failed; publisher article search text verified scope. JCI caption read but image not obtained; no JCI visual claim used.",
           "limitations": "Hashes identify evidence used this turn; do not constitute revalidation of remote RDS or full numerical recomputation."}
targets[1].write_text(json.dumps(receipt, ensure_ascii=False, indent=2), encoding="utf-8")
print(json.dumps({"report": str(PAGE), "local_sources_checked": len(local),
                  "pages": pages, "no_scientific_recomputation": True}, ensure_ascii=False))

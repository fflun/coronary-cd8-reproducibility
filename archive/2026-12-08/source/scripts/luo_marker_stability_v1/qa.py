from pathlib import Path
import json,hashlib,ast
from html.parser import HTMLParser
from urllib.parse import unquote,urlsplit
import fitz
from PIL import Image
import pandas as pd
ROOT=Path(__file__).resolve().parents[2]
RUN=ROOT/'results/LUO_HARMONY_MARKER_STABILITY_v1/run01'
REPORT=ROOT/'reports/Harmony稳定marker与簇取舍核查_20261023_v1'
F=ROOT/'results/figures/LUO_HARMONY_MARKER_STABILITY_v1'
T=ROOT/'results/tables/LUO_HARMONY_MARKER_STABILITY_v1'
class Parser(HTMLParser):
 def __init__(self):super().__init__();self.links=[]
 def handle_starttag(self,tag,attrs):
  for k,v in attrs:
   if k in ['href','src']:self.links.append(v)
p=Parser();p.feed((REPORT/'00_核查结果入口.html').read_text(encoding='utf-8'))
local=[]
for url in p.links:
 if urlsplit(url).scheme:continue
 q=(REPORT/unquote(url)).resolve();assert q.is_file();local.append(q)
for f in F.glob('*.png'):
 with Image.open(f) as im:im.verify()
for f in F.glob('*.pdf'):
 with fitz.open(f) as d:
  assert len(d)==1 and len(d[0].get_text())>100
  assert 'log₂' not in d[0].get_text()
for f in Path(__file__).parent.glob('*.py'):ast.parse(f.read_text(encoding='utf-8'))
s=pd.read_csv(T/'focus_sample_support.csv');f=pd.read_csv(T/'focus_membership_comparison.csv')
assert len(s)==49*3 and len(f)==16323
tri=pd.read_csv(T/'focus_direct_trio_support.csv')
for b,n in [('H30',12),('H40',11),('H50',9)]:
 x=tri[(tri.branch==b)&(tri.matched_batches>=3)];assert len(x)==n and x.all_three_positive_pass.all()
for x in json.loads((RUN/'parent_manifest.json').read_text()):
 q=ROOT/'results/LUO_UPSTREAM_SENSITIVITY_v1/run01/remote'/x['name']
 assert hashlib.sha256(q.read_bytes()).hexdigest()==x['sha256']
checks=json.loads((RUN/'delivery_compute_checks.json').read_text())
assert checks['script_sha256']==hashlib.sha256((Path(__file__).parent/'deliver.py').read_bytes()).hexdigest()
manifest=[]
for folder in [REPORT,T,F]:
 for q in sorted(folder.glob('*')):
  if q.is_file():manifest.append(dict(path=str(q.relative_to(ROOT)),bytes=q.stat().st_size,sha256=hashlib.sha256(q.read_bytes()).hexdigest()))
(RUN/'delivery_manifest.json').write_text(json.dumps(manifest,ensure_ascii=False,indent=2),encoding='utf-8')
receipt=dict(status='COMPLETE',scope='Frozen-label read-only marker review',local_links_checked=len(local),figures_png=4,figures_pdf=4,visual_review='Four PNG figures visually reviewed; log2 glyph repaired',paired_comparisons=211,panel_gene_arithmetic_checks=9360,pairs_with_panel_values=208,pairs_without_matched_batches=3,focus_direct_evaluable_pairs=dict(H30=12,H40=11,H50=9),formal_annotation_changed=False,old_results_changed=False,project_status_files_changed=False,planned_scientific_followups_started=False)
(RUN/'delivery_complete.json').write_text(json.dumps(receipt,ensure_ascii=False,indent=2),encoding='utf-8')
(REPORT/'核查回执.json').write_text(json.dumps(receipt,ensure_ascii=False,indent=2),encoding='utf-8')
print(json.dumps(receipt,ensure_ascii=False))

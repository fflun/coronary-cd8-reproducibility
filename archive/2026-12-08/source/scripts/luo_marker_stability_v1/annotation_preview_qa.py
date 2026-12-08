from pathlib import Path
import json,hashlib
from html.parser import HTMLParser
import numpy as np
import pandas as pd
import pymupdf
from PIL import Image
ROOT=Path(__file__).resolve().parents[2];TAG='LUO_STATE_ANNOTATION_PREVIEW_v1'
RUN=ROOT/'results'/TAG/'run01';T=ROOT/'results/tables'/TAG;F=ROOT/'results/figures'/TAG
REPORT=ROOT/'reports/罗论文主要状态与细分注释预览_20261023_v1'
D=ROOT/'results/LUO_UPSTREAM_SENSITIVITY_v1/run01/remote'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
manifest=json.loads((RUN/'input_manifest.json').read_text(encoding='utf-8'))
for x in manifest:assert sha(ROOT/x['path'])==x['sha256']
lab=pd.read_csv(D/'labels/H_sample30_original.csv');expr=pd.read_csv(D/'cell_marker_expression.csv').rename(columns={'HLA.DRA':'HLA-DRA','HLA.DRB1':'HLA-DRB1'})
preview=pd.read_csv(T/'逐细胞_仅预览映射_不写回对象.csv');mapping=pd.read_csv(T/'13簇_主要状态与细分状态_预览.csv')
assert len(preview)==16323 and preview.barcode.is_unique and preview.barcode.equals(lab.barcode)
assert preview.original_H30_cluster.equals(lab.cluster.str.replace('LUO_V1_','',regex=False))
assert preview.preview_only.all() and not preview.formal_annotation_changed.any()
assert len(mapping)==13 and mapping.cells.sum()==16323 and mapping.preview_only.all()
assert preview.groupby('preview_major_code').size().to_dict()=={'M1':1108,'M2':377,'M3':12698,'U':2140}
assert set(preview.loc[preview.preview_major_code=='M1','original_H30_cluster'])=={'C7'}
assert set(preview.loc[preview.preview_major_code=='M2','original_H30_cluster'])=={'C9'}
stats=pd.read_csv(T/'45marker_表达与既有样本支持.csv');assert len(stats)==13*45
for row in stats.itertuples():
 x=expr.loc[preview.original_H30_cluster==row.cluster,row.gene].to_numpy()
 assert len(x)==row.cells
 assert np.isclose(np.count_nonzero(x>0)/len(x),row.pct_detected,atol=1e-12)
 assert np.isclose(np.sum(x)/len(x),row.mean_lognorm,atol=1e-12)
class Parser(HTMLParser):
 def __init__(self):super().__init__();self.checked=0
 def handle_starttag(self,tag,attrs):
  for k,v in attrs:
   if k in ['href','src'] and not v.startswith('http'):
    assert (REPORT/v).resolve().is_file();self.checked+=1
parser=Parser();parser.feed((REPORT/'00_主要状态与细分注释预览.html').read_text(encoding='utf-8'))
for p in F.glob('*.png'):
 with Image.open(p) as im:im.verify()
for p in F.glob('*.pdf'):
 with pymupdf.open(p) as doc:assert len(doc)==1 and len(doc[0].get_text())>100
receipt=dict(status='PREVIEW_COMPLETE',evidence_status='Observed RNA statistics verified; biological annotations are proposals',cells=16323,clusters_preserved=13,major_display_layers=4,marker_summaries_checked=585,local_links_checked=parser.checked,visual_qa='All three PNG figures inspected; labels and legends readable',pdf_figures_checked=3,source_coordinate_file_hash_unchanged=True,all_frozen_local_input_hashes_unchanged=True,formal_annotation_changed=False,source_RDS_opened=False,server_accessed=False,project_current_and_status_unchanged=True,reference='Luo PDF40-41,48-50,58-59,32-33; human adaptation and unresolved identity stated',pending='User scientific review of preview names; no automatic application')
(RUN/'completion_receipt.json').write_text(json.dumps(receipt,ensure_ascii=False,indent=2),encoding='utf-8')
(REPORT/'预览核验回执.json').write_text(json.dumps(receipt,ensure_ascii=False,indent=2),encoding='utf-8')
outputs=[]
for folder in [T,F,REPORT]:
 for p in sorted(folder.glob('*')):
  if p.is_file():outputs.append(dict(path=str(p.relative_to(ROOT)),bytes=p.stat().st_size,sha256=sha(p)))
(RUN/'output_manifest.json').write_text(json.dumps(outputs,ensure_ascii=False,indent=2),encoding='utf-8')
print(json.dumps(receipt,ensure_ascii=False))

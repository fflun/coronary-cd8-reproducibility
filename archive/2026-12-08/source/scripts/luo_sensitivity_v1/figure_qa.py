from pathlib import Path
import json
import pandas as pd
from PIL import Image
import pymupdf as fitz
root=Path(__file__).resolve().parents[2];r=root/'reports/上游PC与SCT_RPCA对照_20261023_v1';run=root/'results/LUO_UPSTREAM_SENSITIVITY_v1/run01'
items=json.loads((r/'figure_manifest.json').read_text(encoding='utf-8'));rows=[]
for item in items:
 p=Path(item['path'])
 if p.suffix=='.png':
  with Image.open(p) as im:im.verify()
  with Image.open(p) as im:rows.append(dict(file=p.name,width=im.width,height=im.height,pass_=im.width>=2000 and im.height>=1500))
 else:
  with fitz.open(p) as doc:rows.append(dict(file=p.name,pages=len(doc),text_characters=len(doc[0].get_text()),pass_=len(doc)==1 and len(doc[0].get_text())>200))
assert len(rows)==12 and all(x['pass_'] for x in rows)
receipt=dict(status='FIGURE_QA_PASS',numeric_receipt=json.loads((run/'validation_receipt.json').read_text(encoding='utf-8'))['status'],figures=rows,visual_review='All six PNGs inspected: titles, labels, axes, legends and marker color scale legible; no clipping identified. PDF page/text integrity checked.',browser_scope='HTML local links and file structure checked. No browser UI execution claimed; earlier file URL policy restriction was not bypassed.')
f=pd.read_csv(run/'remote/SCT_actual_feature_audit.csv')
receipt['omitted_features_match_missing_model_features']=bool((~f.filter(like='_feature_present')).any(axis=1).equals(~f.used_in_global_PCA))
assert receipt['omitted_features_match_missing_model_features']
(run/'figure_qa_receipt.json').write_text(json.dumps(receipt,ensure_ascii=False,indent=2),encoding='utf-8')
print(json.dumps({'status':receipt['status'],'files':len(rows)},ensure_ascii=False))

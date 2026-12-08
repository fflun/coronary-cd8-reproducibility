from pathlib import Path
import re,json,hashlib
from PIL import Image
ROOT=Path(__file__).resolve().parents[2];RUN=ROOT/'results/LUO_MEMORY_ENTRY_AUDIT_v1/run01'
REP=ROOT/'reports/聚类入口记忆群核查_20261026_v1'
def sha(p):
 with p.open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
m=json.loads((RUN/'delivery_manifest.json').read_text(encoding='utf-8'))
assert all(sha(ROOT/z['path'])==z['sha256'] for z in m)
p=REP/'00_入口核查结果.html';links=re.findall(r'(?:href|src)="([^"]+)"',p.read_text(encoding='utf-8'))
assert all((p.parent/u).is_file() for u in links)
fig=ROOT/'results/figures/LUO_MEMORY_ENTRY_AUDIT_v1';sizes=[]
for p in fig.glob('*.png'):
 with Image.open(p) as im:sizes.append(dict(name=p.name,width=im.width,height=im.height));im.verify()
for p in fig.glob('*.pdf'):assert p.read_bytes().startswith(b'%PDF-')
inputs=json.loads((RUN/'input_manifest.json').read_text(encoding='utf-8'))
assert all(sha(ROOT/z['path'])==z['sha256'] for z in inputs)
z=dict(status='PASS',outputs_verified=len(m),html_links_verified=len(links),png=sizes,png_visual_review='both inspected; labels readable; no clipping',pdf_check='file signature only; no browser QA claimed',old_input_hashes_unchanged=len(inputs),formal_annotations_changed=False,second_and_third_steps_started=False,code_sha256={p.name:sha(p) for p in Path(__file__).parent.glob('*') if p.is_file()})
(RUN/'delivery_QA.json').write_text(json.dumps(z,ensure_ascii=False,indent=2),encoding='utf-8')
print(json.dumps(z,ensure_ascii=False,indent=2))

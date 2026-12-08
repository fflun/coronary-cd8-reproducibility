"""Verify exported artifacts, finalize local preview, preserve state history."""
from pathlib import Path
import json,hashlib,re,html
import pandas as pd
import numpy as np
from note_html import render_note
ROOT=Path(__file__).resolve().parents[2]
TAG='LUO_STATE_ANNOTATION_PREVIEW_v2'
RUN=ROOT/'results'/TAG/'run01'
T=ROOT/'results/tables'/TAG
R=ROOT/'reports/第三步状态分层与论文对照_20261026_v1'
D=ROOT/'results/LUO_UPSTREAM_SENSITIVITY_v1/run01/remote'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
manifest=json.loads((RUN/'scientific_input_manifest.json').read_text(encoding='utf-8'))
for d in manifest:assert sha(ROOT/d['path'])==d['sha256']
p=pd.read_csv(T/'16323细胞_独立预览_原坐标.csv',keep_default_na=False,float_precision='round_trip')
u=pd.read_csv(D/'embeddings/H_sample30_original.csv')
l=pd.read_csv(D/'labels/H_sample30_original.csv')
assert len(p)==16323 and p.barcode.is_unique and p.barcode.equals(u.barcode)
assert p.original_H30_cluster.equals(l.cluster.str.replace('LUO_V1_','',regex=False))
assert np.array_equal(p[['UMAP1','UMAP2']].values,u[['UMAP1','UMAP2']].values)
assert not p.formal_annotation_changed.any()
m=pd.read_csv(T/'13簇_更新注释与证据.csv')
assert p.groupby('original_H30_cluster').size().to_dict()==m.set_index('H30_cluster').cells.to_dict()
assert p.preview_major_code.equals(p.original_H30_cluster.map(m.set_index('H30_cluster').preview_major_code))
# Re-render only this new report's narrative after editorial clarification.
entry=R/'00_状态分层与论文对照.html'
s=entry.read_text(encoding='utf-8')
start='<h2>完整结论与边界</h2>';end='<h2>下载与已完成证据</h2>'
s=s[:s.index(start)+len(start)]+render_note((R/'结论与注释方案.md').read_text(encoding='utf-8'))+s[s.index(end):]
entry.write_text(s,encoding='utf-8')
for target in re.findall(r'(?:src|href)="([^"]+)"',s):
 if not target.startswith('https://'):assert (R/html.unescape(target)).resolve().exists()
receipt=json.loads((RUN/'verification.json').read_text(encoding='utf-8'))
receipt.update(status='PASS',visual_qa='All three new PNGs inspected: labels, legends, color scales, no clipping; four source figures inspected',csv_roundtrip_members_and_coordinates_exact=True,local_links_verified=True,scientific_hashes_verified_again=True,build_script_final_sha256=sha(Path(__file__).with_name('build_preview.py')))
receipt['outputs']=[{'path':str(f.relative_to(ROOT)),'sha256':sha(f)} for parent in [T,ROOT/'results/figures'/TAG,R] for f in sorted(parent.glob('*')) if f.is_file()]
(RUN/'verification.json').write_text(json.dumps(receipt,ensure_ascii=False,indent=2),encoding='utf-8')
(R/'核验回执.json').write_text(json.dumps(receipt,ensure_ascii=False,indent=2),encoding='utf-8')
# Administrative records are intentionally updated, separately from frozen scientific inputs.
title='## 2026-10-26 第三步状态分层与论文对照：complete'
block=title+'\n\nLUO_STATE_ANNOTATION_PREVIEW_v2/run01：已完成独立主要状态/细分状态预览，覆盖16,323细胞和13个H30原簇。复用既有marker/样本/PC证据，加入入口与代表样本独立上游结果；实际核对罗论文图3.18及Sun2023、Sun2025、Wu2026原图和相关方法。C7保留记忆归巢状态、C9边界待定；M3改称效应相关宽状态；C4/C10未定，C11/C12保留叠加程序。3PNG/3PDF、7CSV及完整说明通过数值/链接和图像核验，原成员/坐标精确一致、科学输入哈希不变，正式注释与旧结果未改。只是注释解释预览，未声称提高分离，也未启动深度匹配等建议分析。\n\n[第三步结果入口](reports/第三步状态分层与论文对照_20261026_v1/00_状态分层与论文对照.html)\n\n'
assert len(list(T.glob('*.csv')))==7
admin=[]
for name in ['PROJECT_CURRENT.md','STATUS.md']:
 f=ROOT/name;before=sha(f);old=f.read_text(encoding='utf-8')
 assert title not in old
 if name=='PROJECT_CURRENT.md':f.write_text(block+old,encoding='utf-8')
 else:
  with f.open('a',encoding='utf-8') as stream:stream.write('\n\n'+block)
 admin.append(dict(path=name,before_sha256=before,after_sha256=sha(f),history_preserved=True))
(RUN/'administrative_update_receipt.json').write_text(json.dumps(admin,ensure_ascii=False,indent=2),encoding='utf-8')
(RUN/'execution_log.txt').write_text('2026-10-26: build preview exit 0 after synthetic preflight PASS. Three new figures and four source figures visually reviewed. CSV roundtrip cell/coordinate checks PASS; scientific source hashes unchanged. Narrative clarified to include completed SCT/RPCA controls. No upstream rerun or annotation write. Administrative history snapshotted and completion recorded.\nSource-reading stdout initially encountered a local GBK encoding error; fixed stdout to UTF-8, reread succeeded; no scientific computation or server request was repeated.\n',encoding='utf-8')
print(json.dumps(dict(status='PASS',cells=len(p),tables=7,figures=6,formal_annotation_changed=False),ensure_ascii=True))

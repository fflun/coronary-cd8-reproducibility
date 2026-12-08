from pathlib import Path
import json,hashlib,shutil,re
import fitz
ROOT=Path(__file__).resolve().parents[2];RUN=ROOT/'results/LUO_UPSTREAM_RECOMPUTE_v1/run01';D=RUN/'remote';REPORT=ROOT/'reports/罗论文独立重算_20261023_v1'
qa=json.loads((REPORT/'交付核验回执.json').read_text(encoding='utf-8'));assert qa['status']=='DELIVERY_QA_PASS'
pdfs=[]
for p in sorted((ROOT/'results/figures/LUO_UPSTREAM_RECOMPUTE_v1').glob('*.pdf')):
 with fitz.open(p) as doc:
  assert len(doc)==1 and doc[0].rect.width>0
  assert 'UMAP' in doc[0].get_text() or p.name.startswith(('04','06'))
  pdfs.append(dict(name=p.name,pages=len(doc),width=doc[0].rect.width,height=doc[0].rect.height))
assert len(pdfs)==7
for p in REPORT.glob('*.md'):
 for link in re.findall(r'\]\(([^)]+)\)',p.read_text(encoding='utf-8')):
  if not link.startswith(('http:','https:','#')):assert (p.parent/link).resolve().exists(),str(p)+' '+link
for name in ['pipeline.R','resolved_config.json']:
 src=ROOT/'scripts/luo_upstream_v1/pipeline.R' if name=='pipeline.R' else RUN/name
 assert src.read_bytes()==(D/name).read_bytes(),name
snap=RUN/'administrative_before_closeout';snap.mkdir(exist_ok=False)
for n in ['PROJECT_CURRENT.md','STATUS.md']:shutil.copy2(ROOT/n,snap/n)
p=ROOT/'PROJECT_CURRENT.md';s=p.read_text(encoding='utf-8');boundary=s.index('## 当前交付：2026-10-22')
new='''## 当前交付：2026-10-23 罗论文方法独立上游重算完成

用户已授权不等作者代码、缺失参数合理固定并记录、采用当前软件版本。已完成私有环境实际合成链预检后，从同一16,323个KEEP CD8细胞的RNA counts重新计算2,000HVG、30PC、Harmony、新NN/SNN、Louvain及Python UMAP；新13簇（旧15簇），各科学阶段exit=0。Seurat5.6.0/Harmony2.0.5/umap-learn0.5.12，旧QC/成员/结果保留。

实际对比：布局改变，主簇仍相邻，未整体形成彼此远离的小岛；ARI=0.4815，30维Harmony k20邻居重叠均值43.20%；同来源邻居比例75.41%→83.83%，不能称新版更正确或批次消除。旧群10全分区245细胞中132进入新C9，新C9共377，旧注释/功能结论不能直接移植。

原RDS前后SHA一致、counts哈希不变、本地4项原输入不变；87项远端导出逐文件hash匹配，235项数值/图件一致性检查通过，7张PNG目视检查及7个PDF完整性检查完成。正式图表在results/figures及results/tables/LUO_UPSTREAM_RECOMPUTE_v1；大RDS保存在服务器独立run01，路径/SHA已记录。行政文件各阶段快照保留，未修改旧科学结果。

[新旧对比入口](reports/罗论文独立重算_20261023_v1/00_新旧图对比.html) · [执行结果](reports/罗论文独立重算_20261023_v1/执行结果.md) · [实际参数与作者待确认项](reports/罗论文独立重算_20261023_v1/参数与作者待确认项.md)。旧准备包的待授权状态已被本次明确授权及执行完成状态覆盖。

**INDEPENDENT UPSTREAM/UMAP RECOMPUTE = COMPLETE / OLD RESULTS PRESERVED / BIOLOGICAL REANNOTATION NOT PERFORMED**。已验证为计算及对照结果；作者完整参数、新簇正式身份和版本优劣仍待验证。无新队列、Mouse、HOLD重入、DE/富集或疾病检验。建议下一步先评估新旧标签和marker的解释差异，暂不替换旧主结果；完成后停止。

'''
p.write_text(new+s[boundary:],encoding='utf-8')
with (ROOT/'STATUS.md').open('a',encoding='utf-8') as f:f.write('''

## 2026-10-23 LUO_UPSTREAM_RECOMPUTE_v1 对照与交付完成

环境预检、正式上游重算和比较均exit=0；固定16323细胞，新13/旧15簇；ARI0.4814995、NMI0.5711854、k20邻居重叠均值43.1979%。来源邻居比例75.4123%→83.8268%，主要簇仍相邻，未把分离程度当优劣证明。原RDS与counts不变，本地4源输入SHA不变，87项收取hash通过；235项一致性检查及7图视觉/7PDF检查完成。7PNG+7PDF与CSV/完整参数/作者待确认项已交付。旧群10为245个，132进入新C9；旧生物学结论不移植到新簇。未覆盖旧结果，无下游追加。报告：reports/罗论文独立重算_20261023_v1/执行结果.md；入口：同目录00_新旧图对比.html。当前任务完成并停止，建议先读固定旧标签对照和marker图，再决定是否开展正式新簇注释。
''')
(REPORT/'PDF检查回执.json').write_text(json.dumps(dict(status='PDF_OPEN_PASS',files=pdfs),indent=2,ensure_ascii=False),encoding='utf-8')
manifest=[]
for folder in [REPORT,ROOT/'scripts/luo_upstream_v1',ROOT/'results/figures/LUO_UPSTREAM_RECOMPUTE_v1',ROOT/'results/tables/LUO_UPSTREAM_RECOMPUTE_v1']:
 for p in folder.iterdir():
  if p.is_file():manifest.append(dict(path=str(p.relative_to(ROOT)),bytes=p.stat().st_size,sha256=hashlib.sha256(p.read_bytes()).hexdigest()))
(RUN/'delivery_manifest.json').write_text(json.dumps(manifest,indent=2,ensure_ascii=False),encoding='utf-8')
receipt=dict(status='COMPLETE',numerical_QA_checks=qa['checks'],pdf_count=7,PNG_count=7,manifest_files=len(manifest),old_results_preserved=True,biological_reannotation=False)
(RUN/'delivery_complete.json').write_text(json.dumps(receipt,indent=2),encoding='utf-8')
print(json.dumps(receipt))

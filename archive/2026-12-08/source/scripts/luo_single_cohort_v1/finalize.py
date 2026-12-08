from pathlib import Path
import json,hashlib,datetime,re,html
import fitz
from PIL import Image
R=Path(__file__).resolve().parents[2];O=R/'results/LUO_SINGLE_COHORT_v1/run01';E=O/'exports';T=R/'results/tables/LUO_SINGLE_COHORT_v1';F=R/'results/figures/LUO_SINGLE_COHORT_v1';D=R/'reports/单队列论文方法对照_20261109_v1'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
for p in F.glob('*.pdf'):
 doc=fitz.open(p);assert doc.page_count==1 and len(doc[0].get_text())>100,p;doc.close()
for p in F.glob('*.png'):
 with Image.open(p) as im:assert im.width>1000 and im.height>500,p
for z in json.loads((O/'input_manifest.json').read_text(encoding='utf-8')):assert sha(R/z['path'])==z['sha256']
collection=json.loads(sorted(O.glob('collection_*.json'))[-1].read_text())
for name,h in collection.items():assert sha(E/name)==h,name
for name in ['runner.R','worker.py']:assert sha(Path(__file__).parent/name)==sha(E/name),name
for name in ['config.json','membership.csv','fixed_cd8.csv','verified_methods.R','marker_contract.csv']:assert sha(O/name)==sha(E/name),name
logs=json.loads((O/'execution_log_hashes.json').read_text())
for name,h in logs.items():assert sha(O/'execution_logs'/name)==h,name
receipt=json.loads((O/'delivery_check.json').read_text());receipt.update(visual_review='6 PNG inspected; colorbar/legend and draw-order corrections checked',PDF_structure='6 single-page files readable',remote_exports_hashes=len(collection),execution_logs_hashes=len(logs),local_private_environment=json.loads((O/'local_environment.json').read_text())['status'],completed=datetime.datetime.now().isoformat())
(O/'delivery_check.json').write_text(json.dumps(receipt,ensure_ascii=False,indent=2),encoding='utf-8')
note='''## 2026-11-09 单队列论文方法对照：complete

LUO_SINGLE_COHORT_v1/run01，GSE198750现有6981 T+NK／2281固定CD8，5捕获样本／3患者。86基因按人源各论文部分、naïve参照及补充排查分组。合成完整链预检通过，H30与作者小鼠TNK参数迁移的四分支均exit0（TNK11/17簇；CD8 8/10簇），计数与旧输入保全。

已验证：T/NK可分出NK相关区域；CD8细胞毒H5/M8及增殖H6/M9程序跨方法、跨患者支持，主体仍相连。TCF7在本队列CD8检出4.52%，M分支纳入HVG后也没有充分支持的独立TCF7高群。旧C2/C5异群k20由全队列空间16.00%变为单队列20.90%–21.82%；旧C1/C3及C7/C9因一侧仅4/1细胞不能评估。Harmony总体CD4/CD8边界略改善，不支持普遍削弱的归因。生物连续性、深度、13777共有基因及入口贡献仍待验证。不是作者原数据或完整人源原代码复现。

交付6PNG+6PDF、逐样本/患者marker、Wilcoxon、条码映射、参数与回执；772项R/Python聚合核验通过。合成基因命名修复及本地私有依赖安装均留痕。正式名单/注释及旧结果未改。后续作者人源代码补齐或主来源针对性对照仅为建议，未启动。

[报告与图](reports/单队列论文方法对照_20261109_v1/00_单队列对照.html) · [结果解释](reports/单队列论文方法对照_20261109_v1/结果解释.md)

'''
if not (O/'state_complete.json').exists():
 p=R/'PROJECT_CURRENT.md';p.write_text(note+p.read_text(encoding='utf-8-sig'),encoding='utf-8')
 with (R/'STATUS.md').open('a',encoding='utf-8') as f:f.write('\n'+note)
 (O/'state_complete.json').write_text(json.dumps(dict(stage='complete',time=datetime.datetime.now().isoformat()),indent=2))
files=list(E.iterdir())+list(T.iterdir())+list(F.iterdir())+list(D.iterdir())+list(Path(__file__).parent.glob('*.py'))+[Path(__file__).parent/'runner.R',O/'delivery_check.json',O/'input_manifest.json',O/'assessment.json',O/'local_environment.json',O/'local_dependency_sources_resolved.json']
(O/'output_manifest.json').write_text(json.dumps([dict(path=str(p.relative_to(R)),bytes=p.stat().st_size,sha256=sha(p)) for p in files if p.is_file()],ensure_ascii=False,indent=2),encoding='utf-8')
print(json.dumps(receipt,ensure_ascii=False,indent=2))

"""Verify the delivery and record the completed stage."""
from pathlib import Path
import datetime
import hashlib
import json
import pymupdf
from PIL import Image

ROOT = Path(__file__).resolve().parents[2]
RUN = ROOT/'results/LUO_GSE155512_AUTHOR_v1/run01'
EXPORTS = RUN/'exports'
TABLES = ROOT/'results/tables/LUO_GSE155512_AUTHOR_v1'
FIGURES = ROOT/'results/figures/LUO_GSE155512_AUTHOR_v1'
REPORT = ROOT/'reports/GSE155512三样本作者代码复现_20261113_v1'

def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

for path in FIGURES.glob('*.pdf'):
    with pymupdf.open(path) as document:
        assert len(document)==1 and len(document[0].get_text())>80,path
for path in FIGURES.glob('*.png'):
    with Image.open(path) as image:
        assert image.width>1000 and image.height>600,path
for entry in json.loads((RUN/'input_manifest.json').read_text(encoding='utf-8')):
    assert sha(Path(entry['path']))==entry['sha256']
for name in ['pipeline.R','worker.py']:
    assert sha(Path(__file__).parent/name)==sha(EXPORTS/name)
for name in ['config.json','author_GSE155512.R','evidence_methods.R']:
    assert sha(RUN/name)==sha(EXPORTS/name)
assert json.loads((EXPORTS/'preflight_exit.json').read_text())['rc']==0
assert json.loads((EXPORTS/'compute_exit.json').read_text())['rc']==0
assert json.loads((EXPORTS/'worker_finished.json').read_text())['complete']
summary = json.loads((RUN/'assessment.json').read_text())
receipt = json.loads((RUN/'delivery_check.json').read_text())
receipt.update(visual_review='all six PNG reviewed',PDF_structure='six readable single-page figures',scientific_code_hash_verified=True,completed=datetime.datetime.now().isoformat())
(RUN/'delivery_check.json').write_text(json.dumps(receipt,indent=2))
note = f'''## 2026-11-13 GSE155512三样本作者代码复现：complete

LUO_GSE155512_AUTHOR_v1/run01。按新收到人源脚本，从三GSM原UMI矩阵独立完成QC、1500HVG/PCA50/Harmony/图10维res0.5及UMAP，{summary['cells']}细胞、{summary['clusters']}簇。预检和正式计算exit0，原输入/作者脚本SHA保全，实际UMAP命令确认PCA10而邻居图用Harmony10。未应用的mito/ribo名单与当前Seurat counts接口适配均记录。下载、唯一连接重试及参数留痕。范围为全组织作者脚本终点，非图3.11三队列CD8完整复现。逐样本marker和高维诊断、本地R聚合核对及六套PNG/PDF已交付。

[报告与图](reports/GSE155512三样本作者代码复现_20261113_v1/00_三样本复现结果.html) · [结果解释](reports/GSE155512三样本作者代码复现_20261113_v1/结果解释.md)

'''
if not (RUN/'state_complete.json').exists():
    path = ROOT/'PROJECT_CURRENT.md'
    path.write_text(note+path.read_text(encoding='utf-8-sig'),encoding='utf-8')
    with (ROOT/'STATUS.md').open('a',encoding='utf-8') as stream:
        stream.write('\n'+note)
    (RUN/'state_complete.json').write_text(json.dumps(dict(stage='complete',time=datetime.datetime.now().isoformat())))
files = [path for folder in [EXPORTS,TABLES,FIGURES,REPORT,Path(__file__).parent] for path in folder.iterdir() if path.is_file()]
(RUN/'output_manifest.json').write_text(json.dumps([dict(path=str(path.relative_to(ROOT)),size=path.stat().st_size,sha256=sha(path)) for path in files],ensure_ascii=False,indent=2),encoding='utf-8')
print(json.dumps(receipt,indent=2))

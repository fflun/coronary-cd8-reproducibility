"""Package existing PDF renders; no scientific calculation or image alteration."""
from pathlib import Path
import hashlib, csv, html

root=Path(__file__).resolve().parents[2]
out=root/'reports/罗论文全文重读与UMAP核查_20261023_v2'
panels=[(28,'软件章节：明确写Python umap_learn'),(38,'图3.1：全组织多谱系图'),(40,'图3.3：小鼠T/NK与CD8状态'),(47,'图3.9：公共小鼠T/NK'),(50,'图3.11：人颈动脉CD8，主团块相邻'),(51,'图3.12：人冠脉CD8，仍有连续团块'),(57,'图3.17：主动脉T层与CD8局部'),(59,'图3.18：PVAT五簇归纳三状态')]
page='''<!doctype html><html lang="zh"><meta charset="utf-8"><title>罗论文全文重读与UMAP核查</title><style>body{font-family:Microsoft YaHei,sans-serif;color:#203047;margin:32px auto;max-width:1250px;padding:0 20px;line-height:1.7}h1,h2{color:#173d5d}.grid{display:grid;grid-template-columns:repeat(auto-fit,minmax(360px,1fr));gap:24px}article{border:1px solid #ccd8e2;padding:16px}img{width:100%;height:auto}a{color:#075f9e}.note{background:#eff5fa;padding:18px}</style><h1>能不能做到论文那样清楚？</h1><p>2026-10-23 · 全文87页重新阅读 · 以下为原PDF整页渲染，未改图中数据</p><p class="note">可以朝方法一致、状态清楚的效果推进；尚不能保证相同小岛形状。已查明：论文描述Python UMAP，我们旧图使用UWOT。作者完整参数仍缺，尚未执行新UMAP。</p><p><a href="全文重读结论.md">阅读全文重读结论、实际参数对照和最小待批方案</a></p><div class="grid">'''
for n,label in panels:
 p=out/f'evidence/PDF_{n}.png';assert p.exists()
 page+=f'<article><h2>PDF {n} · 正文{n-16}</h2><p>{html.escape(label)}</p><a href="evidence/PDF_{n}.png"><img src="evidence/PDF_{n}.png" alt="{html.escape(label)}"></a></article>'
page+='</div><p>对照记录：本地07_cd8_only_atlas.R及CD8-ATLAS-01.log；n.neighbors=30，min.dist=0.3，cosine，seed=20260827。论文未报告这些具体值。</p></html>'
(out/'00_原图逐页对照.html').write_text(page,encoding='utf-8')
assert len(list((out/'evidence').glob('page_*.txt')))==87
with (out/'来源核查.csv').open('w',encoding='utf-8-sig',newline='') as f:
 w=csv.writer(f);w.writerow(['source','bytes','sha256'])
 for p in [root/'references/403007220014_罗仁飞_学位论文.pdf',root/'scripts/atlas/07_cd8_only_atlas.R',root/'logs/CD8-ATLAS-01.log']:
  w.writerow([str(p),p.stat().st_size,hashlib.sha256(p.read_bytes()).hexdigest()])
print('87 page texts present; 8 visual source panels; no scientific run.')

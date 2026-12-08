from pathlib import Path
import os,json,hashlib,html
import pandas as pd
from html.parser import HTMLParser
r=Path(__file__).resolve().parents[2];task='LUO_SIZE_MAPS_v1'
tab=r/'results/tables'/task;run=r/'results'/task/'run01';fig=r/'results/figures'/task
rep=r/'reports/数据库大小与跨队列分离对照_20261104_v1';rep.mkdir(exist_ok=True)
def relative(p):return Path(os.path.relpath(p,rep)).as_posix()
def link(p,t):return f'<a href="{relative(p)}">{t}</a>'
def image(p):return f'<img src="{relative(p)}">'
def table(name):
 d=pd.read_csv(tab/name);return d.to_html(index=False,float_format=lambda v:f'{v:.3f}')
external=r/'results/HUMAN_CD8_GSE196943_VALIDATION_01_v1/R3/remote'
src=external/'cd8/cell_metadata.csv.gz'
m=pd.read_csv(src);comp=pd.crosstab(m.cluster,m.patient);assert (comp.max(axis=1)/comp.sum(axis=1)>=.9).sum()==8
pc=pd.crosstab(m.patient,m.assay);assert (pc.gt(0).sum(axis=1)==1).all();pc.to_csv(tab/'external_patient_chemistry.csv')
comp.to_csv(tab/'external_cluster_patient.csv')
summary=pd.read_csv(tab/'size_metrics.csv').groupby(['n','method'],sort=False).agg(draws=('draw','size'),same_label_mean=('micro','mean'),min=('micro','min'),max=('micro','max')).reset_index()
content=f"""<!doctype html><html lang="zh-CN"><meta charset="utf-8"><title>为什么 CD8 聚类挨得紧</title><style>body{{max-width:1050px;margin:auto;padding:3vw;font:17px/1.75 system-ui;color:#233345}}img{{width:100%}}table{{border-collapse:collapse;font-size:15px}}td,th{{border-bottom:1px solid #d0d9e2;padding:5px 10px}}a{{color:#286488}}h1,h2{{line-height:1.4}}</style>
<h1>为什么血管 CD8 聚类挨得紧</h1><p>2026-11-04　数据库规模、二维表示、外部队列和测序深度对照 v1</p>
<p>在五个血管队列的 15,681 个细胞中，减少点数、重新生成 UMAP、改用 t-SNE，以及对同一批 4,000 个细胞从原始计数完整重跑，均未使中央主体普遍分离。主解释是部分 CD8 计算簇切分了彼此重叠的状态。来源构成、测序深度和整合会影响具体边界，仍无法把技术因素和生物变化各自的贡献精确定量。</p>
<h2>一　同一批条码，从 counts 重跑</h2>{image(fig/'04_refit4000.png')}
<p>五来源按样本批次 × 原簇近似比例抽取 4,000 个，覆盖 46 个批次。用全量拟合的空间取出它们作为对照，再用原 H30 函数从这 4,000 个细胞的 counts 重算标准化、2,000 高变基因、PCA30、Harmony、k20 图、Louvain 0.6 和 Python UMAP。两套都得到或沿用 13 个簇。原 C 标签用于公平比较，和重跑的 R 编号分别展示。高维同原簇近邻比例从 66.7% 变为 64.7%。三对簇的跨簇近邻比例均上升。固定原标签使此指标更偏向原完整模型，主要用于检验旧边界能否靠减少细胞而变清楚。一次完整抽样重跑的结果只代表该尺寸及配置。</p>{table('upstream4000.csv')}
<p>micro 是所有细胞的平均同簇近邻比例，macro 给各簇相同权重。C1_C3 等列只在对应两簇内计算跨簇近邻，两侧等权；越高表示混合越多。</p>
<h2>二　抽样量与不同降维图</h2>{image(fig/'01_size_method.png')}
<p>固定前次 CD4 敏感性分支的 Harmony30 坐标，独立用 uwot 0.2.4 重画全量、4,000 和 1,000 个细胞。每种小规模做三个分层抽样，三个抽样的 UMAP 种子相同（20260827）。每张图按该子集重新找邻居。邻居数 30、cosine、min.dist 0.3、500 轮；t-SNE 用同一批 4,000 个细胞的相同 30 维输入，Rtsne 0.17、perplexity 30、1,000 轮、内部距离为欧氏。图中“只减少点”复用原 Python UMAP 坐标。两种 UMAP 实现分别在各自对照内固定。固定 k20 在小样本中覆盖更大比例，跨样本量的比例不可直接解释为生物效应。</p>{summary.to_html(index=False,float_format=lambda v:f'{v:.3f}')}
<h2>三　另一套冠脉数据为什么看起来分得开</h2>{image(fig/'02_other_GSE.png')}
<p>GSE196943 使用已有 R3 的 9,380 个图谱标注 CD8 细胞，10 位患者，排除已知重叠的 H/I。原流程以 2,500 个 HVG、PCA30、Louvain 0.4 和 uwot 作图，无 Harmony。13 个簇中 8 个由单一患者贡献至少 90%；患者 A–D 全为 10x v2，E/F/G/J/K/L 全为 v3。患者与技术版本在此设计中无法解开，所以更清楚的岛同时携带明显的来源信息。此处复用几何，不验证本项目 C7 身份。{link(external/'context/UMAP_cell_type_level2.png','查看该队列 21,991 个细胞的分型背景图')} · {link(tab/'external_cluster_patient.csv','簇 × 患者')} · {link(tab/'external_patient_chemistry.csv','患者 × 化学版本')}</p>
<h2>四　测序深度与适合汇报的图</h2>{image(fig/'03_states.png')}
<p>右图是现有 12 个批次的原始样本聚合差值。本轮另做深度匹配。在每一对原簇的同一批次内按合并后的 RNA 总 UMI 分五档，两侧在每档均加权到较少一侧的细胞数。保留重叠权重合计每侧 ≥10 的批次，在相同批次比较匹配前后 log2(CPM+1) 的配对中位差。沿用 37 个 marker、差值绝对值 ≥0.5、同向 ≥75%、至少一侧检出率 ≥10%、至少三个批次的描述标准。C1/C3（25 批）通过数 0→0，C2/C5（28 批）0→1（PDCD1），C7/C9（11 批）16→16。后者两侧平均 log2 总 UMI 的批次内差异绝对值中位数由 0.265 降至 0.027。匹配后 C7 的 LEF1、CCR7 在 11/11 批更高，TCF7 在 10/11 批更高，C9 的 GZMK 在 11/11 批更高。这些批次均来自 GSE314596。已控制的只是总 RNA 深度，蛋白、处理应激和其他来源差异仍可能起作用。</p><p>{link(tab/'library_depth_matched_markers.csv','查看深度匹配结果')} · {link(tab/'size_metrics.csv','每次抽样的指标')} · {link(run/'subset_receipt.json','上游重跑核验')} · {link(run/'preflight.csv','本地软件版本')}</p>
<h2>方法文档、论坛及发表的同组织研究</h2>
<ul><li>UMAP 作者讨论低维映射对密度和簇边界的影响，局部断裂可能夸大细分程度。<a href="https://umap-learn.readthedocs.io/en/latest/clustering.html">UMAP 官方文档</a></li>
<li>Seurat #9310 中，用户报告两版整合流程出现不同间距。贡献者建议核对按样本存储的 counts layer 和 SCT 的处理单位。该讨论提供排查线索，未证明当前项目存在同样错误。<a href="https://github.com/satijalab/seurat/issues/9310">开发者论坛原帖</a></li>
<li>人动脉粥样硬化的斑块与配对外周血研究用 CD4/CD8 蛋白定义子集，并用表达及 TCR 克隆型解释 5,730 个 CD8 细胞的 11 个簇。入组与组织构成会改变可见状态的跨度。<a href="https://pmc.ncbi.nlm.nih.gov/articles/PMC11041750/#Fig3">原文图 3 与扩展图 6</a>。另一项人斑块研究报告血液中初始/中央记忆标记较高，斑块中部分激活标记较高。<a href="https://pmc.ncbi.nlm.nih.gov/articles/PMC7318784/">配对蛋白与转录组研究</a></li>
<li>单细胞降维比较显示二维几何会扭曲高维距离，局部近邻和细胞类别仍可提供信息。本次同看空间邻居和配对表达。<a href="https://pmc.ncbi.nlm.nih.gov/articles/PMC11446450/">方法评价</a>。GSE196943 的人冠脉来源见 <a href="https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM5905367">GEO 原始样本说明</a>。</li></ul></html>"""
page=rep/'00_结果入口.html';page.write_text(content,encoding='utf8')
class Links(HTMLParser):
 def handle_starttag(self,tag,attrs):
    for k,v in attrs:
        if k in ('src','href') and not v.startswith('https:'):assert (rep/v).resolve().is_file(),v
Links().feed(content)
a=pd.read_csv(run/'fit4000.csv');draw=pd.read_csv(run/'draw4000.csv');maps=pd.read_csv(run/'maps.csv.gz')
assert list(a.barcode)==list(draw.barcode)==list(maps.query('n==4000 and method=="UMAP"').barcode)
assert json.loads((run/'exit.json').read_text())==dict(preflight=0,science=0) and json.loads((run/'subset_receipt.json').read_text())['same_source']
(run/'delivery.json').write_text(json.dumps({'subset_source_unchanged':True,'barcodes_exact':True,'figures':4,'report':str(page.relative_to(r)),'links_checked':True,'table_hashes':{v.name:hashlib.sha256(v.read_bytes()).hexdigest() for v in tab.glob('*.csv')}},ensure_ascii=False,indent=2),encoding='utf8')
entry='## 2026-11-04 数据库规模与跨队列分离对照已完成\n\nLUO_SIZE_MAPS_v1。复用 15,681 个细胞，完成固定空间下 4,000/1,000 个细胞各三次抽样、t-SNE，以及 4,000 个细胞独立从 counts 重跑。相同条码的高维同原簇近邻比例 66.7%→64.7%。GSE196943 既有图 13 簇中 8 簇单一患者占比至少 90%。批次内深度匹配后 C7/C9 仍有 16/37 个 marker 达到描述标准。4 图、参数、表格及回执独立交付。\n\n[报告与图]('+page.relative_to(r).as_posix()+')\n\n'
for name in ['PROJECT_CURRENT.md','STATUS.md']:
 path=r/name;raw=path.read_bytes();entryb=entry.encode()
 if entryb in raw:continue
 archive=run/'administrative_before_closeout';archive.mkdir(exist_ok=True);(archive/name).write_bytes(raw)
 bom=b'\xef\xbb\xbf' if raw.startswith(b'\xef\xbb\xbf') else b''
 tmp=path.with_suffix('.size_maps.tmp');tmp.write_bytes(bom+entryb+raw[len(bom):] if name=='PROJECT_CURRENT.md' else raw+b'\n\n'+entryb)
 assert path.read_bytes()==raw;os.replace(tmp,path)
print('PASS')

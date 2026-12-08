from remote import root,transport
import numpy as np,pandas as pd, json,html,hashlib
from pathlib import Path
task='LUO_CD4_BOUNDARY_v1'; t=root/'results/tables'/task;e=transport.RUN/'exports';f=root/'results/figures'/task
r=root/'reports/CD4疑似混入与聚类边界对照_20261104_v1';r.mkdir(exist_ok=True)
geo=pd.read_csv(t/'common_cell_boundary.csv');markers=pd.read_csv(t/'matched_marker_effects.csv');labels=pd.read_csv(t/'old_new_labels.csv',index_col=0)
assert int(labels.values.sum())==15681 and json.loads((e/'done.json').read_text())['source_unchanged']
assert json.loads((e/'compute_exit.json').read_text())['rc']==0
rows=[]
for p,g in geo.groupby('pair',sort=False):
    allg=g[g.batch=='ALL'].iloc[0]; sample=g[g.batch!='ALL'];mk=markers[(markers.pair==p)&markers.passes]
    rows.append([p,f'{100*allg.original:.2f}% → {100*allg.refit:.2f}%',f'{(sample.change<0).sum()} / {len(sample)}',f'{100*sample.change.median():+.2f}',f"{(mk.arm=='baseline').sum()} → {(mk.arm=='filtered').sum()}"])
table=pd.DataFrame(rows,columns=['原标签','两簇间跨界近邻比例','跨界比例下降的批次数','批次配对变化中位数（百分点）','37 个 marker 通过数']).to_html(index=False,border=0)
head='疑似 CD4 混入对 CD8 聚类边界的影响'
cross=labels.loc[['C1','C3','C2','C5','C7','C9']].copy()
def link(file,title):
    import os
    return '<a href="'+Path(os.path.relpath(file,r)).as_posix()+'">'+title+'</a>'
def img(name):return f'<img src="../../results/figures/{task}/{name}">'
body=f"""<!doctype html><html lang="zh-CN"><meta charset="utf-8"><title>{head}</title><style>body{{max-width:1060px;margin:auto;font:17px/1.75 system-ui;color:#23354a;padding:3vw}}h1,h2{{line-height:1.4}}table{{border-collapse:collapse;width:100%;font-size:15px}}td,th{{padding:7px;border-bottom:1px solid #d0d9e2;text-align:center}}img{{width:96%}}a{{color:#245a90}}small{{color:#52657b}}</style><h1>{head}</h1><small>2026-11-04　独立敏感性分析 v1　五个既有人血管队列</small>
<p><strong>只排除 642 个疑似 CD4 细胞后，三个重点边界的高维跨簇邻居比例均略升，中央主体仍相连。</strong> 对 C7 保留记忆归巢候选解释。原 C7 保留者的 90.6% 进入 R7，R7 的 89.4% 来自 C7。C9 中 75.3% 进入 R0，却只占 R0 的 7.5%，宜作为效应相关边界描述。C1/C3、C2/C5 可在汇报主图共享效应相关宽状态，原编号保留用于展示细分差异。两个拟合只支持本次敏感性判断，无等量随机剔除对照，不把小幅变差归因为 CD4 身份。</p><h2>同一批细胞在两次拟合中的位置</h2><p>左图的上游分析使用原来的 16,323 个细胞，右图从 RNA counts 独立重跑，只暂时排除主队列中的 642 个疑似 CD4 细胞。两图均显示共同保留的 15,681 个细胞，并沿用原 H30 簇的颜色。各图坐标独立，点间绝对距离不可跨图比较。</p>{img('common_cells.png')}
<h2>哪些边界有表达证据</h2>{table}
<p>高维指标固定原簇和两版共同的条码，在每一对目标簇内找 Harmony 30 维欧氏距离最近的 20 个细胞（小样本最多 n−1），先分别计算两侧近邻落到对方的比例，再取等权平均。比例下降表示这一对在该空间更容易区分。批次内另行计算，两簇在过滤后均至少 10 个细胞才纳入。</p>
<p>表达比较使用固定原簇和相同的可评估批次，统计每个批次内两侧原始 RNA 聚合计数的 log2(CPM+1) 差。原描述标准为至少 3 个批次、中位差绝对值 ≥0.5、同向比例 ≥75%、至少一侧检出率 ≥10%。前后 marker 的改变来自剔除造成的细胞组成变化。共同细胞的原始 counts 与原簇标签相同。表中的计数只覆盖预设的 37 个 marker。</p>
{img('C7_C9_markers.png')}<p>C7/C9 的 12 个可评估批次全部来自 GSE314596。LEF1、CCR7 在 12/12 个批次中 C7 更高，TCF7 在 11/12 个批次中 C7 更高，GZMK、NKG7 在 12/12 个批次中 C9 更高。IL7R 在两侧均可表达，单独区分能力有限。这里的证据支持记忆归巢与效应程序的相对差异，功能性干细胞身份及跨供者疾病效应仍待验证。</p>
<h2>找到的入口问题</h2><p>独立蛋白导出与原运行的条码逐一相符。在 GSE314596 的 13,330 个细胞中，642 个满足总 ADT UMI ≥50、CD4 CLR ≥1.5 且 CD8A CLR &lt;1。26 个批次的候选细胞 CD4、CD8A 蛋白中位数分别更接近同批次 CD4 参照。其他四队列缺这套蛋白对照。上游 counts 中存在 CD4 基因行，但入组选定的全部细胞均为零，原 KEEP 规则已排除了检出 CD4 RNA 的细胞。</p>
<p>611/642 个候选双未检出 CD8A/B RNA，全部来自早期 0/2/4/11 核心簇；这些簇允许有两个 T 谱系标记的细胞入组，即使 CD8A/B 均未检出。在原 H30 的 C0、C1、C3 分别找到 170、159、124 个候选，C7、C9 分别为 18、17 个。蛋白支持入口复核，逐细胞身份仍有不确定性。</p>
<h2>新聚类与真实 RNA 表达</h2>{img('refit_markers.png')}<p>每个基因单独按其表达第 99 百分位封顶显示，灰点为未检出。</p><h2>复算后的簇对应关系</h2><p>下表是共同细胞的交叉计数。C 为原标签，R 为独立重新聚类后的编号。</p>{cross.to_html(border=0)}
<h2>方法与核验</h2><p>复用已完成 H30 作为全细胞对照。另一版重新计算 LogNormalize（10,000）、2,000 HVG、Scale、PCA30、Harmony(sample_batch)、k20 图、Louvain 0.6 和 Python UMAP（30 邻居、min.dist 0.3、cosine、500 轮），种子 20260827。真实运行使用原 H30 pipeline 中同一组分析函数。顺序执行，4 CPU、24 GiB。240 细胞预检通过；首轮真实运行在 UMAP 近邻搜索出现线程错误。补回与父任务一致的 4 核 CPU 绑定后，以 4,500 个合成点验证大数据近邻路径，再完成真实重跑。原对象 SHA-256 前后相符。</p>
<p>{link(t/'common_cell_boundary.csv','各批次边界')}　{link(t/'matched_marker_effects.csv','全部 37 个 marker')}　{link(t/'protein_reference_by_batch.csv','蛋白与样本参照')}　{link(t/'candidate_entry_origin.csv','候选的入口来源')}　{link(e/'resolved_config.json','H30 参数')}　{link(e/'done.json','完成回执')}</p></html>"""
(r/'00_对照结果.html').write_text(body,encoding='utf-8')
print(r)


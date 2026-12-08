from pathlib import Path
import json
import pandas as pd
ROOT=Path(__file__).resolve().parents[2];RUN=ROOT/'results/LUO_UPSTREAM_RECOMPUTE_v1/run01';D=RUN/'remote';REPORT=ROOT/'reports/罗论文独立重算_20261023_v1'
m=json.loads((D/'comparison_metrics.json').read_text());ctx=pd.read_csv(D/'cell_comparison.csv');nei=pd.read_csv(D/'neighbor_comparison_summary.csv')
counts=ctx.groupby('new_cluster').size();cross=pd.crosstab(ctx.working_cluster,ctx.new_cluster)
old10=int(cross.loc['SNN_WORK_10'].sum());overlap=int(cross.loc['SNN_WORK_10','LUO_V1_C9']);new9=int(counts['LUO_V1_C9'])
obj=json.loads((D/'scientific_objects_manifest.json').read_text())[-1]
rows='\n'.join(f'|{c}|{counts[c]:,}|' for c in sorted(counts.index,key=lambda s:int(s.split('C')[-1])))
report=f'''# 罗论文方法独立上游重算：执行结果

2026-10-23；LUO_UPSTREAM_RECOMPUTE_v1/run01。**环境预检、真实计算和数值对照均已完成并正常退出。** 新版本独立保存，旧结果未覆盖。先看[新旧图入口](00_新旧图对比.html)。

## 实际得到什么

同一批16,323个KEEP CD8细胞，旧版15簇变为新版13簇。新坐标的方向、局部形状和分群边界有明显变化，但大部分簇依然相邻；没有整体变成彼此远离的小岛。新C8、C11、C12所在的离散区域，在旧图也有对应结构，不能说它们全是重算新发现的分离群。

这是从RNA原始计数重新计算LogNormalize→2,000个HVG→缩放→30PC→Harmony→新NN/SNN→Louvain→Python UMAP的实际结果，既没有复用旧嵌入代替本次计算，也没有通过挪动点坐标制造间距。新旧数据点大小、透明度和绘图顺序一致，每幅图坐标轴等比例；面板范围分别适配自身坐标，**不把两套UMAP坐标的绝对数值距离直接相减比较**。旧簇标签重叠处只调整文字位置并加引线，不改变数据点。

“marker是否严格按论文”要区分聚类和注释：这次聚类输入是重新选出的2,000个HVG，论文相关marker用于解释新簇的表达，未把几个marker指定为聚类输入。本轮尚未给13簇正式套用naive/TCF7hi/TCF7lo标签。此前的群10注释和功能结果仍属于旧分区。

## 定量对照

|项目|结果|含义|
|---|---|---|
|细胞/基因|16,323 / 13,777，两版相同|继承既有QC及CD8入口，保持counts|
|来源及样本批次|5个既有来源、{ctx.sample_batch.nunique()}个sample_batch|sample_batch不是已确认的独立供者数|
|计算簇数|旧15 → 新13|同样固定resolution=0.6，不强求相同簇数|
|HVG|旧3,000 → 新2,000，共享{m['shared_HVGs']:,}|本次2,000个均落在旧3,000列表中|
|分群ARI|{m['adjusted_rand_index']:.6f}|标签对应有实质变化；不是准确率或优劣评分|
|分群NMI|{m['normalized_mutual_information']:.6f}|描述分区共享信息|
|30维Harmony空间k20邻居重叠|均值{100*m['k20_harmony_neighbor_overlap_mean']:.2f}%，中位数{100*m['k20_harmony_neighbor_overlap_median']:.1f}%|在各自空间重新找精确Euclidean近邻，去除自身；不是比较2D图距离|
|同sample_batch邻居比例|旧7.45% → 新8.12%|细胞级描述量，无供者级推断|
|同来源邻居比例|旧75.41% → 新83.83%|新版更偏同来源邻近，不能称批次校正更好|

所有比例的分母是同一16,323个细胞各自的20个邻居，再按细胞平均。来源组成极不平衡：GSE314596为13,330个（81.66%），其余来源合计2,993个。来源差异也可能包括组织、疾病和技术差异，不能单凭邻居比例把变化全部归为技术批次，亦不能宣称批次完全消除。新C4有1,159/1,390个细胞来自GSE198750，提示解释该区域时需要结合来源。

旧群10全分区在本次输入中为**{old10}个细胞**，其中{overlap}个进入新C9（{overlap/old10:.1%}），其余分散到其他新簇；新C9共{new9}个细胞，来自旧群10的比例为{overlap/new9:.1%}。因此“新C9=旧群10”不成立。这里使用旧分区的完整成员数，不能与后续另设筛选条件的候选名单分母混用。

|新簇|细胞数|
|---|---:|
{rows}

## 论文对齐和本地适配

论文已明确LogNormalize、2,000HVG、前30PC、Harmony和R调用Python UMAP的方向。本次落实这些步骤。论文没有给完整邻居图、聚类、UMAP数值，也没有澄清聚类在Harmony之前还是之后；本次按用户授权预先采用合理设置并记录，详见[参数与作者待确认项](参数与作者待确认项.md)及[冻结配置](../../results/LUO_UPSTREAM_RECOMPUTE_v1/run01/resolved_config.json)。

核心设置：sample_batch整合；新Harmony前30维建SNN（k20，prune=1/15）；Louvain resolution=0.6；Python UMAP邻居30、cosine、min.dist=0.3、spread=1、500epochs；seed=20260827。不扫描参数挑选分离程度最大的图。多个方法和软件条件共同变化，本轮不能把变化单独归因于Python UMAP或HVG数。

按用户最新授权使用Seurat5.6.0、Harmony2.0.5、umap-learn0.5.12。Seurat及缺失依赖RcppThread2.4.0装入任务私有库；复用现有R4.5.3、Python3.12.3及已验证的共享/私有依赖，未升级共享环境。全部实际依赖、加载路径、sessionInfo、Python版本和方法源码已收取。1个R执行worker、4CPU总亲和性上限、Harmony/BLAS最多4线程、Python UMAP单线程、24GiB内存上限；阶段串行以避免重复加载大对象。

## 环境、执行与保全证据

预检先使用2,500基因×240模拟细胞完成相同全链，验证归一化数值、2000HVG/30PC、NN/SNN语义、UMAP有限值与顺序、保存读回；预检没有读取真实研究对象。实际计算绑定通过预检的脚本和配置SHA，随后才读取原RDS一次。真实计数核为稀疏、非负整数；创建只带counts/metadata的新对象，检查没有继承旧graph/reduction。

正式计算exit=0；Harmony在4次迭代后报告收敛，不能据此宣称批次消除。新SNN为对称加权图，非零1,106,001个；新NN非零326,460个，k=20。新UMAP完成500epochs。后续邻居/分群比较exit=0。原RDS运行前后SHA均为`52cf5371482f82c5d12d9af7dd782252395f3ef00e100611893b40808a134634`，新对象的RNA counts哈希与输入一致。

技术故障均已解决并保留日志：旧版本计划在依赖检查时停止，未安装旧Seurat、未启动科学计算；新版本缺RcppThread后从官方源安装到私有库，载入和模拟链路通过。一次状态查询SSH在认证前被远端关闭，等待60秒后的唯一重试成功，后台科学任务未重启。此前探针使用非导出Harmony符号及DESCRIPTION换行解析错误属于接口/解析修复，未改变科学参数。

本地收取87个小型导出/脚本/日志/回执，逐文件SHA校验通过。完整RDS保存在服务器独立目录，未重复下载：

`{obj['path']}`

大小{obj['bytes']:,} bytes；SHA256 `{obj['sha256']}`。另保留UMAP前的graph检查点。对象中的旧working_cluster、旧UCell等metadata仅用于历史追踪，不代表本次对新簇重评分或重新注释。

## 交付及如何读图

1. [01 四图对照](../../results/figures/LUO_UPSTREAM_RECOMPUTE_v1/01_新旧聚类与UMAP四图对照.png)：上排各自新旧簇；下排固定旧15簇颜色，区分布局改变与重新分群。
2. [02 主图对照](../../results/figures/LUO_UPSTREAM_RECOMPUTE_v1/02_新旧主图.png)、[03 来源分布](../../results/figures/LUO_UPSTREAM_RECOMPUTE_v1/03_来源分布对照.png)、[04 旧新群对应](../../results/figures/LUO_UPSTREAM_RECOMPUTE_v1/04_旧新群对应.png)。新旧同编号并非同一群。
3. [05 六marker表达](../../results/figures/LUO_UPSTREAM_RECOMPUTE_v1/05_六marker新旧表达对照.png)：同一表达值在两套坐标中投影，左右色标一致；[06 多marker概览](../../results/figures/LUO_UPSTREAM_RECOMPUTE_v1/06_新簇多marker概览.png)展示22个marker，新C7的TCF7/LEF1/SELL/CCR7相对突出，新C9也有记忆相关表达；这些是描述，不足以确证干细胞样身份。
4. [07 新UMAP单图](../../results/figures/LUO_UPSTREAM_RECOMPUTE_v1/07_新UMAP单图.png)。每张图都有PDF版本；正式CSV位于`results/tables/LUO_UPSTREAM_RECOMPUTE_v1/`，逐细胞marker表达大表留在本次run01/remote。

**已验证**：环境全链、唯一固定配置的真实重算、输入/原对象保全、新旧分区和邻居对照、marker均值及表达比例。数字与图件的一致性详见[交付核验回执](交付核验回执.json)，图面检查见[图件检查](图件检查.md)。

**待验证**：作者未报告的完整参数及各图实际调用；哪项改变具体导致布局变化；13个新簇的正式生物学注释和跨来源可靠性。漂亮或分离的UMAP不是这些问题的验证。

**后续计划（未执行）**：如需继续，先结合新簇marker、来源和旧标签对应评估注释，再决定是否替换主分析。本次不自动更换旧主结果，不开展新DE/富集、疾病检验或新队列。

建议下一步指令：**“先看固定旧标签的对照图和新簇marker，评估新旧版本的解释差异，暂不替换旧主结果。”**
'''
(REPORT/'执行结果.md').write_text(report,encoding='utf-8')
# Put the supported takeaway at the top of the browsable artifact as well.
p=REPORT/'00_新旧图对比.html';html=p.read_text(encoding='utf-8')
needle='<p>本版按论文明确步骤'
takeaway='<p><strong>实际结果：</strong>布局改变，但多数主簇仍相邻，未整体成为远离的小岛。ARI=0.481；同来源k20邻居比例75.4%→83.8%，不能据此认定新版更正确。旧群10的245个细胞中132个进入新C9，不能直接沿用旧群10的注释或功能结论。</p>'
assert needle in html
html=html.replace(needle,takeaway+needle,1);p.write_text(html,encoding='utf-8')
print('REPORT_WRITTEN')

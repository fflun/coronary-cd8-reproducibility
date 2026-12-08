from pathlib import Path
import json,html
import numpy as np,pandas as pd
ROOT=Path(__file__).resolve().parents[2];RUN=ROOT/'results/LUO_SAMPLE_UPSTREAM_v1/run01';D=RUN/'remote';T=ROOT/'results/tables/LUO_SAMPLE_UPSTREAM_v1'
REP=ROOT/'reports/代表样本独立上游对照_20261026_v1';REP.mkdir(exist_ok=True,parents=True)
sel=pd.read_csv(D/'selected_samples.csv');met=pd.read_csv(D/'highdim_and_UMAP_metrics.csv');ov=pd.read_csv(D/'neighbor_graph_changes.csv');pairs=pd.read_csv(D/'fixed_boundary_silhouettes.csv');co=pd.read_csv(D/'program_neighbor_coherence.csv');dep=pd.read_csv(D/'depth_first10_correlations.csv')
arms=['LOCAL','GLOBAL_PCA','GLOBAL_HARMONY'];summary=sel[['sample_id_run','sample_batch','n','LUO_V1_C7','LUO_V1_C9']].copy()
for a in arms:summary=summary.merge(met[met.arm.eq(a)][['sample_id_run','n_new_clusters']].rename(columns={'n_new_clusters':a+'_clusters'}),on='sample_id_run')
up=json.loads((D/'upstream_complete.json').read_text());hvg={z['sample_id_run']:z['HVG_overlap'] for z in up['samples']};summary['HVG_overlap_with_global']=summary.sample_id_run.map(hvg);summary.to_csv(T/'sample_comparison_summary.csv',index=False)
program=co.pivot_table(index=['sample_id_run','program'],columns='arm',values='relative_dispersion');program['Harmony_minus_globalPCA']=program.GLOBAL_HARMONY-program.GLOBAL_PCA;program.to_csv(T/'program_paired_changes.csv')
bp=pairs[pairs.evaluable].pivot(index=['sample_id_run','pair'],columns='arm',values='silhouette');bp['Harmony_minus_globalPCA']=bp.GLOBAL_HARMONY-bp.GLOBAL_PCA;bp.to_csv(T/'boundary_paired_changes.csv')
stats=dict(neighbor_overlap_medians=ov.groupby(['arm_a','arm_b']).neighbor_overlap.median().to_dict(),local_cluster_range=[int(met.loc[met.arm.eq('LOCAL'),'n_new_clusters'].min()),int(met.loc[met.arm.eq('LOCAL'),'n_new_clusters'].max())])
statjson=dict(neighbor_overlap_medians={a+'__'+b:float(v) for (a,b),v in stats['neighbor_overlap_medians'].items()},local_cluster_range=stats['local_cluster_range'],HVG_overlap_range=[int(min(hvg.values())),int(max(hvg.values()))],samples=8,cells=5595,UMAPs=24)
(RUN/'result_summary.json').write_text(json.dumps(statjson,indent=2),encoding='utf-8')
def mdtable(df):
 def fmt(x):return f'{x:.3f}' if isinstance(x,(float,np.floating)) else str(x)
 return '| '+' | '.join(df.columns)+' |\n| '+' | '.join(['---']*len(df.columns))+' |\n'+'\n'.join('| '+' | '.join(fmt(x) for x in row)+' |' for row in df.itertuples(index=False,name=None))
table=summary[['sample_id_run','sample_batch','n','LOCAL_clusters','GLOBAL_PCA_clusters','GLOBAL_HARMONY_clusters']].rename(columns={'sample_id_run':'编号','sample_batch':'样本','n':'细胞数','LOCAL_clusters':'独立上游簇数','GLOBAL_PCA_clusters':'全局PCA簇数','GLOBAL_HARMONY_clusters':'全局Harmony簇数'})
pt=bp.xs('LUO_V1_C7__LUO_V1_C9',level='pair').reset_index()[['sample_id_run']+arms+['Harmony_minus_globalPCA']]
text='''# 代表样本独立重跑：分离主要受哪一步影响？

2026-10-26｜第二步已实际完成。8个sample_batch、3来源、5595个既有CD8细胞；24套固定参数UMAP。样本各自从counts重做HVG2000、Scale、PCA30，再与全局PCA、全局Harmony的同样本子集比较。未改变细胞名单、正式注释或旧结果，未启动第三步状态整理。

## 当前结论

没有出现“各样本本来普遍分成清楚的岛，经过Harmony才被挤在一起”的结果。完全不使用Harmony的独立上游路线也保留连续主团块；少数状态可在边缘形成突出或小岛。现有证据不支持把中央主体拥挤主要归因于Harmony，更不支持仅凭图紧认定整批原始数据低质。

本次更明确地定位到两点：第一，选择全局还是样本自身的特征、缩放和PCA，对样本内邻域的影响较大；第二，深度/应激及多个CD8表达程序在样本内部仍然重叠，很多计算边界没有成为独立孤岛。后一点尚不能全部解释为真实生物连续谱，也不能用来排除更早的质控问题。

## 已验证：不整合并没有普遍分开

'''+mdtable(table)+'''

这些是相同resolution0.6在不同样本/空间得到的临时簇数，不是已认证细胞类型数。单样本细胞量较少、状态覆盖不全，不能因为单样本只有1–5簇就据此决定全图13簇必须合并。

S01/S02/S05等可看到C7记忆区域和部分小群，但主体仍相连；S03/S04较小样本独立重跑没有获得更清楚的旧簇边界。S07的细胞毒区域在全局PCA/Harmony下反而更清楚。S08只有212细胞，独立路线在固定分辨率下为1簇，是信息量/方法设置受限的结果，不证明样本只有一种生物状态。

![样本1至4](../../results/figures/LUO_SAMPLE_UPSTREAM_v1/01_三路线旧簇固定颜色.png)
![样本5至8](../../results/figures/LUO_SAMPLE_UPSTREAM_v1/02_三路线旧簇固定颜色.png)

## 已验证：全局特征选择与Harmony的贡献不同

- 样本独立HVG2000与全局HVG2000仅重合662–1059个，即33.1%–53.0%。LOCAL与GLOBAL_PCA同时改变特征集合、缩放及PCA基底，因此是组合影响，不能进一步只归因于HVG。
- LOCAL→GLOBAL_PCA：同样本高维20近邻重叠率中位数30.63%。GLOBAL_PCA→GLOBAL_HARMONY：81.34%。两者均在同一批样本细胞内计算。它们说明邻域变化幅度，不直接给算法排优劣；跨样本邻接变化不包含在本指标内。
- 以旧C0–C12标签评价，高维轮廓系数中位数为LOCAL -0.013、GLOBAL_PCA 0.038、GLOBAL_HARMONY 0.053。旧标签由全局Harmony产生，对其有内在偏向，不能把该表当作独立验证。LOCAL自己分的标签，其自身高维轮廓系数中位数也仅0.040（7个多簇样本；S08为单簇不可计算），未显示普遍强烈分离。

不依赖旧簇名称的连续记忆程序近邻诊断也没有显示Harmony使其整体崩溃：近邻表达差异/同样本随机配对差异的中位数为LOCAL 0.812、GLOBAL_PCA 0.743、GLOBAL_HARMONY 0.749，越低表示相应程序在邻域内越一致。该指标使用的基因可能参与过PCA，不是完全独立外部验证；没有设置“合格”阈值。

## 不能说Harmony完全没有局部影响

固定旧C7/C9成员，在每侧≥10细胞的5个主来源样本里，高维二分类轮廓系数如下：

'''+mdtable(pt.rename(columns={'sample_id_run':'样本','Harmony_minus_globalPCA':'Harmony减全局PCA'}))+'''

4/5样本的C7/C9边界在Harmony后有所减弱，1/5增强；全局PCA中位数0.220、Harmony0.213。变化最大的是S01，约-0.069。因此应保留“部分边界受整合影响”的结论，但它不足以解释所有主体拥挤。独立LOCAL并未普遍超过全局PCA或Harmony。此处仍用旧标签，只作为指定边界的描述比较，不当作真值认证。

## marker和样本支持

独立LOCAL路线中，S01的L3、S02的L3、S04的L1、S05的L4同时满足TCF7、LEF1、CCR7相对该样本其余细胞的描述性富集条件（聚合log2CPM差≥0.5、簇内检出≥10%，比较两侧各≥20细胞）。S03仅见TCF7/CCR7达到该条件，LEF1未达到。这里是4个sample_batch的内部重复，不宣称4位独立患者或独立队列。

这些结果支持记忆相关表达程序不是由Harmony凭空创造的。它们不等于功能性干细胞样群；三基因簇水平富集也不表示每个细胞同时表达三者。第二/第三来源的旧C7只有3–6细胞，未达到本次C7边界评估门槛，不能用它们证明跨队列重复。

其他临时簇常共享GZMK、CCL5等表达，部分差异伴随FOS/JUN等应激或激活信号。主来源有较清楚的记忆—效应方向，但大团内进一步划分仍应依赖多marker、样本一致性和技术因素，而不能仅依赖簇号。

![记忆程序](../../results/figures/LUO_SAMPLE_UPSTREAM_v1/03_记忆程序固定表达对照.png)
![独立簇marker](../../results/figures/LUO_SAMPLE_UPSTREAM_v1/05_独立簇marker.png)

## 深度与技术限制仍存在

LOCAL前10维与检测基因数的最大绝对Spearman相关在8个样本中为0.498–0.819；全局Harmony为0.537–0.686。S03/S08在独立LOCAL空间中反而有更强的深度关联。深度可能同时反映细胞RNA量和技术捕获差异，不能直接据此删细胞、回归变量或宣称数据质量差。

应激程序的邻域一致性在各路线中也存在，说明它是结构的一部分；本轮没有区分体内激活与样本处理应激。第一步已削弱“大量记忆CD8被漏选”的解释，本轮又削弱“Harmony单独造成整体拥挤”的解释，但尚未把真实状态连续性与技术连续性完全分开。

![高维诊断](../../results/figures/LUO_SAMPLE_UPSTREAM_v1/04_程序与深度的高维对照.png)

## 建议下一步

停止以出现更多孤岛为目标继续调UMAP或删细胞。现有证据更适合进入第三步的独立展示预览：以有重复marker支持的主要表达状态组织图，再保留有证据的细分；不把13个计算簇都当作13种独立类型，也不按本次单样本簇数自动合并。若主张某个细边界具有新生物学意义，再对该边界提出有针对性的补证。

第三步本次未启动，正式注释和旧图保持不变。

## 复现、验证与边界

- 实际环境：Seurat5.6.0；umap-learn0.5.12；两worker各1线程，总4CPU/24GiB。正式计算前两个240细胞合成样本通过全链预检。
- 首次预检中合成基因名含下划线，被Seurat自动改写，触发一致性失败；改为兼容命名后预检通过，失败文件保留。没有为修此问题改真实基因名或科学参数。
- 真实8样本counts和成员保全，归一化marker与父对象差异全部为0；父RDS及counts前后哈希一致。24套UMAP及高维指标实际生成，正式阶段exit0、无stderr。
- Windows SSH客户端个别收尾异常；均有完整JSON及远端exit0证据，已记录本地非零码并核实，没有重复启动科学任务。
- 不做临床分组推断、供体级统计或新的双细胞/环境RNA校正；未纳入入口HOLD细胞；没有安装或升级共享环境。
- 8样本是按预设条件挑选的代表性诊断，不是随机抽样，也不覆盖全部49个样本。两小来源没有单样本≥200细胞，未作独立上游。
- 样本对象保存在远端本任务samples/S01–S08/sample_comparison.rds；UMAP坐标、marker、参数和日志已归档到本地独立目录。

[设计与全部参数](设计与参数.md) · [样本汇总](../../results/tables/LUO_SAMPLE_UPSTREAM_v1/sample_comparison_summary.csv) · [高维与二维指标](../../results/tables/LUO_SAMPLE_UPSTREAM_v1/highdim_and_UMAP_metrics.csv) · [边界配对变化](../../results/tables/LUO_SAMPLE_UPSTREAM_v1/boundary_paired_changes.csv) · [程序配对变化](../../results/tables/LUO_SAMPLE_UPSTREAM_v1/program_paired_changes.csv)

证据等级：计算、图形目视、marker/深度描述及输入保全已验证；连续结构的生物与技术贡献、功能身份及跨来源重复仍待验证；第三步状态整理仍是建议计划。
'''
(REP/'结论与证据.md').write_text(text,encoding='utf-8')
figures=json.loads((RUN/'render_complete.json').read_text(encoding='utf-8'))['figures']
page='<!doctype html><html lang="zh-CN"><meta charset="utf-8"><title>代表样本独立上游对照</title><style>body{font:17px/1.7 "Microsoft YaHei",sans-serif;max-width:1180px;margin:36px auto;padding:0 24px;background:#f7f9fa;color:#243641}h1{font-size:30px}section{padding:22px;background:white;border-radius:12px;margin:18px 0}img{width:100%;height:auto}table{border-collapse:collapse;width:100%;font-size:14px}td,th{border-bottom:1px solid #dbe2e6;padding:7px;text-align:left}a{color:#087b91}.note{color:#5c6c76}</style><h1>第二步完成：代表样本独立上游对照</h1><p class="note">2026-10-26 · 8个sample_batch / 3来源 / 5595个固定细胞 · 24套UMAP</p><section><b>不用Harmony，样本内独立重跑也没有普遍分成清楚的岛。</b><p>整体拥挤不能主要归咎于Harmony。样本局部与全局特征选择影响更大；部分C7/C9边界仍会受Harmony削弱。记忆程序在多个独立样本重跑中保留，深度和应激相关结构也仍存在。</p><p>这不等于证明所有连续性都是生物学，也不证明整批数据低质。正式名单、注释和旧图保留，第三步尚未启动。</p><a href="结论与证据.md">完整结论与限制</a> · <a href="设计与参数.md">设计与参数</a></section><section>'+table.to_html(index=False,escape=True)+'</section>'
for name in figures:page+=f'<section><h2>{html.escape(name[3:])}</h2><a href="../../results/figures/LUO_SAMPLE_UPSTREAM_v1/{name}.pdf">PDF</a><img src="../../results/figures/LUO_SAMPLE_UPSTREAM_v1/{name}.png" alt="{html.escape(name)}"></section>'
page+='<section><a href="../../results/tables/LUO_SAMPLE_UPSTREAM_v1/highdim_and_UMAP_metrics.csv">指标明细</a> · <a href="../../results/tables/LUO_SAMPLE_UPSTREAM_v1/sample_comparison_summary.csv">样本汇总</a> · <a href="../../results/tables/LUO_SAMPLE_UPSTREAM_v1/boundary_paired_changes.csv">边界变化</a></section></html>'
(REP/'00_对照结果.html').write_text(page,encoding='utf-8');print('REPORT_WRITTEN')

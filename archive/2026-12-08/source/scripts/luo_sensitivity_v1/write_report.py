"""Write source-backed conclusions after all compute receipts and visual review."""
from pathlib import Path
import json
import pandas as pd
ROOT=Path(__file__).resolve().parents[2];R=ROOT/'reports/上游PC与SCT_RPCA对照_20261023_v1';D=ROOT/'results/LUO_UPSTREAM_SENSITIVITY_v1/run01/remote';T=ROOT/'results/tables/LUO_UPSTREAM_SENSITIVITY_v1'
g=pd.read_csv(T/'branch_summary_metrics.csv').set_index('branch');con=pd.read_csv(D/'matched_contrasts.csv').set_index('contrast')
wg=pd.read_csv(T/'within_group_change_summary.csv');marker=pd.read_csv(D/'marker_cluster_summary.csv');audit=json.loads((D/'SCT_model_audit.json').read_text());warn=json.loads((T/'SCT_warning_summary.json').read_text())
names=['原Harmony30','重算Harmony30','Harmony40','Harmony50','来源Harmony30','LN＋来源RPCA30','SCT＋来源RPCA30','SCT＋来源RPCA40','SCT＋来源RPCA50'];ids=g.index.tolist()
take=json.loads((R/'结论要点.json').read_text(encoding='utf-8'))
def table(headers,rows):return '|'+ '|'.join(headers)+'|\n|'+'|'.join(['---']*len(headers))+'|\n'+'\n'.join('|'+ '|'.join(map(str,r))+'|' for r in rows)+'\n'
parts=['# 固定细胞的上游对照：结论与证据\n\n2026-10-23 · LUO_UPSTREAM_SENSITIVITY_v1/run01\n', '**'+take['lead']+'**\n']
parts.extend(p+'\n' for p in take['paragraphs']);parts.append('**'+take['recommendation']+'**\n')
parts.append('## 1. 已验证：真正重跑了哪些环节\n\n同一16,323细胞、13,777基因、49个sample_batch、5来源，未重新筛细胞或改变原注释。原始counts和父RDS前后SHA相同；正式R流程只读父对象一次。9个分支使用固定resolution=.6和相同UMAP参数，不按图挑种子。新增簇编号只用于本轮比较。\n')
parts.append('环境先以708个模拟细胞完成LN/SCT、RPCA、30/40/50维聚类和双进程UMAP预检，之后才读取研究对象。R4.5.3、Seurat5.6.0、Harmony2.0.5、sctransform0.4.3、umap-learn0.5.12；总4CPU/24GiB，UMAP两个worker各单线程。复用私有环境，没有升级共享环境。实际版本、路径及源码快照随导出保存。\n')
parts.append('小样本方案：保留所有细胞及原sample_batch标签，将RPCA整合层设为5个来源；最小来源48细胞。锚点使用30维，官方接口返回50维，后续分别取30/40/50维构图/聚类。不是逐样本RPCA，也不是50维局部锚点拟合。这个方案是保留细胞前提下可运行且可解释的适配，不是已经证明的数学最优方案。\n')
parts.append('## 2. 核心数值\n')
rows=[]
for name,k in zip(names,ids):
 x=g.loc[k];rows.append([name,int(x.new_clusters),f'{x.silhouette_original_labels:.4f}',f'{x.silhouette_branch_labels:.4f}',f'{x.same_dataset:.2%}',f'{x.same_sample_batch:.2%}',f'{x.sample_profile_median:.3f}',f'{x.RNA_neighbor_difference:.3f}'])
parts.append(table(['分支','簇数','旧标签轮廓','本分支标签轮廓','同来源近邻','同批次近邻','marker批次相关中位数','marker邻域差异'],rows))
parts.append('轮廓系数和邻居在各自高维空间计算，k20、Euclidean；旧标签来自原Harmony，对基线有选择偏向，不能因SCT旧标签轮廓为负就判SCT错误。本分支标签也由同一空间产生，同样不是独立真值。marker批次相关是45基因效应谱在留一批次后与其余批次中位谱的Spearman相关，汇总所有可评估“簇×批次”对；不是准确率或供者复现率。marker邻域差异是原始RNA log-normalized表达的标准化邻居绝对差，越小表示面板内局部表达更相似，亦非独立身份真值。\n')
parts.append('## 3. 哪一步实际改变了结果\n')
parts.append(table(['受控对照','聚类ARI','k20邻居重叠','可支持的解释'],[[title,f'{con.loc[k,"ARI"]:.3f}',f'{con.loc[k,"neighbor_overlap"]:.2%}',meaning] for k,title,meaning in [('PCA_refit_control','原30 vs 共同50中的前30','前30维重算基线复现，不是重算造成漂移'),('PC30_to40','Harmony30→40','增加维数确实改变邻域及分群'),('PC30_to50','Harmony30→50','新增维数并非单纯拉开原13簇'),('batch_unit_control','同为Harmony30：样本→来源','仅改变整合分组字段即有大幅变化'),('LN_method_workflow','来源Harmony→LN/RPCA','同来源单位的算法及分层特征流程对照'),('normalization_feature_workflow','LN/RPCA→SCT/RPCA','归一化、特征与整合输入联合改变，不能拆成纯SCT单因素'),('SCT_output30_to40','SCT输出30→40','锚点固定30，改变下游维数'),('SCT_output30_to50','SCT输出30→50','同上')]]))
parts.append('最直接的整合单位证据：同样30维Harmony，同批次近邻8.12%→39.43%。在相同来源单位内，LN/RPCA为40.36%，SCT/RPCA30为30.07%；所以不能把原样本Harmony与SCT/来源RPCA之间的差异全归因于RPCA。来源字段也可能与疾病、测序和样本构成混杂，这些比例不能独自区分技术批次与真实生物差异。\n')
parts.append('PC40/50改善了部分marker跨批次指标，但旧13簇的整体轮廓没有同步提高。它们是有价值的敏感性结果，不构成“增加PC就能让原13簇自然分开”的证据。SCT分支新增簇较多，但面板跨批次相关中位数下降；它没有在本次评价中全面优于样本级Harmony。\n')
parts.append('SCT也有改善：同来源近邻由原Harmony的83.83%降到64.87%–69.19%，UMAP高维近邻保留由8.61%提高到12.25%–12.56%。逐坐标与nCount的最大绝对Spearman从约.390降到.242，与nFeature从约.540降到.214；这只是坐标轴关联提示，受基底旋转和维数影响，不能称深度效应完全消除。综合marker、样本和来源指标，本轮是存在取舍，而不是SCT所有方面更差。Harmony50的更高marker相关也可能受簇数13降到11影响，不能独自确立最佳分辨率。\n')
parts.append('## 4. 每个样本与每个簇的支持\n')
rows=[]
for name,k in zip(names,ids):
 a=wg[(wg.branch==k)&(wg.unit=='sample_batch')].iloc[0];m=marker[marker.branch==k]
 rows.append([name,int(a.eligible),f'{g.loc[k,"median_within_batch_original_silhouette"]:.4f}',f'{a.median_delta:+.4f}',f'{int(a.increased)}/{int(a.decreased)}',f'{int(g.loc[k,"clusters_panel_positive"])}/{int(g.loc[k,"new_clusters"])}',int(g.loc[k,'clusters_source_ge90pct'])])
parts.append(table(['分支','可评估批次','组内旧标签轮廓中位数','配对变化中位数','升/降批次','有正向面板marker簇/总簇','单来源≥90%的簇'],rows))
parts.append('每个来源与49个批次都保存一行结果；细胞数少于50或不足两个足量簇等条件导致轮廓系数NA，不能据此删细胞。这里是全局空间内的组内子集评估，没有另行重拟合49个样本。单来源占90%以上只是构成提示：GSE314596本来占全部细胞81.66%，不能把来源占比直接当污染证据。\n')
parts.append('marker以原始RNA counts按sample_batch×簇聚合，与同批次其余细胞比较log2(CPM+1)；两边各≥10细胞，至少3批次、中位差≥.5、≥75%批次正向、目标簇检出≥10%才标作描述性一致正向。保存13,777基因效应及45基因面板；没有细胞级p值，没有声称独立供者验证。该门槛用于可比较的诊断，不是论文的原始marker筛选规则，也不是新细胞身份定义。\n')
parts.append('### TCF7相关程序：有信号，但跨来源证据有限\n\n这是对已有输出的事后描述，不新增生物注释。原C7中TCF7、LEF1、CCR7分别满足描述性正向条件，其21个可用匹配批次来自一个来源。Harmony40的C6保留原C7的1047/1108（94.49%），Harmony50的C6保留1057/1108（95.40%）；新群约95.6%–95.8%来自同一来源。SCT30的C10、40的C10及50的C9也保留该表达程序，但各仅包含原C7约46%的细胞，不能说与原C7身份完全相同。\n\n这些结果支持相关表达信号并未因图上相邻而消失；尚不能证明干性、自我更新能力或跨队列稳定性。详表见stem_program_crosswalk.csv及原始marker效应表。\n')
parts.append('## 5. 图像如何解读\n')
for i,cap in enumerate(take['figure_captions'],1):parts.append(f'{i}. {cap}\n')
parts.append('所有UMAP都是cosine、n_neighbors=30、min.dist=.3、500epochs、seed20260827，先生成全部9组再解释。不同图坐标独立，绝对间距不能直接量比。基线UMAP复现通过；既有六组UMAP参数诊断仍保留，本轮没有继续按外形搜参数。\n')
parts.append('## 6. SCT警告和特征适配：明确保留的限制\n')
parts.append(f'SCT v2调用ncells=5000、variable.features.n=2000，未额外回归细胞周期等变量。环境没有可选加速包glmGamPoi，使用官方nb_offset回退。日志记录{warn["iteration_limit_messages"]}条迭代上限、{warn["nan_messages"]}条NaN中间警告、{warn["alternation_limit_messages"]}条交替迭代上限；这些是消息次数，不是失败基因数量。最终5模型覆盖全部16,323细胞，残差/PCA/RPCA无非有限值；最终回归截距和斜率无NA，theta为正数或官方Poisson处理对应的Inf。分步拟合未抽到的基因在step1栏为NA，不等于最终参数缺失。**这仍不能证明每个基因的中间优化都收敛。**\n')
parts.append(f'2000个候选SCT HVG中，实际全局PCA使用{audit["pca_features"]}个，另269个未进入；官方层/残差可用性处理记录在SCT_actual_feature_audit.csv，并保留真实PCA特征清单。其中CCR7、MKI67、TRGC1、MS4A1、IFIT1和ZBTB16是候选HVG但没有进入该全局PCA；它们在至少一个来源的SCT模型中缺少对应特征，原始RNA表达没有删除。这可能影响状态分辨，但本轮未单独隔离其贡献。未人工删基因或补零。LN与SCT比较包含特征选择及可用性差异，因此本轮不能把观察到的变化定量拆成“纯归一化效应”和“纯特征效应”。SCT仅作为有这些限制的对照，不自动替换主结果。\n')
parts.append('模拟预检中曾修复dims.to.integrate标量/索引向量误用，以及Python并行入口保护问题，均在真实计算前解决；失败版本和日志保留。没有静默重跑科学任务、重复读取大型父对象或调整阈值追求分离。\n')
parts.append('## 7. 与论文是否完全相同\n\n**不是。** 罗论文已报告LogNormalize、2000HVG、30PC和Harmony等主干，未给完整Harmony/图聚类/UMAP参数，操作顺序也有待作者澄清；我们的队列、细胞入口/QC及版本亦不同。本轮PC40/50和SCT/RPCA是用户授权的独立敏感性对照，更不能称罗论文零差别复现。marker用于解释计算簇，不直接决定UMAP岛间距。\n')
parts.append('文献依据：陆瑶团队2026人源文章报告SCT＋RPCA、计算50PC，未完整报告最终图/聚类参数；其原图也存在相邻亚群，不能保证本数据全部分岛。详见[三篇核心文章全文与补充方法核查](../陆瑶团队血管单细胞论文方法核查_20261023_v1/阅读结论与方法对照.md)及[罗论文逐项核查](../罗论文分离原因诊断_20261023_v1/罗论文逐项一致性核查.md)。\n')
parts.append('- [Seurat v5官方整合教程](https://satijalab.org/seurat/articles/seurat5_integration)：SCT/RPCA调用依据。\n- [官方RPCA接口](https://satijalab.org/seurat/reference/rpcaintegration)：锚点dims与输出dims.to.integrate的区别。\n- [SCT官方教程](https://satijalab.org/seurat/articles/sctransform_vignette)及[官方vst源码](https://github.com/satijalab/sctransform/blob/master/R/vst.R)：v2、可选加速与原生回退依据；实际安装源码也已存档。\n- [Luecken等，Nature Methods 2022](https://pubmed.ncbi.nlm.nih.gov/34949812/)：同时评价批次混合与生物信号保留的依据；本轮未运行完整scIB基准。\n- [scDEED，Nature Communications 2024](https://www.nature.com/articles/s41467-024-45891-y)：二维关系需要验证；本轮邻域保留指标不等于运行scDEED。\n')
parts.append('## 8. 已验证、待验证与建议\n\n**已验证**：预检、9组上游和UMAP真实执行、全部细胞/原始计数保留、marker批次对照、来源及样本内部指标；正式数值、模型与图件的验证范围见回执。\n\n**待验证**：特定亚群的正式生物身份、独立供者一致性，挤在一起究竟包含多少真实连续状态、多少剩余技术结构；本轮不能判定样本质量差，也不能判定Harmony必然过校正或SCT必然正确。\n\n**建议下一步进行什么**：'+take['next_step']+' 这是建议，不表示已经启动新分析或替换正式注释。\n')
parts.append('## 交付入口\n\n[全部对照图与表](00_对照结果入口.html) · [冻结设计与参数](分析设计与参数.md) · [完整指标表](../../results/tables/LUO_UPSTREAM_SENSITIVITY_v1/branch_summary_metrics.csv) · [交付核验回执](../../results/LUO_UPSTREAM_SENSITIVITY_v1/run01/validation_receipt.json)。大型Seurat对象保存在任务独立远端目录，路径/大小/SHA见scientific_objects_manifest.json；没有覆盖父对象。\n')
p=R/'结论与证据.md';assert not p.exists();p.write_text('\n'.join(parts),encoding='utf-8');print(p)

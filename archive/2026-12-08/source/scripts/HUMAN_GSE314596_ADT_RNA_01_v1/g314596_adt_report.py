import json,datetime
from pathlib import Path
import pandas as pd
from g314596_adt_control import W,put
R=W/'reports';R.mkdir(exist_ok=True)
def rd(scope,n):return pd.read_csv(W/'tables'/scope/n)
def md(df):
 def v(x):
  if isinstance(x,float):return 'NA' if pd.isna(x) else f'{x:.5g}'
  return str(x).replace('|','/')
 return '| '+' | '.join(df.columns)+' |\n|'+'|'.join(['---']*len(df.columns))+'|\n'+'\n'.join('| '+' | '.join(v(x) for x in row)+' |' for row in df.itertuples(index=False,name=None))+'\n'
cfg=json.loads((W/'config.json').read_text());inv=json.loads((W/'remote/inventory/receipt.json').read_text());prep=json.loads((W/'remote/prepare01/receipt.json').read_text())
mapping=pd.DataFrame([dict(marker=k,ADT_feature=v,RNA_gene=cfg['RNA_pairs'][k]) for k,v in cfg['core_ADT'].items()]);mapping.to_csv(W/'tables/key_antibody_mapping.csv',index=False)
g=rd('full_cd8','patient_gates.csv');gate=g.groupby('scheme').agg(patients=('patient','size'),resolved=('n_3level_resolved','sum'));gate['unresolved']=13330-gate.resolved;gate.reset_index().to_csv(W/'tables/gate_coverage_summary.csv',index=False)
den=pd.DataFrame([dict(scope='full_cd8',CD8=13330,patients=26,A=1295,B=1624,C=5114,U=5297),dict(scope='cluster6',CD8=1435,patients=26,A=762,B=242,C=105,U=326)]);den.to_csv(W/'tables/frozen_denominators.csv',index=False)
panel='''# GSE314596 ADT 面板、表达层和细胞配对报告

任务 HUMAN-GSE314596-ADT-RNA-01；2026-10-17。本次已实际读取服务器源对象；不是可行性计划。

## 读取与闭合

源对象 `/home/data/t130627/coronary_Tcell/GSE314596_integrated_annotated.rds`，7,075,428,023 字节，SHA256 `'''+inv['source_sha256']+'''`；读取前后哈希相同。对象 150,339 细胞，RNA/ADT/SCT 三 assay。ADT 279 特征，counts 为 dgCMatrix，data/scale.data 为 matrix；三层均 150,339 列。RNA/SCT不替代ADT。

冻结 cell_key 仅去除 `atlas_GSE314596_` 前缀后与源列名逐键匹配；13,330/13,330 唯一匹配，sampleID全部一致，26样本/26 patient_unit。没有补细胞、删细胞、重聚类或重分A/B/C/U。全部目标细胞ADT UMI>0。逐样本总数、配对数、分母和UMI见 `tables/sample_matching_coverage.csv`；逐键证据见 `remote/inventory/frozen_cell_match.csv`。

'''+md(den)+'''
cluster6 是冻结 sidecar 的 `frozen_naive_Tcm_like_annotation` 成员，而非本次按蛋白或RNA重新筛选；两套结果独立保存，cluster6沿用全体CD8估计的门。

## 关键抗体

'''+md(mapping)+'''
实际 assay 中的蛋白特征使用基因式名称加 `.1` 后缀；上表是抗原名称对应，不据此推断抗体克隆/货号。参考标记为 CD3D.1、CD14.1、CD19.1、CD45RA。279项完整面板、检出数与纳入CLR分母标记见 `remote/prepare01/panel_presence.csv`。

9个同型对照：'''+', '.join(cfg['isotype_features'])+'''。免疫球蛋白靶抗原 IGHG1.1/IGHD.1/IGHE.1 等未误当同型对照。此次未发现独立hashtag/非蛋白特征；CLR分母为其余270项。

## 归一化与可复用层

源对象保存 `NormalizeData.ADT`，参数 CLR、margin=2；已从原始counts复核已有data：使用全部279项分母时最大绝对差 `3.5527136788005009e-15`。因此原data不是未归一化counts，也不是需要再CLR的输入。scale.data不作为连续蛋白端点或门控输入。

为保持原 HUMAN-CD8-ADT-CAI-02 的规则，本次从原始counts只做一次非同型CLR：

`d_cell = exp(sum(log(1 + count_j))/270)`；`CLR_g = ln(1 + count_g / d_cell)`，j遍历270个非同型抗原，零计数参与分母长度。

与原data在8个门控/参考标记上的最大差为0.0526637124627074，这是有记录的分母适配，不是重复归一化。原data、counts和源对象均保留。不能声称两种CLR完全相同；本次所有模型与连续蛋白比较统一使用270项CLR，未额外扫参。

## 执行

7GB对象仅在授权服务器读取一次，导出约230MB非RNA层保留服务器；随后只提取8项门控/参考标记、目标细胞与固定RNA程序的小型表到本地。服务器无mixtools/mclust，使用既有本地R4.6.1环境执行原门控；合成数据预检成功，未安装新依赖。远端R4.5.3/Seurat5.5.1/SeuratObject5.4.0记录在receipt。本地最多两个拟合worker，每worker一线程。无第三方上传。
'''
(R/'01_ADT_PANEL_AND_MATCHING.md').write_text(panel,encoding='utf8')
ab=[]
for scope in ['full_cd8','cluster6']:
 a=rd(scope,'ABCU_patient_paired_contrasts.csv');a=a[(a.group1=='A')&(a.group2=='B')].copy();a.insert(0,'scope',scope);ab.append(a)
ab=pd.concat(ab);ab.to_csv(W/'tables/AB_protein_key_contrasts.csv',index=False)
composition=rd('full_cd8','ABCU_pooled_phenotype_composition.csv');composition=composition[(composition.scheme=='TR_primary')&(composition.grouping=='three_level6')&composition.phenotype.isin(['PD1low_CD127high','PD1high_CD127low'])]
dis=rd('full_cd8','scheme_disagreement.csv');dis=dis[(dis.scheme1=='TR_primary')&(dis.scheme2=='relative_quantile')]
protein='''# GSE314596 冻结A/B/C/U与蛋白表型报告

## 先看连续蛋白

患者等权A−B，端点为非同型CLR自然对数；配对t区间为未校正95% CI。每个scope的四抗体×三个比较（A−B/A−C/B−C）共12项P值整体BH，未检验临床分组。

'''+md(ab[['scope','feature','n_evaluable','n_positive','n_negative','mean_diff','CI_low','CI_high','p_BH']])+'''
full CD8支持A较B的PD1低、CD127高、CD95低；不支持CD38必然更低。cluster6的CD127 A−B区间跨0，不能把全体CD8的结论直接套给cluster6。所有26患者的原值、样本量与差值（包括方向相反者）分别保存于各scope的 `ABCU_patient_continuous.csv`、`ABCU_individual_patient_differences.csv`；无最少5细胞过滤，极小组的均值不稳定性应结合n阅读。C在cluster6中仅19患者出现，A−C/B−C不会伪称26对。

图08给出四标签连续蛋白及逐患者图；图09按冻结RNA标签给出PD1×CD127散点与蛋白构成。U始终单列。

## 门控复用与失效保留

复用 HUMAN-CD8-ADT-CAI-02 的官方ThresholdR函数，commit `9b639507d76e5348afda9ff633ca6c652bbd01b3`，来源与原函数保留于sources。核心函数未重写。每样本在原整合对象该样本所有ADT>0细胞上拟合，包含多种细胞类型；不把新CD8子集当成天然阴性参考。

ThresholdR以标记非零CLR估计G1/G2/G3 BIC；`get_k_list`沿用四参考标记BIC比率启发式，非简单最大BIC。混合拟合epsilon=.01、maxit=1000、maxrestarts=10、seed=42；保留原最低成分SD修正与原始loglik/convergence。Vallejo沿用两成分normalmixEM、CLR/ln2、包含零值、epsilon=1e-8、maxit=1000、maxrestarts=10、seed=42。

全部9方案保留：G2/G3的2SD、3SD、交点；Vallejo交点；TR_primary；relative_quantile。TR_primary取合格的G2+3SD优先，失败才取合格G3+3SD。检查收敛、参数、内部阈值和native交点；失败保留UNRESOLVED，未强制得到阳性或均衡分组。

'''+md(gate.reset_index())+'''
全部26样本的主方案均使用G2+3SD。45条阈值记录未通过收敛检查，主要是部分Vallejo/CD38等拟合；CD38拟合失败不阻止PD1/CD127分组。Vallejo有7,087个full CD8细胞未解析，不能把这部分当低表达。

PD1的low/expr再分int/high时，仅2/26样本可用符合条件的G3上交点；其余24/26使用full CD8中表达区间的中位数作为操作性上界。因此“high”多数只是表达区间内相对高值，不是经独立阴性/FMO验证的阳性或耗竭身份。

relative_quantile使用每患者full CD8的PD1三分位数、CD127中位数；保留ties，不强制等人数。cluster6不重估这些门。相对方案与主方案的二级分组26.35%、三级分组32.51%不一致，阈值敏感性不可省略。

## 冻结标签与操作性蛋白组成

下表是细胞合并比例，分母为各冻结标签总细胞数；不是患者等权比例。逐患者分母/比例见 `ABCU_patient_phenotype_composition.csv`。

'''+md(composition[['layer','phenotype','n','n_layer','proportion_within_layer']])+'''
A富集PD1low/CD127high，但A不是该蛋白组合的同义词；B、C、U也均非单一蛋白表型。四组合与六组合、九方案全表和全部不一致比例均已交付。PD1/CD127本身用于定义组，其组间显著性属于定义相关描述，不能当独立验证。CD38/CD95连续蛋白与配对RNA另行呈现。

## 统计单位

cell_Wilcoxon为两侧、非配对、exact=FALSE、连续性校正的探索性细胞统计，忽略患者内相关，不能取代患者证据。患者表先算每患者每表型均值，再对共同存在的患者做等权差值t区间/检验；n<2或零方差为NA。每scope的细胞P值、患者P值分别整体BH；5859项比较包含九方案、二种分组、31个特征及所有无序对。报告不据显著性挑选门控方案。95% CI不含门估计不确定性，也不是多重比较校正区间。
'''
(R/'02_PROTEIN_PHENOTYPES.md').write_text(protein,encoding='utf8')
features=['D_memory_progenitor_associated','D_cytotoxic','D_exhaustion_associated','D_MYC','D_central_memory','D_Tpex']
key=[]
for scope in ['full_cd8','cluster6']:
 a=rd(scope,'patient_paired_t_all_comparisons.csv');a=a[a.scheme.isin(['TR_primary','relative_quantile'])&(a.grouping=='three_level6')&(a.group1=='PD1low_CD127high')&(a.group2=='PD1high_CD127low')&a.feature.isin(features)].copy();a.insert(0,'scope',scope);key.append(a)
key=pd.concat(key);key.to_csv(W/'tables/RNA_protein_readout_contrasts.csv',index=False)
overlap=[]
for k,v in cfg['discovery_programs'].items():overlap.append(dict(program=k,defined=len(v),paired_marker_RNA_overlap=';'.join(sorted(set(v)&set(cfg['RNA_pairs'].values())))or'none'))
ov=pd.DataFrame(overlap);ov.to_csv(W/'tables/paired_marker_RNA_program_overlap.csv',index=False)
rnareport='''# GSE314596 RNA程序与蛋白表型对应报告

## 结论边界

full CD8的PD1low/CD127high对比PD1high/CD127low，memory/progenitor、MYC和Tpex基因集分数较高，exhaustion-associated较低；cytotoxic与broad central-memory的患者区间跨0。相对分位方案方向总体一致，但不代表所有RNA程序都支持同一身份。

cluster6主方案的同一对比只有19个患者同时有两组；Tpex区间跨0，broad central-memory仍跨0。不能用全CD8结果宣称cluster6、A或B为纯Tpex/纯naive/纯central-memory，也不能用CD127/PD1操作门直接断定干性、自我更新、终末耗竭或谱系方向。

## 固定输入、分数与覆盖

读取此前已完成RNA任务的冻结33538×13330全基因counts，SHA256 `'''+cfg['RNA_counts_sha256']+'''`，读取前后相同；未重做DE/GSEA/LOO。18套基因定义（原10程序+8套discovery程序）逐字复用旧ADT任务config。此前已有 memory、terminal、S、effector、cytotoxic 五个冻结分数逐键原值携带，未重新定义A/B轴。

RNA配对标记为PDCD1/IL7R/CD38/FAS，端点ln(1+CP10k)，分母为完整33538基因UMI。程序沿用原经验midrank算法：每基因在该患者全部冻结CD8中取 `(平均秩−0.5)/n`，恒定基因=.5，再在已测得定义基因上求均值。原参考为旧队列P_AB，本队列参考为各患者full frozen CD8；这是明确的队列适配，不是跨队列可直接比绝对效应的量尺。cluster6沿用同一分数，不在子集中重排秩。每患者全CD8的合格程序均值接近.5是该分数的构造性质，不应解释为患者间生物学相等。

继续使用≥80%定义基因已测、至少3个已测且至少3个变量基因的原规则。MYC196/200，缺EPRS1/H2AZ1/IARS1/KARS1；central-memory203/206，缺C21orf59/SEPTIN10/SEPTIN9；Tpex41/41。不做未授权别名替代。D1119、D23-01-21、T1068的两套cycling程序变量基因不足而为NA，细胞仍保留。详细定义/变量数与缺失见program_coverage/program_gene_coverage和config。

## 代表性对照的全部结果

方向统一为PD1low/CD127high减PD1high/CD127low；患者等权，CI为未校正95%，P_BH属于各scope全部患者比较家族。该对照用来方便读图，所有其他组对均已保存，不据P值筛选。

'''+md(key[['scope','scheme','feature','n_evaluable','n_positive','n_negative','paired_mean_diff','CI_low','CI_high','p_BH']])+'''
## 非独立性与患者异质性

'''+md(ov)+'''
memory/progenitor与Tpex含IL7R，exhaustion含PDCD1，central-memory两者皆含；RNA-蛋白为不同测量层，但目标标记及共表达程序有关联，不能声称这些分数是完全独立的细胞身份验证。全部程序两两重叠保存在program_overlap.csv。冻结A/B/C/U源自RNA，所以RNA按A/B标签的描述不是独立验证；本次不再做A/B RNA显著性筛选。

同细胞RNA/ADT的患者内Spearman中位数：PD1约0.276、CD127约0.632、CD38约0.183、CD95约0.120；它们不是可互换读数。逐患者相关和RNA检出数见paired_RNA_ADT_patient_correlations.csv。所有26患者的各表型每特征n/mean/median保留在patient_feature_summaries.csv；图10给出主、相对、Vallejo方案所有患者的均值图，空组/未解析显示空白，不删除反向患者。图06保留九方案的18程序细胞分布。

## 本轮停止点

完成面板/配对、冻结标签蛋白分型、RNA与蛋白对应三项。未开展临床关联、轨迹/方向、TCR、ATAC、velocity、重新选基因、扫描阈值寻阳性或重跑已完成RNA验证。当前证据支持RNA标签对应的部分连续蛋白差异和程序关联，不支持超出这些测量的身份或因果主张。
'''
(R/'03_RNA_PROTEIN_PROGRAMS.md').write_text(rnareport,encoding='utf8')
adapt=[
 ('assay_feature_names','Old *_ADT names','GSE314596 PDCD1.1/IL7R.1/CD38.1/FAS.1 etc.','Name mapping only; no RNA substitution'),
 ('CLR','Old283 minus9=274','New279 minus9=270','One transform from raw; native279 CLR separately verified'),
 ('cell_keys','Old GEO paired barcodes','Remove exact atlas_GSE314596_ prefix','13330 unique sample-exact matches'),
 ('fit_population','Old per-patient paired assay','Original integrated sample ADT>0 cells','Cohort-specific estimates, includes non-CD8; no transferred cutpoints'),
 ('RNA_reference','Old patient P_AB','Patient full frozen CD8','Same gene sets/midrank formula; explicit reference-population change'),
 ('scopes','Old frozen L_clear','Full13330 and cluster6 1435','Same patient gates and RNA ranks, separate tables'),
 ('core_algorithm','Original ThresholdR/Vallejo','Unchanged sources/fit controls','2 workers x 1 thread'),
 ('boolean_interface','CSV True string','tolower(...) == true for membership read','Original frozen membership unchanged;1435 exact'),
 ('plotting','KDE requires positive bandwidth','One zero-bandwidth panel retains scatter and gates without contour','Rendering-only; failed PDF retained'),
 ('validation_rounding','15-digit exported means','Allow near-zero sign ambiguity <1e-12','1 full and2 cluster6 comparison rows; intervals/errors verified'),
]
ad=pd.DataFrame(adapt,columns=['item','old','new','interpretation']);ad.to_csv(W/'tables/adaptation_list.csv',index=False)
technical='''# 实现适配与核验记录

'''+md(ad)+'''
保留失败，不隐瞒中间错误：

1. cluster6首次汇总因Python CSV的`True`被R保留为字符串，成员筛选断言失败，在科学计算前停止；仅修复布尔读取，冻结成员未改变，重试1435精确通过。
2.修复上述共享脚本时full CD8进程正在读取脚本，全部输出和SUMMARY_COMPLETE已写出后，尾部遇到多余字符解析错误。未重算全部科学结果：当前脚本语法重新验证，所有输出成员、标签、均值、t/CI由独立实现核验；最终完成状态以独立核验和完整输出为准，不掩盖原非零退出。今后不得在另一个进程读取脚本时修改同一文件。
3. full CD8图中T1079 (VT1079)有零膨胀导致KDE带宽为0；保留原散点和门，跳过该轮廓，不人为加抖动/改带宽影响数据；失败PDF移至failed_render保留，重渲染通过。
4. 独立区间检查最初对方向计数要求逐整数一致，发现CSV均值有效数字舍入使极近0差值符号变化；允许仅|差|<1e-12的符号歧义并明确记录，未改变统计结果。全部实质差值、t区间与P重算误差见independent_interval_checks.csv。

原文件/source函数/冻结sidecar和counts哈希保护；没有覆盖旧RNA任务。校验表、预检、原始失败日志、重试日志均保留。最终脚本中的核心ThresholdR/Vallejo算法未因上述接口/绘图修复改变。
'''
(R/'IMPLEMENTATION_AND_VALIDATION.md').write_text(technical,encoding='utf8')
readme='''# HUMAN-GSE314596-ADT-RNA-01 — 三项完成交付

重要发现：279抗体ADT已实际读取，四关键抗体与9同型对照齐全；13330/13330冻结CD8逐键/样本配对通过，26样本。A相对B的患者等权PD1差−0.588（95% CI −0.752至−0.425），CD127差+0.298（+0.204至+0.392）；CD38不支持A−B差异。cluster6的CD127 A−B区间跨0，不能混用分母。

TR_primary覆盖全部目标，但PD1 int/high的24/26样本上界是表达区间中位数；Vallejo仅解析6243/13330，主方案与相对方案三级分型32.51%不一致。因此本轮给出操作性蛋白表型与连续蛋白证据，未证明纯Tpex、naive、耗竭或谱系身份。RNA并非全部程序同向：broad central-memory两scope都未支持该代表性对照；cluster6的Tpex区间也跨0。

优先阅读：

- [01 面板、表达层、配对](reports/01_ADT_PANEL_AND_MATCHING.md)
- [02 连续蛋白与全部门控](reports/02_PROTEIN_PHENOTYPES.md)
- [03 RNA程序对应](reports/03_RNA_PROTEIN_PROGRAMS.md)
- [适配、失败保留和核验说明](reports/IMPLEMENTATION_AND_VALIDATION.md)

图在 `figures/full_cd8`、`figures/cluster6`；08连续A/B/C/U，09散点和构成，10所有患者趋势；01全部阈值，03拟合，04四抗体与配对RNA，06所有RNA程序。ABCU_protein_preview.png可快速查看。每scope是独立分母，主/替代方案均保留。数值、患者细胞数、方向、CI、P/BH和全部未解析均在tables。

可复现材料：config.json固定基因/规则，sources官方原函数，code实际R脚本，patients逐样本拟合与参数，remote清点/提取证据，receipts/logs预检及运行记录。输入hash列表与最终文件清单随交付保存。

本轮到此停止。临床仅随原metadata保留，不作关联；无新DE/GSEA/LOO、轨迹、TCR、ATAC或第三方上传。冻结主结果未改。另一个旧审计/PAGA任务不替代本次交付。
'''
(W/'README.md').write_text(readme,encoding='utf8')
print('REPORTS_WRITTEN',R)

from common import *
import pandas as pd, numpy as np, html, re
assert json.loads((RUN/'independent_R_verification.json').read_text())['status']=='PASS'
d=pd.read_csv(TAB/'T06_patient_joint_table_primary25.csv');allp=pd.read_csv(TAB/'T05_patient_joint_table_all26.csv')
a=pd.read_csv(TAB/'T07_continuous_association_primary_and_companion.csv');loo=pd.read_csv(TAB/'T10_leave_one_summary.csv')
cov=pd.read_csv(TAB/'T01_gene_coverage_and_definition_exclusions.csv')
cv=cov.groupby('program').agg(original=('gene','size'),excluded=('excluded_definition','sum'),available=('available','sum'),used=('used','sum')).reset_index()
L=RUN/'literature';hf=pd.read_csv(L/'GSE217494_sample_metadata_distinct.csv')
over=allp.merge(hf,left_on=['Age','Sex','HF_group'],right_on=['Age','Sex','HF.etiology'])
over=over[['donor_label','sample_batch','sample','Age','Sex','HF_group']]
over['interpretation']='Same public age/sex/etiology only; not confirmed same person. Resolve donor identity before independent replication.'
over.to_csv(L/'GSE217494_possible_overlap_demographics_only.csv',index=False,encoding='utf-8-sig')
groups=hf['HF.etiology'].value_counts().to_dict()
dump(L/'GSE217494_qualification.json',{'metadata_samples':len(hf),'groups':groups,'measured_CD127_ADT':True,'expression_matrices_downloaded':False,'sample_metadata_rows':144027,'paper_QC_cells':143804,'different_cell_totals_pending_QC_version_reconciliation':True,'same_demographic_pairs':len(over),'main_donors_with_possible_match':over.donor_label.nunique(),'heart_samples_with_possible_match':over['sample'].nunique(),'independence':'NOT_ESTABLISHED','qualification':'Cross-tissue HF candidate; donor deduplication first'})

cohorts=[
 dict(priority='1：先去重',cohort='GSE217494（GSE218392 子系列）',tissue='左心室心肌；人',contrast='6 Donor / 6 ICM / 6 NICM / 4 AMI',protein='实测 CD127 ADT；feature 文件已核',availability='22 份 RNA+ADT 的 matrix/feature/barcode 公开；仅下载元数据和 feature',role='心衰场景最接近；跨组织候选',gap=f'与主队列有 {len(over)} 对年龄/性别/病因相同记录，涉及主队列 {over.donor_label.nunique()} 人；不能宣称独立；新 C2 数量未计算',next='先核供体身份；独立不足时只能作配对/同源组织延伸',source='https://pmc.ncbi.nlm.nih.gov/articles/PMC12334188/',code='https://github.com/jamrute/immune-fibroblast-heart-failure'),
 dict(priority='2：数据可得性待落实',cohort='OPTICO-ACS / GSE344379',tissue='罪犯病变近端冠脉内血液；人',contrast='CITE-seq 8 破裂 / 8 侵蚀',protein='论文列出 CD127，130 蛋白 + 7 同型对照',availability='论文及作者代码公开；本次 GEO family SOFT 返回404，未重试',role='冠脉疾病场景延伸；不是冠脉壁心衰重复',gap='可下载矩阵/患者映射尚未核实；作者 T 分群使用 ADT，后续测 CD127 要另用 RNA 定义 C2',next='核实际公开文件；只有资格成立并另行授权才建队列任务',source='https://doi.org/10.1093/cvr/cvag258',code='https://github.com/haukeh90/Multiomics_OPTICO_ACS_Study'),
 dict(priority='已完成，复用',cohort='GSE253902',tissue='颈动脉斑块；人',contrast='6 人；现 C2 比较满足条件 4 人',protein='实测 CD127',availability='项目已完成 RNA 对齐与 ADT 配对',role='外部表型一致性',gap='5 有症状 / 1 无症状，不适合充当心衰疾病重复',next='并入外部表型图，不重复运行',source='https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE253902',code='项目 GSE253902_C2_CD127_20261208_v1 已冻结脚本'),
 dict(priority='已收口，不重开',cohort='GSE190570',tissue='外周血；人',contrast='既有可比混合板 24 人',protein='实测蛋白；既有门控和审计',availability='项目已完成',role='次要探索对照',gap='未检出稳健疾病关联；血液不是冠脉组织',next='复用既有结果，按用户要求不重跑',source='https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE190570',code='既有独立脚本与勘误回执'),
 dict(priority='不列直接重复',cohort='Immune checkpoint landscape / GSE246315 等',tissue='冠脉组织 RNA 与外周血 CITE 实验分属不同部分',contrast='冠脉/心代谢背景；CITE 属血液干预场景',protein='不能将文中 PBMC 的 CITE 视作冠脉 CD127 ADT',availability='论文和作者仓库公开',role='组织范围排除示例',gap='组织/模态不匹配；不可因标题写 CITE 就认作冠脉蛋白队列',next='保留原 RNA 队列用途，不启动新的蛋白重复',source='https://doi.org/10.1038/s44161-024-00563-4',code='https://github.com/giannarelli-lab/Immune-checkpoint-landscape-of-human-atherosclerosis-and-influence-of-cardiometabolic-factors'),
 dict(priority='储备；资格未齐',cohort='Epicardial adipose TRM / PMID39271815',tissue='心外膜脂肪；人',contrast='房颤相关',protein='论文有 CITE；本次未确认实际 CD127 面板/可比较人数',availability='全文接口失败，保留失败记录；不猜 accession',role='组织记忆背景，不是心衰冠脉直接重复',gap='组织和疾病不同；具体样本/抗体/数据可得性未核',next='优先级低于前两项，本轮停止延伸',source='https://pubmed.ncbi.nlm.nih.gov/39271815/',code='尚未核实'),
 dict(priority='低优先；不列直接重复',cohort='Human hypertension immune profiling / PMID37034287',tissue='外周血 CD3 富集；人',contrast='CITE 4 对照 / 4 高血压',protein='CITE 仅 8 抗体；不能把 CyTOF 中 CD127 自动算作 CITE 中有',availability='全文可查；本次未确认 CD127 CITE 和可用矩阵',role='技术方法参照',gap='疾病/组织不同；核心蛋白可用性未成立',next='不启动新分析',source='https://pmc.ncbi.nlm.nih.gov/articles/PMC10077123/',code='尚未核实')]
c=pd.DataFrame(cohorts);c.to_csv(TAB/'T15_public_cohort_eligibility.csv',index=False,encoding='utf-8-sig')
sources=[
 ['患者级推断','Amrute et al., Nature 2024','作者 human_citeseq/06_pseudobulk_de.Rmd 按 sample×cell type 汇总，DESeq2 做 HF vs donor','本次沿用患者作独立单位；连续 CD127 关联使用 Spearman/回归，没有冒称运行作者 DESeq2','https://pmc.ncbi.nlm.nih.gov/articles/PMC12334188/'],
 ['患者级推断','OPTICO-ACS, Cardiovascular Research 2026','作者 Fig3g 使用 Libra run_de，replicate_col=patients，edgeR LRT','用于方法对照；作者代码已缓存未执行，不复制其 ADT 分群作 CD127 结局','https://github.com/haukeh90/Multiomics_OPTICO_ACS_Study'],
 ['RNA 标准化','Seurat 官方 NormalizeData','LogNormalize，scale.factor=10000','直接调用官方包验证原14275基因 data 层，未重写算法或更改冻结 C2','https://satijalab.org/seurat/reference/normalizedata'],
 ['STAT5 基因集','MSigDB Hallmark IL2 STAT5','复用项目已归档列表；实际199个唯一基因','清理2个定义交叉基因后197；原对象可用183；不是IL7专属或pSTAT5实测','https://www.gsea-msigdb.org/gsea/msigdb/human/geneset/HALLMARK_IL2_STAT5_SIGNALING.html'],
 ['凋亡基因集','MSigDB Hallmark Apoptosis','官方JSON 161基因，来源和SHA已冻结','排除5个定义交叉基因；原对象可用146；分数不能直接当细胞死亡率','https://www.gsea-msigdb.org/gsea/msigdb/human/geneset/HALLMARK_APOPTOSIS.html'],
 ['激活程序','项目已冻结 Activation_AP1','原11基因；本次去除CD69剩10','这是项目已有程序，非罗论文原始独立signature','results/LUO_DISCOVERY_REFINEMENT_v1/run01/config.json'],
 ['连续相关','SciPy 1.16.3','scipy.stats.spearmanr 双侧常规P','直接调用；患者bootstrap区间，BH三项；未按显著性改方法','https://docs.scipy.org/doc/scipy/reference/generated/scipy.stats.spearmanr.html'],
 ['解释性回归','statsmodels 0.14.6','OLS，HC3，use_t=True','直接调用；心衰分组及分别加入组成/深度；不堆入常量或稀疏协变量','https://www.statsmodels.org/stable/generated/statsmodels.regression.linear_model.RegressionResults.get_robustcov_results.html']]
pd.DataFrame(sources,columns=['环节','来源','原方法','本次使用及边界','链接']).to_csv(TAB/'T16_published_method_alignment.csv',index=False,encoding='utf-8-sig')
def mdtable(headers,rows):return '\n'.join(['| '+' | '.join(headers)+' |','| '+' | '.join(['---']*len(headers))+' |']+['| '+' | '.join(map(str,r))+' |' for r in rows])
primary=a[a.family=='primary_C2']
names={'score_STAT5':'STAT5 相关程序','score_Apoptosis':'凋亡相关程序','score_Activation_AP1':'激活/AP1 程序'}
t=mdtable(['与 C2 CD127 的关系','ρ','95%区间','P','3项BH q'],[[names[r.endpoint],f'{r.rho:.3f}',f'[{r.ci_low:.3f}, {r.ci_high:.3f}]',f'{r.p_spearman:.3f}',f'{r.BH_q:.3f}'] for r in primary.itertuples()])
out=f'''# CD127 与 RNA 状态联合分析：结果与下一步

2026-12-08；本次已经完成计算与核验，未改变正式 C2 名单、注释、旧结果或 GSE190570。

**目前能讲清楚的是：已有的 C2 CD127 心衰相关蛋白表型仍成立；统一 C2 后也见 STAT5 相关 RNA 程序的同队列组间差异，但暂未建立“CD127 越低，维持程序越低”的患者级连续关系。下一步更需要合格的外部蛋白验证。**

## 1. 这次到底做了什么

固定 2,153 个已审定 C2，从原始冻结对象恢复同一基因范围的 RNA 读数，接上同一患者的实测 CD127。26 位供者均保留记录；继承原主分析资格，25 人参与比较（5 供体、20 心衰，共 {int(d.n_C2.sum()):,} 个 C2）。T1053 只有 5 个 C2，继承“C2 或 GZMK 不足8个”的原比较排除规则；细胞没有删除。

CD127 不切高低组；每个患者只贡献一份均值。程序先固定再计算，剔除与既有身份定义重叠的基因；只检验3个主程序。复用既有组成、深度和背景数据，增加必要的联合比较，没有重跑聚类或更换 C2 定义。

## 2. 三种证据要分清

| 证据 | 实测结果 | 当前解释 |
| --- | --- | --- |
| 已有蛋白主结果（本次复用） | 同人 C2−GZMK 的 CD127 差值：心衰相对供体 −0.435 CLR，95%CI [−0.790,−0.080]；原 Welch P=0.023，患者置换 P=0.032 | C2 的 CD127 相对优势在心衰组缩小，保留为阳性探索性关联 |
| 本次连续蛋白—RNA主检验 | 3个程序均未达到明确关联，详见下表 | 当前无法选定“维持弱、死亡多、激活强”中的某个解释；不能据此否认蛋白表型 |
| 本次同队列辅助组间比较 | STAT5程序：供体均值0.2096、心衰0.1762；差−0.0334，95%CI[−0.0487,−0.0181]，Welch P=0.00048，3项BH q=0.00144 | 有同队列 RNA 状态差异，值得保留；不是独立重复，也没有测到IL-7反应或pSTAT5 |

这里不是因为某一个辅助 P 没过0.05就否决主结果。**原蛋白发现回答“疾病组是否不同”；本次主检验回答“患者之间的蛋白高低，能否对应 RNA 状态高低”——两个问题不同。**

{t}

每次去掉一位患者，3项主相关的方向均为25/25正向；但STAT5/AP1留一法无一次P<0.05，凋亡为2/25。它说明方向没有被某个人翻转，不等于有稳定显著关联。加入心衰分组后，CD127对应STAT5的标准化系数为0.077（95%CI[−0.328,0.481]，P=0.698），其他程序也未形成明确对应。

内部参照 CD127差值与凋亡程序有名义P=0.041（ρ=0.412，q=0.076），与STAT5为P=0.051；未调整线性模型的STAT5 P=0.023也完整保留。调整心衰分组后两者均不明确。这些是辅助探索趋势，不替换主相关检验；方向为正，不能写成“CD127低导致凋亡高”。BCL2、IL7R RNA、OXPHOS三个辅助读数也没有明确连续关系。

RNA程序采用已有平均归一化表达口径，仍受深度和状态组成影响。它可描述转录状态，不等于直接测到细胞存活、凋亡、受体内吞或IL-7刺激反应。现有数据还不能区分这些机制。

## 3. 外部表型图如何放进论文

已有颈动脉映射图放入“外部表型一致性”部分：在6人中的4位合格患者，C2对应群的实测CD127均高于同人GZMK群，平均差+1.181 CLR，95%CI[0.476,1.887]，配对t P=0.0129。沿用原边界：RNA定义身份，蛋白作比较；这不是“心衰时下降”的外部复现。原精确符号翻转P=0.125及参考竞争证据留在方法/补充中。

[打开既有外部表型图](../../results/figures/GSE253902_C2_CD127_20261208_v1/conditional_CD8/Fig01_C2_identity_and_patient_CD127.png)；[原独立报告](../颈动脉六人C2对齐与CD127_20261208_v1/结果与解释.md)。

## 4. 新队列检索有进展，也发现了关键问题

**第一候选：人心肌心衰 CITE-seq，GSE217494。** 公开feature表确认CD127属于Antibody Capture；22份样本的临床元数据为6供体、6ICM、6NICM、4AMI。矩阵、barcode和feature有公开索引，作者提供DSB、整合和患者级差异分析脚本。取材是左心室，不是冠脉壁。该研究可作跨组织疾病验证候选。[原论文](https://pmc.ncbi.nlm.nih.gov/articles/PMC12334188/)；[数据](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE217494)；[作者代码](https://github.com/jamrute/immune-fibroblast-heart-failure)。

**先解决供体独立性。** 它与主队列来自同一团队；公开年龄、性别、疾病分组可匹配出{len(over)}对记录，涉及主队列{over.donor_label.nunique()}位供体。这只是可能重复，不能凭人口学资料确认同一人，也不能现在就声称独立。已保存核对表。元数据有144,027行而论文最终QC为143,804个细胞，后续需辨明导出/QC版本，不能直接沿用该行数作最终科学分母。

**第二候选：OPTICO-ACS。** CITE-seq为8例斑块破裂、8例侵蚀，实测CD127，作者脚本公开；取材为冠脉内血液。它适合疾病场景延伸，不能代替冠脉壁心衰重复。本轮论文所列GSE344379的GEO元数据文件返回404，实际可下载数据仍待核；没有开始该队列计算。[论文](https://doi.org/10.1093/cvr/cvag258)；[代码](https://github.com/haukeh90/Multiomics_OPTICO_ACS_Study)。

完整资格表包含7项，区分已完成、可继续核查、疾病/组织不匹配和资料未齐。**本轮没有找到“已确认独立、冠脉壁、合适心衰对照、CD127实测”四项同时成立且可直接开展的队列；这不是证明数据库中绝对不存在。**

## 5. 建议下一步进行什么

**先核清 GSE217494 的供体去重和临床映射，再决定是否建立独立队列任务。** 如果有足够独立患者，再用冻结冠脉C2的RNA参考对应新群，比较实测CD127；若大批患者重复，则定位为同源/配对组织延伸，不充当外部疾病验证。OPTICO的数据可得性可并行做资料核查。不要因为本次RNA联合关系不明确就继续换程序、切阈值追显著。

已验证：本次固定C2联合统计、独立R复算、程序组间表、公开队列的上述元数据及CD127feature。待验证：外部供体独立性、新队列C2数量及疾病蛋白方向、受体功能解释。计划：资格核查后按项目规则单独建立新队列任务；本次没有启动新队列科学计算。

## 文件入口

- [主图：连续CD127与3个RNA程序](../../results/figures/{TAG}/Fig01_patient_continuous_CD127_RNA_primary.png)
- [辅助：相关区间与解释性模型](../../results/figures/{TAG}/Fig02_association_intervals_and_explanatory_models.png)
- [同队列蛋白与RNA组间结果](../../results/figures/{TAG}/Fig03_existing_protein_and_auxiliary_RNA_group_context.png)
- [方法与执行记录](方法与执行记录.md)
- [逐患者联合表](../../results/tables/{TAG}/T06_patient_joint_table_primary25.csv)
- [公开队列资格表](../../results/tables/{TAG}/T15_public_cohort_eligibility.csv)
- [独立R核验](../../results/{TAG}/run01/independent_R_verification.json)
- [最终交付核验](../../results/{TAG}/run01/delivery_QA.json)
'''
(REP/'结果与下一步.md').write_text(out,encoding='utf-8')
met=f'''# 方法与执行记录

任务：{TAG}；授权：2026-12-08 用户明确执行后续计划。所有科学输出位于独立目录。

## 来源、范围与真实预检

冻结对象为LUO_PURE_ENTRY_v1/run01/LUO_CD8AB_result.rds中的当前C2，2,153细胞/26供者；主比较资格继承25人（5供体/20心衰）。本轮没有重新标记stem-like、重跑UMAP或改变CD8入口。完整C2为主，C2b比例仅作已有组成解释。

先通过本地Python、R和实际远端合成预检再读取研究对象；回执位于run01。固定本地R4.6.1、Seurat5.5.1、SeuratObject5.4.0、Matrix1.7.5、data.table1.18.4、jsonlite2.0.0；Python依赖numpy2.5.2、pandas3.0.5、scipy1.16.3、statsmodels0.14.6、matplotlib3.11.1。远端只用于导出冻结C2层，R4.5.3/Seurat5.6.0，真实sessionInfo和资源回执已归档。没有升级共享环境。

分析1worker，数学线程1，总CPU预算2、内存8GiB；提取一次后复用派生表。小型25人统计并行收益低，避免重复加载对象；元数据下载最多2worker。远端由单执行者统一transport访问，未发生连接失败或重启计算。

## 数据一致性修复

初选的父T/NK映射缓存是13,777基因，不能精确还原原C2 RNA标准化分母；与既有AP1/BCL2/IL7R/OXPHOS均值核对出现差异，正式关联统计前即停止使用。失败证据保留在logs/attempt1_parent13777_parity.*。改为从原冻结对象提取14,275基因×2,153细胞的counts/data层，未重新筛细胞。Seurat原生NormalizeData(scale.factor=10000)与data层误差<1e-12，四项旧患者RNA读数最大误差<5e-15。

原远端对象前后SHA相同：284f4ddaee02a56ebe385901a9b5c824f50715d7e255fa93dd771f73a8e8eb17。导出C2对象SHA：6cbdc925ad4787a57eabf813d2ff5707ecd6f610cdff462158290637e9fb823f。原13,777缓存保留，未覆盖。旧2440版C2通路P值未混入当前结果。

Windows中文路径及UTF-8 BOM导致的R读入错误已在同任务修复：使用相对路径、明确UTF-8-BOM编码；保留初次失败与最终通过日志。均为接口修复，不涉及科学阈值变化。

## 程序、统计与解释边界

基因列表及SHA在关联前写入inputs/programs_frozen.json与plan.json。STAT5使用项目已归档Hallmark列表，实际199个唯一基因，不宣称是最新版全量列表；Apoptosis从MSigDB官方JSON获取161基因；Activation_AP1复用项目原11基因。所有程序统一排除已有GATING_EXCL及CD44/CD69/FAS，不按结果增删。

{mdtable(['程序','原列表','定义重叠排除','原对象可用（含排除前）','实际评分基因'],cv.values.tolist())}

原始与清理版分数均保存。主分析仅用清理版：每个细胞对实际可测基因的LogNormalize表达取均值，再对该患者C2取均值。不是pseudobulk原始计数DE，不把患者均值冒称运行过DESeq2；这里沿用已有程序评分方法以保证版本一致。所有检测缺失和排除清单见T01。

主预测量C2_CD127_mean为实测蛋白均值；D_mean=C2−GZMK为同人参照的辅助预测量。3个主程序各做Spearman双侧常规检验，组内BH3项；内部参照另列辅助3项，不能用辅助最小P替代主检验。10,000次按HF/Donor分层的患者成对重抽样给百分位区间，seed=20261208。P值使用SciPy标准实现，未自行创造检验算法。

解释性OLS将预测量/结局标准化，HC3、use_t=True；按顺序未调整、加HF、HF+既有C2b比例、HF+RNA深度；后两个分别加入，检查设计矩阵有限值和满秩。留一法只删除患者，分别记录方向、范围和名义显著次数。BCL2/IL7R/OXPHOS三项辅助另列BH家族。T12为已有技术/组成背景的关联摘要，不是筛选新靶点；T13为同队列3程序疾病方向的辅助比较（Welch及BH3项），不是在主连续关系不显著后改换主终点。

STAT5基因集原名HALLMARK_IL2_STAT5_SIGNALING，不是IL7专属；凋亡集含不同功能成分，其均值不是死亡率；IL7R属于细胞定义背景，仅作实测RNA辅助，不作独立身份验证。保留所有不显著结果。现有蛋白临床结果只读取并呈现，没有重算/替换原检验。

## 与发表方法和公开代码对齐的具体位置

{mdtable(['环节','来源','原方法','本次使用及边界','链接'],sources)}

Nature/OPTICO的患者级pseudobulk脚本已按作者Git blob下载、保留tree SHA/blob SHA及文件SHA；本轮仅审阅未执行。这些脚本回答组间基因差异，与本轮连续蛋白–RNA均值关联问题不同，故采用相同统计单位原则但不机械照搬模型。没有声称本轮完全复刻任一论文全流程。后续新队列须先确认独立性、数据范围及身份，再按其适用的官方方法运行。

## 可复现与交付检查

入口顺序：init.py → preflight.R → control.py/remote_export.R → extract.R → analyze.py → verify.R → render.py → deliver.py → close.py。init/extract/analyze含完成标记，禁止无变化重复计算；渲染只读结果。public sources三个小脚本只读公开元数据、feature与作者代码，未下载新队列表达矩阵。

base R对细胞到患者均值、6项相关rho/P、BH、24模型系数和3项组间Welch P独立复核，最大误差<1e-12；bootstrap及HC3方差不另行重复。三套图PNG/SVG/PDF已人工目视核对；图2图例遮挡在交付前修正。before/after来源哈希、实际14275导出哈希、全输出清单及执行状态见delivery_QA.json及output_manifest.json。

## 已知常规局限与停止条件

25人、5供体使连续关系估计区间较宽；不以一次辅助P跨0.05否决已有患者级蛋白结果。所有结果属于探索性关联，不证明受体信号或存活因果。新队列身份不独立/组织不同必须按实际范围命名。GSE344379官方元数据404、EAT全文503和PubMed全文接口错误已留痕，未无限重试或绕过权限。未修改旧细胞名单、正式注释、旧图或GSE190570。
'''
(REP/'方法与执行记录.md').write_text(met,encoding='utf-8')
ct=mdtable(['优先级','队列','组织','对照','蛋白与数据','用途','待解决'],[[r['priority'],r['cohort'],r['tissue'],r['contrast'],r['protein']+'；'+r['availability'],r['role'],r['gap']]for r in cohorts])
(REP/'公开队列资格核查.md').write_text('# 公开疾病蛋白队列资格核查\n\n2026-12-08；本轮为定向检索，不是穷尽系统综述；仅下载公开元数据/feature/代码，没有启动新队列分析。\n\n'+ct+'\n\n人口学字段相同只提示可能重叠，不能代替真实供体标识。新队列需单独落实授权、冻结输入和停止条件。来源链接见T15，检索查询、API结果与失败回执见run01/literature。\n',encoding='utf-8')
fp='../../results/figures/'+TAG+'/'
web=f'''<!doctype html><html lang="zh-CN"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>CD127与RNA状态联合分析</title><style>body{{font-family:"Microsoft YaHei",sans-serif;max-width:1200px;margin:35px auto;padding:0 22px;color:#203040;line-height:1.8}}h1{{font-size:28px}}h2{{margin-top:38px;font-size:22px}}p{{max-width:1000px}}img{{width:100%;height:auto}}a{{color:#246895}}table{{border-collapse:collapse;width:100%;font-size:14px}}th,td{{border-bottom:1px solid #ddd;padding:10px;text-align:left;vertical-align:top}}.lead{{background:#edf4f7;padding:18px 24px;border-left:4px solid #3274a1}}small{{color:#52616d}}</style>
<h1>CD127 与 RNA 状态：已完成的联合分析</h1><p>2026-12-08 · 冠脉 GSE314596 · 冻结 C2 2,153个 · 患者级比较25人 · 原名单、注释和旧结果保留</p>
<div class="lead"><b>已有蛋白发现保留；目前未建立清楚的蛋白—RNA连续关系。</b><br>心衰组另有 STAT5 相关 RNA 程序较低的辅助观察；两项组间变化尚不能串成 IL-7 功能机制。</div>
<p><a href="结果与下一步.md">完整结果与通俗解释</a> · <a href="方法与执行记录.md">方法与执行记录</a> · <a href="公开队列资格核查.md">公开队列资格核查</a></p>
<h2>1. 已有蛋白关联与新 RNA 组间观察</h2><img src="{fp}Fig03_existing_protein_and_auxiliary_RNA_group_context.png" alt="已有蛋白结果与同队列RNA补充"><p>左图复用已有主统计。右图是同队列辅助比较，没有测量 IL-7 刺激反应；不是新的外部验证。</p>
<h2>2. CD127 越低，RNA 程序是否也越低？</h2><img src="{fp}Fig01_patient_continuous_CD127_RNA_primary.png" alt="三项连续关联"><p>每点是一位患者。本次三个主程序均未检出明确连续关联；不把未检出理解为证明毫无关系，也不因此撤销蛋白阳性探索发现。</p>
<h2>3. 内部参照与解释性模型</h2><img src="{fp}Fig02_association_intervals_and_explanatory_models.png" alt="相关区间和解释性模型"><p>仅补必要联合分析，保留组成及深度解释。完整P值、区间与留一法计数见源表。</p>
<h2>4. 论文外部表型验证图（复用已有结果）</h2><img src="../../results/figures/GSE253902_C2_CD127_20261208_v1/conditional_CD8/Fig01_C2_identity_and_patient_CD127.png" alt="颈动脉C2外部表型"><p>6人中4人满足比较资格，4/4的C2对应群CD127较高；这是表型一致性，不能替代心衰组下降的独立验证。</p>
<h2>5. 下一步最有价值的资料核查</h2><p>GSE217494 已确认有 CD127 蛋白与22份心肌样本，但供体可能与主冠脉队列重叠，需先去重。OPTICO-ACS 有16人疾病对照与公开代码，属于冠脉内血液，公开矩阵可得性仍待确认。没有启动上述新队列科学计算。</p>
<p><a href="../../results/tables/{TAG}/T15_public_cohort_eligibility.csv">7项队列资格表</a> · <a href="../../results/tables/{TAG}/T06_patient_joint_table_primary25.csv">逐患者源表</a> · <a href="../../results/{TAG}/run01/delivery_QA.json">最终交付核验</a></p>
</html>'''
(REP/'00_结果入口.html').write_text(web,encoding='utf-8')
print('REPORTS AND COHORT ELIGIBILITY COMPLETE')
print('Demographic possible overlap pairs:',len(over),'main individuals:',over.donor_label.nunique())

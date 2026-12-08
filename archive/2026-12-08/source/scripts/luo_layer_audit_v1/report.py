from pathlib import Path
import pandas as pd,json,html,hashlib
R=Path(__file__).resolve().parents[2];D=R/'reports/罗论文逐层方法核对_20261105_v1';T=R/'results/tables/LUO_LAYER_AUDIT_v1';U=R/'results/LUO_LAYER_AUDIT_v1/run01'
rows=[]
def row(part,stage,paper,code,ours,status,basis,decision):
 rows.append(dict(对应部分=part,环节=stage,论文原文=paper,作者代码=code,我们现有流程=ours,对照判定=status,原始证据位置=basis,采用依据或缺口=decision))
row('四部分独立','原始输入','鼠主实验为主动脉、WT/LDLR饮食组；3.11为三个人颈动脉队列；3.12为GSE196943冠脉；3.18为GSE233870 PVAT','sc3_mouse_merge_celltype、鼠基因、WT_ND/LDLR_ND/LDLR_HFD；无三个人源分支入口','大类四个人冠脉队列；T层另加GSE184073分选细胞；未纳入本轮新的GSE','明确不同','PDF29–30/印刷13–14；PDF38/22、48–51/32–35、58–59/42–43；S10,14；E9','主组织目标选3.12；仅是作者方法迁移目标，非作者原数据复现。3.11/3.18作为独立生物学参照。')
row('输入','样本/供体','3.11表列3/6/12样本；3.12正文12捐赠者；3.18表列10样本','无metadata、barcode或样本映射表','本轮核验大类262773细胞/52sample_batch，T层49783/53，固定CD8 16323/49','尚未核实','PDF30/14、49/33；本轮01流转表及audit_summary.json','样本批次不等于供体；不能把罗表中样本数当我方供体数。疾病、供体和平台逐库原始元数据仍需正式运行前复核。')
row('输入','平台/counts','小鼠Chromium 3′、NovaSeq6000 PE150、CellRanger6/GRCm38；人源各库平台未在这些方法页逐一列明','只有readRDS，无counts/RDS随包','四个slim及整合父对象、T父对象远端存在；本轮未读取大类8.38GB对象的counts','尚未核实','PDF29–30/13–14；01_inventory.json；01_integrate_annotate_major.R:57–101','文件存在不是原始计数完整性证据；正式读取时逐库核counts整数性/基因空间/捕获库。')
row('鼠方法段','质控基因','基因至少3细胞表达，每样本去除基因数<500','E18 nFeature>200且<2500','4来源不同阈值：314596 300–8000/mt<20；131778 400–6000/mt<15；198750/317680 400–7000/mt<15','明确不同','PDF30/14；E18；01_integrate_annotate_major.R:57–68','作者代码与文字冲突，不能合并成统一QC。作者人源是否沿用仍未知。')
row('鼠方法段','质控UMI','原文写去除高UMI≥1000','E未设UMI上限','原T表49503/49783细胞nCount_RNA≥1000，占99.44%；只统计未筛除','明确不同','PDF30/14原页图像已目视；06_论文文字阈值现有T层影响_仅描述不筛除.csv','不能擅改为10000或称笔误。需作者澄清；建议适配版继承既有QC，明确不等同作者QC。此数不是原始全组织QC损失估计。')
row('鼠方法段','线粒体','去除mt≥10%','E11用^MT-，E18 mt<5；鼠基因大小写适用性无对象验证','使用现有percent.mt，缺失/全0时^MT-重算，少于5个MT基因写0并跳过','明确不同','PDF30/14；E11,18；01_integrate_annotate_major.R:33–49','需核完整基因矩阵，不把0当无损伤。新阈值选择待集中裁决。')
row('鼠方法段/输入','双细胞','写DoubleFinder V2.0.4；无pN、pK、nExp、捕获库/同型修正细节','5脚本未含执行双细胞算法的完整段','GSE184073引用既有DoubletFinder clean_singlets；314596有既有Scrublet审计分数；不能证明五库同规则已去双细胞','尚未核实','PDF30/14；02_tcell_recluster_annotate.R:37–56；provenance/review01_issue01.R:13,62–76','源码注释和score列不算算法运行证明。捕获库映射、原参数/执行日志需逐库核查；禁止改为CD8子集独立造双细胞。')
row('全部','环境RNA','方法段未列SoupX/CellBender','无完整环境RNA校正代码','近期免疫球蛋白背景解释/marker排查不等于执行去污染','作者未交代','PDF30–32/14–16；5脚本全文静态搜索','ADT阴性不能单独证实所有RNA信号都是环境RNA；831/15492校准提案不等于已采纳正式入口。')
row('鼠主实验','大类','26089细胞→21计算簇→13类型；表2.9多marker','S10父对象加载被注释；E从已注释对象开始探索，非完整原始大类入口','262773细胞→32簇→reviewed大类；混合簇人工复核','明确不同','PDF31/15、38/22；S10；E9；03b_finalize_major_labels.R:29–94','不能由缺失的作者大类代码构造完整一键原法。')
row('我方大类','人工混合群处理','作者无我们对应群','作者簇号无可迁移意义','大类19、24逐细胞T/髓系或pDC判断，其余混合群保留排除标签','必要适配','03b_finalize_major_labels.R:96–145；当前逐细胞表','本轮发现本地旧gate为4171混合排除，远端当前为3594；差577来自旧24群pDC路由。当前metadata/代码/gate一致，T77不变。旧图标为历史图。')
row('鼠主实验','T/TNK提取','正文T和NK重新UMAP聚类','S14按父标签NK/T cells选整群','只取major_type_reviewed==T，48460；加入GSE184073 1323；5936 NK未进入现T层','明确不同','PDF39–40/23–24；S14；02_tcell_recluster_annotate.R:22–35,37–82；本轮逐barcode闭合','T+NK迁移分支必须从大类父对象加入NK，不可只在49783或16323内操作。')
row('图3.11','提取与重聚类','正文提取表达CD8A的细胞亚群，9簇；图注称T细胞亚群','包中无对应人颈动脉脚本','现有CD8为cluster+逐细胞多marker门','作者未交代','PDF48–50/32–34','不知道是按群CD8A证据还是逐细胞RNA>0；不可自动解释为CD8A>0。')
row('图3.12','提取与重聚类','冠脉T亚群UMAP，讨论CD8效应表型；未明确独立CD8重跑各步骤','包中无对应人冠脉脚本','全组织→T重算→CD8另重算','作者未交代','PDF49/33、51/35','作为主要组织对照，但不能补写每层算法链，也不能把3.11或3.18搬作3.12原法。')
row('图3.18','提取与重聚类','全PVAT重新UMAP，CD3E/NKG7识别TNK，再提取CD8重聚类，5簇归3状态','包中无PVAT脚本','冠脉血管组织，不是PVAT；现有13簇为CD8计算簇','明确不同','PDF58–59/42–43','三状态只作PVAT语境参照；不为了得到5簇或3岛选分辨率。')
row('鼠作者代码','两轮TNK上游','通用方法2000HVG/PCA30，未逐层说明','S28–39第一轮；S42–65去部分簇后二次Normalize/HVG/Scale/PCA/Harmony/graph/UMAP','T层HVG2000/PCA30/Harmony，图及UMAP前20维；CD8H30 HVG2000/30维','明确不同','PDF31–32/15–16；S28–65；02_tcell_recluster_annotate.R:87–94','保留论文文字和代码两条路径；作者二轮删簇缺生物依据，不能照抄。')
row('归一化','LogNormalize','明确LogNormalize','S28调用NormalizeData()未写默认数值','H30显式LogNormalize 10000','完全一致','PDF31/15；S28；luo_upstream_v1/pipeline.R:18','仅方法名一致，scale.factor等默认参数不因此完全一致。')
row('高变基因','数量','方法段2000','TNK S29/S47 vst3000，E20 2000','大类3000；T2000；CD8H30 2000；已有作者参数CD8对照3000','明确不同','PDF31/15；S29,47；E20；我方01/02脚本及H30 config','H30的2000与论文该条数值一致；不能推广到作者TNK代码。')
row('缩放','范围','未给出逐层ScaleData参数','S30–31全基因ScaleData','H30只HVG，无回归；大类/T默认HVG','明确不同','S30–31；luo_upstream_v1/pipeline.R:21–22','相同HVG、无回归时全基因缩放不必改变HVG结果，不能把代码差异直接当原因。')
row('PCA','维数','30PC','S32/50 PCA50；Harmony dims.use省略','大类PCA40，T30/下游20，H30 30','明确不同','PDF32/16；S32,50；01_integrate:104–113；02_tcell:87–94','20261025固定CD8对照50PC已做，复用而非再跑。')
row('Harmony','顺序','方法先列聚类再列Harmony，未展示对象图构建顺序','S33后S34–35，Harmony→图→聚类','大类/T/H30使用Harmony后图与聚类','尚未核实','PDF32/16；S33–35；H30 pipeline:24–38','不能把论文列项顺序当执行代码；可核实实现按代码，同时记录人源分支未知。')
row('Harmony','批次字段','不同样本，未给字段','orig.ident，包内无映射','sample_batch，含dataset前缀，各库sampleID/library/sample_gsm/Sample','必要适配','S33,52；01_integrate:32,57–68；02_tcell:65','先验证捕获库/供体/疾病关系；字段名字相近不说明批次语义相同。')
row('Harmony','数值/默认','未给theta/lambda/sigma/迭代等','S33省略全部主数值且无Harmony版本','H30 theta2 sigma.1 lambda1 max_iter20；作者参数适配版用Harmony2.0.5自动lambda/max_iter10','作者未交代','S33,52；H30 resolved_config.json；作者参数运行config和环境回执','当前默认不能冒充历史默认；不升级共享库。')
row('图构建','邻居/距离','未交代','S34/58 Harmony1:25,k20；50 trees/prune1/8为注释','H30 Harmony1:30,k20,Annoy euclidean,50trees,prune1/15','明确不同','S34,58；H30 resolved_config.json','k20数值相同，其余不能因函数名相同认定一致。')
row('聚类','算法/分辨率','FinCluster原文拼写；无分辨率或算法数值','S35 1.2，S59–60 .05至1.2扫描；A16另一父对象7.5','大类.6；T.8；H30 Louvain.6；作者参数固定CD8对照19/69簇','作者未交代','PDF32/16；S35,59–60；A9,16；我方脚本/config','原图簇数不得反向作为调参目标。代码默认算法需版本证据。')
row('UMAP','实现/维数','RunUMAP，无后端与维数','S36/64 umap-learn,Harmony1:25','H30 umap-learn0.5.12,Harmony1:30；旧大类/T只写RunUMAP，历史实际默认需日志核定','明确不同','PDF32/16；S36–37,64–65；H30 config','不能将旧大类/T的后端默认按新环境补写。')
row('UMAP','几何/优化','未报告','第一轮15邻居/.2/200epochs；第二轮30/.3/200；A9文件名含400但无生成调用','H30 30/.3/500；20261025两个代码组合已各做一次','明确不同','S36–37,64–65；A9；H30 config','文件名不是有效参数回执；不以岛数择优。')
row('随机性','种子/距离','未报告','相关调用未显式seed/metric，无环境锁','H30 seed20260827,UMAP cosine；PCA与graph按固定记录','作者未交代','5脚本相应调用；H30 config','复用现代环境时显式记录适配种子和距离，不称原作者种子。')
row('版本','软件','Seurat5.1.0、DoubleFinder2.0.4、CellRanger6.0.0；Harmony/Python未知','无sessionInfo；scCustomize旁4.3.0.1/4.3.3为依赖备注','本次加载R4.5.3/Seurat5.6.0/Harmony2.0.5；H30预检umap-learn.5.12','明确不同','PDF30/14；C7；02_environment_reuse_fixed01.json','旧全文synthetic回执与当前pipeline/config hash一致，已复用。新父层适配链还未建完整预检。')
row('鼠代码','CD8展示是否重算','正文进一步注释CD8/CD4，未说单独CD8再PCA','C13–26 subset/DimPlot，继承TNK坐标；无独立CD8 RunPCA/Harmony/UMAP','H30是CD8专属重算坐标','明确不同','PDF40/24；C13–26','应同时展示父TNK坐标中CD8和独立CD8适配图；后者不得称小鼠代码原法。')
row('鼠代码','删簇/坐标','论文未报告对应删簇细节','S42列表实际还不含0；A20–22保留指定55簇；C21–25按矩形坐标筛细胞','未照搬这些名单或范围','必要适配','S40–43；A19–22；C20–25','S注释称去B是初步依据，实际排除各簇仍缺marker/对象；不移植编号或坐标。')
row('CD8入口','RNA及CD4排除','表2.9 Cd8T印为Cd8a/Cd8d，DP/Mix另列；人CD8细胞门不详','按已人工命名的CD8类subset，无通用RNA阈值分类器','原core0/2/4/11允许T≥2或CD8≥1，同时CD4 RNA未检出；mixed5/12/13/14要求T≥2+多markerCD8支持','明确不同','PDF31/15；C13–15；freeze_cd8_entry_reviewed_v1.R:35–74','我方CD4 RNA门使选入后CD4 counts全0，不能作为独立蛋白阴性的证明。')
row('CD8入口','蛋白/MAIT/γδ/NK','单细胞图未给RNA+ADT联合入口；流式是另项实验','A39–48另有MIX/NK/NKT/γδ/DP；未见人MAIT条件','原门gammadelta/MAIT/myeloid hits<2；MAIT-like单独HOLD；642蛋白CD4候选排除仅独立敏感性','明确不同','PDF35/19；A39–48；freeze入口35–74；已有642候选表','不能用流式门替代作者scRNA门，也不能将细胞毒性NKG7阳性直接排作NK。')
row('状态/鼠主实验','naive vs Tcf7hi','Naive Sell+Ccr7+Cd44−；Tcf7hi兼Cd44/Nkg7效应与Sell/Ccr7/Il7r记忆；两者均高Tcf7','A30 naive；A31–33 Tcm/NK_like/Gzmk；Tcf7hi/lo改名在A35/37被注释，C14却依赖新名','C7是TCF7/LEF1/CCR7记忆归巢候选；C9偏效应边界','尚未核实','PDF40–42/24–26；A30–37；C13–14','作者最终映射缺失；C7不能仅靠TCF7命名成小鼠Tcf7hi或Tpex。')
row('状态/3.11','人颈动脉定义','簇5记忆CCR7/SELL/CD44，TCF7检出35.7%；其余偏NKG7/GZMK/CCL5和部分耗竭','无该分支代码','C7有记忆程序，与该语境更接近；未知是否完整复现CD44及效应/naive对照','作者未交代','PDF48–50/32–34','不按TCF7>0逐细胞认证，不能把35.7%当通用阳性阈值。')
row('状态/3.12','人冠脉定义','以GZMK/GZMB效应为主，未见明显TCF7记忆类','无该分支代码','我们有C7记忆程序，来源及病例构成不同','明确不同','PDF49/33、51/35','组织相近不保证相同状态比例；不能为匹配论文而删C7。')
row('状态/3.18','PVAT簇合并','5计算簇→3状态，TCF7hi CD44+SELL+ 7.17%；另外GZMKhi/PRF1hi TCF7lo','无5簇到3状态映射','13个H30计算簇，已有主要/细分状态独立预览','作者未交代','PDF58–59/42–43','C7/C9需要逐细胞对应和多marker证据；不可照抄PVAT五簇编号或比例。')
row('固定名单对照','方法效应隔离','非论文独立实验','明确参数能迁移，删簇不能直接迁移','16323名单已有2000/30 H30与3000/50→25、两组UMAP及1.2/7.5；15681名单有HVG/lambda对照','必要适配','LUO_AUTHOR_CODE_RUN_v1/run01/delivery_complete.json；LUO_HVG_LAMBDA_v1/run01/finished.json','复用已完成结果作为相同细胞的方法对照，不重复计算或冒称本轮父层复现。')
for r in rows:
 r['原始证据位置']=r['原始证据位置'].replace('01_integrate_annotate_major.R:57–68','01_integrate_annotate_major.R:64–75').replace('01_integrate:104–113','01_integrate_annotate_major.R:94–102').replace('02_tcell_recluster_annotate.R:87–94','02_tcell_recluster_annotate.R:80–87').replace('02_tcell:87–94','02_tcell_recluster_annotate.R:80–87').replace('01_integrate:32,57–68','01_integrate_annotate_major.R:32,64–75').replace('luo_upstream_v1/pipeline.R:18','luo_upstream_v1/pipeline.R:19')
df=pd.DataFrame(rows);df.to_csv(T/'09_论文_作者代码_现有流程逐项对照.csv',index=False,encoding='utf-8-sig')
aliases='S=step2_recluster.R；A=天舟T重聚后第一步分析.R；C=干CD8.R；E=自跑数据.R。行号来自规范换行后的凭据脱敏阅读副本。PDF页=印刷页+16，仅正文适用。'
md='# 罗仁飞论文逐层方法核对｜第一阶段\n\n2026-11-05。已完成原文/代码核对、现有入口逐细胞闭合及环境可复用性检查。**新的父对象逐层科学重跑尚未启动，整体任务未完成。**\n\n'+aliases+'\n\n'
md+='|对应部分|环节|论文原文|作者代码|我们现有流程|判定|原始证据位置|采用依据或缺口|\n|---|---|---|---|---|---|---|---|\n'
for r in rows:md+='|'+'|'.join(str(v).replace('|','/') for v in r.values())+'|\n'
(D/'01_逐项方法对照.md').write_text(md,encoding='utf-8')
plan='''# 需裁决的科学选择与独立分支设计

当前仅完成第一阶段核对。以下为具体待确认方案，不是已经运行的方法。

1. **QC缺口**：不将论文“UMI≥1000去除”套用于人源数据，不擅改成10000。建议主适配分支从现有QC后大类父对象开始，继承其细胞；清楚声明未复现原始FASTQ/QC。按样本报告缺失MT及既有双细胞证据。未取得原捕获库/算法参数时保留疑似标记，不新增正式删细胞规则。文字阈值只作描述性影响审计。
2. **T/TNK入口和方法**：以3.12作为主要组织对照。拟从262773大类父对象提取当前reviewed T+NK（48460+5936），加入已有GSE184073的1323个T，形成55719个T/NK上下文细胞。保留3594个大类混合待定细胞的旁路证据，不自动恢复。独立设“人源文字方法适配版”2000HVG/PCA30/Harmony30/图30/res0.6/UMAP30邻居0.3/500轮和“小鼠TNK代码迁移版”3000HVG/PCA50/Harmony50/图25/res1.2/UMAP15邻居0.2/200轮。前者未写参数借用已验证H30配置，后者使用当前环境默认的自动lambda/max_iter10并显式记录。前者不冒称3.12原代码，后者不冒称人源流程。两条使用同一入口，固定seed20260827/UMAP cosine；不复制作者删簇或坐标筛选，不为复现岛数扫描参数。
3. **CD8入口裁决分两阶段**：新TNK分群完成后，先交付按新簇/样本的CD3D/E/TRAC、CD8A/B、CD4及MAIT/γδ/NK/髓系证据、蛋白与旧入口交叉表，形成每簇明确“选入/排除/待定”候选名单，再裁决父层导出的新CD8入口。暂不预设RNA>0门、蛋白阳性门或按旧簇编号分类。不把642、54或3个既有审核名单自动删去/加回新入口。固定16323和15681对照复用；作者小鼠CD8图沿TNK坐标另行展示。独立CD8重新计算仅命名“方法适配版”，且必须在具体新入口确认后进行。

建议先确认1–2，并同意3的先证据后入口方式。它允许完成真正从父对象开始的T/NK重跑，同时避免事前虚构作者CD8分类器。

资源拟定：全组织父对象只加载一次，顺序提取T/NK和必要的混合边界证据；读取阶段8 CPU/96 GiB上限，执行前核实际可用内存，若不够则停止并报告。两个TNK分支各4 CPU/32 GiB，总8 CPU/64 GiB，资源不足顺序运行；每个UMAP单线程，无嵌套超配。图像/局部统计最多4线程。新分支以合成全组织→subset→两分支→barcodes/marker导出完整预检通过为运行条件。现有H30 synthetic PASS不能替代新增父层接口预检。

验收：各层marker、各sample_batch/来源支持、来源主导岛、高维k20邻域/相邻簇样本内表达差异、深度/QC关联、PCA→Harmony邻域变化；三种编号用barcode交叉映射。病例层比较不以细胞作独立患者。没有新疾病DE、富集或新队列。

需向作者索取：四部分各自的最终对象及barcode/sample映射、每层保留名单与理由、QC的UMI原始数值和不等号、双细胞执行参数/日志、Harmony及UMAP实际版本/参数、3.11 CD8A亚群门、3.12具体输入层级、3.18五簇到三状态映射、小鼠最终Tcf7hi/lo启用注释、200/400 epochs分支对应关系。仅源代码片段不能补全这些证据。
'''
(D/'02_集中裁决项与执行分支.md').write_text(plan,encoding='utf-8')
conclusion='''# 阶段结论与证据边界

**已验证**：父级全组织262773细胞有明显大类分区，T层49783细胞主体已紧密相邻，现有CD8图是后续的专属重算。48460个大类T与T层相应条码、来源、样本一一对应，加1323个既有分选T；原T层到16323固定CD8的名单完全闭合。另5936个父级NK没有进入旧T层。这将调查位置前移到了T/TNK入口和T层表达空间，但未建立因果归属。

**现有受控结果已完成，本轮复用**：固定CD8的3000HVG/50PC/25维作者参数对照没有整体生成孤岛；代表样本独立上游未用Harmony也有连接主体；仅排除642个蛋白CD4候选未加强三条重点旧边界；HVG来源平衡与自动lambda未全面改善。它们降低了“仅UMAP参数、仅Harmony、仅这642个细胞”作为唯一解释的支持程度，仍不能排除父层漏选/混入、深度、特征空间及部分过校正。

**值得保留的状态**：C7的TCF7/LEF1/CCR7相关记忆归巢程序跨PC及部分样本稳定，可保留为候选状态。它不等于小鼠论文中同时有记忆和效应特征的Tcf7hi，也不是Tpex功能认证。C9多为效应/记忆边界，不宜强认定独立干细胞样群。C1/C3、C2/C5的经典marker区分弱，适合在主要状态展示中考虑归入较宽状态，同时保留原计算簇用于分析；不能因这项描述性面板弱就自动合并所有全基因差异。

**新发现的记录一致性问题**：本地旧大类gate和历史图包含577个Mixed_T_pDC_exclude，远端当前metadata、逐细胞表、代码和gate将这些细胞归Dendritic；混合排除4171→3594。大类24选入T的77及大类19的642不变。远端T对象MD5 b67b6fb6eb175330897497dd49b8ee6e、T复核metadata MD5 3954056e4da167eadcce4e6639e25aac 与原冻结脚本一致。此次没有覆盖旧记录；此差异未改变已核实T入口，但旧图不能无说明作为当前大类标签图。

**环境**：现行pipeline/config与既有240细胞完整合成PASS回执哈希相同；实际远端R4.5.3/Seurat5.6.0/Harmony2.0.5包和Python UMAP导入通过。首次--vanilla检查缺少原R_LIBS_USER，已恢复已有库路径后通过，无安装升级。尚未运行新增父层适配完整预检，不能宣称新的三层科学流水线已可用。

**未完成**：新的大类/TNK/CD8逐层重跑、新入口选入/漏选/混入裁决、全新三层高维诊断、独立复现图和最终因果结论。三层页面当前列的是原论文图与历史/现有结果，独立复现列明确空缺。没有作者原数据复现；已完成的固定名单工作属于参数迁移/探索性适配。

**目前可回答的一句话**：现有证据说明紧密结构在T细胞层已经存在，并伴随若干CD8内部弱边界；在父级T/NK与CD8入口尚未按明确适配方案重新验证前，主要成因仍尚不能确定，尤其不能断定数据质量差、Harmony过校正或纯生物连续性。
'''
(D/'03_阶段结论.md').write_text(conclusion,encoding='utf-8')
def block(s):return ''.join('<p>'+html.escape(x)+'</p>' for x in s.split('\n\n') if x.strip())
style='body{font:16px/1.7 system-ui,"Microsoft YaHei";max-width:1500px;margin:auto;padding:28px;color:#243746;background:#f6f8fb}h1,h2{line-height:1.3}section{background:white;padding:22px;margin:20px 0;border-radius:12px}table{border-collapse:collapse;font-size:13px;min-width:1200px}td,th{border:1px solid #dbe2ea;padding:9px;vertical-align:top}th{background:#eaf1f6}.scroll{overflow:auto}.grid{display:grid;grid-template-columns:repeat(3,1fr);gap:15px}.card{border:1px solid #dbe2ea;padding:15px}img{width:100%;object-fit:contain}a{color:#21649a}.pending{background:#fff4d9;padding:20px}.flows{display:grid;grid-template-columns:repeat(4,1fr);gap:15px}.flow{white-space:pre-line;background:#edf3f8;padding:16px}pre{white-space:pre-wrap} @media(max-width:800px){.grid,.flows{grid-template-columns:1fr}}'
text=f'<!doctype html><html lang="zh-CN"><meta charset="utf-8"><title>罗论文逐层核对｜第一阶段</title><style>{style}</style><h1>罗仁飞论文逐层方法核对</h1><p>2026-11-05 · LUO_LAYER_AUDIT_v1 · 第一阶段交付</p><div class="pending">原文、代码与现有入口核对已完成。新的父对象逐层科学复现尚未启动；本页不是最终复现验收。</div>'
text+='<section><h2>四条路径分别核对</h2><div class="flows">'
flows=[('我们实际路径','四库大类262773\n↓ reviewed T 48460（NK5936未入）\n＋既有分选T1323\n↓ T层重算49783\n↓ cluster＋cell gate\nCD8 KEEP16323\n↓ CD8专属H30\n另642暂排敏感性15681'),('小鼠主实验/包内代码','论文全组织26089→21簇/13类型\n↓ T＋NK\n代码两轮上游＋人工删簇\n↓ 另一缺失父对象res7.5\n人工合并CD4/CD8等\n↓ CD8继承父TNK坐标\n代码有矩形删细胞，最终应用未知'),('人3.11 / 人3.12','3.11：三个人颈动脉队列\n↓ CD8A相关亚群提取\n↓ 重聚类9簇\n提取精确条件未报告\n\n3.12：GSE196943冠脉\nT亚群UMAP＋CD8状态描述\n中间步骤未独立报告'),('人PVAT 3.18','GSE233870 PVAT基质血管部分\n↓ 全部细胞重新UMAP\n↓ CD3E/NKG7识别TNK\n↓ CD8提取与重聚类\n5计算簇→3状态\n具体提取门和合并映射缺失')]
for a,b in flows:text+=f'<div class="flow"><b>{a}</b>\n{b}</div>'
text+='</div><p>主组织对照为人冠脉图3.12；不把小鼠参数、颈动脉入口和PVAT状态拼成作者原法。原始论文见各页原图。</p></section>'
text+='<section><h2>同层级原图与现有结果</h2><p>论文不同部分分别标明。大类/T层现有图为历史已发表于本项目的图；大类旧标签与当前表有577细胞路由差异，见结论。新复现列未填入旧结果。</p>'
for label,paper,ours,caption in [('L1 大类','evidence/PDF_59.png','assets/major_legacy.png','论文PVAT3.18含大类；与冠脉不是同组织。图3.12未单独给大类图。'),('L2 T/TNK','evidence/PDF_51.png','assets/T_legacy.png','主要组织对照：冠脉3.12。论文称T亚群；我方T层含CD4/CD8等，没有父级NK。'),('L3 CD8','evidence/PDF_59.png','assets/CD8_existing.png','PVAT3.18是明确独立CD8重聚类参照。右侧现有图为15681敏感性坐标、H30原标签；不是新入口复现。')]:
 text+=f'<h3>{label}</h3><p>{caption}</p><div class="grid"><div class="card">论文原页<a href="{paper}"><img src="{paper}"></a></div><div class="card">现有/历史结果<a href="{ours}"><img src="{ours}"></a></div><div class="card pending">独立逐层复现：尚未运行。待科学适配选择确认后，先完成新父层链路合成预检。</div></div>'
text+='<p><a href="evidence/PDF_40.png">小鼠图3.3原页</a> · <a href="evidence/PDF_50.png">人颈动脉图3.11原页</a> · <a href="evidence/PDF_30.png">QC争议原页</a></p></section>'
text+='<section><h2>逐项方法对照</h2><p>'+aliases+'</p><p><a href="01_逐项方法对照.md">完整Markdown</a> · <a href="../../results/tables/LUO_LAYER_AUDIT_v1/09_论文_作者代码_现有流程逐项对照.csv">可筛选CSV</a> · <a href="../罗论文代码归档与流程核查_20261025_v1/00_代码流程与差异入口.html">作者五脚本行号入口</a></p><div class="scroll">'+df.to_html(index=False,escape=True)+'</div></section>'
text+='<section><h2>每层每样本的细胞流转</h2><p>已核验262773→48460＋1323→49783→16323；另5936 NK未进原T层。原T层KEEP16323、HOLD8869、HOLD_MAIT2663、DROP21928。样本单位是sample_batch。</p>'
for f in sorted(T.glob('*.csv')):text+=f'<p><a href="../../results/tables/LUO_LAYER_AUDIT_v1/{f.name}">{f.name}</a></p>'
text+='</section><section><h2>集中裁决项</h2>'+block(plan)+'<a href="02_集中裁决项与执行分支.md">方案文档</a></section><section><h2>阶段结论</h2>'+block(conclusion)+'</section>'
text+='<section><h2>复用的运行证据</h2>'
for label,path in [('固定16323作者参数重跑','../作者代码参数独立重跑_20261025_v1/00_新旧UMAP对照.html'),('642候选独立暂排对照','../CD4疑似混入与聚类边界对照_20261104_v1/00_对照结果.html'),('代表样本独立上游','../代表样本独立上游对照_20261026_v1/00_对照结果.html'),('HVG与自动lambda','../HVG来源平衡与Harmony自动lambda_20261104_v1/00_对照结果.html'),('规模与深度匹配','../数据库大小与跨队列分离对照_20261104_v1/00_结果入口.html'),('入口记忆群蛋白核查','../聚类入口记忆群核查_20261026_v1/00_入口核查结果.html')]:text+=f'<p><a href="{path}">{label}</a></p>'
text+='</section></html>'
(D/'00_逐层核对入口.html').write_text(text,encoding='utf-8')
print('wrote',len(rows),'method rows')

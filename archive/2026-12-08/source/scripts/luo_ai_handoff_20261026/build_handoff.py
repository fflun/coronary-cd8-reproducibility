"""Package an evidence-grounded handoff; never reads RDS or executes analysis."""
from pathlib import Path
import csv,hashlib,json,shutil,zipfile,html,re,sys

ROOT=Path(__file__).resolve().parents[2]
OUT=ROOT/'reports/其他AI交接_罗论文复现与UMAP诊断_20261026_v1'
assert not OUT.exists(),'Use a new version rather than overwrite a handoff'
OUT.mkdir(parents=True)
E=OUT/'证据';E.mkdir()
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
rows=[]
def copy(src,label=None):
 p=ROOT/src;assert p.is_file(),src
 name=label or p.name
 dest=E/name
 assert not dest.exists(),name
 shutil.copy2(p,dest)
 assert sha(p)==sha(dest)
 rows.append({'包内文件':'证据/'+name,'原项目相对路径':src,'字节数':p.stat().st_size,'SHA256':sha(p)})
 return '证据/'+name

sources=[
 ('references/403007220014_罗仁飞_学位论文.pdf','01_罗仁飞_学位论文.pdf'),
 ('references/罗论文用户提供代码_20261025_v1/细胞分群代码_凭据脱敏.zip','02_作者提供代码_仅凭据脱敏版.zip'),
 ('AGENTS.md','03_项目长期规则_本地文件快照.md'),
 ('reports/罗论文全文重读与UMAP核查_20261023_v2/重读结论与方法核查.md','04_罗论文全文重读.md'),
 ('reports/罗论文独立重算_20261023_v1/参数与作者待确认项.md','05_论文文字独立实现_参数.md'),
 ('reports/罗论文分离原因诊断_20261023_v1/诊断结论与方法.md','06_六组UMAP与Harmony诊断.md'),
 ('reports/罗论文分离原因诊断_20261023_v1/罗论文逐项一致性核查.md','07_论文方法一致性核查.md'),
 ('reports/上游PC与SCT_RPCA对照_20261023_v1/结论与证据.md','08_九组上游_PC与SCT_RPCA_结果.md'),
 ('reports/上游PC与SCT_RPCA对照_20261023_v1/分析设计与参数.md','09_九组上游_参数.md'),
 ('reports/Harmony稳定marker与簇取舍核查_20261023_v1/核查结论与取舍建议.md','10_稳定marker与簇取舍.md'),
 ('reports/C7与C9罗论文干细胞样定义对照_20261023_v1/对照结论与证据.md','11_C7与C9定义对照.md'),
 ('reports/罗论文代码归档与流程核查_20261025_v1/流程核查与结论.md','12_作者代码逐项审查.md'),
 ('reports/作者代码参数独立重跑_20261025_v1/结果与参数说明.md','13_作者参数实际重跑.md'),
 ('reports/聚类入口记忆群核查_20261026_v1/核查结论.md','14_第一步_入口核查.md'),
 ('reports/代表样本独立上游对照_20261026_v1/结论与证据.md','15_第二步_代表样本独立上游.md'),
 ('reports/代表样本独立上游对照_20261026_v1/设计与参数.md','16_第二步_设计参数.md'),
 ('reports/第三步状态分层与论文对照_20261026_v1/结论与注释方案.md','17_第三步_状态分层预览.md'),
 ('reports/陆瑶团队血管单细胞论文方法核查_20261023_v1/阅读结论与方法对照.md','18_陆瑶团队相关论文方法.md'),
 ('reports/聚类紧密程度与论文原图对照_20261023_v1/原图比较结论.md','19_论文原图形态比较.md'),
 ('reports/罗论文分离原因诊断_20261023_v1/文献方法对照.md','20_其他人血管单细胞论文方法.md'),
 ('reports/罗论文与导师会议核查_20261023_v1/15群定义对照表.md','21_历史15群定义表_非当前13簇.md'),
 ('reports/罗论文与导师会议核查_20261023_v1/会议逐字稿_原件副本.md','22_用户提供会议逐字稿.md'),
 ('results/LUO_UPSTREAM_RECOMPUTE_v1/run01/resolved_config.json','23_已执行基线完整参数.json'),
 ('results/LUO_SAMPLE_UPSTREAM_v1/run01/config.json','24_已执行单样本对照参数.json'),
 ('results/tables/LUO_STATE_ANNOTATION_PREVIEW_v2/13簇_更新注释与证据.csv','25_13簇_注释与marker样本证据.csv'),
 ('results/tables/LUO_STATE_ANNOTATION_PREVIEW_v2/marker证据_复用既有结果.csv','26_45marker_簇级表达与样本支持.csv'),
 ('results/tables/LUO_HARMONY_MARKER_STABILITY_v1/baseline_cluster_stability.csv','27_PC稳定性.csv'),
 ('results/tables/LUO_HARMONY_MARKER_STABILITY_v1/focus_direct_pair_panel.csv','28_目标群直接配对marker.csv'),
 ('results/tables/LUO_HARMONY_MARKER_STABILITY_v1/version_recommendation_evidence.csv','29_版本比较证据.csv'),
 ('results/tables/LUO_SAMPLE_UPSTREAM_v1/sample_comparison_summary.csv','30_独立样本对照摘要.csv'),
 ('results/tables/LUO_SAMPLE_UPSTREAM_v1/boundary_paired_changes.csv','31_独立样本簇边界比较.csv'),
 ('results/tables/LUO_MEMORY_ENTRY_AUDIT_v1/focus_reasons.csv','32_入口HOLD原因汇总.csv'),
 ('results/tables/LUO_MEMORY_ENTRY_AUDIT_v1/focus_ADT_profiles.csv','33_入口蛋白证据汇总.csv'),
 ('results/figures/LUO_UPSTREAM_RECOMPUTE_v1/07_新UMAP单图.png','图01_基线13簇.png'),
 ('results/figures/LUO_SEPARATION_DIAG_v1/01_六组固定UMAP对照.png','图02_六组固定UMAP.png'),
 ('results/figures/LUO_UPSTREAM_SENSITIVITY_v1/03_各分支新簇着色.png','图03_九组独立上游.png'),
 ('results/figures/LUO_AUTHOR_CODE_RUN_v1/01_旧簇固定颜色_三图对照.png','图04_作者参数与基线_固定旧标签.png'),
 ('results/figures/LUO_AUTHOR_CODE_RUN_v1/02_作者分辨率12与75.png','图05_作者参数_19簇与69簇.png'),
 ('results/figures/LUO_SAMPLE_UPSTREAM_v1/01_三路线旧簇固定颜色.png','图06_独立样本1至4.png'),
 ('results/figures/LUO_SAMPLE_UPSTREAM_v1/02_三路线旧簇固定颜色.png','图07_独立样本5至8.png'),
 ('results/figures/LUO_SAMPLE_UPSTREAM_v1/05_独立簇marker.png','图08_独立样本新簇marker.png'),
 ('results/figures/LUO_STATE_ANNOTATION_PREVIEW_v2/01_主要状态与原簇.png','图09_第三步状态预览.png'),
 ('results/figures/LUO_STATE_ANNOTATION_PREVIEW_v2/02_细分状态marker.png','图10_第三步marker证据.png'),
 ('results/figures/LUO_STATE_ANNOTATION_PREVIEW_v2/03_稳定性与样本支持.png','图11_第三步稳定性及来源.png'),
 ('reports/罗仁飞论文_全文精读_20261021/assets/fig_3_03.png','图12_罗论文图3_3_小鼠TNK.png'),
 ('reports/罗仁飞论文_全文精读_20261021/assets/fig_3_11.png','图13_罗论文图3_11_人颈动脉.png'),
 ('reports/罗仁飞论文_全文精读_20261021/assets/fig_3_12.png','图14_罗论文图3_12_人冠脉.png'),
 ('reports/罗仁飞论文_全文精读_20261021/assets/fig_3_18.png','图15_罗论文图3_18_人PVAT.png'),
 ('reports/陆瑶团队血管单细胞论文方法核查_20261023_v1/sources/PMC10521807_supplementary/atv-43-1867-g004.jpg','图16_ATVB2023_图4.jpg'),
 ('reports/陆瑶团队血管单细胞论文方法核查_20261023_v1/sources/PMC12372736_supplementary/cir-152-537-g003.jpg','图17_Circulation2025_图3.jpg'),
 ('reports/陆瑶团队血管单细胞论文方法核查_20261023_v1/sources/PMC13544581_supplementary/cir-154-909-g001.webp','图18_Circulation2026_图1.webp'),
 ('scripts/luo_upstream_v1/pipeline.R','代码01_本项目基线上游.R'),
 ('scripts/luo_sample_upstream_v1/pipeline.R','代码02_本项目单样本上游.R'),
 ('scripts/luo_state_preview_v2/build_preview.py','代码03_第三步仅解释预览.py'),
 ('scripts/luo_state_preview_v2/note_html.py','note_html.py'),
 ('reports/陆瑶团队血管单细胞论文方法核查_20261023_v1/sources/PMC10521807.xml','34_ATVB2023_开放正文.xml'),
 ('reports/陆瑶团队血管单细胞论文方法核查_20261023_v1/sources/PMC10521807_supplementary/atv-43-1867-s001.pdf','35_ATVB2023_补充材料.pdf'),
 ('reports/陆瑶团队血管单细胞论文方法核查_20261023_v1/sources/PMC12372736_supplementary/cir-152-537-s001.pdf','36_Circulation2025_补充方法.pdf'),
 ('reports/陆瑶团队血管单细胞论文方法核查_20261023_v1/sources/PMC13544581_supplementary/cir-154-909-s004.pdf','37_Circulation2026_补充方法.pdf'),
 ('reports/陆瑶团队血管单细胞论文方法核查_20261023_v1/sources/PMC12372736_methods_p8.png','图19_2025上游方法_第8页.png'),
 ('reports/陆瑶团队血管单细胞论文方法核查_20261023_v1/sources/PMC13544581_methods_p14.png','图20_2026人源RPCA方法_第14页.png'),
]
# Resolve document-name variants by explicit single-directory inventories, never by broad content scans.
fallbacks={
 '04_罗论文全文重读.md':('reports/罗论文全文重读与UMAP核查_20261023_v2','*.md'),
 '10_稳定marker与簇取舍.md':('reports/Harmony稳定marker与簇取舍核查_20261023_v1','*.md'),
 '11_C7与C9定义对照.md':('reports/C7与C9罗论文干细胞样定义对照_20261023_v1','*.md'),
}
resolved=[]
for src,name in sources:
 if not (ROOT/src).is_file() and name in fallbacks:
  folder,pattern=fallbacks[name];options=list((ROOT/folder).glob(pattern))
  assert len(options)==1,(name,[str(p) for p in options])
  src=str(options[0].relative_to(ROOT)).replace('\\','/')
 resolved.append((src,name))
# Verify the entire source list before any evidence copying.
assert all((ROOT/src).is_file() for src,name in resolved),[src for src,name in resolved if not (ROOT/src).is_file()]
for src,name in resolved:copy(src,name)

prompt='''# 直接发给其他AI的任务说明

我正在研究“不同血管疾病中干细胞样CD8+ T细胞的单细胞转录组”。我们的UMAP中央主体一直很紧，老师和其他人认为分得不够开。我们已经多次重跑上游和UMAP，还拿到了罗仁飞提供的一份代码包，但没有得到与他论文相同的分离效果。

请你独立审查这个交接包，不要默认前一个AI的结论正确。先读《01_完整交接说明.md》，再看《02_对话需求与决定索引.md》、罗论文PDF、脱敏作者代码和关键证据图表。

我最想知道：
1. 我们是不是哪里做错了，是否存在输入细胞、基因、metadata、样本、过滤、归一化、特征选择、PCA、整合、图聚类或UMAP接口错误？
2. 哪些簇本来就可能连续，哪些弱边界可能由来源、深度、应激或污染造成？请指出证据，不要只讲“UMAP不用完全分开”。
3. 罗论文具体哪幅图最适合比较？我们到底哪里与论文和作者代码不同？用他的原数据完整复刻，与在我们人源CD8上迁移他的方法，要分别说明。
4. 如果存在有科学依据、可重复的改善方法，请提出受控方案；如果当前证据不足以让所有群成为独立岛，也请直接说明。
5. C7（TCF7/LEF1/CCR7群）与C9，哪个更符合罗的目标群？请同时列支持、不支持及缺失证据，不能直接把TCF7高等同功能性干细胞样。

关键现状：冻结16,323个人源KEEP CD8，13,777基因，5来源、49 sample_batch。当前H30基准13簇C0–C12。此前15群、早期T细胞簇5/12、作者小鼠簇号和新分支A/F簇号互不等同。49批次不是49个已确认独立供体。

已经做过：论文文字独立上游；Harmony前后与六组UMAP；Harmony30/40/50及SCT＋RPCA等九组上游；作者代码可见参数组合重跑；记忆细胞入口与蛋白核查；8个代表sample_batch/5,595细胞独立counts→HVG/PCA对照；主要状态＋细分状态预览。主体均未普遍形成孤岛。请避免重新提出这些作为尚未做过的工作。

当前只请你完成独立审查、纠错意见和下一步设计。本说明不是新的全链重跑或改正式注释授权。如果只能收到文字/图片而无法读取完整对象，明确你能验证到哪一步，不要声称实际重算。

科学计算前先核输入身份、环境和依赖，合成数据预检通过再读真实大对象；新分析使用独立目录，保留旧结果。需要改变细胞定义、QC、批次单位、核心方法、疾病分组或正式注释时，把理由和影响单列。用户允许使用当前可用软件，必须记录实际版本，不要为追求最新升级共享环境。

请按以下格式回答：①结论和证据强弱；②实际流程与论文/代码差异表；③最值得复核的具体错误与文件/代码位置；④最多3项信息增益最高的后续工作及判据；⑤完全复刻仍缺什么。最后用一句话告诉我“建议下一步进行什么”。
'''

full='''# 罗仁飞论文复现与CD8 UMAP分离问题：完整交接说明

整理日期：2026-10-26。用途：让另一个AI独立检查已有分析，判断分离问题，以及评估“完全复刻罗论文”的可行路径。

## 0. 使用这份交接材料的方式

本包整理当前可见对话中的研究需求、用户决定，以及本地已交付的报告、参数、代码与图表；它不是平台导出的全部聊天逐字记录。历史助手的每条原始回复不在当前上下文中，不能补写为逐字原话。用户需求的完整顺序索引见《02_对话需求与决定索引.md》，导师会议原件副本在证据22。

先读本文件和任务说明，再看证据01论文、02脱敏代码、12代码核查、13作者参数实际重跑、15代表样本独立上游、17第三步预览。所有证据文件的原路径、字节数和SHA256见《03_证据文件索引.csv》。本包中的旧报告保留历史原文，旧“未运行/计划”不代表2026-10-26仍未完成，应以本交接时间线和最新实际回执为准。

“已验证”在下文指已有本地脚本、对象/导出、图表和执行回执支持。本轮整理只核对文件、汇总数据及打包完整性，没有独立重新计算所有科学结论。接手AI应对关键点复核，不把前AI的报告当作不可质疑的真值。“待验证”是仍无充分证据；“计划”是尚未实施。

## 1. 用户真正希望解决什么

研究仅限不同血管疾病中干细胞样CD8+ T细胞的单细胞转录组，不混入其他科研项目。用户和导师认为当前多个聚类在UMAP中太紧，与罗及其他发表图的视觉分离有差距。用户反复要求查清：是流程/参数/数据处理错误、整合影响、样本质量问题，还是样本内部状态本来连续；不能只回答“图不重要”，也不能只换画法。

用户希望严格参考罗论文，尤其TCF7/LEF1/CCR7群及C7/C9定义；希望有合理、记录清楚的独立上游对照，并核对marker与样本一致性。若无法完全复刻，要明确哪些参数没报告、哪些需向罗仁飞索取、哪些是我们自己适配。原结果及正式注释保留。

当前授权是整理交接材料；不在此轮自动运行后续深度匹配或改变正式结果。其他AI首先应独立审查，具体新增科学计算的范围需由用户的后续指令确定。

## 2. 当前输入、版本和编号：不要混淆

|项目|当前事实|
|---|---|
|项目根目录|C:/Users/CYZ20/Documents/单细胞测序|
|固定入口|16,323个人源KEEP CD8；13,777个保留基因|
|来源及细胞数|GSE314596 13,330；GSE198750 2,281；GSE184073 382；GSE131778 282；GSE317680 48|
|样本字段|49个sample_batch，有的只有1–4个CD8；不等于49名独立患者|
|来源不平衡|GSE314596占81.66%，来源可能与组织、疾病、技术混杂|
|当前讨论基准|LUO_UPSTREAM_RECOMPUTE_v1及H_sample30_original，C0–C12共13簇|
|历史编号|最初会议15群；早期49,783 T细胞的簇5/12；作者小鼠簇号；作者参数分支A/F；各单样本L簇均为不同编号空间|
|正式状态|正式注释、KEEP/HOLD/DROP及旧结果未因这些预览改变|

原始冻结CD8对象在既有服务器项目中：`/home/data/t130627/coronary_Tcell/atlas/objects/atlas_CD8_only_provisional_v1.rds`，SHA256 `52cf5371482f82c5d12d9af7dd782252395f3ef00e100611893b40808a134634`。H30重新计算对象为同项目`results/LUO_UPSTREAM_RECOMPUTE_v1/run01/luo_upstream_v1.rds`，SHA256 `691461d12906bd5c969ac31211fe2fcb16543c929bad5cc8a06444ec2d12fa0d`。这些是既有清单记录，不表示本次重新连接服务器或确认远端可达。

轻量交接包不含这些大型RDS、完整raw counts、逐细胞barcode名单、服务器凭据或远程连接入口。包内材料足以审查已报告结果和代码，不能独立从counts复跑。其他AI如在同一机器/项目中工作，应按下面本地路径找到导出、核对哈希；如只有本包，必须明确计算限制。

## 3. 实际做过的工作，按时间和证据排序

|时间/阶段|做了什么|结果与限制|
|---|---|---|
|2026-10-21至23：论文与会议|阅读87页罗学位论文；区分人鼠及全组织/TNK/CD8层级，核查历史15群|论文与当前不同输入不能逐群硬映射；PDF页码=印刷页码+16|
|10-23：论文文字独立重算|固定16,323细胞，从counts重做Normalize/HVG/Scale/PCA/Harmony/邻居图/聚类/UMAP|得到13簇；主体仍连续；不只是换绘图|
|10-23：分离原因诊断|Harmony前后、高维近邻、来源内部、样本内部、相邻簇marker及六组UMAP|Harmony确实大幅改变邻域；小min.dist改善局部紧致度，未使主体全面成岛|
|10-23：同团队及其他论文|ATVB2023、Circulation2025/2026等方法和原图|不同物种、层级和验证方法；没有通用拉开参数|
|10-23：九组上游|Harmony 30/40/50 PC，整合单位对照，LN/RPCA及SCT/RPCA|均未普遍成岛；SCT不支持直接替换Harmony主线，亦有深度关联等方面收益|
|10-23：稳定marker/样本审核|30/40/50对应、C7/C9、相邻簇、多marker与配对sample_batch描述|C7记忆轴较稳定；部分细分边界身份弱；不是疾病/供体级显著性验证|
|10-23：初版状态预览|主要状态＋细分状态，未写回对象|不是重聚类；本次10-26更新的是其v2|
|10-25：作者ZIP归档核查|5个R脚本全部阅读、语法解析，脱敏归档|不是一键复现包，有缺对象、探索分支、标签/文件衔接缺口|
|10-25：作者参数实际重跑|固定人CD8，3000HVG/PCA-Harmony50/图25维，r1.2/7.5，两组UMAP|19簇/69簇，布局变但主体仍相连；没有照搬作者删簇或坐标筛细胞|
|10-26第一步：入口审核|早期记忆相关簇5/12的KEEP/HOLD原因及可配对ADT|不支持大批HOLD直接补回CD8；大量可核对部分更接近CD4参考|
|10-26第二步：代表样本独立上游|8个sample_batch、3来源、5,595细胞；每样本counts重选HVG/重做PCA，对比全局PCA与Harmony，24套UMAP|独立路线仍有连续主体；4个主来源样本复现三基因记忆富集；局部Harmony影响存在|
|10-26第三步：更新预览|依据上述结果更新13簇→主要/细分状态、marker及来源稳定性图|仅解释层；坐标与成员精确一致；不声称产生新的分离|

旧诊断里的“来源/样本内部重嵌入”只截取全局PCA，没有重选HVG；第二步才真正按各代表样本从counts独立重跑。这两者不能合并成同一次实验。

## 4. 基线实际方法与六组UMAP结果

H30：LogNormalize(scale.factor=10,000)→vst 2000HVG→仅HVG中心化缩放(scale.max=10，无额外回归)→PCA30→Harmony(sample_batch)→Annoy Euclidean k20/SNN prune1/15→Louvain resolution0.6→UMAP。Harmony固定theta2、sigma0.1、lambda1、nclust100、max_iter20、early_stop TRUE。种子20260827。

UMAP使用umap-learn，30邻居、min.dist0.3、spread1、cosine、500epochs、spectral初始化、learning_rate1、repulsion1、negative_sample_rate5。完整调用见证据23与05。实际环境R4.5.3、Seurat5.6.0、Harmony2.0.5、Python3.12.3、umap-learn0.5.12；用户明确表示版本可用当前版本，不要求一开始就等作者旧版本。版本差异仍需记录。

六组对照为PCA n30/d.3；Harmony n30/d.3、n30/d.1、n30/d0、n15/d.3、n50/d.3。固定n30时min.dist .3→.1→0，二维旧标签轮廓系数.2582→.3039→.3363，但主体仍连接。值来自既有固定标签，不是独立生物真值，不能据此选d0为正式版本。

全局PCA到Harmony的精确欧氏k20近邻重叠21.52%；同来源近邻99.10%→83.83%，同sample_batch52.31%→8.12%。这与下文81.34%不矛盾：下文先限定同一个样本再找邻居，所测量的问题不同。校正前分开的来源岛不能自动解释为真实细胞类型；混合变好也不能证明所有生物信号都被保留。

## 5. 30/40/50 PC与SCT＋RPCA：做过什么，不能简化什么

九分支见证据08/09及图03；保留全部细胞和样本标签。由于单个sample_batch最少1–4细胞，不能逐样本拟合30–50维局部PCA，RPCA按5个来源分层，最小来源48细胞。锚点固定30维，官方输出50维，再取30/40/50构图。这不是逐样本RPCA，也不是50维锚点拟合。

为控制单位变更，另设同dataset单位Harmony及LogNormalize＋RPCA。样本Harmony换为来源Harmony，同批次近邻8.1%→39.4%；不能把单位变更造成的差异都归于RPCA。LN/RPCA→SCT/RPCA30高维邻居仅重叠13.4%，同时改变归一化、特征及输入可用性，不能当纯RPCA单因素。

Harmony30/40/50的marker跨批次相关中位数.649/.662/.681；SCT/RPCA30/40/50为.535/.533/.529。这只是描述指标，有取舍，SCT部分深度关联下降、来源混合/二维邻域保留有所改善。当前无证据只为图更分开就替换主线。SCT候选2000HVG实际PCA使用1731，CCR7/MKI67等部分候选未进入该PCA，RNA仍在。应检查实际特征表，不能假定各分支基因完全一致。

## 6. 作者代码到底给了什么，离完全复刻差在哪里

用户桌面提供原ZIP；项目中只交付已凭据脱敏副本。原包5个R脚本，无RDS/counts/metadata/日志/sessionInfo/锁环境/README，也无人源各图完整入口。代码主体为小鼠T/NK，包含探索与手工映射。不要运行其中部署片段；原材料暴露过凭据，需更换凭据，包内不提供凭据正文。

|脚本|关键内容|
|---|---|
|step2_recluster.R|NormalizeData→vst3000HVG→全基因ScaleData→PCA50→Harmony(orig.ident)，图/UMAP前25维，k20、r1.2；UMAP15/.2/200；按簇号保留后重做上游，第二UMAP30/.3/200|
|天舟T重聚后第一步分析.R|读取未提供的父对象，r7.5，保留指定簇并手工合并；该段未重跑UMAP|
|干CD8.R|继承已注释父T/NK对象及其UMAP；提取CD8；有矩形坐标筛选−8<x<5、−5<y<5；不是只改轴范围|
|CD8T细胞合并注释.R|合并显示标签，未重新聚类|
|自跑数据.R|另一套QC及2000HVG/10或25维的探索分支|

关键缺口：后续读取文件名含0.8/400，但可见生成调用为200epochs，不能从文件名补成实际400；活动保存标签为Naive、CD8Tcm、NK_like、Gzmk，替代Tcf7hi/lo语句被注释，后续又按Tcf7hi/lo取细胞。还有被注释的加载行、对象变量衔接及探索语义问题，详见证据12。不能机械串全部脚本当最终主线，也不能静默替作者启用注释行。

原代码有按簇号排除及坐标筛选语句，但没有最终对象/细胞数，无法认定最终论文确实使用哪次筛选，更不能据此指控作者制造分离。作者小鼠簇号、坐标阈值不能移植到我们的UMAP上做生物QC。

10月25日已经实际重跑了可见的上游参数组合：3000HVG、全基因Scale、PCA/Harmony50、图25维、r1.2与7.5；两组UMAP15/.2/200和30/.3/200。固定我们的人CD8，不重演中间删簇。19簇和69簇均有连续主体。C7的1007/1108（90.9%）落入新A6，A6共1105且有TCF7/LEF1/SELL/CCR7/IL7R组合；C9的304/377落入A10，但仅占A10的36.5%。不同簇编号不能直接对号。

新环境Harmony沿自动lambda、theta2、max_iter10；基线是lambda1/max_iter20。作者未固定实际环境，不能声称两者数值完全一致。改变多个因素的组合分支不能提供单因素因果归因。

## 7. 代表样本真正独立上游：当前最重要的新证据

8个sample_batch分别为GSE314596的sample36(1133)、sample22(1109)、sample46(377)、WashU2(355)、sample37(1104)，GSE198750的GSM5956293(664)、GSM5956291(641)，GSE184073的GSM5577199(212)。总5595。它们是选定的代表批次，不是8名已核实独立供者；另两来源无单批次≥200，仅未纳入这项诊断，不等于判其数据差。

LOCAL逐样本counts→LogNormalize→2000HVG→Scale→PCA30；GLOBAL_PCA/GLOBAL_HARMONY截取冻结全局坐标。在每样本三路线都新构图、r.6聚类及固定UMAP30/.3/500/cosine，24图。

LOCAL簇数依次5/5/3/3/5/3/3/1；全局PCA为5/5/3/3/5/3/4/3；Harmony为5/6/3/3/7/3/4/3。单样本簇数少不证明只有那么多生物类型。

LOCAL与全局PCA的样本内近邻重叠中位数30.63%，全局PCA与Harmony为81.34%。局部HVG与全局HVG仅重合662–1059/2000（33.1%–53.0%）。特征选择/缩放/PCA组合影响大，但没有进一步隔离单一因素。LOCAL主体仍相连，自身标签高维轮廓系数中位数约.040（7个多簇样本）。

固定旧C7/C9比较，5个可评估主来源样本中4个Harmony后边界减弱、1个增强；全局PCA中位.220，Harmony.213，最大单样本下降约.069。它说明局部整合影响，不能称Harmony完全无害；也不足以解释整体拥挤。

独立LOCAL在S01、S02、S04、S05的临时簇支持TCF7/LEF1/CCR7三基因同时描述性富集。它支持记忆程序并非Harmony凭空创造；仍属同一主来源，没有功能身份和跨来源认证。深度/应激相关信号仍明显；尚不能证明全是生物连续谱，也未排除更早QC问题。详细统计和诊断边界见证据15/16。

## 8. 第一阶段入口审核：有没有错误丢掉记忆CD8

早期T图谱49,783细胞的入口规则回放100%匹配。聚焦早期簇5/12共4884：KEEP1001、HOLD3859、DROP24。HOLD互斥主原因：2036个T证据足够但CD8A/B双未检出且无竞争RNA门；1487竞争RNA；324T证据不足；12其他CD8不足。早期5/12不是现在C5/C12。

GSE314596有准确匹配的ADT。2036双未检出HOLD中1858有蛋白，其中早期5的1643、早期12的215细胞均呈中位CD8蛋白CLR0、CD4蛋白较高；各样本中位也更接近CD4参考。不能把RNA中CD4为0当作蛋白CD4阴性。核查不支持大规模直接放回CD8。

严格相对蛋白筛选得到3个优先复核候选；所有HOLD同标准54，其中46竞争RNA、5弱谱系、3较干净。这不是“仅漏3个”的漏失总数估计：严格筛选在KEEP中召回也低。另529个聚焦细胞没有ADT覆盖，全部HOLD的双细胞问题亦未解决。没有恢复任何细胞。

## 9. C7、C9与当前13簇注释预览

|簇|n|当前最保守说明|
|---|---|---|
|C0|3282|GZMK伴FOS/JUN等即时早期/应激表达；保留细分|
|C1|2756|GZMK-I；与C3共享效应宽状态，边界待核|
|C2|1746|IL7R伴细胞毒，较C5响应较高；不等于确定活化类型|
|C3|1659|GZMK-II、MS4A1线索待核；单基因不证明B细胞或双细胞|
|C4|1390|来源相关未定；不强塞论文三类|
|C5|1347|IL7R伴细胞毒，较C2响应较低；不等于静息|
|C6|1332|HLA-II活化/细胞毒；不直接叫耗竭或Tpex|
|C7|1108|TCF7高、记忆归巢富集；Naive/Tcm相关但未分辨|
|C8|576|NKG7/GZMB/PRF1强细胞毒；最接近罗的TCF7lo强细胞毒方向候选|
|C9|377|SELL/IL7R伴GZMK/NKG7边界，独立身份待定|
|C10|317|DDIT3相关弱边界未定|
|C11|255|MKI67/TOP2A增殖叠加程序，基础状态未定|
|C12|178|IFIT1/ISG15 IFN应答程序，基础状态未定|

C7：TCF7/LEF1/CCR7/SELL/IL7R RNA检出64.4%/59.6%/70.4%/68.9%/97.2%；30/40/50共同核心1026/1108=92.6%；21个合格配对sample_batch支持记忆轴，但均来自同一来源。C7有95.7%来自GSE314596。CD44检出67.7%、NKG7 39.1%、GZMB1.8%，效应轴相对较弱。不能把它直接叫纯Naive、确定Tpex或功能性干细胞样。

C9：TCF7/SELL/CCR7/IL7R检出42.2%/39.8%/25.2%/92.0%；NKG7/GZMK为82.8%/96.3%。15个可配对批次，98.7%来自GSE314596，共同核心约69.5%；TCF7/CCR7对其余细胞未通过既有稳定正marker描述门槛。混合记忆/效应方向值得关注，但不能证明是过渡阶段，也不能因效应较强就取代C7成为罗目标群。

罗小鼠论文区分Sell/Ccr7、Cd44阴性描述的Naive，以及记忆Sell/Ccr7/Il7r与效应Cd44/Nkg7并存的Tcf7hi；Tcf7lo更偏细胞毒。不存在可直接移植到人的RNA高低数值门。LEF1可作为辅助支持，论文四基因UCell集合为Tcf7/Sell/Il7r/Ccr7，不含LEF1。本次预览没有改评分或新增阈值。

第三步仅四个显示层：M1 C7记忆归巢；M2 C9待定边界；M3 C0/1/2/3/5/6/8效应宽状态；U C4/10/11/12基础未定。U不是同一种细胞，四层不是四种已经认证的细胞类型。坐标、成员不变，不能把同色展示当作合簇或改善分离。

## 10. 其他论文比较：不要只找分开的例子

|来源|看了什么|可比性及方法|
|---|---|---|
|罗图3.3，小鼠T/NK|含CD4/CD8/NK/DP等大类，部分明显分开|比人CD8-only范围更宽；不要拿大类空隙作内部13簇合格线|
|罗图3.11/3.12/3.18，人源|多个主体相连，3.18五计算簇归三状态|比小鼠TNK更接近我们的问题；并非所有子群是孤岛|
|Sun2023 ATVB，PMID37589134|图4原图及正文/补充；T/NK大类确实有明显空隙|主要小鼠血管模型；30PC；概述Harmony、详细锚点并与Harmony比较，最终分支/UMAP参数不全|
|Sun2025 Circulation，PMID40552421|图3及补充方法第8页|小鼠TNK、2000HVG/40PC/r.4/周期回归；整合及UMAP细节不全；有蛋白验证|
|Wu2026 Circulation，PMID42549511|图1B/I及人源方法第14页|人鼠单核/巨噬亚群明显接触；人分支SCT/PCA50/RPCA、子集重跑；不保证成岛|
|Slysz JCI Insight2023图7|既有原图核查：CD8 GZMK/GZMH区域相连|也包含其他淋巴类别，仅形态参照，不是同输入复现|
|Fernandez NatMed2019 / Depuydt CircRes2020等|既有正文/方法核查，证据20|MNN、CCA/tSNE、CITEseq/TCR/参考注释等不同路线；部分补充图未成功取得，不冒称看过|

老师给的AHA链接与湘雅三医院新闻是同一篇ATVB2023；用户要求继续看同一作者类似文章，按陆瑶/Yao Lu及机构/共同作者消歧。2025/2026有数据复用，不是多份独立验证。

论文链接：
- https://pubmed.ncbi.nlm.nih.gov/37589134/ ，DOI 10.1161/ATVBAHA.123.318762
- https://pubmed.ncbi.nlm.nih.gov/40552421/ ，DOI 10.1161/CIRCULATIONAHA.125.073691
- https://pubmed.ncbi.nlm.nih.gov/42549511/ ，DOI 10.1161/CIRCULATIONAHA.126.080261
- https://insight.jci.org/articles/view/171359/figure/7
- https://www.xy3yy.com/news/kyxx/185019.html

本次是相关论文的目标性比较，不是对“大多数已发表UMAP”的系统抽样。没有统一输入、细胞量和点径，不能量化谁比谁更分开多少。

## 11. “完全复刻”必须分成两件事

**原论文数据上的目标图复现：** 先明确图号、物种、组织及目标panel；拿到完全一致的counts/父Seurat对象、保留细胞清单及次序、特征、metadata、最终活动脚本、注释映射、环境及种子。核对从原数据到目标图的每一步和哈希。若作者CD8继承TNK坐标，就要复现父TNK空间，而不是新拟合CD8空间。历史环境是排除数值差异的工具，但缺输入/分支时仅降版本无济于事。

**把罗方法迁移到我们现有数据：** 人与鼠/细胞范围/采样不同，参数相同不意味着同样UMAP形状。应分别验证入口、谱系、QC、同批次marker、特征表示、整合与邻域，目标是可靠状态定义，不是复制岛的外形。已有作者参数分支只属于这一类的独立适配。

当前不能声称逐细胞、逐参数或图形完全复刻。真正需要向罗索取：
1. 选定目标图最终RDS或精确counts/细胞名单、原始barcode与来源/样本映射。
2. 从输入到目标panel的最终执行脚本、顺序、全部参数及sessionInfo/Python环境。
3. orig.ident实际语义；TNK/CD8入口及子集是否重选HVG/PCA/Harmony/UMAP，还是沿用父坐标。
4. 200/400epochs衔接、最终resolution、seed/metric/backend，及文件名含义。
5. 最终启用的Tcf7hi/lo/Naive映射、过滤前后细胞名单、排除marker/QC依据，坐标筛选是否用于目标图。
6. 人颈动脉、冠脉、PVAT各自的输入和完整人源流程，不能用鼠代码替代。

## 12. 接手AI可以挑战哪些结论，如何提出有信息量的下一步

不要盲目接受“就是连续结构”。先检查旧结论是否受标签来自同一Harmony图、基因参与PCA/打分、自证差异、来源偏斜、样本选择及技术信号影响。检查barcodes/行顺序/基因别名、counts与归一化槽、实际HVG和PCA输入、batch映射、对象/图使用、NA与零混淆。若发现错误，指出证据位置、影响及最小修复，并保留失败记录。

尚未执行、值得设计的方向是：C1/C3、C2/C5、C4/C10和C7/C9在样本内深度匹配后的marker边界，以及结合既有污染/双细胞证据。它是建议，不是当前已运行结果，也不能不加论证地全面回归掉深度/应激/周期。

如提出父TNK继承坐标、技术变量处理或其他上游方案，应先说明改变了什么、为何可比、现有结果能否复用；是否需要新父对象或不同细胞入口。不要再笼统说“试30/40/50PC、RPCA、min.dist0、换resolution”，这些已做过。不要保证新参数会分开，也不要先画好看的再挑支持。

建议最多3项后续工作，每项写清输入/对照、只改变哪些因素、环境与资源、预先固定的比较指标、成功/失败及停止条件。优先多marker、样本/供体结构和高维邻域；二维空白面积是辅助描述。重建簇之后的marker不能完全视为外部独立验证。

## 13. 执行约束与交付要求

读取PROJECT_CURRENT.md、最新用户授权、当前活动任务及AGENTS；STATUS历史“下一步/暂停”不能覆盖新授权。保留所有旧对象、名单、标签、图件和用户改动，独立目录/version；不将大型原始数据/RDS放Git。环境先实际包加载和合成数据链路预检，不能仅写配置就报告通过；优先已有成功私有环境，记录版本/来源/参数，避免重复加载大对象。

科学边界：不按TCF7单基因阈值创建功能身份；多marker/污染/双细胞；批次整合不等于完全消除批次；sample_batch不等于供体；疾病差异优先样本级pseudobulk或体现样本结构的模型。当前没有授权疾病DE/富集、新队列、HOLD恢复、正式合簇或新谱系门。

服务器如需连接：先确认授权和现有进程，不重复启动；临时连接失败后等待60秒，仅重试一次；第二次仍失败立即停止，不换入口绕过。身份/权限问题先查原因。凭据使用既有合法配置，不索取/打印/打包密钥。此包不包含连接凭据。

预期交付：独立结论、证据等级、论文/代码/实际运行差异矩阵、疑似错误的位置与影响、可证伪的后续设计、完全复刻缺件清单。若实际运行，保存环境预检、输入SHA、有效参数/随机种子/资源、真实日志退出码、版本独立图表、旧输入保全及验证范围。只读审查不自行改项目状态；实施阶段按项目规则更新状态。

## 14. 本地完整材料与轻量包边界

本地重要目录：
- results/LUO_UPSTREAM_RECOMPUTE_v1/run01：resolved_config及基线导出。
- results/LUO_SEPARATION_DIAG_v1/run01 和 results/tables/LUO_SEPARATION_DIAG_v1：六组UMAP、高维/相邻簇表。
- results/LUO_UPSTREAM_SENSITIVITY_v1/run01/remote：9组对照；cell_context.csv、labels、embeddings、cell_marker_expression.csv、全基因样本效应。
- results/tables/LUO_HARMONY_MARKER_STABILITY_v1：稳定marker、配对、来源、取舍。
- results/LUO_AUTHOR_CODE_RUN_v1/run01：作者参数分支及回执。
- results/LUO_MEMORY_ENTRY_AUDIT_v1、results/tables/LUO_MEMORY_ENTRY_AUDIT_v1：入口证据；部分逐细胞数据不在轻量包。
- results/LUO_SAMPLE_UPSTREAM_v1/run01/remote/samples/Sxx：单样本context/labels/marker/HVG/3路线坐标、UMAP、marker表及receipt。
- results/tables/LUO_STATE_ANNOTATION_PREVIEW_v2：逐簇及逐细胞独立预览；正式对象未写回。
- scripts/luo_upstream_v1、scripts/luo_sample_upstream_v1、scripts/luo_state_preview_v2：对应实现。

本包源报告中的相对链接仍指原项目目录，部分不在包内；不要把链接缺失认作原分析无证据。本包根《00_阅读入口.html》和《03_证据文件索引.csv》提供实际可用的副本。包内本项目代码仅供审查，路径依赖原工程，非开箱可运行的全数据复现环境。作者代码只用凭据脱敏版，桌面原ZIP不转发。

建议下一步进行什么：请其他AI先独立审查上述证据，明确最可能的具体问题和最有信息量的一项核查，再决定新增计算；若目标是完全复刻，先锁定具体图号与作者最终输入/脚本。
'''

conversation='''# 当前可见对话：需求、授权与决定索引

以下按当前可见消息顺序整理，口语重复作清理；不是聊天逐字导出。只保留与本研究有关的请求。助手历史回答不完整，以证据文件承载实际结果；不编造缺失回复。

1. 用户问：我们聚类marker是否严格按论文，为什么挨得这么紧。
2. 认为罗论文分得较开，要求重新从头到尾读论文，检查能否同样实现。
3. 要按论文方法做独立版本，上游聚类和UMAP都对齐；先列未报告参数、需问罗仁飞及自行适配项，不覆盖原结果。
4. 追问能否直接按流程走、查找作者源代码。
5. 决定不等代码，按论文明确流程重跑；缺失参数合理设定并记录；先检查环境；与原图对比。
6. 明确：软件版本可用最新，不必等旧版本。
7. 多次指出图仍未分开，问方法、处理或样本自身是否难分。
8. 授权先定位原因：Harmony前后、各来源和样本内部、相邻簇marker、固定UMAP参数；先检查环境、保留旧结果；参照其他论文；核查是否真与罗论文毫无差别。
9. 指定ATVB DOI10.1161/ATVBAHA.123.318762和湘雅三医院新闻链接，要求看导师说的新文章。
10. 得知两链接指同文后，补充要求：看同一作者类似文章。
11. 授权固定细胞，环境预检后做30/40/50 PC和SCT＋RPCA独立上游，与现Harmony比marker与样本一致性，记录参数、保留旧结果。
12. 被问到49个sample_batch中1–4个CD8不足以逐样本RPCA时，用户答“你去看最优解是什么”；实际适配为5来源整合层，未删细胞，但没有证明为数学最优。
13. 要核查Harmony30/40/50的稳定marker和样本支持，重点TCF7/LEF1/CCR7群，判断哪个版本可靠及保留/合并建议，暂不改正式注释。
14. 再看自己几个聚类和罗/别人论文原图，评估是否确实太紧。
15. 根据现有marker和样本支持，整理主要状态与细分状态，严格参考罗论文；重点解释TCF7/LEF1/CCR7群；独立预览、不改正式。
16. 重点比较C7和C9谁更接近罗干细胞样群，支持/不支持marker、样本证据和缺失项并列，不改正式注释。
17. 用户把压缩文件放桌面，授权分析归档、看作者怎么做。
18. 要用作者只提供的这个版本及其参数，在我们数据独立跑UMAP，看能否分开。
19. 追问为什么仍不分开，是否数据集/早期分析有问题，是否要更多数据或代码；质疑并非代码问题。
20. 问下一步怎么做，强调老师和别人确实认为分得不够开。
21. 对此前三步建议，要求先完成第一步。
22. 授权在代表样本独立重跑上游，区分整合影响与样本内部连续结构。
23. 问第三步是什么意思，是否说明数据分不开，遇到这种情况怎么办，我们是否严格按ZIP代码。
24. 授权做第三步，并继续比较其他文章的图和方法，定位问题。
25. 助手交付第三步独立预览：保留C7/C8主要状态，C9待定、其他主要/细分状态分层；明确未改变坐标与正式注释；建议后续深度匹配边界核查，尚未运行。
26. 当前请求：把对话内容整理成可交给其他AI的材料，让其他AI独立判断、尝试解决分离问题或评估完全复刻罗论文。

## 贯穿所有阶段的用户要求

- 不能只换画法，要定位并在必要时真实重跑上游。
- 科学计算前先把环境和依赖检查好，减少缺包等重复中断。
- 合理补缺失参数可以，但必须记录，不能冒称论文原值。
- 不覆盖旧结果；正式注释、细胞名单修改需另外明确，不随预览变化。
- 不只评图是否好看，要看多marker和样本支持。
- 参考罗论文、其提供代码及其他相关原始研究，比较输入层级和方法。
- 希望直接推进已授权工作；技术接口和缺依赖按项目规则自行修复，不每个小问题都回问。

## 当前尚未形成的决定

- 没有选定要原数据复刻的唯一论文图号/面板。
- 没有确认C7或C9就是功能性干细胞样。
- 没有批准将C7/C9合并、把所有13簇强归3类或删去未定簇。
- 没有认定整批数据低质或证实早期QC完全无问题。
- 没有执行本轮交接中提到的深度匹配核查、全量重QC或新队列工作。
'''

for name,text in [('00_发给其他AI_可直接复制.txt',prompt),('01_完整交接说明.md',full),('02_对话需求与决定索引.md',conversation)]:
 (OUT/name).write_text(text,encoding='utf-8')
with (OUT/'03_证据文件索引.csv').open('w',encoding='utf-8-sig',newline='') as f:
 w=csv.DictWriter(f,fieldnames=rows[0].keys());w.writeheader();w.writerows(rows)

# This renderer covers the deliberately restricted Markdown used in our new documents.
def inline(t):
 t=html.escape(t)
 t=re.sub(r'\*\*(.*?)\*\*',r'<strong>\1</strong>',t)
 return re.sub(r'`([^`]+)`',r'<code>\1</code>',t)
def render(text):
 out=[];tab=False
 for line in text.splitlines():
  if line.startswith('|'):
   if not line.replace('|','').replace('-','').replace(':','').strip():continue
   if not tab:out.append('<div class="scroll"><table>');tab=True
   out.append('<tr>'+''.join('<td>'+inline(c.strip())+'</td>' for c in line.strip('|').split('|'))+'</tr>');continue
  if tab:out.append('</table></div>');tab=False
  if not line:continue
  n=len(line)-len(line.lstrip('#'))
  if n and line[n:n+1]==' ':out.append(f'<h{min(n+1,4)}>'+inline(line[n+1:])+f'</h{min(n+1,4)}>')
  else:out.append('<p>'+inline(line)+'</p>')
 if tab:out.append('</table></div>')
 return ''.join(out)
body='<h1>交给其他AI：罗论文复现与UMAP分离诊断</h1><p class="banner">2026-10-26 · 整理已有对话和结果 · 此轮没有新增科学计算</p>'
body+='<p>先把 <a href="00_发给其他AI_可直接复制.txt">开场任务说明</a> 发给其他AI，并附本文件夹压缩包。完整交接与全部文件都在本包内；原项目大型RDS/counts未打包。</p>'
body+='<nav><a href="#full">完整交接</a> · <a href="#dialogue">对话索引</a> · <a href="#figures">关键对照图</a> · <a href="#evidence">证据下载</a></nav>'
body+='<details><summary>展开可直接复制的任务说明</summary><pre>'+html.escape(prompt)+'</pre></details>'
body+='<section id="full">'+render(full)+'</section><section id="dialogue">'+render(conversation)+'</section>'
body+='<h2 id="figures">关键对照图</h2>'
for row in rows:
 if row['包内文件'].startswith('证据/图'):
  file=row['包内文件'];body+='<figure><figcaption>'+html.escape(Path(file).stem)+'</figcaption><a href="'+file+'"><img loading="lazy" src="'+file+'" alt="'+html.escape(Path(file).stem)+'"></a></figure>'
body+='<h2 id="evidence">全部证据文件</h2><p><a href="03_证据文件索引.csv">CSV索引：原路径与SHA256</a> · <a href="01_完整交接说明.md">交接Markdown</a> · <a href="02_对话需求与决定索引.md">对话索引Markdown</a></p><ul>'
for row in rows:body+='<li><a href="'+row['包内文件']+'">'+html.escape(Path(row['包内文件']).name)+'</a></li>'
body+='</ul>'
css='body{font-family:Microsoft YaHei,sans-serif;max-width:1200px;padding:0 24px;margin:32px auto;line-height:1.85;color:#203747;background:#f5f8fa}h1{font-size:29px}h2{margin-top:42px}a{color:#18669c}.banner,nav{background:#e3eff6;padding:16px;border-left:4px solid #3676a2}nav{position:sticky;top:0}table{border-collapse:collapse;background:white;font-size:14px}td{border:1px solid #ccd9e2;padding:10px;min-width:80px}.scroll{overflow:auto}figure{background:white;padding:16px;margin:24px 0}figcaption{font-weight:bold}img{display:block;max-width:100%;height:auto;margin:12px auto}pre{white-space:pre-wrap;background:white;padding:22px}code{overflow-wrap:anywhere}details{background:#fff5df;padding:15px;margin:20px 0}'
entry=OUT/'00_阅读入口.html'
entry.write_text('<!doctype html><html lang="zh-CN"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>罗论文与UMAP分析交接</title><style>'+css+'</style><body>'+body+'</body></html>',encoding='utf-8')
for link in re.findall(r'(?:src|href)="([^"]+)"',entry.read_text(encoding='utf-8')):
 if not link.startswith('#'):assert (OUT/html.unescape(link)).is_file(),link

# Preserve sources; record byte-identical copies and inspect the already-sanitized author archive.
for row in rows:assert sha(ROOT/row['原项目相对路径'])==row['SHA256']
with zipfile.ZipFile(E/'02_作者提供代码_仅凭据脱敏版.zip') as z:
 assert z.testzip() is None
receipt={'status':'PASS','scope':'conversation/evidence handoff only; no new scientific computation, no server access','evidence_files':len(rows),'originals_unchanged_sha':True,'local_entry_links_verified':True,'author_zip':'existing credential-redacted copy only','excluded':['large RDS/count matrices','per-cell barcode exports','server credentials','original desktop ZIP'],'source_reports':'historical originals retained; original relative links may require full project','source_script_sha256':sha(Path(__file__))}
(OUT/'04_打包核验回执.json').write_text(json.dumps(receipt,ensure_ascii=False,indent=2),encoding='utf-8')
zip_path=OUT.parent/(OUT.name+'.zip')
assert not zip_path.exists()
with zipfile.ZipFile(zip_path,'w',compression=zipfile.ZIP_DEFLATED,compresslevel=6) as z:
 for p in sorted(OUT.rglob('*')):
  if p.is_file():z.write(p,str(Path(OUT.name)/p.relative_to(OUT)))
with zipfile.ZipFile(zip_path) as z:
 assert z.testzip() is None
 for p in OUT.rglob('*'):
  if p.is_file():assert hashlib.sha256(z.read(str(Path(OUT.name)/p.relative_to(OUT)).replace('\\','/'))).hexdigest()==sha(p)
(OUT.parent/(OUT.name+'_ZIP校验.txt')).write_text(f'SHA256 {sha(zip_path)}\nBYTES {zip_path.stat().st_size}\nArchive and all member bytes verified; originals unchanged.\n',encoding='utf-8')
sys.stdout.reconfigure(encoding='utf-8')
print(json.dumps({'status':'PASS','evidence_files':len(rows),'zip':str(zip_path),'bytes':zip_path.stat().st_size,'entry':str(entry)},ensure_ascii=False))

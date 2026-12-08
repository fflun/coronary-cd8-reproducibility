from common import *
import html,inspect,re
from urllib.parse import quote,unquote,urlparse

p=pd.read_csv(TAB/'T02_patient_comparison_and_eligibility.csv');main=p[p.primary_eligible]
pr=pd.read_csv(TAB/'T05_primary_effects_and_direct_interaction.csv').set_index('endpoint')
cp=pd.read_csv(TAB/'T11_common_patient_C2_composition_standardization.csv')
cs=pd.read_csv(TAB/'T12_composition_sensitivity_effects.csv').set_index('endpoint')
bg=pd.read_csv(TAB/'T22_archived_normalization_and_background_checks.csv')
summary=json.loads((RUN/'analysis_done.json').read_text(encoding='utf-8'))
def relative(path):return Path(os.path.relpath(path,REP)).as_posix()
def link(path,label):return f'[{label}]({quote(relative(path),safe="/._-")})'
def url(path):return quote(relative(path),safe='/._-')

# Administrative and formatting additions only; no new scientific model.
flow=p[['sample_batch','donor_label','HF_group','C2_n_cells','GZMK_n_cells','primary_eligible','eligibility_reason','unique_clinical']].copy()
flow['composition_eligible']=flow.sample_batch.isin(cp.sample_batch)
flow['composition_rule']='Both frozen C2b and remaining C2 >=5 cells; primary eligibility also required'
flow['cell_retention']='All frozen input cells retained; statistical eligibility only'
csv(flow,'T24_all26_patient_flow_and_composition_eligibility.csv')
bygroup=main.groupby('HF_group').agg(patients=('sample_batch','size'),C2_cells=('C2_n_cells','sum'),GZMK_cells=('GZMK_n_cells','sum')).reset_index()
csv(bygroup,'T25_primary_group_denominators.csv')

sources=[
 {'name':'muscat: sample-level differential state analysis','url':'https://pubmed.ncbi.nlm.nih.gov/33257685/','doi':'10.1038/s41467-020-19894-4','role':'Design principle; not run as an RNA-count pipeline'},
 {'name':'diffcyt official workflow','url':'https://bioconductor.org/packages/release/bioc/vignettes/diffcyt/inst/doc/diffcyt_workflow.html','role':'Sample x population protein summaries, paired designs, covariates; full diffcyt pipeline not run'},
 {'name':'SciPy 1.16.3 official resampling implementation','url':'https://github.com/scipy/scipy/blob/v1.16.3/scipy/stats/_resampling.py','role':'Executed package API: exhaustive permutation and BCa bootstrap'},
 {'name':'SciPy 1.16.3 official statistical tests','url':'https://github.com/scipy/scipy/blob/v1.16.3/scipy/stats/_stats_py.py','role':'Executed package API: Welch t and confidence intervals'},
 {'name':'statsmodels 0.14.6 linear models','url':'https://github.com/statsmodels/statsmodels/blob/v0.14.6/statsmodels/regression/linear_model.py','role':'Executed OLS HC3 with t intervals; BH through multipletests'},
 {'name':'Original GSE314596 author repository','url':'https://github.com/jamrute/fap-bite-atherosclerosis','commit':'e64d5773d3d60c0881a88659d6895eb8a8a3bd28','role':'Input provenance from existing local archive; not the source of our C2 clinical contrast'},
]
impl=[]
for f in [stats.ttest_ind,stats.permutation_test,stats.bootstrap,stats.mannwhitneyu,sm.OLS,multipletests]:
 path=Path(inspect.getsourcefile(inspect.unwrap(f)))
 impl.append({'api':f.__name__,'unwrapped_source':str(path),'sha256':sha(path)})
dump(RUN/'method_sources_and_actual_implementations.json',{'references':sources,'actual_implementation_sources':impl,'preflight_wrapper_hash_note':'Original preflight hashes include decorated SciPy wrapper modules; these unwrapped source hashes supplement them, without rewriting original receipt.'})

method_rows=[
 ['研究对象','继承冻结注释','完整 C2=2,153；CD8=15,973；不使用 CD127 重新挑细胞','与本项目旧入口一致','避免用待检验蛋白定义目标群'],
 ['罗论文对应','继承既有簇级人源注释','TCF7hi/CCR7/SELL/CD44 逻辑；本轮不新增细胞身份判定','方法依据继承，非本轮重做全文复现','C2a/b 为本项目细分，不冒充罗论文原群'],
 ['统计单位','muscat / diffcyt 样本级思想','先按患者×状态汇总蛋白；每人等权','必要适配','ADT CLR 不是 RNA raw counts，未照搬 edgeR 计数模型'],
 ['蛋白汇总','diffcyt 常用簇级中位数','主分析均值沿用旧研究量；患者内中位数作敏感性','明确不同并对照','固定状态，不重新 FlowSOM 或聚类'],
 ['归一化','继承原数据实际值','原 279 项 Seurat CLR margin=2（逐细胞）；旧 270 非同型对照 CLR 为敏感性','原值一致；替代版单列','没有重跑 GSE190570，也不混用其 margin=1'],
 ['可评估门槛','恢复原 R 实际筛选条件','C2 至少 8；同患者 GZMK 至少 8；5/10/20/30/50 作敏感性','继承 + 配对适配','不是先前口述的 >=10；本数据 >=8/10 恰好同25人'],
 ['主要比较','患者内参照、组间直接比较','D=C2均值−GZMK均值；比较 HF−Donor；Welch 双侧 95%CI','研究设计适配','不是比较“一个显著另一个不显著”'],
 ['重抽样','SciPy 官方实现','53,130 次穷举学生化统计量标签置换；10,000 次分组患者 BCa','直接使用公开包','患者标签置换检验依赖分布交换假设；不是随机试验'],
 ['临床/技术模型','statsmodels 官方实现','小模型 OLS-HC3，t 区间；年龄、性别、来源、糖尿病与技术变量分别检查','明确适配','不靠显著性选模型；未把 HF 与不重叠 EF 同时强行解释'],
 ['组成检查','直接标准化敏感性','同23人，固定 C2b 权重37.9257%；其余 C2 权重62.0743%','本项目透明适配','不使用疾病标签定权重；不当作因果中介分析'],
 ['多重比较','BH 方法','其他状态3个可估计对照为一组；其他10蛋白为诊断组','公开实现','主假说名义P；本队列已有探索，并非前瞻注册确认'],
 ['稳健性','患者级与抽样诊断','25次留一人、200次患者内两状态等量抽细胞；唯一临床映射子集','固定口径','等细胞抽样区间不是患者效应置信区间'],
 ['独立核算','base R 4.6.1','3端点的Welch、CI、无并列秩和；主D的53,130次穷举','独立实现核验','不把同一数据的第二套算法算作独立生物学验证'],
]
methods=pd.DataFrame(method_rows,columns=['环节','参考方式','本次实际执行','一致或适配','说明'])
csv(methods,'T26_method_alignment_and_adaptations.csv')
method_md='| '+' | '.join(methods.columns)+' |\n|'+ '|'.join(['---']*len(methods.columns))+'|\n'
for row in method_rows:method_md+='| '+' | '.join(row)+' |\n'
method_text=f'''# 方法来源、适配及复现记录

日期：2026-12-06；任务：{TAG}。本次按患者结构组织比较，并使用维护中的公开统计实现；没有照搬别人的细胞阈值，也没有声称执行了完整 diffcyt / muscat 工作流。

{method_md}

## 公开来源

'''+ '\n'.join(f'- [{x["name"]}]({x["url"]})：{x["role"]}。' for x in sources)+f'''

## 环境与固定参数

Python 3.12.10；NumPy 2.5.2；pandas 3.0.5；SciPy 1.16.3；statsmodels 0.14.6；patsy 1.0.2；Matplotlib 3.11.1；独立核验 R 4.6.1。SciPy / statsmodels / patsy 安装在任务私有环境，复用已有基础包，没有升级共享环境。官方 PyPI 轮子及下载哈希保存在 run01；pip 依赖检查通过。

在读取真实数据之前，已通过合成数据的聚合、Welch 区间、70种分配穷举对照、BCa、HC3、组成恒等式、压缩读写与绘图预检。固定种子20261206；1进程，数学库最多2线程；预算4GiB，未连接服务器。任务规模为25人的汇总数据，串行及库内向量化足够。

{link(RUN/'plan.json','运行前方案')}；{link(RUN/'environment_preflight.json','环境预检')}；{link(RUN/'method_sources_and_actual_implementations.json','公开实现与实际源码哈希')}。

## 输入与中间处理

主输入为 M1_pure_cells_6state_DPT_and_FACS.csv.gz 与 M1_donor26_C2a_C2b_clinical_multimodal.csv。以唯一 barcode 对应父 metadata，再以 raw_id 精确对应蛋白深度及归档蛋白；不从文件名猜临床身份。26个样本对应26个冻结供者标签；4份临床综合映射不唯一者保留原分组，并另做排除敏感性。

C2 固定为 new_cluster=LUO_V1_C2；GZMK 等状态完全使用 frozen refined_6state。C2b 完全继承 c2_3way 的 CD69/CD95 双阳标签；C2a=其余 C2，包含750个双低与699个单阳，不统一称为 naïve。

主终点的 CLR 是相对蛋白读数，不是绝对受体分子数，不把 CLR 差换算成“受体少了百分之几”。本分析中的心衰与供体比较也不是“有无动脉粥样硬化”的同义表述。取材、处理和疾病差异可能共同存在。

## 检验与已修复技术项

主要和多数连续端点无并列值，保留旧精确 Mann–Whitney 检验以核对旧结果。对年龄、EF及同型阴性背景的并列值，不报告不校正并列的精确秩和P，改标注含并列校正的渐近诊断P；小样本背景检验仅作辅助。本轮100条相关秩和输出逐项检查，主结果不受该修正影响。

发现导出候选列中 ADT_UMI 被前缀筛选混入“其他蛋白”诊断，已移除，诊断BH组从11项改为10项；未影响主终点。R 独立核验遇到 CSV 的 UTF-8 BOM，已修正读取编码，前两次失败日志保留；最终核验通过。图件修正了长标签裁切与顶端注释遮点，数据未改变。

本次“预先固定”是指本次运行前的方案冻结；同一队列已经做过探索，不等于独立预注册确认。背景归档在主计算后定位，因此单列为事后技术检查。全部候选模型、未显著结果和不可估计结果保留。
'''
(REP/'方法对齐与复现记录.md').write_text(method_text,encoding='utf-8')

def fmt(v):return f'{v:.3f}'
primary_rows=[]
for key,label in [('C2_CD127_mean','完整 C2 的 CD127'),('GZMK_CD127_mean','GZMK 状态的 CD127'),('D_mean','每人的 C2−GZMK 差值（主比较）')]:
 r=pr.loc[key];primary_rows.append([label,fmt(r.mean_Donor),fmt(r.mean_HF),fmt(r.delta_HF_minus_Donor),f'[{r.ci_low:.3f}, {r.ci_high:.3f}]',f'{r.p_welch:.4f}',f'{r.p_mwu_exact:.4f}',f'{r.p_studentized_permutation:.4f}'])
primary_display=pd.DataFrame(primary_rows,columns=['比较对象','供体均值','心衰均值','心衰减供体','95% Welch区间','Welch P','旧秩和P','置换P'])
primary_md='| '+' | '.join(primary_display.columns)+' |\n|'+ '|'.join(['---']*len(primary_display.columns))+'|\n'
for row in primary_rows:primary_md+='| '+' | '.join(row)+' |\n'
figures=[
 ('Fig01_C2_CD127_patient_and_state_contrast','完整 C2 与患者内 GZMK 参照','先看每个人的点，再看右下变化幅度。C2 的绝对组间比较依赖检验方法；C2 相对 GZMK 的差值缩小更一致。'),
 ('Fig02_robustness_and_leave_one_patient_out','常规稳健性与供者影响','逐个去掉25人，方向都保留；去掉其中两位供体后P超过0.05。年龄/性别校正支持原方向，增加糖尿病后P约0.053。'),
 ('Fig03_composition_sensitivity','把 C2 的 A/B 组成统一后会怎样','同一批23人，完整C2的蛋白差异仍在；但相对GZMK的差异从−0.504变为−0.285，P从0.028变为0.167。组成不能忽略，也不能据此断言它解释了全部变化。'),
 ('Fig04_technical_and_background_checks','归一化与阴性背景检查','已有270/279项CLR结果接近；两种背景摘要调整的P分别为0.098与0.021。未获得当前C2逐细胞背景及确认的染色板号，技术影响尚不能完全排除。'),
]
report=f'''# C2 的 CD127 患者级对照：结果与下一步

2026-12-06｜{TAG}｜本次授权内的现有数据计算已完成；旧对象、名单、注释、PPT及旧结果未覆盖。

**可以继续这条路线，但现阶段最准确的发现是：心衰冠脉中，完整 C2 相对同一患者 GZMK 状态的 CD127 差距缩小。它还不是已证实的 C2 特异性 IL-7 功能缺陷。**

## 1. 这次到底比较了什么

使用同一既有冠脉队列的冻结15,973个CD8、其中2,153个C2。保留所有细胞，不重新调UMAP、不改marker、不重新划C2。每名患者先分别计算C2和GZMK状态的CD127均值，再计算二者差值，最后比较心衰与供体。GZMK状态是冻结注释中的另一群CD8，在这里用作同一个人的参照；主要研究对象始终是完整C2。

主比较是 **5名供体与20名心衰（11 ICM、9 NICM）**。26人中sample11只有5个C2，未达到原R代码实际使用的至少8个C2规则，故不进入主统计；其细胞仍保留，最低5个细胞的敏感性分析已包含它。各组进入主比较的细胞总数见T25；这不是把细胞数当作独立样本数。

原CD8入口与C2身份继承本项目已经审定的罗论文人源簇级定义。C2b只是内部补充；本次没有用CD127选择C2或C2b，因此“CD127下降”不是由本轮CD127门控直接制造出来的。

{link(TAB/'T24_all26_patient_flow_and_composition_eligibility.csv','26人纳入及组成比较流转表')} · {link(TAB/'T25_primary_group_denominators.csv','主比较分母')}。

## 2. 明确得到的结果

全部数值为患者级CLR；P为双侧。主比较名义P用于探索性推断。

{primary_md}

旧的完整C2精确秩和P=0.04235成功复现，但均值的Welch P=0.09467，95%区间跨零。两者检验的侧重点不同；不能只取较小P，把完整C2绝对下降写成对所有合理方法都稳定。

直接检验患者内差值时，供体均值1.173、心衰0.738，差−0.435，95%CI[−0.790,−0.080]，Welch P=0.0231；53,130次穷举的学生化置换P=0.0323。这个检验直接回答“C2相对参照状态是否发生不同变化”，比比较两个独立P值更合适。

{link(TAB/'T05_primary_effects_and_direct_interaction.csv','完整主检验（含BCa区间）')}。BCa是小供体数下的另一种敏感性，不因为其区间更窄就替换主Welch区间。

## 3. 稳健性：哪些站得住，哪些没有

- 去掉任意一人，25/25次差值变化都仍为负，范围−0.502至−0.313；其中2次去掉供体后P为0.067/0.071，提示5名供体仍是主要精度短板。
- 年龄+性别模型P=0.030；再加来源代理P=0.046；年龄+性别+糖尿病P=0.053。模型只是敏感性，不能说“所有临床因素已排除”。
- 改用患者内中位数P=0.035；排除4个综合临床映射不唯一的样本，5对16人，P=0.021；排除WashU命名样本P=0.031，方向保留。
- 5/8/10/20/30/50细胞可评估阈值均完整列出；高门槛只剩3位供体，不能因为P变小就选择更高门槛。200次患者内等细胞数抽样，200/200次方向为负；这不增加患者数。
- 对其他CD8状态的直接对照并未形成普遍的C2特异证据：细胞毒性状态BH q=0.399、ISG q=0.895；非C2合并对照P=0.0217，但该次要比较家族BH q=0.0651；增殖状态只有1名可评估供体，不能可靠检验。

## 4. 重要的新发现：C2内部组成影响了解释

在同时具备足够C2a和C2b的同一批23人（4供体、19心衰）中，统一每人的A/B权重后：

- 完整C2本身的蛋白差异仍为负：−0.498，95%CI[−0.889,−0.107]，P=0.0214。
- **C2相对GZMK的差异**从−0.504变为−0.285，P从0.0276变为0.1670，区间跨零。
- C2b单独下降较明显，Welch P=0.0225；C2a其余细胞P=0.178。C2b所占比例组间P=0.379，尚未确认比例本身有稳定疾病差异。

因此不能把主结果简单理解成“每一种C2细胞都同样减少了受体”，也不能反过来说“完全只是A/B比例变了”。统一权重是敏感性分析，并非因果分解；C2a含双低和单阳，不等于全部普通初始细胞。

## 5. 技术影响检查

原279项CLR与归档270项非同型对照CLR精确匹配全部15,973细胞；主差值变化分别−0.4349与−0.4336，替代归一化P=0.0227。患者状态间蛋白测量深度、CLR分母、线粒体比例及Scrublet分数差均做了记录；没有因为某些诊断不显著就判定不存在技术问题。

旧归档同型对照只提供“全来源细胞中位数”和“历史CD8入口q95”等摘要，**不是当前C2每个细胞的背景**。加入全来源同型对照中位数后，主效应−0.389、P=0.098；加入历史CD8 q95后−0.445、P=0.021。另一项历史CD8中位数全部为0，无法用于协变量估计，已标不可估计。

来源代理字段只能区分两个WashU命名样本与其余样本；两个WashU样本都是心衰。它不是经核实的染色板号。供体LVEF 57–75%、心衰7–40%无重叠，不能把HF组间差和LVEF相关当成两次独立证据。取材及处理流程与疾病分组的混杂仍可能存在。

其他10个已导出的蛋白作诊断时，CD49f/ITGA6相对差值下降（BH q=0.0459），CD73/NT5E相对差值上升（q=0.0209）。这些不是惰性阴性对照，只说明目前不是已经证实的“仅CD127特异变化”；它们仍是同队列的探索结果，没有启动新的靶点路线。

## 6. 方法是否对齐其他研究者

对齐的是可靠研究方式：保留既有身份定义、以患者为单位、同患者状态参照、直接检验组间差、报告效应区间、检查组成与技术偏差。参照muscat/diffcyt的设计原则，实际使用官方SciPy及statsmodels实现；并未声称复刻其整套流程。

详细来源、参数、与文献的适配项见{link(REP/'方法对齐与复现记录.md','方法对齐与复现记录')}及{link(TAB/'T26_method_alignment_and_adaptations.csv','逐项方法表')}。本轮是旧队列的进一步探索，不是独立重复验证，也不借更换方法来保证显著。

## 7. 给老师汇报可以怎样说

“我们固定罗论文逻辑下的完整C2，在5名供体和20名心衰患者中，看到C2相对同患者GZMK状态的CD127蛋白差距缩小。患者级和置换检验支持这个方向。但C2内部组成及背景校正会影响证据强度，尚不能判定为C2特异性IL-7功能受损。下一步应在独立冠脉样本、统一处理条件下验证CD127，再做功能刺激。”

## 8. 下一步及证据等级

**已验证**：本报告中的患者级计算、归一化对照、组成对照及R独立复算；61项输入/既有来源文件哈希复核；全部输出独立归档。原C2标签及身份依据沿用既有冻结成果，本轮没有重新鉴定。

**待验证**：独立供者中C2的CD127是否重复下降、不同C2内部状态是否都受影响、染色/取材背景是否充分解释差异、IL-7信号响应与存活是否改变。本次没有确认这些机制，也没有推翻既有C2身份。

**计划**：先做独立供者的组织蛋白验证，均衡安排供体/心衰处理批次，统一冠脉取材层位；用不依赖CD127阈值的身份方案识别目标，并同时保留GZMK参照。若可获得活细胞，在匹配的未刺激/IL-7刺激条件中读出pSTAT5及存活/增殖；确认细胞身份和活选代理可靠后再解释功能。样本量应按先导效应的不确定性和取材可行性规划，不能沿用本次5名供体就宣称验证足够。未启动新队列或湿实验。

**建议下一步：带这四张图先向老师汇报，并优先确认能否取得独立、同流程处理的冠脉供者样本。** 此时继续在同25人上尝试更多P值，不能代替这一步。

## 9. 图表与可复核交付

'''
for name,title,caption in figures:
 report+=f'### {title}\n\n![{title}]({url(FIG/(name+".png"))})\n\n{caption}\n\n'
report+=f'''全部表格：{link(TAB,'表格目录')}；高清PNG/SVG/PDF：{link(FIG,'图件目录')}；{link(RUN/'delivery_QA.json','交付核验回执')}。

主分析所有效应、Welch P、区间及旧秩和均经base R独立复算；主D的53,130种穷举一致。技术日志与失败证据保留在run01/logs，公开包下载及版本可复核。原始研究文件无写入。
'''
(REP/'结果与解释.md').write_text(report,encoding='utf-8')

cards=''
for name,title,caption in figures:
 cards+=f'<section><h2>{html.escape(title)}</h2><p>{html.escape(caption)}</p><a href="{url(FIG/(name+".png"))}"><img src="{url(FIG/(name+".png"))}" alt="{html.escape(title)}" loading="lazy"></a><p class="links"><a href="{url(FIG/(name+".pdf"))}">PDF</a> · <a href="{url(FIG/(name+".svg"))}">SVG</a> · <a href="{url(FIG/(name+".png"))}">300 DPI PNG</a></p></section>'
page=f'''<!doctype html><html lang="zh-CN"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>C2 的 CD127：患者级对照</title><style>
body{{margin:0;background:#f2f5f7;color:#182b39;font:17px/1.75 'Microsoft YaHei',sans-serif}}main{{max-width:1200px;margin:auto;padding:32px 24px}}h1{{font-size:32px;line-height:1.4}}h2{{font-size:23px}}section{{background:white;border:1px solid #dce3e7;border-radius:10px;padding:24px;margin:24px 0}}img{{display:block;width:100%;height:auto}}a{{color:#246499}}.lead{{border-left:5px solid #326b9f;padding:16px 22px;background:#e6eff5;font-size:20px}}.muted{{color:#56636c;font-size:14px}}table{{border-collapse:collapse;width:100%;font-size:14px}}th,td{{padding:10px;border-bottom:1px solid #dce3e7;text-align:left}}th{{background:#eef3f6}}.scroll{{overflow:auto}}.links{{font-size:14px}}@media print{{body{{background:white}}section{{break-inside:avoid}}main{{padding:0}}}}
</style><main><p class="muted">2026-12-06 · {TAG} · 现有数据计算完成</p><h1>C2 的 CD127：差异仍在，但解释需要分层</h1><p class="lead">心衰冠脉中，C2 相对同一患者 GZMK 状态的 CD127 差距缩小。<br>尚不能据此认定 C2 特异性的 IL-7 功能已经受损。</p>
<p>固定15,973个CD8、2,153个C2。主比较5名供体与20名心衰；以患者为统计单位。保留原名单与注释，未更换细胞入口。</p>
<p><a href="{url(REP/'结果与解释.md')}">完整结果与下一步</a> · <a href="{url(REP/'方法对齐与复现记录.md')}">方法来源与适配</a> · <a href="{url(TAB/'T24_all26_patient_flow_and_composition_eligibility.csv')}">26人流转表</a> · <a href="{url(RUN/'delivery_QA.json')}">核验回执</a></p>
<section><h2>先看三个比较</h2><div class="scroll">{primary_display.to_html(index=False,border=0)}</div><p>完整C2本身的下降依赖检验方法；患者内C2−GZMK差值的证据较一致。统一C2内部A/B组成后，相对差异P=0.167；一种背景校正后P=0.098。这些结果全部保留，没有只挑显著模型。</p><p class="muted">CLR为相对蛋白读数；不是受体分子数或百分比。名义P用于同队列探索，独立供者验证尚未完成。</p></section>
{cards}<section><h2>接下来最值得做的事</h2><p>独立冠脉供者、统一取材与处理批次，确认C2的CD127是否重复下降；再验证IL-7刺激后的信号响应和细胞存活。当前证据足以支持提出这个验证问题，还不能给出功能受损结论。</p><p>参考设计：<a href="https://bioconductor.org/packages/release/bioc/vignettes/diffcyt/inst/doc/diffcyt_workflow.html">diffcyt</a> 与 <a href="https://pubmed.ncbi.nlm.nih.gov/33257685/">muscat</a> 的样本级比较原则；实际统计使用官方SciPy/statsmodels。未运行其完整聚类工作流。</p></section></main></html>'''
(REP/'00_CD127结果入口.html').write_text(page,encoding='utf-8')

# Scientific input preservation and independent numerical verification.
inputs=json.loads((RUN/'input_manifest_before.json').read_text(encoding='utf-8'))+json.loads((RUN/'additional_input_manifest.json').read_text(encoding='utf-8'))
checks=[{'path':x['path'],'before':x['sha256'],'after':sha(x['path']),'unchanged':x['sha256']==sha(x['path'])} for x in inputs]
assert all(x['unchanged'] for x in checks)
dump(RUN/'input_manifest_after.json',checks)
r=pd.read_csv(TAB/'T23_independent_baseR_verification.csv').set_index('endpoint')
max_errors={}
for a,b in [('delta_HF_minus_Donor','delta'),('p_welch','p_welch'),('ci_low','ci_low'),('ci_high','ci_high'),('p_mwu_exact','p_mwu')]:
 err=float(np.max(np.abs(pr[a]-r[b])));assert err<1e-12;max_errors[a]=err
assert abs(pr.loc['D_mean','p_studentized_permutation']-r.loc['D_mean','R_primary_permutation_p'])<1e-12
links=[]
for attr,value in re.findall(r'(href|src)="([^"]+)"',page):
 if urlparse(value).scheme or value.startswith('#'):continue
 target=(REP/unquote(value)).resolve();exists=target.exists() or target==(RUN/'delivery_QA.json').resolve()
 links.append({'link':value,'exists':exists});assert exists,value
from PIL import Image
image_checks=[]
for f in FIG.glob('*.png'):
 with Image.open(f) as im:image_checks.append({'file':str(f),'pixels':list(im.size),'dpi':list(im.info.get('dpi',()))})
qa={'status':'PASS','scope':'Authorized existing-cohort C2/CD127 patient-level computational analyses','frozen_cells':15973,'frozen_C2':2153,'patients_total':26,'primary_patients':25,'n_Donor':5,'n_HF':20,'environment_preflight':'PASS before research data read; bounded tie handling synthetic follow-up PASS','preserved_input_files':len(checks),'all_input_hashes_unchanged':True,'independent_R_max_errors':max_errors,'independent_R_primary_exhaustive_permutation':'PASS, 53130 allocations','rank_tie_audit':'PASS, 100 rows plus background summaries checked; only auxiliary tied tests corrected','main_results_unchanged_by_technical_corrections':True,'visual_inspection':'All four final figure previews inspected individually; clipped long labels and overprinted highest points corrected, all points retained','figures':image_checks,'HTML_local_links':links,'scientific_changes':'No new cells, annotations, thresholds for cell identity, cohorts, or UMAP reruns','remaining_scientific_uncertainty':['Independent donor replication','Current C2 per-cell background and verified staining batch','Composition vs within-substate biological change','IL7 functional response'],'not_performed':['New cohort acquisition','Wet-lab experiments','Original-paper complete pipeline rerun','Old PPT modifications']}
dump(RUN/'delivery_QA.json',qa)
assert all((REP/unquote(x['link'])).resolve().exists() for x in links)
files=[*TAB.glob('*.csv'),*FIG.glob('*'),*REP.glob('*'),*Path(__file__).parent.glob('*.py'),*Path(__file__).parent.glob('*.R')]
dump(RUN/'delivery_manifest.json',[{'path':str(f),'bytes':f.stat().st_size,'sha256':sha(f)} for f in files if f.is_file()])
print(json.dumps({'status':'PASS','inputs_preserved':len(checks),'tables':len(list(TAB.glob('*.csv'))),'figures':len(image_checks),'report':str(REP),'primary_C2_cells':int(main.C2_n_cells.sum()),'primary_GZMK_cells':int(main.GZMK_n_cells.sum())},ensure_ascii=False))

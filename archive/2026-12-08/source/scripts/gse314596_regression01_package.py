"""Reports and seal for completed fixed regression; never fits a model."""
from gse314596_regression01 import *
import csv,html,re
def mdtable(df):
 def fmt(x):
  if isinstance(x,(float,np.floating)):return f'{x:.6g}'
  return str(x).replace('|','/')
 return '| '+' | '.join(df.columns)+' |\n| '+' | '.join(['---']*len(df.columns))+' |\n'+'\n'.join('| '+' | '.join(fmt(x) for x in row)+' |' for row in df.itertuples(index=False,name=None))
def report():
 t=pd.read_csv(B/'tables/all_24_indicator_effects.csv');dg=pd.read_csv(B/'tables/model_diagnostics.csv');obs=pd.read_csv(B/'tables/observation_diagnostics.csv');d=pd.read_csv(B/'inputs/regression_input.csv')
 qc=json.loads((B/'receipts/independent_QC.json').read_text());assert qc['status']=='PASS'
 # Save diagnostic flags and observed ranges only; no additional model/test.
 flags=obs.merge(dg[['model_id','cook_threshold','leverage_threshold']],on='model_id',validate='many_to_one')
 flags['cook_flag']=flags.cook>flags.cook_threshold;flags['leverage_flag']=flags.leverage>flags.leverage_threshold;flags['studentized_flag']=abs(flags.studentized)>3
 flags.to_csv(B/'tables/diagnostics_with_flags.csv',index=False,float_format='%.17g')
 ranges=[]
 for scope,s in [('disease21',d[d.HF!='Donor']),('all26',d)]:
  for m in MET:ranges.append(dict(scope=scope,metric=m,min=s[m].min(),max=s[m].max(),sd=s[m].std(ddof=1),requested_increment=5 if m in MET[:2] else .01))
 pd.DataFrame(ranges).to_csv(B/'tables/observed_predictor_ranges.csv',index=False,float_format='%.17g')
 for f in FAMILIES:t[t.family==f].to_csv(B/'tables'/(f+'.csv'),index=False,float_format='%.17g')
 methods='''# 方法与最小适配记录

本任务参考Mulholland等Tpex 2025（doi:10.1038/s44161-025-00713-2）扩展图8g的连续临床评分线性回归及年龄/性别调整逻辑，在现有R环境重新实现。不是原作者临床代码复用；在已核论文、附件目录与本地代码资料中未找到原SPSS语法或回归脚本。原文使用SPSS27，原文图8h的二元斑块Logistic与本任务EF连续结局不同。扩展图8g说明有对数变换，但未取得完整变量/底数/零值语法，本任务按用户批准保持EF百分数，不取对数。

原始文献XML存于inputs/paper_xml.xml并有来源SHA；临床原值由Junedh作者表桥接，完整sampleID与Label一一匹配，采用既定HF etiology，未用Txp/LVAD覆盖病因。原有EF百分数字符串在上一阶段统一为7而非0.07，当前直接使用冻结EF_percent。

固定三个层级：疾病21人EF~cell_metric+Age+Sex；疾病21人加diagnosis；全26人加三类diagnosis。每层级8项，只有一个细胞指标，其余为指定协变量；共24模型。性别参照M，病因/诊断参照NICM，含截距；未纳入交互、未调整其他危险因素、无权重、无供者删除。

R4.6.1 stats::lm普通最小二乘，summary.lm的经典同方差标准误，双侧Student t系数检验，confint.lm的95% t区间，自由度n-rank。非稳健标准误、非bootstrap、非置换；具体实现先于结果冻结在inputs/config.json，不按结果选择估计方法。原单位β为每1个百分点比例或每1程序分；正式效应将比例β及CI乘5，将六程序β及CI乘0.01，单位均为EF百分点，不改变t/P。程序是A+B内平均冻结midrank相对分数，不是跨供者绝对表达，也不是GSEA NES。

每层级单独对8个cell_metric的P作p.adjust(method='BH')。协变量与截距全部保存原P/CI，但不纳入这三个指标检验族，不为协变量另设推断问题。三个族不与上一阶段Spearman/Wilcoxon族混合；全部24项均展示。P、q阈值标记仅为<0.05，不另设趋势显著性阈值。

每个模型输出残差-拟合值、标准化残差Q-Q、scale-location、杠杆-标准化残差及Cook距离。h>2p/n、Cook>4/n、|外部学生化残差|>3为记录性标记，不是排除规则。Q-Q参考线y=x；Cook图按输入顺序对应本地供者表。异方差表现由残差及scale-location图观察，不另拟合辅助回归、未用诊断选择或更换模型。所有观测保留。

环境先用18行人工合成数据验证R入口、系数/CI/P、BH、诊断接口以及Python绘图/UTF8，再读取研究表。复用R4.6.1和既有Python3.12.10/NumPy2.5.2/Pandas3.0.5/Matplotlib3.11.1；SciPy1.16.2来自既有项目私有缓存，无新安装。单进程单内部线程；24个小表模型无明显并行收益，避免启动开销。

独立核对用NumPy SVD求解系数、独立QR协方差与杠杆值、SciPy t尾概率/分位数和直接BH公式，逐一重建设计矩阵、样本名单、缩放和诊断量；这属于必要核验，不是新增科学模型。矩阵/输入严格比较，P使用绝对1e-12/相对1e-10，其他浮点按脚本指定容差；检查表与最大误差完整保留。

最小适配明确包括：Duke→EF；作者PD1指标→冻结8指标；SPSS→成熟R线性模型；年龄/性别沿用，病因/诊断为本队列构成补充；本项目固定三组BH族。未声称原作者方法包含这些本项目特定参数。
'''
 (B/'reports/METHODS_AND_ADAPTATIONS.md').write_text(methods,encoding='utf-8')
 shutil.copy2(B/'reports/METHODS_AND_ADAPTATIONS.md',B/'communication/MINIMAL_ADAPTATIONS.md')
 diagtext=f'''# 诊断与视觉检查记录

已逐图查看3张森林图、6页诊断图（每页4模型×5诊断，共120诊断面板）。标签、数值、区间与坐标完整，无影响读取的裁切或重叠。所有模型供者保留。

24模型中{int((dg.n_leverage_flag>0).sum())}个至少有1个h>2p/n，24个均有1–4个Cook>4/n。全局最大h={dg.max_leverage.max():.6f}、最大Cook={dg.max_cook.max():.6f}；没有Cook>1或|外部学生化残差|>3。阈值以下不能证明没有影响，阈值以上也不等于数据错误。

疾病组Q-Q中部大致沿参考线，部分尾部及Tpex模型存在偏离/聚集。Tpex残差图中低拟合值段残差较集中，高拟合值段更分散，scale-location也有相应表现；这是需要保留的方差不均线索，不能称同方差已被证实。全26模型拟合值形成疾病与Donor两段，间隔与EF原始分布不重叠一致；不能把高拟合段仅5名Donor看成连续覆盖。其他模型局部离散程度亦有变化，小样本图不能排除非线性或异方差。

本轮按批准方案保留经典OLS区间/P，没有因这些表现删供者、改结局尺度、换稳健标准误或增加模型。效应解释须同时查看区间和诊断。疾病21人只有5名女性（ICM仅1名），仍是估计稳定性的实际限制。程序+0.01是统一斜率展示尺度；中央记忆的实际观测跨度小于0.01，所以该缩放是数学单位换算，不代表所有供者都观察到同样幅度的程序变化，见observed_predictor_ranges.csv。

完整逐模型诊断摘要如下；逐供者数值及标记另见tables/diagnostics_with_flags.csv。

'''+mdtable(dg[['model_id','n','rank','df_residual','max_leverage','n_leverage_flag','max_cook','n_cook_flag','n_studentized_abs_gt3']])+'\n'
 (B/'reports/DIAGNOSTIC_REVIEW.md').write_text(diagtext,encoding='utf-8')
 text=f'''# GSE314596 临床线性回归：完整结果

HUMAN-GSE314596-CLINICAL-REGRESSION-01；2026-10-17。

已验证：获批24个普通线性回归全部完成，无新增模型；三个检验族各8项，原始P<0.05均0项、BH q<0.05均0项。Tpex在三个层级均为负效应，区间均跨0。疾病21人主分析与全26人补充完整保留，不以补充替代主分析，也不把未达阈值解释为证明无关系。

比例效应为指标增加5个百分点时EF平均相差的百分点；六程序效应为指标增加0.01分时EF平均相差的百分点。每行单独模型，含指定协变量。完整原单位系数、标准误、t、95%CI、原P均在all_coefficients.csv；指标q只在指标结果表中给出。

'''
 for f in FAMILIES:
  q=t[t.family==f].copy();q['metric']=q.metric.map(dict(zip(MET,LABEL)))
  text+='**'+f+'**\n\n'+mdtable(q[['metric','n','df_residual','increment','effect','effect_ci_low','effect_ci_high','p','q']])+'\n\n'
 text+='''**诊断。** 24个模型全部满秩，主分析4/4、病因调整5/5、全体6/6，自由度17/16/20。残差、异方差表现、杠杆与Cook检查已完整保存；Tpex模型残差有随拟合值增大而更分散的表现，全26模型有明显诊断组分段。未删供者、未加替代模型，经典OLS标准误的假设限制保留。详细见[诊断记录](DIAGNOSTIC_REVIEW.md)。

**来源与适配。** 参考Tpex2025扩展图8g的方法，以R重新实现，不是原作者代码；原始SPSS语法未找到。EF不取对数，A/B及程序不变，详见[方法记录](METHODS_AND_ADAPTATIONS.md)。

'''
 text+=f'**验证。** {qc["checks"]}项独立检查PASS，最大绝对数值误差{qc["max_absolute_error"]:.3g}；P、CI、缩放、设计矩阵、样本键、BH与诊断值核对。原有65项交付文件与本次7个直接来源哈希保持一致。合成预检、正式统计各成功一次；未增加依赖。\n\n'
 text+='**本地交流归档。** 主对话提供的24条消息（06:44:17至08:04:29 UTC）保存为JSON和Markdown，含作者、时间、消息ID；用户批准及确认方案另存。另保存本线程交接与可取得的公开科研回复、结果摘要。该片段不等于整个项目聊天全文，见communication/COVERAGE.md。无第三方上传。\n'
 (B/'reports/REGRESSION_RESULTS.md').write_text(text,encoding='utf-8')
 tpex=t[t.metric=='D_Tpex'];brief='''# 简明读数

24个固定模型已完成，各层级原P<0.05与BH q<0.05均0项。Tpex方向均负，95%CI均跨0。

Tpex每增加0.01分，对应EF平均差（百分点）：

'''+mdtable(tpex[['family','n','effect','effect_ci_low','effect_ci_high','p','q']])+'\n\n三个层级所有8指标均已展示，未选择性报告。所有供者保留；诊断见DIAGNOSTIC_REVIEW.md，完整结果见REGRESSION_RESULTS.md。\n'
 (B/'reports/RESULTS_BRIEF.md').write_text(brief,encoding='utf-8')
 pics=[f'forest_{f}.png' for f in FAMILIES]+[f'diagnostics_{i:02d}.png' for i in range(1,7)]
 page='<!doctype html><meta charset="utf-8"><title>GSE314596 回归结果</title><style>body{max-width:1500px;margin:28px auto;padding:0 24px;font-family:system-ui;line-height:1.6;color:#263442}img{width:100%}table{border-collapse:collapse;font-size:13px}td,th{padding:6px;border-bottom:1px solid #ddd}section{margin-top:38px}</style><h1>GSE314596：24个临床线性回归</h1><p>三层级全部结果；单位为供者。比例+5个百分点、程序+0.01分，效应为EF百分点；R4.6.1普通线性回归，95%CI与各层级BH族8。原P&lt;0.05和q&lt;0.05均0项，所有观测保留。</p>'+t[['family','metric','n','effect','effect_ci_low','effect_ci_high','p','q']].to_html(index=False,float_format=lambda x:f'{x:.5g}')
 page+=''.join('<section><h2>'+html.escape(n)+'</h2><img src="../figures/'+n+'"></section>' for n in pics)
 (B/'reports/RESULTS_AND_FIGURES.html').write_text(page,encoding='utf-8')
 dump(B/'receipts/visual_QA.json',dict(time=now(),status='PASS',reviewer='executing assistant direct view_image inspection',forests=3,diagnostic_sheets=6,diagnostic_panels=120,scientific_assumptions='limitations documented; not a blanket assumption pass',files=[dict(path='figures/'+n,sha256=sha(B/'figures'/n)) for n in pics]))
 # Communication coverage is intentionally bounded, not an entire-chat export claim.
 coverage='''# 交流存档覆盖范围

主对话来源01a13b36-3754-73b6-b882-20222f22e03c通过科研交接提供24条公开可见消息。MAIN_CHAT_CLINICAL_STAGE.json完整保存该数组的消息ID、作者、sent_at与text（JSON空白序列化可变，正文不删节）；Markdown按原顺序生成。范围：2026-10-17T06:44:17.799200+00:00至2026-10-17T08:04:29.137234+00:00。此前项目历史、其他线程、该范围之外的主对话不在这份原文片段中，未声称导出全部历史。用户批准与确认方案由最后两条正文直接生成，旧消息只作历史，不自动触发旧任务。

本执行线程另存EXECUTION_HANDOFF.md（当前执行交接与相关只读交接原文）、THREAD_READONLY_RETURN.md（回归前本线程公开返回正文）、THREAD_PROGRESS.md（本次可取得的公开进度正文）及RESEARCH_CONVERSATION_AND_DECISIONS.md（标明为汇总而非逐字聊天）。未取得的消息ID/发送时间不补造；不访问会话内部存储，不保存私有系统指令、内部记忆或推理。上一临床阶段的完整数字从已封存报告复制保存于PREVIOUS_CLINICAL_RESULTS.md，是科研报告，不冒称聊天原文。

主对话24条JSON为上游提供文本的本地转录；本线程没有独立调用主对话历史接口，因此不能声称与平台数据库逐字核对。已检查条数、唯一ID、时间顺序、JSON/Markdown正文一致、批准正文一致及控制字符。初次转录中LaTeX反斜线beta发生JSON转义问题，已依提供原文修复，初版与修复说明保留日志，不涉及任何科学结果变化。

本目录全部本地保存，无上传、无外部发送、无共享权限修改。完成后的最终读数另存FINAL_DELIVERY_MESSAGE.md。
'''
 (B/'communication/COVERAGE.md').write_text(coverage,encoding='utf-8')
 shutil.copy2(OLD/'reports/GSE314596_CLINICAL_RESULTS.md',B/'communication/PREVIOUS_CLINICAL_RESULTS.md')
 # Preserve the provenance of copied report relative links.
 (B/'communication/PREVIOUS_CLINICAL_RESULTS_SOURCE.txt').write_text('Copied unchanged from '+str(OLD/'reports/GSE314596_CLINICAL_RESULTS.md')+'\nRelative figure links in this historical copy resolve in its ORIGINAL report directory.\nSHA256 '+sha(OLD/'reports/GSE314596_CLINICAL_RESULTS.md')+'\n',encoding='utf-8')
 decisions='''# 科研交流与决定：临床比较完成至回归交付

这是本地证据汇总，不是逐字聊天全文。原文片段见MAIN_CHAT_CLINICAL_STAGE.json及COVERAGE.md。

1. 已验证完成上一临床阶段：26供者ICM12/NICM9/Donor5，8KW与48预设比较/相关、5图32面板、890项独立核对。A中位数9.6753%/8.2700%/5.4286%，B11.8975%/11.6915%/13.6000%。A ICM−Donor +4.2468百分点，P0.051168/q0.307006；程序最小P为central memory ICM−NICM P0.059663/q0.690418；MI内central memory +0.001684，P0.074532/q0.596253。疾病21 EF–Tpex rho−0.395577/P0.075902/q0.607213，全26 rho−0.475360/P0.014118/q0.112940。48项中原P<0.05为1，q<0.05为0。全部原比较值在PREVIOUS_CLINICAL_RESULTS.md，保持原文件内容，非挑选摘要替代完整结果。

2. 方法对照已核：PRDM1分组比较、Tpex人群相关与回归、Cai展示和纵向研究设计是不同证据层。临床回归不等于机制证明，不按论文模块机械扩展。Tpex2025的连续Duke线性回归为本次直接参照，二元斑块Logistic不用于EF；未找到原作者SPSS脚本，准确标为按方法R重实现。已有单细胞作者代码不是这篇临床代码。

3. 只读核对已验证：26人与疾病21的Age/Sex/EF/8指标完整，ICM男性11女性1、NICM男性5女性4、Donor男性2女性3。疾病EF7–40与Donor57–75不重叠；ICM/NICM有年龄与EF重叠。三个拟议模型矩阵满秩4/5/6，自由度17/16/20。该阶段未拟合模型。

4. 用户于2026-10-17T08:04:29.137234+00:00批准严格三层级×8指标，EF不取对数、每模型单一指标、年龄性别及规定诊断调整、全部供者保留、全量报告效应/CI/P/BH，并要求全部信息本地保存。授权原文见USER_APPROVAL.md。

5. 本次已验证：合成预检后只运行一次正式R入口，完成24个OLS模型及120个系数；供者-模型诊断记录544行。独立核对413项，原输入与前阶段结果哈希一致。经典OLS、缩放5/.01和三个BH8均固定，未因P或诊断更换模型。24项原P<0.05为0，q<0.05为0。

'''+brief+'\n\n6. 当前状态：执行完成，等统筹审阅。未计划或启动额外稳健模型、删点模型、TCR/ATAC、cluster6临床或重评分。诊断限制完整保留；后续科学决定另行授权。\n'
 (B/'communication/RESEARCH_CONVERSATION_AND_DECISIONS.md').write_text(decisions,encoding='utf-8')
 (B/'README.md').write_text('''# GSE314596 临床线性回归交付

HUMAN-GSE314596-CLINICAL-REGRESSION-01；EXECUTION COMPLETE / INDEPENDENT QC PASS / AWAITING CONTROLLER REVIEW / STOPPED。

- [简明读数](reports/RESULTS_BRIEF.md) · [完整结果](reports/REGRESSION_RESULTS.md) · [表格和全部图件总览](reports/RESULTS_AND_FIGURES.html)
- [24项指标效应/区间/P/q](tables/all_24_indicator_effects.csv) · [全部120系数](tables/all_coefficients.csv)
- [24模型诊断摘要](tables/model_diagnostics.csv) · [544供者-模型诊断与标记](tables/diagnostics_with_flags.csv) · [诊断阅读记录](reports/DIAGNOSTIC_REVIEW.md)
- [方法与最小适配](reports/METHODS_AND_ADAPTATIONS.md) · [26行冻结输入](inputs/regression_input.csv) · [配置](inputs/config.json) · [来源哈希](inputs/source_manifest.json)
- [独立核对413项](tables/independent_checks.csv) · [环境回执](receipts/preflight.json) · [R会话](tables/R_sessionInfo.txt)
- [主对话24条原文JSON](communication/MAIN_CHAT_CLINICAL_STAGE.json) · [可读Markdown](communication/MAIN_CHAT_CLINICAL_STAGE.md) · [存档覆盖范围](communication/COVERAGE.md)
- [用户批准原文](communication/USER_APPROVAL.md) · [已确认方案](communication/CONFIRMED_PLAN.md) · [科研交流与决定汇总](communication/RESEARCH_CONVERSATION_AND_DECISIONS.md)
- [逐项绝对路径及SHA清单](DELIVERY_MANIFEST.csv) · [封存回执](FINAL_SEAL.json)

figures包含3张森林图PNG/SVG及6页诊断PNG（24模型×5诊断）；designs含24个实际设计矩阵；code保留运行代码快照；logs保留原始stdout/stderr与时间/退出码；administrative_before保留状态文件前快照。所有文件保存在本地，未外传。

复现入口为scripts/gse314596_regression01.py的preflight、prepare、run、verify、render以及gse314596_regression01_package.py的report、seal。当前目录已完成且封存，不应在此重复运行；另行批准复现时使用独立目录并保留冻结方法。预检和正式回归分阶段，已存在有效回执无需重跑前置阶段。没有额外未批准模型。
''',encoding='utf-8')
 for n in ['gse314596_regression01.R','gse314596_regression01.py','gse314596_regression01_package.py']:shutil.copy2(ROOT/'scripts'/n,B/'code'/n)
 log('REPORTS_AND_ARCHIVES_WRITTEN',checks=qc['checks'],figures=9)
 print('Reports, tables, HTML, methods, coverage and decisions written.')
def seal():
 assert not (B/'FINAL_SEAL.json').exists()
 a=json.loads((B/'communication/MAIN_CHAT_CLINICAL_STAGE.json').read_text(encoding='utf-8'));assert len(a)==24 and len({x['id'] for x in a})==24
 assert [x['sent_at'] for x in a]==sorted(x['sent_at'] for x in a)
 md=(B/'communication/MAIN_CHAT_CLINICAL_STAGE.md').read_text(encoding='utf-8')
 assert all(x['text'] in md and x['id'] in md and x['sent_at'] in md for x in a)
 assert (B/'communication/USER_APPROVAL.md').read_text(encoding='utf-8')==a[-1]['text']
 assert (B/'communication/CONFIRMED_PLAN.md').read_text(encoding='utf-8')==a[-2]['text']
 assert not any(ord(c)<32 and c not in '\n\r\t' for x in a for c in x['text'])
 for x in pd.read_csv(OLD/'DELIVERY_MANIFEST.csv').to_dict('records'):assert sha(OLD/x['path'])==x['sha256']
 for x in json.loads((B/'inputs/source_manifest.json').read_text(encoding='utf-8')):assert sha(ROOT/x['path'])==x['sha256']
 t=pd.read_csv(B/'tables/all_24_indicator_effects.csv');assert len(t)==24 and len(pd.read_csv(B/'tables/all_coefficients.csv'))==120 and len(pd.read_csv(B/'tables/observation_diagnostics.csv'))==544
 assert (t.groupby('family').size()==8).all()
 entry='''## 当前完成：2026-10-17 HUMAN-GSE314596-CLINICAL-REGRESSION-01

- 已验证：按用户批准完成三层级×8指标共24个R普通线性回归。疾病21年龄/性别、疾病21加病因、全26加诊断；矩阵秩4/5/6，自由度17/16/20。全部供者保留，无新增模型。三个BH族各8项，原P<0.05和q<0.05均0项。
- Tpex每+0.01分的EF效应依次−7.4032[−17.4561,2.6497]、−7.7526[−18.0026,2.4974]、−8.3125[−16.9161,0.2911]百分点；P0.138670/0.128404/0.057501，q0.841016/0.706085/0.460006。三层完整展示，经典OLS与诊断限制保留。
- 合成预检PASS、正式统计一次退出0；413项独立检查PASS；3森林图及6页120诊断面板已查看。前阶段65文件及7个直接来源SHA不变；120系数/544供者模型诊断全部交付。主对话提供的24条阶段原文及批准/方案/方法适配/执行交接已本地归档，覆盖范围明确，未声称全项目聊天导出。
- [交付索引](results/HUMAN_GSE314596_CLINICAL_REGRESSION_01_v1/README.md)。EXECUTION COMPLETE / INDEPENDENT QC PASS / AWAITING CONTROLLER REVIEW / STOPPED。未上传第三方，未改冻结输入，待统筹审阅，不自动扩大分析。

'''
 p=ROOT/'PROJECT_CURRENT.md';p.write_bytes(entry.encode('utf-8')+p.read_bytes())
 with (ROOT/'STATUS.md').open('ab') as f:f.write(('\n\n'+entry.replace('## 当前完成：','## ')).encode('utf-8'))
 log('DELIVERY_COMPLETE',models=24,coefficient_rows=120,observation_rows=544,communication_messages=24)
 dump(B/'receipts/completion.json',dict(status='EXECUTION COMPLETE / INDEPENDENT QC PASS / AWAITING CONTROLLER REVIEW / STOPPED',time=now(),models=24,coefficient_rows=120,donor_model_rows=544,independent_checks=413,figures_inspected=9,diagnostic_panels=120,prior_files_unchanged=65,direct_sources_unchanged=7,communication_messages=24,communication_scope='Provided clinical-stage fragment only, not all project chats',outstanding_blockers=[],external_upload=False,administrative_updates=[dict(path=n,before_sha=sha(B/'administrative_before'/n),after_sha=sha(ROOT/n)) for n in ['PROJECT_CURRENT.md','STATUS.md']]))
 files=sorted(p for p in B.rglob('*') if p.is_file() and p.name not in ['DELIVERY_MANIFEST.csv','FINAL_SEAL.json'])
 with (B/'DELIVERY_MANIFEST.csv').open('w',encoding='utf-8-sig',newline='') as f:
  w=csv.DictWriter(f,fieldnames=['path','absolute_windows_path','bytes','sha256']);w.writeheader()
  for p in files:w.writerow(dict(path=p.relative_to(B).as_posix(),absolute_windows_path=str(p),bytes=p.stat().st_size,sha256=sha(p)))
 dump(B/'FINAL_SEAL.json',dict(status='COMPLETE',sealed_at=now(),manifest_files=len(files),manifest_sha256=sha(B/'DELIVERY_MANIFEST.csv'),manifest_absolute_path=str(B/'DELIVERY_MANIFEST.csv')))
 print('SEALED',len(files),'files')
if __name__=='__main__':{'report':report,'seal':seal}[sys.argv[1]]()

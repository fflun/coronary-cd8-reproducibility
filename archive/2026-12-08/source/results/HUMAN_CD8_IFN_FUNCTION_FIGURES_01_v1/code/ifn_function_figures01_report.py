"""Write source-backed narrative and read-only ADT catalogue report."""
from pathlib import Path
import pandas as pd, json, hashlib, shutil, html, re
R=Path(__file__).resolve().parents[1];W=R/'results/HUMAN_CD8_IFN_FUNCTION_FIGURES_01_v1';S=R/'results/HUMAN_CD8_IFN_FUNCTION_INVENTORY_01_v1'
def wr(n,t):(W/n).write_text(t,encoding='utf-8')
def read(n):return pd.read_csv(W/'tables'/n,keep_default_na=False,encoding='utf-8-sig')
def mdtable(d):
 cols=list(d.columns);rows=['| '+' | '.join(cols)+' |','|'+'|'.join(['---']*len(cols))+'|']
 rows+=['| '+' | '.join(str(v).replace('|','/') for v in r)+' |' for r in d.itertuples(index=False,name=None)];return '\n'.join(rows)
E=read('FUNCTION_GENES_ALL_EFFECTS_AND_LE.csv');Q=read('FUNCTION_PATIENT_DELTA_EXISTING_SUMMARIES.csv');P=read('FUNCTION_PATHWAYS_ALL_BRANCHES.csv');B=read('SOURCE_BRANCH_INVENTORY.csv');A=read('ADT_FUNCTION_TARGET_AVAILABILITY.csv')
prefix=['GSE253903_RNA','GSE246315_RNA','GSE314596_RNA','GSE196943_RNA','GSE314596_PROTEIN'];labs=['253903','246315','314596 RNA','196943','314596 TR_Tcm']
genes=['HLA-DRB1','CD74','HLA-A','B2M','PSMB9','PSME1','PSME2','GZMA','CD69','MT2A','LY6E']
rows=[]
for g in genes:
 es=E[(E.gene==g)&(E.phase=='baseline')];r=es[es.modality=='RNA_BACKGROUND'].iloc[0];p=es[es.modality=='PROTEIN_BACKGROUND'].iloc[0]
 row={'基因':g,'RNA γLE/可评':f'{r.within_modality_phase_LE_count}/{r.within_modality_phase_evaluable_denominator}','TR_Tcm γLE/可评':f'{p.within_modality_phase_LE_count}/{p.within_modality_phase_evaluable_denominator}'}
 for pre,lab in zip(prefix,labs):
  q=Q[(Q.gene==g)&(Q.branch==pre+'_baseline')].iloc[0];row[lab+' 负向患者']=f'{q.negative}/{q.n_available}'
 rows.append(row)
compact=pd.DataFrame(rows);compact.to_csv(W/'tables/BASELINE_LE_AND_PATIENT_READOUT.csv',index=False,encoding='utf-8-sig')
results='''# 六功能栏结果：低IFN响应伴随的转录特征

HUMAN-CD8-IFN-FUNCTION-FIGURES-01 v1 · 2026-10-19

**已验证：五个基线背景的低IFNγ方向与较低效应/细胞毒转录程序相伴，部分MHC及加工成员患者层较低但存在异质性；不能据此归纳为所有活化或抗原呈递功能一致下降。** 五背景为四个RNA队列，加GSE314596同队列蛋白定义TR_Tcm背景；后者不是第五个独立队列。所有图中效应都是RNA，比较是冻结AB−CU，不与A−B混用。

## 范围与IFN主线

四RNA原入口分别是GSE253903 C1 mixed memory/Tcm/activation、GSE246315作者IL7R-naive、GSE314596 cluster6 naive/Tcm-like、GSE196943既定mixed memory。TR_Tcm为CCR7+CD45RA−CD45RO+，无cluster6限制，A/B仍沿用冻结RNA定义。原患者对数为7、8、16、8、8，不合并为47个独立患者。

原41家族IFNγ基线NES依次−1.728650、−1.340283、−1.700460、−1.513434、−1.664908；原q依次0.016434、0.116206、0.018248、0.012485、0.036487。方向同为负，246315没有原BH支持，因此不称全部背景显著复现。六栏是按功能进行的展示，不是新基因集合；没有新评分、富集或统计检验。

## MHC-II结构与装配

HLA-DRB1与CD74在四RNA基线均负，均为4/4 γLE；TR_Tcm均负且在LE。但单基因支持不同：HLA-DRB1四RNA原gene q约0.04069、0.12114、0.000705、0.0000917，TR_Tcm为0.12619；CD74只有314596 RNA原gene q<0.05（1.61×10⁻⁶），其余原q均≥0.05。

HLA-DRB1负向患者为6/7、6/8、14/16、6/8，TR_Tcm 7/8；CD74为5/7、5/8、16/16、7/8，TR_Tcm 5/8。表达较低并非所有患者一致。HLA-DRB1/CD74主要提供结构/装配转录背景，CD74还涉及MIF受体语境；不能推出CD8的实际呈递能力降低。原41没有专门的MHC-II功能集合，不用交叉呈递集合充当MHC-II专属验证。

## MHC-I结构

HLA-A与B2M在四RNA基线均负；γLE分别4/4、2/4。两者TR_Tcm系数亦负，但均不在TR_Tcm γLE。HLA-A负向患者为5/7、8/8、15/16、7/8，TR_Tcm 6/8；B2M为6/7、7/8、16/16、7/8，TR_Tcm 5/8。两者仅314596 RNA基线原gene q<0.05，TR_Tcm原q分别0.46985、0.65266。HLA-A与B2M不与MHC-II合并为一个已证实的呈递缺陷，pan-HLA表面抗体也不能单独验证HLA-A转录变化。

## 加工与蛋白酶体

PSMB9四RNA基线均负且4/4 γLE，负向患者7/7、7/8、10/16、7/8，TR_Tcm 7/8；但五背景原gene q依次0.05963、0.41007、0.06524、0.20631、0.21564，均未小于0.05。PSME1四RNA模型系数均负，253903却仅3/7患者负向，患者Δ中位+0.06171；PSME2在314596 RNA系数+0.12316、患者Δ中位+0.21932，6/16负向。PSMB9为β1i催化亚基，PSME1/2为PA28调节亚基，不能混同其角色。

`REACTOME_ANTIGEN_PROCESSING_CROSS_PRESENTATION`四RNANES都负，原q依次0.02967、0.04367、0.08955、0.001654；TR_Tcm原q=0.49900。`KEGG_PROTEASOME`也均负，但只有253903、196943获原BH支持（q=0.02529、0.005314），246315、314596 RNA、TR_Tcm分别0.38839、0.69314、0.05693。成员与通路不同步，不能称跨所有背景的加工功能下降。

## 效应与细胞毒

GZMA在五基线背景均负，四RNA4/4 γLE、TR_Tcm 1/1 γLE，且各自原gene q<0.05。负向患者依次7/7、8/8、15/16、7/8、8/8；患者Δ中位依次−1.42866、−1.30988、−1.06347、−0.52581、−0.95523。原`CD8+.cytotoxic`与`CD8+.EM`五背景均负且获原BH支持，这是当前较一致的转录程序描述。

相近名称并非同一个程序：`Effector.memory`在246315为正且q=0.97195，TR_Tcm负但q=0.27436；其余三RNA负且原q<0.05。GZMA及重叠成员同时进入IFN/细胞毒集合，不能当作多条独立机制证据。表达和富集结果不是杀伤实验，不能称实际杀伤能力已降低。

## 活化与驻留

CD69四RNA基线3/4负、2/4 γLE；314596 RNA为正（logFC+0.08072，患者Δ中位+0.19243），196943仅4/8患者负向、Δ中位+0.00702。TR_Tcm负且在γLE，但五背景CD69原gene q均≥0.05。CD69兼活化和组织驻留含义，不作为单一活化判据。

`PID_TCR_PATHWAY`四RNA方向为负、正、负、正，原q依次0.32034、0.97195、0.36045、0.60397；TR_Tcm q=0.39205。AP1前两RNA为正、后两为负，仅314596 RNA原q=0.01314。NFAT在253903仅覆盖4成员，未检验；其余RNA均无原BH支持，TR_Tcm覆盖5成员、原q=0.04298。记忆程序同样不同步：`Central.memory`仅253903负且原q<0.05，246315/TR_Tcm为正；`CD8+.TRM`在246315和TR_Tcm基线未获支持。不能用这些证据写“整体低活化”。

## 应激及IFN交叉成员

MT2A四RNA3/4负、2/4 γLE；253903为正（logFC+0.23666，患者Δ中位+0.39131），246315、196943各只有4/8患者负向。其金属稳态/应激语境不等于特异活化。LY6E保留在完整配套表，标作IFN交叉/免疫调节，不塞入活化栏；四RNA基线均负、2/4 γLE，但五背景原gene q均未小于0.05。

## 深度结果单独解释

图2只展示已经完成的单D结果；RNA深度原41未运行，标NOT RUN，不从基线复制。四RNA已有六集合γ-full单D原q为0.023382、0.923860、0.543965、0.234913，仅253903仍获校正支持。RNA深度gene q未计算，标qNA，不能说它们“不显著”；已有系数和LE照录。

TR_Tcm原36可检验集合IFNγ深度q=0.030921，与六集合×两分支12计划项q=0.057976并列，不能择小。TR_Tcm深度`CD8+.cytotoxic`、`CD8+.EM`仍负且q=0.01993，而交叉呈递q=0.49277、蛋白酶体q=0.20669、TCR q=0.29115均未获支持。不存在深度条件患者Δ，图3仅展示原始患者配对层。基线的稳定描述不能推广为深度条件下四RNA细胞毒或加工通路的已验证复现。

## 已验证、待验证与计划

已验证限于上述既有RNA系数、原统计家族、LE、患者Δ及ADT名录可得性。共同5LE跨不同功能，IFN与加工/细胞毒的重叠成员不重复计为独立证据；没有证明IFNγ产生减少、刺激特异性、因果抑制或实际杀伤/呈递功能。待验证为这些实际功能及潜在解释。计划只保留后续轻量ADT描述的可行性评估；本轮没有导出新ADT表达、门控或检验，EF保持封存。

## 完整基线LE与患者方向表

'''+mdtable(compact)+'''

所有精确logFC/P/q、家族和来源见FUNCTION_GENES_ALL_EFFECTS_AND_LE.csv；程序NES/P/q/覆盖/LE见FUNCTION_PATHWAYS_ALL_BRANCHES.csv；完整224成员与全部41/六集合源表均随交付保留。本文数字仅显示时四舍五入。
'''
wr('reports/RESULTS_BY_FUNCTION.md',results)
adt='''# 两队列ADT抗体名录：只读前置盘点

本轮仅核对冻结名录、原导出配置/回执和既有CSV表头；不读取新的表达矩阵或RDS，不导出表达、不门控、不检验。GSE253902是另一个ADT队列，不能当作GSE253903的同细胞蛋白验证。

GSE314596原assay为279特征，9同型对照、270非同型抗原；“270”是本项目固定CLR分母。源对象原data使用279项CLR，既有项目描述使用270项CLR，不能混用。GSE253902为283特征，9同型对照、274非同型抗原，六患者名录的feature_id均与冻结283项一致。既有主尺度为274项CLR；原背景模型未得到六患者可用结果，不能称已有可靠背景校正。

|目标|GSE314596原feature|GSE253902原feature_symbol|可解释范围|
|---|---|---|---|
|HLA-DR|HLA-DR|HLA-DR_ADT|HLA-DR家族，非HLA-DRB1专一|
|pan-MHC-II|HLAII（reference id HLA_DR.DP.DQ）|HLA-DR_DP_DQ_ADT|DR/DP/DQ合并靶点，不独立验证DRB1|
|CD74|CD74.1|CD74_ADT|表面CD74靶点不等同胞内装配/呈递能力|
|pan-HLA-I|HLA-A.B.C|HLA-A_B_C_ADT（id HLA-ABC）|A/B/C合并读出，不拆成三个基因|
|HLA-A2|HLA-A2|HLA-A2_ADT|等位背景限制，非泛HLA-A|
|B2M|名录未见|Beta2-microglobulin_ADT|两队列面板覆盖不同，不能以缺项推断不表达|
|CD69|CD69.1|CD69_ADT|活化/驻留语境，不能单独界定功能|
|CD38|CD38.1|CD38_ADT|补充表面表型，不能替代功能测定|

加工/蛋白酶体PSMB9、PSME1、PSME2，效应颗粒GZMA，应激MT2A，以及IFN交叉LY6E均未在这两份冻结表面ADT名录中找到直接条目。尤其胞内加工分子和颗粒蛋白不能由pan-HLA或CD38替代。未在面板不等于生物学不表达。

## 已有导出与必要待核

- GSE314596原本地小表已含CD38 raw/CLR270（既有full-CD8/cluster6范围）；本轮重点HLA-DR、pan-HLA-I、CD74、CD69在核对的本地导出配置中未确认现成目标列。远端既有非RNA层存在的证据来自旧回执，本轮未连接核实远端当前文件。CD38旧范围不等于已形成TR_Tcm同一比较端点。
- GSE253902旧cell_RNA_ADT_evidence表头确认CD69 raw/CLR/model列；model列存在不代表背景模型成功。旧范围为冻结代理/竞争参照任务，不是当前四队列AB−CU。HLA-DR、pan-HLA-I、B2M、CD74、CD38未在已核对的目标导出清单/表头中确认，后续如需轻量描述须先冻结同一背景、患者键与尺度，再另行授权导出。
- 上述“未确认现成列”只针对已核对的名录、配置和表头，不断言整个项目绝无其他缓存。完整source与导出状态逐项见ADT_FUNCTION_TARGET_AVAILABILITY.csv。
- 抗体clone/货号未在所读冻结名录中提供，统一NOT_RECORDED_IN_FROZEN_CATALOGUES，不从名字或barcode猜克隆。后续需要克隆特异性时再查原实验抗体表；本轮不以未经核实克隆做功能推断。
- IgG_Fc/IGHG1等是生物学靶抗原，不自动当作同型对照。9同型对照逐项单列，不能充当未染色/FMO或绝对阴性；本轮未发现可直接据此设置新阳性阈值的授权或测量证据。

**简短可用清单：** 两队列均有HLA-DR、pan-HLA-I、CD74、CD69、CD38的面板条目；B2M只在253902名录找到。最接近已有本地目标列的是314596 CD38与253902 CD69，仍需审阅原比较范围；其余先做导出可行性核对。本轮止于名录，不推进表达或分组分析。
'''
wr('reports/ADT_CATALOGUE_REVIEW.md',adt)
methods='''# 方法、图注与复用变更

本轮仅从HUMAN_CD8_IFN_FUNCTION_INVENTORY_01_v1读取冻结CSV，复用ifn_function_inventory01.py所建立的字段/方向/家族和既有患者摘要。新ifn_function_figures01.py只作精确键连接、排版、渲染、名录匹配；report脚本只写既有结果叙事。没有运行edgeR、fgsea或作者仓库代码，没有新归一化、聚合评分、p/q、模型、门控。父任务文献交接沿用原文献边界报告，本轮不重新验证论文，也不声称运行作者代码。

## 图1 基线六分栏

五行按GSE253903 RNA、GSE246315 RNA、GSE314596 RNA、GSE196943 RNA、GSE314596 TR_Tcm固定排序。上排为10个功能展示基因的原RNA logFC（AB−CU），六栏依次MHC-II结构/装配、MHC-I结构、加工/蛋白酶体、效应/细胞毒、活化/驻留、应激/金属稳态。六栏不是新集合。LY6E在配套表中单标IFN交叉，不归入活化栏。

蓝负橙正，gene logFC范围−2至2；数字通常显示两位，非零绝对值小于0.005时显示四位以保留方向，精确值保存在CSV。*仅表示该原gene家族q<0.05，不重新校正。L只表示该分支既有IFNγ LE；无L不等于无表达或不显著。gene下方LE频数分母依次为四RNA与TR_Tcm，分母要求成员在完整排序且程序已检验；不是独立重复数相加。下排原41通路NES使用独立−2.5至2.5色标；*取各分支原41家族q，n为实际覆盖。缺少专门MHC-II/MHC-I结构或金属应激集合的栏留说明，不用不相干集合填充。对应集合映射完整保留在DISPLAY_MAPPING.csv。

## 图2 已完成深度结果

与图1相同布局和效应色标，展示既有单D结果。四RNA原gene q未计算，标qNA；其IFNγ LE来自已完成六集合γ-full。RNA原41没有深度运行，灰格NOT RUN，不当成0或不显著。TR_Tcm沿用既有原41与780基因家族。模型前后不是独立样本，不能从支持变化直接推出深度因果或精度变化。无深度条件患者Δ。

## 图3 患者Δ

每点为一个原背景内患者对；同一基因、同一背景的点只做确定性纵向错位以免遮挡，x值不改变。横线为既有Q1–Q3、竖线为既有中位数，不是CI，不重新估计。行末为原摘要负向/有值患者数。尺度是edgeR TMM log2CPM（prior.count=2）同患者AB−CU；不是模型logFC、单细胞CLR或条件残差。所有10展示基因×47背景患者位置共470点；TR_Tcm与314596 RNA同队列，不能把47解释为独立供体。只展示原始配对层，没有深度患者图。

## 图4 IFNγ原校正家族

原41与既有六集合分列；每格显示原NES/q/BH n，完整P、coverage和LE留表。四RNA原41基线BH n=36/38/37/39，TR_Tcm原41 n=36；RNA六集合各分支计划BH n=6含NA，TR_Tcm六集合跨两分支计划BH n=12含NA。TR_Tcm深度原36家族q=0.030921与12计划项q=0.057976并列，不择小；原运行NES/P的细小差异也原样保留。

## 完整数据、来源和检查

SOURCE_前缀表是前一交付相应文件的字节副本：2240成员位置、470程序记录（含164条RNA深度原41 NOT_RUN）、完整患者Δ与摘要、LE可评状态/分母及背景。功能表仅按预定排版清单连接，所有方向、缺失、原P/q和来源保留。另附原冻结抗体名录及六患者面板身份比对，GSE314596279=270非同型+9同型，GSE253902283=274非同型+9同型。没有读取新的原RDS/counts，没有网络或第三方上传。

使用既有本地Python/pandas/numpy/Matplotlib，准确版本与字体SHA在ENVIRONMENT_PREFLIGHT.json；正式读取前以不含研究数据的合成图验证PNG/PDF和中文。任务单进程单writer，小表绘图无并行计算收益。未安装包，未更改模型/思考深度/快速模式。初版标题重叠仅调整布局，失败图与修复说明保存在logs；没有改数值。

来源SHA、图中精确值/星号/LE/缺失语义检查及PNG/PDF目视结果分别见receipts。未将患者离散度当估计不确定性，现成结果缺少SE/CI，故未绘制置信区间。图文不可证明IFNγ产生减少、刺激特异性或因果抑制。
'''
wr('reports/METHODS_AND_FIGURE_LEGENDS.md',methods)
wr('README.md','''# 六功能栏图文与ADT只读名录

从INDEX.html阅读四张图、分功能正文与ADT清单。figures含PNG/PDF，tables含完整源表副本和精确显示表，reports含中文正文与方法图注。新增脚本位于项目scripts/，code为同字节归档副本。

复现逻辑：ifn_function_figures01.py（环境合成预检、只读表连接与渲染、只读ADT名录）→ ifn_function_figures01_report.py（正文/INDEX）→ final QA。封存后应在新版本目录复现，不覆盖此交付。没有新科学推断计算或ADT导出。前一交付与科学源保持原字节，行政状态更新另存前后快照。
''')
wr('reports/EXECUTION_SCOPE.md','''# 本轮授权与停止条件

父任务01a13b36-3754-73b6-b882-20222f22e03c传达用户已批准第三步盘点草案三项落地：六分栏主结果图及完整表；分功能中文结果正文；GSE314596原270非同型ADT与GSE253902冻结ADT名录只读核查。六栏不是新统计集合，基线/已有depth分开，原q家族保留，无depth患者Δ不补造。

不新增统计检验、不拆微型集合、不追加深度模型；不新导出表达、不门控；不更改模型/思考深度/快速模式。EF封存。输入身份、方向、表达层、原q范围冲突时暂停对应项，不静默改源。普通渲染/编码问题修复并验证后继续。所有原数据与既有冻结结果只读。
''')
reuse=pd.DataFrame([
dict(source='scripts/ifn_function_inventory01.py and frozen inventory CSV',reuse='existing keys, direction, original P/q scopes, LE observability, saved patient summaries',changes='new display joins and functional layout only',new_scientific_method='NONE'),
dict(source='scripts/ifn_function_inventory01_report.py; prior LITERATURE_AND_INTERPRETATION.md',reuse='evidence boundaries and existing source-backed interpretations',changes='six-function narrative and visual captions',new_scientific_method='NONE'),
dict(source='frozen ADT catalogues, prior configurations and export header',reuse='literal names, isotype flags, recorded layers',changes='explicit target alias availability table; no matrix read/export',new_scientific_method='NONE')])
reuse.to_csv(W/'tables/METHOD_REUSE_AND_CHANGES.csv',index=False,encoding='utf-8-sig')
# Keep original literature as an unchanged supporting source.
lit=S/'reports/LITERATURE_AND_INTERPRETATION.md';shutil.copyfile(lit,W/'reports/LITERATURE_CONTEXT_FROM_PRIOR.md')
manifest=read('SOURCE_MANIFEST.csv');row={'path':lit.relative_to(R).as_posix(),'bytes':lit.stat().st_size,'sha256':hashlib.sha256(lit.read_bytes()).hexdigest()}
manifest=pd.concat([manifest[manifest.path!=row['path']],pd.DataFrame([row])],ignore_index=True);manifest.to_csv(W/'tables/SOURCE_MANIFEST.csv',index=False,encoding='utf-8-sig')
def prose_html(t):
 # Small local read-only document renderer; static export requested, no web app.
 try:
  import markdown
  return markdown.markdown(t,extensions=['tables'])
 except ImportError:
  def inline(x):
   x=html.escape(x)
   x=re.sub(r'\*\*(.+?)\*\*',r'<strong>\1</strong>',x)
   return re.sub(r'`([^`]+)`',r'<code>\1</code>',x)
  chunks=[];lines=t.splitlines();i=0
  while i<len(lines):
   line=lines[i].strip()
   if not line:i+=1;continue
   if line.startswith('|'):
    group=[]
    while i<len(lines) and lines[i].strip().startswith('|'):
     group.append([c.strip() for c in lines[i].strip().strip('|').split('|')]);i+=1
    chunks.append('<table><thead><tr>'+''.join('<th>'+inline(c)+'</th>' for c in group[0])+'</tr></thead><tbody>')
    for row in group[2:]:chunks.append('<tr>'+''.join('<td>'+inline(c)+'</td>' for c in row)+'</tr>')
    chunks.append('</tbody></table>');continue
   if line.startswith('#'):
    n=min(6,len(line)-len(line.lstrip('#')));chunks.append(f'<h{n}>'+inline(line[n:].strip())+f'</h{n}>')
   elif line.startswith('- '):chunks.append('<p>• '+inline(line[2:])+'</p>')
   else:chunks.append('<p>'+inline(line)+'</p>')
   i+=1
  return '\n'.join(chunks)
figs=[('01_BASELINE_SIX_FUNCTIONS','基线：六功能栏'),('02_DEPTH_SIX_FUNCTIONS','深度：已有结果与NOT RUN'),('03_PATIENT_DELTA_SIX_FUNCTIONS','患者：原TMM log2CPM配对Δ'),('04_IFNG_FAMILY_CONTEXT','IFNγ：原校正家族并列')]
parts=['<!doctype html><html lang="zh-CN"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>IFN六功能栏结果与ADT名录</title><style>body{margin:0;background:#f7f8fa;color:#20313b;font:17px/1.7 "Microsoft YaHei",sans-serif}main{max-width:1500px;margin:auto;padding:30px}section{background:white;margin:28px 0;padding:28px}h1{font-size:32px}h2{border-bottom:1px solid #d9e0e5;padding-bottom:8px}a{color:#22668c}nav{display:flex;gap:18px;flex-wrap:wrap}img{width:100%;height:auto}table{border-collapse:collapse;font-size:14px;display:block;overflow-x:auto}td,th{padding:8px;border:1px solid #d9e0e5;white-space:nowrap}.prose{white-space:pre-wrap;font:inherit}.note{background:#eef3f6;padding:16px}@media(max-width:700px){main,section{padding:14px}h1{font-size:24px}}</style></head><body><main><h1>低IFN响应伴随哪些转录特征</h1><p>六功能栏图文与ADT只读名录 · v1 · 2026-10-19</p><p class="note">基线低IFN方向与较低效应/细胞毒程序相伴；MHC、加工与活化成员存在异质性。四RNA队列加同队列TR_Tcm补充背景，不能作为五个独立队列。无新增模型、检验或表达导出。</p><nav><a href="#figures">图件</a><a href="#results">分功能正文</a><a href="#adt">ADT清单</a><a href="#files">完整文件</a></nav><div id="figures">']
for n,title in figs:parts.append(f'<section><h2>{title}</h2><p><a href="figures/{n}.png">原尺寸PNG</a> · <a href="figures/{n}.pdf">矢量PDF</a></p><a href="figures/{n}.png"><img src="figures/{n}.png" alt="{title}；基线与深度分开，精确值见CSV"></a></section>')
parts+=['</div><section id="results">'+prose_html(results)+'</section>','<section id="adt">'+prose_html(adt)+'</section>','<section id="files"><h2>完整交付</h2><ul>']
for folder in ['reports','tables']:
 for p in sorted((W/folder).iterdir()):
  if p.is_file():parts.append(f'<li><a href="{folder}/{p.name}">{p.name}</a></li>')
parts+=['</ul><p>方法、图注、来源与哈希均随交付。当前功能/因果仍待验证；不自动启动ADT导出或新分析。</p></section></main></body></html>']
wr('INDEX.html',''.join(parts));shutil.copyfile(Path(__file__),W/'code'/Path(__file__).name)
print('REPORT_COMPLETE')

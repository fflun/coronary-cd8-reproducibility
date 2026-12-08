"""Write completed descriptive deliverables from validated tables, without analysis."""
from pathlib import Path
import json,html,shutil,hashlib,datetime,re
import pandas as pd
R=Path(__file__).resolve().parents[1];W=R/'results/HUMAN_CD8_FIVE_ADT_DESCRIPTIVE_01_v1'
def rd(n):return pd.read_csv(W/'tables'/n)
def md(n,s):(W/n).write_text(s,encoding='utf-8')
def put(n,x):md(n,json.dumps(x,ensure_ascii=False,indent=2))
def fmt(x):return 'NA' if pd.isna(x) else f'{float(x):.6f}'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def csv(d,n):d.to_csv(W/'tables'/n,index=False,encoding='utf-8-sig',na_rep='NA')
def table(headers,rows):return '| '+' | '.join(headers)+' |\n|'+'|'.join(['---']*len(headers))+'|\n'+''.join('| '+' | '.join(map(str,r))+' |\n' for r in rows)
agg=rd('FIVE_ADT_BACKGROUND_DESCRIPTION.csv');pairs=rd('FIVE_ADT_PATIENT_PAIRED_DELTAS.csv')
rn=rd('RNA_EXISTING_MATCHED_EFFECTS.csv');rp=rd('RNA_EXISTING_MATCHED_PATIENT_DELTAS.csv')
qa=json.loads((W/'receipts/FINAL_QA.json').read_text());assert qa['status']=='PASS'
fields=['HLA-DR','HLA-A.B.C','CD74.1','CD38.1','CD69.1'];bgs=['RNA_P16','PROTEIN_TR_TCM']
ordered=pd.concat([agg[(agg.background==bg)&(agg.ADT_feature==f)] for bg in bgs for f in fields])
rows=[]
for t in ordered.itertuples():
 rows.append([t.background,t.ADT_feature,int(t.valid_pairs),fmt(t.CLR270_patient_delta_median),f'[{fmt(t.CLR270_patient_delta_q25)}, {fmt(t.CLR270_patient_delta_q75)}]',f'{t.CLR270_negative_pairs}/{t.CLR270_positive_pairs}/{t.CLR270_exact_zero_pairs}',fmt(t.raw_count_patient_delta_median)])
main_table=table(['背景','蛋白','有效配对','CLR Δ中位数','患者Δ的IQR','负/正/精确零','raw Δ中位数'],rows)
comparison=rn.merge(agg,on=['background','ADT_feature'],how='left',validate='many_to_one')
comparison['ADT_scale']='patient median(raw/CLR270), then AB-CU; no new test'
comparison['RNA_scale']='existing paired edgeR logFC; existing gene-family P/q'
csv(comparison,'RNA_ADT_DESCRIPTIVE_COMPARISON.csv')
patient=rp.merge(pairs[['background','ADT_feature','patient_unit','raw_count_delta_AB_minus_CU','CLR270_delta_AB_minus_CU','valid_pair']],on=['background','ADT_feature','patient_unit'],how='left',validate='many_to_one')
assert len(comparison)==14 and len(patient)==168 and patient.valid_pair.all()
csv(patient,'RNA_ADT_PATIENT_CORRESPONDENCE.csv')
rna_rows=[]
for t in rn.itertuples():rna_rows.append([t.background,t.ADT_feature,t.RNA_feature,fmt(t.existing_logFC),'NA' if pd.isna(t.existing_q) else f'{t.existing_q:.6g}',int(t.existing_BH_n),t.status])
rna_table=table(['背景','ADT字段','RNA基因','原logFC','原q','原BH n','状态'],rna_rows)
intro='''# GSE314596 五蛋白描述性结果

**EXECUTION COMPLETE / QC PASS / AWAITING REVIEW**。研究数据和图表已经完成；此前DNS阻断记录作为历史保留。通过正式批准的沙箱外执行，DNS及SSH恢复成功，无需修改用户网络配置。没有新门控、统计检验、RNA模型、评分或队列。

结果不支持“五个表面蛋白一致降低”。CD69在两个背景的患者差值中位数均为负；HLA-DR以零中位数为主，提供的信息有限；pan-HLA-I和CD74不呈一致下降。所有方向均为描述，未计算新的P或q。

RNA P16为16患者、AB903/CU399；蛋白TR_Tcm为8患者、AB98/CU345。二者属于同一GSE314596，48细胞重合，不能作为独立外验。1745条背景成员记录对应1697唯一细胞。A/B仍由冻结RNA标签定义；TR_Tcm沿用原蛋白背景，未新增cluster6过滤。
'''
interpretation='''
## 五蛋白分别回答什么

- **HLA-DR：** RNA P16全部16个患者的两组中位数均为0，Δ也全部为0；TR_Tcm为7零/1正，没有负差值。这里的0来自实际原始计数/CLR中位数，不是缺失填0；不能据此认为所有细胞均不表达，也不能将零差值等同生物学等效。表面HLA-DR没有提供支持RNA HLA-DRB1下降的有区分度证据，且二者不是一对一测量。
- **pan-HLA-I（HLA-A.B.C）：** CLR Δ中位数RNA P16为+0.030034（6负/10正），TR_Tcm为+0.057682（4负/4正）。未见一致表面降低。HLA-A、HLA-B、HLA-C现成RNA效应分别保留，不合并为单一基因，不把泛抗体与每个转录本强行等同。
- **CD74.1：** RNA P16为4负/0正/12零，CLR Δ中位数0；TR_Tcm为0负/4正/4零，中位数+0.011638。两个背景不呈同向下降，且raw Δ中位数均为0。表面CD74不能替代总胞内CD74、抗原加工或功能性呈递测定。
- **CD38.1：** RNA P16为6负/3正/7零，中位数0；TR_Tcm为5负/1正/2零，中位数−0.225260。两个背景的描述不同。匹配范围的现成RNA输出均没有CD38，明确保留NA，不补算，也不解释成“不表达”。
- **CD69.1：** RNA P16为11负/5正，中位数−0.155677；TR_Tcm为6负/2正，中位数−0.281088。raw Δ中位数分别为−2.25和−12，与CLR中位数同为负。只能称这两个冻结背景下表面CD69的描述性差异，不能据此推断IFNγ产生、刺激反应或因果抑制。

raw和CLR可能在小信号处呈不同差值：CLR对每个细胞使用其冻结270蛋白分母；“相同raw中位数”不必对应“相同CLR中位数”。原始计数、患者组内IQR及逐患者差值均完整保留，没有为统一方向改归一化或阈值。
'''
limits='''
## 证据等级与后续边界

**已验证：** 1697细胞×5蛋白完整导出；240个患者×组别×蛋白描述、120个有效配对和10个背景汇总；五套PNG/PDF。原ADT SHA前后一致，270分母最大绝对差3.90798504668055e-14。既有RNA范围逐细胞/患者/arm匹配；12条原效应和144个原患者delta，CD38缺失明确标记。236个受保护旧文件与18个读取来源SHA不变。

**待验证：** 实际抗原呈递/杀伤功能、刺激后IFN响应、IFNγ分泌、因果机制及真正独立样本复现。本次表面蛋白结果不能补足这些证据，RNA与ADT尺度也不直接可比。

**计划：** 等待统筹审阅；本任务不自动启动补测、刺激实验、新模型、门控、检验、功能评分或新队列。此前“CD74 2024”未明确书目信息没有被伪造引用；本报告仅依据本地测量和已授权解释边界，不影响完成本次描述交付。
'''
md('reports/ONE_PAGE.md',intro+'\n患者Δ = 每位患者AB细胞中位数 − CU细胞中位数；下表统计单位为患者，IQR采用原type7/linear方法。\n\n'+main_table+'\n五蛋白方向不整齐，重点保留零中位数和跨背景不一致。详细RNA对应及解释见RESULTS.md；原始数值见tables/。\n\n'+limits)
md('reports/RESULTS.md',intro+'\n## 患者描述汇总\n\n'+main_table+interpretation+'\n## 只对照范围匹配的既有RNA\n\n'+rna_table+'''
原P/q来自对应既有基因检验家族：RNA P16为1159个非定义基因，TR_Tcm为780个非定义基因；本次没有重算BH，也没有与通路q混合。RNA患者delta沿用原TMM log2CPM、prior.count=2的AB−CU值。ADT为组内细胞中位数的差，不能以数值大小直接比较跨模态效应。

RNA P16的HLA-DRB1/HLA-A/B/C/CD74原效应为负；TR_Tcm同几项方向为负但原单基因q均未达到0.05。当前表面蛋白结果并未整体复现这些RNA方向。CD69的RNA P16原效应小幅为正、q=0.671800；TR_Tcm原效应为负、q=0.426578，均不能用单基因显著性来支撑本次ADT描述。完整数值和原P保留在RNA_ADT_DESCRIPTIVE_COMPARISON.csv；每位患者对应在RNA_ADT_PATIENT_CORRESPONDENCE.csv。
'''+limits)
md('reports/METHODS.md','''# 方法、复用及完整性

范围只包含GSE314596两个已冻结背景，固定RNA标签、患者和细胞，不重建A/B，不新增cluster6过滤或蛋白门控。五字段为HLA-DR、HLA-A.B.C、CD74.1、CD38.1、CD69.1。输入名单与旧CD95任务逐字节一致，原对象只读；1697细胞共享一次对象加载，五蛋白向量化提取。

导出复用本项目`state_depth01_fas_export.R`，仅由FAS.1单字段改为固定五字段长表，保留源SHA、细胞/样本/患者/arm、279行及9同型/270非同型检查。CLR仍为`log1p(raw / exp(mean(log1p(raw270))))`，其中分母使用每个细胞全部270非同型蛋白；不是五字段分母，也不是279字段分母。与冻结分母逐细胞比较。源SHA：1321f6d43947d21f5fffbaac81eaff377945d788c527de2a9edee1f03ea7c3af；导出SHA：57d70d3a9d72fec3bc744df02455f5bae4b0ff5b57dacd5ad0728f01fd3d2f73。

描述代码复用旧`state_depth01_finalize.py`患者组别中位数/IQR、患者内AB−CU及背景汇总逻辑，增加蛋白分组维度。所有蛋白都保留全部16或8个计划患者；缺失会使该配对无效并明确保留，当前120配对全部有效。raw和CLR分别保存组内q25/median/q75、患者Δ、患者Δ的q25/median/q75及负/正/精确零人数。符号统计使用严格<0、>0、==0，不设新阈值。没有检验、置信区间或新的P/q。

每个蛋白一张四面板图：上排RNA P16、下排TR_Tcm；左边为患者配对组内中位数，右边为患者Δ。IQR保存在表格中，不是图中的误差条。每个蛋白两个背景使用相同纵轴和差值横轴范围；不同蛋白不强制同尺度。患者单位、来源和脚本版本关联见图注及DESCRIPTION_COMPLETE.json。PNG160 dpi、PDF矢量；已逐张查看全部5PNG和5PDF的实际渲染。

RNA仅选择已有对应范围表格，没有读取RNA counts或RDS，没有新归一化、拟合、检验或BH。HLA-DR/DRB1、pan-HLA-I/HLA-A/B/C及表面CD74/RNA的解释边界保留；A/B是RNA定义，蛋白背景也不能改变标签来源。

环境：远端R4.5.3、Matrix1.7.4、jsonlite2.0.0、digest0.6.39，加载路径见ENVIRONMENT_PREFLIGHT.json；本地Python3.12.10、pandas3.0.5、numpy2.5.2、matplotlib3.11.1、PyMuPDF1.28.2。未安装或升级包。远端worker1、OMP/BLAS/MKL线程1，计划内存8GiB；实际峰值RSS未采集，未把预算当作实测。单对象共享加载有顺序依赖，不重复多进程加载。

独立合成预检不读取真实研究对象。一次稀疏矩阵下标测试失败后，将`y[x==0]`改为`y[as.matrix(x)==0]`，保留失败快照并通过预检；未改导出公式。最终RNA数值核验一次严格浮点相等失败，差4.14e-25，改为CSV数值往返容差rel1e-14/abs1e-300；原源SHA核查不变，不改变科学阈值。全部2595项数值/来源/历史快照/PDF标签检查通过。

本次方法代码来源是本项目已验证CD95实现，不声称新调用论文作者代码。代码最小差异见EXPORT_MINIMAL_CHANGES.patch与METHOD_REUSE_AND_CHANGES.csv。旧文件完整保留；原局部交付58文件精确快照保存在history/PARTIAL_BLOCKED_20261019。
''')
md('reports/CONNECTION_RESOLUTION.md','''# 执行环境问题已通过正式批准流程解除

默认exec_command位于本机Windows项目目录，但会话声明workspace-write沙箱、网络受限和auto_review。此前默认上下文中目标biotrainee.cn及公开对照www.microsoft.com各一次系统解析均11001；CIM只读查询受限。SSH参数与旧成功运行一致，hostname/端口分离正确。

用户要求继续检查，并允许受支持的正式批准流程。2026-10-19 23:51:04 UTC，require_escalated的单次系统DNS解析成功；23:51:28 UTC，相同域名、端口和SSH安全选项的只读状态请求成功（exit0），确认远端任务目录不存在。之后在同一正式批准方式下完成暂存、独立预检、唯一一次正式导出和结果收取，各连接均一次成功，没有绕过权限拒绝。

证据支持此前受限执行上下文是关键阻碍；不能将默认沙箱的11001解释成服务器故障或要求用户修改DNS。本次没有修改DNS、代理、hosts、VPN、防火墙、证书或凭据，没有使用日志中的IP或猜测IP代替域名。系统解析地址仅记录，未用于覆盖连接目标。此前成功日志未记录当时的sandbox参数，因此不推断当时的权限模式。

原三次失败、只读诊断和STOP文件均作为历史保留；它们不代表当前仍阻断。新的恢复授权、批准DNS结果、SSH逐次原始日志、远端预检及COMPLETE回执均在独立文件。没有自动审核拒绝；正式批准命令实际执行成功。当前任务无连接阻碍。
''')
md('reports/EXECUTION_STATUS.md','''# 执行完成

EXECUTION COMPLETE / QC PASS / AWAITING REVIEW。

网络障碍经正式批准的沙箱外DNS/SSH预检解除；确认无重复任务后完成独立环境预检、一次五蛋白导出和本地描述。源SHA、固定270分母、1697细胞身份均通过。2595项QA与5PNG/5PDF实际图像检查PASS。没有新增DE/GSEA、蛋白检验、门控、评分或队列。

旧阻断状态及58文件原始局部交付见history/PARTIAL_BLOCKED_20261019，不删除或误报旧证据未改变。现行结果见ONE_PAGE.md、RESULTS.md；详细连接证据见CONNECTION_RESOLUTION.md。独立功能和因果问题仍待验证，不自动启动下一阶段。
''')
reuse=rd('METHOD_REUSE_AND_CHANGES.csv')
reuse['execution']=['COMPLETE: one fixed five-protein export','COMPLETE: synthetic preflight and real description','COMPLETE: five real PNG/PDF; actual visual QA','COMPLETE: same 12 effects/144 patient values; no new RNA analysis','COMPLETE: supported escalation; no target/settings changes']
csv(reuse,'METHOD_REUSE_AND_CHANGES.csv')
md('README.md','''# HUMAN-CD8-FIVE-ADT-DESCRIPTIVE-01

EXECUTION COMPLETE / QC PASS / AWAITING REVIEW。

[一页结果](reports/ONE_PAGE.md) · [完整解释](reports/RESULTS.md) · [方法](reports/METHODS.md) · [联网问题解决证据](reports/CONNECTION_RESOLUTION.md)。打开INDEX.html查看五图与表格入口。

五蛋白8485条测量、240组别描述、120患者配对、10背景汇总；5PNG+5PDF。RNA仅复用12原效应/144原delta，CD38缺失明确NA。2595项QA通过，236旧文件SHA不变。

脚本从项目根目录的scripts/运行，code/为交付快照。five_adt01_export.R负责既有对象只读五字段导出；five_adt01_describe.py负责合成/真实描述；five_adt01_local_rna.py只选择现成RNA；five_adt01_qa.py做最小算术与溯源核验；report/finalize生成文档与封存。已完成远端运行，不要重新启动导出。复现应使用已导出的CSV和独立输出目录，保留当前证据。

此前STOP和PARTIAL文件仅为历史事件。原58文件局部交付已逐字节保存于history/PARTIAL_BLOCKED_20261019；现行完整清单为DELIVERY_MANIFEST.json。行政状态更新与科学输入分开记录。
''')
# Self-contained local landing page; all relative targets checked below.
links=[('一页结果','reports/ONE_PAGE.md'),('逐蛋白解释与既有RNA','reports/RESULTS.md'),('方法和软件版本','reports/METHODS.md'),('联网问题已解决','reports/CONNECTION_RESOLUTION.md'),('10项背景汇总','tables/FIVE_ADT_BACKGROUND_DESCRIPTION.csv'),('120个患者配对','tables/FIVE_ADT_PATIENT_PAIRED_DELTAS.csv'),('240个组内描述','tables/FIVE_ADT_PATIENT_ARM_DESCRIPTION.csv'),('RNA/ADT范围对应','tables/RNA_ADT_DESCRIPTIVE_COMPARISON.csv'),('逐患者跨模态对应','tables/RNA_ADT_PATIENT_CORRESPONDENCE.csv'),('QA回执','receipts/FINAL_QA.json')]
cards=''
for i,f in enumerate(fields,1):
 stem=f'{i:02d}_{f}';cards+=f'<article><h2>{html.escape(f)}</h2><a href="figures/{stem}.pdf">矢量PDF</a> · <a href="figures/{stem}.png">PNG</a><img src="figures/{stem}.png" alt="{html.escape(f)} 两背景患者配对和差值"></article>'
simple=ordered[['background','ADT_feature','valid_pairs','CLR270_patient_delta_median','CLR270_negative_pairs','CLR270_positive_pairs','CLR270_exact_zero_pairs']].copy()
simple.columns=['背景','蛋白','有效配对','患者Δ中位数','负','正','精确零']
page='''<!doctype html><html lang="zh"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>GSE314596 五蛋白描述结果</title><style>body{max-width:1120px;margin:40px auto;padding:0 24px;font:16px/1.75 system-ui,sans-serif;color:#203040;background:#f7f9fc}h1{font-size:30px}h2{font-size:23px}.note{background:#e8f4ed;border-left:5px solid #3c8060;padding:16px}article{background:white;padding:24px;margin:28px 0;border:1px solid #dce2e8;border-radius:12px}img{width:100%;height:auto}table{border-collapse:collapse;width:100%;font-size:14px;background:white}td,th{padding:8px;border-bottom:1px solid #dce2e8;text-align:left}nav{display:flex;gap:14px;flex-wrap:wrap;margin:20px 0}a{color:#175c91}.scroll{overflow:auto}</style><h1>GSE314596｜五蛋白患者配对描述</h1><p class="note">执行完成 · 2595项核验PASS · 五套PNG/PDF已检查。原网络阻碍已通过正式批准流程解除。</p><p>不是五蛋白一致下降：CD69两背景的患者Δ中位数为负；HLA-DR多数中位数为零，信息有限；pan-HLA-I和CD74没有一致降低。没有新的P/q或功能因果结论。</p><p>RNA P16：16患者，AB903/CU399；TR_Tcm：8患者，AB98/CU345。1697唯一细胞，48细胞跨背景重合；同一队列，不是独立外验。</p><nav>'''+''.join(f'<a href="{p}">{t}</a>' for t,p in links)+'</nav><h2>患者差值总览</h2><p>Δ = median(AB) − median(CU)，尺度为固定270蛋白分母CLR。IQR与raw计数见完整CSV。精确零按实际数值计，不是缺失填零。</p><div class="scroll">'+simple.to_html(index=False,border=0,float_format=lambda x:f'{x:.6f}')+'</div>'+cards+'<p>图左：组内患者中位数；图右：每位患者差值。IQR保存在表格中。来源GSE314596冻结名单和只读ADT导出；方法v1，Python3.12.10/pandas3.0.5/matplotlib3.11.1。原A/B标签不变；未新增门控、检验、模型、评分或队列。</p></html>'
md('INDEX.html',page)
targets=re.findall(r'(?:href|src)="([^"]+)"',page)
assert all((W/t).is_file() for t in targets)
put('receipts/REPORT_LINK_QA.json',dict(status='PASS',targets=len(targets),broken=0,browser_visual_QA=False,PNG_PDF_actual_visual_QA=True))
for n in ['five_adt01_report.py','five_adt01_recovery02.py','five_adt01_preflight.R','five_adt01_describe.py','five_adt01_qa.py']:shutil.copyfile(R/'scripts'/n,W/'code'/n)
print(json.dumps(dict(status='REPORTS_COMPLETE',report_links=len(targets),cross_modal_rows=len(comparison),patient_correspondences=len(patient))))

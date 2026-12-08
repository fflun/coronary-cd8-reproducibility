from pathlib import Path
import json,csv,hashlib,shutil,datetime,html
ROOT=Path(__file__).resolve().parents[1];W=ROOT/'results/HUMAN_CD8_IFN_FOLLOWUP_01_v1'
def read(p):
 with p.open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def put(p,x):p.write_text(json.dumps(x,ensure_ascii=False,indent=2),encoding='utf-8')
s=json.loads((W/'receipts/summary.json').read_text('utf-8'));q=json.loads((W/'receipts/arithmetic_QC.json').read_text('utf-8'))
rows=read(W/'sensitivity/sensitivity_all_planned.csv')
table='| 集合（覆盖/定义） | 主门 NES / P / 新q | 深度分支 NES / P / 新q |\n|---|---|---|\n'
labels=['IFNγ','IFNα','γ/α共享','γ非共享','α非共享','γ去Cai细胞毒重叠']
def fmt(r):return 'NA（覆盖<5）' if r['NES']=='NA' else f"{float(r['NES']):.3f} / {float(r['pval']):.5f} / {float(r['q_BH_sensitivity']):.5f}"
for a,b,l in zip(rows[:6],rows[6:],labels):table+=f"| {l}（{a['covered_n']}/{a['defined_n']}） | {fmt(a)} | {fmt(b)} |\n"
pttable='| 原主门leading-edge成员 | 原值delta<0患者 / 8 |\n|---|---|\n'+''.join(f"| {r['gene']} | {r['n_delta_negative']}/8 |\n" for r in s['main_le_patients'])
report=f'''# HUMAN-CD8-IFN-FOLLOWUP-01 · 正式执行结果

状态：**具备条件的模块1/2已完成；全背景导出触及方案停点；模块3保持HOLD。** 本次结果以用户“启动任务”（Sentinel_b95f03d1225881918b84275fe24089b3）及批准的 PLAN_REVIEW.md/README.md 为依据，冻结科学输入未变。

## 主要结论

新增拆解支持“多数IFN相关成员的效应方向仍较低”，但**没有取得新的12项敏感性家族BH q<0.05证据**。不能据此认定共享IFN反应占主导，也不能认定存在独立、配体特异的IFNγ机制。去除既有Cai细胞毒签名重叠后方向仍负，仅说明该特定重叠不足以把负方向完全消去；不等于剔除全部活化/细胞毒影响。

原主蛋白门IFNγ结果 q=0.036487、深度分支q=0.030921仍按各自原41家族保留。本轮是另一个预设敏感性家族，不覆盖原结果，也不从不同家族中挑选较小q作为最终证据。主HLA-DRB1原全基因q≈0.126、深度q≈0.675仍不能作独立单基因阳性证据。

## 新增12项敏感性（全部列出）

主门CCR7+CD45RA−CD45RO+，无cluster6筛选；8配对患者，AB98/非AB345。冻结RNA定义A/B不变。两条现成全780基因logFC排序；六集合成员在看新增P值前固定；BH n=12包含两条不可检验项，实际检验10条。

{table}

IFNα非共享只有3/24个成员可评，两个分支均保留NA，未降低minSize=5。IFNα全集合与共享集合亦未获新家族支持；不同集合NES的差别不是集合间差异的正式检验。

固定seed25390341、nperm10000、minSize5/maxSize500、scoreType=std、gseaParam1、SerialParam。Cai函数沿用整函数，仅一行显式参数适配；本轮仅改变输出目录保护路径。原41调用与六集合调用的置换零分布会因最大集合大小变化而不同：已检查fgsea源码 `K <- max(pathwaysSizes)` 和 `sample.int(length(universe), K)`。因此原/新gamma NES与P有小幅差别，非改参反复挑选；独立复算ES及原leading edge完全一致。原值与新值见 `tables/original_vs_sensitivity_gamma.csv`，未重跑原41。

## 患者与跨队列成员支持

已生成{ s['patient_rows'] }行患者原值长表、{ s['member_summary_rows'] }行成员描述，涵盖8个不重复的基线分析；深度分支不重复冒充独立患者结果。全部224个γ/α并集成员保留缺失，所有10个原分析的集合结果与成员效应另存完整表。患者差值是未调整TMM logCPM（prior.count=2）差，**不是深度调整后的患者效应**；未作细胞级显著性或新增患者评分。

{pttable}

主11个leading-edge成员均有5–8/8患者负向描述差，提示不只是单一患者负差；这不是样本影响诊断或LOO稳健性证明。所有28个可评IFNγ成员均在热图展示，未仅挑显著基因。

三个旧RNA AB−参考比较共同可评28个IFNγ成员，其中11个拟合logFC在三队列均负；共同leading edge为 {', '.join(s['cross_common_LE'])}。这只是既有受限背景下的描述。GSE246315（827）与GSE314596（763）仍受发现端853池限制；GSE253903的853则是发现端全部可检验非定义基因。三个RNA参考群、组织和蛋白主门不等价，未合并NES/P，A−B另表保留。

## 全背景停点和未做事项

本次成功进行一次只读SSH查询，核查原GSE246315 run01及GSE314596 analysis01目录的模型/结果文件。前者未存RDS/RData完整fit；后者RDS位于pseudobulk，原源码明确保存 `list(counts=pb,design=ds)`，不是QL拟合。两者只保留853目标效应表，不能从这些表恢复全背景统计。

因此**未完成外队列全背景验证**。按批准方案，需另行明确批准同一冻结模型的重建，不能把重建称为零拟合导出。本次未重建，未改变科学阈值，也未采用旧853池代替全背景。该停点是输入/模型归档缺口，不是连接拒绝或代码失败。证据：`receipts/remote_fit_inventory.json`、`tables/full_background_export_status.csv`、`code/fit_archive_source_evidence.txt`。

模块3的TF/受体网络、扰动参考、UCell、临床扫描、TCR/ATAC及新队列分析均未纳入本次正式结果。IFN响应低不等于IFNG产生低、受体活性低或因果抑制；不能宣布Tpex/干性/保护作用。

## 方法复用与验证

实际复用：[Cai 2022](https://doi.org/10.1038/s41467-022-35281-7) / [Zenodo7309628](https://zenodo.org/records/7309628) 的 `runGSEA`（CC-BY-4.0），以及原项目配对edgeR函数（本次用于合成预检，真实DE模型未重跑）。[Crowell/muscat 2020](https://doi.org/10.1038/s41467-020-19894-4) 的IFNα/γ成员拆解与样本单位是方法思路参考，未复制许可不明的comparison脚本，也未替换为camera/voom。完整代码来源和差异见 `inputs/CODE_SOURCE_AUDIT.csv`、`inputs/METHOD_REUSE_AND_CHANGES.csv` 及 `code/design_source/`。

已验证：独立合成预检PASS；正式2次GSEA调用、0个新DE拟合；{q['n_checks']}项输入哈希、患者原值、覆盖、独立ES和BH算术检查PASS；3张静态图已逐图检查，PNG/SVG/PDF保留。此为同一执行者用不同计算路径核对，不声称外部独立审计。73项受保护输入/设计文件SHA保持不变。R4.6.1、edgeR4.8.2、limma3.66.0、fgsea1.36.2、BiocParallel1.44.0；1worker×1线程，8GiB预算，本机运行，无新安装。没有向外部服务上传研究细胞数据。

技术记录：正式分析一次通过。额外只读fgsea源码检查首次用相对R包路径且未先修正locale，报“没有fgsea包”；随后复用已成功入口的UTF-8 locale和绝对库路径修复，只重新读取函数体，没有重跑科学分析。失败及修复日志保留。并未测量精确峰值RSS，不将预算写成实际峰值。

待验证：外部全背景可重复性、独立蛋白门验证、群定义和参照敏感性、IFN相关受体或功能机制。计划：后续只读全面审计与探索另建目录，不混入本报告；本正式模块已停止。

## 文件入口

- `tables/sensitivity_all_planned.csv`：全部12项统计与原始P。
- `tables/sensitivity_coverage_all_members.csv`：每集合完整成员覆盖/缺失。
- `tables/patient_member_long.csv` / `member_patient_direction_summary.csv`：原值长表与描述。
- `tables/cross_cohort_ABref_gamma_members.csv`：旧RNA比较完整200成员，不冒充全背景。
- `tables/original41_all_analyses_verbatim_rows.csv`：所有原41结果逐行原样内容。
- `figures/01_sensitivity_all12.*`、`02_patient_gamma_members.*`、`03_existing_member_directions.*`：完整图及来源账本。
- `receipts/`、`logs/`、`inputs/`、`code/`：版本、配置、来源、预检、运行及核查证据。
'''
(W/'reports/RESULTS.md').write_text(report,encoding='utf-8')
(W/'reports/METHODS.md').write_text('方法以批准方案快照、运行配置、源码差异及正式报告方法节为准。\n\n关键入口：`../inputs/PLAN_REVIEW.md`、`../inputs/RUN_CONFIG.json`、`../code/R_output_location.diff`、`../code/Python_output_location.diff`、`../preflight/PREFLIGHT.json`。原审阅配置仍approved=false，另立授权执行配置，不覆盖历史。\n',encoding='utf-8')
ev=[]
for rel in ['scripts/atlas/HUMAN_GSE246315_paired_replication_v1a.R','results/HUMAN_GSE314596_FROZEN_AB_PROGRAM_01_v1/analysis01/code/HUMAN_GSE246315_paired_replication_v1b.R','results/HUMAN_GSE314596_FROZEN_AB_PROGRAM_01_v1/analysis01/code/g314596_analysis.R']:
 p=ROOT/rel
 if p.exists():
  b=p.read_bytes();ev.append(rel+'\nSHA256 '+hashlib.sha256(b).hexdigest())
  lines=b.decode('utf-8-sig').splitlines()
  for i,l in enumerate(lines,1):
   if any(x in l for x in ['saveRDS','f<-qlfit','fixed853_effects.csv','FIT_COMPLETE','target_ql_test']):ev.append(str(i)+': '+l)
(W/'code/fit_archive_source_evidence.txt').write_text('\n'.join(ev),encoding='utf-8')
for p in (ROOT/'scripts').glob('ifn_followup01_*'):shutil.copy2(p,W/'code'/p.name)
put(W/'receipts/visual_QA.json',dict(status='PASS',reviewed_png=['01_sensitivity_all12.png','02_patient_gamma_members.png','03_existing_member_directions.png'],checks=['all planned rows shown','NA explicit','labels and source footer legible','no clipping','comparisons separated','patient unit and versions stated'],svg_pdf='same matplotlib figure export; PNG individually inspected'))
put(W/'receipts/COMPLETION.json',dict(time=datetime.datetime.now(datetime.timezone.utc).isoformat(),status='AVAILABLE_MODULES_COMPLETE_FULL_BACKGROUND_EXPORT_BLOCKED_PER_PLAN',new_real_DE_models=0,new_GSEA_calls=2,formal_exit=0,patient_join_exit=0,preflight_exit=0,QC_checks=q['n_checks'],sensitivity_BH_n=12,tested=10,NA=2,significant_q05=0,remote_attempts=1,remote_success=True,scope_stop='Original QL fit unavailable; no refit authorized under this plan',next_tasks='Separate read-only audit and separately labelled exploratory investigation authorized subsequently'))
(W/'EXECUTION.md').write_text('# 执行记录\n\n正式计算已完成：本机R/Python；预检、2次fgsea调用、患者原值连接及独立算术QC退出0。一次只读SSH成功，原fit缺失触及全背景导出停点。3图目视PASS；无真实新DE模型、无包安装、无研究数据外传。完整结果见 reports/RESULTS.md。\n\n后续全面审计/开放探索独立登记，不覆盖本结果。\n',encoding='utf-8')
# Simple static local index; report text is complete, and images/table links remain local.
links=['reports/RESULTS.md','tables/sensitivity_all_planned.csv','tables/patient_member_long.csv','tables/full_background_export_status.csv','receipts/arithmetic_QC.json']
page='<!doctype html><html lang="zh"><meta charset="utf-8"><title>CD8 IFN 正式结果</title><style>body{max-width:1100px;margin:32px auto;font:16px/1.6 system-ui;padding:0 20px}img{max-width:100%}pre{white-space:pre-wrap;background:#f5f6f7;padding:20px}a{color:#176b87}</style><h1>CD8 IFN 正式结果</h1><p>10项可检验、2项NA；新12项家族无q&lt;0.05。原41家族结果保留。外队列全背景因原fit缺失未完成。</p><ul>'+''.join(f'<li><a href="{p}">{p}</a></li>' for p in links)+'</ul>'+''.join(f'<img src="figures/{n}.png" alt="{n}">' for n in ['01_sensitivity_all12','02_patient_gamma_members','03_existing_member_directions'])+'<pre>'+html.escape(report)+'</pre></html>'
(W/'INDEX.html').write_text(page,encoding='utf-8')
for p in links:assert (W/p).is_file()
status='''## 当前完成：2026-10-18 HUMAN-CD8-IFN-FOLLOWUP-01

- 已验证：批准方案模块1现成患者/成员汇总及模块2正式12项敏感性完成。8基线分析19040行患者原值，未把深度目录delta当调整效应。主蛋白门8对、全780排序，6集合×2分支；10项可检验、2项IFNα非共享因3基因覆盖保留NA。新家族BH n=12，无q<0.05；原41 IFNγ q0.036487/深度0.030921保留，不跨家族择优。
- 已验证：合成预检、独立ES/BH/原值/哈希QC和3图目视通过；2次正式fgsea调用、0新DE模型。一次只读SSH成功，两个旧RNA任务未存完整QL fit，不能从旧853目标表导出全背景；按方案停止该项，未重拟合。73项受保护科学/设计文件SHA保持。
- 待验证：跨队列全背景、独立蛋白验证和IFN受体/功能因果；原旧853结果仍仅为受限背景支持。计划：按新授权另立全面只读审计和独立exploratory，未并入本正式结果。
- [正式报告](results/HUMAN_CD8_IFN_FOLLOWUP_01_v1/reports/RESULTS.md) · [图表入口](results/HUMAN_CD8_IFN_FOLLOWUP_01_v1/INDEX.html)。AVAILABLE MODULES COMPLETE / QC PASS / FULL-BACKGROUND EXPORT STOPPED AT APPROVED PLAN GATE。

'''
p=ROOT/'PROJECT_CURRENT.md';p.write_text(status+p.read_text('utf-8-sig'),encoding='utf-8')
with (ROOT/'STATUS.md').open('a',encoding='utf-8') as f:f.write('\n\n'+status)
manifest=[]
for p in W.rglob('*'):
 if p.is_file():manifest.append(dict(path=p.relative_to(W).as_posix(),bytes=p.stat().st_size,sha256=hashlib.sha256(p.read_bytes()).hexdigest()))
put(W/'DELIVERY_MANIFEST.json',manifest)
print('FORMAL DELIVERY COMPLETE',W/'reports/RESULTS.md')

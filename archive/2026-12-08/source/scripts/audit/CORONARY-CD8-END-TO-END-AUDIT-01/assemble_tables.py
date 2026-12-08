"""Assemble reviewed audit tables from bounded reviewers; no scientific entrypoints."""
import csv,json
from pathlib import Path
ROOT=Path(__file__).resolve().parents[3]
A=ROOT/'reports/audits/CORONARY-CD8-END-TO-END-AUDIT-01'
s=json.loads((A/'working/science_findings.json').read_text(encoding='utf-8-sig'))
def table(name,rows):
    with (A/name).open('w',encoding='utf-8-sig',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
nodes=s['workflow_nodes']
for n in nodes:
    if n['node_id']=='H05':
        n['scripts']+='; scripts/revision_v4/09_fix_keep.R:14-33,47-55 (final v2 clean singlets)'
        n['exclusions']+='; final v2 uses T-marker detection fraction >=0.2 intersect DF Singlet; old max_nonT>=.4 deletion was superseded'
    if n['node_id']=='H07':
        n['unknowns']='Confirmed NN, not SNN: actual log + Seurat5.5.1 code + synthetic test; impact of true SNN on membership NOT_TESTED. C2/C4 and state-lineage limits remain.'
    if n['node_id']=='H10':
        n['scripts']='scripts/atlas/18_b1_match_tr1_targeted_revision.R; HUMAN_CD8_BIOLOGY_01_run05_ir1_science_v2.R + core_v1 + parallel_v2; HUMAN_CD8_BIOLOGY_01_run05_ir1_retry01_summary_v1.R + retry01_core_v1 (final summary)'
    if n['node_id']=='H12':
        n['scripts']='results/HUMAN_CD8_REFERENCE_MAP_01_v1/run01/env_ir2/resume01/version01/scripts/science.R + driver.R + audit.R; scripts/atlas/HUMAN_CD8_REFERENCE_MAP_01_class_export_ir1.R; HUMAN_CD8_REFERENCE_MAP_01_m2.py'
        n['dependencies']='Fixed H06/H07 query expression checkpoint + independent Human TIL reference; does not depend on old127 selection or 11-cluster membership for label inference'
nodes.append(dict(node_id='M01',purpose='审查独立Mouse历史而不启动新工作',status='HISTORICALLY_EXECUTED_NEW_WORK_PAUSED',inputs='现有Mouse 1757 CD8 / 29登记unit',outputs='8工作群、旧joint13、独立参考标签Tpex2；既有RNA/TCR/ADT证据',scripts='既有MOUSE-CD8-REFERENCE-MAP-01固定执行链及CD8-STATE-COMPARABILITY-01 final02；本轮不重跑',parameters='保持原对象/成员/门槛；单位不是自动独立mouse',software_reference='Mouse固定TIL参考；不得冒充Human参考',run_evidence='reports/MOUSE-CD8-REFERENCE-MAP-01_controller_acceptance_v1.md; results/CD8_STATE_COMPARABILITY_01_v1/run01/final02/mouse/concise_results_zh.md',counts='1757/8；参考928 NaiveLike+549 EffectorMemory+240 EarlyActiv+19 Tex+2 Tpex+16 CD4NaiveLike+3 Th1；C2/C6单unit162/176及80/92',exclusions='无新增Mouse计算；不与Human18建立同源关系',dependencies='独立Mouse既有链',unknowns='本轮未重新逐项追算早期Mouse每一道筛选；95 REVIEW_HOLD、TCR不增区分、ADT覆盖限制继续保留'))
table('workflow_ledger.csv',nodes)
rows=[]
def issue(id,node,type,severity,evidence,delta,impact,fix,recalc,scope,acceptance):
    rows.append(dict(issue_id=id,node=node,type=type,severity=severity,direct_evidence=evidence,expected_vs_actual=delta,affected_results=impact,minimum_repair=fix,recalculation_needed=recalc,recalculation_scope=scope,acceptance=acceptance))
issue('E2E-01','H07','已确认方法/命名不一致；实际NN','高：工作分群/邻域解释',
'07_cd8_only_atlas.R:264,298; logs/CD8-ATLAS-01.log:40; 07_cd8_only_TR1.R:174-181; seurat_graph_name_fixture.json',
'单个graph.name只存NN但命名cd8_snn；本轮同版本合成结果single==NN、single!=SNN。任务书仅写邻居图，未证明违反冻结的SNN必要条件。',
'11群及TR1邻域；依赖群的匹配/旧候选解释可能受影响。16323入口及独立参考映射数值不因此自动失效。',
'立即改后续方法措辞为实际NN并保留旧结果；先裁决NN是否原意，再决定固定空间的NN/SNN影子对照。',
'影响量需另授权局部补算；本轮未做',
'固定16323/基因/表达/PCA/Harmony；如批准只造真正SNN、同算法/seed/0.6一次对照及成员/下游依赖影响清单，不扫resolution、不改正式结果',
'记录两种图的实际类型；11群交叉表、C2/C4/稀有状态/样本构成及旧匹配依赖变化；无差异也如实报告；禁止仅改变量名就声称已修复')
issue('E2E-02','H05','有证据的实现风险；核心等价性证据缺口','中；若影响删除则上调',
'03_doublet_filter_pipeline.R:13-114,38-43,83-89; 09_fix_keep.R:14-33,47-55; 02_tcell_recluster_annotate.R:41-69',
'注释称slot接口适配，实际重写模拟双细胞、预处理、距离/pANN/分类；sct参数无分支。未固定当时上游commit，不能证明实际输入下错误。',
'GSE184073最终clean T1323，CD8 382；其他历史清理对象不自动算进当前链。',
'先固定当时作者源码/实际参数，列核心差异并做匹配参数合成等价性测试；保留09最终T过滤而非旧NK剔除。',
'尚不支持直接重跑',
'若证非等价且可能影响当前输入，再只对GSE184073做原/适配影子名单差异；不得先全atlas重跑',
'明确源码/版本、参数继承、pANN及分类差异；只有实证才判错误删除')
issue('E2E-03','H12-H13','已接受域限制 + 证据缺口','高：身份确证',
'HUMAN-TPEX-ANNOTATION-CHECK-01_controller_acceptance_v1.md; fixed human reference construction + actual class export; support101复核',
'七类肿瘤CD8参考不含独立activation/cycling/IFN类；NA<.2不是校准OOD；支持度不是身份概率；query传播同RNA且可跨sample。',
'18及6的身份；构建commit到发布RDS精确闭环未证。',
'保留reference-TPEX探索标签及memory/activation/cycling替代解释；有完整匹配参考/独立模态前不升级。',
'当前措辞无需补算；若未来传播敏感性需另授权',
'不在本轮换参考、重新映射或做新ADT比较',
'不得将marker/score/kNN算三种独立验证；不得由零counts或无ADT判否定')
issue('E2E-04','H01,H09,H13','样本信息缺口及可比性限制','高：疾病/患者推断',
'HUMAN_CLINICAL_CROSSWALK_02_v1/run01/tables/sample_clinical_crosswalk.csv; final02 human sample ledger; GEO GSE198750',
'GSE31459626对象对28临床Label接受连接0；25GEX/ADT同名只解决来源；patient/pool/重复未知。跨研究生物重复也未能完全排除。',
'13330/16323的主要队列；其12参考标签、旧121候选的患者/疾病分母。',
'working-unit描述保留；12个ID继续交老师，不按顺序/数量/年龄性别连接；健康/疾病不跨研究硬拼。',
'信息修复前无适当疾病补算',
'本轮不追临床、不联系作者、不新疾病分析',
'精确来源桥接、独立patient结构与预定对比就绪后才可设计患者级推断；未就绪维持NA')
issue('E2E-05','H01-H07','已接受处理异质性/整合限制','中：描述；高：推广',
'01_integrate_annotate_major.R:54-102; batch_diagnostics.csv; reviewed_partition cluster tables; reconciliation.json',
'不同作者起点/QC/富集；GSE314596占81.66%；7/11群单队列>=80%；Harmony不证明完全消除技术效应；marker仅在选定HVG内测试。',
'全组织比例、跨队列状态解释、低转录状态覆盖；未证明ambient RNA或doublet已全消除。',
'展示来源/样本构成、QC差异和未决群；把marker P值限定细胞描述，不作疾病证据。',
'目前无证据要求全链重跑',
'未来研究问题触发针对性敏感性；不为统一外观重做QC',
'区别取样富集与真实组成、来源主导与单sample主导；不称普适稳定谱系')
issue('E2E-06','H01-H13','技术可复现性缺口；已整理但未全重跑','中',
'actual mapping version01/science.R; BIOLOGY run05/retry01 receipt; provenance/code_manifest.csv; environment/verified_versions.csv',
'真实入口散落运行副本/恢复脚本；固定私有输入、硬编码机器路径和部分版本未闭合；无可信完整依赖锁。',
'他人fresh-machine直接运行和全链数值复现；不否定已保存结果及实际运行证据。',
'本轮干净私有代码包/参数模板/运行顺序/脱敏diff/小测试；缺输入及历史精确版本逐项注明。',
'完整重跑未验证；不是本轮授权',
'配置/输入闭合后另行批准分段重现；原对象与研究结果不上传',
'远端private/分支/commit/关键blob核实；合成测试通过不能标全链复现通过')
issue('E2E-07','H08','历史已确认逻辑错误；解释已纠正','历史高；非当前主终点',
'09_cd8_identity01.R:323,423-448; 10_cd8_target01.R:272-273; 2560合成条件组合',
'先到先得状态规则排除了后续high-confidence所需全部条件；0是不可达而非有效阴性。',
'历史high-confidence=0解释；不证明当前真实Tpex数，也不改变旧127/473集合。',
'保持历史代码/0并显著标不可达；当前全CD8和参考分支不是该错误修复后的连续漏斗。',
'本轮不重新定义旧candidate',
'若未来恢复规则必须重新设计并用正负例验证，不能机械放宽',
'所有新报告禁止把该0当生物阴性；18不得标成127的确证子集')
issue('E2E-08','H10-H11','历史问题已解决','已关闭；残余生物限制保留',
'HUMAN-SCRUBLET-RESTORE-01_run02_controller_acceptance_v1.md;13330源CSV逐键一致;BIOLOGY run05_retry01 receipts;572不适用行六计数字段NA',
'历史159/13330漏传已恢复13330；其他2993仍NA。BIOLOGY计算及恢复完成；旧空manifest/0代NA缺陷已修复。',
'当前不能继续报BIOLOGY未完成或大多数作者分数缺失；两轴综合敏感性仍翻转。',
'新引用用修复后依赖摘要，旧版本保留',
'不需要重复修复',
'禁止再完整恢复分数/重跑BIOLOGY',
'区分修复覆盖与生物稳健性；9/16有限一致性不夸大为全部功能确证')
issue('E2E-09','H04','疑点已有数值证据排除','不列当前错误',
'provenance_review01_issue02_counts_source_closure.csv; normalization_closure.csv; adjudication_summary.csv',
'历史抽样counts19200无差异；data80000最大8.88e-16；不支持log-of-log。',
'不能仅因NormalizeData调用多次判全链污染。',
'保留正确layer说明及历史抽样范围',
'否',
'本轮未加载全RDS复核',
'不把历史抽样闭合冒充本轮全矩阵或完整重跑验证')
table('issue_register.csv',rows)
with (A/'working/paper_comparison.csv').open(encoding='utf-8-sig',newline='') as f: table('paper_comparison.csv',list(csv.DictReader(f)))
print(json.dumps({'workflow_nodes':len(nodes),'issues':len(rows),'paper_sources':6,'scientific_recalculation':False}))

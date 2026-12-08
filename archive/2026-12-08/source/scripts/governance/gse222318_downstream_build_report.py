"""Build local source-linked reports from completed tables; no model execution."""
from pathlib import Path
import csv,json,html,hashlib,datetime,shutil
R=Path(__file__).resolve().parents[2]
T=R/"results/HUMAN_GSE222318_AZ_AT3_RNA_TCR_DOWNSTREAM_01_v1"
def rows(name):return list(csv.DictReader((T/"tables"/name).open(encoding="utf-8-sig")))
def mdtable(header,records):
    return "| "+" | ".join(header)+" |\n| "+" | ".join("---" for _ in header)+" |\n"+"\n".join("| "+" | ".join(map(str,row))+" |" for row in records)
s=json.loads((T/"receipts/FINAL_COMPLETE.json").read_text())
qa=json.loads((T/"receipts/INDEPENDENT_LOCAL_QA.json").read_text())
cov=rows("CD8_STATE_TCR_COVERAGE.csv");sc=rows("STARTRAC_CLUSTER_RAW.csv")
state_table=mdtable(["RNA状态","RNA细胞","可靠配对","配对覆盖","扩增细胞/配对细胞","状态内克隆数"],
 [[x["state"],x["RNA_CD8"],x["paired_CD8"],f'{float(x["coverage_percent"]):.2f}%',
   f'{x["expanded_cells"]}/{x["paired_CD8"]} ({float(x["expanded_percent_paired"]):.2f}%)',x["unique_paired_clones"]] for x in cov])
star_table=mdtable(["状态","STARTRAC-expa","STARTRAC-tran（bit）","配对细胞"],
 [[x["majorCluster"],f'{float(x["expa"]):.6f}',f'{float(x["tran"]):.6f}',x["NCells"]] for x in sc])
prof=rows("REPORT_MARKER_CODETECTION_CLONE_SUMMARY.csv")
prof_table=mdtable(["检出模式（不作为身份定义）","RNA细胞","配对细胞","配对克隆","其中跨状态克隆"],
 [[x["profile"],x["RNA_cells"],x["paired_cells"],x["paired_clones"],x["clones_with_multiple_RNA_states"]] for x in prof])
result=f"""# AZ-AT3 单样本 RNA+TCR 下游结果

状态：**计算完成；本机核验通过；等待统筹审阅。** 2026-10-20。所有结果仅对应 GSE222318 的 AZ-AT3（男性、急性主动脉夹层、内膜–中膜，一个供体），不外推疾病组效应。

已验证：操作性 RNA 注释得到 **1,331 个 CD8 富集细胞**，其中 **849 个可靠配对细胞**（{849/1331*100:.2f}%）对应 **476 个配对克隆**；111 个克隆有至少2个细胞，涉及484个配对细胞（{484/849*100:.2f}%）。82个克隆跨RNA状态，最大克隆35个细胞。存在观察到的扩增和状态共享，但**没有据此确认 stem-like/Tpex→效应/耗竭的关系**。

## 分母与过滤

原矩阵36,601基因×6,030个AZ-AT3细胞，9,126,040非零计数。原矩阵SHA一致，计数为非负整数，原metadata的UMI/基因数完全对账，线粒体比例最大差4.97×10⁻¹⁴。

6030 → 原阈值QC 4711 → DoubletFinder主singlet 4484 → T/NK/混合复核池2190 → CD8富集1331 → 可靠配对849。复核池2190不是已确认T细胞数量。6030行排除台账闭合：QC失败1319、双细胞227、非T系2294、非CD8/未定T系859、RNA CD8富集1331。

QC沿用800<nFeature<6000、percent.mt<10；DoubletFinder pN=.25，官方参数扫描pK=.08。预期率是6030×0.008/1000=4.824%的操作假设，不是实测上机双细胞率；主标签227双细胞/4484 singlet，同型校正敏感性192/4519仅保留标签，未另做一套CD8结论。

RNA CD8富集群中1128有filtered VDJ，但仅849符合可靠配对。482个不满足配对规则者仍留在RNA分析，其中203无filtered VDJ，279有filtered VDJ但不满足配对标准。主配对群保留69个双α细胞；RNA群中17个多β细胞标记后排除配对主分析，不从RNA分母删除。

## RNA状态与克隆覆盖

{state_table}

这些是多marker和簇marker支持的描述性标签：C0相对富集GZMB/GNLY且保留IL7R特征；C1为CISH/TNF相关状态；C2为TNFRSF9/CRTAM/CTLA4/PDCD1相关活化/检查点状态；C3为BIRC5/MKI67增殖群。C0不等同纯终末效应细胞，C2不等同已证实耗竭细胞。

C1 CD8A/B检出62.7/51.8%，CD4检出9.4%；C3仅28个RNA/20个配对细胞，CD4与TRDC各检出14.3%。部分状态还伴FOS/JUN/HSPA1A差异，应保留即时激活/应激成分的可能，不把簇视为稳定谱系。保留“CD8富集”措辞和残留混合/稀疏测序局限，不声称单细胞纯度已完全验证。注释未使用TCR克隆信息选细胞。具体纳入/排除证据见[全细胞复核](../tables/ALLCELL_ANNOTATION_REVIEW.csv)、[T系复核](../tables/T_LINEAGE_ANNOTATION_REVIEW.csv)和[状态复核](../tables/CD8_STATE_REVIEW.csv)。

## TCF7、stem-like 与共享克隆

**没有建立独立、可靠的stem-like/Tpex簇或细胞标签。** TCF7在四状态中检出139/512、114/434、88/357、7/28，比例约24.6%–27.1%，并不集中在单独一簇。TCF7/LEF1/CCR7 naive/memory特征和TCF7/PDCD1/TOX共同检出均另表保留；这些模式不能替代完整注释或功能验证。

下面是最终核验阶段仅依据已导出的原始计数和克隆表进行的本机成员核对：count>0只表示该基因被检出，不是重新定义干样细胞，也不把0当作真实生物学阴性。

{prof_table}

TCF7检出细胞涉及170个配对克隆，其中51个在多个RNA状态出现。具体而言，**10个克隆**同时含C0中的TCF7检出细胞及C2细胞；**18个克隆**同时含C2中的TCF7检出细胞及C0细胞。两组可以重叠，不能相加，也不是两个方向的迁移/分化事件。每个克隆的成员均在[检出模式克隆表](../tables/REPORT_MARKER_CODETECTION_CLONES.csv)和[跨状态成员表](../tables/REPORT_MARKER_CODETECTION_STATE_SHARING.csv)列明。

可支持的表述是“部分含TCF7检出细胞的克隆跨细胞毒基因富集和活化/检查点状态共享”。不能改写为“已确认干样细胞分化成效应/耗竭细胞”，也不能证明抗原特异性或因果方向。

## 克隆共享与STARTRAC

精确TRA+TRB配对定义下，C0–C1共享41个克隆，C0–C2共享32个，C1–C2共享41个；C3分别与C0/C1/C2共享7/3/7个。各配对会重叠，82是全局去重后的跨状态克隆数。最大克隆35细胞分布为C0 8、C1 9、C2 18；第二大克隆30细胞分布四状态6/11/10/3。

{star_table}

STARTRAC-expa衡量状态内克隆频率分布的集中程度，与“扩增细胞比例”不是同一量。此官方版本默认未归一化的STARTRAC-tran是按克隆细胞权重汇总的跨状态熵（log2，bit），反映共享程度；这里不解释为转变速率或方向。单患者、单组织loc，migration在解释层为“不适用”；原始表的migr=0为软件返回值，不能据此声称无迁移。未置换、无P值。C3的较高tran建立在20个配对细胞上，不作组间高低推断。

TRB V/J/CDR3nt敏感性定义得到456克隆、507个扩增细胞（59.72%），与主配对定义476/484不同；不将TRB-only结果替换主定义。[原始STARTRAC输出](../tables/STARTRAC_CLUSTER_RAW.csv)及[状态共享矩阵](../tables/PAIRED_STATE_SHARING.csv)均已保留。

## 方法复用、可复现性与质量限制

按用户授权复用官方成熟方法：Seurat5.5.1/SeuratObject5.4.0（服务器R4.5.3），DoubletFinder2.0.6 commit `1b244d8f0d54b4b1cb4365639931bbb16f01e1cd`（CC0），STARTRAC0.1.0 commit `97ca76952cbb9fb241db89f48a49c9c43f37feb9`（GPL-3）。原源码、许可证、下载SHA及函数体比对保留。没有找到并核实原研究专属分析仓库，因此本流程不是“原研究全套作者代码复现”。研究及方法原文链接见[METHODS](METHODS.md)，逐项改动见[METHOD_REUSE_AND_CHANGES.csv](METHOD_REUSE_AND_CHANGES.csv)。

链规则为is_cell、high_confidence、productive、full_length均真且V/J/CDR3nt完整；相同链身份去重，1条TRB配1或2条TRA纳入。主克隆是样本内chain+V/J+CDR3nt完整配对集合，Cell Ranger原生标签仅对照。多α不机械去除，多β不进入可靠配对主分析。

已验证：环境合成预检、冻结输入对账、194项本机数值/完整性核验PASS；14对PNG/PDF全部结构检查、白底和视觉复核；45个原冻结文件及81个官方源码文件哈希不变，远端3个原生VDJ关键文件哈希不变。4CPU预算、嵌套线程1，正式计算期间一次观察内存约3GB/虚拟峰值6.7GB；完整对象远端共49项派生/代码/输入文件哈希登记，无大型对象纳入Git。

技术修复均有原日志：STARTRAC data.table接口；缺reports目录导致的收尾写文件失败；StartracOut嵌套克隆表接口。没有重跑RNA模型；为恢复未保存STARTRAC对象，仅对保存的849行输入作一次确定性最小复算，原簇/成对指数在1e-12容差内一致。[修复记录](TECHNICAL_REPAIRS.md)。

待验证：VDJ四项Q30为0%的原技术限制仍保留，固定质量字符并不证明对准确性无影响；CD8/状态注释残余混合、低表达dropout、配对选择偏差和单患者可推广性未被消除。未验证stem-like/Tpex身份、抗原特异性、功能性耗竭或分化因果方向。

计划：本轮已交付并停止计算；后续候选定义、实验验证或其他样本扩展需要另行范围与参数。本次仅本机报告整理，未向Library或其他服务上传任何文件。
"""
(T/"reports/RESULTS.md").write_text(result,encoding="utf-8")
repairs="""# 本任务技术修复记录

1. 首次合成STARTRAC测试：现代data.table的dcast不接受data.frame。原`functions.R`和`startrac.R`保持不变，独立适配器只在dcast/melt入口转as.data.table。首次失败回执`preflight/RESULT.initial_failed.json`保留，续测PASS，Seurat/DoubletFinder预检未重复。
2. 真实RNA阶段已完成对象、marker和图件，最后写`reports/RNA_SESSIONINFO.txt`时因未建reports目录失败。续行仅建目录、保存sessionInfo和完成回执，复用已生成对象进入T/NK复核；RNA提取、DoubletFinder、全细胞marker未重跑。原`RNA_STAGE.initial_closeout_failure.json`及日志保留。
3. STARTRAC实际返回StartracOut，其内部克隆表在`objects[[1]]@clonotype.data`。首次导出误取顶层槽失败。合成8细胞验证正确槽路径后，仅对已保存849行STARTRAC输入恢复未保存对象，逐值核对已输出cluster/pairwise指数一致；原指数CSV不重写。原`FINAL_STAGE.initial_export_failure.json`、`STARTRAC_EXPORT_REPAIR.json`及两次日志保留。
4. PNG透明背景影响深色查看器显示。最终仅用现成数值表重绘白底图、补数据来源/单位/版本与说明；模型和数值不变。14对PNG/PDF结构与视觉检查通过。
5. 构造本地收集脚本时一次PowerShell内嵌引号解析失败，未触及数据或发起服务器动作；改为补丁写入脚本后执行成功。

所有错误均为接口/输出适配或文件路径问题，无冻结科学参数、核心算法、供体单位或配对阈值变化。服务器R日志为Asia/Shanghai，Python运输回执为UTC；相差8小时不是另一次运行。
"""
(T/"reports/TECHNICAL_REPAIRS.md").write_text(repairs,encoding="utf-8")
readme="""# AZ-AT3 RNA+TCR downstream

入口：[INDEX.html](INDEX.html)；科学结果：[reports/RESULTS.md](reports/RESULTS.md)；方法：[reports/METHODS.md](reports/METHODS.md)。

`tables/`：所有分母、RNA marker/注释、配对链/克隆、状态共享、STARTRAC原值及TCF7共同检出成员核对。
`figures/`：14对PNG/PDF；`code/`：实际执行代码及最小修复；`sources/`：未修改官方源代码、许可证、commit/SHA。
`receipts/`：预检、运行、修复、独立QA、远端对象哈希；`remote_export/`：三次运输快照与原始日志，保留失败证据。

远端对象与稀疏矩阵位于：
`/home/data/t130627/coronary_Tcell/atlas/results/HUMAN_GSE222318_AZ_AT3_RNA_TCR_DOWNSTREAM_01_v1/objects/`
及同级`inputs/`。逐文件SHA与大小见`receipts/REMOTE_ARTIFACT_MANIFEST.json`。未重复下载大型RDS。

实际执行顺序（均由项目governance运输脚本记录）：
1. 环境及官方代码核对；`gse222318_downstream_preflight.R`，接口修复续测`gse222318_downstream_preflight_resume.R`。
2. `gse222318_downstream_extract.py`：冻结矩阵提取/整数/QC对账；`gse222318_downstream_tcr_bridge.py`：原生VDJ链桥接。
3. `gse222318_downstream_rna.R`：Seurat和DoubletFinder。收尾目录修复在下一脚本开头，不能把本阶段FAILED历史误读为所有计算未完成。
4. `gse222318_downstream_t_review.R`：全细胞注释、T/NK/混合复核池；`gse222318_downstream_cd8_review.R`：CD8状态复核。
5. `gse222318_downstream_finalize.R`：RNA/TCR连接和STARTRAC；正确克隆表槽见`gse222318_downstream_finalize_common_v2.R`，本次恢复通过`gse222318_downstream_finalize_resume.R`完成。
6. `gse222318_downstream_plot_refresh.R`：从已有表重绘白底图。报告端Python脚本执行本机独立核验、TCF7成员核对和报告构建。

重现须使用新的任务目录，先建立code/inputs/objects/receipts/preflight/tables/figures/reports/logs，复制冻结配置/桥表/官方源文件，核对来源SHA，先跑合成预检。原脚本带防重复启动及恢复状态检查；请使用实际执行链与修复日志理解恢复分支，不直接覆盖已完成目录。新目录RNA正常收尾后使用`t_review_replay.R`，它兼容正常PASS和已知路径失败两种收尾状态；最终使用`finalize_replay.R`，其入口指向common_v2的正确输出槽。两个replay入口只作了行政分支/接口路径整理并完成本机语法检查，没有为测试而重跑真实分析。本文不发起重现或新模型。

本机最终报告附加表仅连接已导出的CD8原始marker计数和克隆成员，不读取大型研究对象、不重新注释或拟合模型。所有本机脚本在`code/`留副本，项目原始入口保存在`scripts/governance/`。

审计注意：`T_subset=2190`是宽的T/NK/混合复核池，不是确认T数量；`RNA_CD8=1331`是操作性RNA CD8富集注释，非纯化细胞；TCF7共同检出表不定义stem-like/Tpex。旧进度回执已标记COMPLETE，失败快照永久保留，最新权威完成回执是`FINAL_STAGE.json`。

没有上传至Library或其他外部服务；报告/图/表仅在本机，远端保留本次已授权计算的派生对象。
"""
(T/"README.md").write_text(readme,encoding="utf-8")
# A self-contained visual reading entry, relative local links only.
def htmltable(header,records):
    return "<table><thead><tr>"+"".join("<th>"+html.escape(str(x))+"</th>" for x in header)+"</tr></thead><tbody>"+"".join(
        "<tr>"+"".join("<td>"+html.escape(str(x))+"</td>" for x in row)+"</tr>" for row in records)+"</tbody></table>"
ht=htmltable(["状态","RNA","配对","覆盖","扩增/配对","克隆"],[[x["state"],x["RNA_CD8"],x["paired_CD8"],
    f'{float(x["coverage_percent"]):.2f}%',f'{x["expanded_cells"]}/{x["paired_CD8"]}',x["unique_paired_clones"]] for x in cov])
cards="".join(f'<div class="card"><b>{a}</b><span>{b}</span></div>' for a,b in [("1,331","RNA CD8富集"),("849","可靠配对"),("476","配对克隆"),("82","跨状态克隆")])
figspec=[("04_CD8_states","RNA状态"),("CD8_SUBSET_markers","多marker依据"),("06_coverage_expansion","覆盖与扩增"),
         ("07_state_sharing","共享克隆"),("09_STARTRAC_indices","STARTRAC描述性指标"),("05_CD8_clone_size","克隆大小投影")]
gallery="".join(f'<figure><a href="figures/{stem}.pdf"><img src="figures/{stem}.png" alt="{title}"></a><figcaption>{title} · 点击查看PDF</figcaption></figure>' for stem,title in figspec)
doc=f"""<!doctype html><html lang="zh-CN"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">
<title>AZ-AT3 RNA + TCR</title><style>body{{font:16px/1.65 "Microsoft YaHei",sans-serif;color:#17324a;background:#f2f5f9;margin:0}}main{{max-width:1180px;margin:auto;padding:32px}}h1{{margin:0}}small{{color:#52687a}}a{{color:#176ca3}}.cards{{display:flex;gap:16px;margin:24px 0}}.card{{background:white;padding:20px;flex:1;border-top:4px solid #247ba0;border-radius:6px}}.card b{{font-size:32px;display:block}}.card span{{color:#52687a}}section{{background:white;padding:24px;margin:20px 0;border-radius:8px}}table{{border-collapse:collapse;width:100%;font-size:14px}}th,td{{padding:10px;text-align:left;border-bottom:1px solid #dce3ea}}th{{background:#edf3f8}}.notice{{border-left:5px solid #b87a15;padding-left:18px}}figure{{margin:20px 0}}img{{max-width:100%;height:auto}}figcaption{{font-size:13px;color:#52687a}}@media(max-width:600px){{.cards{{flex-wrap:wrap}}.card{{min-width:35%}}main{{padding:12px}}section{{padding:12px}}}}</style>
<main><small>GSE222318 · AZ-AT3 · 单供体 · 2026-10-20 · 本机交付</small><h1>CD8富集群的 RNA 状态与 TCR 共享</h1>
<p>已完成计算与本机核验。观察到扩增和跨状态共享；尚未确认 stem-like/Tpex 到效应/耗竭的方向关系。</p>{cards}
<p><a href="reports/RESULTS.md">完整结果</a> · <a href="reports/METHODS.md">方法与原文</a> · <a href="reports/METHOD_REUSE_AND_CHANGES.csv">代码复用与改动</a> · <a href="README.md">复现与文件目录</a> · <a href="receipts/INDEPENDENT_LOCAL_QA.json">194项核验</a></p>
<section><h2>分母</h2><p>6,030 RNA → 4,711 QC → 4,484 singlet → 1,331 CD8富集 → 849可靠配对。482个无可靠配对的CD8富集细胞仍在RNA分母。111个扩增克隆涉及484个配对细胞，最大克隆35细胞。</p>{ht}
<p><a href="tables/ALL_RNA_EXCLUSION_LEDGER.csv">6030行去向台账</a> · <a href="tables/CD8_STATE_TCR_COVERAGE.csv">状态覆盖表</a> · <a href="tables/PAIRED_CD8_CLONES.csv">完整配对克隆表</a></p></section>
<section class="notice"><h2>TCF7不能直接等同干样/Tpex</h2><p>TCF7检出348细胞；232个有可靠配对，涉及170克隆，51个跨RNA状态。10个克隆同时含C0中的TCF7检出细胞和C2细胞；18个同时含C2中的TCF7检出细胞和C0细胞。两组可重叠，不代表两个分化方向。</p>
<p>C0为GZMB/GNLY富集，C2为TNFRSF9/PDCD1活化/检查点状态，均不等同功能已验证的效应/耗竭身份。没有定义独立stem-like/Tpex簇。C3只有28 RNA/20配对细胞，需保留小分母和混合注释限制。</p>
<a href="tables/REPORT_MARKER_CODETECTION_CLONE_SUMMARY.csv">检出模式汇总</a> · <a href="tables/REPORT_MARKER_CODETECTION_STATE_SHARING.csv">逐组共享成员</a></section>
<section><h2>主要图件</h2>{gallery}</section>
<section><h2>证据边界</h2><p>单患者、单组织；无疾病组检验，无迁移/分化方向或抗原特异性推断。原VDJ Q30限制保留。STARTRAC-expa为克隆集中程度，tran为跨状态共享熵，非转变速率；migration不适用。</p>
<p>原冻结45文件与官方源81文件SHA不变；14对PNG/PDF检查通过。接口与路径修复保留原日志，未重跑RNA模型。<a href="reports/TECHNICAL_REPAIRS.md">修复记录</a> · <a href="receipts/REMOTE_ARTIFACT_MANIFEST.json">远端对象哈希</a></p></section></main></html>"""
(T/"INDEX.html").write_text(doc,encoding="utf-8")
# Copy exact report-side scripts for reproducibility; do not change executed server copies.
for name in ["gse222318_downstream_local_qa.py","gse222318_downstream_report_tabulation.py","gse222318_downstream_build_report.py"]:
    shutil.copy2(R/"scripts/governance"/name,T/"code"/name)
print(json.dumps({"status":"REPORT_WRITTEN","index":str(T/"INDEX.html"),"report":str(T/"reports/RESULTS.md")}))

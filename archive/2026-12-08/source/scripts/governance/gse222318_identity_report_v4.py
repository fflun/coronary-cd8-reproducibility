"""Generate readable UTF-8 report from completed, checked results only."""
from pathlib import Path
import pandas as pd,json,html
root=Path(__file__).resolve().parents[2]/"results/HUMAN_GSE222318_AZ_AT3_CD8_IDENTITY_STATE_TCR_02_v1"
t=root/"tables"
z=pd.read_csv(t/"IDENTITY_STATE_TCR_JOIN.csv");s=pd.read_csv(t/"SET_SUMMARY.csv")
cov=pd.read_csv(t/"STATE_COVERAGE.csv");sh=pd.read_csv(t/"SHARING_VS_CLONE_SIZE_NULL.csv")
qa=json.loads((root/"receipts/FINAL_QA.json").read_text())
rc=json.loads((root/"receipts/TCR_COMPLETE.json").read_text())
ref=json.loads((root/"receipts/ENVIRONMENT_REFERENCE_PASS.json").read_text())
assert qa["status"]==rc["status"]==ref["status"]=="PASS"
def md(df):
    cols=list(df.columns);rows=["| "+" | ".join(cols)+" |","|"+"|".join(["---"]*len(cols))+"|"]
    for row in df.fillna("NA").itertuples(index=False,name=None):rows.append("| "+" | ".join(str(v) for v in row)+" |")
    return "\n".join(rows)
d=z[z.in_original_1331].groupby("old_state").agg(
    RNA=("cell","size"),strict=("strict_CD8","sum"),broad=("broad_CD8","sum"),
    CD4_conflict=("CD4_multimarker_conflict","sum"),gamma_delta_conflict=("gamma_delta_conflict","sum"),
    UMI_median=("nCount_RNA","median")).reset_index()
d.to_csv(t/"V1_STATE_IDENTITY_SUMMARY.csv",index=False)
conf=z.groupby("identity_status").agg(cells=("cell","size"),UMI_median=("nCount_RNA","median"),
    main_delta_median=("main_delta_next","median"),fine_delta_median=("fine_delta_next","median"))
conf.to_csv(t/"IDENTITY_CONFIDENCE_SUMMARY.csv")
pd.crosstab(z[z.in_original_1331].old_state,z[z.in_original_1331].fine_label).to_csv(t/"V1_STATE_RAW_FINE_REFERENCE_CROSSTAB.csv")
z[z.stemlike_operational_candidate].to_csv(t/"OPERATIONAL_CANDIDATES_15_CELLS.csv",index=False)
refstate=z[z.strict_CD8].groupby("reference_state").agg(RNA=("cell","size"),paired=("paired","sum")).reset_index()
selected=s[["set","RNA_cells","paired_cells","clones","expanded_cells","cross_state_clones"]]
small=cov[~cov.eligible][["set","state","RNA_cells","paired_cells"]]
candidate_note=("未达到预先规定的30 RNA/20配对细胞下限，已停止候选组推断。"
                if rc["candidate_group_inference"]=="STOP_INSUFFICIENT_CANDIDATES" else
                "达到预先规定的30 RNA/20配对细胞下限，仅开展单供体条件下的描述性分析。")
text=f"""# AZ-AT3 CD8身份、状态与TCR核查结果

**已验证**：对原2,190个T/NK审查池细胞完成独立Monaco参考预测和多marker核查。strict CD8为{int(z.strict_CD8.sum())}，broad为{int(z.broad_CD8.sum())}；strict中{int((z.strict_CD8 & z.in_original_1331).sum())}来自原1,331候选池，{int((z.strict_CD8 & ~z.in_original_1331).sum())}来自该池外的同一样本T/NK审查细胞。未重新聚类或覆盖v1。

多基因stem-like操作性候选为{rc["candidate_RNA"]} RNA细胞、{rc["candidate_paired"]}可靠配对细胞。{candidate_note}候选只表示预设memory/checkpoint共同特征，**不等于已验证Tpex、自我更新、耗竭功能或肿瘤抗原反应**。

**待验证**：组织内真实功能、抗原特异性、分化方向和跨供体可推广性。健康血液参考及RNA表达不能代替上述验证。**计划**：交回统筹审阅，不自动追加新供体、重定义阈值或扩大科学范围。

## 原C0–C3身份核查

{md(d)}

strict要求main/fine剪枝后预测均支持CD8、至少2个T marker和2个CD8 marker检出，且无冻结CD4/γδ多marker冲突；broad保留未剪枝CD8预测和T证据。逐细胞表保留原始/剪枝标签、delta.next和不确定原因。delta.next是预测诊断量，不是校准概率；不把未纳入strict者一概称为非CD8。

原作者metadata没有细胞类型或状态字段。2,190审查池与原作者条码精确一对一匹配，1,331原候选同样匹配。没有伪造作者标签交叉验证；细节见独立核查目录。

strict集合的参考状态如下；本次未得到strict naive CD8标签。

{md(refstate)}

C0/C1/C2/C3分别保留116/103/97/10个strict细胞，说明“1,331个均为高可信CD8”的旧解释不成立。C1仍有103个满足严格规则的细胞，不能把整个C1改称CD4；C3只有10个strict细胞，不进入状态比较。原标签和结果保留用于敏感性对照。

原1,331细胞的细分类参考预测包含Vδ2 γδ T、MAIT及CD4亚型；这些是参考相似性标签，不能单独当作污染已证实。main/fine不一致、剪枝和marker不足也会排除strict，因此其余细胞不等于已确认非CD8。完整原始/剪枝预测及多marker证据均保留；本次不能据此重定义新的母群阈值。

## 克隆与v1对照

{md(selected)}

每个集合内重新计算克隆大小。original_v1应精确复现1,331 RNA / 849配对 / 476克隆 / 484扩增细胞 / 82跨状态克隆。集合间数量变化首先反映母集变化，不能据此声称克隆生物学发生改变。original_v1与strict_in_v1使用原C0–C3；strict_all/broad_all使用Monaco四类CD8状态，两个问题分别报告。

{md(sh[["set","stateA","stateB","shared","null_mean","null_q025","null_q975","observed_to_null"]].round(3))}

条件null来自官方STARTRAC的200次clone.id置换，保持克隆大小和状态细胞数，用于对照既定母集中的混合程度。它不是供体级显著性检验，也不能证明分化障碍、方向或抗原共享。官方原始p值保留在表中，有限置换可能出现0，不解释为真实概率为零。另保留100次各状态等细胞数抽样；实际抽样数在表与图中标明。

未达到30 RNA/20配对细胞门槛的状态仅保留覆盖描述：

{md(small)}

## 参考来源与方法

实际参考为官方Monaco `{ref["reference_version"]}` Gypsum对象：{ref["rows"]}基因×{ref["columns"]}参考样本，10主类、29细类。用户下载H5加公开Library小组件，共9个文件在本机和服务器逐一符合官方大小/MD5。离线复用celldex的官方对象读取部分，只将联网缓存获取替换为完整本地目录。未使用legacy partial；未改变表达矩阵、标签或模型参数。

参考RDS SHA256为`{ref["reference_sha256"]}`。完整参考离线预检于`{ref["time_UTC"]}`通过后，才启动真实RNA预测。原Gypsum慢速/403、legacy截断及Windows扩展属性接口失败均保留；它们不作为成功计算证据。原始RNA和TCR脚本保持不变，实际执行路径见METHODS.md。

复用Seurat 5.5.1处理对象、原DoubletFinder/QC和TCR桥接；SingleR 2.12.0、celldex 1.20.0在任务私有环境；STARTRAC 0.1.0固定官方commit及原接口适配。细胞状态面板是本项目预先规定的操作性多基因面板，不能称为论文作者精确signature。详见METHODS.md及代码差异。

## 质量与复现

导出核查修复：单状态对时`vapply`自动降维，最初汇总错误地重复第1次置换值。已从原STARTRAC对象重新提取全部200次，明确200×状态对数的矩阵形状；四组均有200个不同clone.id分配并保持克隆/状态大小。只纠正strict_all/broad_all的共享null汇总；原对象MD5、RNA标签和模型参数不变，旧表保留在export_correction_01。完整修复回执为PERMUTATION_EXPORT_CORRECTION.json，不把导出错误归因于原STARTRAC算法。

本地QA：{qa["status"]}，{len(qa["checks"])}项检查；原v1改变文件{len(qa["old_changes"])}。输出逐细胞身份/状态/克隆表、置换和抽样原始表，以及PNG/PDF图。合成预检与真实分析分开记录。没有重跑Cell Ranger、追溯Q30或上传非公开研究文件；原VDJ质量限制保留。

来源：[Monaco官方函数](https://github.com/SingleR-inc/celldex/blob/master/R/MonacoImmuneData.R)、[官方迁移脚本](https://raw.githubusercontent.com/SingleR-inc/celldex/master/scripts/monaco_immune/2024-02-26.Rmd)、[SingleR诊断](https://bioconductor.org/books/3.21/SingleRBook/annotation-diagnostics.html)、[STARTRAC官方代码](https://github.com/Japrin/STARTRAC)、[同研究原文](https://pubmed.ncbi.nlm.nih.gov/38987092/)。
"""
(root/"reports/RESULTS.md").write_text(text,encoding="utf-8")
body='<h1>AZ-AT3 CD8身份、状态与TCR核查</h1><p><a href="reports/RESULTS.md">中文结果</a> · <a href="reports/METHODS.md">方法</a> · <a href="tables/RNA_IDENTITY_STATE_FROZEN.csv">逐细胞身份与状态</a> · <a href="independent_evidence_01/RESULTS.md">原标签与多marker核查</a></p>'
body+=f"<p>strict CD8 {int(z.strict_CD8.sum())}；broad {int(z.broad_CD8.sum())}；操作性候选 {rc['candidate_RNA']} RNA / {rc['candidate_paired']}配对。{candidate_note}</p>"
body+=selected.to_html(index=False)
for p in sorted((root/"figures").glob("*.png")):
    body+=f'<figure><img src="figures/{p.name}"><figcaption>{html.escape(p.stem)}</figcaption></figure>'
body+="<h2>完整结果文本</h2><pre>"+html.escape(text)+"</pre>"
(root/"INDEX.html").write_text('<!doctype html><html lang="zh-CN"><meta charset="utf-8"><title>AZ-AT3 CD8核查</title><style>body{max-width:1100px;margin:30px auto;font:16px/1.7 system-ui;color:#172b4d}img{max-width:100%}table{border-collapse:collapse}td,th{padding:8px;border:1px solid #ddd}pre{white-space:pre-wrap;font-family:inherit}</style>'+body+"</html>",encoding="utf-8")
print("REPORT_WRITTEN_UTF8")

from pathlib import Path
import pandas as pd,json,html,hashlib
root=Path(__file__).resolve().parents[2]/"results/HUMAN_GSE222318_AZ_AT3_CD8_IDENTITY_STATE_TCR_02_v1";t=root/"tables"
z=pd.read_csv(t/"IDENTITY_STATE_TCR_JOIN.csv");s=pd.read_csv(t/"SET_SUMMARY.csv");cov=pd.read_csv(t/"STATE_COVERAGE.csv");sh=pd.read_csv(t/"SHARING_VS_CLONE_SIZE_NULL.csv");qa=json.loads((root/"receipts/LOCAL_QA.json").read_text());rc=json.loads((root/"receipts/TCR_COMPLETE.json").read_text())
def md(df):
 cols=list(df.columns);rows=['| '+' | '.join(cols)+' |','|'+'|'.join(['---']*len(cols))+'|']
 for row in df.fillna('NA').itertuples(index=False,name=None):rows.append('| '+' | '.join(str(v)for v in row)+' |')
 return '\n'.join(rows)
d=z[z.in_original_1331].groupby('old_state').agg(RNA=('cell','size'),strict=('strict_CD8','sum'),broad=('broad_CD8','sum'),CD4_conflict=('CD4_multimarker_conflict','sum'),gamma_delta_conflict=('gamma_delta_conflict','sum'),UMI_median=('nCount_RNA','median')).reset_index();d.to_csv(t/'V1_STATE_IDENTITY_SUMMARY.csv',index=False)
conf=z.groupby('identity_status').agg(cells=('cell','size'),UMI_median=('nCount_RNA','median'),main_delta_median=('main_delta_next','median'),fine_delta_median=('fine_delta_next','median'));conf.to_csv(t/'IDENTITY_CONFIDENCE_SUMMARY.csv')
selected=s[['set','RNA_cells','paired_cells','clones','expanded_cells','cross_state_clones']]
small=cov[~cov.eligible][['set','state','RNA_cells','paired_cells']]
text=f"""# AZ-AT3 CD8身份—状态—TCR验证结果

## 结论与证据等级

**已验证**：在既有2,190个T/NK审阅细胞上完成独立Monaco参考的SingleR注释与多marker核验；严格CD8共{int(z.strict_CD8.sum())}个，宽集合{int(z.broad_CD8.sum())}个。严格集合中{int((z.strict_CD8 & z.in_original_1331).sum())}个来自旧1,331候选池，另{int((z.strict_CD8 & ~z.in_original_1331).sum())}个来自同一样本原T/NK审阅池。没有重新聚类或更改旧标签。

预先规定的多基因stem-like操作性候选为{rc['candidate_RNA']}个RNA、{rc['candidate_paired']}个可靠配对；状态：`{rc['candidate_group_inference']}`。候选条件只能描述memory/checkpoint共同信号，不能认证Tpex、功能性干性或肿瘤抗原反应。

**待验证**：组织内真实细胞身份、干性/耗竭功能、抗原特异性及分化方向；健康血液参考与RNA稀疏性不能消除这些限制。**计划**：本轮已结束，不自动追加新供体、重聚类或更换阈值。

## 身份：原C1/C3问题如何处理

{md(d)}

严格CD8要求main/fine剪枝后预测一致、至少2个T marker、至少2个CD8相关marker，且无预设CD4/γδ多marker冲突。宽集合保留未剪枝CD8预测及T证据，不宣称纯度。所有逐细胞原始/剪枝标签、delta.next、分数与理由均保留。单独的CD8A/CD8B阳性、CD4阴性或αβ配对均不是独立身份依据。严格门可能偏向高检测深度；未纳入细胞应表述为本规则证据不足，不一概称非CD8。

原作者metadata仅有样本、疾病及QC字段，无作者细胞状态标签，因此没有伪造作者标签交叉表。本轮交叉表为旧簇×参考预测；参考不含AZ-AT3，且不是原作者标签复现。

## 克隆关联与原v1对照

{md(selected)}

每个集合内重算克隆大小；原v1复算应为1331 RNA / 849配对 / 476克隆 / 484扩增细胞 / 82跨状态克隆。严格集合数量变化主要反映母集和身份证据门变化，不能称克隆生物学发生改变。original_v1及strict_in_v1沿用C0–C3；strict_all/broad_all用Monaco四类CD8状态，两种问题不混合。

{md(sh[['set','stateA','stateB','shared','null_mean','null_q025','null_q975','observed_to_null']].round(3))}

以上null为官方STARTRAC患者内200次clone.id置换，固定克隆大小和状态数，检验“在此细胞母集下任意混合”背景。观察值相对null较小表示更多状态集中，不能反推分化障碍；共享本身也不证明向某状态转化。原始官方经验p只供审计，无供体级显著性陈述、无多次调参。本轮另以100次各状态等量细胞抽样检查观测共享对细胞数的依赖，详见图7和BALANCED_SAMPLING.csv。

不进入置换/等量抽样的小状态（仍保留计数）：

{md(small)}

## 可复用方法与边界

- 复用旧Seurat 5.5.1对象、QC/DoubletFinder、原TCR桥接与STARTRAC 0.1.0固定官方源码。新增SingleR 2.12.0、celldex 1.20.0及Monaco 2024-02-26；依赖只入任务私有库。
- Monaco/SingleR用于CD4/CD8/NK/MAIT/γδ等竞争身份检查，不用于组织Tpex鉴定。保留全部参考分数和不确定性；不同参考预测不是蛋白实验验证。
- 借鉴同队列免疫论文PMID38987092的保守CD8状态与单患者STARTRAC思路；未核实其完整代码仓库，不把本项目适配脚本称原作者代码。六个程序是文献背景支持的人工整理敏感性面板，不声称原论文精确签名。
- Gattinoni 2011（PMID21926977）用于naive/memory竞争解释；Siddiqui 2019（PMID30635237）用于memory与checkpoint共同证据思路。其蛋白、抗原及功能背景不能由本次RNA共表达替代。
- 固定种子222320，AddModuleScore 24bins/100controls；RNA标签先锁定，之后才连接TCR。4CPU/32GB上限，主链单核以保持小对象/固定随机序列，避免重复加载及嵌套超配。

## 交付与验证

本地QA状态{qa['status']}，{len(qa['checks'])}项计数/集合/置换/保全/图件检查；旧v1文件改动数{len(qa['old_changes'])}。7组PNG/PDF图件、逐细胞证据表、克隆表、null和抽样原始表可复核。合成预检与真实预测分别记录；原输入SHA、环境、版本、安装来源和失败/修复记录在receipts、preflight、logs。未重跑Cell Ranger、未追溯Q30、未上传非公开文件。原VDJ质量限制仍保留。

关键来源：[Monaco官方数据函数](https://github.com/SingleR-inc/celldex/blob/master/R/MonacoImmuneData.R)、[SingleR诊断](https://bioconductor.org/books/3.21/SingleRBook/annotation-diagnostics.html)、[STARTRAC](https://github.com/Japrin/STARTRAC)、[同队列免疫论文](https://pubmed.ncbi.nlm.nih.gov/38987092/)、[Gattinoni](https://pubmed.ncbi.nlm.nih.gov/21926977/)、[Siddiqui](https://pubmed.ncbi.nlm.nih.gov/30635237/)。
"""
(root/'reports/RESULTS.md').write_text(text,encoding='utf-8')
body='<h1>AZ-AT3 CD8身份—状态—TCR验证</h1><p><a href="reports/RESULTS.md">中文完整结果</a> · <a href="reports/PREEXECUTION_METHOD_DETAILS.md">方法与限制</a> · <a href="tables/RNA_IDENTITY_STATE_FROZEN.csv">逐细胞身份证据</a> · <a href="tables/SET_SUMMARY.csv">集合与克隆摘要</a></p>'
body+=f'<p>严格CD8 {int(z.strict_CD8.sum())}；宽集合 {int(z.broad_CD8.sum())}；操作性候选 {rc["candidate_RNA"]} RNA / {rc["candidate_paired"]} 配对。候选状态：{html.escape(rc["candidate_group_inference"])}。未认证Tpex或因果方向。</p>'+selected.to_html(index=False)
for p in sorted((root/'figures').glob('*.png')):body+=f'<figure><img src="figures/{p.name}"><figcaption>{html.escape(p.stem)}</figcaption></figure>'
body+='<h2>完整报告文本</h2><pre>'+html.escape(text)+'</pre>'
(root/'INDEX.html').write_text('<!doctype html><html lang="zh-CN"><meta charset="utf-8"><title>AZ-AT3 CD8核验</title><style>body{max-width:1100px;margin:30px auto;font:16px/1.7 system-ui;color:#172b4d}img{max-width:100%}table{border-collapse:collapse}td,th{padding:8px;border:1px solid #ddd}pre{white-space:pre-wrap;font-family:inherit}</style>'+body+'</html>',encoding='utf-8')
print('REPORT_WRITTEN')

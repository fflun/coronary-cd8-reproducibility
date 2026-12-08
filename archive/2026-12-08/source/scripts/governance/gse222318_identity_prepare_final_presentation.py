"""Presentation-only changes, no new cell definition or scientific model."""
from pathlib import Path
root=Path(__file__).resolve().parents[2];sdir=root/"scripts/governance"
s=(sdir/"gse222318_identity_figures.py").read_text(encoding="utf-8")
s=s.replace('for k,d in z.groupby(key,dropna=False):ax.scatter(d[coords[0]],d[coords[1]],s=5,alpha=.65,label=str(k))',
'''for i,(k,d) in enumerate(z.groupby(key,dropna=False)):
  label="Outside original 1331" if pd.isna(k) else str(k)
  ax.scatter(d[coords[0]],d[coords[1]],s=5,alpha=.65,label=label,color=plt.get_cmap("tab20")(i))''')
(sdir/"gse222318_identity_figures_v2.py").write_text(s,encoding="utf-8")
s=(sdir/"gse222318_identity_report_v3.py").read_text(encoding="utf-8")
s=s.replace('receipts/LOCAL_QA.json','receipts/FINAL_QA.json')
s=s.replace('conf.to_csv(t/"IDENTITY_CONFIDENCE_SUMMARY.csv")',
'''conf.to_csv(t/"IDENTITY_CONFIDENCE_SUMMARY.csv")
pd.crosstab(z[z.in_original_1331].old_state,z[z.in_original_1331].fine_label).to_csv(t/"V1_STATE_RAW_FINE_REFERENCE_CROSSTAB.csv")
z[z.stemlike_operational_candidate].to_csv(t/"OPERATIONAL_CANDIDATES_15_CELLS.csv",index=False)
refstate=z[z.strict_CD8].groupby("reference_state").agg(RNA=("cell","size"),paired=("paired","sum")).reset_index()''')
s=s.replace('## 克隆与v1对照',
'''strict集合的参考状态如下；本次未得到strict naive CD8标签。

{md(refstate)}

C0/C1/C2/C3分别保留116/103/97/10个strict细胞，说明“1,331个均为高可信CD8”的旧解释不成立。C1仍有103个满足严格规则的细胞，不能把整个C1改称CD4；C3只有10个strict细胞，不进入状态比较。原标签和结果保留用于敏感性对照。

原1,331细胞的细分类参考预测包含Vδ2 γδ T、MAIT及CD4亚型；这些是参考相似性标签，不能单独当作污染已证实。main/fine不一致、剪枝和marker不足也会排除strict，因此其余细胞不等于已确认非CD8。完整原始/剪枝预测及多marker证据均保留；本次不能据此重定义新的母群阈值。

## 克隆与v1对照''')
s=s.replace('本地QA：',
'''导出核查修复：单状态对时`vapply`自动降维，最初汇总错误地重复第1次置换值。已从原STARTRAC对象重新提取全部200次，明确200×状态对数的矩阵形状；四组均有200个不同clone.id分配并保持克隆/状态大小。只纠正strict_all/broad_all的共享null汇总；原对象MD5、RNA标签和模型参数不变，旧表保留在export_correction_01。完整修复回执为PERMUTATION_EXPORT_CORRECTION.json，不把导出错误归因于原STARTRAC算法。

本地QA：''')
(sdir/"gse222318_identity_report_v4.py").write_text(s,encoding="utf-8")
print("FIGURES_V2_AND_REPORT_V4_PREPARED")

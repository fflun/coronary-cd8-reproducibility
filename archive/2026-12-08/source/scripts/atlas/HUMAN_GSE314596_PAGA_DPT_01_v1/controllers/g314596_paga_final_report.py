"""Generate the completion report only after actual execution and checks finish."""
from pathlib import Path
import json,itertools
import pandas as pd
from g314596_paga_control import W,REMOTE,put,progress
A=W/'remote/analysis';T=W/'tables'
server=json.loads((A/'receipt.json').read_text());assert server['qc_fail']==0 and json.loads((A/'exit.json').read_text())['exit']==0
ind=json.loads((W/'receipts/independent_numeric_checks.json').read_text());assert ind['status']=='PASS' and ind['combinations_checked']==6
assert json.loads((W/'remote/diagnostics/receipt.json').read_text())['status']=='READONLY_GRAPH_DIAGNOSTICS_PASS'
summary=pd.read_csv(T/'independent_candidate_DPT_summary.csv');corr=pd.read_csv(T/'independent_six_combination_concordance.csv');states=pd.read_csv(T/'state_DPT_summary.csv');wins=pd.read_csv(T/'window_information_summary.csv');roots=pd.read_csv(A/'roots.csv');mix=pd.read_csv(W/'remote/diagnostics/state_pair_patient_support.csv');dpt=pd.read_csv(A/'k15/root2/all13330_dpt.csv');cl=dpt.cluster
def table(df):
    h='|'+'|'.join(map(str,df.columns))+'|\n|'+'|'.join(['---']*len(df.columns))+'|\n'
    return h+'\n'.join('|'+'|'.join(map(str,row))+'|' for row in df.itertuples(index=False,name=None))
med=summary[summary.group.isin(['A','B'])].pivot(index='combo',columns='group',values='median').reindex([f'k{k}_root{r}' for k,r in itertools.product([15,30],[1,2,3])]).reset_index();med['A_minus_B']=med.A-med.B
for c in ['A','B','A_minus_B']:med[c]=med[c].map(lambda x:f'{x:.6f}')
primary=states[states.combo=='k15_root2'].copy();primary['median']=primary['median'].map(lambda x:f'{x:.4f}');primary['maximum']=primary['maximum'].map(lambda x:f'{x:.4f}')
path=pd.read_csv(A/'k15/paths.csv')[['path_id','nodes']]
path_support=[]
for k in [15,30]:
    pp=pd.read_csv(A/f'k{k}/paths.csv')
    for z in pp.itertuples():
        nodes=list(map(int,z.node_ids.split(',')))
        for s,t in zip(nodes[:-1],nodes[1:]):
            lo,hi=sorted([s,t]);v=mix[(mix.k==k)&(mix.source==lo)&(mix.target==hi)].iloc[0]
            path_support.append(dict(k=k,path=z.path_id,source=lo,target=hi,within_patient_edges=int(v.within_patient_edges),patients=int(v.patients_with_within_patient_edge)))
pd.DataFrame(path_support).to_csv(T/'selected_path_edge_patient_support.csv',index=False)
chosen=pd.DataFrame(path_support).drop_duplicates(['k','source','target'])
receipts=[json.loads((A/f'k{k}/root{r}/numeric_receipt.json').read_text()) for k,r in itertools.product([15,30],[1,2,3])]
layouts=[json.loads((W/f'layout_v3/k{k}_root{r}/layout_receipt.json').read_text()) for k,r in itertools.product([15,30],[1,2,3])]
primarywin=wins[wins.combo=='k15_root2']
rootbrief=roots[['root','patient','cluster','target_quantile','cell_key']]
text=f'''# GSE314596 PAGA/DPT 实证交付 v1

**HUMAN-GSE314596-PAGA-DPT-01：EXECUTION COMPLETE / INDEPENDENT CHECKS PASS / AWAITING CONTROLLER REVIEW。**

本次完成的是 **GSE314596 冻结 13,330 个 CD8、26 个研究内样本/患者单位、11 个状态，A=1,295、B=1,624**，不是旧 GSE253903 的 2,698 细胞任务。原服务器任务持续运行至退出 0，没有因上下文误答重复启动。

## 重要结果

1. **两种 k 均为完整 13,330 细胞单一连通分量**；C6 的 1,435 个 naive/Tcm-like 细胞完整保留，六组合逐细胞 DPT 均有限，无排除、无跨分量强行补值。两 k 得到相同十条选定拓扑路径，多数经过未解析的 C4。
2. **六组合排序具有参数稳定性，但没有验证分化方向。** 两两 Spearman 为 {corr.spearman.min():.4f}–{corr.spearman.max():.4f}。预定主组合 k15/root2 的 A/B DPT 中位数为 0.032200/0.028918；六组合均 A 略高于 B。不能照搬旧队列的早晚解释，也没有做显著性或临床检验。
3. **当前 DPT 轴的长尾由 C8 主导。** 主组合 C8（199 细胞、24 样本）中位数约 0.4149、最大 1；其余状态最大值仅约 0.1203。C8 仍为 conventional_CD8_background_unresolved，不能直接命名为终末命运。不是仅一个患者贡献该状态，也没有据此删除它。
4. **九条路径右端仍是 C6。** 除 C6→C8 外，主组合其余九条路径最大 DPT 的细胞都属于 C6；C6→C0/C1/C3 的状态中位 DPT 也不沿拓扑顺序单调。因此，曲线最右端的 memory/Tpex/CD127 升高不能被读成目标状态获得这些身份。拓扑路径、DPT 排序和生物方向必须分开。
5. **稀疏窗口是实测限制。** 主组合九条非 C8 路径各有 83/96 个空窗口；C8 路径有 2 个空窗口、47 个正分母但 n<10 的窗口。100% 比例可能来自极小分母，所有分母/患者数/NA 保留，不将之解释为候选扩增。

这套迁移实现能支持冻结入口内的结构和表达描述，**没有建立清晰、可作生物命运推断的连续分化轨迹**；也没有通过本分析否定候选状态的生物学意义。未调参、换根或删状态来获得更理想图形。

## 六组合、根和实际图

{table(med)}

表内为各组细胞的描述性中位 DPT，无 P 值或独立患者效应估计。全部组分位数见 `tables/independent_candidate_DPT_summary.csv`。

{table(rootbrief)}

三根按原非离群 DC 分位规则选出，跨 k 使用同一条码；没有按 A/B 分离效果选根。选后技术旁注：三根全属 C6；root1 为 C 层、root2/3 为 U 层，未使用标签选根；root2 为 944 UMI、539 features，冻结 memory 程序分数约 0.4735。C6 的宽注释与这个几何选根规则，不等于已获得高置信纯 naive 起点。技术值完整保存在 `root_technical_context.csv`，没有事后替换。

{table(path)}

PAGA 边为无方向连接权重，不是转移概率或 P 值。C4 未解析枢纽、C8/C10 背景未解析状态保留。两 k 的全部 55 个状态对权重均交付，0.05/0.10 仅作画图阈值。选定路径的边有 {int(chosen.patients.min())}–{int(chosen.patients.max())} 个患者单位的同患者边支持；其中 C6–C4 在 k15/k30 分别为 19/22 个患者单位。C0–C7 的同患者邻接比例在 k15 为52.1%–63.0%，k30为47.7%–58.3%，说明当前图保留明显的患者来源结构，不能声称批次效应已消除；这些比例本身也不能区分技术与真实个体差异。边支持来自全图摘要，不是逐患者独立重建轨迹或独立方向证据。详见 `selected_path_edge_patient_support.csv` 及 `remote/diagnostics/`。

## 表达与图件

六程序、固定 61 基因、PD1/CD127/CD38/CD95 四蛋白均在十条路径、六组合、raw/Z/min–max 三尺度完整保留。六组合 LOESS 不可计算项总数 {sum(r['loess_not_evaluable'] for r in receipts)}；没有筛掉不合预期曲线。前三 RNA 程序复用本队列冻结 midrank 分数，后三程序沿用旧 PAGA 的平均 ln(1+CP10K)，不是前次 ADT 报告同名 midrank 值。蛋白仅叠加显示，未进入建图、选根或路径。

473/480 个固定符号精确映射；7 个未匹配不填零、不临时改名，不能解释成基因生物学缺失。MYC 面板 196/200、central-memory 203/206，其余程序完整；61 展示基因全保留。所有基因以全 33,538 基因 UMI 作分母。

推荐先读 `figures/GSE314596_PRIMARY_READOUT_v2.pdf`（24 页），包含两 k 连接矩阵、六组合分布/一致性、窗口覆盖、排序限制及十路径 RNA/蛋白主图。完整六份排版图册各 {layouts[0]['pages']} 页、合计 {sum(x['pages'] for x in layouts)} 页，在 `layout_v3/`。原始 PDF 和全部原生热图 CSV 在 `remote/analysis/k*/root*/` 保留；排版只重绘保存值，全部原 PDF SHA 验证不变。

原生热图按“路径状态顺序→状态内 DPT”排列，50 细胞移动平均，横轴不是全局单调时间。完整曲线与窗口原始数值可用于核查，重叠路径/窗口不能当独立样本。

## 核验与最小适配

- 原服务器执行检查 {server['qc_pass']} 项通过；六组合退出 0，旧冻结对象与全 RNA 计数 SHA 不变。
- 独立输入 18 项、图/根 40 项、展示值 73 项、六组合数值 {ind['checks']} 项通过；全入口 ln(1+CP10K) 最大误差约 6.22e−15。六组合共 5,760 窗口逐项重数，复核 A/B 比例和患者分母；KDE 组内积分、三尺度线性一致性和秩相关通过。720 份原生热图数值表另核排序、50细胞平均DPT/组别与三尺度线性一致性。
- 路径/根使用另写实现核查；DPT 仍是成熟 Scanpy 实现，没有声称独立重写整个算法。所有文件传输有 SHA 检查，科学输出清单与本地交付校验另存。
- 保留 PCA30、k15/30、三根分位、diffmap15/DPT10、显示阈值、窗口及 LOESS。仅更换实际队列输入/11 状态/新根/真实路径，并加入既有蛋白展示。固定状态来自旧 Harmony 分区，新图来自冻结 atlas PCA；未重聚类或声称本次重新消除批次。
- 配置 `root_rule` 说明字符串的 DC1 文本替换错误已另存补正；执行表达式及三根复现不受影响。预检期接口/换行/循环边界修复留痕；真实分析只运行一次，冻结参数不改。

[方法、引用与解释边界](METHODS_AND_INTERPRETATION_BOUNDARIES.md)、[配置说明补正](CONFIG_TEXT_ERRATUM.md)、`actual_analysis_minimal.diff` 和 `tables/minimal_adaptation_sources.csv` 给出完整适配依据。PAGA/Scanpy 官方方法支持在新数据的图和指定根上计算；Cai 的研究内分支定根例子支持根/路径随子集确定，不是本队列生物方向验证。

服务器完整对象与原始输出：`{REMOTE}`。本地完整交付见上级 `README.md` 与 `DELIVERY_MANIFEST.csv`。无权限或连接阻碍；本任务止于结构/表达描述和交付，未开展新临床、DE、velocity、TCR/ATAC 或下一阶段分析。
'''
(W/'reports/GSE314596_PAGA_DPT_EVIDENCE_REPORT.md').write_text(text,encoding='utf8')
progress('完成报告按实际六组合、检查和图册生成；结论保持描述性，不宣称分化方向。');print('REPORT_READY')

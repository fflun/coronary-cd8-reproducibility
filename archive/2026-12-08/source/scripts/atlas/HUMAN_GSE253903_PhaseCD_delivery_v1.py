"""Independent arithmetic readback and deterministic report packaging, no new analysis."""
from pathlib import Path
import json, hashlib
from datetime import datetime, timezone
import numpy as np
import pandas as pd
from PIL import Image

ROOT=Path(__file__).resolve().parents[2]
B='HUMAN-GSE253903-CD8-ENTRY-STATE-01'; P=B+'_PhaseCD_'; PB=B+'_PhaseB_'
T=ROOT/'results/tables'; R=ROOT/'results/HUMAN_GSE253903_CD8_ENTRY_STATE_01_v1/phase_cd_run01'
REPORT=ROOT/'reports'; checks=[]
def check(name,ok,detail=''):
    checks.append(dict(check=name,status='PASS' if bool(ok) else 'FAIL',detail=str(detail)))
    if not ok:raise RuntimeError(name+': '+str(detail))
def read(suffix):return pd.read_csv(T/(P+suffix),keep_default_na=False)
def write(name,text):
    path=REPORT/(P+name+'.md')
    if path.exists():raise FileExistsError(path)
    path.write_text(text,encoding='utf-8');return path
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def md(d):
    d=d.copy().fillna('NA'); cols=list(d.columns)
    rows=['|'+'|'.join(cols)+'|','|'+'|'.join(['---']*len(cols))+'|']
    for row in d.itertuples(index=False,name=None):rows.append('|'+'|'.join(str(x).replace('|','/').replace('\n',' ') for x in row)+'|')
    return '\n'.join(rows)

core=read('core_cell_scores_and_layers.csv.gz').set_index('cell_key',drop=False)
ext=read('extended_cell_program_scores.csv.gz').set_index('cell_key',drop=False)
inp=pd.read_csv(T/(PB+'extended_canonical_cell_evidence.csv.gz'),keep_default_na=False).set_index('cell_key')
old=pd.read_csv(T/(PB+'core_cell_metadata_three_resolutions.csv.gz'),keep_default_na=False).set_index('cell_key').loc[core.index]
base=read('gene_standardization_baseline.csv').set_index('gene')
coverage=read('program_feature_coverage.csv')
programs={r.program:r.genes.split(';') for r in coverage.itertuples()}
genes=sorted(set(g for gs in programs.values() for g in gs))
x=inp.loc[core.index,['existing_logdata_'+g for g in genes]].to_numpy(float)
z=(x-x.mean(axis=0))/x.std(axis=0,ddof=1)
zi={g:z[:,i] for i,g in enumerate(genes)}
for p,gs in programs.items():
    v=np.column_stack([zi[g] for g in gs]).mean(axis=1)
    check('independent_score_'+p,np.allclose(v,core['score_'+p].to_numpy(float),rtol=0,atol=1e-10),float(max(abs(v-core['score_'+p]))))
    check('nested_'+p,np.array_equal(core['score_'+p].to_numpy(),ext.loc[core.index,'score_'+p].to_numpy()))
check('original_partition',np.array_equal(core.cluster,old['phaseB_cluster_res0.4']))
check('original_UMAP',np.allclose(core[['UMAP1','UMAP2']],old[['UMAP1','UMAP2']],atol=1e-10,rtol=0))
check('candidate_score',np.allclose(core.stem_like_candidate_score,np.column_stack([zi[g] for g in ['TCF7','LEF1','CCR7','IL7R']]).mean(1)-np.column_stack([zi[g] for g in ['GZMB','FGFBP2']]).mean(1),atol=1e-10,rtol=0))
expected=pd.Series('',index=core.index)
for gsm,d in core.groupby('gsm'):
    idx=d.index; cc=inp.loc[idx]; q=lambda v,p:np.quantile(np.asarray(v,float),p,method='linear')
    # The decision uses the already independently verified unrounded input-derived scores.
    pos=core.index.get_indexer(idx); mem=np.column_stack([zi[g][pos] for g in programs['memory_progenitor_associated']]).mean(1)
    terminal=np.column_stack([zi[g][pos] for g in ['GZMB','FGFBP2']]).mean(1)
    cand=np.column_stack([zi[g][pos] for g in ['TCF7','LEF1','CCR7','IL7R']]).mean(1)-terminal
    nmem=(cc[['count_'+g for g in ['TCF7','LEF1','CCR7','IL7R']]].to_numpy()>0).sum(1)
    tf=(cc[['count_TCF7','count_LEF1']].to_numpy()>0).any(1)
    low=(cc.existing_logdata_GZMB<=q(cc.existing_logdata_GZMB,.5))&(cc.existing_logdata_FGFBP2<=q(cc.existing_logdata_FGFBP2,.5))
    a=(cand>=q(cand,.75))&(mem>=q(mem,.75))&(nmem>=3)&tf&low.to_numpy()
    b=(~a)&(cand>=q(cand,.5))&(mem>=q(mem,.5))&(nmem>=2)&tf&(terminal<=q(terminal,.5))
    eff=np.column_stack([zi[g][pos] for g in programs['effector_memory']]).mean(1)
    cyt=np.column_stack([zi[g][pos] for g in programs['cytotoxic']]).mean(1)
    nd=(cc[['count_'+g for g in programs['effector_memory']+programs['cytotoxic']]].to_numpy()>0).sum(1)
    c=(~a)&(~b)&((eff>=q(eff,.75))|(cyt>=q(cyt,.75)))&(nd>=2)
    v=np.select([a,b,c],['A_strong_pattern_candidate','B_intermediate_pattern_candidate','C_effector_like_pattern'],default='U_unresolved_pattern')
    v[d.cluster.to_numpy()==6]='HOLD_C6_mixed_RNA';expected.loc[idx]=v
check('independent_all_cell_layer_rules',np.array_equal(expected,core.exploratory_layer))
triple=(inp.loc[core.index,['count_TCF7','count_PDCD1','count_TOX']].to_numpy()>0).all(1)
check('triple_codetection',np.array_equal(triple,core.TCF7_PDCD1_TOX_codetected))
check('no_Tpex_final_label',set(core.Tpex_positive_status)=={'NOT_DEFINED_NO_FINAL_LIST'})
check('patient_NA_preserved',set(core.clinical_patient_id)=={'NA_NOT_LINKED'})
check('C6_old_identity',set(core.loc[core.cluster==6,'base_working_state'])=={'Mixed_CD8_mural_RNA_unresolved'})
for group,suffix in [('cluster','candidate_by_cluster.csv'),('gsm','candidate_by_source.csv')]:
    d=read(suffix).set_index(group);t=pd.crosstab(core[group],core.exploratory_layer)
    check('aggregate_'+group,np.array_equal(d[t.columns].to_numpy(),t.loc[d.index].to_numpy()))
for f in sorted((ROOT/'results/figures').glob(P+'*.png')):
    im=Image.open(f);check('image_dimensions_'+f.stem,im.width>=2000 and im.height>=900,str(im.size))
pd.DataFrame(checks).to_csv(T/(P+'independent_readback_qc.csv'),index=False)
summary=json.loads((R/'numerical_summary.json').read_text())
cs=read('cluster_program_summary.csv');so=read('candidate_by_source.csv');bc=read('candidate_by_cluster.csv')
sens=read('core_extended_source_sensitivity.csv');ints=read('source_aware_interpretation.csv')
ctx=read('Tpex_context_by_source.csv');dep=read('depth_score_sensitivity.csv');atlas=read('CD8_state_atlas.csv')
smry=sens.groupby('program').agg(max_abs_shift=('delta_extended_minus_core',lambda v:max(abs(v))),median_shift=('delta_extended_minus_core','median')).reset_index()
smry.to_csv(T/(P+'sensitivity_summary_readback.csv'),index=False)
qa=[dict(figure=f.name,visual_status='INSPECTED_READABLE',notes='Title/axes/legend/NA semantics checked by controller; no scientific replot') for f in sorted((ROOT/'results/figures').glob(P+'*.png'))]
pd.DataFrame(qa).to_csv(T/(P+'visual_QA.csv'),index=False)

write('stem_like_candidate_report_v1',f'''# GSE253903：stem-like/progenitor-like RNA模式候选（探索性）

## 结果与身份上限

A_strong_pattern_candidate = **90/2698 (3.34%)**；B_intermediate_pattern_candidate = **222/2698 (8.23%)**；合计**312 (11.56%)**。
这是用户指定memory/前体相关marker与低终末细胞毒模式的预定义RNA分层，不是确证stem-like、progenitor或Tpex身份。普通naive/Tcm仍是主要竞争解释，不能用TCF7/CCR7/IL7R的选择后高表达循环验证身份。

规则先于评分冻结：同GSM Q75/Q50的candidate_score与memory程序，多基因检出要求和低GZMB/FGFBP2；详见方法锁。A比B代表本规则内模式更完整，不是统计置信度或临床风险层级。

## 分区和来源

{md(bc[['cluster','n_core','n_A_plus_B','A_strong_pattern_candidate','B_intermediate_pattern_candidate']])}

A的64/90来自C1；A+B的155/312来自C1，但不把C1整体命名为候选。A覆盖10来源，A+B覆盖12来源；最大来源GSM8029970为71/312=22.76%。由于阈值在来源内定义，多来源命中不能自行当作独立验证。全部来源仍非已连接患者。

{md(so[['gsm','n_core','A_strong_pattern_candidate','B_intermediate_pattern_candidate','n_A_plus_B']])}

C6中2细胞机械上符合B，仍统一保留HOLD_C6，不收入312；C6的core成员20不变。另有C效应样1114、U未决1252，未决不能解释为目标阴性。

## Marker证据等级

candidate_marker_evidence逐层给出检出率和现有logdata均值。定义marker只作内部一致性；CD27/CD28/FOS/JUNB等属于同RNA补充描述，不是蛋白/功能/外部复现。图05显示A/B具有选择预期的memory模式，但不能排除普通memory或activation-associated memory。全core memory分数与log-depth Spearman=0.3554，不能声称深度影响已消除。

全体逐细胞分数、预C6/最终层和固定前50排名均保存；排名不是另一个名单。没有为增加候选扫cutoff，没有合并冠脉127，也没有改变任何入口。
''')
write('Tpex_context_report_v1',f'''# GSE253903：Tpex相关语境准备，不是Tpex身份名单

连续Tpex_candidate_score为同GSM中TCF7、PDCD1、TOX及memory程序midrank/n的几何均值；没有阳性cutoff，没有最终Tpex名单。零检出因ties可能有非零相对分数，因此分数不等于共表达概率。

TCF7/PDCD1/TOX三者原RNA counts>0共检出**4/2698**：C0=1、C2=2、C4=1；其中A/B层内2，C6为0。来源：GSM8029965=1、GSM8029968=1、GSM8029970=2。这4个仅为共检出观测，不是4个Tpex；其余未检出不能当作生物学不存在。

{md(ctx[['gsm','n','n_triple_detected','n_triple_A_or_B']])}

当前没有独立蛋白/TCR/自我更新/分化证据；exhaustion-associated程序也可能反映激活。C5 cycling仍为overlay，不自动排除或认证Tpex。C1的memory背景及312个探索候选不能整体上升为Tpex-compatible。后续若需身份裁决，必须和ordinary naive/Tcm、memory及近期activation竞争解释分开，不得降低本轮cutoff追阳性。

本模块按授权完成“准备和语境描述”，不是身份认证成功；无最终Tpex list、无疾病比较。
''')
write('core_extended_sensitivity_report_v1',f'''# Core / extended固定基线敏感性

主集合2698、extended4088、extended_only1390、boundary617不变。以core每基因μ/SD统一给4088评分，同一个core细胞在两套导出中的分数最大差=**0**。这证明计算闭合，不等于集合可互换或谱系污染已排除。

同来源extended总体相对core的中位分数变化：

{md(smry.round(6))}

memory程序最大绝对变化0.036864，effector-memory 0.072047，cytotoxic 0.113470（均为本轮固定gene-z均值尺度）。可以描述为这些总体中位模式在扩展后未发生大幅数值位移，**不能宣称正式等价或所有稀有候选稳定**：没有预定义等价界值，集合嵌套会稀释差异，零膨胀也可使median不动。

extended_only相对core的cytotoxic中位变化最大0.342291，部分来源具有更强边界/细胞毒倾向。没有给extended_only转移七群标签、没有重聚类、没有重新筛候选或回收入口。旧coarse/source/entry-tier摘要已保存，不能将extended_only视为新增纯CD8对照。

不使用独立两样本P值、bootstrap或来源合并制造重复。图08是分类来源下的配对描述线，不是时间趋势。
''')
write('future_disease_comparison_plan_v1','''# 下一阶段疾病关联比较方案（PLAN / NOT EXECUTED）

## 当前可用与不可用

12个GSM都有症状状态（Symptomatic 6 / Asymptomatic 6）、年龄和性别记录；race 9/12有记录。两组都是颈动脉斑块患者，无症状不等于健康对照。clinical_patient_id=NA_NOT_LINKED 12/12；pooling未明确报告、技术重复未独立确认、processing_date未落地。系列“12 subjects”是研究设计陈述，不能自行补造逐样本患者键。

本轮只报告GSM/source构成及元数据，不执行症状分组的候选比例、程序比较、DE或pseudobulk。

## 唯一前置工作：source → clinical patient / pool / technical unit闭合

复用现有GEO和作者补表，确认12个GSM各自的患者对应、是否pool/重复、斑块取材、症状定义/时间窗、平台处理批次及年龄/性别等可用混杂变量。未知保留NA；不得靠硬编码或与冠脉拼接制造对照。不能恢复时仅做来源级描述。

## 条件允许后的研究问题与预注册要点

1. 分母固定为每个独立患者本队列CD8_core，分子为本轮预定义A/B模式层；A/B规则为来源内相对分位，不是统一生物量阈值，比例疾病解释必须披露这一设计依赖，不能等同真实stem-like/Tpex丰度。
2. 首先展示每患者分母、A/B分子、未决和C6负担；样本重复按已核结构合并/分层，不以细胞作独立重复。小分母21等来源不能提供可靠稀有状态比例估计。
3. 若确有独立患者、两组覆盖足够且非完全批次混杂，可先估计患者级效应与区间；计数模型需处理过度离散与分母差异。模型自由度受12例限制，不能塞入大量协变量。事先固定主要终点、变量和敏感性方案。
4. 程序比较优先患者内候选与固定、非重叠ordinary memory / naive-Tcm / activation参考；Phase B未建立纯naive/Tcm独立群，不能直接把C1全群当纯参照。当前未授权挑选新对照或实施匹配。
5. 定义marker及其派生score只作定义一致性，不可当新增功能或身份证据。进一步全转录组pseudobulk需要回到已核完整counts，先检查每患者/状态有效细胞数，不能用95-gene面板替代全转录组。
6. 若独立单位/临床键仍不闭合，或症状与来源/处理完全混杂，正式疾病推断NO-GO；不将描述性差异包装为疾病效应。

目前疾病推断、DE、pseudobulk、Mouse、冠脉合并均未授权自动启动。本计划本身不是数据补齐或统计结果。
''')

main=f'''# GSE253903 CD8 Phase C–D 综合报告

2026-09-20。**COMPLETE WITH LIMITATIONS / EXPLORATORY LAYER REVIEWED**。C1–C5及D全部在本轮授权内完成；这是新独立描述层，不替换Phase B分区或任何入口。

## 1. 核心结论

- 主分析2698 core，extended4088，boundary617，7个冻结工作群不变。无RDS写入、无重QC/标准化/UMAP/聚类、无Mouse或冠脉合并。
- 五个程序25个unique marker均可精确评分。A模式候选90，B模式候选222，共312；C效应样1114，U未决1252，C6独立解释HOLD20。A/B仍不能区别普通naive/Tcm与真正stem/progenitor身份。
- TCF7+PDCD1+TOX RNA共检出4，其中A/B内2；没有生成最终Tpex名单，也不能得出缺少Tpex的生物学阴性结论。
- C2/C3/C4来源限制未解除；C1 memory程序在可估计的11来源中10个相对其余core同方向，但这只是同来源描述，不是独立donor验证。
- extended总体的三个主要程序中位变化幅度有限；extended_only并非与core完全相同。临床患者/pooling/技术重复关系尚未闭合，症状比较停在计划。

## 2. 方法、参数与真实输入

方法先于评分冻结于[method lock](tasks/{B}_PhaseCD_method_lock_v1.md)。使用Phase B exact per-cell 95-gene counts+existing_logdata导出；全部25个指定基因覆盖。core全panel data/counts闭合最大误差5.3291e-15。不是使用平均表达表替代单细胞矩阵。

程序分数=原log1p(CPTT)每基因按core均值/样本SD标准化后等权平均；同一基线用于extended。不是Seurat AddModuleScore，不含其匹配背景基因校正，也不是UCell。source Q50/Q75与多基因检出规则在本次结果前固定，只作来源内相对筛选。全部规则、基线和数值阈值表留档；无阈值扫描。

Tpex相关分数是TCF7/PDCD1/TOX及memory程序同GSM分位的几何均值，无阳性cutoff。程序间最大median仅提供用户要求的dominant-program描述字段，不代表可比较的绝对活性；C5 cycling=状态叠加而非独立谱系。

环境：Python3.12.10 / numpy2.5.2 / pandas3.0.5 / matplotlib3.11.1；本地精准导出足以完成本范围，SSH和RDS读取均为0。最初可选scipy探针未通过，随后按固定依赖使用numpy rank-Pearson和matplotlib KDE，未安装共享环境或改变科学规则。数值串行，小表作图4worker×1线程，独立输出。原始文件只读。

## 3. CD8 state atlas与探索层

{md(atlas[['cluster','cell_number','frozen_working_state','relative_max_median_program','A_strong_pattern_candidate','B_intermediate_pattern_candidate']])}

完整表[CD8_state_atlas](../results/tables/{P}CD8_state_atlas.csv)含marker检出、source limitation和解释边界。C6全部20继续Mixed_CD8_mural_RNA_unresolved；其中2个规则B命中仍不成为候选，core成员未删。

## 4. 来源一致性不是泛化证明

|群|最大来源占比|本轮源内模式|裁决|
|---|---|---|---|
|C1|213/708=30.08%|memory相对其余core上升10/11；effector-memory下降11/11|可支持来源内memory/Tcm特征，不能命名纯naive/Tcm或stem-like|
|C2|346/404=85.64%|memory/effector方向各仅3/7一致；cytotoxic上升6/7|来源相关mixed memory/cytotoxic，不整体命名前体群|
|C3|200/303=66.01%|memory下降6/6，effector-memory上升6/6|有跨来源方向支持，但仍非donor重复或疾病效应|
|C4|179/241=74.27%|effector-memory上升仅2/6一致|程序并非所有来源均匀，保留activation/source限制|
|C5|23/76=30.26%|cycling上升6/6可比较来源|cycling overlay，不自动Tpex排除或身份证据|
|C6|6/20=30%|少量混合RNA，6来源|机制未决，不当纯CD8参考|

这里分母是满足cluster和同GSM其余core各≥5的来源数，不是独立患者数；median差=0的ties不构成正/负方向复现。源内分位阈值本身影响候选分布，不可用多来源候选存在循环证明稳定身份。

memory程序与全core log-depth Spearman=0.3554、nFeature=0.3084；深度仍是重要限制。没有用残差化或重筛掩盖相关性，不能称技术影响已完全解决。

## 5. Core/extended敏感性

同一core细胞在extended导出中分数零差；3个主要程序的逐来源extended−core中位变化最大绝对值：memory0.036864、effector-memory0.072047、cytotoxic0.113470。未见总体中位模式大幅位移，不等于正式等价、所有稀有状态稳定或extended已获纯谱系认证。没有筛extended_only候选，也没有标签迁移。

## 6. 临床比较准备

12GSM均有症状/年龄/性别；症状6+6都是斑块患者，不是健康vs疾病。12/12患者连接键、pooling/技术重复语义和处理批次尚未确认，全部正式疾病/pseudobulk权限FALSE。具体前置任务和条件分支见[disease plan]({P}future_disease_comparison_plan_v1.md)。

## 7. 证据等级与收口

**已验证**：本轮数值、键/计数、输入hash、未变分区、程序公式、图件和source汇总。**待验证**：真正干性、自我更新、耗竭身份、蛋白协同、独立患者关联。**计划**：疾病比较前的患者连接与统计设计；未实施疾病检验。

执行QC全部PASS；独立算术读回{len(checks)}/ {len(checks)}通过；8张PNG逐图查看（同图8PDF）。212项父级科学制品及16项本轮输入前后hash未变。远端RDS完整性依据是已有封存真实回执，本轮未声称重新现场读取。没有把技术执行PASS当Tpex身份PASS。

**正式收口：本轮Phase C–D完成，探索层可供描述性使用；Tpex身份未确证；疾病比较未启动。** 下一步唯一建议是先闭合GSM→患者/pool/技术重复与症状定义，再判断疾病比较是否可执行；本轮不自动开展。

## 8. 交付索引

- [RNA模式候选报告]({P}stem_like_candidate_report_v1.md)
- [Tpex相关语境报告]({P}Tpex_context_report_v1.md)
- [嵌套敏感性报告]({P}core_extended_sensitivity_report_v1.md)
- [疾病比较计划]({P}future_disease_comparison_plan_v1.md)
- [逐细胞评分和层](../results/tables/{P}core_cell_scores_and_layers.csv.gz)
- [source-aware解释表](../results/tables/{P}source_aware_interpretation.csv)
- [执行日志](../logs/{P}execution.log)

图01 violin、02 saved-UMAP FeaturePlot、03 cluster heatmap、04 candidate分布、05 marker dotplot、06 Tpex语境、07 source heatmaps、08嵌套敏感性；全部位于results/figures/{P}*，PNG/PDF成对。
'''
write('integrated_report_v1',main)

# A bounded, source-backed local report snapshot; no cell IDs or individual clinical records.
def query(df,file,title,definition):
    rows=json.loads(df.to_json(orient='records'))
    return dict(rows=rows,source=dict(label=title,files=['results/tables/'+P+file],grain='Published aggregate rows at the specified cluster/source/program grain',
      metricDefinitions=[dict(label=title,definition=definition)],
      evidenceFlow=[dict(title='Frozen single-cell input',detail='Phase B 2698 core / 4088 extended exact per-cell export; source hash recorded in method_freeze.json'),dict(title='Prespecified transformation',detail='Core-fixed mean gene-z; source-relative candidate thresholds; no reclustering, no disease test')],
      caveats=['A/B are RNA-pattern candidates, not certified stem-like/Tpex.','GSM source is not a verified clinical donor.','C6 remains mixed-RNA unresolved.']))
queries={
 'layers':query(bc,'candidate_by_cluster.csv','Cluster and operational layer counts','Mutually exclusive A/B/C/U/C6-HOLD; sum2698; no cell entry change'),
 'sources':query(so,'candidate_by_source.csv','Source-level candidate counts','A+B / source core denominator; within-source quantile definitions, not disease effect'),
 'programs':query(cs,'cluster_program_summary.csv','Cluster program medians','Mean of gene z values using fixed2698-core gene mean/sample SD; median by unchanged cluster'),
 'sensitivity':query(smry.round(6),'sensitivity_summary_readback.csv','Nested sensitivity summary','Maximum absolute source-level extended minus core median; not an equivalence test'),
 'context':query(read('Tpex_context_by_cluster.csv'),'Tpex_context_by_cluster.csv','Tpex-related RNA co-detection','All TCF7/PDCD1/TOX counts>0, not final identity list'),
 'metadata':query(read('metadata_completeness.csv'),'metadata_completeness.csv','Metadata completeness','Recorded fields vs unknown/unconfirmed placeholders; no patient inference'),
}
snap=dict(surface='report',title='GSE253903：CD8 状态与候选证据',generatedAt=datetime.now(timezone.utc).isoformat(),status='reviewed-exploratory',buildStatus='creating',filters=[],queries=queries)
(R/'report_snapshot.json').write_text(json.dumps(snap,ensure_ascii=False,indent=2),encoding='utf-8')
print(json.dumps({'readback_checks':len(checks),'reports':5,'snapshot':str(R/'report_snapshot.json'),'summary':summary},ensure_ascii=False,indent=2))

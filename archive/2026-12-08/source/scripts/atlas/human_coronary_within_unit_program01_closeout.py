"""Review already-produced summaries and document tied-score observability. No refit."""
import csv
import hashlib
import json
import math
from collections import defaultdict
from datetime import datetime, timezone
from pathlib import Path
import human_coronary_within_unit_program01 as task

root, out, prefix = task.ROOT, task.OUT, task.PREFIX
rows = task.read(root / 'results/tables' / (prefix + '_unit_comparisons.csv'))
summary = task.read(root / 'results/tables' / (prefix + '_direction_summary.csv'))
quality = task.read(root / 'results/tables' / (prefix + '_group_scores_and_quality.csv'))
scores = task.unique_index(task.read(task.INPUTS['scores']), 'barcode')
context = task.read(task.INPUTS['context'])
pre = json.loads((out / 'input_pre.json').read_text())
assert all(task.digest(p) == pre[k] for k, p in task.INPUTS.items())

# Diagnostic prompted by repeated reported medians: use original hit/score columns only.
platform_score = 0.452214666421614
diagnostic = defaultdict(list)
for c in context:
    if c['dataset'] not in ('GSE198750', 'GSE314596') or c['working_cluster'] not in ('SNN_WORK_0', 'SNN_WORK_8'):
        continue
    if c['sample_batch'] in ('GSE314596_sample19', 'GSE314596_sample24'):
        continue
    diagnostic[c['dataset'], c['working_cluster']].append(scores[c['barcode']])
floor_rows = []
for (dataset, group), ss in sorted(diagnostic.items()):
    zeros = sum(int(s['hits_IFN_response']) == 0 for s in ss)
    platform = [s for s in ss if abs(float(s['score_IFN_response']) - platform_score) <= 1e-12]
    assert zeros == len(platform) and all(int(s['hits_IFN_response']) == 0 for s in platform)
    floor_rows.append(dict(dataset=dataset, working_cluster=group, n_cells=len(ss),
                           old_IFN_hits_zero=zeros, score_at_platform=len(platform), platform_score=platform_score,
                           role='POST_SUMMARY_MEASUREMENT_DIAGNOSTIC_NOT_NEW_ENDPOINT'))
task.write_csv('ifn_tied_score_diagnostic', floor_rows)
for s in summary:
    rr = [r for r in rows if r['dataset'] == s['dataset'] and r['program'] == s['program'] and r['status'] == 'EVALUABLE']
    assert len(rr) == int(s['units_evaluable'])
    assert sum(r['direction'] == 'GROUP0_HIGHER' for r in rr) == int(s['group0_higher'])
    assert sum(r['direction'] == 'GROUP8_HIGHER' for r in rr) == int(s['group8_higher'])
    assert sum(r['direction'] == 'EQUAL' for r in rr) == int(s['equal'])
    assert math.isclose(sum(float(r['delta_group0_minus_group8']) for r in rr)/len(rr), float(s['equal_unit_mean_delta']), abs_tol=1e-12)

def fmt(x):
    return 'NA' if x == 'NA' else f'{float(x):+.6f}'

text = '''# 冠脉CD8：同供者/同工作样本程序差异

任务：HUMAN-CORONARY-WITHIN-UNIT-PROGRAM-01，2026-10-14。

**COMPLETE / LIMITED WITHIN-UNIT TRANSCRIPTIONAL DESCRIPTION / STOPPED**

## 简单结论

IFN相关分数更一致地偏向强细胞毒群；激活/HLA-II分数则依赖具体样本，没有统一跨来源模式。本次提供的是已冻结两种CD8工作状态之间的补充转录描述，不是127候选或Tpex身份验证。

值得继续的问题是：强细胞毒状态的IFN信号偏高，是否包含超出检出深度差异的状态特征？这是后续假说，不是本次已经排除深度偏倚的结论。HLA-II的样本差异可保留为线索，但不能用两个来源的差别推断疾病导致。

## 固定方法

按当前SNN_WORK_0/8条码，复用旧score_activation_HLAII及score_IFN_response；不使用旧NN群号选细胞。每个供者或工作样本内分别取两群中位数，差值=群0−群8。负数表示强细胞毒群8更高，正数表示群0更高；等值只按1e-12机器精度判定，不是等效性检验。

GSE198750按3位供者汇总多文库；GSE314596按24个共存工作样本单列。来源摘要按单位等权，不按细胞数加权，不跨来源合并。没有P值、置信区间、bootstrap、DE、重评分、候选筛选或新基因检验。既有分数是全图谱逐基因百分位均值：差值不是百分比或fold-change，不存在本次预设的“生物学显著”数值线。

## 来源级方向（群0减群8）

|来源|程序|群0较高|群8较高|中位分数相等|等单位平均差|差值范围|
|---|---|---:|---:|---:|---:|---|
'''
for s in summary:
    text += f"|{s['dataset']}|{s['program']}|{s['group0_higher']}|{s['group8_higher']}|{s['equal']}|{fmt(s['equal_unit_mean_delta'])}|{fmt(s['min_delta'])} 至 {fmt(s['max_delta'])}|\n"
text += '''
GSE198750不是斑块疾病重复，3位供者不能与GSE314596拼为27个独立患者；后者独立供者身份未认证。IFN中位数相等不代表所有细胞完全相同或生物学无差别。

## 全部单位差值

表内是各群分数中位数之差。两群各自原始中位数和方向均在unit_comparisons.csv完整保留。

|来源|单位|群0/8细胞数|激活/HLA-II差|IFN响应差|
|---|---|---|---:|---:|
'''
keys = sorted({(r['dataset'], r['unit']) for r in rows})
for dataset, unit in keys:
    rr = {r['program']:r for r in rows if r['dataset'] == dataset and r['unit'] == unit}
    a, b = rr['activation_HLAII'], rr['IFN_response']
    text += f"|{dataset}|{unit}|{a['n_group0']}/{a['n_group8']}|{fmt(a['delta_group0_minus_group8'])}|{fmt(b['delta_group0_minus_group8'])}|\n"
text += '''
sample19和sample24因群8计数为0，两个端点均NA，未进入24单位方向分母，不补零。不另设最小细胞数门槛，也未为获得同向结果剔除样本。可评价主材料：GSE198750 271/129细胞，GSE314596 2292/401细胞，共3093细胞；2个不可比较样本的46个群0细胞只保留覆盖/NA记录。

## 必须与结果一起展示的测量背景

### IFN分数存在未检出平台

在读取汇总后发现多个中位数完全相同，因此只核对旧表hits_IFN_response作测量诊断，未改变指标、细胞或主结果。平台分数0.452214666421614对应这些细胞的旧IFN程序marker检出数为0。排名分数会给未检出项非零值，不能将0.452解释为IFN中等激活。

|来源|群|细胞数|旧IFN marker零检出且处于平台的细胞|
|---|---|---:|---:|
'''
for r in floor_rows:
    text += f"|{r['dataset']}|{r['working_cluster']}|{r['n_cells']}|{r['old_IFN_hits_zero']}|\n"
text += '''
这里的合计用于说明测量稀疏性，不代替患者/样本比较，不据此做细胞级显著性。它保留“IFN分数/检出在群8更高”的描述，但不能单凭中位数证明整个IFN通路普遍增强或群0真实不表达。

### 深度背景未消除

3位供者的强细胞毒群均有更高RNA计数和检出基因数中位数：

|供者|群0/8计数中位数|群0/8检出基因数中位数|
|---|---|---|
'''
for u in ('patient1','patient2','patient3'):
    q = {r['working_cluster']:r for r in quality if r['dataset']=='GSE198750' and r['unit']==u and r['program']=='IFN_response'}
    a,b=q['SNN_WORK_0'],q['SNN_WORK_8']
    text += f"|{u}|{a['nCount_RNA_median']}/{b['nCount_RNA_median']}|{a['nFeature_RNA_median']}/{b['nFeature_RNA_median']}|\n"
text += '''
这提示解释时必须考虑检出能力差异，但不能反过来断言全部生物学差别都是技术造成。本轮没有匹配/调整深度，也未做新的逐marker驱动分解。GSE314596逐单位质量原值一并交付，未按质量删单位。

## 已完成、未回答、后续建议

- **已完成/已验证**：冻结两群、3供者+24工作样本的两程序差值和方向；IFN方向较一致，HLA-II在24单位中15负/9正，不能说各来源普遍同步；不能说记忆相关群在这两个程序上表现更强。
- **尚未回答**：差异能否超出深度/检测和既有细胞毒状态差异；哪些具体基因驱动；是否有疾病/症状关联；是否具有文献之外的新颖性。
- **唯一后续建议（计划，未执行）**：若继续，优先限定核对既有IFN基因检出与深度可比性，判断上述状态相关信号的信息增量，再决定是否做一个质量可比范围的敏感性。不是重筛Tpex，也不自动扩为疾病比较。

激活/HLA-II是混合程序，不能简化为抗原呈递功能；IFN响应不能专称IFNγ刺激。程序与分群来自同RNA，不是独立功能证据，不证明身份、新亚型或因果机制。

## 执行与文件

本地Python 3.12.14标准库，1 worker；小表任务并行没有明显收益，无服务器连接/依赖安装。先通过10项不读真实对象的合成预检，再执行一次汇总。全部16,323条码/来源/样本对应闭合，群计数与原表一致；另一中位数算术实现174项核验通过，完成后的四行方向摘要再次与逐单位表核对。9项保护输入pre/post SHA256一致。

数据质量技能用于唯一键、单位、缺失和评分平台解释，未更改科学方法。没有读RDS/表达矩阵、重聚类、重评分、改候选、疾病分析或Mouse。新文件独立保存，历史文件不覆盖；PROJECT_CURRENT与STATUS仅追加完成记录，前件另存。

- 逐单位完整表：results/tables/HUMAN-CORONARY-WITHIN-UNIT-PROGRAM-01_v1_unit_comparisons.csv
- 分组分数/质量/文库：results/tables/HUMAN-CORONARY-WITHIN-UNIT-PROGRAM-01_v1_group_scores_and_quality.csv
- 方向摘要：results/tables/HUMAN-CORONARY-WITHIN-UNIT-PROGRAM-01_v1_direction_summary.csv
- 平台诊断：results/tables/HUMAN-CORONARY-WITHIN-UNIT-PROGRAM-01_v1_ifn_tied_score_diagnostic.csv
- 输入完整性：results/tables/HUMAN-CORONARY-WITHIN-UNIT-PROGRAM-01_v1_input_integrity.csv
- 原方案：reports/tasks/HUMAN-CORONARY-WITHIN-UNIT-PROGRAM-01_plan_v1.md
- 实际环境、数字回执与行政前件：results/HUMAN_CORONARY_WITHIN_UNIT_PROGRAM_01_v1/
- 复现及记录：scripts/atlas/human_coronary_within_unit_program01.py、同前缀closeout.py；logs/HUMAN-CORONARY-WITHIN-UNIT-PROGRAM-01_v1.log。
'''
report = root / 'reports/HUMAN-CORONARY-WITHIN-UNIT-PROGRAM-01_completion_v1.md'
assert not report.exists()
report.write_text(text, encoding='utf-8')

items=[]
for axis, title in [('activation_HLAII','激活/HLA-II方向依赖具体样本'),('IFN_response','IFN分数更一致地偏向强细胞毒群')]:
    rs=[{k:r[k] for k in ('dataset','unit','n_group0','n_group8','median_group0','median_group8','delta_group0_minus_group8','direction')} for r in rows if r['program']==axis]
    items.append(dict(id=axis.lower().replace('_','-'), title=title, queries=[dict(id=axis.lower().replace('_','-')+'-units',
        source=dict(label='冻结两群的单位内比较', files=[prefix+'_unit_comparisons.csv'],
                    caveats=['GSE314596工作样本不等于已核独立患者；未做显著性检验。','IFN平台分数可能对应零marker检出；深度影响未排除。']),
        methods=[dict(language='calculation',code='delta = median(existing_score in SNN_WORK_0) - median(existing_score in SNN_WORK_8)\nSummaries are unweighted across eligible units within each source.')],
        columns=list(rs[0]),rows=rs)]))
(out/'sources.json').write_text(json.dumps(dict(schemaVersion=1,items=items),ensure_ascii=False,indent=2),encoding='utf-8')
(out/'postsummary_review.json').write_text(json.dumps(dict(status='PASS', direction_summary_reconciled=True,
    observation='IFN tied-score platform corresponds to original zero-hit rows in selected groups',
    new_scoring=False, endpoints_unchanged=True, protected_inputs_unchanged=all(task.digest(p)==pre[k] for k,p in task.INPUTS.items()),
    utc=datetime.now(timezone.utc).isoformat()),indent=2),encoding='utf-8')
with (root/'logs'/(prefix+'.log')).open('a',encoding='utf-8') as f:
    f.write(datetime.now(timezone.utc).isoformat()+' POSTSUMMARY REVIEW: existing IFN hit-column diagnostic only; no endpoint changes; report complete\n')
print(str(report))

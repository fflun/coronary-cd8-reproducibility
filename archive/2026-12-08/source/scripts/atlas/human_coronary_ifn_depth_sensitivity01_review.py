"""Read-only arithmetic/cardinality verification; document existing fixed match."""
import json
import math
import statistics
from collections import defaultdict
from datetime import datetime, timezone
from decimal import Decimal
from pathlib import Path
import human_coronary_ifn_depth_sensitivity01 as t
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import maximum_bipartite_matching

root,out,prefix=t.ROOT,t.OUT,t.PREFIX
read=t.old.read
score=t.old.unique_index(read(t.INPUTS['scores']),'barcode')
ctx=t.old.unique_index(read(t.INPUTS['context']),'barcode')
rows=read(root/'results/tables'/(prefix+'_unit_sensitivity.csv'))
summaries=read(root/'results/tables'/(prefix+'_summary.csv'))
pairs=read(root/'results/tables'/(prefix+'_frozen_quality_pairs.csv'))
pre=json.loads((out/'input_pre.json').read_text(encoding='utf-8'))
assert all(t.old.digest(p)==pre[k] for k,p in t.INPUTS.items())
frozen=json.loads((out/'quality_pairs_freeze.json').read_text(encoding='utf-8'))
assert t.old.digest(Path(frozen['path']))==frozen['sha256']
bags=defaultdict(list)
pairbags=defaultdict(list)
for b,c in ctx.items():
    if c['dataset'] not in ('GSE198750','GSE314596') or c['working_cluster'] not in ('SNN_WORK_0','SNN_WORK_8'):continue
    u=c['donor_id'] if c['dataset']=='GSE198750' else c['sample_batch']
    bags[c['dataset'],u,c['working_cluster']].append(b)
for p in pairs:pairbags[p['dataset'],p['unit']].append(p)
checks=0
assert len({p['barcode_group0'] for p in pairs})==len(pairs)==len({p['barcode_group8'] for p in pairs})
for r in rows:
    key=(r['dataset'],r['unit']);ps=pairbags[key]
    ids=[sorted(bags[key+('SNN_WORK_'+str(g),)]) for g in (0,8)]
    assert len(ps)==int(r['pairs']);checks+=1
    if not all(ids):continue
    vals=[[[math.log1p(float(score[b][field])) for field in ('nCount_RNA','nFeature_RNA')] for b in bb] for bb in ids]
    scales=[math.sqrt((statistics.variance([v[j] for v in vals[0]])+statistics.variance([v[j] for v in vals[1]]))/2) or 1 for j in (0,1)]
    allowed=[]
    for j,b8 in enumerate(ids[1]):
        allowed.append([ctx[b0]['sample_batch']==ctx[b8]['sample_batch'] and all(abs((vals[0][i][k]-vals[1][j][k])/scales[k])<=.25+1e-12 for k in (0,1)) for i,b0 in enumerate(ids[0])])
    maximum=maximum_bipartite_matching(csr_matrix(allowed),perm_type='column')
    assert sum(int(x)>=0 for x in maximum)==len(ps);checks+=1
    for p in ps:
        b0,b8=p['barcode_group0'],p['barcode_group8']
        assert b0 in ids[0] and b8 in ids[1]
        assert ctx[b0]['sample_batch']==ctx[b8]['sample_batch']==p['sample_batch']
        for k,field in enumerate(('nCount_RNA','nFeature_RNA')):
            gap=(math.log1p(float(score[b0][field]))-math.log1p(float(score[b8][field])))/scales[k]
            assert abs(gap)<=.25+1e-12
            reported=float(p['scaled_log_count_gap' if k==0 else 'scaled_log_feature_gap'])
            assert abs(gap-reported)<1e-12;checks+=1
    if not ps:
        assert r['matched_delta']=='NA';continue
    ds=[]
    for g in (0,8):
        v=sorted(Decimal(score[p['barcode_group'+str(g)]]['score_IFN_response']) for p in ps)
        n=len(v); ds.append(v[n//2] if n%2 else (v[n//2-1]+v[n//2])/2)
    assert abs(float(ds[0]-ds[1])-float(r['matched_delta']))<1e-12;checks+=1
for s in summaries:
    rs=[r for r in rows if r['dataset']==s['dataset'] and int(r['pairs'])>0 and (s['summary_subset']=='ANY_MATCH' or r['interpretation_subset']=='True')]
    assert len(rs)==int(s['units']) and sum(int(r['pairs']) for r in rs)==int(s['pairs'])
    assert sum(r['matched_direction']=='GROUP8_HIGHER' for r in rs)==int(s['group8_higher'])
    assert sum(r['matched_direction']=='GROUP0_HIGHER' for r in rs)==int(s['group0_higher'])
    if rs:
        assert abs(sum(float(r['matched_delta']) for r in rs)/len(rs)-float(s['matched_mean']))<1e-12
        assert abs(sum(float(r['original_delta']) for r in rs)/len(rs)-float(s['same_units_before_mean']))<1e-12
    checks+=5
t.dump('verification_receipt.json',dict(status='PASS',checks=checks,quality_maximum_cardinality_independent_algorithm=True,
       matched_medians_decimal_rechecked=True,pair_list_unchanged=True,input_integrity=True,
       no_new_matching_selection=True,utc=datetime.now(timezone.utc).isoformat()))

def f(v):return 'NA' if v=='NA' else f'{float(v):+.5f}'

report='''# IFN差异的检出能力可比性补充

HUMAN-CORONARY-IFN-DEPTH-SENSITIVITY-01｜2026-10-14

**COMPLETE / DEPTH-SENSITIVE PARTIAL DIRECTIONAL SUPPORT / STOPPED**

## 简单结论

质量配对后IFN差异没有全部消失，但整体减弱、单位间不再一致。GSE198750仍2位强细胞毒群较高、1位中位数相等；其中patient3只有4对且残余计数不平衡。GSE314596原24工作样本中21个能配对，11个强细胞毒群较高、5个反向、5个中位数相等。

因此可保留“部分质量可比材料中强细胞毒状态伴随较高IFN相关分数”的有限线索，不能保留“所有单位稳定更高”或“已证明独立于检出能力”的表述。配对后变弱不证明变化比例全由技术造成，因为本次同时选取了一个质量可比子集。

## 预先固定的实施方法

复用旧分数和nCount_RNA/nFeature_RNA，不读取表达或重新评分。当前SNN0与8不变。单位内、同文库无放回1:1质量匹配：两项log1p质量差各≤0.25个原pooled SD。SciPy官方linear_sum_assignment先最大化合法对数，再最小化质量距离；没有使用IFN结果/候选身份选配对。名单先封存hash，再读取IFN端点进行摘要，不扫描caliper。

原3供者和24工作样本为主范围；另留原sample19/24的无群8 NA，不混入可配对24样本分母。至少1对即可展示；1–2对标低信息。预定解释子集为≥3对且两项匹配后|SMD|≤0.10，不因结果方向而选择。所有比较均保持群0中位数减群8中位数，负数为强细胞毒群8较高。

## GSE198750三位供者

|供者|原群0/8|保留配对数|原IFN差|配对后IFN差|计数/检出基因后SMD|解释|
|---|---|---:|---:|---:|---|---|
'''
for r in rows:
    if r['dataset']!='GSE198750':continue
    note='低残余均值不平衡' if r['interpretation_subset']=='True' else '残余计数不平衡；仅描述'
    report+=f"|{r['unit']}|{r['original_n0']}/{r['original_n8']}|{r['pairs']}|{f(r['original_delta'])}|{f(r['matched_delta'])}|{f(r['after_count_SMD'])}/{f(r['after_feature_SMD'])}|{note}|\n"
report+='''
三人平均差从−0.04153到−0.01853，绝对平均差约减弱55%；不能称“55%生物效应被深度解释”。严格限于预定低残余均值不平衡子集时只剩patient1/2，1负1同值；不是三位供者的稳健独立重复。

## 两来源摘要（每项前后必须是同一批单位）

|来源|摘要范围|单位数|配对数|群8较高/群0较高/同值|同单位原均差|后均差|
|---|---|---:|---:|---|---:|---:|
'''
for s in summaries:
    report+=f"|{s['dataset']}|{s['summary_subset']}|{s['units']}|{s['pairs']}|{s['group8_higher']}/{s['group0_higher']}/{s['equal']}|{f(s['same_units_before_mean'])}|{f(s['matched_mean'])}|\n"
report+='''
ANY_MATCH仅表示有≥1对的全部单位；GE3_PAIRS_LOW_RESIDUAL_SMD是执行前固定的解释子集，不是另一轮匹配。GSE314596有配对的21样本平均差约减弱57%；配对后差值中位数为−0.00079，平均值并不代表每个样本的典型效果。预定16样本解释子集仍9负/3正/4同值，不能只挑这部分写成普遍稳定。

## GSE314596逐工作样本（不称独立患者）

|单位|原群0/8|配对数|原IFN差|后IFN差|后计数/基因SMD|解释子集|
|---|---|---:|---:|---:|---|---|
'''
for r in rows:
    if r['dataset']!='GSE314596':continue
    report+=f"|{r['unit']}|{r['original_n0']}/{r['original_n8']}|{r['pairs']}|{f(r['original_delta'])}|{f(r['matched_delta'])}|{f(r['after_count_SMD'])}/{f(r['after_feature_SMD'])}|{r['interpretation_subset']}|\n"
report+='''
原24共存样本中sample16/23/40无合法质量配对，为不可评价，不是IFN生物学阴性；加上本来就无群8的sample19/24，覆盖登记表共5个NO_MATCH，不能误称24样本损失5个。sample10/20/31/48仅1–2对，标低信息。解释子集保留16个样本，不放宽标准补回数量。

## 覆盖与边界

- 三供者共58对；21工作样本共176对，合计234对/468细胞。原可评价两群3093细胞并未删除；只有这次敏感性使用质量匹配子集，不能把子集结果外推全部原细胞。
- 配对后依然有IFN旧hits为0/排名分数平台的细胞，相关计数逐单位保留。中位数相等不是整个分布无差别，也不证明通路缺失。
- |SMD|≤0.10是两项质量均值差的诊断，不是消除所有混杂；每对质量接近也不保证生物学可交换。RNA计数与基因数还可能包含细胞状态本身的信息。
- 本次没有重新计算HLA-II、基因表达、其他程序或疾病效应。无P值、CI、bootstrap、候选重筛或Tpex命名。

## 科学处置

**能写：**质量匹配后仍有部分强细胞毒CD8的IFN相关分数偏高，但幅度减弱、方向异质；它是有限的状态相关线索。

**不能写：**IFN是记忆与强细胞毒状态的稳定独立机制、疾病驱动、已排除测量影响，或这些结果确证了Tpex。

**下一步建议（未执行）：**先把本次前后对照纳入已有状态描述。若决定继续IFN，仅针对现有marker检出证据判断多基因支持与否，而不是重新调匹配参数或扩大身份筛选；目前不把它升为疾病主终点。

## 实际执行与核验

本地Python3.12.14、NumPy2.3.5、SciPy1.16.2，复用项目既有private_packages，无安装/升级；1 worker/内部线程1，无服务器连接。默认环境初始缺SciPy发生于正式分析前，复用已验证环境解决并留日志。

10项合成预检通过；正式一次质量匹配。所有配对另用标准库质量尺度核验阈值/单位/文库/不重复，用稀疏最大二分匹配独立核对最大合法配对数，用Decimal中位数复核IFN差；这只验证现有结果，不重新选择正式配对。
'''
report+=f'核验检查计数：{checks}；10项冻结科学/代码输入pre/post hash一致。旧文件不覆盖，行政更新保存前件。\n'
report+='''
输出：results/tables/HUMAN-CORONARY-IFN-DEPTH-SENSITIVITY-01_v1_{unit_sensitivity,summary,frozen_quality_pairs,input_integrity}.csv；实际环境、配对封存及验证回执在results/HUMAN_CORONARY_IFN_DEPTH_SENSITIVITY_01_v1/；执行与复核代码在scripts/atlas/human_coronary_ifn_depth_sensitivity01*.py；日志在logs/同任务前缀_v1.log。任务完成即停止。
'''
p=root/'reports/HUMAN-CORONARY-IFN-DEPTH-SENSITIVITY-01_completion_v1.md'
assert not p.exists();p.write_text(report,encoding='utf-8')
items=[]
for ds,title in [('GSE198750','三供者IFN差异减弱，2负1同值'),('GSE314596','21工作样本有配对，IFN方向不再一致')]:
    rr=[{k:r[k] for k in ('unit','pairs','original_delta','matched_delta','matched_direction','after_count_SMD','after_feature_SMD','interpretation_subset')} for r in rows if r['dataset']==ds]
    items.append(dict(id=ds.lower(),title=title,queries=[dict(id=ds.lower()+'-quality',source=dict(label='固定质量匹配前后比较',files=[prefix+'_unit_sensitivity.csv'],caveats=['原分数复用；不是绝对表达或功能量，无显著性检验。','GSE314596是工作样本；低覆盖及残余不平衡逐项保留。']),
      methods=[dict(language='calculation',code='Match within unit and library on log1p RNA count and detected-gene count; each pair within 0.25 original pooled SD per covariate. Reuse original IFN score. Delta = group0 median - group8 median. No rematching after outcome inspection.')],columns=list(rr[0]),rows=rr)]))
t.dump('sources.json',dict(schemaVersion=1,items=items))
with (root/'logs'/(prefix+'.log')).open('a',encoding='utf-8') as f0:f0.write(datetime.now(timezone.utc).isoformat()+f' REVIEW PASS checks={checks}; NO REMATCHING; REPORT COMPLETE\n')
print(json.dumps(dict(review='PASS',checks=checks,report=str(p)),ensure_ascii=True))

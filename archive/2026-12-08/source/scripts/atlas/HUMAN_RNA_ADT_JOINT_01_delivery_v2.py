"""J3 prose/claim mapping and independent export QA; no rerun of J0-J2.

Usage: default supervise delivery worker; --seal after inspecting reports.
"""
import os
for k in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS'):
    os.environ[k]='1'
import sys, json, csv, math, statistics, subprocess, time, traceback
from pathlib import Path
import HUMAN_RNA_ADT_JOINT_01_executor_v1 as base
ROOT,RUN,ADT=base.ROOT,base.RUN,base.ADT
SELF=Path(__file__).resolve().relative_to(ROOT).as_posix()
T=RUN/'tables'

def load(n):
    with (T/(n+'.csv')).open(encoding='utf-8-sig',newline='') as f: return list(csv.DictReader(f))
def csvout(n,rows):
    with (T/(n+'.csv')).open('x',encoding='utf-8',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0])); w.writeheader();w.writerows(rows)
def readcsv(p):
    with (ROOT/p).open(encoding='utf-8-sig',newline='') as f: return list(csv.DictReader(f))
def num(v): return float(v) if v not in ('NA','','NaN') else math.nan
def eq(a,b):
    a,b=num(a),num(b)
    return math.isnan(a) and math.isnan(b) or a==b
def key(row,cols): return tuple(row[c] for c in cols)
def link(label,rel): return f'[{label}](<{(ROOT/rel).as_posix()}>)'

def deliver():
    qa=[]
    def check(name,ok,detail=''):
        qa.append(dict(check=name,passed=bool(ok),detail=detail))
        assert ok,(name,detail)
    print(base.now(),'J3/independent export QA START',os.getpid(),flush=True)
    state={r['barcode']:r for r in readcsv(base.STATE)}
    axes={r['barcode']:r for r in readcsv(base.BIO+'new_axis_cell_scores.csv')}
    role={r['barcode']:r for r in readcsv(base.SCR+'reference_role_repaired.csv')}
    cell=load('cell_RNA_evidence'); adtcell=load('cell_ADT_evidence')
    check('101_unique_RNA_rows',len(cell)==101 and len({r['barcode'] for r in cell})==101)
    rawfields=[c for c in cell[0] if c.startswith(('score_','hits_','any_'))]
    axfields=[c for c in axes[next(iter(axes))] if c not in ['barcode','dataset','unit_id','primary','candidate_full127','supporting473']]
    for r in cell:
        b=r['barcode']
        for c in rawfields:
            check('preserve_STATE_'+b+'_'+c, r[c].lower()==state[b][c].lower() if c.startswith('any_') else eq(r[c],state[b][c]))
        for c in axfields: check('preserve_BIOLOGY_'+b+'_'+c,eq(r[c],axes[b][c]))
        for c in ['dataset','unit_id','cluster']: check('cell_key_'+b+'_'+c,r[c]==role[b][c])
    src=readcsv(ADT+'tables/same_cell_combination_values.csv')
    ix={key(r,['barcode','source_feature','layer_kind']):r for r in src if r['barcode'] in {x['barcode'] for x in cell}}
    check('3838_unique_ADT_values',len(ix)==len(adtcell)==3838)
    for r in adtcell:
        old=ix[key(r,['barcode','source_feature','layer_kind'])]
        check('preserve_ADT_value_'+str(key(r,['barcode','source_feature','layer_kind'])),eq(r['value'],old['value']))
        for c in ['dataset','unit_id','cluster']:
            check('ADT_key_'+str(key(r,['barcode','source_feature','layer_kind']))+'_'+c,r[c]==role[r['barcode']][c])
    oldeffect=readcsv(ADT+'tables/candidate_marker_effects.csv'); copied=load('cell_ADT_effect_evidence')
    check('reused_ADT_row_count',len(oldeffect)==len(copied)==14231)
    ix={key(r,['view','comparison','barcode','marker']):r for r in oldeffect}
    for r in copied:
        o=ix[key(r,['view','comparison','barcode','marker'])]
        check('unchanged_ADT_effect_'+str(key(r,['view','comparison','barcode','marker'])),
          all(eq(r[c],o[c]) for c in ['d','candidate_CLR','reference_CLR_median','reference_requested_n','reference_finite_n']) and (r['reference_ids']==o['reference_ids'] or (r['reference_ids']=='NA' and o['reference_ids']=='' and r['reference_requested_n']=='0' and r['reference_finite_n']=='0')))
    dist=load('protein_direction_distribution'); cross=load('cross_modal_evidence_interpretation')
    for r in dist:
        check('direction_partition_'+str(key(r,['view','comparison','marker'])),int(r['requested_n'])==sum(int(r[c]) for c in ['positive_n','zero_n','negative_n','NA_n']) and int(r['valid_n'])+int(r['NA_n'])==int(r['requested_n']))
    for r in cross:
        check('paired_context_partition_'+str(key(r,['comparison','marker','RNA_feature'])),
          int(r['paired_requested_n'])==sum(int(r[c]) for c in ['RNA_positive_ADT_positive_n','RNA_positive_ADT_negative_n','RNA_negative_ADT_positive_n','RNA_negative_ADT_negative_n','either_zero_n','NA_n']))
    # Independent stdlib medians of persisted RNA differences and unit medians.
    rd=load('RNA_existing_score_contrasts'); ru=load('RNA_unit_contrasts'); rs=load('RNA_cohort_contrasts')
    groups={}
    for r in rd: groups.setdefault(key(r,['comparison','dataset','unit_id','feature']),[]).append(num(r['d']))
    for r in ru:
        vals=[x for x in groups[key(r,['comparison','dataset','unit_id','feature'])] if math.isfinite(x)]
        expected=statistics.median(vals) if vals else math.nan
        check('independent_unit_median_'+str(key(r,['comparison','dataset','unit_id','feature'])),eq(str(expected),r['median']) if vals else r['median']=='NA')
    groups={}
    for r in ru: groups.setdefault(key(r,['comparison','feature']),[]).append(num(r['median']))
    for r in rs:
        vals=[x for x in groups[key(r,['comparison','feature'])] if math.isfinite(x)]
        expected=statistics.median(vals) if vals else math.nan
        check('independent_equal_unit_median_'+str(key(r,['comparison','feature'])),eq(str(expected),r['median']) if vals else r['median']=='NA')
    coverage=load('join_coverage')
    check('all_existing_RNA_covered',all(r['NA_n']=='0' for r in coverage))
    check('no_raw_PDCD1_substitution',all(r['same_gene_raw_RNA_ADT']=='NOT_EVALUABLE' for r in cross))
    check('all_19_proteins_present',len({r['marker'] for r in cross})==19)
    check('accepted_nine_figures',len(load('figure_reuse_inventory'))==9)
    c={key(r,['view','comparison','marker']):r for r in load('ADT_accepted_cohort_and_LOO_context')}
    d={key(r,['view','comparison','marker']):r for r in dist}
    r={key(x,['comparison','feature']):x for x in rs}
    dominance=load('concentration_dominance')
    # Clarify requested versus actually evaluable concentration denominators.
    concentration=[]
    for x in dominance:
        z=d[key(x,['view','comparison','marker'])]
        relevant=[u for u in load('unit_distribution') if key(u,['view','comparison','marker'])==key(x,['view','comparison','marker'])]
        maxn=max(int(u['valid_n']) for u in relevant)
        concentration.append(dict(view=x['view'],comparison=x['comparison'],marker=x['marker'],requested_n=z['requested_n'],evaluable_n=z['valid_n'],
          largest_evaluable_unit_n=maxn,largest_evaluable_units=';'.join(u['unit_id'] for u in relevant if int(u['valid_n'])==maxn),
          largest_evaluable_share=maxn/int(z['valid_n']) if int(z['valid_n']) else 'NA',
          largest_absolute_effect_units=x['largest_absolute_unit_effect_units'],note='Largest count and largest absolute unit effect are not interchangeable'))
    csvout('concentration_evaluable_context',concentration)
    competing=[
      dict(explanation='ordinary naive/Tcm',support='Existing naive/memory RNA background; not an identity assignment',inconsistent='N: RNA naive -0.158815; ADT CD45RO positive 86/98, CD45RA negative 82/98; differs from selected low-context N',not_evaluable='All ordinary naive/Tcm states; same-cluster N replication (1 unit only)',minimum_independent_gap='Experimentally anchored naive/TCM/antigen-experienced comparator with calibrated background',available_in_inputs=False,evidence_grade='LIMITED_DIFFERENCE_FROM_SELECTED_N_NOT_BIOLOGICAL_EXCLUSION',source='protein_direction_distribution; RNA_cohort_contrasts; accepted reference-definition review'),
      dict(explanation='memory',support='Relative N: CD45RO positive 86/98; relative M: CD45RO positive 63/99',inconsistent='M main to same-cluster CD45RO +0.500016 to -0.1662; candidate coverage 99 to77',not_evaluable='Pure resting ordinary memory ground truth',minimum_independent_gap='Independent, experimentally defined resting memory comparator; preserved sampling units',available_in_inputs=False,evidence_grade='COMPATIBLE_BUT_NOT_EXCLUSIVE',source='protein_direction_distribution; ADT_accepted_cohort_and_LOO_context'),
      dict(explanation='activation-associated memory',support='RNA context retained; A protein PDCD1 signs 44 positive/55 negative and broad overlap',inconsistent='A not pure acute activation; RNA context above A is selection-associated, not proof of chronic antigen response',not_evaluable='Known stimulation history, duration and antigen specificity',minimum_independent_gap='Independent antigen/stimulation history with calibrated phenotype/function',available_in_inputs=False,evidence_grade='NOT_DISCRIMINATING',source='RNA_cohort_contrasts; protein_direction_distribution; reference-definition review'),
      dict(explanation='progenitor/stem-like-compatible',support='Memory-preserving RNA program is retained by frozen selection',inconsistent='No coherent additional specific protein pattern relative P/M/A; naive-like program lower than N',not_evaluable='Self-renewal, developmental capacity and CD95-supported discrimination',minimum_independent_gap='Independent functional self-renewal/differentiation evidence plus appropriate multi-protein controls',available_in_inputs=False,evidence_grade='NO_IDENTITY_UPGRADE',source='RNA_cohort_contrasts; cross_modal_evidence_interpretation; accepted literature review'),
      dict(explanation='Tpex-related',support='Selection-associated memory/context RNA and same-cohort checkpoint context',inconsistent='P: PDCD1 signs 50/49; SLAMF6 45/54; no coordinated relative elevation',not_evaluable='PDCD1 raw same-cell RNA, calibrated PD-1 intensity, persistent antigen history and functional lineage',minimum_independent_gap='Independent chronic antigen and functional differentiation evidence with background-controlled multiprotein measurements',available_in_inputs=False,evidence_grade='NOT_ESTABLISHED_NOT_BIOLOGICALLY_EXCLUDED',source='protein_direction_distribution; cross_modal_evidence_interpretation; accepted evidence ceiling')]
    csvout('competing_explanation_evidence',competing)
    claims=[]
    def claim(cid,text,file,selector): claims.append(dict(claim_id=cid,claim=text,source_path=str((T/(file+'.csv')).relative_to(ROOT)).replace('\\','/'),row_selector=selector,scope='descriptive; no independent-source identity validation'))
    claim('J01','P99/full101 and all actual references have all23 existing RNA values','join_coverage','all rows; NA_n=0')
    claim('J02','Relative N CD45RO positive86/98; PDCD1 positive90/98; CD45RA negative82/98; IL7R negative85/98','protein_direction_distribution','view=main,comparison=N,marker=CD45RO/PDCD1.1/CD45RA/IL7R.1')
    claim('J03','Relative P PDCD1 positive50 negative49; SLAMF6 positive45 negative54','protein_direction_distribution','view=main,comparison=P,marker=PDCD1.1/SLAMF6.1')
    claim('J04','Relative M CD45RO positive63/99; relative A PDCD1 44/55, SLAMF6 53/46','protein_direction_distribution','view=main,comparison=M/A,marker=CD45RO/PDCD1.1/SLAMF6.1')
    claim('J05','Largest candidate unit sample37=17/99; P PDCD1 max absolute effect sample31, SLAMF6 sample10','concentration_evaluable_context','view=main,comparison=P,marker=PDCD1.1/SLAMF6.1')
    claim('J06','P/N PDCD1 and SLAMF6 LOO preserve median signs; A CD45RO nine sign changes','ADT_accepted_cohort_and_LOO_context','view=main; inspect direction_changed_n/LOO_minimum/LOO_maximum')
    claim('J07','N entirelycluster6; M1216/1299 cluster1 while candidates37/99 cluster1','reference_composition_context','dimension=cluster,comparison=N/M')
    claim('J08','RNA naive/context differs by reference; selection-associated','RNA_cohort_contrasts','feature=score_naive_Tcm/score_memory_preserving_candidate/score_activation_dysfunction_context')
    claim('J09','Four new axes descriptive and not protein/independent functional validation','RNA_cohort_contrasts','feature starts definition_depleted_ or tissue_retention_associated')
    claim('J10','All19 proteins accounted; raw samegene RNA/ADT unavailable; CCR7/SELL rank context only','cross_modal_evidence_interpretation','all rows')
    claim('J11','same-cluster N1/1, M77/17 and A93/19; preserve reference dependence','ADT_accepted_cohort_and_LOO_context','view=same_cluster')
    claim('J12','Competing explanations remain limited or not discriminated','competing_explanation_evidence','all five explanations')
    csvout('claim_source_index',claims)
    markerrows=[]
    for marker in dict.fromkeys(x['marker'] for x in readcsv(ADT+'tables/marker_definition_dependency.csv')):
        z={'marker':marker}
        for comp in ['P','N','M','A']:
            q=d['main',comp,marker]; v=c['main',comp,marker]
            z[comp+'_cell_pos_zero_neg_NA']='/'.join(q[k] for k in ['positive_n','zero_n','negative_n','NA_n'])
            z[comp+'_unit_equal_median']=v['median']
        markerrows.append(z)
    csvout('all19_marker_readout',markerrows)
    def fmt(x): return f'{float(x):+.4f}'
    tab='|RNA既有功能轴|P|N|M|A|\n|---|---:|---:|---:|---:|\n'
    for feature,label in [('definition_depleted_HALLMARK_APOPTOSIS','去定义APOPTOSIS'),('definition_depleted_HALLMARK_GLYCOLYSIS','去定义GLYCOLYSIS'),('definition_depleted_HALLMARK_OXIDATIVE_PHOSPHORYLATION','去定义OXPHOS'),('tissue_retention_associated','retention相关')]:
        tab+='|'+label+'|'+'|'.join(fmt(r[co,feature]['median']) for co in ['P','N','M','A'])+'|\n'
    report=f'''# HUMAN-RNA-ADT-JOINT-01：固定候选的RNA与蛋白联合解释

2026-09-11 · v1 · 执行者证据，待统筹验收。

## 结论与可评价范围

现有数据支持“固定候选相对所选低context naive/Tcm代理存在不同的记忆/分化和checkpoint上下文”，但没有新增足以区分memory、activation-associated memory及Tpex相关解释的独立证据。目标仍称`CD8_target_compatible_provisional_candidate_v1`，不新增细胞亚类。[J01–J12]

Human16323/127/473未变。全101个ADT可测候选均来自GSE314596、20个working units；P99仅99候选/422原参照/19单位。额外2例只保留同barcode背景，未进入效应。N98/335/18、M99/1299/19、A99/3943/19分别报告；127、473、P99、full101和各实际参照的23个现成RNA分数/秩均有覆盖，无连接丢失。N少1例是原参照不可用，不是RNA缺失。历史transport字段未覆盖已验收可测资格。[J01]

以下正负均为候选减固定参照中位数，**不是蛋白阳性率**。细胞计数描述组成，单位中位数再等权汇总；working unit不等于donor。RNA与CLR不合成、不同参照不当独立复现。

## 差异是否普遍，而非只在少数细胞

相对N，CD45RO有86/98细胞差值为正，PDCD1为90/98（另1零、7负）；CD45RA有82/98为负，IL7R为85/98负。等权单位CLR差依次为CD45RO +1.8964、PDCD1 +1.8009、CD45RA −1.1585、IL7R −0.8059；CD45RO为16正/2负单位，PDCD1为18正/0负。因此该选定参照下的表型差异不是仅少数极端细胞造成的描述，但N全部为cluster6，不能推广成排除所有naive/Tcm。[J02]

相对原配对P，PDCD1为50正/49负，SLAMF6为45正/54负；单位差分别+0.0625（11正/8负）和−0.0910（6正/13负）。这与“整群协调升高”不符。相对M，CD45RO有63/99为正，但PDCD1仅51正/48负；相对A，PDCD1为44正/55负、SLAMF6为53正/46负。A中SLAMF6细胞多数方向与等权单位中位数−0.0172相反，正说明细胞权重与单位权重不可混用。其余蛋白不选择性省略，19项完整方向/零/NA及单位差见all19表；中位数0不等于无表达或等效。[J03–J04,J10]

最多候选单位是sample37，P中17/99（17.17%）；N为17/98（17.35%）。P中PDCD1绝对单位效应最大的是sample31，SLAMF6是sample10，并非最多细胞单位。既有v2 LOO中P的PDCD1中位数范围+0.0322至+0.0661、SLAMF6 −0.0914至−0.0855，逐一移除单位不改其总体符号；这不证明每个单位一致，也不是独立复现。A的CD45RO有9/19个有效LOO改变中位数符号，故该项更不宜作稳定总体特征。没有新增删除优化或把极端值判为原因。[J05–J06]

## RNA并列解释与参照构成

新RNA差值仅用现成分数及原ADT reference trace。相对P，naive程序+0.1022、memory-preserving +0.1226（均19/19单位正）、context +0.0620（18/19正）；相对N，naive −0.1588（18/18负）、memory −0.0418、context +0.1378。相对M/A的memory程序分别+0.1122/+0.1591；这些大体延续筛选规则，不是新的独立身份验证。M参照1216/1299来自cluster1，而候选为37/99；同cluster视图还将候选99减至77，CD45RO单位差由+0.5000变为−0.1662，不能单独归因于cluster。N同cluster只剩1例/1单位，LOO不可评价；A同cluster为93例/19单位，亦非主比较完全相同母体。[J07–J08,J11]

STATE01保留全16323的gene rank/n程序均值；BIOLOGY保留各cohort的(rank−0.5)/n及其轴均值。CCR7/SELL仅有现成秩，相对N单位差−0.5001/−0.4731，只能作对应蛋白方向上下文。PDCD1逐细胞原RNA不在输入中，保持NOT_EVALUABLE；context程序不冒充PDCD1。CD45RA/RO不等价于PTPRC单基因。[J10]

{tab}

四轴数值为本次ADT可测固定参照子集的等权单位差，并不替换全RNA/B1结果；去定义基因也只是同RNA补充，不能据APOPTOSIS断言死亡/寿命，或据其余轴证明代谢通量、驻留、自我更新。既有Scrublet修订纠正了分数导出缺口，但没有使本次联合解释成为新doublet稳健性检验。[J09]

## 竞争解释、写作与独立信息缺口

普通naive/Tcm解释与选定N比较有不一致，但广义类别未被排除；memory仍相容却不独占解释；activation-associated memory尚不能区分。progenitor/stem-like-compatible及Tpex-related最多保留原操作性相容背景，没有身份升级。五类解释的支持、不一致、NA和最小缺口逐项见竞争解释表；“不一致”仅针对当前具体主张，不是生物学不存在。[J12]

可写：“在GSE314596可评价子集中，固定候选相对所选低context naive/Tcm代理有较广泛的蛋白差值方向，而对原配对及记忆/激活相关代理的比较呈参照和单位依赖；联合RNA描述未建立额外目标特异身份。”不能写“验证了Tpex”“排除普通memory”“19名donor复现”“PD-1阳性群”或“无此细胞”。

真正有区分力的独立信息包括背景校准的多蛋白/抗原经历参照、明确刺激或持续抗原历史、独立的功能性自我更新和分化证据；现有输入均不具备。未测CD95、背景抗体QC欠文档及无逐细胞PDCD1原RNA也不补猜。不会用重复评分或事后阈值代替这些缺口。本轮到此停止，不启动新实验、数据或Mouse分析。

## 证据索引与图件

{link('逐主张来源与精确筛选键',str((T/'claim_source_index.csv').relative_to(ROOT)))}；{link('19蛋白完整读数',str((T/'all19_marker_readout.csv').relative_to(ROOT)))}；{link('竞争解释表',str((T/'competing_explanation_evidence.csv').relative_to(ROOT)))}。

新图0张：新增方向信息已在完整表中给出，复用原9张已验收图，不重复绘制。{link('原9图清单',str((T/'figure_reuse_inventory.csv').relative_to(ROOT)))}；{link('既有单位效应图',ADT+'figures/02_unit_differences.png')}；{link('最终v2敏感性图',ADT+'figures/04_reference_sensitivity_v2.png')}。旧v1 LOO/04仅为历史记录。
'''
    base.writet(base.REPORT,report)
    csvout('delivery_QA_checks',qa)
    charcount=sum('\u4e00'<=x<='\u9fff' for x in report)
    receipt=base.readj(str((RUN/'logs/exit_receipt.json').relative_to(ROOT)))
    evidence=f'''# HUMAN-RNA-ADT-JOINT-01 — EXECUTOR EVIDENCE PACKAGE

## Task / Execution status

J0–J3：数值、中文解释与独立导出QA完成；最终input pre/post和manifest由seal步骤核验后确认。科学验收仅由统筹者决定。

## What was done

仅连接冻结本地CSV；保留12既有RNA程序、4轴和7秩，复用19蛋白counts/CLR、所有原main/same-cluster/full5 ADT效应及v2 LOO。新增RNA描述仅为现成分数减原ADT trace参照中位数；候选一次、unit中位数、跨unit等权中位数。未重评分或重配对。0新图、9原图只读复用。

## Inputs / Outputs

唯一任务书SHA256：d1131a8515b03f3886a277e8da9095e50df60a61296c712eb51d1b7c624dcb0b。
输入版本与精确路径见logs/input_pre.json及最终tables/input_hashes_pre_post.csv。旧ADT59产物核验通过，旧105控制记录保留；只有当前STATUS采用行政更新后的本次pre，不回写旧hash。

主脚本：{link('executor_v1.py',base.SCRIPT)}；本交付/独立QA脚本：{link('delivery_v1.py',SELF)}。
输出根：`{RUN.as_posix()}`；全部表、日志和两个报告以manifest列精确bytes/hash。
联合报告：{link('联合解释',base.REPORT)}。必需表与增补表见tables/delivery_map.csv；主张到表行见claim_source_index.csv。

## Key results

16323/11cluster、127/473、126/1/630/60冻结边界不变；P99=99/422/19，N98/335/18，M99/1299/19，A99/3943/19；full101的额外2例只作背景。既有23RNA量在127/473、P99/full101及实际参照均无缺失；full101蛋白101×19×2=3838行。RNA描述差9108行；原ADT效应14231行原值复用。
相对N的CD45RO正86/98、PDCD1正90/98；相对P的PDCD1正50/99负49/99。不能把细胞比例当生物学重复或阳性率。详见中文报告与所有19项读数。

## QC / Resource evidence

主计算9336项检查通过（含9108条独立statistics.median参照算术核验）；本交付追加{len(qa)}项逐原值/键/方向分区及独立单位/总体中位数检查，见delivery_QA_checks.csv。数量不是科学独立证据次数。报告中文字符数{charcount}（含标题/链接文本），数值键可追溯。
主worker PID42148真实exit0；1worker×1线程，Windows记录主worker峰值{receipt['worker_os_peak_rss']} bytes；含轻量监督器保守进程树峰值上界{receipt['tree_conservative_peak_bound']} bytes，低于2GiB目标。不是系统硬限额。交付阶段独立PID、exit和资源记录在logs/delivery_retry01_exit_receipt.json；两阶段串行，不重载主分析并行运行。

## Problems found / Changes from plan

J0–J2无错误。首轮独立导出QA因原无参照列表空字符串与新表NA的文本差异exit1；参照数0、效应NA均不变。保留v1脚本及失败日志，仅在retry01识别此明确的空参照语义，不重跑数值；没有科学规则修改。保留历史transport字段，仅作为provenance；不让旧hold覆盖数值可测资格。N无原参照1例仍NA；同cluster N仅1unit的LOO不可评价。所有程序与秩保留原尺度；PDCD1原RNA缺失、其他无可比RNA项不补0，不以program替代单基因。
P/N/M/A不独立，M/A不是纯金标准；工作单位非已证donor，全部可测来自单队列。未做新的Scrublet敏感性，引用已验收修订的限制。最多细胞unit与最大绝对效应unit分别报告。

## Needs orchestrator decision / Recommended next action

仅需统筹者验收本次联合解释与证据等级；无新增科学任务建议或身份升级。RDS_reads=0、SSH_connections=0、新评分/匹配/阈值/成员更改=0、STATUS修改=FALSE、Mouse分析=FALSE。

建议下一步指令：统筹者验收本次联合解释、QA和manifest；不启动新分析。
'''
    base.writet(base.EVIDENCE,evidence)
    csvout('delivery_map',[dict(file=p.relative_to(ROOT).as_posix(),purpose='Required or supplementary traceable table; see filename and claim index') for p in sorted(T.glob('*.csv'))]+[
      dict(file=(T/'input_hashes_pre_post.csv').relative_to(ROOT).as_posix(),purpose='Written at final seal: all actual inputs pre/post'),
      dict(file=base.REPORT,purpose='J3 Chinese scientific interpretation'),dict(file=base.EVIDENCE,purpose='Executor evidence and limitations'),
      dict(file='results/HUMAN_RNA_ADT_JOINT_01_v1/run01/manifest.json',purpose='Final inventory; excludes itself')])
    base.writej(RUN/'logs/delivery_retry01_worker_summary.json',dict(pid=os.getpid(),end=base.now(),QA_passed=len(qa),chinese_characters=charcount,new_figures=0,reused_figures=9,RDS_reads=0,SSH_connections=0,memory=base.memory()))
    print(base.now(),'J3 COMPLETE',len(qa),'independent export/aggregation QA; seal pending',flush=True)

def launch():
    base.writej(RUN/'logs/delivery_retry01_source_pre.json',base.digest(SELF))
    with (RUN/'logs/delivery_retry01_stdout.log').open('x',encoding='utf-8') as out,(RUN/'logs/delivery_retry01_stderr.log').open('x',encoding='utf-8') as err:
        p=subprocess.Popen([sys.executable,'-u',str(Path(__file__).resolve()),'--worker'],stdout=out,stderr=err,cwd=ROOT)
        base.writej(RUN/'logs/delivery_retry01_start_receipt.json',dict(pid=p.pid,supervisor_pid=os.getpid(),start=base.now(),workers=1,threads=1))
        print('DELIVERY ACTUAL START',p.pid,flush=True)
        peak=0
        while p.poll() is None:
            peak=max(peak,base.memory(p._handle)['rss']+base.memory()['rss']);time.sleep(.25)
        ex=p.wait(); wm=base.memory(p._handle);pm=base.memory()
    base.writej(RUN/'logs/delivery_retry01_exit_receipt.json',dict(pid=p.pid,exit_code=ex,end=base.now(),worker_peak_rss=wm['peak_rss'],tree_sampled_peak=peak,tree_conservative_peak_bound=wm['peak_rss']+pm['peak_rss']))
    print('DELIVERY EXIT',ex,flush=True);return ex

def seal():
    pre=base.readj(str((RUN/'logs/input_pre.json').relative_to(ROOT)))
    pre.append(base.readj(str((RUN/'logs/delivery_source_pre.json').relative_to(ROOT))))
    pre.append(base.readj(str((RUN/'logs/delivery_retry01_source_pre.json').relative_to(ROOT))))
    rows=[]
    for p in pre:
        post=base.digest(p['path']);rows.append(dict(path=p['path'],pre_bytes=p['bytes'],post_bytes=post['bytes'],pre_sha256=p['sha256'],post_sha256=post['sha256'],unchanged=p==post))
    assert all(r['unchanged'] for r in rows),'RETURN: input/source drift'
    assert base.readj(str((RUN/'logs/exit_receipt.json').relative_to(ROOT)))['worker_exit_code']==0
    assert base.readj(str((RUN/'logs/delivery_retry01_exit_receipt.json').relative_to(ROOT)))['exit_code']==0
    for n in ['qc_checks','delivery_QA_checks']: assert all(r['passed']=='True' for r in load(n))
    csvout('input_hashes_pre_post',rows)
    for n in 'join_coverage cell_RNA_evidence cell_ADT_evidence protein_direction_distribution unit_distribution RNA_existing_score_contrasts reference_composition_context cross_modal_evidence_interpretation competing_explanation_evidence claim_source_index qc_checks'.split(): assert (T/(n+'.csv')).stat().st_size>0
    base.writej(RUN/'logs/seal_receipt.json',dict(status='EXECUTION COMPLETE / AWAITING ORCHESTRATOR REVIEW',utc=base.now(),inputs_unchanged=len(rows),numerical_worker_exit=0,delivery_worker_exit=0,controller_pass=False,RDS_reads=0,SSH_connections=0,STATUS_modified=False,new_figures=0,reused_figures=9))
    paths=[p.relative_to(ROOT).as_posix() for p in RUN.rglob('*') if p.is_file()]+[base.SCRIPT,SELF,'scripts/atlas/HUMAN_RNA_ADT_JOINT_01_delivery_v1.py',base.REPORT,base.EVIDENCE]
    assert len(paths)==len(set(paths))
    base.writej(RUN/'manifest.json',dict(task_id='HUMAN-RNA-ADT-JOINT-01',status='EXECUTION COMPLETE / AWAITING ORCHESTRATOR REVIEW',self_reference='Excluded; manifest written last after closed logs and receipts',artifacts=[base.digest(p) for p in sorted(paths)]))
    print('SEALED',len(paths),'artifacts',len(rows),'unchanged inputs',flush=True)

if __name__=='__main__':
    if '--worker' in sys.argv:
        try: deliver()
        except Exception: traceback.print_exc();sys.exit(1)
    elif '--seal' in sys.argv: seal()
    else: sys.exit(launch())

"""Read existing small tables only: joins, direction counts and decision text.
No new scoring, model, permutation, P value, FDR or patient pathway statistic.
"""
from pathlib import Path
from datetime import datetime, timezone
import csv, json, hashlib, shutil

B = Path(__file__).resolve().parents[1]
TAG = 'HUMAN_CD8_IFN_EVIDENCE_READOUT_20261019_v1'
O = B/'reports/planning'/TAG
T = B/'results/tables'/TAG
assert not O.exists() and not T.exists(), 'Do not overwrite an existing readout'
O.mkdir(parents=True); T.mkdir(parents=True)
sources = {}
def sha(p): return hashlib.sha256(p.read_bytes()).hexdigest()
def track(rel):
    p=B/rel; sources[str(p.relative_to(B))]=sha(p); return p
def read(rel):
    with track(rel).open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def out(name, rows):
    with (T/name).open('w',encoding='utf-8-sig',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
G='HALLMARK_INTERFERON_GAMMA_RESPONSE'
D='results/HUMAN_GSE253903_CAI41_PROGRAM_ANALYSIS_01_v1/checks/ssh10_analysis_receipt/remote/analysis/tables/'
F='results/HUMAN_CD8_FULLBACKGROUND_VALIDATION_01_v1/'
P='results/HUMAN_CD8_PROTEIN_BACKGROUND_01_v1/tables/'
dc='results/HUMAN_GSE253903_PATIENT_STATE_FUNCTION_01_v1/run01/remote/analysis/primary/patient_paired_logCPM_delta.csv'
cat=read('results/HUMAN_CD8_CORE_EVIDENCE_SYNTHESIS_01_v1/tables/cohort_estimand_and_denominator_matrix.csv')
sets=json.loads(track(F+'inputs/gene_sets41.json').read_text(encoding='utf-8'))
members=sets[G];assert len(members)==200 and len(set(members))==200
pg=read(D+'fgsea41_complete_results.csv'); dg=next(x for x in pg if x['pathway']==G)
assert len(pg)==41 and sum(x['eligible']=='TRUE' for x in pg)==36
evidence=[]; contexts=[]; member_rows=[]; delta_rows=[]; le={}
configs=[('GSE253903',7,143,467,'discovery','C1 mixed memory/Tcm/activation',D+'rank_input.csv',dc,D+'fgsea41_complete_results.csv','submitted_symbol','FDR'),
('GSE246315',8,1578,636,'external_fullbackground','author IL7R-naive',F+'GSE246315/full_nondefinition_rank.csv',F+'GSE246315/patient_deltas.csv',F+'GSE246315/full41_with_old_comparison.csv','symbol','q_BH_full_nondefinition'),
('GSE314596',16,903,399,'external_fullbackground','RNA cluster6 naive/Tcm-like',F+'GSE314596/full_nondefinition_rank.csv',F+'GSE314596/patient_deltas.csv',F+'GSE314596/full41_with_old_comparison.csv','symbol','q_BH_full_nondefinition')]
for cohort,n,ab,ref,role,bg,rp,dp,gp,symbol,qkey in configs:
    ranks=read(rp); rank={r[symbol]:r for r in ranks};assert len(rank)==len(ranks)
    deltas={r['feature_id']:r for r in read(dp)}
    g=next(r for r in read(gp) if r['pathway']==G)
    lek='leadingEdge' if cohort=='GSE253903' else 'leading_edge'
    le[cohort]=set(g[lek].split(';'))
    q=g['FDR'] if cohort=='GSE253903' else g['q_BH_all41']
    actual=36 if cohort=='GSE253903' else int(g['tested_all_n'])
    evidence.append(dict(cohort=cohort,role=role,contrast='A+B minus C+U',background=bg,patient_pairs=n,AB_cells=ab,reference_cells=ref,rank_genes=len(ranks),whole_set_n=200,coverage=int(g['size']),NES=g['NES'],P=g['pval'],q=q,family='fixed41 eligible finite P BH within cohort',family_planned=41,family_tested=actual,leading_edge_n=len(le[cohort]),source=gp))
    contexts.append(dict(cohort=cohort,role=role,background=bg,reference='frozen C+U within this background',AB_cells=ab,reference_cells=ref,patients=n,comparison='AB minus reference, not A minus B or disease minus healthy',fine_reference_subtype_proportions='NOT_ESTABLISHED_BY_TABLES_READ; no reannotation',source='results/HUMAN_CD8_CORE_EVIDENCE_SYNTHESIS_01_v1/tables/cohort_estimand_and_denominator_matrix.csv'))
    for gene in members:
        r=rank.get(gene);d=deltas.get(r['feature_id']) if r else None
        vals=[]
        if d:
            for pt,v in d.items():
                if pt in ['feature_id','definition25']:continue
                val=float(v);vals.append(val)
                delta_rows.append(dict(cohort=cohort,gene=gene,patient=pt,existing_delta=v,unit='unadjusted TMM logCPM candidate-reference; prior.count=2',source=dp))
            assert len(vals)==n
        member_rows.append(dict(cohort=cohort,gene=gene,in_full_rank=bool(r),feature_id=r['feature_id'] if r else '',logFC_existing=r['logFC'] if r else '',gene_P_existing=r['PValue'] if r else '',gene_BH_existing=r[qkey] if r else '',IFNG_leading_edge=gene in le[cohort],n_patients=n,n_delta_available=len(vals),n_delta_negative=sum(v<0 for v in vals),n_delta_positive=sum(v>0 for v in vals),n_delta_zero=sum(v==0 for v in vals),direction_note='descriptive existing gene delta; not a patient pathway score or depth-adjusted effect',rank_source=rp,delta_source=dp))
    assert sum(r['in_full_rank'] for r in member_rows if r['cohort']==cohort)==int(g['size'])

# Protein results are the same GSE314596 cohort, not new independent cohorts.
for branch,n,ab,ref,rankn in [('TR_Tcm',8,98,345,780),('TR_Tcm_depth',8,98,345,780),('TR_naive',6,186,67,808),('TR_CCR7',13,411,599,938)]:
    gp=P+branch+'_all41.csv';g=next(r for r in read(gp) if r['pathway']==G)
    evidence.append(dict(cohort='GSE314596',role='within_cohort_protein_background_'+branch,contrast='A+B minus nonAB(C+U)',background=branch+'; no cluster6 filter; RNA A/B retained',patient_pairs=n,AB_cells=ab,reference_cells=ref,rank_genes=rankn,whole_set_n=200,coverage=g['size'],NES=g['NES'],P=g['pval'],q=g['q_BH_all'],family='original fixed41 eligible BH within branch',family_planned=41,family_tested=g['BH_family_n'],leading_edge_n=len(g['leading_edge'].split(';')),source=gp))

shared=sorted(le['GSE246315']&le['GSE314596'])
assert shared==['CD74','GZMA','HLA-A','HLA-B','HLA-DRB1','IRF1','MT2A','PSMB9','PSME1','TNFAIP3']
three=sorted(set(shared)&le['GSE253903'])
sharedrows=[]
for gene in shared:
    row={'gene':gene,'in_all_three_leading_edges':gene in three}
    for c, *_ in configs:
        x=next(x for x in member_rows if x['cohort']==c and x['gene']==gene)
        for k in ['in_full_rank','IFNG_leading_edge','n_delta_negative','n_delta_available','logFC_existing','gene_BH_existing']:row[c+'_'+k]=x[k]
    sharedrows.append(row)
out('EVIDENCE_EXISTING_IFNG.csv',evidence)
out('REFERENCE_CONTEXT.csv',contexts)
out('ALL200_MEMBERS_THREE_RNA_COHORTS.csv',member_rows)
out('EXISTING_MEMBER_PATIENT_DELTAS.csv',delta_rows)
out('SHARED_LEADING_EDGE_DIRECTION_COUNTS.csv',sharedrows)
out('ALL_LEADING_EDGES.csv',[{'cohort':c,'gene':g} for c in le for g in sorted(le[c])])

# Read only pertinent existing reports/receipts for the decision's evidence boundaries.
for path in ['reports/planning/HUMAN_CD8_FULLBACKGROUND_AND_GSE234077_PREP_20261019/PLAN_REVIEW.md','results/HUMAN_CD8_IFN_FOLLOWUP_01_v1/reports/RESULTS.md','results/HUMAN_CD8_FULLBACKGROUND_VALIDATION_01_v1/receipts/P16_PLATFORM_IMPACT.json','results/HUMAN_CD8_PROTEIN_BACKGROUND_01_v1/reports/RESULTS.md','PROJECT_CURRENT.md','STATUS.md']:
    track(path)
abr=read('results/HUMAN_CD8_CORE_EVIDENCE_SYNTHESIS_01_v1/tables/decision_program_values.csv')
assert len([x for x in abr if x['pathway']==G])==1
out('A_MINUS_B_SEPARATE_EXISTING_IFNG.csv',[x for x in abr if x['pathway']==G])

one='''# IFNγ现有证据与下一步｜只读决策稿

2026-10-19。**建议保留IFN响应为优先验证的候选主线，但尚不足以立为已证实的独立机制。先完成已有证据归位，再准备一个独立队列的预设验证，不为增加阳性数盲目扩队列。** 以下均为既有结果解释；本轮只有查表、合并和计数。

|RNA队列／角色|相近参照背景；配对数；AB/参考|全非定义排序；IFNγ覆盖|NES / 原P / 原all41 q|
|---|---|---|---|
|GSE253903／发现|C1混合记忆/Tcm/活化；7；143/467|853；33/200|−1.728650 / 0.00502141 / **0.0164337**|
|GSE246315／外验|作者IL7R-naive；8；1578/636|3447；81/200|−1.340283 / 0.0489289 / **0.116206**|
|GSE314596／外验|RNA cluster6 naive/Tcm-like；16；903/399|1159；38/200|−1.700460 / 0.00690449 / **0.0182476**|

均为冻结A+B减背景内C+U，患者配对；各自41计划集合中36/38/37个有效项的原BH。发现端853是其全部可检验非定义基因，不能与外验旧853目标限制混为一谈。**“三个RNA队列两个显著、一个不显著”计数成立；正确证据层级是发现集阳性，两个外验中一个校正支持、一个方向支持。** GSE314596蛋白主门（CCR7⁺RA⁻RO⁺、无cluster6筛选）8对98/345、780排序、28/200覆盖，NES−1.664908、P0.0121624、q0.0364871；深度分支q0.0309211是同队列补充，不能算第四队列或第二个独立阳性外验。A−B是另一问题，原IFNγ q为314596的0.0560332、246315的0.229654，不能借用AB−参考的支持。

**成员和患者层面：** 两外验leading edge分别32、15个，共同10个：CD74、GZMA、HLA-A、HLA-B、HLA-DRB1、IRF1、MT2A、PSMB9、PSME1、TNFAIP3。下表为这些基因现成delta<0的患者数（246315/8；314596/16）：

|成员|负向患者|成员|负向患者|
|---|---|---|---|
|CD74|5/8；16/16|GZMA|8/8；15/16|
|HLA-A|8/8；15/16|HLA-B|8/8；15/16|
|HLA-DRB1|6/8；14/16|IRF1|5/8；11/16|
|MT2A|4/8；12/16|PSMB9|7/8；10/16|
|PSME1|8/8；12/16|TNFAIP3|6/8；13/16|

三队列共同leading edge仅CD74、GZMA、HLA-A、HLA-DRB1、PSMB9五个；IRF1、MT2A、TNFAIP3在发现端拟合效应为正，不能把两外验十成员全称为三队列同向。上述是未调整TMM logCPM的AB−参考差值，非新通路评分、深度调整效应或患者通路一致率。共同成员不是十个单基因阳性：例如P8的HLA-DRB1全基因q0.1211，MT2A仅4/8负向。完整200成员、缺失与所有原值随表保留，不只展示共同leading edge。

**能解释与尚未知：** 扩展排序背景后P8旧q0.02704变为0.11621，这是已验证的背景敏感性；不是证明“没有效应”。P8有更多细胞和更高IFN覆盖，不能单归因于样本小。三队列参照身份、覆盖、患者差异及选择过程均不同，未做分解分析，不能断言谁造成差别；NES也不是可直接合并的效应量。P16平台微差不改变排序/符号/显著性，已修复。既有蛋白IFN拆解12家族无q<0.05，仍不能区分配体特异IFNγ、共享IFN反应或活化/效应程序，更不等于IFNγ产生低、受体缺陷或因果抑制。

**下一步（计划，未启动）：** 优先GSE234077，只回答“冻结AB相对可比CD8背景的低IFNγ响应，能否在独立来源、完整基因排序和原预定家族下重现，并有相容成员/患者方向？”不以选集合、挑门或换阈值追显著。先等待作者最终保留条码、CD8/淋巴亚型注释及条码改名映射，确认nFeature上限2500/10000冲突、双细胞规则与样本/池化对应。现有10库中2库池化，不能拆为个体重复；可用配对数尚未知。输入已接入不等于已获作者最终注释或具备正式分析资格。通过可比性核对、预设方案并获授权后才运行；充分覆盖仍不支持则收窄为背景依赖关联，不无止境扩队列找阳性。Fan TCR仅等待RNA衔接，已完成克隆统计不重做；临床不再扫指标。

**已验证**是表中原值和描述计数；**待验证**是作者QC、背景可比性及机制；**计划**仅为上述独立验证。未改科学结果、项目状态或冻结阈值，无新评分/DE/GSEA/P/q。底层文件及SHA见[SOURCES_AND_NOTES.md](SOURCES_AND_NOTES.md)。
'''
(O/'ONE_PAGE_DECISION.md').write_text(one,encoding='utf-8')
tablebase='../../../results/tables/'+TAG+'/'
notes='''# 底层证据与只读汇总说明

本轮按用户批准的“先做第一项”完成三队列证据表、贡献成员、现成患者差值方向、参照身份与覆盖核对。没有新科学统计；成员方向计数只是既有逐患者值与零比较。原始counts/RDS不读取，无联网、无新模型或软件安装，无邮件发送，不改PROJECT_CURRENT/STATUS。

## 交付表

'''
for file in T.glob('*.csv'):notes+=f'- [{file.name}]({tablebase}{file.name})\n'
notes+='''
全部200个IFNγ成员×三个RNA队列=600行保留，未可评成员留空，不把零覆盖当零效应。患者长表只包含全非定义排序中现成可评成员的原差值。leading edge为各自既有GSEA输出，无新筛选规则；两外验共享10个，三RNA队列共同leading edge为：'''+', '.join(three)+'''。这些是集合交集描述，不新增检验或新签名。

## 关键原文件

|对象|项目内原路径|
|---|---|
|发现端IFNγ NES/P/q/LE|'''+D+'''fgsea41_complete_results.csv|
|发现端全部853排序、单基因原P/q|'''+D+'''rank_input.csv|
|发现端患者原差值|'''+dc+'''|
|两完整背景GSEA|'''+F+'''GSE246315/full41_with_old_comparison.csv；GSE314596同名文件|
|两完整背景单基因效应/原P/q|'''+F+'''GSE246315/full_nondefinition_rank.csv；GSE314596同名文件|
|两完整背景患者原差值|'''+F+'''GSE246315/patient_deltas.csv；GSE314596同名文件|
|蛋白主门和敏感性|'''+P+'''TR_Tcm_all41.csv、TR_Tcm_depth_all41.csv、TR_naive_all41.csv、TR_CCR7_all41.csv|
|另一个contrast：A−B|results/HUMAN_CD8_CORE_EVIDENCE_SYNTHESIS_01_v1/tables/decision_program_values.csv|
|原蛋白IFN12拆解|results/HUMAN_CD8_IFN_FOLLOWUP_01_v1/reports/RESULTS.md|
|GSE234077输入资格与待作者问题|reports/planning/HUMAN_CD8_FULLBACKGROUND_AND_GSE234077_PREP_20261019/PLAN_REVIEW.md|

## 解释限制

三队列参照均为各自冻结背景内C+U；“C1混合记忆/Tcm/活化”“IL7R-naive”“cluster6 naive/Tcm-like”来自既有注释与任务说明，不代表重新验证过身份纯度。本次读到的这些结果表不能给出参照内naive/Tcm/近期活化的精确组成比例；未重新注释或将标签当作比例，不据此归因。两外验81/200与38/200的覆盖差异是实测结果，不能据覆盖高低推断某个队列必然更显著。

所有q均抄录原预定家族；不新合并FDR，不合并NES，不生成新置信区间或新患者通路分数。发现端选择条件仍存在，因此不当成独立验证。P8全背景与旧受限背景来自同一模型问题，背景比较不是新增独立研究。蛋白分支与RNA在同一GSE314596中共享队列来源，且A/B仍由RNA定义；蛋白是背景定义层，不是IFN蛋白功能测定。

三个队列差异可能涉及背景/患者结构等，但本轮没有进行正式异质性或机制分解。“未显著”不证明零效应，q不同也不等于两个队列效应差异显著。单纯以样本量解释P8缺乏依据。P16平台差异已由原环境复现与两份模型检查排除为此次方向/判定差异来源；不得转译为生物学机制。

GSE234077接入现有83,121条码/10库，尚不是作者最终65,920个细胞名单；不通过调阈值凑数。作者回复需求和池化限制沿用已完成准备，不在本轮补算。Fan TCR和临床边界按父线程最新明确要求保留。
'''
(O/'SOURCES_AND_NOTES.md').write_text(notes,encoding='utf-8')
shutil.copy2(Path(__file__),O/Path(__file__).name)
for p,h in sources.items():assert sha(B/p)==h,p
out('SOURCE_HASHES.csv',[{'source':p,'sha256_before':h,'sha256_after':sha(B/p)} for p,h in sources.items()])
receipt={'at':datetime.now(timezone.utc).isoformat(),'status':'READ_ONLY_SUMMARY_COMPLETE','source_files':len(sources),'all_source_hashes_unchanged':True,'members_rows':len(member_rows),'delta_original_rows':len(delta_rows),'shared_two_external_LE':shared,'shared_three_RNA_LE':three,'new_models':0,'new_GSEA':0,'new_scores':0,'new_P_or_q':0,'project_state_changed':False,'execution_blockers':[],'planned_GSE234077_gate':'author final QC/annotation and comparability, separate approval before scientific execution'}
(O/'RECEIPT.json').write_text(json.dumps(receipt,ensure_ascii=False,indent=2),encoding='utf-8')
print(json.dumps(receipt,ensure_ascii=False))
print('SHARED_COUNTS',json.dumps(sharedrows,ensure_ascii=False))

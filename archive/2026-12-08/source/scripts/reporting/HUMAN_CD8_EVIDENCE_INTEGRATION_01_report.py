"""Package already accepted evidence; no expression reads or new scientific estimates."""
from pathlib import Path
import csv
import hashlib
import json
import sqlite3

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / 'reports/HUMAN-CD8-EVIDENCE-INTEGRATION-01'
OUT.mkdir(parents=True, exist_ok=True)
STATUS_HASH = '76b14c685c1d9edb0ee3966e1809e9259ea65672a17ccf78e1cda0041367b69b'
def sha(p): return hashlib.sha256(p.read_bytes()).hexdigest()
assert sha(ROOT/'STATUS.md') == STATUS_HASH
paths = {
 'state': 'STATUS.md',
 'identity': 'reports/CD8-IDENTITY-01_orchestrator_acceptance.md',
 'target': 'reports/CD8-TARGET-01_orchestrator_freeze.md',
 'target_summary': 'results/tables/atlas_CD8_target01_proposed_freeze_summary.csv',
 'adt': 'results/tables/atlas_CD8_target01_ADT_validation.csv',
 'b0': 'reports/B0-CD8-CANDIDATE-DISTRIBUTION-01_orchestrator_acceptance.md',
 'b1': 'reports/B1-MATCH-TR1_orchestrator_acceptance_and_B1_freeze.md',
 'b1_execution': 'reports/B1-CD8-FUNCTION-01_executor_evidence.md',
 'biology': 'reports/HUMAN-CD8-BIOLOGY-01_run05_retry01_controller_acceptance_v1.md',
 'interpretation': 'reports/HUMAN-CD8-BIOLOGY-01_run05_ir1_restart01_interpretation_addendum_v1.md',
 'repair': 'reports/HUMAN-SCRUBLET-RESTORE-01_run02_controller_acceptance_v1.md',
 'cohorts': 'results/HUMAN_CD8_BIOLOGY_01_v1/run05_retry01/tables/cohort_coverage.csv',
 'donors': 'results/HUMAN_CD8_BIOLOGY_01_v1/run05_retry01/tables/candidate_proportion_by_donor_condition.csv',
 'sample': 'results/HUMAN_CD8_BIOLOGY_01_v1/run05_retry01/tables/candidate_proportion_by_sample.csv',
 'dependency': 'results/HUMAN_CD8_BIOLOGY_01_v1/run05_retry01/tables/contrast_definition_dependency.csv',
 'axes': 'results/HUMAN_SCRUBLET_RESTORE_01_v1/run02/tables/compact_axis_comparison.csv',
 'all13': 'results/HUMAN_SCRUBLET_RESTORE_01_v1/run02/tables/all13_scrublet_comparison.csv',
 'claims': 'results/HUMAN_SCRUBLET_RESTORE_01_v1/run02/tables/claim_evidence_table.csv',
}
registry = []
for key, rel in paths.items():
 p = ROOT/rel
 assert p.is_file() and p.suffix.lower() != '.rds'
 registry.append({'source_id':key,'relative_path':rel,'absolute_path':str(p),'bytes':p.stat().st_size,'sha256':sha(p)})
def rows(key):
 with (ROOT/paths[key]).open(encoding='utf-8-sig',newline='') as f: return list(csv.DictReader(f))
cohorts = rows('cohorts')
assert sum(int(r['CD8_n']) for r in cohorts)==16323
assert sum(int(r['candidate_n']) for r in cohorts)==127
assert sum(int(r['supporting_n']) for r in cohorts)==473
assert sum(int(r['CD8_positive_samples']) for r in cohorts)==49
assert sum(int(r['candidate_positive_samples']) for r in cohorts)==27
axes = rows('axes')
assert len(axes)==16 and all(r['direction_vs_primary']=='SAME' for r in axes)
assert sum(r['new_permitted_claim']=='LIMITED_CONSISTENT_SAME_RNA_TRANSCRIPTIONAL_DIRECTION' for r in axes)==9

data = {}
def records(key, columns, values):
 data[key] = [dict(zip(columns, row)) for row in values]

records('stage', ['order','question','done','known','unanswered'], [
 [1,'这群细胞分出来了吗？','已完成图谱、CD8注释及规则身份筛选','16,323个CD8中固定127个候选；473个另列supporting，二者不交叠','规则集合不是已确证细胞类型；高置信度目标身份仍为0'],
 [2,'它们分布在哪里？','已完成cohort、sample、已核实donor的分布统计','127个分布在27/49个有CD8的采样单位；121个来自GSE314596','不能把来源分布解释为组织空间位置，也没有回答疾病导致的变化'],
 [3,'和其他CD8有什么不同？','已完成局部匹配及N/M/A参照比较','126个进入固定1:5比较；存在参照相关的RNA程序方向','未排除普通记忆/激活解释；多个评分不是多个独立验证'],
 [4,'技术因素是否检查过？','已完成限定匹配敏感性、单位剔除和Scrublet恢复','修复了漏传低分；四新轴×四参照在该视图16/16同向','原匹配不平衡、测序深度、来源优势及部分参照反转仍在'],
 [5,'身份、疾病作用和功能证明了吗？','已完成可估计性与证据等级裁定','可以描述候选的转录状态；不能宣称疾病效应或confirmed Tpex','精确候选的独立身份支持、临床单位和真实功能仍缺证据'],
])
unit_note = {
 'GSE314596':('22/26 working units','donor与condition仍未知','主要RNA描述来源；不是独立donor复现'),
 'GSE198750':('4/5 libraries；3 donors','Non-diseased reference','5个候选在3供体为1/3/1；稀疏来源支持，不是疾病对照检验'),
 'GSE184073':('1/2 pooled units','SAP/ACS pools','1个为SAP pool个例；CD45富集，不入全组织分母'),
 'GSE131778':('0/7有CD8的libraries','Atherosclerosis；4来源供体组','3供体组有CD8；无候选不能验证功能阴性'),
 'GSE317680':('0/9有CD8的samples；7 Pt','Ctl / Athero / CAV分开','CD8仅33/6/9；全零候选不足以开展比例差异推断'),
}
data['distribution']=[]
chart_sql = (OUT/'chart_source.sql').read_text(encoding='utf-8')
with sqlite3.connect(':memory:') as db:
 db.execute('CREATE TABLE cohort_coverage (dataset TEXT, candidate_n INTEGER, CD8_n INTEGER)')
 db.executemany('INSERT INTO cohort_coverage VALUES (?, ?, ?)', [(r['dataset'],int(r['candidate_n']),int(r['CD8_n'])) for r in cohorts])
 ordered_chart_rows = db.execute(chart_sql).fetchall()
for cohort, candidate_n, cd8_n in ordered_chart_rows:
 r = next(x for x in cohorts if x['dataset']==cohort)
 u,c,n=unit_note[r['dataset']]
 data['distribution'].append({'cohort':r['dataset'],'candidate_n':int(r['candidate_n']),'cd8_n':int(r['CD8_n']),
   'fraction':f"{int(r['candidate_n'])}/{int(r['CD8_n'])}（{float(r['proportion'])*100:.4f}%）",'units':u,'condition':c,'meaning':n})

records('references',['order','comparison','scope','what_it_tests','limit'],[
 [1,'B1固定局部参照','126候选 / 630唯一参照 / 60层','同cohort、同working unit、同冻结cluster内的相对RNA状态','1个原unmatched不参与；不平衡未达原门槛，不能说充分匹配'],
 [2,'N：naive/Tcm-compatible','同cohort、同unit；不重新挑对照','是否不同于原naive/Tcm相容状态','不是已确证纯naive/Tcm；APOPTOSIS、retention对cluster构成敏感'],
 [3,'M：GZMK记忆代理','既有GZMK transitional/boundary角色','是否不同于GZMK记忆/过渡背景','不是已确证的静息ordinary memory，不能据此排除所有普通memory'],
 [4,'A：激活/边界代理','既有activation、stress、unresolved角色','是否不同于该激活相关混合背景','不是纯短期activation；与M有74个参照重叠，不是独立重复'],
])

records('identity_competition',['order','explanation','support','against_or_insufficient','remaining'],[
 [1,'Tpex相关 / 前体相容解释','127按memory、context及边界多规则形成；局部B1中memory/context较高、terminal/NK较低；旧工作分类ADT偏CD45RO、PDCD1/TIGIT','筛选特征不能证明自己；高置信度目标0；9个cluster异质、深度梯度明显；蛋白不是精确127集合的独立验证','尚不能排除普通记忆/激活；缺可靠的精确候选组合表型与独立来源；无自我更新、分化或疾病作用证明'],
 [2,'普通naive/Tcm解释','候选保留TCF7/CCR7等记忆相关特征；早期大候选池中存在与naive/Tcm难区分者','127来源的context arm及旧ADT比naive参照更激活/记忆化；但不能把早期153细胞的结论直接套给最终127','部分RNA有差别不等于排除naive/Tcm；精确候选同单位的组合蛋白仍未闭合'],
 [3,'GZMK / 普通记忆解释','早期身份判别有GZMK/activated overlap；memory蛋白不是目标特异；相对naive背景可见GZMK升高','相对同cluster局部参照，GZMK及terminal程序较低且方向稳定；相对M有部分额外RNA差别','两个比较基线不同，并不矛盾；M不代表所有ordinary memory，仍不能证明独立新身份'],
 [4,'激活或应激相关memory解释','context、NR4A等及旧ADT支持激活/记忆表型；早期与naive比较存在activation/transition重叠','局部B1的IFN、cycling、IEG没有稳定一致增强；不足以把全部信号归为单一IFN/stress','不能据“没有稳定增强”排除近期激活；A参照混合，缺持续耗竭与短期激活的独立判别'],
])

records('findings',['order','finding','basis_and_support','restriction','allowed_and_gap'],[
 [1,'可重复使用的127候选集合','target freeze：多程序规则+条码；strict overlap 21；分散9个cluster','高置信度0；深度四分位候选数4/13/38/72；规则与身份不能混同','【操作性结果】可固定研究，不是生物学类型；缺独立身份判别'],
 [2,'并非只有一个样本有候选','B0及新分布：27/49有CD8单位；最大unit19/127；top3=54/127','121/127来自单一cohort，working unit未认证为donor','【描述】多采样单位出现，不是多donor或跨cohort稳健复现；缺单位/临床映射'],
 [3,'局部参照下GZMK/terminal/NK及跨谱系程序较低','B1主匹配；TR1 50/50重抽样及规定敏感性维持方向','B1深度SMD0.1398；TR1未改善整体；选择/边界程序仍有依赖','【条件支持】低terminal相关RNA特征；不能证明Tpex、低真实杀伤或谱系纯度'],
 [4,'有少量基因层面的结构化支持','旧conditional pseudobulk：7个GSE314596 working units；GZMH/NKG7/GZMA向下；TR1 2,079/2,132可比基因同方向','不是7个已验证donor；TCF7/BCL2/NR4A/TIGIT有定义依赖；NR4A1未保持原FDR标准','【支持】同RNA表达差异，不是独立功能或身份验证；不能称正式疾病pseudobulk'],
 [5,'新功能轴补充了不只靠定义marker的描述','固定去定义基因的APOPTOSIS/GLYCOLYSIS/OXPHOS及retention；部分同unit方向一致','同RNA并非独立模态；N的两轴反转；多个代谢方向不一致','【有限同RNA支持或描述】详见16项表；不解释为代谢通量、凋亡率或实际驻留能力'],
 [6,'蛋白可支持memory/activation背景','旧Human ADT：activated-overlap分类194/249映射；相对naive参照CD45RO、PDCD1/TIGIT较高','较大working class不是127；未映射为NA；蛋白背景与组合不足以认证','【异模态、非精确集合】不能写127的蛋白验证PASS；最小缺口是现有exact-set ADT可评价性与独立性'],
 [7,'Scrublet技术缺口已修复','13,330个主cohort CD8精确score恢复；159 high、候选2 high；原低分视图双方都筛','≤0.2不保证singlet；其他2,993无score；作者算法版本/参数未知','【技术支持】原导出漏列不再当未评分；不能写双细胞影响完全排除'],
 [8,'非疾病差异结论','GSE198750 3donor的5候选；GSE184073 1pool个例；另两cohort无候选','主cohort临床未知；0/0为NA；同Pt配对不独立，pool不能拆donor','【不可判断】无Disease vs Control效应；不能把跨cohort比例差异归因疾病'],
])

short_axis={'definition_depleted_HALLMARK_APOPTOSIS':'去定义APOPTOSIS','definition_depleted_HALLMARK_GLYCOLYSIS':'去定义GLYCOLYSIS','definition_depleted_HALLMARK_OXIDATIVE_PHOSPHORYLATION':'去定义OXPHOS','tissue_retention_associated':'retention相关'}
data['axis_effects']=[]
for i,r in enumerate(axes,1):
 data['axis_effects'].append({'order':i,'comparison':r['contrast'].replace('B1_fixed_1to5','B1固定参照'),'axis':short_axis[r['feature']],
  'primary':f"{float(r['primary_effect_unchanged']):+.6f}",'scrublet':f"{float(r['new_scrublet_effect']):+.6f}",
  'unit_support':f"{r['primary_qualified_units']}单位 / {float(r['primary_agreement_unchanged'])*100:.1f}%同向",
  'interpretation':'有限一致同RNA方向' if r['new_permitted_claim']=='LIMITED_CONSISTENT_SAME_RNA_TRANSCRIPTIONAL_DIRECTION' else '只描述；不作稳定身份依据'})

records('gaps',['priority','question','why_and_material','deliverable_stop','outcome'],[
 [1,'主cohort样本是否独立、condition到底是什么？','现有working-unit比例与RNA描述不能转成donor/疾病结论。需作者/正式补充资料提供sample—collection—donor—tissue/condition映射；不能靠年龄性别指纹或旧HF代码猜测','【计划，不执行】一张有出处的映射及每项可用/未知/冲突表；若仍无法核实，停止疾病路线，不重复审计已有表达','核实后仅先评估独立性、组别与候选覆盖；不自动授权疾病检验。未核实时论文维持队列内状态描述'],
 [2,'精确127的组合表型能否区别普通memory与activation？','旧Human ADT为working-class级，不是exact127。可先确认现有同细胞蛋白资料和预存映射是否足够；身份强命名需独立来源/正交联合证据，不能靠RNA重复打分','【计划，不执行】精确集合×同单位冻结参照的ADT覆盖/可辨性清单；仅存在新增信息时另行预注册组合比较；无coverage或无鉴别性即收口，不换cutoff、扩阳性','仅memory/activation表型→保留竞争解释；有独立组合支持→最多提高compatible等级，不能自动confirmed Tpex'],
 [3,'是否真有自我更新/持续性或特定功能？','RNA代谢、apoptosis和retention只是状态线索；现有材料不能证明真实能力。仅当论文必须提出功能主张，才与导师选择一个有区分力的实验问题','【条件性远期计划】先确定一个终点及对照：例如候选相容表型与普通memory的持续增殖/分化能力；记录可行性、独立样本及预设判据，无材料则不启动','支持→增加相应功能层证据；不支持→撤去该功能主张而不删127。没有实验不能用新算法替代'],
])

manifest={'version':1,'surface':'report','title':'人体CD8候选：已有证据与下一步验证','description':'截至2026年9月10日；既有验收结果的中文整合，不是新分析或新阶段授权。','generatedAt':'2026-09-10T00:00:00+08:00','blocks':[],'tables':[],'charts':[],'sources':[]}
for item in registry:
 manifest['sources'].append({'id':item['source_id'],'label':Path(item['relative_path']).name,'path':item['relative_path'],
 'query':{'description':'本项目已保存证据；本报告只读取并整理。旧Scrublet覆盖解释由repair验收更新，其余历史范围不扩大。','tables_used':[item['relative_path']]}})
manifest['sources'].append({'id':'synthesis','label':'本报告证据整合表（附逐项来源）','path':'evidence_tables.json','query':{'description':'Controller对已验收来源作人工叙述性整合；不产生新表达效应、统计检验或身份判定。详见source_registry.json与claim_trace.json。','tables_used':list(paths.values())}})
cohort_source = next(s for s in manifest['sources'] if s['id']=='cohorts')
cohort_source['query'].update({
 'language':'sql','engine':'SQLite in-memory; report presentation only',
 'sql':chart_sql,
 'description':'把既有cohort_coverage.csv的5行原数量装入内存表后，仅SELECT并排序作图。不是上游计数或新科学分析；其余单位语义来自已验收metadata，见source registry。',
 'tables_used':['cohort_coverage','results/HUMAN_CD8_BIOLOGY_01_v1/run05_retry01/tables/cohort_coverage.csv']
})
def md(key,title,body,source=None):
 b={'id':key,'type':'markdown','body':f'## {title}\n\n{body}'}
 if source:b['sourceId']=source
 manifest['blocks'].append(b)
def table(key,title,cols,source='synthesis',sort='order',desc=False):
 # Materialize an actual presentation-only SQL projection for the native renderer.
 # Values are reviewed result strings/Controller synthesis, not scientific estimates.
 fields=list(data[key][0])
 quoted=lambda v:'"'+v.replace('"','""')+'"'
 sql=f'SELECT * FROM {quoted(key)} ORDER BY {quoted(sort)} '+('DESC' if desc else 'ASC')+';'
 with sqlite3.connect(':memory:') as db:
  defs=','.join(quoted(f)+(' INTEGER' if isinstance(data[key][0][f],int) else ' TEXT') for f in fields)
  db.execute(f'CREATE TABLE {quoted(key)} ({defs})')
  db.executemany(f'INSERT INTO {quoted(key)} VALUES ({",".join("?" for _ in fields)})', [[r[f] for f in fields] for r in data[key]])
  data[key]=[dict(zip(fields,row)) for row in db.execute(sql).fetchall()]
 native_source={'id':'display_'+key,'label':title+'：已验收证据的报告投影','path':'evidence_tables.json',
 'query':{'engine':'SQLite in-memory; report presentation only','language':'sql','sql':sql,
 'description':'仅对evidence_tables.json中对应已整理表排序展示；无新科学聚合或推断。该表的原始来源和hash在claim_trace.json与source_registry.json。',
 'tables_used':[key,'evidence_tables.json']+([paths[source]] if source in paths else list(paths.values()))}}
 manifest['tables'].append({'id':key,'title':title,'dataset':key,'source':native_source,'defaultSort':{'field':sort,'direction':'desc' if desc else 'asc'},'columns':[{'field':c,'label':l,'type':'text'} for c,l in cols]})
 manifest['blocks'].append({'id':'table_'+key,'type':'table','tableId':key})
manifest['blocks'].append({'id':'title','type':'markdown','body':'# '+manifest['title']})
md('summary','一页速读 · Executive Summary',
 '''- **已经完成的，不需要再从头做：** CD8注释、127候选冻结、来源分布、局部匹配以及naive/Tcm、GZMK记忆、激活相关参照比较均已完成。近期功能表征和Scrublet修复也已验收。
- **最可靠的发现：** 这是一个可追溯的操作性CD8候选集合；在主导队列内，相对特定参照有低terminal/cytotoxic相关RNA特征，以及部分额外功能程序方向。不是已确证Tpex。
- **尚未回答的：** 普通记忆与激活相关记忆仍是竞争解释；主队列donor/condition未知，不能推断疾病改变了候选比例；RNA分数不等于真实功能。
- **下一步应补能改变解释的证据，而不是更多相同评分：** 先解决主队列的单位/临床身份；如需提高细胞身份等级，再确认现有精确候选蛋白证据能否提供新增区分。Mouse身份分支保持关闭；本报告不启动任何验证。''','synthesis')
md('stage_intro','1. 完成了哪些工作，仍有哪几个科学问题',
 '下表的“已完成”指相应计算或证据裁定已完成，并不意味着右侧科学问题已经得到肯定答案。研究主体始终是固定127个候选；473个supporting既不是目标群，也不是阴性对照。','synthesis')
table('stage','项目现状对照',[('order','序'),('question','科学问题'),('done','已完成'),('known','已经知道'),('unanswered','仍未回答')])
md('distribution_intro','2. 候选不只在一个样本，但几乎由一个队列贡献',
 '全体比例是127/16,323（0.7780%），仅代表采集到的CD8内份额。121个候选来自GSE314596；其他队列合计只有6个。图中的柱高是候选细胞数，不是疾病效应、供体数量或独立验证次数。','synthesis')
manifest['charts'].append({'id':'origin_chart','title':'各队列候选细胞数','subtitle':'固定127细胞；细胞数不代表疾病效应或独立重复数','type':'bar','dataset':'distribution','sourceId':'cohorts','valueFormat':'number','encodings':{'x':{'field':'cohort','type':'nominal','label':'队列'},'y':{'field':'candidate_n','type':'quantitative','label':'候选细胞数'},'tooltip':[{'field':'fraction','type':'nominal','label':'候选/CD8'},{'field':'units','type':'nominal','label':'单位覆盖'}]}})
manifest['blocks'].append({'id':'origin_chart_block','type':'chart','chartId':'origin_chart'})
md('distribution_detail','来源差异不能替代疾病比较',
 '下表保留各队列不同的分母和单位语义，不能把非病变队列与主队列直接拼成正常/疾病两组。GSE198750三个供体候选数为1/3/1；GSE184073的1个细胞来自SAP混池，不是一名患者的独立验证。注册单位没有CD8时0/0保持NA，不显示为0%。','synthesis')
table('distribution','队列与统计单位',[('cohort','队列'),('fraction','候选/CD8'),('units','覆盖'),('condition','分组信息'),('meaning','可作何种解释')],sort='candidate_n',desc=True)
# Default-sort fields must be displayed by the canonical table contract.
manifest['tables'][-1]['columns'].insert(1,{'field':'candidate_n','label':'候选数','type':'number'})
md('concentration','分布检查已经做过，不必把它再列为未完成',
 '候选出现于27/49个有CD8的单位；最大单位sample20贡献19/127（14.96%），top 3贡献42.52%，top 5贡献59.06%。这削弱“只由一个样本产生”的解释，但不能消除单cohort占95.28%的限制。样本来源也不告诉我们它们位于斑块的哪个空间区域。','b0')
md('refs_intro','3. 比较已经完成，但“和谁比”会改变答案',
 'B1回答同cluster局部差别，N/M/A回答相对既有语义角色的差别，两者不是同一个估计量。所有参照都排除127与473，不能为了差异明显再挑对照。M与A有重叠，也不能当成互相独立的验证。','synthesis')
table('references','参照的含义',[('order','序'),('comparison','比较'),('scope','固定范围'),('what_it_tests','回答什么'),('limit','不可越过的边界')])
md('identity_intro','4. 对Tpex有相容线索，但竞争解释尚未分开',
 '证据有四层：①候选定义本身；②同一RNA中的补充描述；③不同模态支持；④真正独立来源支持。去除定义基因可减少循环论证，但仍不会把同一RNA变成独立证据。旧B1称“orthogonal”的程序在这里仅按其具体依赖解释，不视为身份认证。','synthesis')
table('identity_competition','竞争解释证据表',[('order','序'),('explanation','竞争解释'),('support','支持线索'),('against_or_insufficient','反对或不足'),('remaining','仍不能区分什么')])
md('identity_context','早期身份证据不能被最近的功能轴替代',
 '最终127分散于9个cluster，高置信度目标数仍为0；其深度四分位数量为4/13/38/72，存在检测深度关联。早期身份阶段里“153个无法与naive/Tcm区分”是较大候选池的结论，不是说最终127里有153个，也不能推算到127。相对naive参照有GZMK/activation重叠，而相对局部CD8参照GZMK较低，两个结果可以同时成立。','synthesis')
md('adt_context','Human蛋白有记忆/激活线索，但不是127精确集合验证',
 '旧Human ADT中，activated-overlap工作分类249个细胞有194个映射，较naive参照呈CD45RO、PDCD1/TIGIT较高、CD45RA及CCR7/SELL较低。这个比较来自较大工作分类，不应转述为“127个候选蛋白验证阳性”。未映射保持NA；PDCD1阳性和memory表型本身均不能确证Tpex。Mouse的ADT/TCR结果也不能借来填补Human的同细胞证据。','adt')
md('findings_intro','5. 可以写进结果的内容，以及必须一起写的限制',
 '以下将支持、不利证据和剩余缺口放在同一行。结果并非全无信息：它们限制了若干简单解释，并给出了可重复使用的转录状态描述。但重复评分、多个敏感性视图和大量质控检查都不是独立生物学重复。','synthesis')
table('findings','发现与限制',[('order','序'),('finding','发现'),('basis_and_support','来源与支持'),('restriction','反对／不可评价'),('allowed_and_gap','允许表述与缺口')])
md('axis_intro','四个新增功能轴：不是统一“增强”或统一“降低”',
 '下表直接复用GSE314596既有单位效应，数值为候选减参照的RNA秩分数差，不是fold-change、P值或真实功能量。主效应没有被Scrublet修复改写；修复只补上原技术敏感性视图。合格单位指预设至少3候选、5参照的working units，不是已验证donor。','repair')
table('axis_effects','功能轴 × 参照',[('order','序'),('comparison','参照'),('axis','功能轴'),('primary','原主效应'),('scrublet','Scrublet≤0.2视图'),('unit_support','原单位一致性'),('interpretation','综合解释')],source='axes')
md('axis_limits','必须保留的反例和敏感性',
 '四轴16项在修复后的Scrublet视图全部同向；综合其他既有视图后14项维持方向，但只有9项同时获得有限一致同RNA标签。N参照的APOPTOSIS与retention在同cluster视图反转，不能被新的同向结果遮盖。全13项52比较里，SELL对M由正转负、对A由零到负；后者不是正负反转。SELL又属于选择相关特征，不能用它证明或否定身份。','repair')
md('technical','6. Scrublet缺口已补，其他限制没有一起消失',
 '主cohort 13,330个CD8的完整历史分数已精确恢复：13,171个低分先前是在reviewed导出中漏传，并非作者没评分。159个>0.2及其中2个候选不变。121个候选中119个低分包含1个原unmatched，所以敏感性主匹配为118个候选、590个参照。其他cohort的2,993个CD8仍为NA；低分不等于已确认singlet。作者算法版本、参数和donor独立性等未知项仍保留。','repair')
md('gaps_intro','7. 下一步最多补三类证据；本轮不启动',
 '最短路线不是再次寻找更多阳性，也不是再做一轮同义评分。以下按能否改变论文解释排序：第一项决定能否谈疾病，第二项决定能否提高身份可信度，第三项只在需要真实功能主张时才值得投入。若论文仅定位为多队列中受限的候选状态描述，可以先明确证据上限，不强求全部验证。','synthesis')
table('gaps','优先验证缺口与停止条件',[('priority','优先级'),('question','要回答的问题'),('why_and_material','必要性与材料'),('deliverable_stop','可检查交付／停止条件'),('outcome','不同结果如何影响结论')],sort='priority')
md('open_questions','最合理的论文问题与当前答案',
 '''**论文问题：** 在人冠状动脉CD8背景中，规则定义的目标相容候选是否呈现区别于普通记忆/naive/Tcm/激活相关状态的转录特征，这些差别有多大的来源与技术依赖？

**当前答案：** 有一部分参照特异、主队列内的转录方向支持，但竞争身份未可靠分开，独立donor与疾病作用未确定。不能把论文写成“已发现并验证冠状动脉Tpex”，也不需要把已完成分布与比较重新规划成未来任务。

**下一项建议：** 先决定论文是否必须包含疾病/供体主张。若需要，优先寻求可核实的主队列单位与临床映射；若暂时得不到，保留NA并收缩疾病主张，不拼接跨队列对照。''','synthesis')
md('boundary','阅读与使用边界',
 '''本报告是截至2026年9月10日已验收结果的独立整合，不是新的科学计算或分析授权。计算完成、描述可用、身份确认、疾病作用是四件不同的事。

始终使用“目标相容性暂定CD8候选细胞 / target-compatible provisional CD8 candidate”。可讨论前体/干细胞样或Tpex相关的相容假说，不把它当正式标签。473保持supporting unresolved。NA不补零，0候选不等于不存在该生物学状态。

Mouse身份验证关闭/暂停；没有人鼠标签迁移、空间定位、时间变化或因果证据。APOPTOSIS分数不等于细胞死亡或寿命，代谢分数不等于通量，retention不等于已证实驻留。报告未联网、未读RDS、未改旧结果或STATUS，也未派发任何验证任务。''','synthesis')

artifact={'surface':'report','manifest':manifest,'snapshot':{'version':1,'status':'ready','generatedAt':'2026-09-10T00:00:00+08:00','datasets':data},'sources':[]}
claim_trace={
 'stage':['state','target','b0','b1','biology','repair'],
 'distribution':['cohorts','donors','sample','b0'],
 'references':['b1','biology','dependency'],
 'identity_competition':['identity','target','target_summary','adt','b1','b1_execution'],
 'findings':['target','target_summary','b0','b1','adt','biology','repair','donors'],
 'axis_effects':['axes','claims','repair'],
 'gaps':['target','identity','adt','biology','repair','donors'],
}
for name,value in [('artifact.json',artifact),('evidence_tables.json',data),('source_registry.json',registry),('claim_trace.json',claim_trace)]:
 (OUT/name).write_text(json.dumps(value,ensure_ascii=False,indent=2),encoding='utf-8')
with (OUT/'evidence_table_trace.csv').open('w',encoding='utf-8-sig',newline='') as f:
 w=csv.DictWriter(f,fieldnames=['table','source_id','relative_path','sha256']);w.writeheader()
 for name,ids in claim_trace.items():
  for key in ids:
   reg=next(x for x in registry if x['source_id']==key)
   w.writerow({'table':name,'source_id':key,'relative_path':reg['relative_path'],'sha256':reg['sha256']})
checks={'task':'HUMAN-CD8-EVIDENCE-INTEGRATION-01','scope':'existing evidence synthesis only','new_scientific_analysis':False,'RDS_reads':0,'server_calls':0,'source_files':len(registry),
 'source_pre_post_same':all(sha(ROOT/r['relative_path'])==r['sha256'] for r in registry),
 'STATUS_unchanged':sha(ROOT/'STATUS.md')==STATUS_HASH,'human_cd8':16323,'candidate':127,'supporting':473,'axis_rows':len(axes),'limited_axis_rows':9,'report_tables':len(manifest['tables']),'report_charts':1,
 'sources_version_rule':'repair supersedes old Scrublet coverage and dependent claims only','render_QA':'PENDING_PACKAGED_DELIVERY','interpretation_review':'same-RNA versus exact-set multimodal versus independent-source boundaries retained'}
assert checks['source_pre_post_same'] and checks['STATUS_unchanged']
(OUT/'content_checks.json').write_text(json.dumps(checks,ensure_ascii=False,indent=2),encoding='utf-8')
print(json.dumps(checks,ensure_ascii=False))

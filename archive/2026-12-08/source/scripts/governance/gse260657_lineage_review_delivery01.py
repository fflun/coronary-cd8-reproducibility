"""Format committed lineage-review results, without new scientific computation."""
from pathlib import Path
import json, csv, hashlib, shutil, datetime
ROOT=Path(__file__).resolve().parents[2]
OUT=ROOT/'results/HUMAN_GSE260657_SMARTSEQ2_LINEAGE_ENTRY_REVISION_01_v1'
def read(p): return json.loads(Path(p).read_text(encoding='utf-8-sig'))
def save(p,obj):
 p=Path(p); p.parent.mkdir(parents=True,exist_ok=True)
 with p.open('x',encoding='utf-8') as f: json.dump(obj,f,ensure_ascii=False,indent=2); f.write('\n')
def txt(p,s):
 with Path(p).open('x',encoding='utf-8') as f: f.write(s)
def rec(p):
 p=Path(p); return {'path':p.relative_to(ROOT).as_posix(),'bytes':p.stat().st_size,'sha256':hashlib.sha256(p.read_bytes()).hexdigest()}
s=read(OUT/'summary.json'); p=read(OUT/'patient_coverage.json')
audit=read(OUT/'review/material_arithmetic_audit.json')
assert audit['status']=='READ_ONLY_MATERIAL_ARITHMETIC_PASS'
assert sum(s['label_counts'].values())==456 and len(p)==15
for r in read(OUT/'review_commit_manifest.json'): assert rec(ROOT/r['path'])==r
assert sum(r['provisional_CD8'] for r in p)==s['label_counts'].get('PANEL_SUPPORTED_PROVISIONAL',0)
assert all(r['same'] for r in read(OUT/'protected_after.json'))
names={'PANEL_SUPPORTED_PROVISIONAL':'暂定CD8支持','LINEAGE_BOUNDARY':'谱系边界','NOT_SUPPORTED_BY_PANEL':'面板不支持CD8入口','HOLD':'证据不足或双审分歧'}
labels='\n'.join(f"|{names[k]}|{s['label_counts'].get(k,0)}|" for k in names)
patients='\n'.join(f"|{r['patient']}|{r['old_preboundary_review_n']}|{r['provisional_CD8']}|{r['CD8B_supported']}|{r['CD8A_only_supported']}|{r['lineage_boundary']}|{r['not_supported']}|{r['hold']}|{r['MEMORY_ONLY']}|{r['CYTOTOXIC_ONLY']}|{r['MIXED']}|{r['STATE_UNRESOLVED']}|" for r in p)
report=ROOT/'reports/HUMAN-GSE260657-SMARTSEQ2-LINEAGE-ENTRY-REVISION-01_completion_v1.md'
text=f'''# GSE260657 SmartSeq2谱系入口复核：完成报告

任务：`HUMAN-GSE260657-SMARTSEQ2-LINEAGE-ENTRY-REVISION-01`。日期：2026-10-15。

**REVIEW COMPLETE / PROVISIONAL LINEAGE SUPPORT ONLY / NOT READY FOR SYMPTOM COMPARISON / STOPPED。**

## 简单结论

旧456个初步支持细胞中，两路独立判读一致暂定保留 **{s['label_counts'].get('PANEL_SUPPORTED_PROVISIONAL',0)}个CD8支持细胞，涉及{s['provisional_patients']}位患者**。其中{s['CD8B_supported_cells']}个有CD8B支持，涉及{s['CD8B_patients']}位患者，其余为较低确定性的CD8A-only。

这不是作者最终QC确认的CD8名单，也不是完整转录组自动分类。按冻结设计，采用两路互不查看对方结果的模型辅助定性证据审阅；不是两名人类专家或独立实验验证。旧名单及状态均保留，本次只新增审查层。

沿用旧互斥状态后，两类各≥5细胞的患者为 **{len(s['both_states_ge5_patients'])}位**（{', '.join(s['both_states_ge5_patients']) or '无'}）；各≥3为 **{len(s['both_states_ge3_patients'])}位**（{', '.join(s['both_states_ge3_patients']) or '无'}）。3/5是每类细胞数，不是已匹配细胞对。不能把“有暂定CD8的患者”当作“可以比较两状态的合格患者”。

**本轮有价值的是纠正>0即否决的入口解释，而不是获得临床阳性。当前仍不适合承担正式症状关联验证；保留备用，不再围绕本队列调整规则追求人数。**

## 1. 实际完成与固定边界

- 复用上轮15份42基因提取与原逐细胞调用，没重新下载、没读取全基因矩阵。材料只呈现27个谱系基因；不读HLA-DRB1/HLA-II。
- 只复核456个原T/CD8组合支持细胞，其余7,234个只用于同板同基因分布背景，不救援新入口。
- 11个含复核细胞的板各自展示读数、log1p与同基因分布位置。分位数仅描述，不是阳性阈值；没有自动分类器、cutoff扫描、跨基因计数比或42基因伪library-size归一化。
- 不因NK共享marker或CD4单基因排除；不将所有髓系检出当真实冲突，也不忽略协调的竞争谱系。
- 原167记忆-only、45细胞毒-only、177混合、67未定标记原样继承，未重评分或重新分类。没有症状组差异、P值、DE、atlas整合、Tpex筛选或Mouse。

## 2. 双审结果

|审查结论|细胞数|
|---|---:|
{labels}

两路判读一致{s['agreement_n']}/456；分歧{s['disagreement_n']}/456，全部按预注册规则归HOLD，未追求一致率而重新判读或择一放行。相同数据/相同框架的模型判读可以共享系统误差；一致不能替代独立生物学证据。

暂定保留要求多基因T/αβ/CD8协调证据，低水平其他谱系信号保留旁注。谱系边界是混合/竞争证据，不是确诊doublet；面板不支持不是生物学绝对排除。没有空孔/独立阴性，不能将低水平信号证明为ambient或宣称已去污染。未满足入口、没有旧目标、零保留均不等于患者无CD8。

## 3. 逐患者覆盖（不按症状分组，不做临床统计）

旧状态各列仅统计新暂定保留者；边界、HOLD不进入这些覆盖分母。

|患者|旧待复核|暂定CD8|CD8B|A-only|边界|不支持|HOLD|记忆-only|细胞毒-only|混合|状态未定|
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
{patients}

两状态覆盖仍依赖原>0组合定义，不能声称完成表达强度校正或最终状态注释。保持456范围及原互斥状态时，旧各≥5的2位、各≥3的3位本来就是这一限定方案的条件性上界。当前结果不允许为改善人数而拆MIXED或修改状态标准。

## 4. 核验与技术处置

16项初始合成预检通过（NA、盲法、allowlist、旧目标范围、分歧归HOLD和拒绝覆盖）。实际27基因原值、同板百分位、456条目标/原状态及盲法字段由独立脚本复核，详见材料算术回执；这是数值/来源核验，不是对谱系判断的真实性认证。

启动阶段代码QA指出派生材料也需保护，因此补存26个证据卡/分布/私有桥文件hash，finalize与seal复核；未重做材料、修改判读规则或新分类。原脚本hash、技术补充版本、日志和初始预检均保留在回执中。最终封包前额外核对当前脚本hash。

旧科学输入、原设计、完成报告、旧manifest、STATUS和论文的pre/post保护检查一致。PROJECT_CURRENT仅更新本任务行政完成状态，其启动前副本保留；不声称行政文件字节不变。未连接服务器；本地1worker/1线程，预算≤1GB；独立判读并行、各自写独立文件。

## 5. 交付、解释和下一步

- [逐细胞新旧对应及双审证据](../results/HUMAN_GSE260657_SMARTSEQ2_LINEAGE_ENTRY_REVISION_01_v1/cell_lineage_review.csv)
- [逐患者覆盖](../results/HUMAN_GSE260657_SMARTSEQ2_LINEAGE_ENTRY_REVISION_01_v1/patient_coverage.csv)
- [判读分歧](../results/HUMAN_GSE260657_SMARTSEQ2_LINEAGE_ENTRY_REVISION_01_v1/review_disagreements.csv)
- [同板证据卡索引](../results/HUMAN_GSE260657_SMARTSEQ2_LINEAGE_ENTRY_REVISION_01_v1/review_materials/index.json)
- [材料算术核验](../results/HUMAN_GSE260657_SMARTSEQ2_LINEAGE_ENTRY_REVISION_01_v1/review/material_arithmetic_audit.json)
- [冻结设计](tasks/HUMAN-GSE260657-SMARTSEQ2-LINEAGE-ENTRY-REVISION-01_design_v1.md)
- [复现/汇总脚本](../scripts/governance/gse260657_smartseq2_lineage_review01.py)

已验证：固定输入闭合、审查记录和覆盖算术。暂定判断：小面板支持的CD8入口，不是作者QC名单或完整谱系确证。未回答：HLA状态差距和症状关联，两者本轮未读取/检验。

建议下一步：接受并归档本次谱系复核，将GSE260657保留为备用，不自动启动症状统计；等待或补齐真正独立且两状态覆盖足够的临床验证来源。下一步不由本次完成状态自动授权。
'''
txt(report,text)
publications=[]
for src,suffix in [('cell_lineage_review.csv','cells'),('patient_coverage.csv','patients'),('review_disagreements.csv','disagreements')]:
 dest=ROOT/'results/tables'/f'gse260657_smartseq2_lineage_review01_{suffix}_v1.csv'
 assert not dest.exists(); shutil.copy2(OUT/src,dest); publications.append(rec(dest))
save(OUT/'formal_tables_manifest.json',publications)
save(OUT/'supporting_script_manifest.json',[rec(__file__),rec(ROOT/'scripts/governance/gse260657_lineage_material_audit01.py')])
payload={'schemaVersion':1,'items':[{'id':'gse260657-lineage-review-result','title':'GSE260657入口复核与患者覆盖','queries':[{
 'id':'committed-lineage-review','source':{'label':'冻结设计下的双路定性审阅',
 'files':[report.name,'cell_lineage_review.csv','patient_coverage.csv'],
 'caveats':['新入口是小面板暂定支持，不是作者最终QC标签或独立实验验证。','原状态不变；症状和HLA差异未检验。']},
 'summary':f"暂定保留{s['label_counts'].get('PANEL_SUPPORTED_PROVISIONAL',0)}细胞，涉及{s['provisional_patients']}患者；两类各至少5细胞仅{len(s['both_states_ge5_patients'])}位，至少3细胞{len(s['both_states_ge3_patients'])}位。不能将有CD8的患者都当作两状态比较合格患者。"}]}]}
save(OUT/'sources_receipt.json',payload)
save(OUT/'delivery_receipt.json',{'time':datetime.datetime.now(datetime.timezone.utc).isoformat(),'script':rec(__file__),'report':rec(report),'formal_tables':publications,'new_scientific_computation':False})
print(report)

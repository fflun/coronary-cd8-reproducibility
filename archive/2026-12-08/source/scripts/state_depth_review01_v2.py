"""Revise review documents only for threshold provenance and the user task brief."""
from pathlib import Path
import shutil,json,csv,hashlib
R=Path(__file__).resolve().parents[1]
V1=R/'reports/planning/HUMAN_CD8_STATE_DEPTH_EXECUTION_REVIEW_01_v1'
W=R/'reports/planning/HUMAN_CD8_STATE_DEPTH_EXECUTION_REVIEW_01_v2'
assert not W.exists()
shutil.copytree(V1,W)
def write(n,s):(W/n).write_text(s,encoding='utf-8')
def loadcsv(n):
    with (W/n).open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def table(n,rows):
    with (W/n).open('w',encoding='utf-8-sig',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
for n in ['ONE_PAGE.md','EXECUTION_PLAN_REVIEW.md']:
    s=(W/n).read_text(encoding='utf-8')
    s=s.replace('状态与深度（仅方案）','状态与深度（v2，仅方案）').replace('执行方案 v1','执行方案 v2')
    s=s.replace('缺乏深度共同支持需外推，或预检失败时停止相应分支并报具体原因','支持不足导致结果无法解释需审阅，或预检失败时停止相应分支并报具体原因')
    s=s.replace('蛋白TR_Tcm及其深度协变量分支','蛋白TR_Tcm及其深度协变量分支（相近经典记忆表型背景）')
    s=s.replace('每个新模型导出**全部**基因效应/P以及单独的全非定义基因探索性BH（计划规模853/3447/1159/6064）；该基因家族与6程序家族分别标注，不据其联合声称整体错误率。不得仅对共同LE5、显著成员或新挑子集作检验。主交付是六程序结果和全排序；基因结果不升级为新主要机制靶点证据。',
      '每个新模型保存全部基因效应/P供完整排序和审计，默认不新增单基因显著性声明或单独基因BH家族。不得仅对共同LE5、显著成员或新挑子集作检验。主交付是固定六程序结果和全排序；如需新单基因推断，应单列全非定义检验家族后再审阅，不从结果挑靶点。')
    s=s.replace('建议新增的审阅停点：任一正式患者两组全基因UMI范围完全不相交时，先暂停该队列并说明外推，不能自动删该患者；这是本项目拟议支持规则，尚未执行或批准。',
      '报告每患者两组范围是否相交及外推风险，不新设“某患者不相交即整队列淘汰”的硬门槛；范围相交也不证明联合支持。诊断提示近共线或无法解释的外推时交证据审阅，不用临时数值截断自动删患者。')
    s += '\n\n补充门槛与文献核查：Galletti经典TCM为CCR7+CD45RO+CD95+；现有CCR7+CD45RA−CD45RO+只能称相近经典记忆表型背景，不是完整复刻TCM，更不保证成熟度完全匹配。CCR7+记忆池可含不同TSTEM/TPEX。Galletti公开仓库仅ATAC，本项目未复用其公开RNA门控/评分代码。Depuydt2020用于多marker记忆/效应注释思路，未在本任务取得可直接执行的作者成熟度校正代码或数值入组阈值。FindAllMarkers的min.pct用于待检验marker基因筛选，不能充当细胞纳入门槛。详见THRESHOLD_PROVENANCE.csv及可直接转交的USER_TASKBOOK.md。\n'
    write(n,s)
cfg=json.loads((W/'REVIEW_CONFIG.json').read_text(encoding='utf-8'))
cfg.update(version='v2',supersedes_review_only='HUMAN_CD8_STATE_DEPTH_EXECUTION_REVIEW_01_v1',
    proposed_gene_family='none by default; save all gene coefficients/P for ranking/audit, no new gene significance claims',
    support_policy='diagnostic only; no new numeric overlap or automatic patient-exclusion threshold',
    protein_background_label='CCR7+CD45RA-CD45RO+; similar classical memory phenotype, not full Galletti TCM replication',
    approval_items=['four-cohort one-depth-covariate model scope','per-cohort six-planned program BH family for new depth branch','FAS.1 targeted export/descriptive state evidence option'])
write('REVIEW_CONFIG.json',json.dumps(cfg,ensure_ascii=False,indent=2))
rows=loadcsv('CHANGES_AND_REUSE.csv')
for row in rows:
    if row['item']=='D1-gene':row.update(minimal_change='save all gene effects/P for ranking/audit; no new gene BH or gene significance claims by default',reason='avoid unnecessary new hypothesis families; full gene table remains unselected',status_and_attribution='v2 PROJECT_REPORTING_CHOICE; any new gene inference needs separate family review')
rows += [dict(item='v2-thresholds',old_implementation='v1 proposed automatic review hold if any patient depth ranges do not overlap',minimal_change='retain range/overlap diagnostics without a new automatic exclusion threshold',reason='latest user asks to prioritize sourced thresholds; no applicable published hard cutoff verified',literature_or_code='existing metadata diagnostics; no claimed paper cutoff',status_and_attribution='v1 retained as draft; v2 is current review recommendation'),
 dict(item='v2-phenotype',old_implementation='existing CCR7+CD45RA-CD45RO+ gate',minimal_change='retain gate, label similar classical memory phenotype; proposed FAS descriptive export does not create CD95+ gate',reason='Galletti TCM is CCR7+CD45RO+CD95+ and CCR7+ memory includes heterogeneous TSTEM/TPEX',literature_or_code='Galletti2020 PMC7610790; parent verified original text; public repository ATAC only',status_and_attribution='PHENOTYPE_ATTRIBUTION_CORRECTION; no scientific labels changed'),
 dict(item='Depuydt-annotation',old_implementation='frozen cluster and patient-state annotations',minimal_change='use memory/effector multi-marker evidence as contextual cross-check only',reason='do not substitute marker-test filtering for cell inclusion or refit frozen annotation',literature_or_code='Depuydt2020 PMC7641189; parent verified annotation rationale; no author adjustment script confirmed',status_and_attribution='IDEA_ONLY; no imported min.pct or new cell gate')]
table('CHANGES_AND_REUSE.csv',rows)
thresholds=[
 ['RNA sample inclusion','existing AB>=5, CU>=10; >=6 paired patients where specified in frozen RNA task','adequate within-patient pseudobulk support','PROJECT_RULE, not a paper-derived threshold','gse196943_mixed_ifn_inputs.py/model.R; fullbackground_validation01.R validates fixed counts','reuse exact existing formal members; no new exclusion/recruitment'],
 ['protein sample inclusion','historical >=5 per group, specific to original protein task','historical paired protein-background branch eligibility','PROJECT_RULE; different from RNA5/10','PROTEIN_BACKGROUND_01/reports/METHODS.md Paired RNA row','reuse old branch; do not retroactively enforce RNA5/10'],
 ['design support','full column rank and residual df>=5','identifiability and original model safety gate','PROJECT_IMPLEMENTATION of paired_core, not a universal muscat paper cutoff','paired_core.R:fit_base; protein depth lines67-68','retain; no second covariate in253903 given expecteddf5'],
 ['RNA gene filter','original keep mask; historical filterByExpr min.count10/min.total.count15/large.n10/min.prop.7 where frozen','gene-level expression/replication filter for dispersion and testing','OFFICIAL edgeR function with frozen project settings; not cell enrollment','existing filter ledger/paired model sources','do not recompute filtering or replace with a new threshold'],
 ['marker min.pct','no new value adopted','fraction of cells expressing a gene required to consider that gene in marker testing','Seurat FindAllMarkers gene prefilter; NOT a cell inclusion rule','parent explicit audit; Depuydt annotation rationale only','never use as minimum marker-positive fraction to enroll a cell'],
 ['existing protein gate','per-patient frozen CD45RA/CD45RO/CCR7 ThresholdR thresholds','ADT background classification','official ThresholdR core plus project marker adaptation; not transferable flow intensity','ThresholdR commit9b639507d76e5348afda9ff633ca6c652bbd01b3; old METHODS','reuse existing gate; no new threshold/GMM fitting'],
 ['Galletti phenotype','TCM CCR7+CD45RO+CD95+; no numeric ADT cutoff imported','published protein phenotype context','PUBLISHED phenotype, not an assay-independent numeric threshold','PMC7610790; luglilab/SP018_CD8_Galletti_et_al is ATAC only','existingCCR7+RA-RO+ is similar phenotype only; FAS descriptive, not new CD95+ gate'],
 ['ADT detection','raw count detected vs not detected, descriptive only','describe measurement availability','DATA_DESCRIPTION not a validated positivity threshold','full279_panel and original targeted export','do not equate raw>0 with biological positivity/functional activity'],
 ['fgsea coverage','minSize5/maxSize500; 5-9 flagged low coverage','gene-set testability in fixed ranks','FROZEN PROJECT fgsea settings; low-coverage label is project reporting','existing run_sets/Cai adapter','retain NA below5/above500; do not pad sets or map new aliases'],
 ['multiple testing','BH n=6 per cohort proposed for new D1; q<0.05 reporting convention','program-level multiplicity and interpretation','PROJECT_FAMILY proposal; not inherited biological cutoff','existing family_BH, new TEST_FAMILY_REVIEW.csv','needs this-stage approval; no global BH claim; no default new gene family'],
 ['depth summary','centered log2 per-cell full-UMI median; no expression cutoff','continuous adjustment variable','EXISTING PROJECT adaptation, not muscat/Galletti fixed formula','protein_background01_analysis.R67-68','reuse definition; no totalUMI covariate, no independent maturity claim'],
 ['range/near-collinearity','no new numeric overlap or condition-number cutoff','diagnose extrapolation/unstable interpretation','DIAGNOSTIC_ONLY; no published suitable hard cutoff verified','existing STAGE2 depth summary; full-rank gate separate','report evidence; do not delete patients or choose a threshold after seeing IFN results'],
 ['QL tuning','robust TRUE,legacy FALSE,winsor .05/.10; chooseLowessSpan small.n20,min.span.02','original estimation mechanics','EXISTING OFFICIAL-API project implementation, not cell/state cutoffs','paired_core.R:qlfit/fit_base','unchanged rule; recompute span only as original rule requires for changeddf']
]
table('THRESHOLD_PROVENANCE.csv',[dict(zip(['item','value_or_rule','purpose','provenance_class','source','application_limit'],x)) for x in thresholds])
task='''# 任务书：低IFN响应与细胞状态、测序深度的关系

**版本：v2审阅稿。当前仅准备，不启动新模型、评分、匹配、门限调整或ADT导出。**

### 一、研究目标与边界

在四队列既有AB−CU比较中，检验低IFN响应是否在考虑测序深度后仍有证据，并核查成熟状态差异对解释的限制。第一方向已完成的六集合结果作为既有证据，不重复。保持所有细胞、患者、AB标签、疾病分组及完整基因背景；不把A−B、AB−U或其他cluster比较混入。不将低IFN响应解释为IFNγ分泌减少或因果抑制。

### 二、优先借用什么

|文献/代码|可复用部分|不直接照搬的部分|
|---|---|---|
|[muscat原文](https://pmc.ncbi.nlm.nih.gov/articles/PMC7705760/)及[官方pbDS](https://github.com/HelenaLC/muscat/blob/main/R/pbDS.R)|患者/样本级伪bulk和自定义设计；继续用已有edgeR包装|不把论文当作本项目细胞数、患者数或深度摘要的阈值来源|
|[Galletti2020](https://pmc.ncbi.nlm.nih.gov/articles/PMC7610790/)及[公开仓库](https://github.com/luglilab/SP018_CD8_Galletti_et_al)|CD95、CD45RA/RO、CD27/28的记忆状态证据框架|经典TCM为CCR7+CD45RO+CD95+；CCR7+记忆仍可含TSTEM/TPEX。仓库仅ATAC，没有可直接复用的RNA门控/评分脚本|
|[Traeuble2025](https://doi.org/10.1038/s41467-025-63202-x)|借未用于RNA预测的蛋白作验证的结构|不新mapping；蛋白测量独立不等于生物轴独立，同队列不是独立外验|
|[Depuydt2020](https://pmc.ncbi.nlm.nih.gov/articles/PMC7641189/)|借CD8记忆/效应的多marker注释思路|不重做冻结注释；未核得可直接搬用的成熟度校正脚本，不移植未知数值门槛|
|[Cai2022/作者代码](https://zenodo.org/records/7309628)、[ThresholdR](https://github.com/MDMotlagh/ThresholdR)|现成fgsea适配、已有蛋白门及官方核心实现|不搬flow绝对强度阈值，不重跑蛋白门；本项目患者级模型不是作者细胞级分析原样复刻|

其中真正直接复用的计算代码是项目已验证的`paired_core.R:fit_base/qlfit`、蛋白深度实现和`run_sets/family_BH`；其他论文提供适用的设计/状态依据。所有项目决定单独标注，不冒称作者原参数。

### 三、执行范围与输入

先复用253903 S1、246315 P8_depth、314596 P16_depth，以及314596蛋白TR_Tcm及深度分支。前三者主要是范围限制后仍用患者+AB模型；后两RNA旧程序结果来自限制853池，不能冒充最新完整背景。蛋白背景实际已有深度协变量模型，不重复。

拟新增四队列同细胞池的RNA深度协变量模型：

|队列|冻结背景|患者对数；AB/CU|完整非定义排序|加一协变量后的预期rank/df|
|---|---|---|---:|---|
|253903|C1混合记忆/活化|7；143/467|853|9/5|
|246315|作者IL7R+naive|8；1578/636|3447|10/6|
|314596|cluster6 naive/Tcm-like|16；903/399|1159|18/14|
|196943|审定mixed-memory|8；759/4825|6064|10/6|

输入版本及SHA详见`INPUT_VERSIONS.csv`。这些df只是满秩时的设计预期，尚未构造新设计。253903未定位保存fit，须从原counts、固定mask和库QC复原DGEList；不称零拟合导出，无法一致复原即停止。

### 四、拟议统计方法

同患者×组伪bulk，采用原edgeR负二项QL框架：

`log(mu) = 原TMM库大小offset + 患者效应 + β×AB + θ×D`

`D = log2(每患者每组的单细胞全基因UMI中位数) − 同患者两组该值的均值`

对应`~patient_unit + candidate_status + depth_log2_medianUMI`，检验AB−CU系数。D沿用既有蛋白深度实现，是项目适配，不是论文统一公式。总pseudobulk UMI已进入offset/TMM，不重复加入；nFeature仅作诊断，不再加第二个协变量。原memory、terminal、S、TCF7/LEF1检出等参与或紧邻AB定义，不再当独立成熟度校正变量。

保留原y/offset、过滤mask、定义基因排除及QL设置。仅更新设计与原规则要求的df相关span，真实新增模型各拟合一次。按调整后完整非定义logFC排序运行原固定六集合；不依据第一方向显著性挑集合或队列。

**建议新分支每队列BH固定6个计划项**：gamma200、alpha97、shared73、gamma-only127、alpha-only24、gamma196；γ200为解释主轴，其余同属辅助家族。覆盖不足不运行、P/q为NA但计n=6；各队列分别校正，不声称跨队列全局FDR。原41、第一方向六集合与蛋白12项q不覆盖。默认保存全基因效应/P用于排序审计，不另设单基因推断家族或只检验共同LE基因。

### 五、状态证据与ADT补导出

原CCR7+CD45RA−CD45RO+背景准确称为**相近经典记忆表型背景**，不称完整复刻Galletti TCM或完全匹配成熟度。原CD45RA/RO、CD27/28、CCR7及门标签直接复用。

建议仅补FAS.1/CD95的raw和原流程CLR，限定RNA P16及蛋白TR_Tcm两个冻结正式成员清单并集，分别作患者内描述，不新增CD95阳性门。CLR须沿用原全部蛋白分母，不能仅对FAS一列重算。IL7R.1/CD127缺目标导出但与AB同轴，留作可选；IFNGR1.1也缺导出，但受体下游不推进，不列本次默认任务。此轮三者均未导出。

没有独立、冻结且覆盖合适的成熟度变量前，不实施新状态回归或匹配。CD45RO单独不能区分TSTEM/TPEX，蛋白检出也不是已验证阳性或功能活性。状态部分默认仅描述，不新增细胞级P值。

### 六、门槛用途与来源

- RNA既有AB≥5、CU≥10、至少6配对患者等属于**项目冻结规则**；蛋白历史分支为每组≥5，不能互换，更不能写成论文通用阈值。正式成员不重新筛选。
- 满列秩及df≥5来自项目现有配对实现；253903预计df5，不能为多加协变量牺牲此下限。
- 原`filterByExpr`参数和keep mask用于**基因过滤**；`FindAllMarkers`的`min.pct`也是候选marker基因过滤，**都不是细胞入组门槛**，不据此定义AB或成熟状态。
- 原ADT阈值按冻结ThresholdR实现保留；论文蛋白“阳性”表型不能直接转换为本平台绝对数值。
- fgsea覆盖5–500沿用既有配置；5–9低覆盖标记是项目说明，q<0.05及n=6是统计报告/家族选择，不是细胞定义门槛。
- 深度范围、联合支持和近共线只作诊断，不新增任意重叠比例或condition-number截断，也不因单个患者范围不相交就自动删患者。

逐项出处与适用范围见`THRESHOLD_PROVENANCE.csv`；找不到适用已发表阈值时保留现状并说明，不临时造门槛。

### 七、最小修改与停止条件

旧实现→修改：患者+AB→加原蛋白分支已有定义的单一D；旧完整排序→新增D模型的同范围完整排序；既有六集合函数→仅替换为新排序和新分支家族；旧ADT目标导出→可选追加FAS连续值。**不改核心edgeR/fgsea、AB定义、细胞池、蛋白门或成熟度分数。**逐项理由和代码出处见`CHANGES_AND_REUSE.csv`。

批准后先完成新设计合成预检；输入身份/原规范化复原冲突、缺必要字段、设计非满秩或df<5、拟合非有限/基因范围变化时停止相应分支，保留日志，不静默删细胞/患者/基因或改参数。近共线、支持不足导致难以解释时报告证据再审阅。现有程序结果显著性变弱不等于被深度“解释掉”，基线与调整后的NES差也不是正式差异检验。

建议小型伪bulk按队列串行、1worker/线程1，预算2CPU/8GB，复用原私有环境；不读取大型单细胞对象，不重复已完成计算。实际资源/包版本、代码来源、SHA和开始/退出回执分别保存。

### 八、待批事项与交付

待审明确三项：①是否执行四队列统一的单D敏感性；②是否采用本新分支每队列固定6项BH；③是否加入FAS.1定向导出及描述。建议①②一并审阅，③可独立批准；CD127/IFNGR1、新状态评分/回归/匹配均不自动包含。此前第一方向执行批准不替代本任务批准。

未来交付：输入/配置与哈希、环境预检、每队列设计/df/支持诊断、全部基因效应和完整排序、六集合全结果含NA/反向、原结果分列对照、获批ADT字段与ID回执、简明结论和限制。本轮交付仅为任务书及审阅附件，没有新增生物学结果，也未修改模型、思考或快速模式。
'''
write('USER_TASKBOOK.md',task)
write('REVISION_NOTES.md','''# v1→v2 审阅修订

根据用户强调门槛出处和父任务Galletti原文核查，新增可直接转交的完整USER_TASKBOOK及THRESHOLD_PROVENANCE。纠正现有蛋白背景与经典TCM完整表型的关系，明确Galletti仓库仅ATAC；补Depuydt多marker注释思路但不声称复用作者成熟度代码。明确min.pct为基因预过滤，不是细胞入组。

减少无必要的新设规则：v1“任一患者范围不相交即停队列”的提议撤回，v2保留诊断/证据审阅，不新设硬截断；默认不增加单基因BH家族，保留全效应/P用于完整排序和审计。既有项目5/10/6、蛋白5/5、df5等各自来源与用途分开，不冒称论文门槛。

v1仅为本轮未执行草稿，完整保留；v2为当前审阅推荐。没有改动任何原科学输入、阈值、标签、结果或执行配置，没有启动新计算。
''')
readme=(W/'README.md').read_text(encoding='utf-8')
write('README.md','当前版本v2；直接转交用户请读[完整文字任务书](USER_TASKBOOK.md)。v1草稿保留，修订见REVISION_NOTES.md。\n\n'+readme)
manifest=loadcsv('SOURCE_MANIFEST.csv')
for x in manifest:assert sha(R/x['path'])==x['sha256_before']
for p in [R/'results/HUMAN_CD8_PROTEIN_BACKGROUND_01_v1/reports/METHODS.md',R/'results/HUMAN_CD8_GSE196943_MIXED_MEMORY_IFN_01_v1/code/gse196943_mixed_ifn_inputs.py',R/'results/HUMAN_CD8_FULLBACKGROUND_VALIDATION_01_v1/code/fullbackground_validation01.R']:
    h=sha(p);manifest.append(dict(path=p.relative_to(R).as_posix(),sha256_before=h,sha256_after=h,unchanged='True'))
table('SOURCE_MANIFEST.csv',manifest)
write('PREPARATION_RECEIPT.json',json.dumps(dict(status='REVIEW_READY_NOT_EXECUTED',version='v2',source_files_unchanged=len(manifest),new_models=0,new_GSEA=0,new_scores=0,new_matching=0,new_thresholds_applied=0,ADT_exports=0,existing_state_files_modified=False,model_settings_changed=False),ensure_ascii=False,indent=2))
putmanifest=[dict(path=p.relative_to(W).as_posix(),sha256=sha(p)) for p in sorted(W.iterdir()) if p.is_file()]
write('DELIVERY_MANIFEST.json',json.dumps(putmanifest,ensure_ascii=False,indent=2))
print(json.dumps(dict(status='V2_REVIEW_READY',directory=str(W),sources_unchanged=len(manifest),taskbook_characters=len(task),analyses_run=0),ensure_ascii=False))

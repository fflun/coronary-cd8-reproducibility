"""Write a review-only state/depth plan from existing evidence; no research analysis."""
from pathlib import Path
import json,csv,hashlib,datetime
R=Path(__file__).resolve().parents[1]
P=R/'results/HUMAN_CD8_IFN_COMPOSITION_AND_SENSITIVITY_PREP_01_v1'
W=R/'reports/planning/HUMAN_CD8_STATE_DEPTH_EXECUTION_REVIEW_01_v1'
assert not W.exists(),'Review version already exists; preserve it'
W.mkdir(parents=True)
seen={}
def src(p):
    p=Path(p);p=p if p.is_absolute() else R/p
    assert p.is_file(),p
    seen[p.relative_to(R).as_posix()]=hashlib.sha256(p.read_bytes()).hexdigest()
    return p
def read(p):return src(p).read_text(encoding='utf-8-sig')
def write(n,s):(W/n).write_text(s,encoding='utf-8')
def put(n,x):write(n,json.dumps(x,ensure_ascii=False,indent=2))
def table(n,rows):
    with (W/n).open('w',encoding='utf-8-sig',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
read('PROJECT_CURRENT.md')
for s in ['reports/STAGE2_PREPARATION.md','tables/EXISTING_DEPTH_DESIGNS.csv','tables/STAGE2_READINESS.csv','tables/STAGE2_ADT_FEATURE_READINESS.csv','tables/METHOD_REUSE_AND_CHANGES.csv','tables/STAGE2_patient_arm_depth_summary.csv','tables/STAGE2_depth_overlap_description.csv','tables/STAGE2_existing_formal_cell_covariates.csv']:
    src(P/s)
for s in ['results/HUMAN_CD8_FULLBACKGROUND_VALIDATION_01_v1/code/paired_core.R','results/HUMAN_CD8_PROTEIN_BACKGROUND_01_v1/code/protein_background01_analysis.R','results/HUMAN_CD8_RNA_IFN_SIXSET_01_v1/inputs/RUN_CONFIG.json','results/HUMAN_CD8_RNA_IFN_SIXSET_01_v1/tables/ALL24_SIX_SET_RESULTS.csv','results/HUMAN_CD8_IFN_FOLLOWUP_01_v1/code/scripts/ifn_sensitivity.R']:
    src(s)
cat=json.loads(read(P/'inputs/ANALYSIS_CATALOG.json'))
primary=[x for x in cat if x['role']=='PRIMARY']
versions=[]
specs=[(7,143,467,864,853,9,5),(8,1578,636,3460,3447,10,6),(16,903,399,1170,1159,18,14),(8,759,4825,6083,6064,10,6)]
for c,(pairs,ab,cu,fit,test,rank,df) in zip(primary,specs):
    src(c['rank_path']);src(c['program_path'])
    versions.append(dict(cohort=c['cohort'],background=c['background'],contrast='frozen AB minus frozen C+U',pairs=pairs,AB=ab,CU=cu,
        existing_fit_features=fit,full_nondefinition_rank_n=test,rank_path=c['rank_path'],rank_sha256=seen[c['rank_path']],
        existing_main_program=c['program_path'],counts_path=c['counts_path'],counts_file_exists=(R/c['counts_path']).is_file(),
        saved_model_path=c['model_path'],saved_model_exists=bool(c['model_path']) and (R/c['model_path']).is_file(),
        model_object_opened_this_review=False,proposed_depth_design_rank_if_full_rank=rank,proposed_depth_df_if_full_rank=df,
        depth_input='results/HUMAN_CD8_IFN_COMPOSITION_AND_SENSITIVITY_PREP_01_v1/tables/STAGE2_existing_formal_cell_covariates.csv'))
table('INPUT_VERSIONS.csv',versions)
changes=[
 ['D0','historical RNA depth-restricted S1/P8_depth/P16_depth and protein TR_Tcm_depth','read/export existing evidence only; preserve original tested gene background','avoid duplicate computation; separate restriction from covariate adjustment','local existing design/parameters; STAGE2_PREPARATION.md','REUSE_ONLY; full-background old-depth export requires archived-fit feasibility check'],
 ['D1','paired_core fit_base: ~patient+AB','append one centered log2 per-cell median UMI covariate on exact same baseline pseudobulk libraries','estimate AB association conditional on a depth summary without changing cell pool','protein_background01_analysis.R lines67-68; muscat pbDS design rationale','PROJECT_PROPOSED_ADAPTATION; not a paper-mandated depth formula'],
 ['D1-fit','existing fixed filter/TMM/QL fit','retain y/offset/filter and definition exclusions; recalculate top.proportion with new residual df using existing chooseLowessSpan rule; fit new design once','same input universe and original QL mechanics; df changes when design changes','paired_core.R:fit_base/qlfit; existing protein depth implementation','NO_CHANGE_TO_CORE_ALGORITHM; new design is not a zero-fit export'],
 ['D1-253903','no saved model recorded; counts/filter/design tables exist','if approved reconstruct DGEList/TMM from exact14 library counts + frozen864 mask; verify QC versus old library records before fitting depth model','cannot promise reuse of unavailable fit; no need to rerun baseline significance tests','253903 primary existing counts/all_gene_effects/parameters/library QC','STOP_IF_INPUT_IDENTITY_OR_NORMALIZATION_NOT_REPRODUCIBLE'],
 ['D1-program','completed RNA six-set run on unadjusted ranks','reuse run_sets/family_BH on new depth-adjusted full nondefinition logFC ranks; six planned per cohort, n6 including NA','same six sets avoids selecting only previously significant partitions','ifn_sensitivity.R:run_sets/family_BH; Cai2022 Zenodo7309628 CC-BY-4.0','PROPOSED_NEW_STAGE_FAMILY; prior execution approval does not authorize this model'],
 ['D1-gene','existing unadjusted gene results','save all coefficients/P and separate exploratory full nondefinition gene BH; no selected-LE-only testing','retain opposite/non-significant results and avoid selective hypothesis families','existing paired edgeR full-background code','PROJECT_REPORTING_CHOICE; program six-set BH and gene BH are separate'],
 ['S1-ADT','targeted export includes CD45RA/RO CD27/28 CCR7, lacks FAS/IL7R/IFNGR1','propose FAS.1/CD95 raw+existing-pipeline CLR export only for frozen formal-member union; leave optional IL7R and deferred IFNGR1 out of default','add measured state context without inventing an RNA maturity score or new gate','Galletti2020 PMC7610790; local full279_panel and targeted exports','PROJECT_EXPORT_SCOPE; no new positivity threshold'],
 ['S1-state','RNA states/AB definitions and protein gate summaries already available','descriptive patient-paired state evidence in RNA P16 and protein TR_Tcm separately; no new state regression/matching','full definition adjustment can remove label variation; RNA/protein axes are biologically related','Galletti repository mainly ATAC; Traeuble2025 validation structure','NO_READY_INDEPENDENT_STATE_COVARIATE; formal state model deferred'],
 ['resources','small existing pseudobulk / four cohorts','one cohort at a time, one worker/BLAS thread; proposed2CPU/8GB ceiling; no large Seurat reads','small workloads and reproducibility; avoids unnecessary parallel overhead','existing fgsea SerialParam and private R environment','PROJECT_RESOURCE_PROPOSAL; verify actual environment before execution']
]
table('CHANGES_AND_REUSE.csv',[dict(zip(['item','old_implementation','minimal_change','reason','literature_or_code','status_and_attribution'],x)) for x in changes])
tests=[]
for c in primary:
    for k,n in [('gamma_full',200),('alpha_full',97),('shared_gamma_alpha',73),('gamma_not_alpha',127),('alpha_not_gamma',24),('gamma_without_Cai_CD8_cytotoxic',196)]:
        tests.append(dict(module='D1_depth_adjusted',cohort=c['cohort'],set=k,defined_n=n,contrast='AB-CU conditional on centered log2 median cell UMI',
            proposed_family=c['cohort']+'_DEPTH_SIX_PLANNED',planned_BH_n=6,status='PROPOSED_NOT_APPROVED_NOT_RUN',
            missing_rule='coverage<5 or >500 => P/q NA, still counted in n6; failed whole branch => all6 NA, no reduced family'))
table('TEST_FAMILY_REVIEW.csv',tests)
adt=[
 dict(feature='FAS.1',alias='CD95',detected_frozen=13135,local_targeted_export=False,proposed_action='ONLY new ADT field proposed for S1 by default; raw counts and CLR using original denominator',purpose='state evidence; not an independent lineage/causal classifier',status='NEEDS_REVIEW_AND_TARGETED_EXPORT; not exported'),
 dict(feature='IL7R.1',alias='CD127',detected_frozen=7230,local_targeted_export=False,proposed_action='optional only if separately selected; not default export',purpose='same maturation axis as AB; cannot label it independent state control',status='DEFERRED_OPTIONAL; not exported'),
 dict(feature='IFNGR1.1',alias='IFNGR1',detected_frozen=1968,local_targeted_export=False,proposed_action='do not export under default state/depth scope',purpose='receptor abundance; downstream inference remains outside scope',status='OUTSIDE_CURRENT_PROPOSED_EXECUTION; not exported')]
table('ADT_EXPORT_REQUIREMENTS.csv',adt)
put('REVIEW_CONFIG.json',dict(task='HUMAN-CD8-STATE-DEPTH-EXECUTION-REVIEW-01',status='REVIEW_ONLY_NOT_AUTHORIZED_TO_RUN',approved=False,
    date_utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),current_actions=['read existing small evidence files','write new review documents'],
    proposed_modules=['D0 reuse old sensitivity results','D1 same-cell one-depth-covariate RNA model in four cohorts','S1 state evidence/targeted FAS export after approval'],
    proposed_model='~ patient_unit + candidate_status + depth_log2_medianUMI',
    depth_definition='log2(median full-gene per-cell UMI per patient-arm) minus same-patient mean of the two arm log2 medians',
    proposed_family='per cohort six planned pathways, fixed BH n=6 including NA; separate from old families',
    proposed_gene_family='per cohort full frozen nondefinition genes, exploratory only, no selected-LE restriction',
    min_residual_df=5,scientific_thresholds_changed=False,new_state_score=False,new_matching=False,new_gate=False,
    proposed_ADT_default=['FAS.1'],optional_ADT_not_default=['IL7R.1'],deferred_ADT=['IFNGR1.1'],
    new_DE_executed=False,new_GSEA_executed=False,ADT_export_executed=False,
    proposed_resources=dict(cohort_workers=1,BLAS_threads=1,CPU_ceiling=2,memory_GB_ceiling=8),
    blocking_preconditions=['approval of this new depth/state scope','frozen input/model and baseline y/offset identity check','new-design synthetic preflight','full rank and residual df>=5','support diagnostics without outcome-driven exclusions'],
    state_regression_status='NOT_SPECIFIED_FOR_EXECUTION; no independent validated state covariate; targeted revision needed'))
write('ONE_PAGE.md','''# 第二方向执行方案审阅版：状态与深度（仅方案）

**要回答的问题：** AB相对CU的低IFN响应，在保留同一背景、同一细胞和患者结构后，加入既有定义的深度摘要是否仍有证据？成熟状态证据是否提示两组仍不可比？前者拟作统计敏感性，后者先作证据整理；均不解释为因果效应。

|部分|已完成、应复用|本版拟新增，尚未执行|
|---|---|---|
|D0 旧结果|253903 S1；246315 P8_depth；314596 P16_depth；314596蛋白TR_Tcm及其深度协变量分支|只汇总并注明基因背景。后两RNA旧结果是限制853池，不冒充最新完整背景|
|D1 深度敏感性|四队列原全背景配对模型/表、固定细胞及UMI/nFeature|同一患者×组伪bulk上，原患者+AB模型增加**患者内中心化log2每细胞全基因UMI中位数**；不换细胞、不匹配、不新过滤|
|S1 状态证据|原RNA注释、蛋白门和CD45RA/RO、CD27/28、CCR7导出|建议仅补FAS.1/CD95字段作配对描述；无新状态评分/门限/回归。CD127可选未纳入默认，IFNGR1暂不推进|

**输入/预期自由度：** 253903 7对、AB143/CU467、853非定义基因，新增一协变量后预计rank9/df5；246315 8对、1578/636、3447，rank10/df6；314596 RNA16对、903/399、1159，rank18/df14；196943 8对、759/4825、6064，rank10/df6。均为满秩时的设计预期，尚未计算新设计。253903未定位保存模型，可复用既有counts/filter/QC；不能称零拟合导出。

**拟议检验：** 每队列仍用固定六集合，按其新深度模型完整非定义logFC排序，BH固定6个计划项；γ200为解释主轴，其余5项辅助但同属家族。覆盖不足保留NA并计n6，不按结果更换家族；各队列独立校正、跨队列仅描述。旧all41、第一方向六集合和蛋白12项不改。此为新阶段的待审提案，不能沿用上一轮执行许可自动开跑。

**停止条件：** 输入身份/标签/基因背景冲突，模型或规范化对象无法按原记录复原，新设计非满秩或df<5，关键协变量缺失/共线，缺乏深度共同支持需外推，或预检失败时停止相应分支并报具体原因；不删患者/改门限救结果。nFeature仅诊断，不能再加第二个深度协变量挤占253903剩余df。RNA定义指标不强行匹配，蛋白测量独立也不代表生物轴独立。

**代码/文献：** 原paired_core及蛋白深度实现直接复用，muscat提供伪bulk/设计依据；深度摘要是项目已有适配而非论文标准公式。Galletti提供蛋白状态框架，其仓库主要ATAC；Traeuble仅借未用于RNA预测的蛋白验证结构。没有现成可直接搬用的成熟度校正脚本。

详见[执行方案](EXECUTION_PLAN_REVIEW.md)、[输入版本](INPUT_VERSIONS.csv)、[逐项最小改动](CHANGES_AND_REUSE.csv)、[检验清单](TEST_FAMILY_REVIEW.csv)、[ADT缺口](ADT_EXPORT_REQUIREMENTS.csv)。**当前仅审阅，不含运行授权或已完成的新结果。**
''')
write('EXECUTION_PLAN_REVIEW.md','''# 第二方向：状态/深度执行方案 v1（待审，未启动）

## 1. 比较对象与估计问题

第一方向RNA六集合已经完成；本版是另一项敏感性设计，不重复第一方向。各队列保留自身冻结背景及AB/CU标签：253903 C1混合记忆/活化、246315作者IL7R+naive、314596 cluster6 naive/Tcm-like、196943审定mixed-memory。四背景不等价，不合并患者、P值或细胞，不把同队列蛋白分支当独立外验。不混入A−B、AB−U或冠脉cluster0−8。

主要估计量是各基因在同患者、所选深度摘要条件下的AB−CU系数，以及由其完整非定义排序得到的固定程序富集。深度本身也可能含真实细胞生物学信息，因此调整后结果是条件关联敏感性，不能称去除了全部技术混杂、状态匹配或因果效应。状态部分先判断证据与可比性，不预先把成熟度当作必然混杂变量。

## 2. 输入冻结与先复用

`INPUT_VERSIONS.csv`给出具体版本路径、全排序SHA、counts及模型可得性。本轮仅核已有小表和代码，没有打开大型counts/RDS或构造新设计。当前正式细胞及深度字段复用既有`STAGE2_existing_formal_cell_covariates.csv`（9710细胞、39对），再与各模型library/细胞清单核对。314596须用full_gene_UMI/full_nFeature，不能用旧截短基因池的nCount/nFeature。全基因UMI每细胞中位数须先按冻结正式成员核对已有patient-arm摘要，不能擅自改成总UMI、均值或其他摘要。

- **已有RNA范围限制**：253903 S1（rank8/df6）、246315 P8_depth（rank9/df7）、314596 P16_depth（rank17/df15）原模型均仍为患者+AB。它们不等同于新增协变量。后两队列历史输出使用发现853限制池；如需其全背景结果，先核fit是否归档及是否覆盖全部拟合基因，单列targeted revision，不把该补算并入默认D1。
- **已有蛋白深度调整**：TR_Tcm基线rank9/df7，TR_Tcm_depth rank10/df6，780非定义基因及已完成的程序结果直接引用，不重跑、不重门。其患者delta是未调整表达差值，不能当调整后结果。
- **旧AB−U审计**：253903六患者共同支持不足和停止记录只作限制背景，不能替代7患者AB−CU，也不自动恢复已停止任务。196943 H/I身份交叠已解决，不重复审计。

## 3. D1拟议模型与最小实现

以患者i、组a（CU=0，AB=1）、基因g计：

`Y_gia ~ NB(mu_gia, dispersion_g)`

`log(mu_gia) = offset_ia + patient_gi + beta_g * AB_ia + theta_g * D_ia`

`D_ia = log2(median(UMI_full per frozen cell in patient i, arm a)) − mean_a[log2(median_ia)]`

R设计为`~ patient_unit + candidate_status + depth_log2_medianUMI`；检验`candidate_statuscandidate`。offset为原DGEList/TMM有效库大小的对数。**总pseudobulk UMI不再作为额外协变量**；nFeature仅用于支持/共线诊断，不与UMI中位数同时入主模型。只增加一个D，不加入疾病、其他临床变量或RNA定义相关评分。

复用`paired_core.R:fit_base/qlfit`和`protein_background01_analysis.R:67–68`：保留原y、TMM offset、原拟合过滤mask和定义相关排除集，不重新filterByExpr。已有保存模型时先读取其ds/y/design/版本，与固定输入核对后更新设计，保留基线结果；253903缺保存fit时，从原14库counts、864固定mask、原库设计建立DGEList/TMM，并与旧library QC核对，不重跑基线显著性检验。原输入无法复原即停，不用853旧统计值伪造全模型。

按新增设计实际df重用原`chooseLowessSpan(nrow(y)*sqrt(df), small.n=20, min.span=.02)`规则更新top.proportion；不是人为调参。保持`glmQLFit(dispersion=NULL, robust=TRUE, legacy=FALSE, abundance.trend=TRUE, winsor.tail.p=c(.05,.10))`及原QLF组别检验。新增模型需要真实拟合一次，不能称零计算导出。预期拟合基因864/3460/1170/6083、非定义排序853/3447/1159/6064；若非有限系数或不可估计项使范围不一致，停止，不静默删基因后继续。

满秩时预期rank/df为9/5、10/6、18/14、10/6。253903已处冻结df≥5下界；不加入额外协变量。patient内中心化不会自动保证AB与D可辨识：若所有患者两组深度差几乎相同，仍可能与组别高度共线，必须报告实际设计诊断。

## 4. 检验清单、校正与解释

建议采用`TEST_FAMILY_REVIEW.csv`中的24个计划项：每队列D1分支固定gamma200、alpha97、shared73、gamma-only127、alpha-only24、gamma196，共6项；γ200为主要解释问题，5项为辅助，但不另拆较小家族。每队列BH n=6，缺覆盖保留NA并计规模；整分支不可执行则六项均NA，不换模型救结果。这个新阶段的家族选择须随本方案审阅，上一轮WITHIN_COHORT6批准不自动覆盖D1。

沿用`run_sets/family_BH`、固定集合SHA、fgsea1.36.2/SerialParam、seed25390341、nperm10000、min5/max500、std、gseaParam1、logFC降序/同值按符号。gamma196固定72共享+124γ其余；不做MARCHF1/WARS1/SOD2新映射。5–9成员标低覆盖，不提升为高可信。已有同成员范围不变时alpha-only仍预期有两项不足5，执行时仅核冻结覆盖。

每个新模型导出**全部**基因效应/P以及单独的全非定义基因探索性BH（计划规模853/3447/1159/6064）；该基因家族与6程序家族分别标注，不据其联合声称整体错误率。不得仅对共同LE5、显著成员或新挑子集作检验。主交付是六程序结果和全排序；基因结果不升级为新主要机制靶点证据。

基线与调整后NES、P、q、每基因logFC可并列表述，不能把NES差当正式差异检验、把显著→不显著当“被解释掉”，也不计算/宣称因果中介比例。原all41、已完成六集合、蛋白12项q各保留原检验家族。跨队列只作方向/覆盖描述，无全局BH或合并P值。

## 5. S1状态证据：具体ADT缺口与边界

现成CD45RA/RO、CD27.1/CD28.1、CCR7.1及原门标签直接复用。**默认建议新增的唯一ADT字段是FAS.1/CD95**，同时保存raw counts与按原既有CLR流程/分母得到的值；不能只拿FAS一列重算CLR。补导出限定314596 RNA P16正式成员与TR_Tcm正式成员清单并集，原cell_key/供体匹配，分别报告16对RNA背景和8对蛋白背景，不合并为24对或独立验证；不扩入口/重门。实际源非RNA对象位置及目标ID并集需导出前核实，本轮未导出。

IL7R.1/CD127虽已测量但缺当前目标导出，仅为可选同轴说明，未列默认新增；IFNGR1.1亦已测量但未导出，受体推断不推进，故不列本版默认任务。字段/检出/缺口见`ADT_EXPORT_REQUIREMENTS.csv`。检出比例不是阳性阈值，CD45RO单独不能区分TSTEM/TPEX；CCR7/CD127/LEF1及相关记忆轴不能称与AB独立。

S1拟仅给患者×组的既有状态构成、蛋白连续表达/检出描述及患者内差值，不新增细胞级P值或蛋白多重检验，所以本模块没有新推断家族。正式状态回归`~patient+AB+D+M`目前**不具备执行条件**：M尚无独立、覆盖足够且冻结的定义；不以临时挑选RNA评分填充。若以后需要，应单列targeted revision明确M、估计目标、df、共同支持、检验家族后再审阅。

## 6. 可比性、停点与运行门槛

1. 本轮仅方案；未获D1/S1明确执行批准前，不拟合、不导出ADT、不评分。批准后先核输入版本、细胞/患者/组别、library顺序、原mask、定义集及未改SHA；任何身份硬冲突立即停。
2. 原pairs/AB-CU覆盖和各队列冻结纳入条件不变，不删患者、换参考、扩池或新设门限。复原253903 TMM/库QC或其他保存y/offset不一致时停止该分支，交具体差异；不能调用另一旧背景顶替。
3. 新设计须满列秩且residual df≥5（原方法下限），协变量有限非缺失。rank不足、D与AB完全共线或任一需列缺失则不拟合。condition number/患者两组D差值报告为诊断；未新设任意数值截断。严重近共线难以解释时先提交证据审阅，不调参数规避。
4. 已有双边际范围计数不是联合支持证明。执行前按冻结UMI/nFeature字段诊断两组范围和分布。建议新增的审阅停点：任一正式患者两组全基因UMI范围完全不相交时，先暂停该队列并说明外推，不能自动删该患者；这是本项目拟议支持规则，尚未执行或批准。状态重叠不足不通过重定义AB来解决。
5. 拟合前完成任务私有环境/依赖闭合及合成新增D设计预检，不重复大型研究对象读取。复用R4.6.1、edgeR4.8.2、limma3.66.0、statmod1.5.2、fgsea1.36.2、BiocParallel1.44.0的成功环境，并记录实际路径/版本；若本地缺包先按授权修环境，不启动模型。保持已解决的Windows UTF-8/二进制SHA接口。
6. 建议4队列串行、1worker/线程1、2CPU与8GB预算上限；小型伪bulk没有明显并行收益，不加载大型单细胞对象、不并发写同文件。每队列保存开始/完成和原始stdout/stderr；失败先查既有run，不盲重启。若需远端访问，原连接失败60秒后仅重试一次规则不变，且只能由唯一执行者发连接。

## 7. 文献/代码如何借用

具体旧实现→最小修改→理由→出处均列`CHANGES_AND_REUSE.csv`。公开来源沿用父任务已核查资料，本版不新增泛泛检索或复制未核许可代码。

- [muscat原文](https://pmc.ncbi.nlm.nih.gov/articles/PMC7705760/)及[官方pbDS](https://github.com/HelenaLC/muscat/blob/main/R/pbDS.R)：支持样本级聚合/自定义设计；不要求换掉现成edgeR包装，也不提供本项目深度摘要固定公式。
- [Galletti2020](https://pmc.ncbi.nlm.nih.gov/articles/PMC7610790/)及[作者仓库](https://github.com/luglilab/SP018_CD8_Galletti_et_al)：借CD95/CD45RA-RO/CD27-CD28状态框架；代码主要ATAC，无可直接运行的scRNA成熟度校正程序，不复制其门限。
- [Traeuble2025](https://doi.org/10.1038/s41467-025-63202-x)：借未用于RNA预测的蛋白验证结构；不新mapping，不把314596同队列证据升级为独立验证。
- [Cai2022](https://doi.org/10.1038/s41467-022-35281-7)、[Zenodo7309628](https://zenodo.org/records/7309628)：复用现成有来源的fgsea适配；深度协变量、冻结家族和资源方案均为项目决定，不冒称论文原参数。

**交付/验收预期（未来执行后）：** 输入/配置/源码哈希、预检、每队列design/rank/df/支持诊断、全基因结果及固定完整排序、六集合全表含NA/反向、不改旧值的基线并列、ADT导出字段与ID核对、简明限制说明及失败回执。本次仅提供方案，不提供上述新增科学结果。
''')
write('README.md','''# 第二方向审阅包

先读[一页摘要](ONE_PAGE.md)，再审[具体执行方案](EXECUTION_PLAN_REVIEW.md)。INPUT_VERSIONS记录各队列固定版本；TEST_FAMILY_REVIEW明确拟议24计划项；CHANGES_AND_REUSE逐项归属；ADT_EXPORT_REQUIREMENTS列补导出/暂缓字段；REVIEW_CONFIG明确approved=false。

当前仅写新审阅文件；新模型、GSEA、评分、匹配、门限调整和ADT导出均未执行。未修改PROJECT_CURRENT、STATUS或任何冻结结果。用户批准上一轮RNA六集合不能代替本新方向的执行批准。准备脚本仅创建文档，不含研究计算入口。
''')
manifest=[]
for path,h in seen.items():
    after=hashlib.sha256((R/path).read_bytes()).hexdigest();assert after==h,path
    manifest.append(dict(path=path,sha256_before=h,sha256_after=after,unchanged=True))
table('SOURCE_MANIFEST.csv',manifest)
put('PREPARATION_RECEIPT.json',dict(status='REVIEW_READY_NOT_EXECUTED',source_files_unchanged=len(manifest),new_models=0,new_GSEA=0,new_scores=0,new_matching=0,new_thresholds=0,ADT_exports=0,existing_state_files_modified=False,model_settings_changed=False))
print(json.dumps(dict(status='REVIEW_READY',directory=str(W),sources_unchanged=len(manifest),new_models=0,ADT_exports=0),ensure_ascii=False))

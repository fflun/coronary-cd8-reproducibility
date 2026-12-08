"""Assemble versioned audit documentation from verified existing tables. No analysis."""
from pathlib import Path
import pandas as pd,json,hashlib,datetime
ROOT=Path.cwd();T=ROOT/'results/tables';RPT=ROOT/'reports'
TASK='HUMAN-CD8-END-TO-END-EVIDENCE-AUDIT-AND-RESULTS-INTEGRATION-01'
OUT=ROOT/'results/HUMAN_CD8_END_TO_END_EVIDENCE_AUDIT_AND_RESULTS_INTEGRATION_01_v1'
B='HUMAN-GSE253903-CD8-ENTRY-STATE-01';F='HUMAN-GSE253903-PATIENT-STATE-FUNCTION-01';I='HUMAN-GSE253903-FUNCTION-INPUT-REFERENCE-01';S='HUMAN-GSE253903-PATIENT-SYMPTOM-ASSOCIATION-01';M='HUMAN-GSE246315-MODULE-VALIDATION-01';E='HUMAN-GSE246315-EXTERNAL-VALIDATION-READINESS-01';P='HUMAN-GSE253903-RESTRICTED-PATHWAY-ANALYSIS-01';V='HUMAN-ARTERY-SINGLECELL-DATASET-INVENTORY-ROLE-AUDIT-01';Q='HUMAN-GSE253903-PATIENT-METADATA-REVIEW-01'
def tab(pre,suffix):return f'results/tables/{pre}_{suffix}'
def rep(pre,suffix):return f'reports/{pre}_{suffix}'
def save(rows,suffix):pd.DataFrame(rows).to_csv(T/f'{TASK}_{suffix}_v1.csv',index=False,encoding='utf-8-sig')
def doc(suffix,text): (RPT/f'{TASK}_{suffix}_v1.md').write_text(text,encoding='utf-8')
def read(pre,suffix):return pd.read_csv(ROOT/tab(pre,suffix))
checks=read(TASK,'deterministic_checks_v1.csv')
assert checks.status.eq('PASS').all(), 'Stop stage B: resolve failed deterministic checks first.'

# Every stage explicitly carries the requested fields, including non-applicable entries.
stages=[]
def stage(name,question,dataset,bed,role,unit,counts,inputs,output,rules,design='描述性；不新增检验',limits='',state='NA',candidate='NA',qc='继承原冻结；本轮不重跑',multi='NA',sens='NA',cov='NA',downstream='Results',verdict='PASS_WITH_RESTRICTIONS'):
 stages.append(dict(stage=name,scientific_question=question,dataset=dataset,vascular_bed=bed,data_role=role,statistical_unit=unit,patient_sample_run_cell_denominators=counts,input_version=inputs,inclusion_exclusion=rules,QC_doublet=qc,state_definition=state,candidate_definition=candidate,statistical_design=design,covariates=cov,multiple_testing=multi,sensitivity=sens,formal_output=output,downstream_use=downstream,known_limits=limits,audit_verdict=verdict,evidence_paths=inputs+';'+output))
stage('01资源角色','现有证据来自哪些独立资源', '50资源条目；不是50队列','多血管床','资源索引；不是合并分析','研究/患者/库/run分列','50条目；各模态人数不可相加',tab(V,'master_inventory_v1.csv'),tab(V,'series_paper_patient_map_v1.csv'),'当前已纳入资源和既有公开档案；本轮无新检索',limits='原253903遗漏原因UNKNOWN；清单不保证穷尽公开资源',downstream='Results1/SuppTable1')
stage('02冠脉发现','提供组织/T/CD8工作状态背景','GSE314596;131778;198750;317680','coronary','PRIMARY_DISCOVERY_ATLAS','细胞/工作来源；非统一患者推断','262773组织；52sample_batch；非52donors','reports/ATLAS-FREEZE-01_Coronary_Atlas_Freeze_Gate.md','results/tables/atlas_frozen_v1_manifest.csv','4primary；198750仅CA；排除184073/218166组织分母',state='major reviewed-v1',qc='来源QC和doublet链不等价；FROZEN WITH PROVENANCE WARNING',limits='CAV/atherosclerosis/non-diseased-HF不同；来源与condition混杂；不可pooled DiseaseControl',sens='已完成counts-data/PCA溯源闭合与scrublet敏感性；本轮不重算')
stage('03冠脉T/CD8','保留已冻结探索结果而不与颈动脉候选合并','上述4+GSE184073；218166仅mapping','coronary','发现/描述','cell;verified donor/working-unit/pool按来源区分','T49783；CD816323；127candidate/473supporting','reports/CD8-METADATA-GATE-01_orchestrator_acceptance_and_freeze.md','results/tables/atlas_CD8_metadata_gate01_reviewed_v1_cell_metadata.csv','184073仅1323clean-singlet T；compositionFALSE；218166不进入',state='CD8正式NN11群；SNN15为影子结果',candidate='独立的127/473 operational freeze，不是A90/B222',limits='314596 sampleID非donor；1317784作者donor组；1987503；3176809Pt；184073两混池',sens='NN/SNN影子差异已另审；不覆盖正式NN',downstream='Results1;附录历史方法边界')
stage('04颈动脉患者','确认统计独立单位和症状分母','GSE253904 parent /253903 scRNA /253902 CITE','carotid plaque','INFERENCE_COHORT','研究声明个体患者','21论文总体；18公开标签；12本scRNA；27run',tab(Q,'patient_mapping_reviewed_v1.csv'),tab(Q,'technical_runs_audit.csv'),'只用253903；6个CITE患者不拼入；3人未解析',limits='无跨研究实名/基因型去重；run subtype与部分临床缺失NA',downstream='全部253903患者级结果')
stage('05入口','保守CD8入口是否闭合','GSE253903','carotid','独立工作入口','cell/12patients','P4179+O526=4705；core2698⊂extended4088；boundary617',tab(B,'entry_reviewed_v1_freeze.json'),tab(B,'CD8_core_reviewed_v1.csv'),'多域T/CD8及γδ/NK边界复核；群外不自动救援',qc='既有逐样本QC/Scrublet；未重QC；不是证明所有双细胞已去除',limits='保守core有选择偏差；boundary≠确诊NK/γδ；不作全组织组成',sens='extended1390额外细胞只作预定敏感性')
stage('06七状态','独立颈动脉CD8宽状态','GSE253903','carotid','队列内状态背景','cell+来源描述','2698；C0–6=946/708/404/303/241/76/20',tab(B,'PhaseB_reviewed_v1_freeze.json'),tab(B,'PhaseB_cell_annotations_reviewed_v1.csv'),'固定core；无Harmony；不因来源集中删群',state='PCA1:30；k20真SNN；Louvain1 res0.4；seed20260920',limits='C1混合；C2/3/4来源集中；C6mural RNA混合HOLD；不是外推分类器',sens='预定res0.2/0.6及来源证据；不重聚类')
stage('07候选','预设RNA模式分层','GSE253903','carotid','探索性candidate层','cell/GSM来源内','A90；B222；union312；C1114；U1252；C6HOLD20','reports/tasks/'+B+'_PhaseCD_method_lock_v1.md',tab(B,'PhaseCD_core_cell_scores_and_layers.csv.gz'),'25先验程序基因；同GSM核心细胞Q50/Q75；A优先B非A；C6覆盖HOLD',state='继承七状态',candidate='固定4-memory/2-terminal组合和8-memory程序；不是Tpex阳性名单',limits='来源内相对规则；不得写绝对Tpex丰度；同RNA selection conditioning',sens='仅原extended敏感性；无重筛',downstream='症状终点/C1配对')
stage('08症状','A+B/core是否与症状关联','GSE253903','carotid plaque','局部探索性临床关联','patient equal-weight','12=6symptomatic+6asymptomatic；312/2698',tab(S,'patient_endpoint_table_v2.csv'),tab(S,'primary_result_v1.csv'),'stroke/TIA术前6月；asymptomatic不是健康；小分母患者主分析保留',design='患者标签穷举924次 studentized mean difference；Welch近似CI',multi='单一主AB；次级A/B Holm',sens='Ncore≥50；12次LOO；去C6分母',limits='非随机标签可交换性假设；未调整临床混杂；功效低；未见明确关联≠等效',downstream='Results3限定负结果/Supp')
stage('09配对可行性','同患者同状态参照是否存在','GSE253903','carotid','reference/design layer','patient×state','12患者84组合；312有潜在参照；C1七对满足主门槛',tab(I,'analysis_metadata_sidecar_v1.csv'),tab(I,'patient_cluster_reference_availability_v1.csv'),'固定候选；非A/B且非C6潜在参照；主C1双方≥5',limits='可用参照不代表matching平衡；C/U不是认证阴性；C2主要单患者',downstream='C1配对；其他状态只描述')
stage('10配对DE','C1候选相关非定义性转录差异','GSE253903','carotid','INFERENCE_COHORT限定C1','唯一独立单位patient；两库配对','7patients；143candidate/467reference；14libraries',tab(F,'primary_library_design_v1.csv'),tab(F,'primary_all_gene_effects_v1.csv'),'全基因整数计数；filterByExpr864；11定义项不进family→853；report19=4up/15down',design='edgeR4.8.2 robust QL legacyFALSE；TMM；~patient_unit_id+candidate_status；Reference baseline',cov='patient blocking；不加入症状/状态重选',multi='853内BH；报告FDR<0.05且|log2FC|≥0.5',sens='S1=131/467；7LOO每次6患者；S2五患者仅描述',limits='14库非14患者；raw深度31倍；筛选条件未消失；不能推广全部312/冠脉127',downstream='Results3；固定853排序和19模块')
stage('11受限通路','已冻结RNA差异的gene-set背景','GSE253903','carotid','同一患者DE的派生证据','7patients上游；gene-set作为检验族','7patients/853genes/1189eligible gene sets',tab(P,'ranking_audit_v1.csv'),tab(P,'pathway_integrated_adjudication_v1.csv'),'MSigDB2025.1.Hs；853交集10–300；Hallmark28/50;Reactome268/1787;GOBP893/7583',design='固定sign(logFC)×sqrt(QLF)；GSEApy1.3.1multilevel；19按4up/15down辅助ORA背景853',multi='每run×database单独BH',sens='7LOO+S1既有DE排序；4主Hallmark均同向仅MYC深度FDR<.05',limits='次级探索；三个负向LE重叠；Complement6LE；基因集名非功能活性或机制',downstream='Results4')
stage('12外部准备度','公共来源是否独立且规则可迁移','GSE246315；旧GSE224273/235436不入','carotid CD45-enriched','外部模块背景，不是严格candidate复制','12新增患者；旧10单列','论文22=12新+10旧；12GSM/24run；旧11GEX=10patients',tab(E,'new_reused_independence_v1.csv'),tab(E,'patient_CD8_state_coverage_v1.csv'),'仅new12；作者CD8含MAIT单列；无新的A/B/C1规则',limits='公开accession独立非身份去重；853中845可定位；C1无冻结可外推分类器',downstream='外部19moduleonly')
stage('13外部模块','19方向组合是否获得作者状态背景支持','GSE246315','carotid','DIRECTIONAL_MODULE_CONTEXT_SUPPORT','patient equal-weight','12全计数M0；11合格；2685naive/2168GZMK_EM',tab(M,'M0_full_count_audit_v1.csv'),tab(M,'patient_effects_v1.csv'),'双方≥20；CEA2naive8仅描述；固定19不增删；全基因分母；同患者nonMAIT标准化',design='4UP z均值−15DOWN z均值；患者两状态中位数差；2^11符号枚举及t近似CI',multi='单预设模块终点；不做19基因显著性检验',sens='11LOO及深度描述',limits='11/11同向非11队列；naive/EM不等同C1候选；深度与RNA标签竞争解释保留',downstream='Results5')
stage('14稿件整合','数值与主张强度一致','以上三证据层','coronary与carotid分开','写作设计；不追加科学结果','按图/陈述标明原单位','不生成统一总患者N',rep('HUMAN-GSE253903-PATHWAY-REVIEW-WRITING-01','manuscript_sections_v1.md'),rep(TASK,'Results_storyline_v1.md'),'仅已验收结果；完整报告阴性与敏感性',limits='尚未投稿终稿/排版；未检查不存在的全文',downstream='下一写作任务须另行授权')
save(stages,'stage_audit_matrix')

# Explicit patient/sample/run ledger; study totals retained separately, never summed as participants.
pm=read(Q,'patient_mapping_reviewed_v1.csv')
rows=[]
for x in pm.to_dict('records'):
 rows.append(dict(dataset='GSE253903',role='INFERENCE_COHORT',patient=x['patient_unit_id'],sample=x['gsm'],library=x['library_id'],runs=x['sequencing_runs'],n_runs=x['n_sequencing_runs'],unit_semantics=x['patient_unit_status'],condition=x['symptom'],cells=x['n_core'],source=tab(Q,'patient_mapping_reviewed_v1.csv')))
emap=read(E,'paper_series_patient_sample_run_map_v1.csv')
for x in emap.to_dict('records'):rows.append(dict(dataset=x.get('gse','GSE246315_ROUTE'),role=x.get('scope_role','SEE_SOURCE_RECORD'),patient=x.get('patient_unit','SEE_SOURCE'),sample=x.get('gsm','SEE_SOURCE'),library=x.get('technical_unit','SEE_SOURCE'),runs=x.get('srr','SEE_SOURCE'),n_runs=1,unit_semantics='ONE_TECHNICAL_RUN_ROW_NOT_ONE_PATIENT; patient key repeats intentionally',source=tab(E,'paper_series_patient_sample_run_map_v1.csv'),source_record_json=json.dumps(x,ensure_ascii=False)))
cm=read('atlas_CD8_metadata_gate01_reviewed_v1','sample_manifest.csv')
for x in cm.to_dict('records'):rows.append(dict(dataset=x.get('dataset'),role='DISCOVERY_OR_T_ONLY_SOURCE',patient=x.get('donor_id'),sample=x.get('sample_id',x.get('sample_batch')),unit_semantics=x.get('donor_status'),source='results/tables/atlas_CD8_metadata_gate01_reviewed_v1_sample_manifest.csv',source_record_json=json.dumps(x,ensure_ascii=False)))
save(rows,'dataset_patient_sample_run_roles')

issues=[
('D01','MAJOR_NONBLOCKING','历史CURRENT/STATUS不再匹配PhaseB发布时hash','非科学输入漂移：1419正式manifest行相符；两导航文件有后续授权更新','新报告只引用当前导航和原freeze；保留本轮before快照与所有旧记录','不改正式数值',tab(TASK,'manifest_verification_v1.csv')),
('D02','MAJOR_NONBLOCKING','早期PhaseCD仍写patient未知/来源描述；模块原执行报告仍待验收','时点正确但不能作为当前权限；12患者桥及模块正式验收已取代','在本轮跨阶段表及图注使用reviewed患者分母/正式角色；历史文件不覆盖','说明性版本替代',rep(Q,'controller_decision_v1.md')+';'+rep(M,'controller_acceptance_v1.md')),
('D03','MAJOR_NONBLOCKING','冠脉NN与颈动脉SNN及两个candidate体系易混','冠脉NN11与SNN15影子不可互换；253903真SNN7；127/473不是312的父集合','Methods分队列写图算法；禁止画成单一筛选漏斗','发现层仍受原图选择限制',rep('HUMAN-CD8-METHOD-EXPLANATION-CORRECTION-01','manuscript_methods_results_corrected_v1.md')),
('D04','MAJOR_NONBLOCKING','21/18/12/7/11以及22/12/10分母需全稿一致','当前机器表未误用；单一总N会误导','交付分母表、图表顺序和逐claim N；3未解析保持UNKNOWN','不新增患者',tab(TASK,'GSE253903_denominators_v1.csv')),
('D05','MAJOR_NONBLOCKING','来源内候选定义与同RNA推断的循环风险','25定义marker被排除但coexpression/selection conditioning仍在','写候选相关非定义性转录差异，不写独立身份确证；Source-relative abundance','非阻断既有探索estimand',tab(F,'primary_all_gene_effects_v1.csv')),
('D06','MAJOR_NONBLOCKING','方向稳定容易被写成持续显著','4Hallmark方向稳定；3负向深度FDR约.087；S1仅15/19基因FDR通过','将限定句纳入新Results/图注；不降FDR或改数值','部分显著性对深度敏感',tab(P,'pathway_integrated_adjudication_v1.csv')),
('D07','MAJOR_NONBLOCKING','外部模块不等于严格复制；深度残留','同患者作者naive vs GZMK_EM，不是A/B vs C1noncandidate','只写directional module context support；不声称具体pathway复制','不改变已冻结PASS范围',rep(M,'controller_acceptance_v1.md')),
('L01','MAJOR_NONBLOCKING','既有局限：atlas donor/QC链异质，来源/condition混杂','atlas发现用途内可保留；不能挪入正式疾病推断','限制段保留FROZEN WITH PROVENANCE WARNING','无新rerun依据','reports/UPSTREAM-PROVENANCE-REVIEW-01_orchestrator_adjudication.md'),
('L02','MAJOR_NONBLOCKING','本轮本地审计未重新读/哈希13项远端canonical记录','不是新鲜远端完整性证明；先前受控记录和本地sidecar闭合','明确NOT_REHASHED_REMOTELY；不声称全量RDS重新验收','不阻断本地结果整合',tab(TASK,'manifest_verification_v1.csv')),
('L03','MINOR','历史资源检索原因与图件候选术语','GSE253903历史遗漏原因UNKNOWN；A/B图是RNA模式非身份','新legend补限定语，旧图仍保存；可排版但不能改点/颜色含义','展示修订，不重算',rep(V,'GSE253903_omission_v1.md'))]
save([dict(issue_id=i,severity=s,finding=f,evidence_assessment=e,correction=c,residual_limit=l,evidence_path=p.replace('reports/HUMAN-CD8-METHOD-EXPLANATION-CORRECTION-01_manuscript_methods_results_corrected_v1.md','reports/HUMAN-CD8-METHOD-EXPLANATION-CORRECTION-01/manuscript_methods_results_corrected_v1.md')) for i,s,f,e,c,l,p in issues],'issues_and_severity')

questions=[
('患者/样本重复计数','未见当前主统计误计；25390312、246315新12；旧10排除','公开研究键而非跨机构基因型去重',Q),
('技术run当患者','25390327run→12library；24631524run→12患者；主统计7/11','run具体lane/reseq未知，不影响独立单位',Q),
('同一资源双计','198750/Zenodo同源登记；父子系列非独立验证','清单50资源不保证50队列',V),
('细胞级伪重复','C1患者配对；症状患者等权；外部患者等权；图无细胞P','细胞程序只描述',F),
('定义循环','显式存在same-RNA选择条件；排除25marker不足以消除','所有身份升级禁止',F),
('结果后调阈值','时间/代码链未见：PhaseCD方法2026-09-20早于DE/外部/通路09-22','不是声称从未看过任何RNA探索数据',B),
('发现推断角色混用','当前正式三层角色分离','历史atlas只发现；整稿不得补写 pooled DiseaseControl',V),
('两颈动脉研究复用','公开GSM/BioSample/SRX桥未见new12与253903重叠','不能排除不可见实名同人',E),
('状态标签跨队列等同','没有冻结C1外推分类器；作者naive/GZMK_EM单独命名','外部不是严格C1复制',E),
('显著性/方向混淆','新整合明确4项方向稳定≠4项持续显著','深度FDR3项约.087',P),
('基因集名→机制','禁止MYC activation/排斥抑制/补体功能结论','同一853表达证据的派生描述',P),
('负结果/失败隐匿','症状P.370、S1显著性下降、外部深度、无身份确证均保留','旧终态文件保留时点而非删除',S),
('不同分母','分母独立建表；each LOO6；7LOO不是42patients','3未解析不进分母',Q),
('图用旧版本','主选gene MA修正版、症状v2endpoint、pathway与外部v1核对','本轮抽检4核心图；非所有历史图重渲染',F),
('数字不可追溯','主数字均连到CSV与manifest；远端RDS仅canonical','未伪称重新读取所有原始数据',P),
('Methods与代码','冠脉NN/颈动脉真SNN区分；原生z score非AddModuleScore；pairedReferencebaseline一致','旧报告原时点表述由新稿限定',B),
('单患者/状态/少数基因','C1是主估计对象；19方向LOO一致但C2主要单患者；Complement6LE','不推广全312；不把LE多个集合当独立证据',F),
('复用样本当外部','GSE2242736+2354364旧患者不进new12','Sample3/3A旧键拼写不一致已登记；不影响new12',E),
('19选择性报告','853全表、36601全featureledger、19预定FDR及效应线保留','外部按固定19，不因结果修改',F),
('每个主张有边界','已输出claim矩阵及禁止措辞','未审不存在的完整稿件/未来新增主张',TASK)]
save([dict(question_id=f'RT{i:02}',question=q,finding=a,residual_risk=l,evidence_stage=e,verdict='NO_NEW_BLOCKER_WITH_EXPLICIT_LIMITS') for i,(q,a,l,e) in enumerate(questions,1)],'cross_stage_redteam_risks')

claims=[
('CL01','分层证据架构，而非单一人群验证漏斗','结构/溯源','coronary;253903;246315','按层独立',tab(V,'existing_atlas_fitness_v1.csv'),'Fig1/Table1','已验证架构','冠脉发现、颈动脉推断、外部模块背景','全部队列共同确证Tpex','多血管床与采样差异'),
('CL02','独立颈动脉core2698、七状态；A90/B222','选择定义描述','GSE253903','细胞+12患者',tab(B,'PhaseCD_core_cell_scores_and_layers.csv.gz'),'Fig2','冻结操作性定义','source-relative candidate RNA pattern','312 confirmed Tpex；C1纯Tcm','来源分位、C6及来源集中'),
('CL03','C1内7患者配对产生19报告基因/853检验','患者结构化探索','GSE253903','7paired patients',tab(F,'primary_all_gene_effects_v1.csv'),'Fig3A/SuppTable4','受选择条件约束的转录差异','candidate-associated non-definition expression','独立身份验证；干细胞功能','143/467；C1混合；不代表全部312'),
('CL04','19方向LOO与S1一致，显著性非全部保留','依赖敏感性','GSE253903','原7患者；每LOO6',tab(F,'gene_patient_consistency_sensitivity_summary_v1.csv'),'Fig3B/SuppFig4','方向支持','19方向保留；S1 15FDR/14效应线','19在所有复算稳定显著','深度31倍、范围重叠非完全匹配'),
('CL05','本12例未见明确症状关联','患者级探索性临床负结果','GSE253903','6vs6',tab(S,'primary_result_v1.csv'),'Fig3C/SuppFig5','不确定性较大','delta−3.65pp, CI−13.00..5.69,P.370','无差异/等效/保护作用','非健康对照；来源相对定义；无临床混杂调整'),
('CL06','MYC_TARGETS_V1正向，其余3主集合负向','同DE派生gene-set','GSE253903','7patient source statistics',tab(P,'pathway_integrated_adjudication_v1.csv'),'Fig4','方向级别','MYC-target-associated transcript pattern；immune-response-associated sets','MYC功能增强；补体/排斥机制受抑','853覆盖有限；集合语义非机制'),
('CL07','4主Hallmark方向稳定；仅MYC深度仍FDR<.05','依赖敏感性','GSE253903','7LOO+S1',tab(P,'pathway_integrated_adjudication_v1.csv'),'Fig4B','ROBUST_DIRECTIONAL_SUPPORT非持续显著','方向稳定、显著性对深度敏感','全部通路已独立验证','负向共同GZMA、Complement6LE'),
('CL08','11外部患者固定19模块同向','独立来源/不同estimand背景','GSE246315 new12','11eligible patients',tab(M,'patient_effects_v1.csv'),'Fig5','DIRECTIONAL_MODULE_CONTEXT_SUPPORT','作者naive-GZMK_EM状态轴方向支持','A/B严格复制；C1配对复制；19逐基因验证','作者RNA标签；深度关联；标准化组成'),
('CL09','目前不确证Tpex或机制','科学解释上限','两个人颈动脉层+冠脉历史','不新增统计',rep(TASK,'audit_report_v1.md'),'Discussion','限制性结论','RNA-defined candidates with memory-related features','confirmed Tpex；自我更新/分化能力/病因','无独立功能证据；Mouse本轮不参与')]
save([dict(claim_id=i,claim=c,evidence_level=l,dataset=d,unit=u,result_file=f,figure=t,strength=s,allowed_wording=a,prohibited_wording=p,limitation=x) for i,c,l,d,u,f,t,s,a,p,x in claims],'claim_to_evidence')

figs=[
('Fig1','A–C','三层来源与不同分母','Architecture/table only; no new plot this turn','coronary discovery /25390312patients /246315new12eligible11','NA: no single total N','拟排版：现有数字和角色图形化，不计算新结果','MAIN'),
('Fig2','A','颈动脉七状态UMAP',B+'_PhaseB_01a_core_partition_UMAP.png','2698cells/12patients','cell display, not cell inference','保留C6HOLD；不用Tpex名称','MAIN'),
('Fig2','B–C','marker背景与固定候选位置',B+'_PhaseB_02_broad_state_DotPlot.png;'+B+'_PhaseCD_04_candidate_layers.png','2698；A90/B222','定义性RNA显示','候选dotplot不再当独立验证；精简panel，仅排版','MAIN'),
('Fig3','A','非定义性配对效应',F+'_02_nondefinition_gene_effects_v1.png','7patients;143/467;853/19','7paired patients','已视觉核对；19上4下15，非定义≠非循环','MAIN'),
('Fig3','B','逐患者方向与LOO',F+'_03_patient_direction_and_LOO_v1.png','7patients；eachLOO6','非7次独立复现','与主效应相邻，不只放补充隐藏','MAIN'),
('Fig3','C','限定临床负结果',S+'_figure01_patient_proportions_v1.png','12=6symp+6asymp；core2698','patient equal weight','已视觉核对；2/21小分母标注；CI/P放图注','MAIN_OR_SUPPLEMENT_IF_SPACE_WITH_MAIN_TEXT_RESULT'),
('Fig4','A–B','主Hallmark与敏感性',P+'_01_primary_pathway_dotplot_v1.png;'+P+'_02_pathway_stability_v1.png','7paired patients;853 genes','set BH per database/run','稳定性图已复核；星号仅BH<.05；3负向S1无星','MAIN'),
('Fig5','A–B','独立作者状态的模块背景',M+'_01_patient_pairs_v1.png;'+M+'_02_patient_effects_v1.png','new12;eligible11;2685/2168','patient median difference','效应图已复核；CEA2空心仅描述；不要标题External replication','MAIN'),
('SuppFig1','all','入口/γδ/NK与图语义',B+'_01_gamma_boundary.png;'+B+'_02_lineage_competition.png','P4179/O526/core2698/ext4088/boundary617','technical/lineage audit','不把boundary全作已证γδ/NK；冠脉NN影子另页','SUPPLEMENT'),
('SuppFig2','all','来源集中/C6混合',B+'_PhaseB_03a_source_composition_v2.png;'+B+'_PhaseB_02_lineage_DotPlot.png','7states/12sources','source descriptive','C2/3/4来源集中主文必须提示','SUPPLEMENT'),
('SuppFig3','all','定义程序、context及extended',B+'_PhaseCD_01_program_violins.png;'+B+'_PhaseCD_06_Tpex_context_not_identity.png;'+B+'_PhaseCD_08_extended_sensitivity.png','core2698/ext4088','cell descriptive','Tpex context无最终阳性名单；不宜独立主图当身份验证','SUPPLEMENT'),
('SuppFig4','all','配对库与depth诊断',F+'_01_patient_paired_library_QC_v1.png','14libraries/7patients','paired QC','31倍库大小与S1保留；选用已有修正版','SUPPLEMENT'),
('SuppFig5','all','症状敏感性',S+'_figure02_prespecified_sensitivities_v1.png','primary12/S1 11/LOO11','patient','不隐去CI宽及不显著','SUPPLEMENT'),
('SuppFig6','all','外部深度限制',M+'_03_depth_context_v1.png','12described/11primary','patient summaries/correlations descriptive','无cell P；主文引用深度未排除','SUPPLEMENT')]
frows=[]
for label,panel,q,fs,n,unit,act,where in figs:
 frows.append(dict(figure=label,panel=panel,question=q,existing_files=';'.join('results/figures/'+f for f in fs.split(';')) if '.png' in fs else fs,denominator=n,unit=unit,legend_and_layout_requirements=act,placement=where))
save(frows,'figure_order')
supp=[('Table1','研究层级/分母',tab(TASK,'dataset_patient_sample_run_roles_v1.csv')),('SuppTable1','50资源与父子系列/复用',tab(V,'master_inventory_v1.csv')+';'+tab(V,'series_paper_patient_map_v1.csv')),('SuppTable2','患者元数据与技术run',tab(Q,'patient_mapping_reviewed_v1.csv')+';'+tab(Q,'technical_runs_audit.csv')),('SuppTable3','入口/状态/候选逐键',tab(B,'entry_cell_decisions_reviewed_v1.csv')+';'+tab(B,'PhaseCD_core_cell_scores_and_layers.csv.gz')),('SuppTable4','全feature/853/19与患者一致性',tab(F,'primary_all_gene_effects_v1.csv')+';'+tab(F,'gene_patient_consistency_sensitivity_summary_v1.csv')),('SuppTable5','症状完整主次终点/敏感性',tab(S,'primary_result_v1.csv')+';'+tab(S,'secondary_A_B_results_v1.csv')+';'+tab(S,'sensitivity_v1.csv')),('SuppTable6','数据库/覆盖/全GSEA/ORA/LE',tab(P,'output_manifest_v1.csv')),('SuppTable7','外部独立性/全12患者模块/LOO/深度',tab(E,'new_reused_independence_v1.csv')+';'+tab(M,'patient_effects_v1.csv')),('SuppTable8','源文件版本/审计/陈述边界',tab(TASK,'input_snapshot_v1.csv')+';'+tab(TASK,'claim_to_evidence_v1.csv'))]
save([dict(order=a,scope=b,evidence_files=c) for a,b,c in supp],'supplement_table_order')
print('Documentation tables written:',len(stages),'stages',len(claims),'claims',len(figs),'figure rows',len(questions),'red-team items')

"""Package the authorized read-only audit and separate public metadata feasibility work.

No expression-model fits, enrichment calls, downloads, or changes to frozen results.
Standard-library aggregation only; existing analysis code remains the implementation source.
"""
from pathlib import Path
from collections import Counter
import csv, gzip, hashlib, json, shutil, datetime

ROOT = Path(__file__).resolve().parents[1]
A = ROOT / 'reports/audit/HUMAN_CD8_PROJECT_AUDIT_20261018_v1'
E = ROOT / 'exploratory/HUMAN_CD8_LARGE_ARTERY_EXPLORATORY_01_v1'
def put(p, s):
    p.parent.mkdir(parents=True, exist_ok=True)
    p.write_text(s, encoding='utf-8')
def js(p, x): put(p, json.dumps(x, ensure_ascii=False, indent=2))
def table(p, rows):
    with p.open('w', encoding='utf-8-sig', newline='') as f:
        w=csv.DictWriter(f, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
def sha(p): return hashlib.sha256(p.read_bytes()).hexdigest()

r=json.loads((A/'receipts/READ_RECEIPT.json').read_text())
assert r['checks']==331 and not r['failures']
assert len(r['files'])==67 and all(x['unchanged'] for x in r['files'])
for x in r['files']: assert sha(ROOT/x['path'])==x['sha256_after']

sources=[
('sample_identity','reports/GSE314596_14unit_independence_review_20261015.md'),
('author_final_QC','reports/HUMAN-GSE246315-AUTHOR-QC-LINEAGE-CHECK-01_review_v1.md'),
('scrublet_repair','reports/HUMAN-SCRUBLET-RESTORE-01_run02_controller_acceptance_v1.md'),
('earlier_project_audit','reports/HUMAN-CD8-END-TO-END-EVIDENCE-AUDIT-AND-RESULTS-INTEGRATION-01_audit_report_v1.md'),
('trajectory','reports/HUMAN-CD8-PAGA-DPT-01_executor_evidence_v1.md'),
('protein','results/HUMAN_CD8_PROTEIN_BACKGROUND_01_v1/reports/RESULTS.md'),
('IFN','results/HUMAN_CD8_IFN_FOLLOWUP_01_v1/reports/RESULTS.md'),
('IFN_methods','results/HUMAN_CD8_IFN_FOLLOWUP_01_v1/reports/METHODS.md'),
('clinical_regression','results/HUMAN_GSE314596_CLINICAL_REGRESSION_01_v1/reports/REGRESSION_RESULTS.md'),
('synthesis','results/HUMAN_CD8_CORE_EVIDENCE_SYNTHESIS_01_v1/reports/DECISION.md'),
('independent_entry','reports/HUMAN-GSE309462-INDEPENDENT-QC-CD8-ENTRY-01_executor_evidence_v1.md'),
('symptom','reports/HUMAN-GSE309462-CD8-STATE-COMPOSITION-SYMPTOM-01_executor_evidence_v1.md'),
('Pauli_source','reports/HUMAN-GSE247238-GSE294291-SOURCE-VERSION-CLOSURE-01_review_v1.md'),
('Pauli_clinical','results/HUMAN_PAULI_CLINICAL_01_v1/run01/reports/RESULTS.md'),
('route','reports/HUMAN-CD8-CLINICAL-ROUTE-REVIEW-20261015.md'),
('previous_author_draft','reports/GSE260657_author_metadata_request_email_20261015.md'),
('artery_inventory','reports/HUMAN-OTHER-ARTERY-DATASET-INVENTORY-01.md')]
source_rows=[]
for role,path in sources:
    p=ROOT/path
    assert p.exists(), path
    source_rows.append(dict(role=role,path=path,sha256=sha(p),evidence='Local report read; source identity recorded at closeout, not an independent re-run of all original data'))
table(A/'tables/narrative_source_registry.csv',source_rows)

issues=[
('A01','HIGH','source identity','GSE314596 independent patient bridge remains conditional','14 working units match 14 clinical rows on five fields, but a direct author sample-to-patient dictionary is absent. Public sample10 and 27 arteries versus 26 samples need reconciliation.','Use patient/work-unit conditional language; obtain deidentified bridge including repeats and pooling.','No inference of known duplication; do not automatically collapse or exclude units.','reports/GSE314596_14unit_independence_review_20261015.md'),
('A02','HIGH','source lineage','GSE246315 final-QC inheritance not closed','69,442 annotation keys have no final-QC or doublet fields; 16 CEA7 cells have 405–697 detected genes versus a >700 script filter; object names/index mapping are ambiguous.','Request final keep barcodes, QC/doublet decisions and release/code version.','Not proof of author error or proof these cells are doublets.','reports/HUMAN-GSE246315-AUTHOR-QC-LINEAGE-CHECK-01_review_v1.md'),
('A03','HIGH','background completeness','Cross-cohort full-background IFN replication remains incomplete','Two old external AB-reference analyses retain restricted target backgrounds; saved full QL fit was not found at the original inspected run locations. Counts/design is not a QL fit.','Explicitly authorize an identical-model full-background rebuild if desired, with the original frozen parameters and new output directory.','Current task stopped at the approved plan gate; no reconstruction from 853 target rows.','results/HUMAN_CD8_IFN_FOLLOWUP_01_v1/tables/full_background_export_status.csv'),
('A04','HIGH','interpretation','RNA selection and operational protein gates limit independence','Protein CCR7/RA/RO background is orthogonal to the background selection, but A/B labels remain RNA-defined. No FMO/clone-lot calibration establishes universal positive gates.','Describe operational phenotype and same-cohort sensitivity; prioritize independent matched protein/TCR evidence.','Do not relabel as an independent external validation, novel Tpex lineage or causal IFN inhibition.','results/HUMAN_CD8_PROTEIN_BACKGROUND_01_v1/reports/RESULTS.md'),
('A05','MEDIUM','multiplicity','Positive old family and negative new family must both be reported','Original 41-family eligible-set BH differs from new fixed 12-test sensitivity BH. New sensitivity q values are all >=0.05; multiple historical branches are not one experiment-wide controlled family.','Retain the complete family ledger and hypothesis history; use prespecified independent future validation.','Do not merge heterogeneous historical tests into an improvised omnibus BH or select only favorable branches.','results/HUMAN_CD8_IFN_FOLLOWUP_01_v1/reports/RESULTS.md'),
('A06','MEDIUM','trajectory','PAGA/DPT supports state ordering only','Six saved DPT tables preserve 2,698 keys, 20 disconnected C6 NA; root choice changes ordering more than k=15 versus30. Source concentration and RNA-root selection remain.','Use descriptive state-gradient language and show root sensitivity.','No lineage, temporal transition, self-renewal or clone expansion proof.','reports/HUMAN-CD8-PAGA-DPT-01_executor_evidence_v1.md'),
('A07','MEDIUM','clinical','No stable positive clinical result supports prioritizing a clinical mechanism','48 univariate tests: one raw P<0.05 and zero family q<0.05; 24 regression tests and 8 Pauli tests: zero raw P<0.05. Small groups and some residual patterns limit precision.','Retain null estimates and uncertainty; stop broad clinical scanning, including MYC.','No post-hoc deletion, changed family or new model to recover significance.','results/HUMAN_GSE314596_CLINICAL_REGRESSION_01_v1/reports/REGRESSION_RESULTS.md'),
('A08','MEDIUM','cohort comparability','Several datasets are context evidence rather than independent replications','GSE247238/GSE294291 share one study; pooled libraries are not individual donors; GSE309462 uses independent QC and has many unclassified CD8-entry cells.','Keep a study/donor/library/QC lineage table and separate within-cohort questions.','Do not count accessions, libraries or unmatched cell totals as independent biological replications.','reports/HUMAN-CD8-END-TO-END-EVIDENCE-AUDIT-AND-RESULTS-INTEGRATION-01_audit_report_v1.md'),
('A09','CLOSED','technical','GSE314596 Scrublet export omission was repaired','13,330 scores restored: 13,171 <=0.2 and159 >0.2. Another cohort\'s 2,993 scores remain NA.','Cite the restored evidence, retain missingness and actual version uncertainty.','<=0.2 is not proof of singlet; do not reclassify the previous missing column as algorithm failure.','reports/HUMAN-SCRUBLET-RESTORE-01_run02_controller_acceptance_v1.md'),
('A10','CLOSED','audit implementation','Boolean serialization caused six audit false alarms','FALSE versus False string comparison failed; normalization to booleans resolved all six without changing scientific tables.','Original script, failed checks and log retained; corrected 331 checks all pass.','No biological label inconsistency was found.','receipts/READ_RECEIPT_boolean_string_failure.json')]
table(A/'tables/ISSUES_AND_ACTIONS.csv',[dict(id=i,priority=p,category=c,finding=f,evidence=e,next_action=n,boundary=b,source=s) for i,p,c,f,e,n,b,s in issues])

put(A/'AUDIT_REPORT.md', '''# 项目只读审计与后续路线

审计目录日期：2026-10-18；执行回执采用 UTC 时间（2026-10-17）。本次由同一执行者进行独立校核步骤，不声称外部独立审计。审计不修改冻结结果、参数、标签或项目当前状态。

## 结论

**现有计算结果可以保留，但不足以支持“新 Tpex 亚群”“IFNγ 产生降低”或因果抑制机制。** 当前最有价值、也最可守住的表述是：RNA 定义的候选记忆样 CD8 状态，在同队列操作性蛋白背景内呈现较低 IFNγ 响应相关转录程序；其跨队列同问题、全背景复现尚未闭合。

在直接核对的 67 个输入/结果文件上，331 项算术、键、设计和汇总检查全部通过，前后 SHA256 一致。此次没有新 DE 模型、GSEA 或大型原始单细胞对象读取。因此，“未发现计算错误”仅适用于本报告明确覆盖的范围，并不替代原始测序重处理、作者患者身份确认或全部历史代码重跑。

## 已验证：本次直接核对

| 范围 | 结果与意义 |
|---|---|
| 蛋白输入及分组 | 13,330 个唯一 RNA/ADT 键匹配；A1295、B1624、C5114、未分配5297；279 ADT 中9同型、270 CLR分母。104行样本背景计数和每组至少5细胞资格一致。 |
| pseudobulk与模型导出 | 已保存的33538基因聚合计数为非负整数，列和与文库记录一致；主背景拟合790/检验780，naive819/808，宽CCR7 949/938；定义基因保留归一化/拟合但排除检验。设计秩、残差自由度和全基因BH可重算。 |
| 深度敏感性 | 患者内中心化log2中位UMI协变量和设计一致；原始患者delta在基线/深度模型相同是正常的：它是未调整的表达差值，不能标成调整效应。 |
| 临床统计 | 48项单变量检验的6/18/8/8/8家族BH可重算，1项原始P<0.05、0项q<0.05；24项回归的三个8项家族及设计/效应单位一致，0项原始P<0.05；Pauli的2/6家族共8项同样无原始P<0.05。 |
| PAGA/DPT | 6组合均保留2698键和原标签，C6的20个细胞DPT为NA；中位数及Spearman重算。相同根的k15/k30相关约0.989–0.994；涉及第三根的比较约0.770–0.798，提示根敏感性不能省略。 |

逐项结果见 [arithmetic_checks.csv](tables/arithmetic_checks.csv)，来源及哈希见 [READ_RECEIPT.json](receipts/READ_RECEIPT.json)。这些数值核对没有重新拟合模型，也不能诊断未记录的实验混杂。

## 已验证：最新 IFN 结果的适当解释

主蛋白背景为CCR7+CD45RA−CD45RO+，8个可用配对工作单位，AB98/非AB345，780个非定义检验基因，IFNγ集合覆盖28/200。原41集合分析的IFNγ q=0.036487，深度敏感性q=0.030921，保留原家族身份。最新固定12项敏感性中10项可检验、2项IFNα非共享集合因3基因覆盖为NA，全部q≥0.05；IFNγ全集合基线/深度q均约0.05798。方向保留，但新家族没有达到显著性。

去除Cai细胞毒集合重叠成员后，覆盖26/196，方向仍负；这不能证明独立于所有活化/细胞毒过程。IFNγ非IFNα部分方向仍负也不能证明IFNγ特异受体缺陷；共享成员覆盖只有11/73。主11个leading-edge成员在5–8/8单位原始delta为负是描述性一致性，并非逐一单基因显著、调整后患者效应或留一法稳健性。HLA-DRB1主/深度全基因q约0.126/0.675，不能单独突出为确证靶点。

旧RNA AB相对参考与A相对B回答不同问题，不能混合。旧三队列AB相对参考的共有28个IFNγ成员中11个同为负，公共leading edge为CD74、GZMA、HLA-A、HLA-DRB1、PSMB9；其外部853目标背景有限，不能包装为全转录组独立确认。同队列naive样6配对、宽CCR7 13配对也是敏感性，而非外验。

## 待验证：最影响可信度的缺口

1. **GSE314596独立患者桥接。** 既有14单位审查用5个临床字段匹配了14记录，但缺作者直接字典；不是已证实重复，也不是独立性完全确认。原报告“患者”的简写应在后续摘要明确限定为按现有映射定义的患者/工作单位；本审计不改写冻结原报告。26个工作单位、27段动脉及公开缺失sample10仍需作者说明。8配对蛋白主结果也受该来源假设约束。
2. **GSE246315作者final-QC版本。** 69442条注释无最终QC/双细胞决策字段；16个CEA7细胞405–697基因与公开脚本>700阈值不一致，且对象名/样本索引存在版本歧义。不能据此直接称作者分析错误或排除这些细胞；需要最终保留名单和版本链。
3. **全背景外验缺口。** 原运行位置未找到两项外部旧分析的完整QL fit，GSE314596相关RDS保存的是counts/design。现有853目标表不能反推全背景。按已批准计划停在此门槛；若继续，需明确允许原模型同参数重建并保留旧结果。
4. **选择与多重探索。** 去掉定义基因不能完全消除用RNA分组后再比较RNA的选择依赖。蛋白背景改善背景定义，不能使A/B独立。多轮队列/背景/集合探索也不等于一个整体控制过的验证实验。后续应冻结单一主问题及独立验证设计，不为显著性缩小集合或换分母。

完整条目、证据和具体补救见 [ISSUES_AND_ACTIONS.csv](tables/ISSUES_AND_ACTIONS.csv)。历史报告仅作为已保存证据审阅，见 [narrative_source_registry.csv](tables/narrative_source_registry.csv)；其中来源层面的结论未在本次重新读取所有原始对象。

## 计划：建议按价值排序

**第一优先：补数据身份和同问题证据。** 获取两个主队列的作者桥接/最终QC信息；如用户另行决定重建外部全背景，沿用原paired edgeR、过滤、定义排除、排序和fgsea参数，先预检、输出新目录，不能从目标基因表补齐不存在的效应。目标是判定现有信号能否在同一问题下复现，而不是再寻找新显著通路。

**第二优先：独立的表型或克隆支持。** 等待已经发出的Fan 2024询问回复，不重复催发；只在样本身份、细胞覆盖和资源适用性明确时继续。可提供与现有状态定义不同的信息，但TCR共享/克隆大小仍不直接等于干性或谱系方向。

**第三优先：新血管床的适用边界。** 本次独立exploratory已检查5个公开候选并实际读取GSE222318 metadata，发现阶段与取材层次混杂、最终保留名单不明；目前不值得直接下载大矩阵套用模型。GSE155468和未池化的GSE234077可保留为后续候选，先取得注释/样本桥接。它们回答跨组织适用性，不是对现有冠脉蛋白背景的等价复制。

暂不推进：MYC临床扫关联、TF因果网络、IFNγ产生结论、把DPT当谱系、为凑重复而降低细胞/配对阈值。保留阴性结果；如果来源闭合后仍不能复现，可将论文定位收窄为候选状态和方法边界，而非机制发现。

## 技术修复及未覆盖范围

审计首轮6项标签比较失败来自CSV布尔字符串FALSE/False格式差异；修复为语义布尔比较后331项全过。失败脚本、表和stdout均单独保留，没有修改任何细胞标签。报告路径与终端编码显示问题仅作读取适配；磁盘UTF-8字节核实正常。

本次没有重新校验每个FASTQ/大RDS、重新运行聚类、双细胞模型、整合或DE，没有对全部原始图件重新作视觉验收；已有IFN交付中的3张图已另行验收。本次也没有独立证明Harmony消除了全部批次、作者临床记录真实性或所有公开数据最终QC一致。上述限制是范围声明，不是隐含通过。
''')

# Independently summarize the already downloaded public metadata; no second download.
p=E/'sources/GSE222318_Cell_metadata.csv.gz'
download=json.loads((E/'receipts/metadata_download.json').read_text())
assert sha(p)==download['sha256']
with gzip.open(p,'rt',encoding='utf-8-sig',newline='') as f: data=list(csv.DictReader(f))
assert len(data)==124901 and len({x[''] for x in data})==124901
counts=Counter((x['orig.ident'],x['Group1'],x['Group2'],x['Position'],x['Sex']) for x in data)
rows=[dict(sample=k[0],group1=k[1],group2=k[2],position=k[3],sex=k[4],cells=n) for k,n in sorted(counts.items())]
assert len(rows)==14
table(E/'tables/GSE222318_sample_counts.csv',rows)
stage=Counter((x['group2'],x['position']) for x in rows)
table(E/'tables/GSE222318_stage_by_wall_samples.csv',[dict(stage=k[0],position=k[1],samples=n) for k,n in sorted(stage.items())])
js(E/'receipts/metadata_validation.json',dict(rows=len(data),unique_cell_keys=len({x[''] for x in data}),sample_rows=len(rows),fields=list(data[0]),sha256=sha(p),new_expression_models=0,new_enrichment=0,new_QC_filters=0,interpretation='Metadata feasibility only; neither final QC nor CD8 eligibility established'))
shutil.copy2(ROOT/'scripts/artery_exploratory01_metadata.py',E/'code/artery_exploratory01_metadata.py')

candidates=[
('GSE155468','ascending thoracic aorta','scRNA','8 ATAA / 3 controls;11 participants','~100.2 MB processed count text; no download here','Control tissues include heart-transplant recipients and a lung donor; final CD8 annotation and patient coverage not checked','Candidate for state distribution/boundary analysis after source/coverage checks','Cached official GEO SOFT'),
('GSE166676','infrarenal abdominal aorta','scRNA','4 AAA / 2 occlusive-disease controls;6 participants','~47 MB processed data; no download here','Controls are occlusive disease, not healthy; small group structure; preserve frozen eligibility limits','Lower priority contextual analysis, not a healthy-control replication','Cached official GEO SOFT'),
('GSE207784','ascending thoracic aorta','snRNA','6 sporadic ATAA / 7 nonaneurysmal;13 donors','Processed h5ad public; no download here','Nuclear modality and pre-mRNA differ; control collection includes postmortem/autopsy; no drop-in whole-cell thresholds','Defer unless a justified modality-specific plan is explicitly reviewed','Cached official GEO SOFT'),
('GSE222318','aortic dissection/aorta','scRNA','9 AD / 5 normal;14 metadata sample IDs','Metadata 2,169,300 bytes downloaded;124901 unique keys; ~245 MB count file not downloaded','Acute/subacute Intima-medium versus chronic/normal Whole; sex imbalance; published-final-cell version not closed; no cell labels in metadata','Hold expression analysis; request final annotation, patient bridge, wall definitions and any available VDJ','Direct public metadata plus cached official GEO SOFT; PubMed37992083'),
('GSE234077','femoral/carotid plaque','CD45-enriched scRNA','9 femoral / 4 carotid people in10 libraries;8 unpooled libraries (6 femoral/2 carotid)','~446 MB processed count matrix; raw reads restricted by consent; no download here','F1-3 and C1-2 pooled; flow is separate from scRNA; no matched ADT/TCR shown in inspected paper','Candidate for unpooled within-sample state analysis after final annotation/coverage; do not invent donor splitting','JCI Insight2023 PMC10544225 and cached GEO SOFT')]
table(E/'tables/CANDIDATE_DECISIONS.csv',[dict(accession=a,tissue=t,modality=m,biological_units=u,available_input=i,limitation=l,decision=d,source=s) for a,t,m,u,i,l,d,s in candidates])
put(E/'reports/FEASIBILITY.md', '''# 大动脉数据探索：metadata可行性结论

**状态：独立 exploratory，已完成来源及metadata检查；没有新生物学模型或正式主线结论。** 用户授权允许必要探索，但本次输入检查已经发现足以改变设计的问题，故不为运行而运行。

## 已验证

直接读取既存官方GEO归档的5个队列记录，详细决策见 [CANDIDATE_DECISIONS.csv](../tables/CANDIDATE_DECISIONS.csv)。归档身份见 [cached_sources.json](../receipts/cached_sources.json)，它们不是本日在线重新发布版本核验。

实际从官方FTP下载并核验GSE222318的Cell_metadata.csv.gz：2,169,300字节，SHA256 `5321e20232ae1578de3d8f554d6332baa8da3cb61b18e22a4d2cb13d157633c8`。它包含124901个唯一细胞键、14个orig.ident，只有样本、UMI、基因数、线粒体比例、性别、分组与取材部位字段，无celltype、最终QC/双细胞决策、ADT或TCR克隆字段。见 [14样本计数](../tables/GSE222318_sample_counts.csv)。

4个acute和3个subacute样本全部为Intima-medium；2个chronic和5个normal全部为Whole。即阶段与取材层次在这一metadata中重合，不能通过简单加入协变量识别独立阶段效应。9个AD均为男性，5个normal为3男2女。metadata总数124901与官方GEO Series_summary所述93397不是同一个明确闭合的细胞版本；差31504，不能自行假定全是QC剔除，也不能自己挑阈值补出论文结果。

GSE234077的13人形成10个文库，F1–3及C1–2池化；只有6个股动脉和2个颈动脉文库明确未池化。池化文库不能拆成独立患者。其作者代码公开，但主要是Seurat/Harmony、Celltypist、FindMarkers及组成比较，不应替换本项目已验证的患者级paired edgeR。代码仓库采用CC-BY-NC 4.0；论文指向短commit840f3f8，本次没有下载/执行该代码或声称冻结完整commit。资料见[论文](https://pmc.ncbi.nlm.nih.gov/articles/PMC10544225/)和[作者仓库](https://github.com/Feinstein-Lab/single-cell-leukocyte-profiling-of-human-atheroma)。

## 待验证与下一步

优先考虑GSE155468或GSE234077的未池化样本作为不同血管床的状态边界检查，须先明确最终CD8注释、原始count接口、患者桥接和每组覆盖；没有验证其满足现有冻结阈值。GSE222318先询问作者最终保留barcode/注释与取材方案；无这些信息不做阶段DE。GSE166676样本量小且对照为闭塞病，不代表健康。GSE207784为核转录组，不能默默套用全细胞QC/状态阈值。

新队列若进入实质计算，按项目约定建立独立队列任务，携带最新授权、冻结输入和停止条件。优先原样复用项目的counts/metadata接口、paired edgeR、定义排除、fgsea和汇总代码；只有barcode、列名、路径等必要适配进入新目录。若模态/设计要求改变科学方法，先提出具体修改理由，不能以“适配”名义换算法或降低门槛。

这些资源目前没有一个被证明是“同样蛋白背景、独立RNA标签、足够患者配对”的等价外验。不把不同血管疾病混为统一对照，不因缺ADT而声称RNA背景等同蛋白背景。

## 来源与执行边界

- [GSE222318](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE222318)；[已下载官方metadata](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE222nnn/GSE222318/suppl/GSE222318_Cell_metadata.csv.gz)；[相关原文PubMed37992083](https://pubmed.ncbi.nlm.nih.gov/37992083/)，DOI10.1093/eurheartj/ehad534，在线2023/卷期2024，不能把年份差当成不同研究。
- 其余官方记录：[GSE155468](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE155468)、[GSE166676](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE166676)、[GSE207784](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE207784)、[GSE234077](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE234077)。本地SOFT保存路径/哈希已登记。
- 某些GEO网页出现人机验证，未绕过或反复刷新；采用已归档官方文件列明的公开FTP补充metadata，单次成功，未获取受限raw reads。部分机构/出版商页面工具不可达，联系信息改用可核实的原文或公开机构索引证据。
- 无表达矩阵下载、无新模型、无软件安装、无非公开上传、无费用、无邮件发送。所有阴性可行性结论保留。脚本只做元数据计数，不引入新的生物学算法。
''')

put(A/'AUTHOR_EMAIL_DRAFTS.md', '''# 作者联系草稿（未发送）

按优先级提供，用户手动填写姓名/单位并决定发送。**Fan 2024已发邮件继续等待，不重发、不催发。** 若其他队列也已有同问题邮件，请合并到原沟通，避免重复请求。无邮箱投递测试；“核实”仅指公开来源支持地址，不保证仍有人维护。没有可用的个人写作样本，因此采用简短自然的学术英文，不声称模仿了既往邮件。

## 1. GSE314596：直接患者桥接

To: Kory J. Lavine <klavine@wustl.edu>

公开联系来源：[实验室主页](https://lavinelab.wustl.edu/)、[华盛顿大学教师页](https://cardiovascularresearch.wustl.edu/kory-j-lavine-md-phd/)。本轮官方搜索索引支持地址；教师页直接打开失败，未将其说成完整网页读取。

Subject: Clarification of sample-to-participant mapping for GSE314596

Dear Dr. Lavine,

I am studying CD8 T-cell states in vascular disease and am using the public data from GSE314596. Before treating the samples as independent participants, I would like to confirm their mapping to the clinical metadata.

Would you be able to share a deidentified key linking the processed sample IDs, GEO accessions, and participant IDs, indicating any repeated tissue segments or pooled samples? I would also appreciate clarification of how the 27 artery specimens relate to the 26 processed sample units, and whether the sample labeled “sample10” has a public accession or a different identifier.

A small mapping table would be sufficient; no identifiable clinical information is needed. This would help us preserve the correct unit of analysis and cite the dataset accurately.

Thank you for your time and for making these data available.

Best regards,
[Name]
[Institution]

## 2. GSE246315：最终QC/注释版本

To: Chiara Giannarelli <chiara.giannarelli@nyulangone.org>

公开联系来源：[NYU实验室主页](https://med.nyu.edu/research/giannarelli-lab/)的官方搜索索引；该地址亦列于[公开原文联系信息](https://pmc.ncbi.nlm.nih.gov/articles/PMC10544225/)。后一个论文仅验证联系地址，不充当GSE246315的数据版本证据。

Subject: Final cell annotations and QC version for GSE246315

Dear Dr. Giannarelli,

I am using GSE246315 to study CD8 T-cell states and would like to ensure that the public count matrix and annotations are aligned with the final analysis in your study.

Could you point me to the final retained-cell barcode list or annotated object, together with any per-cell QC and doublet decisions? We found 69,442 sample–barcode entries in the available annotations. A small subset of CEA7 cells has 405–697 detected genes, whereas the public script appears to apply a threshold above 700. This may simply reflect different processing stages or releases, and I would be grateful for clarification.

It would also help to know which release or code version produced the final annotations and the mapping between sample names and object-list indices. A compact metadata table or a pointer to an existing resource would be sufficient.

Thank you for your help and for sharing these data.

Best regards,
[Name]
[Institution]

## 3. GSE222318：最终保留细胞和取材层次

To: Yongting Luo <luo.yongting@cau.edu.cn>

公开联系来源：[PLOS作者页](https://journals.plos.org/plosone/article/authors?id=10.1371%2Fjournal.pone.0325297)、[另一公开论文PubMed40680831](https://pubmed.ncbi.nlm.nih.gov/40680831/)支持该地址。其为相关研究作者；这里不宣称已核实他是GSE222318关联EHJ论文通讯作者。若需转交，在邮件中礼貌请求。

Subject: Cell annotations and sampling details for GSE222318

Dear Dr. Luo,

I am evaluating GSE222318 for a study of CD8 T-cell states across vascular diseases. If another member of your team is the appropriate contact for this dataset, I would appreciate being directed to them.

The public Cell_metadata.csv.gz contains 124,901 cell entries from 14 sample IDs. Could you point me to the final retained-cell list and cell-type annotations used for the reported analysis, and a mapping of these sample IDs to participants and GEO accessions?

I also noticed that the acute and subacute samples are labeled “Intima-medium,” while the chronic and normal samples are labeled “Whole.” Could you clarify how these tissue preparations were defined and whether matched layer-specific data are available? We would like to avoid confusing sampling differences with disease-stage effects. If matched V(D)J contig or clonotype annotations are available, a link to those would also be very helpful.

A small metadata table or existing resource link would be sufficient. Thank you for your time and for sharing the dataset.

Best regards,
[Name]
[Institution]

## 4. GSE234077：未池化文库的最终淋巴细胞注释（可选）

To: Matthew J. Feinstein <matthewjfeinstein@northwestern.edu>

公开联系来源：[JCI Insight原文](https://pmc.ncbi.nlm.nih.gov/articles/PMC10544225/)。同文也列Edward B. Thorp和Chiara Giannarelli；首封选择一位联系人即可，不默认群发。

Subject: Final lymphocyte annotations for the unpooled samples in GSE234077

Dear Dr. Feinstein,

I am interested in using GSE234077 to examine CD8 T-cell states in femoral and carotid plaques. We plan to retain the original donor structure and treat pooled libraries as pooled samples.

Could you point me to the final cell-level lymphocyte annotations, retained-cell barcode list, and the library-to-participant mapping used in your study? In particular, I would like to confirm the six unpooled femoral and two unpooled carotid libraries, and the membership of the F1–3 and C1–2 pools.

We have located the processed counts and your public analysis repository. A compact annotation table or a pointer to an existing release would help us align these resources without reconstructing a different cell-selection scheme.

Thank you for making these data and code available.

Best regards,
[Name]
[Institution]
''')

put(A/'README.md','''# 交付入口

- [审计与建议](AUDIT_REPORT.md)
- [逐项问题及补救](tables/ISSUES_AND_ACTIONS.csv)
- [作者询问信草稿（未发送）](AUTHOR_EMAIL_DRAFTS.md)
- [331项直接检查](tables/arithmetic_checks.csv)；[来源SHA回执](receipts/READ_RECEIPT.json)
- [独立大动脉metadata探索](../../../exploratory/HUMAN_CD8_LARGE_ARTERY_EXPLORATORY_01_v1/reports/FEASIBILITY.md)

检查代码来自本项目既有结果的算术复核，不替换科学算法。原失败检查和修复版均保留。`code/cd8_audit01_checks.py`是执行快照；实际入口在项目根`python scripts/cd8_audit01_checks.py`。为保留审计快照，不建议无理由覆盖重跑；本次检查已经通过。代码需要执行时使用的现有Python及numpy/pandas/scipy环境，不在此安装/升级。

本次只读审计不修改PROJECT_CURRENT.md或STATUS.md；探索metadata也单独登记，正式主线IFN的既有完成状态不变。原科学输入保留。待作者信息及全背景重建门槛列在报告中，不伪装为已完成结果。
''')
put(E/'README.md','''# 独立探索入口

阅读[可行性结论](reports/FEASIBILITY.md)和[候选队列决策表](tables/CANDIDATE_DECISIONS.csv)。只读公开metadata和既存GEO归档；未启动新队列生物学分析。

`code/artery_exploratory01_metadata.py`是下载/清点执行快照，默认防止覆盖已有目录；请勿重复下载已完整文件。`scripts/cd8_audit01_closeout.py`仅打包并汇总已下载metadata，不联网、不读取表达矩阵、不改变科学算法。
''')

shutil.copy2(Path(__file__),A/'code/cd8_audit01_closeout.py')
shutil.copy2(Path(__file__),E/'code/cd8_audit01_closeout.py')
for d in [A,E]:
    files=[dict(path=str(p.relative_to(d)),bytes=p.stat().st_size,sha256=sha(p)) for p in sorted(d.rglob('*')) if p.is_file() and p.name!='DELIVERY_MANIFEST.json']
    js(d/'DELIVERY_MANIFEST.json',dict(utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),files=files,status='COMPLETE_WITH_EXPLICIT_SOURCE_AND_DESIGN_LIMITATIONS',new_scientific_models=0,emails_sent=0))
print(json.dumps(dict(audit_checks=331,protected_sources=67,metadata_cells=len(data),metadata_samples=len(rows),audit=str(A),exploratory=str(E),status='PACKAGED'),ensure_ascii=True))

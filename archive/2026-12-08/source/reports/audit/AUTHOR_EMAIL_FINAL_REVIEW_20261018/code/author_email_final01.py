"""Package a read-only final email review; no expression models or network calls."""
from pathlib import Path
import csv,gzip,json,hashlib,datetime,shutil,collections
R=Path(__file__).resolve().parents[1]
W=R/'reports/audit/AUTHOR_EMAIL_FINAL_REVIEW_20261018'
W.mkdir(parents=True,exist_ok=True)
for n in ['evidence','tables','code']: (W/n).mkdir(exist_ok=True)
def put(name,s):
 p=W/name;assert not p.exists(),p;p.write_text(s,encoding='utf-8')
def js(name,x):put(name,json.dumps(x,ensure_ascii=False,indent=2))
def table(name,rows):
 p=W/name;assert not p.exists()
 with p.open('w',encoding='utf-8-sig',newline='') as f:
  w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
P=Path('C:/Users/CYZ20/Documents/Codex/2026-10-11/task/gse246315_source_followup_20261013_v1')
local=[R/'PROJECT_CURRENT.md',R/'reports/tasks/HUMAN-ADT-COMPARE-01_execution_authorization_v1.md',P/'scripts/local_source_audit.py',P/'evidence/direct_matrix_verification.json',P/'results/tables/CEA7_16_direct_matrix_verification.csv',P/'results/tables/public_code_and_annotation_binding.csv',P/'sources/pinned_create_seurat.R',P/'sources/pinned_filter_process.Rmd',R/'results/HUMAN_GSE246315_EXTERNAL_VALIDATION_READINESS_01_v1/sources/author_Annotations.csv',R/'results/HUMAN_GSE246315_EXTERNAL_VALIDATION_READINESS_01_v1/sources/author_metadata_updated_02092023.csv',R/'results/HUMAN_ARTERY_SINGLECELL_INVENTORY_ROLE_AUDIT_01_v1/sources/GSE234077_metadata.txt',R/'exploratory/HUMAN_CD8_LARGE_ARTERY_EXPLORATORY_01_v1/sources/GSE222318_Cell_metadata.csv.gz']
table('tables/LOCAL_SOURCES.csv',[dict(path=str(p),bytes=p.stat().st_size,sha256=hashlib.sha256(p.read_bytes()).hexdigest(),use='Read-only source/code/metadata review; no new expression-object reads') for p in local])
for name in ['direct_matrix_verification.json']:
 shutil.copy2(P/'evidence'/name,W/'evidence'/('prior_'+name))
with (R/'results/HUMAN_GSE246315_EXTERNAL_VALIDATION_READINESS_01_v1/sources/author_Annotations.csv').open(encoding='utf-8-sig') as f: a=list(csv.DictReader(f))
counts=collections.Counter(x['sample'] for x in a);selected={k:v for k,v in counts.items() if any('GSM'+str(i) in k for i in range(8393425,8393437))}
assert len(a)==69442 and sum(selected.values())==53026 and selected['GSM8393431_CEA_scRNAseq_7']==5701
table('tables/GSE246315_existing_annotation_counts.csv',[dict(sample=k,cells=v) for k,v in sorted(selected.items())])
with gzip.open(local[-1],'rt',encoding='utf-8-sig') as f: a=list(csv.DictReader(f))
kept=[x for x in a if 800<float(x['nFeature_RNA'])<6000 and float(x['percent.mt'])<10]
assert len(a)==124901 and len(kept)==93397
js('evidence/GSE222318_metadata_threshold_check.json',dict(total=len(a),rule='nFeature_RNA >800 and <6000; percent.mt <10',kept=len(kept),meaning='Exact metadata count reconciliation, not a new final-cell annotation or biological analysis',source_sha256=hashlib.sha256(local[-1].read_bytes()).hexdigest()))
base='https://github.com/giannarelli-lab/Immune-checkpoint-landscape-of-human-atherosclerosis-and-influence-of-cardiometabolic-factors'
sources=[
('246315','GEO counts','https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE246315','Cached local official metadata/count binding and parent review; web search indexed','Count matrices/features/barcodes public; existing project has full-gene count interface','No need to request counts or FASTQ'),
('246315','Existing annotations',base+'/blob/main/Human_carotid_plaque_scRNAseq/R_scripts/Annotations.csv','Local pinned public blob and direct CSV tally this turn','69442 total;53026 from the12 samples;CEA7 5701; sample/barcode/major/fine already available','Need final-QC status/version confirmation, not generic new annotations'),
('246315','QC code',base+'/blob/main/Human_carotid_plaque_scRNAseq/R_scripts/filter_process.Rmd','Local pinned source read and current web page','CEA7 >700/<10000/mt<10; object/list/version chain not bound to annotation export','Cannot silently transplant thresholds or accuse author error'),
('246315','Paper and supplements','https://pmc.ncbi.nlm.nih.gov/articles/PMC11634783/','Parent reviewed2PDF+19XLSX; prior local supplement receipt; current PMC recaptcha stopped','Parent reports residual low-quality/multiplet exclusions; no extra final decisions found in inspected package','Not claimed every supplement independently re-downloaded this turn'),
('246315','CyTOF archive','https://zenodo.org/records/12734792','Current web file list read','FCS/CyTOF only in listed files','Not RNA barcode/QC substitute'),
('246315','Author other repositories','https://github.com/giannarelli-lab','Current organization listing read','Six repositories listed; relevant newer ZEB2 repository inspected','No identified alternative final-QC table in inspected route; not an internet-wide absence claim'),
('246315','Newer CD8 author code','https://github.com/giannarelli-lab/ZEB2-CD8-atherosclerosis/blob/main/Figure_1_CD8_github.R','Current code read at readRDS lines','Uses local Giannarelli_carotid.rds and CD8_T2D_ms_version.rds; inspected page exposes no download URL for those objects','A code filename is not proof of a downloadable final object'),
('246315','Newer archive pointer','https://doi.org/10.5281/zenodo.20721348','ZEB2 README explicitly labels Human/Mouse CyTOF; archive click failed','Archive contents not independently verified this turn','Do not claim its unseen contents were checked or retry failed endpoint'),
('234077','GEO counts','https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE234077','Local official SOFT read; parent counted10 barcode files; current GEO recaptcha stopped','10 MTX/features/barcodes libraries public; parent count83121 versus published65920','Raw count layer available; final published membership not supplied by counts alone'),
('234077','Public archive','https://ftp.ncbi.nlm.nih.gov/geo/series/GSE234nnn/GSE234077/suppl/GSE234077_RAW.tar','Exact URL in local official SOFT; not downloaded this turn','Processed deposited count files despite RAW.tar name','No restricted sequencing reads requested'),
('234077','Original code','https://github.com/Feinstein-Lab/single-cell-leukocyte-profiling-of-human-atheroma','Current repo/README read; parent checked main and840f3f8','Code and annotation logic; parent reports5 text files without final per-cell table/RDS','Saved final labels/keep list needed to inherit original authors final selection'),
('234077','Original article','https://pmc.ncbi.nlm.nih.gov/articles/PMC10544225/','Previously read this session and parent recheck','65920 final cells; independent flow not matched per-cell ADT; data/code pointers','Not an orthogonal matched-protein validation'),
('234077','Supplement PDF','https://insight.jci.org/articles/view/171359/sd/pdf/render/1','Current PDF text read pages1/2','S2 genes200–2500 and UMIs200–10000; S3 pool membership public','Clarify actual QC rule; do not ask already-known pooling mapping'),
('234077','Supplement source XLSX','https://insight.jci.org/articles/view/171359','Parent inspected5-sheet source XLSX; precise asset URL not supplied to local executor','Aggregate statistics, no per-cell barcode; parent flags Fem7 cluster0 27763 > library8422','Do not reconstruct cells from aggregate table or invent corrected value'),
('234077','Author other repositories','https://github.com/Feinstein-Lab','Current organization page read','Three repositories; other resources HIV-HFpEF and PBMCvPLAQUE_Multiome','No identified final234077 metadata replacement'),
('234077','Other multiome code','https://github.com/Feinstein-Lab/PBMCvPLAQUE_Multiome','Current repo read','One PBMC and one plaque sample; not identified as original10-library final metadata','Do not mix cohorts or substitute unmatched modality'),
('234077','Third-party annotated atlas','https://github.com/heiniglab/reproducibility-plaque-atlas','Current primary repository README read','Lists Slysz carotid27245/3 libraries and femoral35371/7; counts declared at adata.raw.X','Real alternative for independent reprocessed-entry plan, not original65920 final set or independent cohort'),
('234077','Atlas object portal','https://cellxgene.cziscience.com/collections/db70986c-7d91-49fe-a399-a4730be394ac','Repository-linked portal opened; dynamic shell only; object not downloaded','Downloadable atlas declared by original atlas authors; per-cell keys/coverage not locally tested','Pending interface/provenance check before reuse; no immediate replacement of frozen entry'),
('234077','Atlas paper','https://www.nature.com/articles/s41467-025-63202-x','Publisher access failed500/auth redirect; no retry','Primary repository provides title/DOI and dataset table','Do not claim full paper read this turn')]
table('tables/PUBLIC_ALTERNATIVES.csv',[dict(cohort=c,resource=n,url=u,evidence_level=e,available_or_found=f,limitation_or_action=l) for c,n,u,e,f,l in sources])
requests=[
('GSE246315','Whether current Annotations.csv is final after all QC/multiplet exclusions','Required for claiming inheritance of authors final selection','Could be resolved by precise written version confirmation alone','No new annotation generation requested'),
('GSE246315','QC and count-matrix version used for annotation export, especially CEA7','Required to reconcile static-code/observed-count relationship','If current public matrix and annotations are final, confirm that relationship','Do not demand rerunning QC or identifying new doublets'),
('GSE246315','Different final barcode list or existing exclusion flags, only if applicable','Conditional requirement if published annotations are not final','Public link or compact existing metadata enough','Avoid duplicate generic annotation/count request'),
('GSE234077','Retained original barcode+library ID and final lymphoid cluster/celltype','Required for original-author final-state inheritance; saves reannotation if using independent alternative','Compact metadata sufficient; RDS optional convenience','If renamed, need existing key mapping back to GEO columns'),
('GSE234077','Actual nFeature upper threshold and doublet/multiplet handling','Required for faithful original QC interpretation','A written rule/version explanation plus available flags sufficient','Absence of calls does not prove no QC; do not ask to run a new method'),
('BOTH','Unnormalized gene counts/features/barcodes','Already public, do not request','Supports pseudobulk/program analysis after final cells and adequate coverage established','Raw FASTQ, integrated matrix, PCA/Harmony and entire RDS not mandatory'),
('BOTH','Full clinical histories/new assay data','Not needed by current within-sample program plan','Existing sample/library/pool identities sufficient for current paired structure','No new clinical association, TCR/ATAC/ADT request; batch constant within patient absorbed by paired design, not proof all batch effects absent')]
table('tables/MINIMAL_REQUESTS.csv',[dict(cohort=c,item=i,necessity=n,acceptable_delivery=a,excluded_scope=e) for c,i,n,a,e in requests])
put('EXECUTOR_REVIEW.md','''# HUMAN-CD8-AUTHOR-EMAIL-FINAL-01：执行者限定复核

2026-10-18。角色：当前本线程为父线程01a13b36-3754-73b6-b882-20222f22e03c委派的本地核查执行者，不冒充原统筹者。本地项目任务书记载原Controller为019fae29-d509-7622-93ed-00d8a1163e1c；本机codex_app.read_thread确实返回标题“统筹者”、hostId=local，最新历史还包含用户明确“你就是统筹者”。已通过支持接口送达本任务，请其实际审阅；最终状态以单独的CONTROLLER_RESPONSE记录为准。未访问会话存储或绕过拒绝。

## 对用户三项问题的执行者判断

1. **两封均有合理用途，但不是全项目必须等待的绝对阻塞。** GSE246315优先：确认现有注释是否已是最终保留集，解除现行分析对作者QC继承的来源疑点；无需重新索要已经公开的全部注释。GSE234077是拟探索的备选队列：若要沿用原作者最终CD8入口，需要最终barcode/文库/淋巴细胞标签及实际QC规则；若用户以后选择明确的独立重处理或第三方图谱入口，可不等待这封回复，但须另行冻结入口，不冒充原作者复现。
2. **最小请求已覆盖当前问题。** counts已公开，患者/文库/池化映射已有，不索要FASTQ或整份RDS。GSE246315条件式询问最终保留/现成flags和QC/矩阵版本；GSE234077请求原barcode+library ID+最终lymphoid cluster/celltype，若键改名要现成映射，再确认2500/10000上限和doublet处理。不存在本计划已知必须另索的临床字段；同一患者内AB–参考程序比较不是新的症状/风险因素关联。样本或文库已知的处理批次不应盲目全部加入小样本模型；若作者提供现成批次字段可保存，但目前没有证据把它列为必须发信索取的阻塞。
3. **已核公开路径尚未找到可替代的原作者最终QC记录；不能证明互联网任何地方都没有。** 原论文/补充、GEO、对应仓库及已有历史审计之外，本轮检查两个作者组织的其他仓库、ZEB2-CD8代码、Zenodo12734792，以及第三方斑块图谱。逐来源的读取层级、已有内容、访问失败与边界见PUBLIC_ALTERNATIVES.csv。父线程已经逐包检查的2PDF+19XLSX、3次提交及GSE2340775-sheet source数据，本轮明确引用其核查而没有重复下载或冒称重新逐页检查。

## 本地实际输入与CEA7计算口径

现有Annotations.csv共69442行，12个GSE246315样本53026行，CEA7 5701行，本轮只读重新计数一致。它已有sample/barcode/annotation_major/annotation_fine；author_metadata_updated_02092023.csv另有sample/conditions，本轮未扩展临床推断。

旧直接核验脚本local_source_audit.py在全部33538基因×6462原GEO列逐条读取正计数，目标列检查同一feature无重复；没有先限HVG、853、19、蛋白编码或剔除MT。16细胞的完整向量与项目npz相等，nFeature与两层metadata一致，记录405–697；unique_positive_symbols也列在核验表。作者create_seurat.R是Read10X与CreateSeuratObject(min.cells=0,min.features=0)。所以“低于700只是项目目标基因截断”没有证据支持。

但作者filter_process.Rmd从Old_analysis历史RDS开始，索引/实际count reference/最终导出阶段仍未闭合；同样的nFeature定义并不证明公开GEO矩阵就是作者当时那个对象版本。当前邮件不写16个数字、不指控作者错误，只用CEA7和公开脚本定位要确认的版本。直接核验本轮复用已保存脚本/回执，不重读原表达矩阵或重算科学结果。来源具体路径和SHA见LOCAL_SOURCES.csv。

## GSE234077公开计数是否足够

官方SOFT列出每文库matrix.mtx.gz（gene expression count data）、features.tsv.gz及barcodes.tsv.gz，作者代码使用Read10X。就后续患者级pseudobulk/固定程序所需输入类型而言，已有未归一化计数层可用，无需索要受限raw sequencing。父线程核得10库83121条barcode；原文65920最终细胞，差额不能自行视为某个确定过滤集合。本轮没有下载大矩阵，所以不宣称所有目标基因或最终CD8配对均已达到门槛。

已知文库PIC42/45/46/48/50/53对应F4–9；PIC49/51对应C3–4；F1–3和C1–2为池化，不拆患者。当前最有用的缺项是最终保留及标签与这些公开count列的连接。原对象、已积分矩阵、降维坐标只是方便复现的可选材料，不是计数程序验证的必要输入。补充聚合数字异常（父线程报告Fem7 cluster0 27763超过该库8422barcodes）不能修猜成逐细胞金标准。

## 新找到的公开替代及不能替代的部分

heiniglab/reproducibility-plaque-atlas提供CELLxGENE链接，README明确counts在adata.raw.X，列入Slysz/GSE234077的颈动脉27245细胞/3文库及股动脉35371/7文库。它是同一批原始来源的第三方重处理集合，不是原论文65920细胞，也不是新的独立队列。可作为今后单独审阅的替代入口；本轮没有下载h5ad核原barcode、标签和覆盖，不能立即替换被冻结入口。该资源的存在意味着不能把“给Feinstein发信”描述为取得任何注释的唯一办法，但仍不能用其证明原作者的最终QC阈值或名单。

Giannarelli新ZEB2-CD8代码提到Giannarelli_carotid.rds与CD8_T2D_ms_version.rds，读取的是作者桌面路径；代码中称published不等于提供对象下载。其README指向GEO及CyTOF归档，已检查页面未找到对应最终QC表的明确替代链接。新CyTOF归档目标访问失败，未将未见内容判为已核无RNA文件。Feinstein另一个PBMCvPLAQUE_Multiome是一PBMC/一plaque的不同项目，不能当10库的最终注释。

## 范围与后续

邮件只请求现有文件或澄清，不请作者新分析。GSE314596字典已获，不发；GSE222318及Fan更新见EXPLORATION_CORRECTIONS.md。原两队列全背景重建仍待审阅，无新DE/富集、无标签/阈值变更、无安装、无SSH、无邮件发送。科学与历史审计文件未覆盖。最终是否发送由用户亲自决定。
''')
put('EXPLORATION_CORRECTIONS.md','''# 现行探索说明更新（另存，旧文件保留）

本文件修正exploratory/HUMAN_CD8_LARGE_ARTERY_EXPLORATORY_01_v1/reports/FEASIBILITY.md中已经被新证据更新的事项，不修改任何冻结分析或原文件。

**GSE222318：细胞总数差异已获得明确的过滤口径解释。** 本轮只读已下载metadata，按GEO规则nFeature_RNA>800且<6000、percent.mt<10筛选，124901条恰保留93397，与GEO摘要总数吻合。此项不再泛称完全无法解释的版本差额；计数吻合仍不等于获得作者最终celltype/subtype或证明每一条最终keep名单身份相同。阶段与Intima-medium/Whole的混杂未被这一计数核对消除。

父线程已核SRA原文件名：14对GEX/TCR原始runs在ENA PRJNA919181可取，示例AZ-AT3 GEX SRR22999299、TCR SRR22999300。因此不再说没有TCR数据；没有现成processed VDJ是另一个问题。本轮未下载/重处理reads，保留“上游已核”层级。[ENA项目](https://www.ebi.ac.uk/ena/browser/view/PRJNA919181)、[GEX示例](https://www.ebi.ac.uk/ena/browser/view/SRR22999299)、[TCR示例](https://www.ebi.ac.uk/ena/browser/view/SRR22999300)。该队列邮件暂缓，若以后需要，仅针对现成细胞类型/亚型注释及processedVDJ。

**Fan 2024：** 上游确认S6已有TCR端barcode/sample/clone；真正待补的是可匹配同一细胞的RNA counts。10月16日已发邮件，继续等待，不重新索要已有TCR键，也不重复发送。本轮未登录邮箱。

**GSE314596：** 作者sampleID→Label字典已获，sample26病因标签修正已进现行临床输入；旧索要字典稿撤回。不将其重新列为这次发信对象。

**GSE234077：** 追加第三方CELLxGENE图谱作为公开替代线索，见PUBLIC_ALTERNATIVES.csv；不与原作者最终保留集混同，不改变现有冻结入口。
''')
put('FINAL_EMAILS_EXECUTOR_DRAFT.md','''# 两封最小英文稿（执行者审阅稿；未发送）

待原统筹者实际回复确认后，由用户亲自审阅决定发送。邮箱沿用已经核实的公开作者地址，未测试投递；GSE246315的GEO联系人Michael.Gildea@nyulangone.org仅为可选联系，不默认抄送或群发。公开联系出处：[Giannarelli实验室](https://med.nyu.edu/research/giannarelli-lab/)、[JCI原文](https://pmc.ncbi.nlm.nih.gov/articles/PMC10544225/)。

## GSE246315

To: chiara.giannarelli@nyulangone.org

Subject: Clarification of final QC and retained cells for GSE246315

Dear Dr. Giannarelli,

I am a medical student at Nanchang University studying CD8 T-cell states in vascular disease. Thank you for making the GSE246315 count matrices, annotations, and analysis code available.

Could you confirm whether the current Annotations.csv contains the final retained cells after all QC and multiplet exclusions? I would also appreciate clarification of which QC and count-matrix version corresponds to these annotations, particularly for CEA7 (GSM8393431), where filter_process.Rmd specifies nFeature_RNA > 700.

If a different final cell list or additional exclusion flags were used, could you share the existing file or point me to a public link? If the current annotations are already the final set, a brief confirmation of the corresponding processing version would be sufficient.

Thank you for your time and help.

Best regards,
Yuzhou Chen
Medical student
First Clinical Medical College, Nanchang University

## GSE234077

To: matthewjfeinstein@northwestern.edu

Subject: Final cell annotations and QC clarification for GSE234077

Dear Dr. Feinstein,

I am a medical student at Nanchang University studying CD8 T-cell states in vascular disease. I have located the public GSE234077 count matrices and your analysis repository and would like to align the cells with the final analysis in your study.

Would you be able to share existing metadata linking the original barcode and library ID to the cells retained in the published analysis, including the final lymphoid cluster IDs and cell-type labels? If the cell identifiers were renamed, an existing mapping back to the GEO barcodes would also be helpful. A public link or a compact metadata table would be sufficient.

Could you also clarify the QC rules used for the final cells? The supplemental Figure S2 and public code indicate an upper gene-count threshold of 2,500, while the main text and GEO description indicate 10,000. I would appreciate knowing which nFeature_RNA cutoff was applied and how doublets or multiplets were identified and excluded, including any existing flags if available.

Thank you for your time and for sharing these data and code.

Best regards,
Yuzhou Chen
Medical student
First Clinical Medical College, Nanchang University
''')
shutil.copy2(Path(__file__),W/'code/author_email_final01.py')
js('evidence/EXECUTOR_SCOPE.json',dict(task='HUMAN-CD8-AUTHOR-EMAIL-FINAL-01',parent_thread='01a13b36-3754-73b6-b882-20222f22e03c',controller_thread='019fae29-d509-7622-93ed-00d8a1163e1c',controller_title='统筹者',controller_host='local',controller_request_sent=True,controller_confirmation='PENDING_ACTUAL_FINAL_RESPONSE',utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),real_models=0,new_GSEA=0,new_expression_reads=0,metadata_counts_only=True,emails_sent=0))
print('EXECUTOR_REVIEW_AND_DRAFTS_WRITTEN; CONTROLLER_REPLY_PENDING')

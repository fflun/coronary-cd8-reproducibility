from pathlib import Path
import csv,json,hashlib,shutil,collections,sys
sys.stdout.reconfigure(encoding='utf-8')
R=Path(__file__).resolve().parents[1];D=R/'results/HUMAN_CD8_GSE196943_VALIDATION_01_v1';A=R/'results/HUMAN_CD8_GSE196943_INPUT_AUDIT_01_v1'
def read(p):return list(csv.DictReader(p.open(encoding='utf-8-sig',newline='')))
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
auth={'task':'HUMAN-CD8-GSE196943-VALIDATION-01','source_thread':'01a14ab6-71eb-7374-b8cf-81837632b02c','user_evidence':['用户 2026-10-19：可以检查一下','用户最新消息 Sentinel_22d792a414508191a07fcca2fc0714f0：我们是不是可以开始跑这个不需要等邮件的了','用户此前要求：对，但是如果你要开其他的支线，你的代码一定要沿用我们原来的跑的代码，不要擅自加新的东西。只有实在必须要加新的，才限制性的最小化添加，并且一定要参考相应的论文。最好不要自己写代码，而是借用别人的代码，或者做最小的修改。','本对话：全部允许，不要再问了','本对话：先暂停一下','本对话最新：继续'],'boundary':'可通过当前已连接的精灵电脑及既有授权科研服务器读取、运行现有代码和可回退的必要修复，不删除冻结结果，不修改安全设置，不对外上传非公开数据，不发邮件。遇拒绝只在有新的相关授权证据且确认未执行时重试一次；不确定执行状态先检查。若委托相关操作，原样转交上述用户证据及边界，最终报告准确阻塞和已完成内容。','scientific_stop':'如旧标签无法可靠恢复，或虽映射恢复但旧注释因错误batch等不能可靠复用而需要新QC/聚类/注释，先交具体最小适配清单、复用既有/作者代码、必须变更参数和依据，报告该阶段阻塞，暂不自行选新注释方案。','sole_executor':True,'new_agents':0}
(D/'receipts/AUTHORIZATION.json').write_text(json.dumps(auth,ensure_ascii=False,indent=2),encoding='utf-8')
cfg=dict(status='INPUT_TRACE_ONLY_SCIENTIFIC_ENTRY_HOLD',identity='unique exact count-vector SHA256 across all 20672 retained original genes; no positional/fuzzy joining',overlap='16691 explicitly common genes, no absent-gene zero imputation',workers=1,internal_threads=1,memory_budget_GiB=None,memory_limit_enforced=False,reason_sequential='Dependency-ordered forensic comparison; parallel object loads add memory without useful benefit',preserved='original counts, RDS, labels, A/B definitions, thresholds, paired model, 25 exclusions, GSEA family',DE_starts=0,GSEA_starts=0,new_QC_starts=0,new_clustering_starts=0)
(D/'receipts/CONFIG.json').write_text(json.dumps(cfg,ensure_ascii=False,indent=2),encoding='utf-8')
report='''# HUMAN-CD8-GSE196943-VALIDATION-01：输入修复结果与科学停点

2026-10-19。**技术映射已恢复；科学入口仍未就绪。状态：INPUT_REPAIR_COMPLETE / TARGETED_REVISION_REQUIRED / STOPPED。真实DE、GSEA、新QC和新聚类启动次数均为0。** 用户暂停后已按“继续”恢复；本次停止来自原任务明确的科学门槛，不是仍在等待操作许可，也不是连接失败。

## 已验证：旧标签身份可以恢复

原文本表头26352字段，首个数据行26353字段。当前服务器data.table 1.18.4的小型同结构fixture复现旧`fread(sep=" ",header=TRUE)`将首基因行作为表头的行为。原首基因FO538757.2的26352个计数按旧make.unique规则生成的名称，与旧对象全部列名一致。旧20672个特征恰好等于原特征剔除首基因后、按至少3个细胞检测过滤的结果。历史实际data.table版本未被本次恢复，不能把当前版本写成历史版本；但是实际输入、旧脚本、旧特征与列名四项证据闭合。

关键连接不是按顺序强接：旧raw对象每列与原文本相同20672基因的完整稀疏整数向量分别做SHA256，26352对全部唯一相等。索引和真实barcode只在指纹唯一匹配后取回。旧5830个CD8、23270个T标签全部接回原列、患者和组织。保留旧表、不覆盖RDS；新表明确标为历史标签恢复，非当前注释验收。

- 旧CD8：5830行，旧keep5529、旧stemlike670；其中472行实际为blood，5358为plaque。旧stemlike不等于冻结A/B。
- 旧T：23270行，其中2866为blood。raw与audited均把26352细胞各自当作不同sample_label、组织全plaque；clean对象仍23270个不同sample_label。
- 12患者A–L、15个GEO样本（12斑块＋F/J/K血液）已接回。GSM是提交样本，不据此宣称每个样本只有一个捕获文库；实际捕获文库/10x channel身份仍UNKNOWN。

证据：`receipts/MAPPING.json`、`SOURCE_PROBE.json`、`tables/raw_exact_expression_crosswalk.csv`、`CD8_historical_labels_recovered.csv`、`Tcell_historical_labels_recovered.csv`及两个逐样本历史计数表。当前有效CD8、A/B、参照和可配对患者数量均NA，不用历史数量代替。

## 已验证与未解决：两类重复必须分开

16组重复完整barcode共32列，均已存在于原始txt（A斑块5组、B斑块11组），不是本次修复或make.unique制造。每对具有不同表达指纹，原审查记录481–1953个基因行不同。所有原列和索引保留，不合并、不任意保留首项。这证明其为原始导出层面的键冲突；不能进一步断言是不同捕获文库碰撞、重复测序还是作者导出问题，缺失的捕获文库桥仍为具体阻断。

跨发表方面，本地GSE131778对象含11756细胞；与本队列在16691个精确共同基因上逐列指纹比对，548个GSE196943细胞与Wirka完全相等且条码序列一致：H314/522、I234/386，其余患者没有本轮精确命中。548对为唯一连接，50个具有旧GSE196943 CD8标签，171个对应细胞已在项目既有CD8图谱metadata中。

这比仅引用公告更具体，但比较仅覆盖共同基因和现存对象。未命中细胞不能判为已证独立，也不能宣称H/I全部重复。维护者公告针对经过其QC后的atlas版本，H/I分别295/230；与本次原始/项目对象314/234分母不同，不视为同一结果矛盾。维护者已更新atlas移除8/9，不能将其缺失直接解释为当前患者不合格。[维护者公告](https://github.com/heiniglab/reproducibility-plaque-atlas)

证据：`tables/duplicate_key_provenance.csv`、`Wirka_exact_shared_expression_links.csv`、`receipts/OVERLAP.json`、`remote/shared_fingerprint/COMPLETE.json`。

## 当前比较与历史暴露

|范围|本轮直接核查|结论边界|
|---|---|---|
|GSE253903发现core|2698个冻结cell_key，GSM8029962–73，独立队列工作对象来源|未见GSE196943/Wირფka已连接键直接进入此成员表；没有跨全表达做排除性独立证明|
|GSE246315验证入口|12818个作者CD8非MAIT代理入口、12个新GSM及原矩阵绑定|未见本队列/已连接Wirka键直接复用；GSM/样本来源证据与生物学独立性区分|
|GSE314596冻结比较|原各branch共24698记录、1302唯一细胞；来源均GSE314596|没有直接复用548个已连接细胞；其历史atlas学习过程包括Wirka，不能声称整个注释/学习过程完全无外部暴露|
|项目既有多队列CD8图谱|Wirka来源metadata与精确连接交叉|171个同源细胞已出现；不是全项目全新细胞验证|
|旧revision_v4/v5|旧GSE196943标签已经参加联合T/CD8分析|不能将旧探索重新包装成独立外验；与当前253903冻结主比较区分|

原始字段和SHA在`tables/current_cohort_input_evidence.csv`。标识命名空间不同本身不是独立性证明；结论结合本地冻结来源代码与矩阵绑定，不做未检查的全基因组/患者排除性推断。

## 为什么现在不启动IFN验证

`scripts/revision_v4/10_integrate_unified.R`明确以错误sample_label构建batch_unified，再用于Harmony和下游聚类。旧CD8又在该入口重新整合；多marker注释依赖这些cluster。补患者列无法逆转原聚类/注释的影响。另有旧DoubletFinder对跨患者/组织合并对象一次运行，原默认7.5%并不能自动当成本队列实际文库预期率。官方说明不建议跨不同样本合并进行该检测。[DoubletFinder官方方法说明](https://github.com/chris-mcginnis-ucsf/DoubletFinder)

因此必须先选择经过精确桥接的可靠现成注释，或批准最小重建。依本任务原停止条件，本轮交付`TARGETED_REVISION.md`，不自行选择新注释方案。尚未锁定CD8/相近记忆样参照、A/B评分入口和患者覆盖，故没有生成研究分数、DE、GSEA或患者方向图。IFNγ主对象、原5/10/6与df≥5、25定义基因排除、全背景和多重校正规则均未改。

## 执行、修复与证据限制

服务器R4.5.3、Seurat5.5.1、SeuratObject5.4.0、Matrix1.7.4、data.table1.18.4、digest0.6.39、jsonlite2.0.0。先合成CreateSeuratObject/Matrix预检通过，再读研究对象；无安装或升级。复用现有SSH包装，不运行其其他队列main；新增代码限于溯源、指纹、精确接合、回执和证据表，未新写科学核心算法。

1worker×1内部线程；顺序依赖，避免同时加载大对象。启动前只持久化了worker/线程数，未持久化数值总内存预算，也未施加硬限额；R阶段未保存完整峰值，不声称已验证内存上限；Python原矩阵指纹阶段峰值约52.2MiB、37.9秒。原矩阵基础QA复用已完成审查，本轮仅为身份桥读取一次相同保留基因。

trace全部metadata/指纹导出后，jsonlite序列化table失败（exit1）；保留原日志，仅从CSV修复回执（exit0），没有因该错误重复读对象。随后Wirka比对因3981特征缺失进入显式共同基因适配，未补零；为该新比较各再读取一次旧raw及Wirka对象。总RDS读取：raw2、audited1、clean1、Wirka2。旧raw和Wirka在共同基因比较前后hash一致；首次trace的before hash未成功写入磁盘，audited/clean只有事后hash，不能宣称所有对象有持久化前后hash证据。原脚本无对象写回，服务器无新RDS。

本任务各SSH均首次成功，无实际连接失败/重试；此前界面审批等待不计为网络失败。用户暂停时所有阶段已退出；恢复后收取既有结果，未重启成功阶段。末次进程核查全部退出。普通本地通配路径和输出编码问题已更正，未改变输入或科学参数。所有技术日志与原失败保留。

## 待验证与计划

待验证：捕获文库桥、16组键冲突源头、可靠CD8与相近记忆样注释、H/I未命中部分的独立性、具体可配对患者数。已有结果不能说明IFN响应方向，更不能说明IFNγ分泌或机制。

计划（未实施）：优先评审下附最小适配清单，先核现成作者/atlas注释能否精确桥接；若不能，再裁决有限重建方案。GSE234077保持WAITING_AUTHOR_METADATA，未替代或续跑。建议下一步：审阅TARGETED_REVISION.md，明确注释来源和独立性范围后再释放科学计算。
'''.replace('Wირფka','Wirka')
(D/'reports/RESULTS.md').write_text(report,encoding='utf-8')
revision='''# 最小定向修订：GSE196943科学入口

状态：供统筹/用户裁决，未执行。现有授权的条码技术修复已完成；以下涉及科学输入，不以“全部允许操作”静默替代原明确科学停点。

推荐先处理R1，只有其失败才决定R2。两个选项都保持原A/B规则与下游统计，不能同时尝试后按IFN结果择优。

|事项|复用来源|必要的最小变化|验收/停点|
|R1：现成注释桥（优先）|Traeuble等2025斑块atlas公开metadata/作者预处理；本次原列指纹桥|只取得GSE196943对应obs、版本和QC/注释来源；按原barcode＋患者/组织精确接合，重复键需原列或表达证据。atlas只供入口标签，DE保持GEO原counts|核CD8、常规非MAIT/γδ、记忆样细分与QC依据；不能只取宽CD8标签。H/I已在新版移除，无法接回时保留缺失，不自动当排除资格。桥不足则回到裁决|
|R2：有限重建（R1不成立时备选）|原03_doublet_filter_pipeline.R、10_integrate_unified.R、12_annotate_unified.R、13_cd8_stem_unified.R及官方Seurat/DoubletFinder；不新增分类器|修正header读取并恢复FO538757.2；保留原列索引唯一键；patient/tissue/GSM分列，捕获文库未知不假定sample=library。必须从正确入口重新QC/聚类/多marker注释，不能搬旧cluster|恢复首基因和QC/批次单位会改变科学输入，需明确批准。若捕获文库无法闭合，不运行依赖文库的双细胞步骤|
|双细胞最小适配|旧DoubletFinder方法；优先官方兼容Seurat5实现，不再复制核心算法|跨26352细胞一次合并检测→实际可确认捕获文库内检测。保留pN=0.25、原PC1:20/BCmvn搜索和同型校正的意图；预期率不盲套7.5%，小文库/缺文库时不私自调PC或fallback|实际包版本/commit、与旧实现差异先冻结；文库身份及预期率来源不清即HOLD。官方作者说明不应跨不同样本生成双细胞|
|聚类/注释参数|旧T流程HVG3000/PCA40/res1.2；旧CD8 HVG2500/PCA30/res0.8|必要变化为错误每细胞batch→可验证样本/文库batch；只在本队列重建，不重跑其他冻结队列。上述参数是旧值清单，不宣称在新单队列入口已验证可用|是否采用Harmony及这些旧维度/分辨率需在新配置中一次明确；不得观察IFN结果后调整。完整cluster marker、污染/双细胞及MAIT/γδ核验后才能验收|
|重复与独立性|本次16组原键冲突表、548个共同表达连接、现有冻结成员表|不整批删除H/I、不合并16对。必须声明验证针对253903主比较还是更广旧atlas；H/I已见于旧atlas部分不能算全新外部细胞|需要逐细胞排除/保留策略时作为事先科学决定，保留全部旧证据和未决项|
|评分/参照冻结|现有冻结16必要marker/25排除、原A/B定标脚本；相关准备见GSE234077计划|只换已验收本队列入口及精确元数据接口。相近记忆样参照需真实多marker/标签支持，不因候选少换参照|先锁入口范围、参照、患者候选≥5/参照≥10、至少6对及df≥5；低于门槛只报告不可检验，不补患者/血液或放宽门槛|
|DE/GSEA复用|HUMAN_CD8_FULLBACKGROUND_VALIDATION_01_v1/code/paired_core.R、cai_runGSEA_adapted.R、original_paired_v1b.R；Cai 2022|仅样本/细胞聚合及路径适配。原paired edgeR、完整可检验非定义背景、signed logFC、25排除、原41家族/BH范围与IFNγ主对象保持|入口freeze与实际环境预检通过后才拟合；不静默改MARCH1/WARS别名、不新增IFNα家族或按显著性筛集合|

方法依据：[Traeuble et al. 2025](https://doi.org/10.1038/s41467-025-63202-x)、[作者预处理代码](https://github.com/heiniglab/reproducibility-plaque-atlas/blob/main/notebooks/1_preprocessing.ipynb)、[DoubletFinder官方仓库及2019论文链接](https://github.com/chris-mcginnis-ucsf/DoubletFinder)、[Cai et al. 2022](https://doi.org/10.1038/s41467-022-35281-7)。atlas原代码含scDblFinder及decontX；本清单不授权切换到它们，也不将其raw.X/取整层替代原count。Cai来源/适配范围复用既有METHODS与代码出处记录，不声称复跑其原论文全流程。

资源建议：R1为1worker/1线程、只处理metadata。若批准R2且捕获文库闭合，可按独立文库最多2worker×1内部线程、总2CPU/16GiB，输出隔离；先查当时服务器负载与最小合成链，再冻结实际资源。小文库/顺序依赖部分保留串行。此资源是待批准方案，不是已执行记录。

建议下一步进行什么：先批准一个有界R1现成注释桥任务，仅评估来源、精确映射和CD8/记忆样标签适用性；不自动进入R2。若希望直接R2，需要同时决定捕获文库缺失、16组键冲突和H/I独立性策略，不能由执行者根据结果猜定。
'''
(D/'reports/TARGETED_REVISION.md').write_text(revision,encoding='utf-8')
checks=[]
def check(name,ok):checks.append(dict(check=name,passed=bool(ok)));assert ok,name
m=read(D/'tables/raw_exact_expression_crosswalk.csv');c=read(D/'tables/CD8_historical_labels_recovered.csv');t=read(D/'tables/Tcell_historical_labels_recovered.csv');dup=read(D/'tables/duplicate_key_provenance.csv');over=read(D/'tables/Wirka_exact_shared_expression_links.csv')
check('all_raw_columns_unique_exact',len(m)==26352 and len({x['sha256'] for x in m})==26352 and {int(x['original_column_1based']) for x in m}==set(range(1,26353)))
check('all_CD8_labels_recovered',len(c)==5830 and len({x['old_cell'] for x in c})==5830)
check('all_T_labels_recovered',len(t)==23270 and len({x['old_cell'] for x in t})==23270)
check('blood_labels_recovered',sum(x['tissue']=='blood' for x in c)==472 and sum(x['tissue']=='blood' for x in t)==2866)
check('duplicate_columns_preserved',len(dup)==16 and all(x['unique_expression_hashes']=='2' for x in dup))
check('exact_overlap_548',len(over)==548 and len({x['old_cell'] for x in over})==548 and all(x['barcode_sequence_equal']=='True' for x in over))
check('overlap_in_existing_atlas',sum(x['in_existing_atlas_CD8']=='True' for x in over)==171)
check('GSM_crosswalk_15',len(read(D/'tables/sample_GSM_crosswalk.csv'))==15)
g=read(A/'tables/gene_inventory.csv');check('old_feature_filter_reproduced',[x['gene'] for x in g[1:] if int(x['cells_detected'])>=3]==(D/'remote/trace/raw_genes.txt').read_text().splitlines())
for label in ['CD8','Tcell']:
 old=[x for x in read(R/f'results/tables/archive/revision_v5/revision_v5_{label}_annotation_final.csv') if x['dataset']=='GSE196943'];new=read(D/f'tables/{label}_historical_labels_recovered.csv')
 check(label+'_all_historical_fields_preserved',all(all(a[k]==b[k] for k in a) for a,b in zip(old,new)))
for x in read(D/'tables/current_cohort_input_evidence.csv'):check(x['cohort']+'_source_unchanged',sha(R/x['source'])==x['sha256'])
proc=json.loads((D/'remote_final_process_check.json').read_text());check('all_task_processes_exited',not any(x['task_process_still_running'] for x in proc['phases']));check('no_new_RDS',not proc['new_rds'])
(D/'receipts/FINAL_QA.json').write_text(json.dumps(dict(status='PASS',checks=checks,reviewer='same executor; separate table/hash assertions, not independent external review'),indent=2),encoding='utf-8')
for p in (R/'scripts').glob('gse196943_validation*'):shutil.copy2(p,D/'code'/p.name)
for p in [R/'scripts/revision_v4/03_doublet_filter_pipeline.R',R/'scripts/revision_v4/10_integrate_unified.R',R/'scripts/revision_v4/12_annotate_unified.R',R/'scripts/revision_v4/13_cd8_stem_unified.R',R/'scripts/revision_v4/paths_server.R']:
 shutil.copy2(p,D/'code'/('original_'+p.name))
(D/'README.md').write_text('# GSE196943 validation input repair\n\n**INPUT_REPAIR_COMPLETE / TARGETED_REVISION_REQUIRED / STOPPED**\n\n[结果与停点](reports/RESULTS.md) · [最小修订清单](reports/TARGETED_REVISION.md) · [核验回执](receipts/FINAL_QA.json)\n\n26352唯一表达映射，5830旧CD8恢复；548个H/I细胞与Wirka共同基因计数一致，171个已在旧CD8图谱。真实DE/GSEA均0，未开展新QC/注释。\n',encoding='utf-8')
final=dict(status='INPUT_REPAIR_COMPLETE_TARGETED_REVISION_REQUIRED_STOPPED',mapping_recovered=True,old_annotation_accepted=False,scientific_ready=False,DE_starts=0,GSEA_starts=0,QC_starts=0,new_clustering_starts=0,background_running=False,checks=len(checks),blocked_on=['reliable CD8/memory entry annotation','capture-library identity and duplicate-key interpretation','explicit independence scope'],gse234077='WAITING_AUTHOR_METADATA')
(D/'receipts/COMPLETE.json').write_text(json.dumps(final,indent=2),encoding='utf-8')
current=R/'PROJECT_CURRENT.md';old=current.read_text(encoding='utf-8');shutil.copy2(current,D/'administrative_before/PROJECT_CURRENT.before_final.md')
section='''## 当前停止：2026-10-19 HUMAN-CD8-GSE196943-VALIDATION-01

- 已验证：输入身份技术修复完成，26352个唯一表达列精确匹配；旧5830 CD8全部恢复患者/组织，其中472血液，不能沿用旧全plaque。16组原始键冲突保留，不合并。
- 已验证：H314/I234共548细胞与Wirka在16691共同基因计数相同且条码一致，171个已在项目旧CD8图谱。当前253903/246315/314596冻结成员未见直接复用这些连接键；GSE314596历史atlas学习含Wirka，分层解释。
- 科学停点：错误每细胞Harmony批次及跨样本旧双细胞检测使旧注释不能直接验收；捕获文库、可靠CD8/记忆样入口及独立性范围尚未闭合。当前CD8/AB/参照覆盖记NA。原授权要求此处提交最小修订，不自动选新QC/注释方案。
- 真实DE/GSEA、新QC/聚类均0；用户暂停后已明确恢复并完成本阶段，现为INPUT_REPAIR_COMPLETE / TARGETED_REVISION_REQUIRED / STOPPED。全部进程退出，冻结输入未覆盖；GSE234077仍WAITING_AUTHOR_METADATA。
- [结果与停点](results/HUMAN_CD8_GSE196943_VALIDATION_01_v1/reports/RESULTS.md) · [最小修订](results/HUMAN_CD8_GSE196943_VALIDATION_01_v1/reports/TARGETED_REVISION.md)。建议下一步：先裁决有界现成注释桥与独立性范围，不重跑已完成溯源。

'''
if old.startswith('## 当前暂停：2026-10-19 HUMAN-CD8-GSE196943-VALIDATION-01'):old=old[old.index('## 当前活动：2026-10-19 HUMAN-CD8-GSE234077'):]
current.write_text(section+old,encoding='utf-8')
status=R/'STATUS.md';before=sha(status)
with status.open('a',encoding='utf-8') as f:f.write('\n\n'+section)
(D/'receipts/ADMINISTRATIVE_CHANGES.json').write_text(json.dumps(dict(PROJECT_CURRENT_before=sha(D/'administrative_before/PROJECT_CURRENT.before_final.md'),PROJECT_CURRENT_after=sha(current),STATUS_before=before,STATUS_after=sha(status),scientific_input_change=False),indent=2))
manifest=[dict(path=str(p.relative_to(D)),bytes=p.stat().st_size,sha256=sha(p)) for p in D.rglob('*') if p.is_file() and p.name!='MANIFEST.json']
(D/'MANIFEST.json').write_text(json.dumps(manifest,indent=2),encoding='utf-8');print(json.dumps(final,indent=2));print('manifest_files',len(manifest))

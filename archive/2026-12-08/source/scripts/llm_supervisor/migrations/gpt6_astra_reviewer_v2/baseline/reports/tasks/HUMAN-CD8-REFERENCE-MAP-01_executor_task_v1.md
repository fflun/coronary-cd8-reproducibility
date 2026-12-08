# HUMAN-CD8-REFERENCE-MAP-01 — 常规人体参考映射与工作状态解释

2026-09-11；Controller授权执行版。用户经协调窗口明确批准34名称核查、作者输出对齐和常规映射到实际图表交付；不是仅设计。原唯一执行者`01a03e7a-e3f0-74a3-8091-640df910f5b5`，Controller`019fae29-d509-7622-93ed-00d8a1163e1c`。此前STATE-REFERENCE任务保持收口，不覆盖其报告/冻结记录。

## 1. 唯一科学问题及交付上限

完整16,323个人体冠脉CD8细胞，在指定人体CD8 TIL参考和作者固定算法下被描述为哪些参考状态？这些分类与原11群、已知来源单位、127候选/473支持名单及现有RNA证据有何一致、竞争或冲突？

必须完成实际映射、逐细胞结果、图表和中文解释，或交具有证据的具体阻断。成功不要求出现TPEX，不要求各来源比例一致，也不要求先通过额外高置信校准。

允许输出`reference-TPEX-like working label / 参考TPEX样工作注释`等独立辅助列；它是参考依赖分类，不替代旧注释，不是confirmed Tpex、独立身份认证或新候选名单。127/473不能作为训练标签、参数优化目标或模型选择依据。

## 2. 不变边界与本次新增权限

- Human16,323、11冻结群、127候选、473支持、原annotation/阈值/旧分析全部不变。Mouse/C1继续关闭/暂停。
- 本次**明确允许**为实际映射取得完整query RNA，按先查缓存、必要时只读canonical RDS一次的方式；以前“不再读项目RDS”的旧任务边界仅在本次指定输入范围被新授权取代。不是重建或重开Human atlas。
- 允许作者projection中的query→reference STACAS对齐及向既有参考PCA/UMAP的变换，只在新对象/新run内；不重算原Human PCA/Harmony/聚类，不重建reference，不新跑DE/程序评分/新蛋白效应。
- 不开展疾病比较、pseudobulk、Mouse、人鼠、拟时序、通信或新参考/队列搜索。Xue不启用。
- 移出完成条件：precision≥0.80、每类≥2 heldout sources、额外校准/训练/重建reference、功能实验/独立确证。这些未执行、未满足时不阻断普通描述性交付；不得宣称已校准。

## 3. 输入与隔离路径

项目根`C:/Users/CYZ20/Documents/单细胞测序`；远端项目`/home/data/t130627/coronary_Tcell/atlas`。

### 3.1 固定对象

Query唯一canonical：`/home/data/t130627/coronary_Tcell/atlas/objects/atlas_CD8_only_provisional_v1.rds`，212,601,105 bytes，MD5 `43e1d7f3fd37b75de44a2062cea99570`，SHA-256 `52cf5371482f82c5d12d9af7dd782252395f3ef00e100611893b40808a134634`。RNA counts/data 13,777×16,323，原HVG3,000仅是注释；不能用HVG或93gene矩阵替代完整输入。

Reference固定：`data/references/HUMAN_CD8_STATE_REFERENCE_01_v1/R1/CD8T_human_ref_v1.rds`（两端同相对路径），257,797,783 bytes，MD5 `524d9a554241f18ad3bb976c88c6a179`，SHA-256 `03516ffdb30b6a217cae28e7988be433169731b2e1169f610bbe12b8384aee99`。本体10,045细胞、7个functional.cluster标签、800 reference integrated features；复用缓存，不重新下载/换版本。

新run本地`results/HUMAN_CD8_REFERENCE_MAP_01_v1/run01/`，远端同相对路径。`sources/`、`preflight/`、`input/`、`mapping/`、`tables/`、`figures/`、`logs/`隔离；源对象只读，不入Git。脚本在`scripts/atlas/HUMAN_CD8_REFERENCE_MAP_01*`。任务私有依赖库如必要放远端新run的`environment/R-library/`，不覆盖共享库/系统设置。

### 3.2 必须复用的已验收记录

- AGENTS、最新STATUS、该任务input_freeze；`reports/HUMAN-CD8-STATE-REFERENCE-01_controller_acceptance_v1.md`及acceptance freeze。
- `results/HUMAN_CD8_STATE_REFERENCE_01_v1/run01/`的131项output manifest、实际body receipt/feature/metadata/模型结构、v2 coverage、source/overlap/blindspots、44行v2逐群表和11群解释。
- `results/HUMAN_TPEX_CLUSTER_REVIEW_01_v1/run01/resume01/`内descriptive_anchor、expected_barcodes_clusters、source/unit/program表；`m1_ir1/`内legacy_membership_crosswalk、已验收canonical summaries/8pairs，以及`interface_revision02/staging/remote/I1/bundle/`的完整feature/HVG/commands/catalog和canonical_cell_values.csv.gz。
- `C:/Users/CYZ20/Documents/Codex/2026-09-10/realtime-voice-chat-2/outputs/人体映射_作者输出对齐_v1.md`；这是用户已讨论依据，本任务落实其输出约定，不把该文当已运行结果。
- 作者代码pin：`carmonalab/ProjecTILs@1159e1778820180fd0233bbfc0d7f296e35bd25f`，DESCRIPTION3.7.0；本地main.R/rotations.R/source manifest已在`reports/sources/HUMAN-TPEX-METHOD-COMPARISON-01_v1/`。必要完整同commit代码允许从官方GitHub取得；不执行远程未审查脚本或切换最新commit。

## 4. M0：预测前的名称、环境、输入和输出接口冻结

M0不看实际query预测；各支独立完成后锁`implementation_and_input_lock.json`再一次正式mapping，不停在M0只回计划。

### M0a. 34个exact缺项逐一核实

固定列表来自已验收reference800与project13,777之差：

`ARMH1 BEX3 BMERB1 CARS1 CCL3L1 CEMIP2 CRYBG1 CXCL13 GNG4 GPR15 GPR25 H1-10 H1-2 H1-3 H1-4 H2AC11 H2AC6 H2AJ H2AZ1 H4C3 H4C6 IL2 KIR2DL3 KIR3DL1 KLRC3 MIDEAS PPP1R2C RIPOR2 RYR2 TENT5C WARS1 WHRN ZBED2 ZNF80`。

仅读官方HGNC approved/previous/alias记录、Ensembl稳定ID/可得上游feature版本与过滤记录。可批量取固定官方HGNC数据库快照并保存版本/URL/hash；不是新生物数据集搜索。逐项记录reference symbol、官方ID、可接受旧symbol、project精确命中、名称链、来源证据、重复/一对多、处理与未知原因。

仅在官方唯一同一基因关系、源行唯一、目标行不冲突时对**新query副本**改名；不改表达值/合并行/按最高表达挑别名，不把同族相似当同基因。已存在目标名、多个源行/一对多、证据冲突则保持原名并标UNRESOLVED/NOT_ADAPTED，不猜测。不由project无此gene推断最初未测或过滤原因：上游记录不可得保持UNKNOWN，不扩读祖先RDS。

预测前保存不可变`gene_name_adaptation_lock.csv/json`和适配后完整feature名单/hash、unique/row-total/counts/data不变检查。没有证据找回的项允许保留缺失；不要求34/34恢复，不新设比例门槛。

采用作者实际missing-feature规则：`utils.R projection.helper`以共有reference VariableFeatures作为genes4integration；<0.5触发作者错误、<0.8作者警告；`rotations.R apply.pca.obj.2`在共同特征上使用既有center/scale/rotation，不把未测特征补成观测零。这是作者已存在操作，不是本项目下调gate；保留真实共有名单/分母及缺项影响。仅实际接口不支持、特征歧义实质改变矩阵或硬hash冲突阻断。

### M0b. 固定作者实现与小型接口验证

先查实际R/Seurat/SeuratObject/ProjecTILs/STACAS/BiocNeighbors/umap/uwot等版本、包来源/commit与函数hash。固定指定ProjecTILs pin；若共享已装不同版本，使用任务私有库同pin，不覆盖共享环境。缺依赖仅允许可靠官方CRAN/Bioconductor/作者来源任务私有安装，`upgrade=never`、固定实际解析版本，预测前锁定；不升级系统R/系统库，不变更服务器配置。需系统权限或无法闭合版本则具体RETURN，不能用自写分类器替代。

只增加只读透明输出hook：捕获作者同一调用的`comb.nn`、类别顺序、`nn.toref`及`nn.self`必要索引/距离；不另跑近邻替代、不改变核心算式/随机数消耗/标签/confidence。建议trace或仅副本函数插入导出，不修改安装包源文件；保留官方原函数与适配函数文本/hash/diff。

固定小型合成坐标/标签输入，使用相同seed，比较未改作者函数与导出适配函数：author label、conf、NA模式相同，支持矩阵列总和约1，top1/conf和原NA规则一致；覆盖一般输入、平票、低支持与小query。小query若作者自身不支持，记录原/适配相同错误，不为本任务16,323细胞悄悄改核心。不得以toy成功冒充真实映射成功。导出/CSV长字段、空值和异常退出封存也先用小表验证，避免沿用已知131072字段上限问题。

### M0c. 全query输入与参数

先查已关联缓存是否有**完整**16,323-cell/13,777-feature counts/data且hash/出处可信。当前93gene长表不是完整query；没有符合缓存则允许在远端只读上述canonical RDS一次。读前核hash/版本路径/已有同run进程；reader能封存必要完整输入或投影checkpoint以便后续从小输出续行，不反复读原对象。Reference本次也按正常mapping需要读一次复用内存；旧任务body审计不重跑。

核barcode全集/顺序、11群、127/473互斥与原NA语义；以新query副本运行，不把原functional.cluster等列覆盖回source。保持完整RNA assay和全部细胞，`filter.cells=FALSE`（已是冻结CD8，不再scGate筛人）；human↔human，不执行跨物种转换。源RNA已归一化，明确`skip.normalize=TRUE`并验证data实际存在/维度/finite；不得从93gene重构或从data做log-of-log。若data不合格则RETURN具体冲突，不擅自重归一化。

**共同query固定为全部16,323的一个对象**，按canonical barcode顺序锁定；不按cohort/unit/list拆批以提速。邻居平滑依赖共同输入范围，拆批不视为等价。

正式参数冻结：`make.projection(ref=固定对象, query.assay="RNA", filter.cells=FALSE, direct.projection=FALSE, STACAS.anchor.coverage=0.7, STACAS.correction.scale=100, STACAS.k.anchor=5, STACAS.k.weight="max", skip.normalize=TRUE, fast.umap.predict=FALSE, ncores=1)`；其内部alpha0.5/remove.thr0保持作者默认。实际PCA维数从固定ref misc umap_object$data解析，已审计为50；调用时固定/记录50，不能换10/20/30追结果。

`cellstate.predict(reduction="pca", ndim=50, k=5, min.confidence=0.2, nn.decay=0.1, labels.col="functional.cluster")`；随机seed固定`20260911`，正式projection与classification各自调用前置同seed并记录RNG/Annoy实现。不得为了TPEX比例换seed/参数/参考。

作者内置STACAS失败→direct projection fallback可以发生，须捕获真实错误和使用分支；不能把fallback写成对齐成功或偷偷重新尝试参数。若仅UMAP渲染接口失败但PCA/分类checkpoint有效，保留数值并做明确接口修复；不得改算法换fast模式来掩饰失败。反复错误按项目整链复核规范，只修同范围工程问题，方法变化交Controller。

## 5. M1：一次正式映射与透明逐细胞输出

锁定M0输入/实现之后运行完整query。必须保留作者`functional.cluster`/`.conf`原值，包括NA，导出为`author_label`/`author_confidence`。新增辅助列与旧annotation分开：

- 原barcode、原11群、原annotation/state、cohort、可识别working-unit/已验证donor字段、127/473/neither角色；未知不补造。
- 原7类按作者factor level顺序的`comb.nn`支持、raw_top1/top1_support、top2/top2_support、margin、top_tie和tie_labels。第二名等来自同一矩阵，非新总分；平票按作者which.max取首项但显式标记。浮点等同仅技术容差（≤1e-12）描述，不新建分类阈值。
- 作者实际min.confidence=0.2为操作参数而非生物概率；原NA两列均NA，与raw支持分开。所有已测低值、NA、未评价严格区分。
- 同一reference近邻距离可报告min/mean/median、邻居标签/索引及query共同输入范围；仅描述。`OOD_status=NOT_CALIBRATED`，无自创距离/margin高低硬gate，不给“清楚/难分/域外”三分可靠性承诺。
- 必须保持16,323输出行、zero-loss/gain、原barcode可逆对应（作者Q_前缀操作核验）；无candidate/supporting成员变化。

## 6. M2：汇总、固定证据解释和图件

按原11群、cohort、可识别working-unit及旧127/473/neither分别汇总标签n/比例、NA、ties、confidence/margin/距离分布。分母必须同时给全部输入与可分配者；不从分母隐藏NA。Unknown unit可按dataset×unknown汇总但不称独立样本，不按未知unit做一致性推断。允许来源间不一致，不能以pooled cells替代biological replication。

表达解释优先复用已验收11群/44条证据和现有逐细胞93gene侧表/已有12程序，**不取新marker、不重算程序或DE**。为展示分类对应的表达支持，预设20 canonical marker：`TCF7 LEF1 CCR7 SELL IL7R GZMK PDCD1 TOX TIGIT HAVCR2 LAG3 CTLA4 GZMB GNLY PRF1 FOS JUN HLA-DRA MKI67 ISG15`；只允许从现成canonical原值侧表按新label/原群描述检测分母与data均值/中位数，不从新project RDS追加提取或用AND选新人。已存在程序值可同样作描述，不是新增独立验证。缺feature/模态或无法精确连接保持NOT_EVALUATED/NA，CXCL13/TRAV1-2不能由参考补为已测。

逐群解释保留ordinary naive/Tcm、memory、activation及cycling/IFN竞争。若获得author CD8.TPEX，可称“参考TPEX样工作分类”，同时写其与原状态一致/冲突/无法评价；不把整原cluster统一升级Tpex，不替代127 operational candidate，不称外部独立复现。参考缺activated-memory/cycling/ISG、TIL→冠脉域差异、scGate/分选先验、来源独立性UNKNOWN随报告保留；这些不是让执行者无限扩大验证的要求。

最小图件（静态科研图PNG+PDF/SVG；新run内，不强制新网页/Word）：

1. 既有reference空间上的全query投影：分别按author label、原11群/来源展示；坐标为作者投影，不新UMAP，不把混合程度叫批次完全消除。
2. 原11群×author label计数/行比例热图，NA列保留，图注分母。
3. cohort/working-unit标签分布及confidence/margin/NA/tie描述（可分panel，名称过密用分页，不缩到不可读）；不是疾病比较。
4. 127/473/neither的标签去向图，三个互斥分母注明；不把reference TPEX作为新candidate。
5. 20预设marker现成值的标签/原群DotPlot或清晰热图，标明RNA尺度/检测，不能充当独立身份验证。

只用能解释结果的图，不新增火山图、轨迹或大量QC图。7类颜色沿reference palette/明确固定色表，旧11群颜色不混淆；NA灰色。核图上n/轴/图例/字号/截断、打印尺寸与来源/版本/描述性统计单位。参照Data可视化/验证技能，具体科研静态交付优先于默认Data app样式。

## 7. 必须交付

- input pre/post、source/implementation manifest、session/依赖lock、taskbook与参数hash；名称34项审计、适配lock、前后全feature/counts/data不变证明、共同query barcode lock。
- toy接口等价表、官方函数与导出hook diff/hash；实际projection分支/参数/PID/start/exit/peak资源/日志、独立checkpoint和失败记录。
- `cell_reference_predictions.csv`16,323行；同次类支持/邻居侧表（可压缩）；`cluster_label_summary.csv`、`cohort_unit_label_summary.csv`、`legacy_membership_mapping.csv`、`prediction_diagnostics.csv`；`expression_support_descriptive.csv`、`competing_interpretation_by_cluster.csv`。
- 上述图件及figure data/legend/视觉QA；中文结果报告、executor evidence、完整semantic/output manifest（required_artifact逐个映射，不靠文件存在判成功）、QC、最终phase状态和真实退出回执。
- 新mapping checkpoint如RDS只存新run且排除Git；不为封包反复载入原RDS，不无意义复制多个对象。可以只封核心坐标/支持/labels加必要可复现输入，清楚说明checkpoint用途。

## 8. 验收与停止

`EXECUTION COMPLETE / AWAITING CONTROLLER REVIEW`：实际映射已完成，16,323边界和原127/473/11闭合，名称/参数在预测前冻结，作者输出等价/NA/平票可追踪，图表和解释完整，input/output/exit闭合。即便TPEX为0、大量NA、reference类别局限或来源差异也可合法交付。

`PARTIAL / MAPPING OR DELIVERY BLOCKED`：明确已完成checkpoint和未完成输出，原因如真实接口/依赖/资源/运输限制；有效结果不重跑、不把未执行作阴性。

`RETURN / INPUT OR IMPLEMENTATION CONFLICT`：源hash/细胞集合/表达完整性冲突，适配实质改变矩阵，作者标签/conf/NA不等价，或未经许可改变核心方法。保留证据后Controller裁决，不能降低门槛/重新选candidate求PASS。

所有只影响封包/接口的常规错误可在本范围内修复并验证，不必反复问用户启动；同一任务连续错误须先形成要求→实现→证据→缺口→影响→最小修订记录，保留失败，必要时回Controller确认局部范围。新的科学标准/数据来源/算法变更不在此修复权限内。

## 9. 资源与运输

计划总CPU≤4、进程树内存≤16GiB；正式mapping一个R进程、完整query不拆、`ncores=1`，BLAS/OMP默认1以保可复现；虽然服务器可并行，不能为速度改变query邻居范围。名称官方证据/本地metadata核查可与环境预检各1worker并行，映射后表格/图件最多2worker×内部1，reader/封包串行，所有输出隔离。不得多进程重复载入完整query/reference。监控实际峰值和剩余内存，阈值触发保存错误/退出；未强制限额不得声称已强制。当前预算不是共享48CPU/200G上限的满额使用。

采用`reports/PROJECT-SSH-DELIVERY-RECOVERY-PROTOCOL-v1.md`：唯一执行者、单SSH、3次/900秒周期、ConnectTimeout12/ConnectionAttempts1、单次180秒、60/180秒退避，成功同session核状态/收件，长任务脱离连接受控运行。断线不启动第二份mapping、不刷新重试预算。Controller不并发SSH。现成完整产物后只恢复收件/封包；真实程序exit与SSHexit分开。

执行者先回实际M0/run启动及实现路径/receipt，再继续到正式图表交付或具体阻断；不能以“任务书已接收”“启动成功”结束本轮。执行者不改STATUS；Controller最终验收更新并停止。本任务收口后无下一阶段自动许可。

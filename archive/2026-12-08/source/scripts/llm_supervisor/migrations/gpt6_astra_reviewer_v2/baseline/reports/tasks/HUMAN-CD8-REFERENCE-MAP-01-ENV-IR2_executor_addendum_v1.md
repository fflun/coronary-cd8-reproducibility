# HUMAN-CD8-REFERENCE-MAP-01-ENV-IR2 — 用户提供同版本依赖、环境预检与原映射续行

2026-09-11；Controller正式授权。仅原执行者 `01a03e7a-e3f0-74a3-8091-640df910f5b5` 执行。用户提供三个缺失包并要求从中断点恢复；不重新询问科学方向，不新开分析任务。

## 1. 授权来源与完整链复核

原任务书 `reports/tasks/HUMAN-CD8-REFERENCE-MAP-01_executor_task_v1.md`（SHA256 `0c26c125c1fd9e208b6a49abc8ef784d83c5392f2a65688d11c484c80d278cf1`）的科学问题、输入、方法、参数、seed、图表和解释边界全部继承。ENV-IR1和原失败不得覆盖。本附录只替代其已关闭的运输/环境恢复许可，不将失败伪装为成功。

|要求|已有实现与证据|缺口/影响|本轮最小行动|
|---|---|---|---|
|真实映射交付|原160项冻结及正式taskbook；源对象此前hash一致|目前没有映射结果|只续行未完成部分|
|同版本依赖|ENV-IR1保留四个校验合格缓存；三个包原连接中断/指定镜像404|不是文件体积过大或科学失败|使用用户Downloads实物，不再下载这三个|
|输入版本|Controller新检查158项原输入未变；AGENTS/STATUS两项行政更新有出处|不能用旧行政hash假报漂移，也不能豁免其他文件|本附录freeze绑定当前行政状态，旧freeze保留|
|环境先行|旧R PID2180576在环境阶段exit1；未readRDS、未toy或mapping|依赖链曾未闭合就进入逐包安装|先锁依赖DAG、离线补缺、实际加载和合成预检|
|输出接口有效|原toy比较官方函数和只读hook|一般输入若双方同样报错不能证明入口可用|一般/平票/低支持案例必须真实成功；仅作者不支持的小query可同错记录|
|续行/交付|旧worker和ENV-IR1均已停止|不能重复启动或覆盖原pipeline_error|独立env_ir2日志，环境通过后按原任务交实际结果|

## 2. 新实物与保全

Controller校验记录：`results/tables/HUMAN-CD8-REFERENCE-MAP-01-ENV-IR2_local_artifact_review_v1.json`，SHA256 `6be4045d694795b82c3f449ff1c5420d9b015265992a7f53885d97e6618c9cf7`。已核原ENV-IR1官方PACKAGES MD5、完整tar DESCRIPTION、Package/Version；不是仅凭文件名接受。

|只读Downloads原件|版本|bytes|SHA256|
|---|---|---:|---|
|`C:/Users/CYZ20/Downloads/SparseArray_1.10.10.tar.gz`|1.10.10|479284|`7c516c3e2f9dab11c10c6e75caf2254463c5792b711035ca3cf8475e946b81a5`|
|`C:/Users/CYZ20/Downloads/DelayedArray_0.36.1.tar.gz`|0.36.1|815062|`3ac71b2914c233c9fb57f5f1c94f59d8e40dd339ba1777d6740015c01d6519ee`|
|`C:/Users/CYZ20/Downloads/Biobase_2.70.0.tar.gz`|2.70.0|1978690|`530a7435640e86c34db16bcc4c8a38b5046ac79512a86e7b97f66a9d57813cbc`|

原件不得移动、删除或覆盖。暂存到两端 `results/HUMAN_CD8_REFERENCE_MAP_01_v1/run01/env_ir2/`，运输前后hash一致；复用ENV-IR1四个有效源包（colorspace2.1-3、R.utils2.13.0、SummarizedExperiment1.40.0、SingleCellExperiment1.32.0）和原已锁UCell/scGate/STACAS/ProjecTILs源。旧dependency_backup01不合格R.utils不得使用。

旧原160输入逐项保留原hash；只允许AGENTS用户环境规则追加、STATUS Controller验收/本次授权追加这两个已声明行政变化。ENV-IR2 freeze记录当前hash，不重写旧160清单。其他漂移RETURN。补充包、源缓存、原实现、名称锁、新实现及差异都在预测前锁定。

## 3. 环境恢复：先闭合，后启动科学部分

私有库固定 `/home/data/t130627/coronary_Tcell/atlas/results/HUMAN_CD8_REFERENCE_MAP_01_v1/run01/environment/R-library/`。不更改共享R/Seurat/Matrix/系统库、服务器或用户系统环境。

1. 本地基于缓存DESCRIPTION和既有环境清单列实际Depends/Imports/LinkingTo依赖DAG；不安装Suggests。不盲目重装已有效的包，不自动升级版本。
2. 唯一SSH会话核旧worker已退出、无同任务重复进程、实际installed.packages/requireNamespace与缓存DAG。已安装同版本且可用者跳过，按DAG离线补确实缺失的包，`repos=NULL`/明确tar，不触发隐含在线安装。旧安装锁如确需处理，先证明无活跃installer且路径严格在私有库，记录并保留至隔离目录，不删除证据。
3. 如发现新的未缓存必需依赖、版本冲突或系统权限要求，停止并给精确Package/version/依赖边/错误，不临时扩大来源。三个用户包不再下载。
4. 单独记录每包实际版本、libPath、source hash、install exit、sessionInfo。关键ProjecTILs/STACAS/UCell/scGate/umap/uwot/BiocNeighbors等实际加载通过，不以配置已写好代替。
5. 用不读取任何真实query/reference RDS的合成输入验证实际入口、数据接口和必要projection/classification链。正式科学参数不改变；toy的规模只为接口验证。原一般、tie、low-support hook等价案例必须真实成功、RNG/label/conf/NA一致，支持矩阵语义正确；不能以双方报相同错误作为这些案例PASS。仅原作者本就不支持的小query可作为同错兼容性记录。CSV长字段/NA/失败封存检查复用或补未通过项。
6. 保存可复用 `environment_preflight_pass` 与实现diff/hash后才允许源对象读取。适配只修安装前缀、namespace/字段接口、只读导出和日志，不能修改作者核心算法；需要变更科学方法时RETURN。

## 4. 环境通过后直接续行原唯一映射

允许原授权的一次canonical query和reference读取；仍保持共同16323 query、13777完整RNA、原counts/data、11群、127/473、13唯一名称适配/21不适配及官方源pin。不要重做已验收HGNC核查。读取后尽早封存可恢复新对象/坐标checkpoint，发生后处理错误优先复用，不反复读源RDS。

原参数与seed20260911不变：make.projection的filter.cells=FALSE、skip.normalize=TRUE、direct.projection=FALSE及原STACAS参数；ncores1/50PC；cellstate.predict k5/min.confidence0.2/nn.decay0.1。作者fallback仅记录真实分支，不人为换算法或query分批。

使用独立env_ir2 environment/science日志和真实exit回执，原run不存在的input/mapping/tables/figures正式输出可继续写入；已经存在的有效输出只复用。不能覆盖旧pipeline_error/失败日志或原实现。新实现生成diff、hash与预测前锁，完整元数据/图/中文解释遵原任务书。未知donor保留NA，OOD未校准，不升级Tpex、不修改候选、不启动Mouse/C1或其他下游。

## 5. 资源、连接与停止

本次是新本地实物触发的明确独立staging/recovery授权，不重新计原失败下载次数。最多3次SSH、ConnectTimeout12、ConnectionAttempts1、单次180秒；连接错误仅按60/180秒退避，总恢复连接周期≤900秒。唯一执行者通道，Controller不并发SSH；成功session尽量合并核验、暂存、启动与收件，长任务独立受控运行。不得因断线重复启动科学worker或刷新预算。仍在运行不写失败；预算已尽则交真实PID/阶段/回执供Controller裁决。

总CPU≤4、进程树内存≤16GiB。依赖DAG安装串行、编译至多2线程；mapping单R、内部BLAS/OMP1、完整query不拆（近邻语境依赖）；metadata/图件有收益时最多2worker，输出隔离，封包串行。记录实际资源，不宣称未经落实的强制限制。

环境/toy通过后无需再次确认，原执行者持续完成图表/中文解释及完整证据包，或具体阻断。执行者不改STATUS。终态：`EXECUTION COMPLETE / AWAITING CONTROLLER REVIEW`；或`PARTIAL / ENVIRONMENT OR MAPPING BLOCKED`（明确是否真实读取/预测已开始）；硬输入/作者方法不等价则`RETURN / INPUT OR IMPLEMENTATION CONFLICT`。

不得停在任务已接收或环境安装成功，也不得把环境或toy PASS当正式mapping PASS。Controller收到结果后独立验收，当前无下一科学阶段自动许可。

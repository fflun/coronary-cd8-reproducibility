from pathlib import Path
import json,csv,hashlib,collections,shutil,sys
sys.stdout.reconfigure(encoding='utf-8')
ROOT=Path(__file__).resolve().parents[1];B=ROOT/'results/HUMAN_CD8_GSE196943_VALIDATION_01_v1';D=B/'R1'
def read(p):return list(csv.DictReader(p.open(encoding='utf-8-sig',newline='')))
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def save(p,x):p.write_text(json.dumps(x,ensure_ascii=False,indent=2),encoding='utf-8')
auth=dict(source_thread='01a14ab6-71eb-7374-b8cf-81837632b02c',verbatim_user_evidence=['用户 Sentinel_fab12cf043f0819184c540443a3bd931：可以，所以我们现在还在看这个数据集能不能分析是吗','助手已说明：原始计数和患者对应已确认，剩下可靠 CD8/记忆样注释及可用患者配对，尚未正式分析 IFN。','用户最新 Sentinel_08cf528b24a081919411a50ab2a901e3：继续准备','用户此前 Sentinel_d7396a0bedf481918e26bfd2392f08ca：好可以，那边已经在运行了，就先不要中断它了，你盯着结果'],authorized='R1 existing official atlas metadata acquisition, exact matching and readiness only; no new task or executor',boundaries='不得改变权限、安全设置或冻结结果；仅借注释，统计输入仍为GEO原counts；不得模糊/行顺序强接；不自动排除H/I，不外传非公开数据或发邮件；不新QC、聚类、分类器、DE/GSEA；标准化入口无法验收则不应用AB；R1不足则交具体缺口和R2建议，不自动启动R2')
save(D/'receipts/AUTHORIZATION.json',auth)
checks=[]
def check(k,v):checks.append(dict(check=k,pass_=bool(v)));assert v,k
parent=json.loads((B/'MANIFEST.json').read_text());check('prior_193_artifacts_unchanged',all(sha(B/x['path'])==x['sha256'] for x in parent))
save(D/'receipts/PRIOR_PHASE_INTEGRITY.json',dict(manifest_sha256=sha(B/'MANIFEST.json'),entries=len(parent),all_pass=True,scope='Original listed artifacts only; added R1 directory does not rewrite parent manifest'))
summary=json.loads((D/'receipts/JOIN_COMPLETE.json').read_text());obs=read(D/'sources/Chowdhury_obs_original.csv');joined=read(D/'tables/atlas_exact_join.csv');ledger=read(D/'tables/all_original_cells_annotation_ledger.csv');pt=read(D/'tables/patient_readiness.csv');schema=json.loads((D/'sources/OBS_SCHEMA.json').read_text());acq=json.loads((D/'receipts/OBS_COMPLETE.json').read_text())
check('official_obs_22023_unique_keys',len(obs)==22023 and len({x['_index'] for x in obs})==22023)
check('join_rows_preserve_source',len(joined)==len(obs) and all(all(x[k]==y[k] for k in x) for x,y in zip(obs,joined)))
exact=[x for x in joined if x['join_status']=='EXACT_UNIQUE_KEY_DONOR_TISSUE'];check('exact_keys_unique_and_identical',len(exact)==21991 and len({x['original_column_1based'] for x in exact})==21991 and all(x['_index']==x['original_barcode'] for x in exact))
check('no_ambiguous_assignment',all(not x['old_cell'] and not x['original_column_1based'] for x in joined if x['join_status']!='EXACT_UNIQUE_KEY_DONOR_TISSUE'))
check('raw_26352_all_preserved',len(ledger)==26352 and len({x['original_column_1based'] for x in ledger})==26352)
check('all_548_overlap_flags_preserved',sum(x['known_Wirka_shared_expression']=='True' for x in ledger)==548)
check('patient_totals',sum(int(x['exact_unique_join']) for x in pt)==21991 and sum(int(x['exact_join_broad_CD8']) for x in pt)==9380)
check('no_inferred_reference_or_AB',all(x['accepted_memory_reference']=='NA' and x['AB_cells']=='NA' for x in pt))
check('H_I_missing_not_rejected',all(int(x['atlas_rows'])==0 and x['reason']=='H_I_NOT_IN_UPDATED_ATLAS' for x in pt if x['patient'] in ['H','I']))
check('memory_or_MAIT_labels_not_in_source',not any(any(w in str(c).lower() for w in ['memory','naive','mait','gamma','γδ']) for c in schema['cell_type_level2']['categories']))
check('no_expression_dataset_read',acq['expression_datasets_read'] is False)
check('bounded_transfer',acq['bytes_transferred']<=512*1024**2)
logs=[json.loads(x) for x in (D/'execution.jsonl').read_text(encoding='utf-8').splitlines()]
for x in logs:
 if x.get('event')=='H5AD_RANGE':check('range_'+str(x['start'])+'_hash',sha(D/'sources/h5ad_ranges'/f"{x['start']//1048576:06d}.bin")==x['sha256'])
check('no_network_failure',not (D/'receipts/NETWORK_STOP.json').exists() and not any(x.get('event')=='H5AD_RANGE_FAILURE' or 'error' in x for x in logs))
save(D/'receipts/FINAL_QA.json',dict(status='PASS',checks=checks,reviewer='Same executor; distinct source/CSV/hash checks, not external review'))
source_rows=[]
for p in (D/'sources').iterdir():
 if p.is_file():source_rows.append(dict(file=p.name,bytes=p.stat().st_size,sha256=sha(p)))
save(D/'receipts/SOURCE_HASHES.json',source_rows)
commit=json.loads((D/'sources/github_tree.json').read_text())['sha']
patient_md='\n'.join('|'+ '|'.join([x['patient'],x['atlas_rows'],x['exact_unique_join'],x['exact_join_broad_CD8'],'NA','NA'])+'|' for x in pt)
report=f'''# R1：现成 atlas 注释获取与精确接合

2026-10-19。**R1技术获取/接合部分成功，科学入口未验收。R1_PARTIAL_TECHNICAL_SUCCESS / SCIENTIFIC_ENTRY_HOLD / STOPPED。** 不能据此启动IFN验证；未运行AB评分、新QC、聚类、分类器、DE或GSEA。

## 已验证：取得什么

从作者链接的[CELLxGENE官方集合](https://cellxgene.cziscience.com/collections/db70986c-7d91-49fe-a399-a4730be394ac)取得当前公开元数据：collection_version_id `3823ad77-f14c-4772-84dc-1945f839800e`，dataset_version_id `ad9f52c0-054b-4dc5-944c-46c376a544cf`，修订时间2026-06-11T16:55:33Z，schema7.1.0。完整atlas259116细胞，公开H5AD大小3056522616 bytes；**没有完整下载该3.06GB文件**。

以HDF5官方读取库h5py按需读取obs，81个1MiB范围，共84934656 bytes（81MiB）；未解析X/raw.X/layers表达数据集。块可能物理包含邻近字节，不把按块访问声称为纯obs文件下载。原始范围块、ETag、每块SHA与HTTP206日志保存，可复核版本与提取过程；没有计算完整H5AD SHA，不把多段ETag当SHA。公开对象URL见`receipts/OBS_COMPLETE.json`。

提取`Chowdhury_obs_original.csv`：22023行、26列，保留原_index、donor_id、cell_type、level1、level2、ontology、is_primary_data、size_factors等。另保存完整obs字段及类别字典`OBS_SCHEMA.json`，没有将size_factors作为本项目AB标准化输入。

官方代码锁定Git tree/commit `{commit}`；保存README、预处理、level1初始/修正、level2和后续映射notebook完整原件，并另提取source文本便于查阅。逐文件SHA在`SOURCE_HASHES.json`，不声称仓库历史代码与2026公开对象每个修改都已逐一对应；README本身说明修订过程并非全部保留为执行notebook。

## 已验证：精确接合率

使用前阶段恢复的26352原列身份，不重读/重算原矩阵QA。只接受唯一原barcode、患者A–L↔1–12和plaque组织同时一致的行：

- 官方22023行中21991行精确接合，**99.8547%**；覆盖10位患者。
- 对原23018斑块列覆盖**95.5383%**；对全部26352列（含血液）覆盖**83.4510%**。三个分母不能混用。
- 余32行来自16组重复键：16行原同名、16行作者`obs_names_make_unique()`产生的`-1`后缀。作者代码已提供重命名及表达不同的说明，但本轮没有足以区分每个原列的独立表达证据，故不按次序强接，不剥后缀后任选一列。
- 原列缺失分解：3334血液不在该斑块atlas；H/I共908列在新版atlas移除，记注释缺失；87列未出现在当前公开对象，具体逐细胞原因未披露，不称QC失败；32列重复键仍待区分。以上与21991匹配合计26352。

原548个Wirka共同表达标识全部保留于`all_original_cells_annotation_ledger.csv`。H/I缺失不变更原独立性口径、不排除原患者、不把其余10人自动判为全部独立。上一阶段548/171历史暴露证据保持。

## 已验证：标签层级及参照不足

这批公开level1有20843个T cell。level2为CD4 T cell11409、**CD8 T cell9394**及NK等其他标签；严格唯一接合的宽CD8为**9380**（另14宽CD8处于重复键未决）。它是来源明确的宽CD8注释，**尚不是本项目已验收的常规非MAIT/γδ CD8入口**。

作者level2 T-cell代码使用scran归一化、dataset层Harmony及Leiden0.2；多marker图包含CD8A/GZMK/GZMH/CRTAM/CCL4等。最终将两个CD8相关cluster合为同一个`CD8 T cell`，并提供CD4/Undefined。公开obs没有这两个原cluster成员，也没有naive/Tcm/记忆样、MAIT或γδ标签；所检查T-cell注释代码没有这些排除/参照定义的可交接逐细胞结果。不能把GZMK字样等同于冻结相近记忆参照，不能从宽CD8标签反推非MAIT/γδ。

QC来源可追到预处理说明、scDblFinder按sample调用和decontX流程，但公开obs未保留每细胞scDblFinder.class/score、最终keep或完整QC理由。`is_primary_data`不是singlet判定。未用decontX表达替换GEO counts；未因为作者做过QC就声称本项目全部入口要求已满足。[固定版本预处理代码](https://github.com/heiniglab/reproducibility-plaque-atlas/blob/{commit}/notebooks/1_preprocessing.ipynb)；[固定版本level2代码](https://github.com/heiniglab/reproducibility-plaque-atlas/blob/{commit}/notebooks/8_annotations_level2.ipynb)。

旧5830 CD8与本次精确接合标签交叉：3867仍为宽CD8、949为CD4、451为NK、5为Undefined、558无本次唯一接合。这里只报告标签不一致，不把任一体系当作真值，也不自动删除/重标原细胞。它进一步说明旧标签恢复不能代替科学注释验收。

## 患者覆盖

|患者|公开atlas行|唯一精确接合|精确接合的宽CD8|验收后记忆参照|合格A/B配对|
|---|---:|---:|---:|---|---|
{patient_md}

**可见宽注释覆盖10位患者；正式可用配对患者数NA/尚不可评估，当前释放进入统计的患者为0。** 不是“生物学上0个合格患者”。H/I表中的atlas行数0是当前来源缺失，非原CD8数量0。其他人的常规CD8资格、相近记忆参照和AB定标入口未闭合；因此没有为了凑配对数执行AB，也没有试不同参照或阈值。原候选≥5、参考≥10、至少6对、df≥5保持。

## 执行与完整性

本轮全部在本地完成，SSH连接0，服务器计算0。1worker×1内部线程，总1CPU/2GiB规划预算；只处理metadata，未施加硬内存限额，未记录完整进程峰值，因此不声称内存上限实测通过。网络块上限512MiB，所有请求首次成功，无重试、无拒绝绕行。

Python3.12.10、numpy2.5.2、h5py3.12.1；从PyPI该版本元数据核对cp312-win_amd64 wheel SHA256后，使用`--no-index --no-deps --target R1/python_lib`安装，依赖复用已存在numpy。先通过内存HDF5读写合成预检，再读取公开obs；未升级共享环境。代码仅为官方数据读取、类别解码、精确连接和审查，不是新分类器。

前阶段manifest中193项文件全部SHA保持；其旧报告、清单、manifest均不改。新阶段有独立配置、来源、日志、原件、表格、检查与manifest。归一化/IFN研究数据读取、AB评分、DE/GSEA启动均0。无后台任务。

## 待验证与未执行计划

具体缺口：常规CD8与MAIT/γδ区分；可支持原比较的记忆样逐细胞标签；最终QC/单细胞保留理由；32重复键原列区分；H/I缺失注释和既有暴露范围；适用入口的A/B标准化范围。R1无法单靠本次公开obs满足这些条件，停止而不自行启动R2。

下一步建议：评审`R2_MINIMAL_REVISION.md`，决定是否授权只对本队列建立合格CD8与记忆样入口。该建议不等于已执行，也不要求重跑当前已完成下载/接合。GSE234077继续WAITING_AUTHOR_METADATA。
'''
(D/'reports/RESULTS.md').write_text(report,encoding='utf-8')
revision='''# R2最小修订建议（未授权实施）

R1已经取得官方当前逐细胞obs并完成21991唯一接合。继续下载同一个完整H5AD不会自动补出其obs中不存在的记忆、MAIT、γδ或QC字段，不建议为此重复全量下载。此次不自动启动任何下列科学计算。

|必须补足的证据|可复用资产/代码|建议最小范围与科学停点|
|---|---|---|
|常规CD8入口与近邻污染|本次官方宽CD8 9380精确成员作候选来源；原项目成熟多marker/污染核查脚本与基因清单|宽CD8不是直接最终keep。若批准，用GEO原counts在明确的本队列入口核查CD3/TRAC、CD8A/B及CD4、NK、MAIT、γδ/污染证据；仅复用原规则。规则不足时返回裁决，不新写分类器或单基因切门|
|相近记忆样参照|旧成熟Seurat标准处理、cluster marker流程；本次作者宽标签仅作上下文|需新宽状态分群/注释或取得已有逐细胞更细标签。若重建，原HVG/PCA/分辨率仅作候选参数，须在未看IFN结果前明确一次；不得把两个作者CD8 cluster或GZMK marker直接改叫Tcm。此步是新分析，需明确释放|
|QC与双细胞资格|原counts、作者流程出处、现成官方DoubletFinder/项目成功环境|先判定能否可靠复用原始提交QC和作者终版成员。若重算，先闭合实际捕获文库；按真实文库调用官方方法，保留核心算法，记录版本和预期率依据。不能以GSM自动等同10x channel，不能跨患者合并模拟双细胞|
|32原列键冲突|原列索引、两个原计数向量、作者obs_names_make_unique代码|需要作者保留的未校正表达/原列编号证据来区分同名两列；若只可获取decontX表达，不直接做精确原counts等同。无桥时保持未决，不任意丢弃一半|
|H/I及独立性范围|548精确共同表达连接、171历史atlas重用标识|先明确当前验证相对GSE253903主比较还是全项目旧atlas。新版来源无H/I只是注释缺口；任何患者排除/敏感性分支须事先明确，不从观察到的IFN方向作决定|
|A/B与统计入口|既有评分代码、16必要基因与25定义排除、原paired edgeR/Cai GSEA|先冻结有效CD8、记忆参照、标准化/定标范围，再用原代码给候选/参考数量，保持5/10/6及df≥5。当前不应用AB，不把10个宽标签患者写成10个可用配对。正式DE/GSEA仍需就绪门通过|

建议下一个有界范围为“本队列常规CD8与相近记忆样入口重建方案冻结”，明确可复用QC证据、文库缺失处理、参数及排除规则后才释放执行。复用旧10_integrate_unified.R/12_annotate_unified.R/13_cd8_stem_unified.R的成熟步骤，但纠正逐细胞batch，禁止同时把其他队列冻结结果重做；官方实现优先于旧自改核心。若能取得足够的既有细标签，可免去重聚类，但本次公开仓库/对象未提供已可用的这类逐细胞结果。

参考：[atlas固定版本](https://github.com/heiniglab/reproducibility-plaque-atlas/tree/3ec8cf0defbad0b505e18e9a5852eb9b2f01e39b)、[DoubletFinder官方方法](https://github.com/chris-mcginnis-ucsf/DoubletFinder)。此处没有更换为scDblFinder或采用decontX输入；如将来希望更换，须单独说明科学理由。

资源建议：若仅制定入口方案，1worker/1CPU/2GiB；若批准独立文库重建，预先核实际负载，建议最多2worker×1内部线程、总2CPU/16GiB，各文库输出隔离，聚类合并步骤串行。先在实际环境做关键包合成预检，必要依赖只安装在任务私有环境。资源与科学参数均须事前记录，不能把本建议当已启动事实。
'''
(D/'reports/R2_MINIMAL_REVISION.md').write_text(revision,encoding='utf-8')
(D/'reports/INSTALLATION.md').write_text('Private metadata reader: Python 3.12.10; h5py 3.12.1 cp312-cp312-win_amd64 wheel, PyPI release JSON and SHA256 e4d51919110a030913201422fb07987db4338eba5ec8c5a15d6fab8e03d443fc saved under sources. Installed via current Python -m pip install --no-index --no-deps --target R1/python_lib <verified-local-wheel>. Existing numpy 2.5.2 meets declared numpy>=1.19.3; actual h5py import and synthetic in-memory HDF5 read/write passed. No shared environment upgrade. Install stdout/stderr and actual version receipt retained.\n',encoding='utf-8')
final=dict(**summary,delivery_QA='PASS',checks=len(checks),old_phase_hashes_unchanged=len(parent),R1_complete_with_scientific_block=True,R2_started=False,SSH_connections=0,background_running=False,stop_reason='No usable existing memory/reference and conventional nonMAIT/gamma-delta entry labels in acquired source; no standardization scope accepted')
save(D/'receipts/COMPLETE.json',final)
(D/'README.md').write_text('# GSE196943 R1\n\n**R1 partial technical success / scientific entry HOLD / stopped**\n\n[结果](reports/RESULTS.md) · [逐患者覆盖](tables/patient_readiness.csv) · [R2最小建议](reports/R2_MINIMAL_REVISION.md) · [完成回执](receipts/COMPLETE.json)\n\n22023官方行，21991唯一精确接合（99.8547%）；9380宽CD8/10患者。常规CD8、相近记忆参照和配对资格未验收，均NA。AB/DE/GSEA启动0。\n',encoding='utf-8')
for p in (ROOT/'scripts').glob('gse196943_r1_*.py'):shutil.copy2(p,D/'code'/p.name)
current=ROOT/'PROJECT_CURRENT.md';before=sha(current);old=current.read_text(encoding='utf-8');shutil.copy2(current,D/'administrative_before/PROJECT_CURRENT.before_final.md')
section='''## 当前停止：2026-10-19 HUMAN-CD8-GSE196943-VALIDATION-01 R1

- 用户已授权“继续准备”的有界R1；已取得官方2026-06-11 atlas版本的22023个Chowdhury obs，约81MiB按需读取，未下载全3.06GB对象或解析表达。固定仓库commit和来源SHA已保存。
- 已验证：21991唯一barcode/患者/组织接合，占atlas99.8547%；9380宽CD8/10患者。32重复键不按顺序强接；H/I908列是新版注释缺失，3334血液不在来源，87列缺失原因未知；原548重复标识完整保留。
- 科学停点：公开标签只有宽CD4/CD8等，缺可验收常规非MAIT/γδCD8、相近记忆参照和逐细胞QC保留依据。正式可用配对患者数NA，未应用AB；AB/DE/GSEA、新QC/聚类均0。R1技术部分成功，科学入口HOLD；R2未启动。
- 前阶段193件SHA保持，全部新件在R1独立目录；本轮SSH0，无后台任务。GSE234077仍WAITING_AUTHOR_METADATA。
- [R1结果](results/HUMAN_CD8_GSE196943_VALIDATION_01_v1/R1/reports/RESULTS.md) · [逐患者覆盖](results/HUMAN_CD8_GSE196943_VALIDATION_01_v1/R1/tables/patient_readiness.csv) · [R2最小建议](results/HUMAN_CD8_GSE196943_VALIDATION_01_v1/R1/reports/R2_MINIMAL_REVISION.md)。建议下一步：裁决本队列入口重建范围，不能直接进入IFN验证。

'''
current.write_text(section+old,encoding='utf-8');status=ROOT/'STATUS.md';sb=sha(status)
with status.open('a',encoding='utf-8') as f:f.write('\n\n'+section)
save(D/'receipts/ADMINISTRATIVE_CHANGES.json',dict(PROJECT_CURRENT_before=before,PROJECT_CURRENT_after=sha(current),STATUS_before=sb,STATUS_after=sha(status),prior_phase_reports_and_manifest_unchanged=True))
manifest=[dict(path=str(p.relative_to(D)),bytes=p.stat().st_size,sha256=sha(p)) for p in D.rglob('*') if p.is_file() and p.name!='MANIFEST.json']
save(D/'MANIFEST.json',manifest);assert all(sha(D/x['path'])==x['sha256'] for x in manifest)
print(json.dumps(final,ensure_ascii=False,indent=2));print('R1_manifest_files',len(manifest))

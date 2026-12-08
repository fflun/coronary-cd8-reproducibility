import json,hashlib,shutil,datetime,csv,collections
from pathlib import Path
import pandas as pd
from g314596_control import ROOT,RUN,sha,put,REMOTE
REC=RUN/'recovery01';EXP=REC/'full_input_export_v2';RULE=REC/'rule_transfer'
exp=json.loads((EXP/'input_export_receipt.json').read_text());rr=json.loads((RULE/'receipt.json').read_text());br=json.loads((REC/'background_review/background_review_receipt.json').read_text())
assert exp['status']=='INPUT_EXPORT_PASS' and rr['scalar_QA_mismatch']==0
d=pd.read_csv(RULE/'cell_rule_sidecar.csv');cov=pd.read_csv(RULE/'patient_layer_coverage.csv')
nc=cov[cov.scope=='FROZEN_CLUSTER6_PROPOSED_BACKGROUND_ONLY'];ready=nc[nc.original_5_10_coverage]
features=pd.read_csv(EXP/'RNA_features.csv').feature.tolist();ep=pd.read_csv(RUN/'inputs/endpoints.csv')
ep['new_feature_symbol_match_n']=ep.source_symbol.map(collections.Counter(features)).fillna(0).astype(int)
ep['feature_mapping_available']=ep.new_feature_symbol_match_n==1
ep['expression_filter_and_effect_status']='NOT_EVALUATED_NO_DE'
ep.to_csv(REC/'fixed853_feature_mapping_only.csv',index=False)
checks=[]
def ck(name,ok):checks.append(dict(check=name,PASS=bool(ok)));assert ok,name
ck('all13330unique',len(d)==13330 and d.cell_key.is_unique)
ck('all26patient_labels',d.patient_unit.nunique()==26)
ck('all_four_rule_counts_sum',sum(rr['layers'].values())==13330)
ck('full_gene33538',exp['features']==33538)
ck('shared13777_exact',exp['shared_genes']==13777 and exp['all_shared_gene_counts_exact'])
ck('source_objects_prepost_unchanged',exp['source_SHA256_pre']==exp['source_SHA256_post'] and exp['atlas_SHA256_pre']==exp['atlas_SHA256_post'])
ck('frozen_cluster6_exact1435',int(d.frozen_naive_Tcm_like_annotation.sum())==1435)
ck('no_model',rr['DE_runs']==rr['fgsea_runs']==0)
for z in json.loads((RUN/'receipts/input_manifest.json').read_text()):ck('original_'+Path(z['source']).name,sha(z['source'])==z['sha256'])
for z in json.loads((REC/'background_review/source_manifest.json').read_text()):ck('background_'+Path(z['source']).name,sha(z['source'])==z['sha256'])
put(REC/'final_QA.json',dict(status='PASS',checks=checks))
for n in ['g314596_control.py','g314596_recovery_probe.py','g314596_input_export.R','g314596_full_input_export.R','g314596_recovery_work.py','g314596_background_review.py','g314596_rule_transfer.py','g314596_recovery_seal.py']:
 shutil.copy2(Path(__file__).resolve().parent/n,REC/n)
layers=', '.join(f'{k}={rr["layers"].get(k,0)}' for k in ['A','B','C','U'])
report=f'''# GSE314596 接入恢复与比较背景核对

2026-10-17；同一任务 HUMAN-GSE314596-FROZEN-AB-PROGRAM-01 的恢复记录。**连接已恢复、全基因输入已核验、冻结A/B/C/U转移已完成；仅涉及背景适配的edgeR/fgsea模型暂停。** 本报告更新前一版PROGRESS_REPORT的当前状态，前版与失败证据原样保留。

## 重要结论

1. 首次SSH是DNS阶段`Could not resolve hostname biotrainee.cn`，退出255，未出现Permission denied或host-key拒绝。按本轮明确授权对**同一主机biotrainee.cn:8061**复查一次已成功，实际主机staru06-server。本机未发现`.ssh/config`；没有改DNS、IP、代理、证书、hostkey或认证配置。不能把首次失败解释为服务器宕机或明确权限拒绝。复查使用获准的正常联网执行环境；没有证明首次解析失败的底层原因。
2. 实际冻结atlas RDS存在，212,601,105 bytes，但只有13,777个跨队列交集基因，不能直接冒充完整RNA文库。已沿原整合代码定位并读取现有`GSE314596_slim.rds`（1,590,015,432 bytes；33,538基因、150,277源细胞），精确提取原13,330个CD8细胞，不重建atlas。
3. 原样本ID和全体条码逐键闭合；固定前缀逆变换来自原merge代码，未剪裁猜配。**所有13,777个共有基因×13,330细胞的原始计数完全一致**；全33538基因计数为有限非负整数。原slim与atlas输入前后SHA均相同。
4. 已用完整基因UMI作ln(1+CP10k)分母，直接执行旧脚本的三个原始函数（AST提取，函数内容未改）：全13,330细胞得到 **{layers}**。独立标量实现逐细胞核对13,330项，标签差异0。规则阈值、分位数范围、标准化范围和分支顺序均未调整。新标签另存sidecar，不覆盖旧127/473或任何冻结标签。
5. 上一轮仅凭旧provisional注释判断背景不足，需补正：**现行冻结分区已有cluster6=`naive_Tcm_like`，本队列1,435细胞、26样本**。它是有依据的最小适配候选，但不是已验证的跨队列一对一等价标签。DE及fgsea均0次，无全CD8替代比较。

## 旧背景到底如何定义

`scripts/atlas/HUMAN_GSE246315_FROZEN_RULE_TRANSFER_01.py`中的`score()`先在全部12,818作者非MAIT CD8入口执行`assign_layers`，然后仅以`annotation_fine == PRIMARY`产生`in_primary_background`。SPEC的PRIMARY为`IL7R+ Naïve CD8 T cell`。`coverage_stage()`与原始pseudobulk聚合都再次限制该同一作者背景，内部A+B作候选、C+U作主参照、U作敏感性参照。它**不是IL7R表达>0筛选，也不是先用A/B自身定义背景**。

该作者背景全量2,286细胞，其中A+B1,635、C+U651；原覆盖标准选出P8后才是1,578/636。规则标准化和患者分位数仍取全入口，不在该背景内重算。GSE253903发现端采用其自身冻结C1，因此原流程本就区分“共同数学规则”和“队列内已冻结背景”。本次不能复制C1数字到另一个atlas。

## 新队列对应证据及最小适配

|已有字段/标签|本队列细胞数|证据及用途|
|---|---:|---|
|作者`cell.type=TCells`|13,168|仅大类，不能当IL7R-naive对应群；其他162细胞仍按既有审阅入口保留|
|较早T层`reviewed_v1_subtype=Naive_Tcm_mixed`|739|旧T层混合CD4/CD8簇的继承标签，有TCF7/LEF1/CCR7/SELL依据，不能与最终CD8分区混用|
|现行`cd8_broad_annotation_reviewed_v1=naive_Tcm_like`，冻结cluster6|1,435|现行CD8专属审定标签，覆盖26样本，是唯一提出的最小背景适配|

两种naive标签交集722细胞，集合并不等同。现行cluster6的全atlas共1,501细胞，其中1,435来自GSE314596。既有marker表中IL7R检出96.54%、CCR7 60.23%、SELL62.16%、TCF7 58.09%、LEF1 49.70%，GZMB2.80%、FGFBP2 3.26%；这是**全cluster6的既有证据，不冒称新算的队列内百分比**。冻结审定还引用KLF2，保留naive/Tcm-like的宽泛名称，不升级纯naive或Tpex。

未在本次读取的最终规则代码、作者注释字段、冻结分区及源映射中找到将GSE246315作者IL7R-naive标签与此cluster6认证为完全等价的预存字典/分类器。因此不能“原样替换字符串即宣称完全相同”。建议的唯一最小适配是：**保留全部13,330入口上的已完成规则转移，主比较只在现行冻结cluster6内按患者聚合A+B与C+U，U敏感性也限同群**。不重新聚类、重标注或改变分位数，不新增IL7R表达门或其他门槛。其估计对象应明确写“本队列冻结naive/Tcm-like背景内比较”，不能称原作者背景的严格身份复现。

这个候选背景在看DE结局前由旧注释提出。已有规则覆盖表中，其A+B总数{int(nc.AB.sum())}、C+U总数{int(nc.CU.sum())}；沿用旧5/10计数标准有{len(ready)}个患者达覆盖（候选{int(ready.AB.sum())}、参照{int(ready.CU.sum())}）。这些仅是预备覆盖，**没有把背景自动批准为主模型，没有以覆盖挑选其他群**。需要父端向用户明确此项背景适配后再启动相关模型；整个已授权任务无需重新审批。

## 输入深度核验器修复及边界

第一次读取atlas后，核验器发现13,777特征计数与既有metadata深度不一致并停下。第二次读交集前33538基因副本时，仍错误要求其完整文库深度等于受限atlas旧字段而停下。旧整合及T层代码都明确做过feature intersection，两个分母本不应强制相等。

修复只取消“不同特征范围metadata必须相等”的错误断言，改为严格核对**原细胞、样本和全部共有计数相同**，从完整33538基因原始计数计算本轮分母与nFeature；旧深度保留在`depth_closure.csv`。这保持了旧GSE246315全基因分母的定义，不改变科学阈值，也不把旧metadata差异默认为数据损坏。两次失败代码、stderr和回执全部保留。源slim自身metadata深度与重算值是否相同：UMI={exp['source_metadata_UMI_exact']}，nFeature={exp['source_metadata_nFeature_exact']}。

固定853目标中目前只有**特征映射**核对：{int(ep.feature_mapping_available.sum())}/853个符号在新完整特征表唯一存在。它不是表达过滤后的可评价数；未运行filterByExpr/edgeR，不报告本队列可评价853子集数量或NES/P。

## 实际可用对象、临床文件和代码

服务器原完整RNA来源：`/home/data/t130627/coronary_Tcell/atlas/objects/GSE314596_slim.rds`。

服务器本轮可直接继续使用的固定成员全RNA计数：`{REMOTE}/full_input_export_v2/GSE314596_frozen_entry_full_RNA_counts.rds`，33,538×13,330；SHA256 `{exp['counts_output_SHA256']}`。**现在已不缺可读表达矩阵**；未将大RDS下载本机。本机已有features、完整文库深度、16规则基因计数、逐细胞临床和新规则sidecar。

原`GSE314596_CD8_purified.rds`确实存在619,846,545 bytes，但其成员不是自动等同当前入口，本轮未读取它替代成员。已查本机原配置的data/objects及D盘根目录无对应完整RDS；这不再是执行阻断。

已完成临床文件位于父目录`tables/`：`sample_clinical_match.csv`、`cell_clinical_overlay.csv`、`patient_CD8_coverage.csv`、`HF_group_CD8_counts.csv`。26样本全部精确匹配，ICM12/4,884，NICM9/5,930，Donor5/2,516；sample26按新作者表映射ICM，原对象不改。

本次新增：
- `background_review/background_patient_coverage.csv`、`background_cell_annotation.csv`、`existing_cluster6_marker_evidence.csv`及来源快照。
- `full_input_export_v2/input_export_receipt.json`、`depth_closure.csv`、`full_entry_metadata.csv`、`RNA_features.csv`、`rule_gene_raw_counts.csv.gz`。
- `rule_transfer/cell_rule_sidecar.csv`、`patient_thresholds.csv`、`gene_standardization.csv`、`patient_layer_coverage.csv`、`receipt.json`。
- `fixed853_feature_mapping_only.csv`、`final_QA.json`与`RECOVERY_MANIFEST.json`。

旧最终代码位置：项目`scripts/atlas/HUMAN_GSE246315_FROZEN_RULE_TRANSFER_01.py`、`HUMAN_GSE246315_paired_replication_v1b.R`、`HUMAN_GSE246315_FROZEN41_run.R`、`HUMAN_GSE253903_CAI41_analysis.R`；输入副本已在任务`code/`，本次导出/恢复/规则适配脚本保存在此recovery01目录。冻结41基因集仍是父目录`inputs/gene_sets41.json`。

环境现场核验为R4.5.3、edgeR4.8.2、limma3.66.0、statmod1.5.2、fgsea1.36.2，与预定版本一致。输入导出单worker×单线程、可用内存足够，提取与核验完成；规则转移本地单worker，独立标量检查通过。没有DE/fgsea/临床组间/轨迹/蛋白/TCR模型或后台科学进程遗留。
'''
(REC/'RECOVERY_AND_BACKGROUND_REPORT.md').write_text(report,encoding='utf-8')
put(REC/'completion_receipt.json',dict(status='INPUT_READY_RULE_TRANSFER_COMPLETE_BACKGROUND_MODEL_HELD',at=datetime.datetime.now(datetime.timezone.utc).isoformat(),connection_restored=True,full_features=33538,cells=13330,samples=26,ABCU=rr['layers'],proposed_background_cells=1435,background_approval_required=True,DE_runs=0,fgsea_runs=0,QA_checks=len(checks),new_mapping_available_only=int(ep.feature_mapping_available.sum()),remote_counts=f'{REMOTE}/full_input_export_v2/GSE314596_frozen_entry_full_RNA_counts.rds'))
files=[dict(path=p.relative_to(REC).as_posix(),bytes=p.stat().st_size,sha256=sha(p)) for p in sorted(REC.rglob('*')) if p.is_file() and p.name!='RECOVERY_MANIFEST.json']
put(REC/'RECOVERY_MANIFEST.json',dict(files=files,status='COMPLETE_BOUNDED_RECOVERY_AND_INPUT_PREPARATION'))
print(json.dumps(dict(files=len(files),QA=len(checks),layers=rr['layers'],background_cells=int(nc.n_cells.sum()),original_coverage_patients=len(ready),mapping_available=int(ep.feature_mapping_available.sum())),ensure_ascii=False))

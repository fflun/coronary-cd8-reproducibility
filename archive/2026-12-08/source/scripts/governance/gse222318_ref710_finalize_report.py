"""Validate collected technical results and write a bounded completion report."""
from pathlib import Path
import csv,datetime,hashlib,json,shutil
ROOT=Path(__file__).resolve().parents[2]
TASK=ROOT/"results/HUMAN_GSE222318_AZ_AT3_RNA_TCR_TECH_PILOT_01_v1"
RUN=TASK/"run_ref710_01";EXPORT=RUN/"remote_export"
done=json.loads((EXPORT/"receipts/VDJ_WORKER_COMPLETED.json").read_text())
assert done["status"]=="VDJ_AND_TECHNICAL_OVERLAP_COMPLETE" and done["exit_code"]==0
overlap=json.loads((EXPORT/"receipts/RNA_TCR_TECHNICAL_OVERLAP.json").read_text())
collection=json.loads((RUN/"receipts/OUTPUT_COLLECTION_COMPLETE.json").read_text())
assert collection["status"]=="PASS"
alarms=json.loads((RUN/"receipts/WEB_SUMMARY_ALARMS.json").read_text(encoding="utf-8"))
quality_spot=json.loads((RUN/"receipts/FASTQ_QUALITY_ENCODING_SPOT_CHECK.json").read_text())
bridge=list(csv.DictReader((EXPORT/"tables/AZ_AT3_RNA_TCR_TECHNICAL_BRIDGE.csv").open()))
assert len(bridge)==6030
assert len({r["raw_10x_barcode"] for r in bridge})==6030
for key,field in [
    ("rna_and_any_contig","vdj_any_contig"),
    ("rna_and_vdj_is_cell","vdj_is_cell"),
    ("rna_and_filtered_contig","vdj_filtered_contig"),
    ("rna_and_productive_full_length_TRA_TRB","vdj_productive_full_length_TRA_TRB")]:
    assert sum(r[field]=="True" for r in bridge)==overlap[key],key
assert overlap["rna_and_filtered_contig"]+overlap["rna_without_filtered_contig"]==6030
assert overlap["rna_and_filtered_contig"]+overlap["filtered_contig_without_rna"]==overlap["filtered_contig_barcodes"]
for relative,expected in done["output_sha256"].items():
    with (EXPORT/relative).open("rb") as h:assert hashlib.file_digest(h,"sha256").hexdigest()==expected
config=json.loads((RUN/"RUN_CONFIG.json").read_text())
assert config==json.loads((EXPORT/"RUN_CONFIG.json").read_text())
assert config["reference"]=="refdata-cellranger-vdj-GRCh38-alts-ensembl-7.1.0"
assert config["approved_cellranger"]=="5.0.1"
frozen_checks={
    "inputs/RUN_CONFIG.json":"30267d99ea463f645af6aa6231d769c536d926c95e67048aa6af9c6d1e99c0f5",
    "reports/SOFTWARE_5_0_1_PREPARATION_20261020_v1/EFFECTIVE_CONFIG.json":"38eca0215cd85ebc9a3ba020da05a08e37d608b74eb8a3f200b0ca578fbfbb03",
    "run_ref710_01/RUN_CONFIG.json":"05c765cccb2f3447f8117f3985c940ca14a59fc0bb8ec375d20f2c1af1761cf1"}
for relative,expected in frozen_checks.items():
    assert hashlib.sha256((TASK/relative).read_bytes()).hexdigest()==expected,relative
timestamp=datetime.datetime.now(datetime.timezone.utc).isoformat()
verification=dict(time=timestamp,status="PASS",rna_rows=6030,
    bridge_flags_recount_match=True,intersection_arithmetic_match=True,
    collected_outputs_match_remote_sha256=True,local_remote_config_json_equal=True,
    frozen_configuration_sha256_unchanged=frozen_checks,
    native_quality_alarms_preserved=len(alarms["raised_alarms"]),
    quality_metric_interpretation="UNRESOLVED_QUALITY_ENCODING_AND_Q30_REPORT_DISCREPANCY",
    no_new_scientific_models=True)
with (RUN/"receipts/LOCAL_RESULT_VERIFICATION.json").open("x") as h:json.dump(verification,h,indent=2)
formal=ROOT/"results/tables/HUMAN_GSE222318_AZ_AT3_RNA_TCR_TECH_PILOT_01_v1/run_ref710_01"
formal.mkdir(parents=True,exist_ok=False)
shutil.copyfile(EXPORT/"tables/AZ_AT3_RNA_TCR_TECHNICAL_BRIDGE.csv",formal/"AZ_AT3_RNA_TCR_TECHNICAL_BRIDGE.csv")
shutil.copyfile(EXPORT/"runs/AZ_AT3_CR501_REF710/outs/metrics_summary.csv",formal/"metrics_summary.csv")
def pct(n,d):return "%.2f%%"%(100*n/d) if d else "NA"
table="\n".join("| %s | %s |"%(label,overlap[key]) for label,key in [
    ("作者RNA纳入细胞","rna_author_cells"),
    ("VDJ任意contig条码","all_contig_barcodes"),
    ("VDJ is_cell条码","vdj_is_cell_barcodes"),
    ("VDJ filtered contig条码","filtered_contig_barcodes"),
    ("VDJ完整且productive TRA/TRB配对条码","productive_full_length_TRA_TRB_barcodes"),
    ("RNA ∩ 任意contig","rna_and_any_contig"),
    ("RNA ∩ VDJ is_cell","rna_and_vdj_is_cell"),
    ("RNA ∩ filtered contig","rna_and_filtered_contig"),
    ("RNA ∩ 完整且productive TRA/TRB","rna_and_productive_full_length_TRA_TRB"),
    ("RNA中无filtered contig","rna_without_filtered_contig"),
    ("filtered contig中不在作者RNA名单","filtered_contig_without_rna")])
metrics=done["metrics"]
metric_table="\n".join("| %s | %s |"%(k,str(v).replace("|","/")) for row in metrics for k,v in row.items())
report=f"""# AZ-AT3 RNA–TCR单样本技术试跑结果

**已验证：Cell Ranger 5.0.1 + 官方人VDJ参考7.1.0完成AZ-AT3（SRR22999300）真实VDJ试跑，退出码0；RNA–TCR条码交集已生成并核对。**

**质量限制：原始web_summary有4项Q30相关ERROR级警报；运行成功不等于测序质量通过，警报未隐藏或修改。**

本次仅验证输入、运行链路和同一样本的条码连接，不进行A/B比较、克隆扩增解释或疾病生物学推断。此结果支持该版本组合在本样本完成运行，不证明与历史5.0.0参考结果等价，也不外推到全部样本。

## 输入、预检与运行

- 用户提供参考包：3,370,702字节，官方MD5 `65b5b033723b07fc1bb5375e5645761c`；SHA256 `69270be9a8765336888c1a3f4e4718a5b491b4cd91d123592d3ce810549d409a`。参考元数据未修改，未再访问旧HTTP403链接。
- 三份研究输入：4,128,694,624字节；复用已验证的40,796,053对150 bp FASTQ及公开RNA矩阵，无重复下载。研究输入、参考与桥接表一次传输成功，服务器逐文件MD5/SHA256匹配。
- 正式运行前：Cell Ranger 5.0.1解析692条参考记录，参考/引物/链检查通过；复用版本未变的合成FASTQ及软件接口PASS回执。环境与真实计算分别记录。
- 固定参数：`--chain=TR --localcores=8 --localmem=48 --disable-ui`；单样本，原方法默认行为，嵌套数值库线程1。FASTQ仅通过符号链接适配10x文件名，未裁剪或修改读段。
- 起止（UTC）：{done["start"]} 至 {done["end"]}。软件阶段日志使用服务器当地时间（UTC+8），以JSON回执UTC为统一时间。
- 唯一运行ID：`AZ_AT3_CR501_REF710`。worker PID 2007548；Cell Ranger PID {done["vdj_pid"]}。
- 原始服务端输出：`{config["vdj_workdir"]}/{config["run_id"]}/outs`。

## 同细胞条码连接结果

统计单位为样本内唯一条码。仅删除作者cell key末尾的`_2`，保留10x条码的`-1`；样本固定为AZ-AT3，不跨样本以裸条码连接。

| 指标 | 唯一条码数 |
|---|---:|
{table}

以6,030个作者RNA细胞为分母，filtered-contig交集为 **{pct(overlap["rna_and_filtered_contig"],6030)}**，完整且productive TRA/TRB配对交集为 **{pct(overlap["rna_and_productive_full_length_TRA_TRB"],6030)}**。这些是本样本的观测连接比例，不等同于通用检测敏感性；作者RNA纳入与VDJ cell calling使用不同筛选过程。完整且productive配对按filtered annotations中同一条码存在TRA和TRB、两者均full_length且productive计数。

反向以VDJ filtered条码为分母，{overlap["rna_and_filtered_contig"]}/{overlap["filtered_contig_barcodes"]}（{pct(overlap["rna_and_filtered_contig"],overlap["filtered_contig_barcodes"])}）在RNA作者名单中。这是条码连接率，不是CD8注释结果。

逐细胞连接表：[AZ_AT3_RNA_TCR_TECHNICAL_BRIDGE.csv](../remote_export/tables/AZ_AT3_RNA_TCR_TECHNICAL_BRIDGE.csv)。

## Cell Ranger原始技术指标

下列指标直接转录本次`metrics_summary.csv`，未另行设定质量阈值。

| 原始指标 | 值 |
|---|---|
{metric_table}

[原始web_summary](../remote_export/runs/AZ_AT3_CR501_REF710/outs/web_summary.html)；[原始metrics_summary](../remote_export/runs/AZ_AT3_CR501_REF710/outs/metrics_summary.csv)。

## 必须保留的质量警报

原始报告的Barcode、RNA Read 1、RNA Read 2和UMI四项Q30比例均为0%，对应4项原生ERROR级警报。完整警报及原始建议见`receipts/WEB_SUMMARY_ALARMS.json`，未通过修改质量分数、阈值或报告解除警报。

最小技术抽查只读取两端各前1,000条记录：各150,000个质量字符全部为ASCII 63（`?`），按Phred+33为Q30；该前缀内按Q≥30直接计数为100%。这与软件报告0%存在差异，不能据此前缀抽查推断全文件质量分布，也不能将软件0%直接解释为全部碱基质量差。

已安装代码的有边界只读检查确认网页指标说明使用Q≥30，但在检查的随包源文件中未定位到本次编译执行路径的实际Q30计数实现，未证实原因。**质量值是否经归档简化，以及0%计数差异的原因仍待核实。** 未重新下载、修改FASTQ、修改软件或重跑VDJ；输入发布方MD5和服务器传输哈希均已匹配。此项保留为后续质量解释限制，不扩展成生物学分析。

## 证据、复核与边界

- `receipts/REMOTE_INPUT_TRANSFER_COMPLETE.json`：全部服务器输入大小与MD5/SHA256。
- `receipts/REFERENCE_PREFLIGHT_LOCAL_COPY.json`：实际参考读取及既有合成接口预检。
- `remote_export/receipts/VDJ_WORKER_COMPLETED.json`：退出码、输出文件、交集、哈希和实际运行参数。
- `remote_export/receipts/RNA_TCR_TECHNICAL_OVERLAP.json`：条码集合计数与来源。
- `receipts/OUTPUT_COLLECTION_COMPLETE.json`及`remote_export/REMOTE_EXPORT_MANIFEST.json`：技术文件回收与逐文件哈希核验。
- `receipts/LOCAL_RESULT_VERIFICATION.json`：6,030行连接表布尔标志复计、集合算术及配置JSON一致性检查。
- `remote_export/logs/`与`code/`：原始运行日志及适配脚本。代码仅增加受控运输、输入输出适配、运行记录与条码连接，未改Cell Ranger核心算法。

已验证范围如上；跨样本推广、参考版本等价性与生物学机制均未验证。没有启动其他队列或下一阶段。冻结输入/配置保留；本地CRLF与远端LF的历史原始字节差异已分开记录，JSON参数一致。

本机执行工具曾于约07:47 UTC断连；等待60秒后一次读取恢复，恢复只读监控时确认原服务器PID仍在运行，未重复启动计算。HTML检查时默认GBK解码失败，改为显式UTF-8后成功，原HTML字节未变；相关修复和验证保留在本次技术日志及回执。
"""
with (RUN/"reports/VDJ_TECHNICAL_RESULT.md").open("x",encoding="utf-8") as h:h.write(report)
state=dict(time=timestamp,status="VDJ_AND_TECHNICAL_OVERLAP_COMPLETE",
    reference_missing=False,vdj_exit_code=0,overlap=overlap,
    quality_alarms=4,quality_interpretation_pending=True,report="reports/VDJ_TECHNICAL_RESULT.md")
with (RUN/"receipts/FINAL_TECHNICAL_STATUS.json").open("x") as h:json.dump(state,h,indent=2)
for name in ["README.md","receipts/STATUS_SNAPSHOT.json"]:
    p=RUN/name
    if p.exists():shutil.copyfile(p,RUN/"receipts"/(p.name+".before_vdj_completion"))
(RUN/"README.md").write_text("# AZ-AT3 技术试跑已完成，保留Q30质量警报\n\n[技术结果与证据](reports/VDJ_TECHNICAL_RESULT.md)\n\nCell Ranger 5.0.1 + 官方参考7.1.0真实VDJ退出0，RNA–TCR交集完成。原生4项Q30警报保留，质量编码及0%计数差异待核实。输入准备历史回执仍保留；参考缺失阻断已由用户提供文件解决。未开展生物学比较。\n",encoding="utf-8")
(RUN/"receipts/STATUS_SNAPSHOT.json").write_text(json.dumps(state,indent=2))
entry=f"""## 当前完成：2026-10-20 AZ-AT3 VDJ 5.0.1 + 参考7.1.0技术试跑完成

已验证：唯一真实VDJ退出0；三份研究输入与用户提供参考均已在服务器校验。作者RNA细胞6030，VDJ filtered条码{overlap["filtered_contig_barcodes"]}，同样本精确交集{overlap["rna_and_filtered_contig"]}（RNA分母{pct(overlap["rna_and_filtered_contig"],6030)}）；其中完整且productive TRA/TRB交集{overlap["rna_and_productive_full_length_TRA_TRB"]}。逐细胞桥接、原始技术指标、日志及哈希已回收核验。

仅支持本样本技术运行与连接，不证明参考5.0.0/7.1.0等价，不进行A/B或机制推断。固定8核48GB，原冻结输入及配置保留，未扩样本或重建GEX。

质量限制：原生4项Q30 ERROR警报保留。两端各前1000读段均为ASCII ?（Phred+33 Q30），与软件0%存在未解释差异；质量来源及实际计数原因待核实。运行成功不等于质量通过，未修改质量分数或重跑。

[完整技术结果](results/HUMAN_GSE222318_AZ_AT3_RNA_TCR_TECH_PILOT_01_v1/run_ref710_01/reports/VDJ_TECHNICAL_RESULT.md)。状态VDJ_AND_TECHNICAL_OVERLAP_COMPLETE。

"""
p=ROOT/"PROJECT_CURRENT.md";p.write_bytes(entry.encode()+p.read_bytes())
with (ROOT/"STATUS.md").open("a",encoding="utf-8") as h:h.write("\n\n"+entry)
with (RUN/"reports/TECHNICAL_LOG.md").open("a",encoding="utf-8") as h:h.write("\n\n"+entry)
print(json.dumps(dict(status="COMPLETE",report=str(RUN/"reports/VDJ_TECHNICAL_RESULT.md"),
                     overlap=overlap,verification=verification)))

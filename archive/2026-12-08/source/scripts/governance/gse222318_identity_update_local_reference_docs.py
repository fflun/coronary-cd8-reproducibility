"""Record final acquisition route while preserving previous administrative text."""
from pathlib import Path
import hashlib,json,datetime,shutil
root=Path(__file__).resolve().parents[2];n=root/"results/HUMAN_GSE222318_AZ_AT3_CD8_IDENTITY_STATE_TCR_02_v1"
hist=n/"reports/administrative_history";hist.mkdir(exist_ok=True)
p=n/"reports/METHODS.md";old=p.read_bytes()
snapshot=hist/"METHODS_LEGACY_ROUTE_BEFORE_LOCAL_OBJECT.md"
if snapshot.exists():old=snapshot.read_bytes()
else:snapshot.write_bytes(old)
s=old.decode("utf-8")
start=s.index("官方 celldex");end=s.index("按官方metadata",start)
s=s[:start]+"""实际使用 celldex 1.20.0 的默认 Monaco `2024-02-26` Gypsum参考对象。用户已下载完整H5；其余公开小组件经Library材料化。9个组件逐一通过官方发布清单的字节数和MD5，上传授权服务器后再次核验。服务器只接收已验证文件，不进行外部下载。

离线加载直接复用已安装 `celldex::fetchReference` 的官方对象读取部分：注册 `cdLoadObject`，再以 `alabaster.base::altReadObject(..., celldex.realize.assays=TRUE)` 读取完整对象。唯一适配是以本地已验证目录替代联网 `saveVersion`；未改矩阵、标签、基因映射或科学模型。未使用此前失败的legacy矩阵/标签，也没有伪造Gypsum缓存完成标记。原始默认RNA脚本直接读取固定的 `MONACO_IMMUNE_2024_02_26.rds`。

"""+s[end:]
start=s.index("关键入口为");end=s.index("\n\n",start)
s=s[:start]+"""关键入口为 `gse222318_identity_reference_validate_local.R`、原 `gse222318_identity_rna.R` 和原 `gse222318_identity_tcr.R`，由 `gse222318_identity_pipeline_local.py` 顺序驱动。RNA和TCR算法代码不因材料化路线改变；各阶段保留STARTED/EXIT回执。此前Gypsum与legacy下载失败日志、partial和行政说明快照保留，未计入成功参考来源。Windows Library助手保持原代码；缺失的扩展属性接口通过NTFS命名数据流适配，Library身份/版本已读回核验。"""+s[end:]
p.write_text(s,encoding="utf-8")
src=(root/"scripts/governance/gse222318_identity_report_v2.py").read_text(encoding="utf-8")
start=src.index("实际参考：");end=src.index("\n\n复用Seurat",start)
src=src[:start]+"""实际参考为官方Monaco `{ref["reference_version"]}` Gypsum对象：{ref["rows"]}基因×{ref["columns"]}参考样本，10主类、29细类。用户下载H5加公开Library小组件，共9个文件在本机和服务器逐一符合官方大小/MD5。离线复用celldex的官方对象读取部分，只将联网缓存获取替换为完整本地目录。未使用legacy partial；未改变表达矩阵、标签或模型参数。

参考RDS SHA256为`{ref["reference_sha256"]}`。完整参考离线预检于`{ref["time_UTC"]}`通过后，才启动真实RNA预测。原Gypsum慢速/403、legacy截断及Windows扩展属性接口失败均保留；它们不作为成功计算证据。原始RNA和TCR脚本保持不变，实际执行路径见METHODS.md。"""+src[end:]
(root/"scripts/governance/gse222318_identity_report_v3.py").write_text(src,encoding="utf-8")
note="""# 完整公开参考补齐与离线预检

已验证：Library版本0 ZIP 151,178字节，SHA256 `310a4a6e333fb8b208f96b113e00e292520ae53909dc68425335311f8d108777`；5个缺失组件补齐后，全部9个参考组件在Windows和授权服务器均通过官方大小/MD5。用户Downloads原H5保留。没有操作Edge，没有重下H5，没有服务器外部下载。

Windows官方Library助手首次在写扩展属性时因缺少 `os.setxattr` 失败，未留下成品文件。普通接口适配后，以NTFS命名数据流保留 `user.library-file-id` 和 `user.library-file-version`，原助手代码不变；读回身份、版本和ZIP SHA全部一致。签名URL不进入交付清单。

已验证：官方离线加载PASS，46,077×114，10主类/29细类，logcounts范围0–16.2992。实际RDS SHA256 `8258f3ab0ce5ab1016a7099ecaf1d89407c47e4d99f5a34a5733d77e46da1be2`。RNA于2026-10-20 12:23:07 UTC启动，PID2562149。TCR由顺序管线等待RNA冻结；此页只记录启动时状态，最终完成状态见RESULTS.md及阶段回执。

行政说明更新不改变科学输入：之前legacy路线METHODS快照保留在 administrative_history/。ANALYSIS_CONFIG_FROZEN.json及旧v1均保持原字节。网络失败历史不抹除，后续成功来自用户明确授权提供的完整公开文件。
"""
(n/"reports/LOCAL_REFERENCE_MATERIALIZATION.md").write_text(note,encoding="utf-8")
(n/"receipts/REFERENCE_ROUTE_ADMIN_UPDATE.json").write_text(json.dumps({
 "time_UTC":datetime.datetime.now(datetime.timezone.utc).isoformat(),"old_methods_sha256":hashlib.sha256(old).hexdigest(),
 "new_methods_sha256":hashlib.sha256(p.read_bytes()).hexdigest(),"scientific_config_sha256":hashlib.sha256((n/"ANALYSIS_CONFIG_FROZEN.json").read_bytes()).hexdigest(),
 "scientific_change":False,"snapshot":str(snapshot.relative_to(n))},indent=2),encoding="utf-8")
summary="""## 当前执行：2026-10-20 AZ-AT3完整Monaco参考PASS，真实RNA预测已启动

已验证：公开Library五个小组件与用户原H5已在本机合并；9/9组件在本机和服务器符合官方大小/MD5。官方默认2024-02-26对象离线加载46,077×114、10主类/29细类，参考RDS SHA已记录。环境/合成预检继续复用。真实RNA预测PID2562149于12:23:07 UTC启动，冻结RNA后顺序执行TCR。无Edge操作，无服务器外部下载，无科学参数改变。

待验证：RNA身份/候选与TCR结果；不能把启动写成完成。[材料化及实际启动证据](results/HUMAN_GSE222318_AZ_AT3_CD8_IDENTITY_STATE_TCR_02_v1/reports/LOCAL_REFERENCE_MATERIALIZATION.md)。历史失败和旧行政说明保留。

"""
pc=root/"PROJECT_CURRENT.md";pc.write_text(summary+pc.read_text(encoding="utf-8"),encoding="utf-8")
with (root/"STATUS.md").open("a",encoding="utf-8")as f:f.write("\n\n"+summary)
print("METHODS_ROUTE_UPDATED; REPORT_V3_PREPARED; CURRENT_STATE_UPDATED")

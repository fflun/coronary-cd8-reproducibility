"""Package environment preparation, preserving frozen planning and source bytes."""
from pathlib import Path
import ast
import csv
import datetime
import hashlib
import json
import shutil

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/HUMAN_GSE222318_AZ_AT3_RNA_TCR_TECH_PILOT_01_v1"
stamp = datetime.datetime.now(datetime.timezone.utc).isoformat()
assert not (OUT / "receipts/ENVIRONMENT_STAGE_FINAL.json").exists()
protected = json.loads((OUT / "receipts/PLANNING_PROTECTION.json").read_text())
checks = []
for entry in protected:
    passed = hashlib.sha256((ROOT / entry["path"]).read_bytes()).hexdigest() == entry["sha256"]
    checks.append({"check": "frozen_planning_sha", "target": entry["path"], "pass": passed})
assert all(c["pass"] for c in checks), "Frozen planning changed; stop packaging"
for file in sorted((ROOT / "scripts/governance").glob("gse222318_pilot_*.py")):
    ast.parse(file.read_text(encoding="utf-8"), filename=str(file))
    shutil.copyfile(file, OUT / "code" / file.name)
    checks.append({"check": "python_ast", "target": str(file.relative_to(ROOT)), "pass": True})
bridge = json.loads((OUT / "receipts/METADATA_BRIDGE.json").read_text())
assert bridge["selected_metadata_rows"] == bridge["unique_raw_barcodes"] == 6030
checks.append({"check": "metadata_bridge_exact_unique", "target": "AZ-AT3", "pass": True})
acceptance = [
    ("SSH_environment_reads", "PASS", "2", "two first-attempt connections; exit 0"),
    ("Cell_Ranger_5_0_0_found", "BLOCKED", "NA", "not found in PATH and checked locations"),
    ("human_VDJ_reference_found", "BLOCKED", "NA", "not found in checked locations"),
    ("official_reference_access", "BLOCKED", "403", "one HEAD; no bypass or retry"),
    ("runtime_and_synthetic_preflight", "NOT_RUN", "NA", "software/reference unavailable"),
    ("metadata_rows_AZ_AT3", "PASS", "6030", "author metadata denominator only"),
    ("metadata_unique_raw_barcode", "PASS", "6030", "terminal _2 stripped; -1 preserved"),
    ("metadata_duplicate_raw_barcode", "PASS", "0", "within AZ-AT3 only"),
    ("authorized_data_bytes", "FROZEN", "4128694624", "2 TCR FASTQs plus RNA counts"),
    ("data_body_downloaded_bytes", "NOT_STARTED", "0", "environment gate"),
    ("publisher_MD5_and_gzip_integrity", "NOT_RUN", "NA", "data not downloaded"),
    ("RNA_matrix_barcodes", "NOT_RUN", "NA", "matrix not downloaded"),
    ("VDJ_runs_started", "NOT_STARTED", "0", "no compute or uncertain run"),
    ("TCR_raw_unique_barcodes", "NOT_RUN", "NA", "no contigs"),
    ("RNA_TCR_intersection", "NOT_RUN", "NA", "not zero; not measured"),
    ("TCR_productive_high_confidence_full_length", "NOT_RUN", "NA", "no contigs"),
    ("AB_or_clone_biological_analysis", "OUT_OF_SCOPE", "0", "not authorized"),
]
with (OUT / "tables/SINGLE_SAMPLE_ACCEPTANCE.csv").open("x", encoding="utf-8-sig", newline="") as f:
    writer = csv.writer(f)
    writer.writerow(["item", "status", "value", "interpretation"])
    writer.writerows(acceptance)
summary = """## 当前准备：2026-10-20 AZ-AT3 RNA–TCR单样本技术试跑

用户已确认单样本技术试跑。已验证：既有SSH路线两次只读环境检查首次成功；用户配额已用199G、软限500G，约301G余量。默认/登录PATH及已查自有和公共位置未找到Cell Ranger或VDJ参考；不代表服务器全局不存在。已有作者metadata SHA不变，AZ-AT3为6030唯一键，末尾_2精确映射后保留-1、无重复。

具体阻断：Cell Ranger 5.0.0安装未定位；官方软件下载入口要求EULA，而当前授权不允许代为接受新条款。官方人VDJ 5.0.0参考URL唯一一次HEAD为403，未绕过或换方法重试。等待已有许可安装/参考路径或由用户取得官方文件。不是SSH失败或自动审批拒绝；没有不确定远端任务。

待验证：软件版本/参考身份、运行兼容性、最小合成链路、RNA矩阵和TCR实际交集及质量标志分母。计划：条件解决后沿既有授权恢复唯一AZ-AT3试跑；环境未PASS，正式计算未启动。获准3个数据文件共4128694624 bytes，实际下载0、VDJ0；未做AB、克隆生物学推断、GEX重建或14样本扩展。

[环境回执与恢复条件](results/HUMAN_GSE222318_AZ_AT3_RNA_TCR_TECH_PILOT_01_v1/reports/ENVIRONMENT_PRECHECK.md) · [目录](results/HUMAN_GSE222318_AZ_AT3_RNA_TCR_TECH_PILOT_01_v1/README.md)。BLOCKED_ENVIRONMENT / DATA_NOT_DOWNLOADED / VDJ_NOT_STARTED。冻结可行性计划、科学输入和原始metadata保留；本阶段准备成果可复用。

"""
for name in ["PROJECT_CURRENT.md", "STATUS.md"]:
    path = ROOT / name
    before = path.read_bytes()
    snap = OUT / "administrative_before" / (name + ".pre_stage_update")
    snap.write_bytes(before)
    # Keep every old byte; PROJECT_CURRENT is current-first, STATUS append-only here.
    addition = summary.encode("utf-8")
    path.write_bytes(addition + before if name == "PROJECT_CURRENT.md" else before + b"\n\n" + addition)
    checks.append({"check": "administrative_prior_bytes_preserved", "target": name,
                   "pass": path.read_bytes().endswith(before) if name == "PROJECT_CURRENT.md"
                   else path.read_bytes().startswith(before)})
local_summary = summary.replace(
    "results/HUMAN_GSE222318_AZ_AT3_RNA_TCR_TECH_PILOT_01_v1/reports/ENVIRONMENT_PRECHECK.md",
    "ENVIRONMENT_PRECHECK.md").replace(
    "results/HUMAN_GSE222318_AZ_AT3_RNA_TCR_TECH_PILOT_01_v1/README.md", "../README.md")
(OUT / "reports/STATUS.md").write_text(local_summary, encoding="utf-8")
receipt = {"time_utc": stamp, "stage": "BLOCKED_ENVIRONMENT",
           "environment_pass": False, "data_bytes_downloaded": 0, "VDJ_runs_started": 0,
           "remote_outcome_uncertain": False, "automatic_approval_denial": False,
           "blocker": "Existing Cell Ranger/reference not located; new EULA acceptance not authorized; official reference HEAD 403.",
           "checks": len(checks), "failed_checks": sum(not x["pass"] for x in checks),
           "planning_files_protected": len(protected), "metadata_unique_keys": 6030}
with (OUT / "receipts/PREPARATION_VALIDATION.json").open("x", encoding="utf-8") as f:
    json.dump(checks, f, indent=2)
with (OUT / "receipts/ENVIRONMENT_STAGE_FINAL.json").open("x", encoding="utf-8") as f:
    json.dump(receipt, f, indent=2)
with (OUT / "DELIVERY_MANIFEST.csv").open("x", encoding="utf-8", newline="") as f:
    writer = csv.writer(f)
    writer.writerow(["path", "bytes", "sha256"])
    for p in sorted(OUT.rglob("*")):
        if p.is_file() and p.name != "DELIVERY_MANIFEST.csv":
            writer.writerow([p.relative_to(OUT).as_posix(), p.stat().st_size,
                             hashlib.sha256(p.read_bytes()).hexdigest()])
print(json.dumps(receipt))

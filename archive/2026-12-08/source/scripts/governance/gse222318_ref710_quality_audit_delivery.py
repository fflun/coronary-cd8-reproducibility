"""Package the completed read-only quality audit; never access raw FASTQ or SSH."""
from pathlib import Path
import hashlib
import json
from datetime import datetime, timezone

ROOT = Path(__file__).resolve().parents[2]
TASK = ROOT / "results/HUMAN_GSE222318_AZ_AT3_RNA_TCR_TECH_PILOT_01_v1"
RUN = TASK / "run_ref710_01"
AUDIT = RUN / "quality_audit_01"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def save(name, obj):
    (AUDIT / name).write_text(json.dumps(obj, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")


def main():
    if (AUDIT / "DELIVERY_MANIFEST.json").exists():
        raise SystemExit("Delivery already exists; inspect it before any further write.")
    stamp = datetime.now(timezone.utc).isoformat()
    frozen = []
    configs = {
        TASK / "inputs/RUN_CONFIG.json": "30267d99ea463f645af6aa6231d769c536d926c95e67048aa6af9c6d1e99c0f5",
        TASK / "reports/SOFTWARE_5_0_1_PREPARATION_20261020_v1/EFFECTIVE_CONFIG.json":
            "38eca0215cd85ebc9a3ba020da05a08e37d608b74eb8a3f200b0ca578fbfbb03",
        RUN / "RUN_CONFIG.json": "05c765cccb2f3447f8117f3985c940ca14a59fc0bb8ec375d20f2c1af1761cf1",
    }
    for path, expected in configs.items():
        actual = sha(path)
        frozen.append({"path": str(path.relative_to(ROOT)), "sha256": actual, "expected": expected, "pass": actual == expected})
    export = RUN / "remote_export"
    manifest = json.loads((export / "REMOTE_EXPORT_MANIFEST.json").read_text(encoding="utf-8"))
    for entry in manifest["files"]:
        path = export / entry["path"]
        actual = sha(path)
        frozen.append({"path": str(path.relative_to(ROOT)), "sha256": actual,
                       "expected": entry["sha256"], "pass": actual == entry["sha256"] and path.stat().st_size == entry["bytes"]})
    bridge = ROOT / "results/tables" / TASK.name / RUN.name / "AZ_AT3_RNA_TCR_TECHNICAL_BRIDGE.csv"
    expected = "1b682f2eb0c10bf8ece7ccdc7dd23a8dddbba66985ff577d3eb18f09a86e5c30"
    actual = sha(bridge)
    frozen.append({"path": str(bridge.relative_to(ROOT)), "sha256": actual, "expected": expected, "pass": actual == expected})
    if not all(row["pass"] for row in frozen):
        save("FROZEN_OUTPUT_VERIFICATION_FAILED.json", frozen)
        raise SystemExit("Frozen output mismatch; no report changed.")
    save("FROZEN_OUTPUT_VERIFICATION.json", {"status": "PASS", "time": stamp, "files": frozen,
                                           "raw_fastq_integrity_receipt": "FULL_FASTQ_QUALITY_DISTRIBUTION.json"})

    report = RUN / "reports/VDJ_TECHNICAL_RESULT.md"
    readme = RUN / "README.md"
    snapshot_pairs = [
        (report, AUDIT / "VDJ_TECHNICAL_RESULT.md.before_full_quality_audit"),
        (readme, AUDIT / "README.md.before_full_quality_audit"),
    ]
    for path, snapshot in snapshot_pairs:
        if path.read_bytes() != snapshot.read_bytes():
            raise SystemExit("Administrative document changed since snapshot: " + str(path))
    text = report.read_text(encoding="utf-8")
    start = text.index("## 必须保留的质量警报")
    stop = text.index("## 证据、复核与边界", start)
    replacement = """## 必须保留的质量警报

2026-10-20 完整只读核查已完成：两端各40,796,053条、150 bp，合计12,238,815,900个质量字符全部为ASCII 63（`?`，Phred+33 Q30），完整gzip CRC及发布方MD5一致。此结论取代原先各前1,000条的抽样描述；文件扫描PASS不代表测序质量验收通过。

实际VDJ阶段原生JSON、CSV及HTML的Barcode、RNA Read 1、RNA Read 2和UMI四项Q30比例均为0%，对应四项ERROR警报原样保留。安装版指标帮助写Q≥30；完整输入数学Q≥30比例100%、Q>30比例0。严格大于30的比较与现象相容，但本次未取得实际5.0.1编译路径的计数实现，不能把该假说写成已验证根因。该差异也不能解释为全部碱基质量差。

已核对SRA原提交、Normalized、Lite及实际ENA文件的官方元数据。均一Q30符合Lite可能的简化形式，但尚未证实本批ENA文件来自Lite；原提交文件质量分布未取得。当前运行处理全部读段、低质量barcode/UMI标记比例为0、组装退出0，支持技术流程及条码连接完成；仍无法证明质量编码对组装准确性没有影响。

完整证据、来源访问限制和最小后续方案见[Q30完整核查报告](../quality_audit_01/QUALITY_AUDIT_RESULT.md)。后续仅建议先做同版本实际VDJ路径的合成Q29/Q30/Q31边界测试，再核原提交质量；均尚未执行。本次未修改FASTQ、参考、冻结结果或启动新组装。

"""
    report.write_text(text[:start] + replacement + text[stop:], encoding="utf-8")
    readme.write_text("""# AZ-AT3 技术试跑已完成，保留Q30质量警报

[技术结果与证据](reports/VDJ_TECHNICAL_RESULT.md) · [Q30完整核查](quality_audit_01/QUALITY_AUDIT_RESULT.md)

Cell Ranger 5.0.1 + 官方参考7.1.0真实VDJ退出0，RNA–TCR条码交集完成。完整FASTQ的12,238,815,900个质量字符全部为Phred+33 Q30，gzip CRC与ENA MD5一致；原生四项Q30指标仍报0%，警报保留。

严格>30计数及SRA Lite转换链均未证实，不能宣称组装准确性不受影响。最小合成边界测试及原提交质量核查已提出，尚未执行。未重跑组装、扩展样本或开展生物学比较。输入准备历史回执及原科学证据保留。
""", encoding="utf-8")
    changed = [{"path": str(p.relative_to(ROOT)), "before_sha256": sha(s),
                "after_sha256": sha(p), "before_snapshot": str(s.relative_to(ROOT))}
               for p, s in snapshot_pairs]
    state_unchanged = {}
    for name in ("PROJECT_CURRENT.md", "STATUS.md"):
        same = (ROOT / name).read_bytes() == (AUDIT / (name + ".before_full_quality_audit")).read_bytes()
        state_unchanged[name] = {"unchanged_since_audit_snapshot": same, "written_by_this_script": False}
    save("AUDIT_STATUS.json", {
        "status": "READONLY_AUDIT_COMPLETE_WITH_UNRESOLVED_COUNTER_AND_PROVENANCE",
        "time": stamp, "full_quality_characters_examined": 12238815900,
        "quality_ascii_histogram": {"63": 12238815900}, "phred_offset": 33,
        "native_vdj_q30_fraction": [0, 0, 0, 0],
        "strict_gt30_comparator_verified": False, "ena_derived_from_sra_lite_verified": False,
        "assembly_accuracy_impact": "UNRESOLVED", "assembly_reruns": 0,
        "original_quality_files_downloaded": False, "quality_characters_modified": False,
        "frozen_output_verification": "PASS", "frozen_small_files_checked": len(frozen),
        "next_steps": "PLAN_ONLY: same-version native VDJ synthetic boundary test; original-quality provenance check; conditional controlled rerun proposal.",
        "administrative_changes": changed, "project_state_files": state_unchanged,
        "access_limits": "SOURCE_ACCESS_LIMITS.json", "automatic_approval_rejections": 0,
    })
    (AUDIT / "code" / Path(__file__).name).write_bytes(Path(__file__).read_bytes())
    files = []
    for path in sorted(AUDIT.rglob("*")):
        if path.is_file():
            files.append({"path": str(path.relative_to(AUDIT)), "bytes": path.stat().st_size, "sha256": sha(path)})
    save("DELIVERY_MANIFEST.json", {"time": stamp, "files": files, "administrative_changes": changed,
                                   "historical_delivery_manifest_preserved": True})
    print(json.dumps({"status": "PASS", "frozen_files_checked": len(frozen), "audit_files": len(files),
                      "project_state": state_unchanged, "updated_reports": len(changed)}))


if __name__ == "__main__":
    main()

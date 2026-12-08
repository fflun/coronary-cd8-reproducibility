"""Save user-directed closeout; local files only, no SSH or scientific computation."""
from pathlib import Path
from datetime import datetime, timezone
import json, hashlib, shutil

root = Path(__file__).resolve().parents[2]
task = root/"results/HUMAN_GSE222318_AZ_AT3_RNA_TCR_TECH_PILOT_01_v1"
run = task/"run_ref710_01"
out = run/"quality_boundary_02"
out.mkdir(exist_ok=False)
logs = task/"logs/Q30_BOUNDARY_INTERFACE_01"
def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()
attempts = [json.loads(p.read_text(encoding="utf-8")) for p in sorted(logs.glob("attempt*.json"))]
assert len(attempts) == 1 and attempts[0]["stage"] == "DNS_OR_TRANSPORT" and attempts[0]["exit_code"] == 255
assert not (task/"receipts/Q30_BOUNDARY_INTERFACE_01.json").exists()
checks = json.loads((run/"quality_audit_01/FROZEN_OUTPUT_VERIFICATION.json").read_text(encoding="utf-8"))
for item in checks["files"]:
    assert sha(root/item["path"]) == item["sha256"]
for p in logs.iterdir():
    if p.is_file():
        shutil.copy2(p, out/p.name)
shutil.copy2(root/"scripts/governance/gse222318_q30_boundary_probe.py",out/"gse222318_q30_boundary_probe.py")
status = {
    "time": datetime.now(timezone.utc).isoformat(),
    "status": "STOPPED_BY_LATEST_USER_DIRECTION_BEFORE_SYNTHETIC_TEST",
    "attempted_action": "Read-only server process/native VDJ stage interface probe",
    "target": "t130627@biotrainee.cn:8061",
    "failure": "DNS hostname resolution failed before connection; exit 255",
    "remote_payload_executed": False,
    "attempts_completed": 1,
    "retry": "Waiting local transport terminated by Ctrl-C after latest user stop; no attempt2 artifacts",
    "session": 88964,
    "session_final_exit_code": 1,
    "synthetic_tests_started": 0,
    "real_sample_reruns": 0,
    "new_source_network_requests": 0,
    "original_quality_files_downloaded": False,
    "public_metadata_work": "Read cached official XML only; inspected quality/read metadata; no original per-base quality distribution obtained",
    "counter_boundary_verified": False,
    "quality_conversion_chain_verified": False,
    "assembly_accuracy_impact": "UNKNOWN",
    "q30_warning_exploration_gate": "User no longer treats as exploration blocker; this is not proof of no impact",
    "downstream_analysis_authorized": False,
    "frozen_files_hash_verified": len(checks["files"]),
    "local_process_control_note": "CIM query unavailable; Stop-Process received no PID and did not execute; existing tool session then interrupted successfully",
    "automatic_approval_denial": False,
}
(out/"CLOSEOUT_STATUS.json").write_text(json.dumps(status,ensure_ascii=False,indent=2)+"\n",encoding="utf-8")
note = """# AZ-AT3 最小质量验证收口

2026-10-20，按用户最新指示停止扩展质量核查，转由主对话讨论下游方案。

**合成Q29/Q30/Q31测试尚未启动。** 已准备只读接口探针；首次连接科研服务器 `t130627@biotrainee.cn:8061` 于UTC 08:30:19因主机名DNS解析失败，SSH退出255，尚未建立连接，远端探针未执行。用户收口指示到达后，已中止处于等待期的本地运输会话（88964，最终退出1）；日志仅有attempt1，没有attempt2或远端成功回执。未更换入口或绕过访问限制。

本地仅阅读既有阶段回执及缓存官方XML，没有新增来源下载。原提交文件身份、大小及MD5已有登记，但原始逐碱基质量分布尚未取得；缓存Read字段的average是读长，不能当作质量分数。

目前证据状态：

- 已验证：上一轮完整ENA FASTQ质量字符均为Q30，原生VDJ四项Q30指标为0%，组装及条码桥接完成。
- 待验证：实际VDJ计数边界、具体质量转换链及质量编码对准确性的影响。用户不再将该警报设为探索分析的阻断条件，不等于证明无影响。
- 计划：原报告中的合成边界测试保留为未执行方案。RNA–TCR桥接后的CD8状态注释、克隆扩增和共享仍由主对话讨论；本次未启动任何新的真实样本分析。

本次复核45份冻结配置与回收输出哈希一致；原FASTQ、四项警报及科学结果未修改。未上传非公开数据、未更改安全设置。当前远端进程状态没有重新取得，不应把先前“试跑已退出”的回执写成此次实时查询结果。

控制过程中，本地CIM进程查询不可用，Stop-Process未取得PID、未执行；随后通过现有执行会话发送Ctrl-C完成终止。没有自动审批拒绝或不确定的新远端任务。详细日志和机读状态见本目录。
"""
(out/"CLOSEOUT.md").write_text(note,encoding="utf-8")
changes=[]
for relative in ["reports/VDJ_TECHNICAL_RESULT.md","README.md"]:
    p=run/relative
    snapshot=out/(p.name+".before_boundary_closeout")
    shutil.copy2(p,snapshot)
    link="../quality_boundary_02/CLOSEOUT.md" if relative.startswith("reports/") else "quality_boundary_02/CLOSEOUT.md"
    addition=("\n\n2026-10-20后续收口：用户转向下游方案讨论，质量边界测试尚未启动；"
              "首次只读服务器探针在DNS阶段失败，等待中的重试已中止。"
              "不再扩展溯源，不重跑真实样本；原质量限制保留，尚未证明无影响。"
              f"详见[最小验证收口记录]({link})。\n")
    p.write_text(p.read_text(encoding="utf-8")+addition,encoding="utf-8")
    changes.append({"path":str(p.relative_to(root)),"before_sha256":sha(snapshot),"after_sha256":sha(p)})
(out/"FROZEN_OUTPUT_VERIFICATION.json").write_text(json.dumps({"status":"PASS","files":checks["files"]},indent=2),encoding="utf-8")
shutil.copy2(Path(__file__),out/Path(__file__).name)
files=[{"path":p.name,"sha256":sha(p),"bytes":p.stat().st_size} for p in sorted(out.iterdir()) if p.is_file()]
(out/"DELIVERY_MANIFEST.json").write_text(json.dumps({"files":files,"administrative_changes":changes},indent=2),encoding="utf-8")
print(json.dumps({"status":status["status"],"frozen_files":len(checks["files"]),"synthetic_tests":0,"ssh_attempts":1,"new_analysis":False}))

"""Local evidence closeout only; no scientific computation or network."""
from pathlib import Path
import json,hashlib,datetime,shutil
root=Path(__file__).resolve().parents[2]
n=root/"results/HUMAN_GSE222318_AZ_AT3_CD8_IDENTITY_STATE_TCR_02_v1"
v=root/"results/HUMAN_GSE222318_AZ_AT3_RNA_TCR_DOWNSTREAM_01_v1"
def sha(p): return hashlib.sha256(p.read_bytes()).hexdigest()
before=json.loads((n/"receipts/V1_PRESERVATION_BEFORE.json").read_text(encoding="utf-8"))
changes=[k for k,h in before.items() if not (v/k).is_file() or sha(v/k)!=h]
assert not changes,changes
prepared=[]
for p in (root/"scripts/governance").glob("gse222318_identity_*"):
    if p.suffix not in {".py",".R"}: continue
    q=n/"code"/p.name
    if q.exists():
        assert p.read_bytes()==q.read_bytes(),f"Staged code mismatch: {p.name}"
    else:
        shutil.copyfile(p,q)
    prepared.append({"path":str(q.relative_to(n)),"sha256":sha(q)})
receipt={"status":"BLOCKED_REFERENCE_HTTP403_STOPPED","time_UTC":datetime.datetime.now(datetime.timezone.utc).isoformat(),
         "v1_preserved_files":len(before),"v1_changed_files":changes,
         "science_started":False,"reference_download_retry_budget_remaining":0,
         "pipeline_resume_prepared_not_launched":True,"prepared_code":prepared}
(n/"receipts/BLOCKED_CLOSEOUT.json").write_text(json.dumps(receipt,indent=2),encoding="utf-8")
summary="""## 当前阻断：2026-10-20 AZ-AT3 参考唯一重试 403，全部流程已停止

已验证：SingleR 2.12.0/celldex 1.20.0 私有环境和合成接口通过；原 Monaco 下载低速超时后保全 11,497,472 字节 partial。唯一服务器重试 HTTP 403、退出 1；旧等待流水线也已退出 1，不会自动衔接。11:28 UTC 核查本任务所有登记进程均不存在，RNA/TCR 新分析未启动，科学输出为空。51 个小型证据文件已回收并核 SHA。

待验证：完整参考加载、可靠 CD8 身份、候选状态与新 TCR 结果。计划：用户提供完整官方参考后先核发布方大小/MD5及整个版本完整性，再检查进程/回执，按已授权范围衔接，避免重复计算。重试预算已耗尽，不再自行更换入口；v1 保持不变。

[准确阻断与手动下载信息](results/HUMAN_GSE222318_AZ_AT3_CD8_IDENTITY_STATE_TCR_02_v1/reports/REFERENCE_BLOCKER.md)。状态 **ENVIRONMENT/SYNTHETIC PASS / REFERENCE BLOCKED / SCIENCE NOT STARTED / STOPPED**。

"""
for name in ["PROJECT_CURRENT.md","STATUS.md"]:
    p=root/name
    snap=n/"receipts"/(name.replace(".md","")+"_before_reference_blocker.md")
    if not snap.exists():shutil.copyfile(p,snap)
    data=p.read_bytes()
    marker="AZ-AT3 参考唯一重试 403".encode()
    if marker not in data:p.write_bytes(summary.encode("utf-8")+data)
print(json.dumps({"v1_preserved_files":len(before),"code_files":len(prepared),"status":receipt["status"]}))

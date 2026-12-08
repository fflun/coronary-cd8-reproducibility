from pathlib import Path
import json, shutil, datetime
r=Path(__file__).resolve().parents[2]
t=r/"results/HUMAN_GSE222318_AZ_AT3_RNA_TCR_DOWNSTREAM_01_v1"
old=r/"results/HUMAN_GSE222318_AZ_AT3_RNA_TCR_TECH_PILOT_01_v1"
p=json.loads((old/"receipts/DOWNSTREAM_PREFLIGHT_POLL_06.json").read_text())
(t/"receipts/ENVIRONMENT_PREFLIGHT_PASS.json").write_text(json.dumps(p["receipts"]["preflight/RESULT.json"],indent=2),encoding="utf-8")
text="""## 当前执行：2026-10-20 AZ-AT3 单样本 RNA+TCR 下游已启动

已验证：复用服务器 Seurat 5.5.1 / DoubletFinder 2.0.6，DoubletFinder 六个核心函数与锁定官方 commit 一致；Seurat/DoubletFinder/STARTRAC 合成预检 PASS。STARTRAC 旧代码的 data.frame→data.table 接口故障已用独立适配器修复，官方源文件未修改，首次失败及恢复日志保留，无新增安装。

已启动：AZ-AT3 原矩阵 SHA 核对后，仅提取6030列进行非负整数、基因唯一性、barcode和逐细胞QC对账；进程 PID2186099。既有VDJ链级桥接 PID2191452。结果写新目录，原FASTQ、既有VDJ和冻结结果不改动。

待验证：QC最终数量、DoubletFinder实际标签、CD8注释、状态及克隆扩增/共享；1262原配对候选不是CD8数量。计划在本次授权内接续正式RNA和TCR分析；不重跑Cell Ranger、不纳入其他样本、不继续Q30溯源。

[环境预检](results/HUMAN_GSE222318_AZ_AT3_RNA_TCR_DOWNSTREAM_01_v1/receipts/ENVIRONMENT_PREFLIGHT_PASS.json)；[配置](results/HUMAN_GSE222318_AZ_AT3_RNA_TCR_DOWNSTREAM_01_v1/RUN_CONFIG.json)。状态：ENVIRONMENT PASS / RNA EXTRACTION RUNNING。

"""
cur=r/"PROJECT_CURRENT.md"
backup=t/"receipts/PROJECT_CURRENT.before_downstream_running.md"
if not backup.exists():shutil.copy2(cur,backup)
existing=cur.read_text(encoding="utf-8-sig")
if not existing.startswith(text):cur.write_text(text+existing,encoding="utf-8")
with (r/"STATUS.md").open("a",encoding="utf-8") as h:h.write("\n\n"+text)

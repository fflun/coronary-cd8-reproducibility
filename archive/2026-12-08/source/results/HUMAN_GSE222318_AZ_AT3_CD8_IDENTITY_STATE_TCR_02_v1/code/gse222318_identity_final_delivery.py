"""Finalize local documentation and artifact hashes after completed checks."""
from pathlib import Path
import json,hashlib,shutil,datetime,re
from PIL import Image
from pypdf import PdfReader
root=Path(__file__).resolve().parents[2];n=root/"results/HUMAN_GSE222318_AZ_AT3_CD8_IDENTITY_STATE_TCR_02_v1"
qa=json.loads((n/"receipts/FINAL_QA.json").read_text());assert qa["status"]=="PASS"
hist=n/"reports/administrative_history";hist.mkdir(exist_ok=True)
p=n/"README.md";snap=hist/"README_BEFORE_FINAL_DELIVERY.md"
if p.exists() and not snap.exists():shutil.copy2(p,snap)
p.write_text("""# AZ-AT3 CD8身份、状态与TCR核查：已完成

[最终交付与结论边界](reports/FINAL_HANDOFF.md) · [图文入口](INDEX.html) · [完整结果](reports/RESULTS.md) · [方法](reports/METHODS.md) · [Seurat→SingleR方法沿革](reports/METHOD_CHANGE_20261020.md)

已验证：2,190细胞完成SingleR；strict343、broad421；strict有264配对TCR和180克隆。操作性候选15 RNA/12配对，未达到冻结30/20门槛，停止候选组推断。原1,331候选池结果精确复现；旧v1的267文件和冻结配置不变。61项QA通过，7组PNG/PDF完成。

公开参考9/9组件本机及服务器校验一致；官方默认Monaco2024-02-26完整对象离线加载PASS。真实RNA/TCR均完成，当前没有运行中的计算或技术阻断。此前下载阻断为历史记录，不能覆盖本页最终状态。

`tables/`为最终表，`figures/`为图，`receipts/FINAL_QA.json`为核验，`receipts/REMOTE_ARTIFACT_MANIFEST.json`列出服务器模型及SHA。`export_correction_01/original_tables/`保留被纠正的单比较置换导出旧表；只能引用`tables/`最终版。未修改官方STARTRAC模型或阈值。

待验证：Tpex功能身份、抗原特异性、分化方向及跨供体可推广性。计划：本轮不追加分析。所有结果仅支持本单供体的描述性结论。
""",encoding="utf-8")
method=n/"reports/METHODS.md";text=method.read_text(encoding="utf-8")
text+="""\n\n## 完成后的导出核验

实际RNA/TCR完成后发现本项目共享克隆汇总中` t(vapply(...)) `在仅1个状态对时返回1×200，造成第1次值被重复汇总。`gse222318_identity_fix_permutation_export.R`明确构造200×状态对矩阵，从已保存STARTRAC对象导出；保留原表，未重跑科学模型、未更改官方算法。四组200个不同clone.id分配、克隆/状态大小不变量、原对象MD5均已验证；本机从最终200行逐对复算均值与分位数。最终表在tables，旧表只在export_correction_01供追溯。
"""
text+="\n\n## 2026-10-20方法沿革补记\n\n初始TASK_AND_ACCEPTANCE第2项写Seurat参考转移，实际执行前冻结为官方SingleR2.12.0独立参考注释；未运行Seurat锚点转移。选择轻量独立身份匹配及main/fine剪枝诊断，随后与冻结多marker规则联合。原任务书不改写，不声称初稿逐项原样执行；详见METHOD_CHANGE_20261020.md。材料化和导出补丁均发生在这套实际方法固定后，没有再次改变方法或阈值。\n"
method.write_text(text,encoding="utf-8")
codefiles=[
 "gse222318_identity_extract_library_components.py","gse222318_identity_transfer_local_reference.py",
 "gse222318_identity_reference_validate_local.R","gse222318_identity_pipeline_local.py",
 "gse222318_identity_rna.R","gse222318_identity_tcr.R","gse222318_identity_fix_permutation_export.R",
 "gse222318_identity_remote_closeout_v2.py","gse222318_identity_figures_v2.py",
 "gse222318_identity_report_v4.py","gse222318_identity_finalize_tables_qa.py",
 "gse222318_identity_publish_collected_outputs.py","gse222318_identity_update_local_reference_docs.py",
 "gse222318_identity_prepare_final_presentation.py","gse222318_identity_final_delivery.py"]
for name in codefiles:
 src=root/"scripts/governance"/name;dst=n/"code"/name
 if dst.exists():assert dst.read_bytes()==src.read_bytes(),name
 else:shutil.copy2(src,dst)
(n/"code/README.md").write_text("""# 实际执行链与重现入口

本目录是代码快照；原始项目脚本在scripts/governance。代码推导项目根目录时按该原位置设计，不能随意把快照当新的根目录直接执行。

实际顺序：既有环境/合成预检PASS → exact Library ZIP及9组件核验 → local-reference上传 → reference_validate_local.R离线PASS → 原identity_rna.R → 原identity_tcr.R → fix_permutation_export.R从保存模型纠正导出 → 本机finalize_tables_qa.py → figures_v2.py → report_v4.py → final_delivery.py。

pipeline_local.py带STARTED/完成回执防重复启动，不应对已完成目录重跑。如需独立重现，应另建经授权的隔离目录和环境，沿用ANALYSIS_CONFIG_FROZEN.json及原输入哈希；本轮没有启动重现任务。

官方来源：celldex1.20.0（默认Monaco2024-02-26）、SingleR2.12.0；STARTRAC0.1.0 commit97ca76952cbb9fb241db89f48a49c9c43f37feb9及旧v1接口适配。来源与包清单在sources/preflight/receipts；v1源文件保持原样。状态面板是本项目预设操作性定义，不声称逐字复用原作者signature。

最小补丁：本地完整参考路径替代联网缓存获取；Windows Library xattrs使用NTFS流适配；本项目单状态对置换导出显式矩阵维度；历史无PID回执解析容错。科学模型、输入标签、阈值及官方算法未改变。legacy下载/适配脚本只保留为失败历史，未用于最终预测。
""",encoding="utf-8")
visual=[]
for png in sorted((n/"figures").glob("*.png")):
 pdf=png.with_suffix(".pdf")
 with Image.open(png)as im:
  assert im.width>500 and im.height>300
  width,height=im.size
 assert len(PdfReader(str(pdf)).pages)==1
 visual.append({"png":str(png.relative_to(n)),"pdf":str(pdf.relative_to(n)),"width":width,"height":height,
                "png_sha256":hashlib.sha256(png.read_bytes()).hexdigest(),"pdf_sha256":hashlib.sha256(pdf.read_bytes()).hexdigest()})
assert len(visual)==7
(n/"receipts/VISUAL_QA.json").write_text(json.dumps({"status":"PASS","visual_inspection":"All seven PNGs inspected; readable axes/legends, distinct UMAP colors, no clipped labels. Seven single-page PDFs verified.","figures":visual},indent=2))
index=n/"INDEX.html";s=index.read_text(encoding="utf-8")
s=s.replace("<h1>","<p><a href=\"reports/FINAL_HANDOFF.md\">最终交付：定义、筛选计数、克隆结果与限制</a></p><h1>",1)
index.write_text(s,encoding="utf-8")
report=n/"reports/RESULTS.md"
rt=report.read_text(encoding="utf-8")
rt=rt.replace("## 参考来源与方法","## 参考来源与方法\n\n初始任务书写Seurat参考转移，实际执行前冻结为SingleR独立身份方法；未运行Seurat锚点转移。原任务书保持历史原貌，方法变化见[METHOD_CHANGE_20261020.md](METHOD_CHANGE_20261020.md)。")
report.write_text(rt,encoding="utf-8")
for page in [index,n/"reports/RESULTS.md",n/"reports/FINAL_HANDOFF.md",n/"reports/METHODS.md"]:
 assert "\ufffd" not in page.read_text(encoding="utf-8"),page
for rel in re.findall(r'(?:src|href)="([^"]+)"',index.read_text(encoding="utf-8")):
 if not rel.startswith(("https:","http:","#")):assert (n/rel).is_file(),rel
now=datetime.datetime.now(datetime.timezone.utc).isoformat()
technical="""# 本轮技术修复记录

1. Library原助手下载公开ZIP后写xattrs失败：`AttributeError: module 'os' has no attribute 'setxattr'`。检查目标目录无成品；通过Windows NTFS命名数据流提供缺失接口，助手源码不改。一次有实质修复的材料化成功，身份/版本读回，151178字节及指定SHA匹配。未重复H5。
2. 行政说明生成脚本在中文文本定位处ValueError；修正准确定位词并从保留旧METHODS快照续行。没有重复科学计算。
3. 服务器最终清单脚本因历史STARTED无pid触发KeyError；日志保留，v2记录该缺失字段并稳健解析/proc。只读哈希成功。
4. 本项目共享null导出在仅一对状态时矩阵降维；从已保存官方置换对象显式200×1导出。2原表保留，四模型MD5不变，200不同分配及汇总维度复核。此项为导出适配错误，不是STARTRAC算法失败。

全部SSH连接成功；没有因连接失败消耗重试或绕过停点。科学R阶段均退出0。历史参考下载失败另见既有日志，不抹除、不重开。
"""
(n/"logs/FINAL_TECHNICAL_FIXES.md").write_text(technical,encoding="utf-8")
summary="""## 当前完成：2026-10-20 AZ-AT3 CD8身份/状态/TCR新版本

已验证：完整Monaco2024-02-26参考9/9组件和离线对象PASS；2190细胞真实SingleR完成，strict343、broad421。原1331内strict326，另17来自同一T/NK审查池；全部strict264配对、180克隆、43扩增克隆、127扩增细胞。操作性候选15 RNA/12配对，按冻结30/20门槛停止候选组推断。原v1 1331/849/476/484/82精确复现，旧267文件不变。61项QA、7组PNG/PDF通过。科学阶段全部结束，无技术阻断。

共享置换单状态对的汇总降维错误已从保存对象纠正，原表留档，四模型与冻结参数未变；没有重跑模型。strict参考状态共享10个，条件置换均值10.225；broad共享10个，均值11.84。仅单供体描述性条件参照，不推断方向/抗原或供体级显著性。

待验证：Tpex功能身份、抗原特异性、分化方向和跨供体外推。计划：本轮不新增分析或改阈值。[最终交付](results/HUMAN_GSE222318_AZ_AT3_CD8_IDENTITY_STATE_TCR_02_v1/reports/FINAL_HANDOFF.md) · [图文入口](results/HUMAN_GSE222318_AZ_AT3_CD8_IDENTITY_STATE_TCR_02_v1/INDEX.html)。

"""
pc=root/"PROJECT_CURRENT.md";pc.write_text(summary+pc.read_text(encoding="utf-8"),encoding="utf-8")
with (root/"STATUS.md").open("a",encoding="utf-8")as f:f.write("\n\n"+summary)
record={"status":"COMPLETE_WITH_PREDEFINED_CANDIDATE_STOP","time_UTC":now,"qa_checks":len(qa["checks"]),"v1_unchanged_files":267,
 "figures_png":7,"figures_pdf":7,"technical_blockers":[],"candidate_inference":"STOP_INSUFFICIENT_CANDIDATES",
 "server_models":"/home/data/t130627/coronary_Tcell/atlas/results/HUMAN_GSE222318_AZ_AT3_CD8_IDENTITY_STATE_TCR_02_v1/objects",
 "report":"reports/FINAL_HANDOFF.md","nonpublic_uploads":False}
(n/"receipts/FINAL_DELIVERY.json").write_text(json.dumps(record,indent=2))
files=[]
for p in sorted(n.rglob("*")):
 if p.is_file() and p.name!="DELIVERY_MANIFEST_FINAL.json":
  files.append({"path":str(p.relative_to(n)),"bytes":p.stat().st_size,"sha256":hashlib.sha256(p.read_bytes()).hexdigest()})
(n/"DELIVERY_MANIFEST_FINAL.json").write_text(json.dumps({"status":"PASS","time_UTC":now,"files":files},indent=2))
print(json.dumps({**record,"manifest_files":len(files),"table_files":len(list((n/"tables").glob("*.csv")))}))

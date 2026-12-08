"""Local administrative closeout, link QA and manifest; no network or scientific run."""
from pathlib import Path
import json,csv,hashlib,shutil,re,datetime
from html.parser import HTMLParser
R=Path(__file__).resolve().parents[2]
T=R/"results/HUMAN_GSE222318_AZ_AT3_RNA_TCR_DOWNSTREAM_01_v1"
# Clean replay entry points retain the exact scientific calls; actual executed versions stay intact.
s=(R/"scripts/governance/gse222318_downstream_t_review.R").read_text()
old='stopifnot(old$status=="FAILED",old$error=="cannot open the connection")\nfile.copy("receipts/RNA_STAGE.json","receipts/RNA_STAGE.initial_closeout_failure.json",overwrite=FALSE)'
new='''stopifnot(old$status %in% c("PASS","FAILED"))
if(old$status=="FAILED"){
 stopifnot(old$error=="cannot open the connection")
 file.copy("receipts/RNA_STAGE.json","receipts/RNA_STAGE.initial_closeout_failure.json",overwrite=FALSE)
}'''
assert old in s
(T/"code/gse222318_downstream_t_review_replay.R").write_text(s.replace(old,new),encoding="utf-8")
s=(R/"scripts/governance/gse222318_downstream_finalize.R").read_text()
(T/"code/gse222318_downstream_finalize_replay.R").write_text(s.replace("gse222318_downstream_finalize_common.R","gse222318_downstream_finalize_common_v2.R"),encoding="utf-8")
# Preserve source download provenance; record current verified usage separately.
qa=json.loads((T/"receipts/INDEPENDENT_LOCAL_QA.json").read_text())
qa["visual_inspection"]={"status":"PASS","method":"Contact sheet of all14 PNG plus full-size key QC, allcell panel, CD8 panel and coverage/expansion inspection.",
                         "evidence":"reports/qa/FIGURE_CONTACT_SHEET.jpg","issues_remaining":[]}
(T/"receipts/INDEPENDENT_LOCAL_QA.json").write_text(json.dumps(qa,indent=2),encoding="utf-8")
class Links(HTMLParser):
    def __init__(self):super().__init__();self.links=[]
    def handle_starttag(self,tag,attrs):
        for k,v in attrs:
            if k in ("href","src"):self.links.append(v)
p=Links();p.feed((T/"INDEX.html").read_text(encoding="utf-8"))
checked=[]
for rel in p.links:
    if rel.startswith(("https:","http:","#")):continue
    ok=(T/rel).is_file();assert ok,rel;checked.append(rel)
for doc in [T/"README.md",T/"reports/RESULTS.md",T/"reports/METHODS.md"]:
    for rel in re.findall(r"\]\(([^)]+)\)",doc.read_text(encoding="utf-8")):
        if rel.startswith(("https:","http:","#")):continue
        assert (doc.parent/rel).exists(),(str(doc),rel)
# User requested current/home status update; preserve old administrative versions.
text="""## 当前完成：2026-10-20 AZ-AT3 RNA+TCR下游，本机核验PASS

已验证：36,601基因×6,030原RNA，QC4,711，DoubletFinder主singlet4,484。宽T/NK/混合复核池2,190，最终操作性CD8富集1,331；可靠配对849，476个精确TRA+TRB克隆，111个扩增克隆/484细胞，82个跨RNA状态克隆，最大35细胞。四状态C0_GZMB_GNLY512、C1_CISH_TNF434、C2_TNFRSF9_PDCD1为357、C3_Cycling28。

TCF7检出348细胞，232配对/170克隆，其中51克隆跨状态。未定义可靠独立stem-like/Tpex簇，不把C2活化/检查点状态当作已证实耗竭，不推断克隆共享方向或抗原。无可靠配对的482个CD8富集细胞保留RNA分母；双α纳入、多β仅排除配对主分析。

已验证：194项本机数值/完整性检查PASS；14对PNG/PDF检查通过；45原冻结文件、81官方源码文件SHA不变，远端关键VDJ3文件SHA不变。Seurat5.5.1、DoubletFinder2.0.6、STARTRAC0.1.0，官方源码和最小接口改动均留痕；没有重跑RNA模型。原VDJ Q30限制保留，单供体不作疾病组推断。

待验证：stem-like/Tpex身份、功能耗竭、抗原特异性、分化/迁移方向及跨供体推广。计划：本轮交付后停止，不自动启动新样本/新模型。本机报告已保存，未上传至Library或其他服务。

[本机可读报告](results/HUMAN_GSE222318_AZ_AT3_RNA_TCR_DOWNSTREAM_01_v1/INDEX.html) · [完整结果](results/HUMAN_GSE222318_AZ_AT3_RNA_TCR_DOWNSTREAM_01_v1/reports/RESULTS.md) · [方法](results/HUMAN_GSE222318_AZ_AT3_RNA_TCR_DOWNSTREAM_01_v1/reports/METHODS.md)。状态：EXECUTION COMPLETE / LOCAL QC PASS / AWAITING CONTROLLER REVIEW。

"""
for name in ["PROJECT_CURRENT.md","README.md"]:
    dst=T/"receipts"/(name+".before_final_closeout")
    if not dst.exists():shutil.copy2(R/name,dst)
cur=R/"PROJECT_CURRENT.md"
body=cur.read_text(encoding="utf-8-sig")
if not body.startswith(text):cur.write_text(text+body,encoding="utf-8")
status=R/"STATUS.md"
with status.open("a",encoding="utf-8") as h:h.write("\n\n"+text)
readme=R/"README.md";body=readme.read_text(encoding="utf-8-sig")
notice="""**最新完成（2026-10-20）：AZ-AT3单样本RNA+TCR下游。** [可读报告](results/HUMAN_GSE222318_AZ_AT3_RNA_TCR_DOWNSTREAM_01_v1/INDEX.html)：CD8富集1331、可靠配对849、476克隆；共享不等同分化方向，未定义可靠Tpex簇。最终本机核验PASS，待统筹审阅。具体证据、限制与当前状态见[PROJECT_CURRENT.md](PROJECT_CURRENT.md)。未上传文件。

"""
if notice not in body:body=body.replace("## 当前入口\n\n","## 当前入口\n\n"+notice,1)
readme.write_text(body,encoding="utf-8")
(T/"receipts/REPORT_LINK_QA.json").write_text(json.dumps({"status":"PASS","html_local_links":len(checked),
    "markdown_links_checked":True,"browser_file_QA_used":False,"uploads_performed":False},indent=2))
shutil.copy2(Path(__file__),T/"code"/Path(__file__).name)
manifest=[]
for folder in ["code","tables","figures","reports","receipts"]:
    for f in sorted((T/folder).rglob("*")):
        if f.is_file() and not f.name.endswith(".before_final_closeout"):
            manifest.append({"path":str(f.relative_to(T)),"bytes":f.stat().st_size,"sha256":hashlib.sha256(f.read_bytes()).hexdigest()})
for f in [T/"INDEX.html",T/"README.md",T/"RUN_CONFIG.json"]:
    manifest.append({"path":str(f.relative_to(T)),"bytes":f.stat().st_size,"sha256":hashlib.sha256(f.read_bytes()).hexdigest()})
(T/"LOCAL_DELIVERABLE_MANIFEST.json").write_text(json.dumps({"status":"PASS","time":datetime.datetime.now(datetime.timezone.utc).isoformat(),
   "scope":"Local final deliverables; external upload none; original/download/transport provenance retained separately",
   "files":manifest},indent=2),encoding="utf-8")
print(json.dumps({"status":"LOCAL_CLOSEOUT_COMPLETE","files":len(manifest),"html_links":len(checked),"current_status_updated":True}))

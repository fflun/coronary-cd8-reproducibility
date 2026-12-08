"""Close bounded local annotation audit; preserve v1 numerical outputs."""
from pathlib import Path
import csv,json,hashlib,datetime,statistics,shutil
R=Path(__file__).resolve().parents[2]
T=R/"results/HUMAN_GSE222318_AZ_AT3_RNA_TCR_DOWNSTREAM_01_v1";O=T/"annotation_review_02"
def rd(p):return list(csv.DictReader(p.open(encoding="utf-8-sig")))
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def md(head,rr):
    return "| "+" | ".join(head)+" |\n| "+" | ".join("---" for _ in head)+" |\n"+"\n".join("| "+" | ".join(map(str,x))+" |" for x in rr)
manifest=json.loads((T/"LOCAL_DELIVERABLE_MANIFEST.json").read_text())
preserve=[{"path":x["path"],"expected":x["sha256"],"actual":sha(T/x["path"])} for x in manifest["files"]]
assert all(x["actual"]==x["expected"] for x in preserve)
(O/"receipts/V1_BEFORE_REVIEW_PRESERVATION.json").write_text(json.dumps({"status":"PASS","files":preserve},indent=2))
raw=rd(O/"tables/MARKER_COUNTS_EXTENDED.csv")
flags=rd(O/"tables/CELL_MARKER_EVIDENCE_FLAGS.csv")
patterns=rd(O/"tables/STATE_MULTIMARKER_PATTERNS.csv")
states=sorted({x["CD8_state"] for x in raw});summary=[];border=[]
for s in states:
    a=[x for x in raw if x["CD8_state"]==s]
    cd4only=[x for x in a if int(x["CD4"])>0 and int(x["CD8A"])==int(x["CD8B"])==0]
    supported=[x for x in cd4only if any(int(x[g])>0 for g in ["CD40LG","GATA3","ZBTB7B"])]
    p=next(x for x in patterns if x["state"]==s)
    summary.append(dict(state=s,cells=len(a),CD8AB_both=int(p["CD8A_CD8B_codetected"]),
        CD8A_or_B=int(p["CD8A_or_CD8B_detected"]),CD4_without_CD8AB=len(cd4only),
        CD4_without_CD8AB_and_additional_marker=len(supported),
        paired_among_CD4_without_CD8AB=sum(x["paired_primary"].lower()=="true" for x in cd4only),
        TRDC_TRGC_codetected=int(p["TRDC_TRGC_codetected"]),
        median_UMI=statistics.median(float(x["nCount_RNA"]) for x in a),
        median_features=statistics.median(float(x["nFeature_RNA"]) for x in a)))
    for x in cd4only:
        border.append({k:x[k] for k in ["cell","CD8_state","paired_primary","paired_clone_id","CD3D","CD3E","TRAC",
                                      "CD8A","CD8B","CD4","CD40LG","GATA3","ZBTB7B","TRDC","TRGC1","TRGC2"]})
for name,data in [("ANNOTATION_EVIDENCE_SUMMARY.csv",summary),("CD4_SIGNAL_WITHOUT_CD8_DETECTION.csv",border)]:
    with (O/"tables"/name).open("w",newline="",encoding="utf-8") as f:
        w=csv.DictWriter(f,fieldnames=list(data[0]));w.writeheader();w.writerows(data)
# Internal reference comparison only: same sample T-pool cluster2 is CD4-like, not independent validation.
reference=[]
for prefix,wanted,label in [("T_SUBSET",["2"],"same-sample CD4-like reference"),
                             ("CD8_SUBSET",["0","1","2","3"],"v1 candidate state")]:
    for x in rd(T/"tables"/(prefix+"_PANEL.csv")):
        if x["id"] in wanted and x["features.plot"] in ["CD3D","CD3E","TRAC","CD8A","CD8B","CD4","IL7R","TCF7","CCR7","FOXP3","IL2RA","CTLA4"]:
            reference.append(dict(source=prefix+"_PANEL.csv",cluster=x["id"],role=label,gene=x["features.plot"],
                                  detected_percent=x["pct.exp"],Seurat_average=x["avg.exp"]))
with (O/"tables/INTERNAL_REFERENCE_COMPARISON.csv").open("w",newline="",encoding="utf-8") as f:
    w=csv.DictWriter(f,fieldnames=list(reference[0]));w.writeheader();w.writerows(reference)
tab=md(["状态","N","CD8A/B共同检出","CD8A或B检出","CD4检出/CD8AB未检出","并有额外marker","TRDC/TRGC共同检出","UMI中位数"],
 [[x["state"],x["cells"],x["CD8AB_both"],x["CD8A_or_B"],x["CD4_without_CD8AB"],x["CD4_without_CD8AB_and_additional_marker"],
    x["TRDC_TRGC_codetected"],x["median_UMI"]] for x in summary])
report=f"""# AZ-AT3 必要注释核验：收口说明

2026-10-20。本次是已授权单样本任务的有边界补充核验，保留v1所有数值与标签。状态：**核验完成；不能确认1331全部为高可靠CD8；不能确认独立可信stem-like/Tpex群。**

## 核验回答了什么

v1的1,331是操作性“CD8富集候选池”，不是高纯度CD8真值。C1存在实质CD4样混入疑点，C3为小型增殖T细胞群且身份混合不能排除。C0/C2的群体CD8支持较强，但也不是每个细胞都被验证为CD8。**476克隆、82个跨状态克隆只适用于这个既有候选池，不能包装成可靠干样CD8—耗竭CD8共享。**

本次没有新增细胞类型模型、外部参考映射、过滤或重分群，没有改变DoubletFinder、RNA QC、配对规则或v1状态标签。不是为了找出干样群而尝试新的分辨率、打分阈值或基因集。

## 方法与证据来源

复用v1官方Seurat工作流已经生成的多marker面板、cluster marker、metadata、TCF7共同检出及TCR成员表。T_SUBSET cluster2作为同一样本内的CD4样对照：CD3D/E检出72.9/91.8%，CD4 41.0%，CD8A/B 7.2/5.5%，IL7R91.6%；它提供内部对照，不是独立参考验证。原工具版本、许可和方法原文见[主方法说明](../reports/METHODS.md)。

为检验C1/C3疑点，从本机已有且SHA一致的原矩阵做一次流式读取，只取冻结1,331列和52个预列marker；没有重新建立表达模型。新增marker含CD40LG、ZBTB7B、RUNX3、GATA3、FOXP3/IL2RA/CTLA4、TRBC/TRGC/TRDV、MAL/CCR4/CCR6等。所有52项存在；已有26marker×1331=34,606个计数逐值重核一致。规范化描述值沿用log1p(CP10K)，没有做新P值检验。

下表的count>0均是**检测证据旗标**，不是CD8/干样筛选门。CD40LG、GATA3、ZBTB7B共同记录为额外支持或歧义信息，不把任一基因当专一谱系真值。原始计数和逐细胞名单全部保存。

{tab}

## C1与C3判定

- C1的434细胞中208共同检出CD8A/B，289至少检出其中之一，说明有明显CD8成分；同时41检出CD4，其中37未检出CD8A/B，24还检出CD40LG、GATA3或ZBTB7B至少之一。CD4/CD40LG共同检出14、CD4/GATA3共同检出13。C1应保留为**混合/身份未完全解决的T细胞状态**，不能全簇作为高可靠CD8证据。
- C3的28细胞中16共同检出CD8A/B、18至少检出其一，但4检出CD4且未检出CD8A/B，其中3有额外marker；2细胞共同检出TRDC及TRGC。其增殖程序明确，CD8纯度不明确。不得以“cycling CD8”简写掩盖混合身份。
- C1的UMI中位数2933.5低于C0的4209.5及C2的3916，部分未检出可受稀疏度影响；C3中位数8803.5也不能消除其矛盾谱系信号。数据无法为每个未检出细胞区分dropout、真实非表达和混入。
- 不据此机械剔除“CD4阳性”或“CD8未检出”细胞：这会引入新的单基因/检测深度门，并偏置后续克隆分母。也不以TCR配对成功反向证明CD8身份，因为配对αβ链不能区分CD4与CD8。

## naive/memory、TCF7候选与活化/耗竭

TCF7检出139/512、114/434、88/357、7/28，分散在四状态，无独立TCF7富集簇。C0 IL7R71.7%，TCF7/LEF1/CCR7分别27.1/15.6/16.8%，但伴GZMB/GNLY和激活/应激特征，不能直接定为初始细胞；C3 CCR7/SELL相对较高，但只有28细胞且是增殖/混合群，不能改称naive/stem-like。

TCF7+LEF1+CCR7共同检出总16细胞；TCF7+PDCD1+TOX共同检出总12细胞。**16和12均不是已确认memory或Tpex细胞数。** 共同检出还受RNA稀疏和谱系歧义限制，不能用这几个基因给出新的候选标签。

C2中PDCD1/TOX检出30.5/28.3%，CTLA4 10.9%、LAG3 34.7%，但HAVCR2仅3.6%，CXCL13和ENTPD1在该状态未检出；结合TNFRSF9/CRTAM富集，更稳妥保留“活化/检查点相关程序”。未检出也不等于耗竭不存在；本数据没有功能性耗竭证据。FOS/JUN/HSPA1A差异同样提示状态有即时激活/应激成分的可能。

因此，本轮**不建立独立可信stem-like/Tpex群，也不把C2改称已验证耗竭群**。原TCF7检出克隆共享表仅作为观察记录：232配对细胞、170克隆、51跨状态；它不能修复CD8身份歧义，更不能提供方向或抗原结论。

## 相对v1的变化与停止点

| 项目 | 本次变化 |
| --- | --- |
| 原始输入、QC、DoubletFinder、分群、TCR链/克隆定义 | 0变化 |
| v1的1331细胞、476克隆、82共享及图表 | 数值和标签原样保留 |
| 新增计算 | 一次52marker的本地行列提取；描述性共检出计数，无新模型/P值 |
| 解释强度 | 明确1331不是可靠纯CD8真值；C1/C3存在未解决混入，不能作为干样—耗竭主证据 |
| stem-like/Tpex结果 | 无法确认；不制造独立群 |
| 外部参考注释 | 未运行，不声称已获得reference-based身份确认 |
| 后续 | 本轮核验收口，无过滤/重聚类/循环试参；如要高纯CD8主结论，需另行固定可靠参考或正交身份验证后再定义新的主分析版本 |

技术阻断：无。科学限制：凭本轮RNA与现成参考不足以确认全部候选的CD8身份或独立Tpex群。没有未确认的远端运行，没有上传数据；此核验全部在本机完成。

文件：[状态证据汇总](tables/ANNOTATION_EVIDENCE_SUMMARY.csv)、[逐细胞疑点名单](tables/CD4_SIGNAL_WITHOUT_CD8_DETECTION.csv)、[52marker原始计数](tables/MARKER_COUNTS_EXTENDED.csv)、[内部参考对照](tables/INTERNAL_REFERENCE_COMPARISON.csv)、[提取/逐值回执](receipts/EXTRACTION_COMPLETE.json)。
"""
(O/"ANNOTATION_AUDIT.md").write_text(report,encoding="utf-8")
for name in ["gse222318_downstream_annotation_audit.py","gse222318_downstream_annotation_closeout.py"]:
    shutil.copy2(R/"scripts/governance"/name,O/"code"/name)
# Administrative front page revisions only; preserve both bytes and hashes.
changes=[]
for name in ["INDEX.html","README.md"]:
    p=T/name;before=p.read_bytes();backup=O/"receipts"/(name+".before_annotation_notice")
    backup.write_bytes(before)
    if name=="INDEX.html":
        text=before.decode("utf-8");notice='<section class="notice"><h2>注释复核已收口：不是高纯CD8/Tpex结论</h2><p>C1和C3有未解决的谱系混入；1331及其476克隆/82跨状态共享仍是v1候选池统计，不能称干样—耗竭CD8共享。未过滤、重分群或改阈值。</p><a href="annotation_review_02/ANNOTATION_AUDIT.md">阅读52-marker逐细胞注释核验与停止点</a></section>'
        anchor='<p><a href="reports/RESULTS.md">'
        assert anchor in text;text=text.replace(anchor,notice+anchor,1)
    else:
        text=before.decode("utf-8");text=text.replace("\n\n","\n\n**后续必要注释核验已完成：** [ANNOTATION_AUDIT.md](annotation_review_02/ANNOTATION_AUDIT.md)。C1/C3混入未解决，v1为CD8富集候选池；没有确认独立stem-like/Tpex群，未改v1数值或标签。\n\n",1)
    p.write_text(text,encoding="utf-8")
    changes.append({"path":name,"before":hashlib.sha256(before).hexdigest(),"after":sha(p),"change":"Administrative annotation-review notice only"})
after=[]
for x in manifest["files"]:
    if x["path"] in ["INDEX.html","README.md"]:continue
    actual=sha(T/x["path"]);assert actual==x["sha256"],x["path"];after.append(x["path"])
(O/"receipts/V1_PRESERVATION_AND_ADMIN_CHANGES.json").write_text(json.dumps({"status":"PASS","unchanged_files":after,"administrative_changes":changes},indent=2))
note="""## 当前收口：2026-10-20 AZ-AT3必要注释核验完成，纯CD8/Tpex身份不能确认

已验证：v1计算数值与标签保留。仅本机一次提取52marker，26×1331=34,606既有计数逐值一致，无新模型/过滤/重分群。C1中37/434检出CD4而未检出CD8A/B，其中24有额外CD40LG/GATA3/ZBTB7B检出；C3相应4/28及3。C1/C3不能作为整簇高可靠CD8。1331、476克隆、82跨状态共享是操作性候选池统计，不是干样—耗竭CD8共享。

无法确认独立可信stem-like/Tpex群：TCF7分散，naive/memory及检查点共同检出不构成完整身份；C2保留活化/检查点程序解释，不称已验证耗竭。原VDJ Q30、单供体、配对选择和稀疏表达限制继续保留。

本轮核验收口，无技术阻断、无新模型/上传/未确认远端运行；科学身份限制仍在。进一步高纯CD8主分析需另行固定可靠参考或正交验证，不自动追加试参。

[注释核验](results/HUMAN_GSE222318_AZ_AT3_RNA_TCR_DOWNSTREAM_01_v1/annotation_review_02/ANNOTATION_AUDIT.md) · [v1本机结果入口](results/HUMAN_GSE222318_AZ_AT3_RNA_TCR_DOWNSTREAM_01_v1/INDEX.html)。状态：ANNOTATION REVIEW COMPLETE / IDENTITY LIMITATION RETAINED / NO CONFIRMED TPEX / STOPPED。

"""
for name in ["PROJECT_CURRENT.md","README.md"]:
    p=R/name;backup=O/"receipts"/(name+".project.before_review_closeout");shutil.copy2(p,backup)
    body=p.read_text(encoding="utf-8-sig")
    if name=="PROJECT_CURRENT.md":body=note+body
    else:
        notice="**AZ-AT3注释核验更新：** [52-marker核验](results/HUMAN_GSE222318_AZ_AT3_RNA_TCR_DOWNSTREAM_01_v1/annotation_review_02/ANNOTATION_AUDIT.md)确认C1/C3有未解决混入；1331为候选池，不能视高纯CD8，未确认独立Tpex群。原数值保留，核验已停止。\n\n"
        body=body.replace("## 当前入口\n\n","## 当前入口\n\n"+notice,1)
    p.write_text(body,encoding="utf-8")
with (R/"STATUS.md").open("a",encoding="utf-8") as f:f.write("\n\n"+note)
(O/"receipts/CLOSEOUT.json").write_text(json.dumps({"status":"COMPLETE","models_fit":0,"cells_filtered":0,"labels_changed":0,
       "v1_numeric_files_unchanged":True,"independent_stemlike_Tpex":"NOT_CONFIRMED",
       "all1331_reliable_CD8":"NOT_CONFIRMED","technical_blocker":None,"uploads":0},indent=2))
files=[]
for p in sorted(O.rglob("*")):
    if p.is_file():files.append({"path":str(p.relative_to(O)),"bytes":p.stat().st_size,"sha256":sha(p)})
(O/"MANIFEST.json").write_text(json.dumps({"status":"PASS","files":files,"time":datetime.datetime.now(datetime.timezone.utc).isoformat()},indent=2))
print(json.dumps({"status":"ANNOTATION_REVIEW_CLOSED","summary":summary,"v1_files_unchanged":len(after),"admin_changes":len(changes)}))

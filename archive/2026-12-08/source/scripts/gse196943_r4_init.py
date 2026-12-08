from pathlib import Path
import json,hashlib,shutil,datetime
R=Path(__file__).resolve().parents[1];B=R/'results/HUMAN_CD8_GSE196943_VALIDATION_01_v1';D=B/'R4';P=B/'R3'
def sha(p):
 with p.open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def save(p,x):p.write_text(json.dumps(x,ensure_ascii=False,indent=2),encoding='utf-8')
D.mkdir(exist_ok=False)
for n in ['inputs','code','receipts','reports','tables','figures','administrative_before']:(D/n).mkdir()
for n in ['AGENTS.md','PROJECT_CURRENT.md','STATUS.md']:shutil.copy2(R/n,D/'administrative_before'/n)
sources=['tables/annotation_members.csv','remote/cd8/marker_counts.csv.gz','remote/cd8/marker_logdata.csv.gz','remote/cd8/canonical_by_cluster.csv','remote/cd8/canonical_by_cluster_patient.csv.gz','remote/cd8/top50_descriptive_markers.csv','tables/reference_evidence_patient_cluster.csv','tables/layered_cluster_review.csv','tables/all_original_cells_R3_ledger.csv','receipts/ANNOTATION_SOURCE_REFERENCES.json','local_retention/receipts/COMPLETE.json','inputs/CONFIG.json']
inputs=[]
for rel in sources:
 p=P/rel;inputs.append(dict(path=str(p.relative_to(R)),bytes=p.stat().st_size,sha256=sha(p)))
for rel in ['results/HUMAN_CD8_GSE196943_VALIDATION_01_v1/R2/code/frozen_ab_core.py','results/HUMAN_CD8_GSE196943_VALIDATION_01_v1/R2/receipts/AB_PREFLIGHT.json','scripts/atlas/HUMAN_GSE246315_FROZEN_RULE_TRANSFER_01.py']:
 p=R/rel;inputs.append(dict(path=rel,bytes=p.stat().st_size,sha256=sha(p)));shutil.copy2(p,D/'code'/p.name)
save(D/'inputs/FROZEN_INPUTS.json',inputs)
save(D/'receipts/AUTHORIZATION.json',dict(time_UTC=datetime.datetime.now(datetime.timezone.utc).isoformat(),user='可以继续',sentinel='Sentinel_1c03c850110c8191bccddb8175e9b66c',source_thread='01a14ab6-71eb-7374-b8cf-81837632b02c',scope='Patient/state member adjudication; frozen AB readiness once final accepted CD8 entry fixed; stop this cohort as current primary validation if not supported',no_new_clustering=True,no_DE_GSEA=True,no_new_thresholds=True))
criteria='''# R4判读标准：先于任何真实AB计数和IFN结果固定

使用R3现成发表宽CD8标签、主res0.4群及0.2/0.6证据；只作患者×现成群和原有疑点的描述性汇总。不读IFN结果、不重分群、不增加classifier、不新增marker数值门。R3检测旗标只是复核单元，不自动当作生物学阴性或确定身份。

身份三类：INCLUDE为作者宽CD8且群体TCR/CD3、CD8A/B及相对CD4/其他谱系共同支持的常规CD8 RNA相容成员；不要求每个细胞每个marker检出，不以患者集中或检测深度单独判定。EXCLUDE表示本轮纯常规CD8入口不适用（例如持续的多谱系混合），不是宣称已证实doublet或从原数据删除。PENDING为受体谱系冲突/非经典T联合证据或低谱系记忆信号仍不能明确的成员，具体缺项列账。先看188原非经典疑点和621局部未决的实际多marker分布，再决定各复核单元；不得把旧旗标机械变成纯化门。

记忆参照另判：INCLUDE要求在患者局部状态的T/CD8身份可靠基础上，有成组的TCF7/LEF1/CCR7/SELL、IL7R/LTB/MAL/BCL2早期/归巢记忆证据，并与GZMB/FGFBP2/GNLY/PRF1终末/细胞毒程序相区别；不要求同一cluster跨患者，也不要求所有marker每细胞阳性。仅IL7R/GZMK、孤立SELL、单个TCF7或为满足配对数而扩大背景，均不足。EXCLUDE为既有完整状态证据明确偏效应/细胞毒、不符合本轮naive/Tcm样相近背景；不能由此推断其无记忆能力。PENDING为早期记忆与其他状态混合，或身份本身未闭合，无法在不新增分群/阈值情况下确定具体参照成员。不得强造参照。

依据沿用R3已核查来源：Szabo等人T细胞单细胞图谱（10.1038/s41467-019-12464-3），Sallusto等CCR7记忆研究（10.1038/35005534），跨年龄人免疫scRNA/TCR研究（10.1038/s41590-024-02059-6）；来源读取限制沿R3记载。上述仅支持多marker与状态区分，不把RNA标签当功能Tcm、干性或Tpex证明。

最终标准化入口是本轮证据明确的INCLUDE成员全集，EXCLUDE与PENDING不混入；待决不当作确定阴性。该受限入口边界与成员SHA必须在真实AB前固定，涵盖所有本轮明确纳入患者与状态，不在记忆子集定标。原函数cell-weighted ddof1、患者全入口type7分位数与5/10/6、df≥5不变。只运行一次真实AB；若参照未建立，报告全入口真实A/B但正式参照与配对NA，不能用全CD8的C+U替代参照。人数不足与成员证据不足分别说明。

本轮必须给出有限终态：若既有资料无法支持可比参照，则不再把该队列作为当前这项验证的主队列，不自动继续改名/调参/扩分群；已确定细胞和代码保全供其他经授权用途。\n'''
(D/'reports/ANNOTATION_CRITERIA.md').write_text(criteria,encoding='utf-8')
save(D/'receipts/CRITERIA_FREEZE.json',dict(time_UTC=datetime.datetime.now(datetime.timezone.utc).isoformat(),sha256=sha(D/'reports/ANNOTATION_CRITERIA.md'),AB_runs=0,IFN_results_read=False))
note='''## 当前执行：2026-10-19 HUMAN-CD8-GSE196943-VALIDATION-01 R4\n\n- 用户明确“可以继续”：授权基于R3逐患者记忆参照/身份判定及原AB配对就绪；不重合并或分群、不做DE/GSEA。\n- 已冻结本轮多marker身份与参照三类判读原则，输入哈希和授权存R4；先复用现成表图，必要最小描述性汇总。本轮须给适用性终态，不无限修复追结果。\n- [判读标准](results/HUMAN_CD8_GSE196943_VALIDATION_01_v1/R4/reports/ANNOTATION_CRITERIA.md)。科学身份/参照及配对结果待本轮判定，不沿用R3全formal_entry NA为预设结论。\n\n'''
for name in ['PROJECT_CURRENT.md','STATUS.md']:
 p=R/name;old=p.read_text(encoding='utf-8-sig');p.write_text(note+old if name.startswith('PROJECT') else old+'\n'+note,encoding='utf-8')
print('R4 initialized; qualitative criteria frozen; no AB/IFN read')

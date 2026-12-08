from pathlib import Path
import json,shutil,hashlib,datetime
ROOT=Path(__file__).resolve().parents[2];RUN=ROOT/'results/LUO_UPSTREAM_SENSITIVITY_v1/run01';R=ROOT/'reports/上游PC与SCT_RPCA对照_20261023_v1';D=RUN/'remote'
qa=json.loads((RUN/'validation_receipt.json').read_text(encoding='utf-8'));fig=json.loads((RUN/'figure_qa_receipt.json').read_text(encoding='utf-8'))
assert qa['status']=='VALIDATION_PASS' and fig['status']=='FIGURE_QA_PASS'
assert json.loads((D/'diagnostic_complete.json').read_text())['status']=='DIAGNOSTIC_COMPLETE'
snapshot=RUN/'administrative_closeout_before';snapshot.mkdir(exist_ok=False)
for n in ['PROJECT_CURRENT.md','STATUS.md']:shutil.copy2(ROOT/n,snapshot/n)
current='''## 当前交付：2026-10-23 固定细胞PC与SCT/RPCA上游对照完成

用户授权的LUO_UPSTREAM_SENSITIVITY_v1/run01已完成。先以模拟数据通过环境预检，再固定16,323细胞/13,777基因/49 sample_batch/5来源运行9组上游及UMAP。样本级Harmony30/40/50、来源级Harmony、LN/RPCA和SCT/RPCA30/40/50均完成；SCT/RPCA锚点固定30维、返回50维，保留最小48细胞来源，没有冒称逐样本RPCA。原细胞入口、注释、counts及父RDS保留，旧结果未替换。

已验证：前30维重算完全复现原分群/邻域；基线UMAP Procrustes差5.36e-15。Harmony30/40/50为13/13/11簇，SCT三组17/19/18簇，主体仍相连。样本→来源Harmony使同sample_batch近邻8.12%→39.43%；LN/RPCA→SCT/RPCA30的k20邻居重叠13.42%，但同时改变归一化、特征及其可用性。marker批次相关中位数：样本Harmony30/40/50=0.649/0.662/0.681，SCT30/40/50=0.535/0.533/0.529。SCT有来源混合、部分深度关联及二维保真度改善，不能说所有方面更差；没有全面优于现有样本Harmony的证据。

TCF7/LEF1/CCR7程序仍存在：Harmony40/50的C6保留原C7的94.49%/95.40%，新群约96%来自同一来源。不是正式干细胞样身份认证。SCT候选HVG2000中实际全局PCA用1731，缺少共同特征的269个包括CCR7、MKI67等；原始RNA未删除。原生nb_offset拟合有中间迭代/NaN警告，最终模型回归系数和残差/PCA/RPCA通过有限性检查；不声称每个中间优化均收敛。

交付：9组UMAP、486组内指标、全部基因/45 marker批次效应、6PNG+6PDF及报告；149个远端导出逐文件SHA通过，658项身份/哈希/数值/marker/链接核验通过，全部6PNG目视与PDF结构可读性检查通过。HTML只核验本地链接/结构，未声称浏览器实测。复用私有环境，4CPU/24GiB，UMAP双worker各单线程；未升级共享环境。

[对照图与结果入口](reports/上游PC与SCT_RPCA对照_20261023_v1/00_对照结果入口.html) · [结论与证据](reports/上游PC与SCT_RPCA对照_20261023_v1/结论与证据.md) · [设计与参数](reports/上游PC与SCT_RPCA对照_20261023_v1/分析设计与参数.md)。

待验证：特定群的跨来源/独立供者稳定性、正式生物身份，以及连续状态与剩余技术结构各自贡献。不能称与罗论文零差别复现或已证明样本质量差。建议保留按sample_batch Harmony主线，40/50PC作敏感性结果，SCT/RPCA保留独立对照；下一步优先解释跨PC稳定的多marker程序和来源支持。这是建议，不自动重注释、合簇、换主图或启动新分析；本次授权工作已交付。

'''
p=ROOT/'PROJECT_CURRENT.md';s=p.read_text(encoding='utf-8');boundary='## 当前交付：2026-10-23 罗论文分离原因诊断完成';assert boundary in s
p.write_text(current+s[s.index(boundary):],encoding='utf-8')
with (ROOT/'STATUS.md').open('a',encoding='utf-8') as f:f.write('\n\n## 2026-10-23 LUO_UPSTREAM_SENSITIVITY_v1 完成交付\n\n环境预检、9组真实上游/UMAP、SCT模型/实际特征核查、486组内指标及原始RNA marker一致性完成，正式阶段exit=0。全16,323细胞和旧结果保留；PC增加与SCT未使主体普遍分岛。整合单位及归一化/特征流程均明显影响邻域；不把它们混作单一算法效应。SCT来源混合/部分深度关联有改善，但面板批次相关低于样本Harmony，不自动替换主结果。6PNG+6PDF/报告，149远端导出SHA与658项核验通过；图件已目视，HTML仅链接/结构核验。最终解释及建议见PROJECT_CURRENT顶部与独立报告。\n')
with (R/'结论与证据.md').open('a',encoding='utf-8') as f:f.write('\n\n交付验收：149个远端导出SHA核对通过；658项身份、数值、marker汇总与链接核对通过。6张PNG均已目视核查，6张PDF页数/文本可读性通过。HTML为本地链接/结构核验，未声称浏览器界面实测。仅本地交付核验遇到缺少sklearn和默认文本编码问题，已通过原始列联表独立重建及显式UTF-8修复；正式科学环境与计算未受影响，没有重跑科学任务。\n')
repair=RUN/'local_validation_repair.json';item=json.loads(repair.read_text());item['additional_local_issue']='Figure receipt read used platform GBK default for UTF-8 JSON; changed to explicit UTF-8. Figure/numerical artifacts unchanged.';repair.write_text(json.dumps(item,indent=2))
files=list((ROOT/'scripts/luo_sensitivity_v1').glob('*.py'))+list((ROOT/'scripts/luo_sensitivity_v1').glob('*.R'))+list(R.glob('*'))+list((ROOT/'results/figures/LUO_UPSTREAM_SENSITIVITY_v1').glob('*'))+list((ROOT/'results/tables/LUO_UPSTREAM_SENSITIVITY_v1').glob('*'))
manifest=[dict(path=str(p.resolve()),bytes=p.stat().st_size,sha256=hashlib.sha256(p.read_bytes()).hexdigest()) for p in files if p.is_file()]
(RUN/'delivery_manifest.json').write_text(json.dumps(manifest,ensure_ascii=False,indent=2),encoding='utf-8')
(RUN/'delivery_complete.json').write_text(json.dumps(dict(status='DELIVERED',time=datetime.datetime.now().isoformat(),cells=16323,branches=9,figures_png=6,figures_pdf=6,remote_exports=149,validation_checks=qa['checks'],old_results_preserved=True,automatic_followup_analysis=False,entry=str((R/'00_对照结果入口.html').resolve())),ensure_ascii=False,indent=2),encoding='utf-8')
print('DELIVERED')

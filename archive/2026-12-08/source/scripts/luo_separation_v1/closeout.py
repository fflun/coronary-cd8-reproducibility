from pathlib import Path
import json,shutil,hashlib,datetime
ROOT=Path(__file__).resolve().parents[2];RUN=ROOT/'results/LUO_SEPARATION_DIAG_v1/run01';R=ROOT/'reports/罗论文分离原因诊断_20261023_v1'
qa=json.loads((R/'交付核验回执.json').read_text(encoding='utf-8'));assert qa['status']=='DELIVERY_QA_PASS'
snap=RUN/'administrative_before_closeout';snap.mkdir(exist_ok=False)
for n in ['PROJECT_CURRENT.md','STATUS.md']:shutil.copy2(ROOT/n,snap/n)
p=ROOT/'PROJECT_CURRENT.md';old=p.read_text(encoding='utf-8');assert old.startswith('## 当前执行：2026-10-23 罗论文分离原因诊断')
remaining=old[old.index('## 当前交付：2026-10-23 罗论文方法独立上游重算完成'):]
new='''## 当前交付：2026-10-23 罗论文分离原因诊断完成

LUO_SEPARATION_DIAG_v1/run01已完成用户授权的受控诊断。复用私有环境，真实数据前完成六组合成UMAP/双进程和R样本聚合独立预检；预检与正式计算exit=0。固定16,323个KEEP CD8细胞、13簇标签；全部5来源和49 sample_batch内部指标、8对相邻簇描述性marker、6组全局及32个子集UMAP已完成。未重分群、换名单或覆盖旧结果；4CPU/24GiB，双UMAP worker各单线程。

已验证：PCA→Harmony精确欧氏k20邻居重叠21.52%，同来源邻居99.10%→83.83%、同sample_batch52.31%→8.12%；固定标签高维轮廓系数0.0281→0.0528。36个可计算sample_batch内部轮廓系数中位数0.0467→0.0534；21升15降。min.dist0.3→0使二维轮廓系数0.2582→0.3363、同簇近邻79.73%→83.61%，主体仍相邻；n15/30/50没有全面分成孤岛。C1–C3、C2–C5的37-marker面板分别1、0个通过预定描述条件，但全基因仍有差异。来源不平衡、固定标签依赖Harmony图、未解析供者身份、样本子集沿用全局PCA等限制均写入报告。

解释边界：不是“罗论文零差别复现”；输入队列、入口/QC、版本、未报告数值和顺序均不能声称严格一致。Harmony大幅改变来源/样本相关结构，UMAP几何参数影响紧致度，但本轮不能唯一归因于真实连续状态、特征选择限制或部分过校正，也不能判定样本质量差。文献定向核验完成，另一个实验室公开代码入口不等于罗论文代码。

交付：12张PNG+12张PDF，19份CSV，诊断结论、逐项一致性表和文献对照。1539项数值/成员/参数/哈希/图表核验通过；85项远端导出逐文件SHA通过，父RDS前后SHA相同，九项冻结父导出不变，基线坐标复现。12张PNG目视检查、PDF可读性检查完成；内置浏览器file://安全策略拒绝打开，未绕过，HTML仅做链接和文件结构核验，未声称页面实测通过。

[原因诊断与全部对照图](reports/罗论文分离原因诊断_20261023_v1/00_原因诊断与对照图.html) · [结论与方法](reports/罗论文分离原因诊断_20261023_v1/诊断结论与方法.md) · [与罗论文的一致性](reports/罗论文分离原因诊断_20261023_v1/罗论文逐项一致性核查.md) · [文献及代码入口](reports/罗论文分离原因诊断_20261023_v1/文献方法对照.md)。

待验证：作者原始参数/执行顺序、特定状态过校正、HVG/深度/应激的独立贡献、新簇正式身份。建议下一步优先复核C1–C3、C2–C5全基因信号的科学解释，再决定是否另设上游敏感性试验；这是建议，未启动。本轮已交付后停止，不自动合簇、重注释、增加参数或替换主结果。无新队列、HOLD、疾病DE或富集。

'''
p.write_text(new+remaining,encoding='utf-8')
with (ROOT/'STATUS.md').open('a',encoding='utf-8') as f:f.write('\n\n## 2026-10-23 LUO_SEPARATION_DIAG_v1 完成\n\n固定16,323细胞/13簇，环境预检先于真实计算；6全局+4来源+28样本UMAP、全部49样本内部指标及8对marker描述完成，exit=0。Harmony重排来源/样本邻域；min.dist降低可增加紧致度但主簇仍相接。旧结果保留，不称严格复现罗论文或已确定唯一生物学原因。12PNG+12PDF、19CSV及报告完成，1539项核验通过；图件已目视检查，HTML因file://策略未浏览器实测。科学限制和建议见PROJECT_CURRENT及reports/罗论文分离原因诊断_20261023_v1；到此停止。\n')
visual=dict(status='STATIC_FIGURES_VISUALLY_REVIEWED',pngs=12,pdfs_readable=12,layout_repair='Own draft archived; increased panel spacing; scientific coordinates unchanged',html_browser_status='BLOCKED_FILE_PROTOCOL_POLICY_NO_WORKAROUND',html_local_links='PASS',biological_certification=False)
(R/'图件目视与页面检查.json').write_text(json.dumps(visual,ensure_ascii=False,indent=2),encoding='utf-8')
receipt=dict(status='DIAGNOSTIC_DELIVERY_COMPLETE',timestamp=datetime.datetime.now(datetime.timezone.utc).isoformat(),qa_checks=qa['checks'],old_scientific_results_preserved=True,new_main_results_selected=False,administrative_changes=[dict(name=n,before=hashlib.sha256((snap/n).read_bytes()).hexdigest(),after=hashlib.sha256((ROOT/n).read_bytes()).hexdigest()) for n in ['PROJECT_CURRENT.md','STATUS.md']],report_files=[dict(name=x.name,sha256=hashlib.sha256(x.read_bytes()).hexdigest()) for x in R.iterdir() if x.is_file()])
(RUN/'delivery_complete.json').write_text(json.dumps(receipt,ensure_ascii=False,indent=2),encoding='utf-8');print(receipt['status'])

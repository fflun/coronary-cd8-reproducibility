from protein_background01_control import *
from datetime import datetime,timezone
import pandas as pd
now=datetime.now(timezone.utc).isoformat()
assert json.loads((W/'receipts/RNA_main_exit.json').read_text())['exit']==0
assert json.loads((W/'receipts/arithmetic_QC.json').read_text())['status']=='PASS'
qa=json.loads((W/'receipts/HTML_static_QA.json').read_text());qa.update(scientific_figures_direct_view='PASS: all five gate pages, protein quadrants, patient coverage, repaired target-effect plot and repaired full41 heatmap',browser_file_attempts=0);put(W/'receipts/HTML_static_QA.json',qa)
issues=[
 dict(stage='Initial state inventory',problem='Get-CimInstance not available to client; rg not installed',repair='Read-only Get-Process fallback and scoped pathlib/PowerShell file listings',science_effect='none'),
 dict(stage='SSH attempt1',problem='DNS hostname resolution failed in sandbox before connection',repair='After >60 seconds, one remaining retry under authorized network execution succeeded; preserved attempt1 and attempt2 logs',science_effect='no remote action in failure; no duplicate task'),
 dict(stage='export01',problem='R parse parenthesis error in synthetic preflight',repair='Parsed locally, repaired script, export02 completed; export01 remains untouched',science_effect='no research object read before failure'),
 dict(stage='RNA environment preflight',problem='edgeR not on initial local libPaths',repair='Reuse already validated HUMAN_CD8_MYC_VALIDATION_01_v1/R-library; no installation or shared upgrade',science_effect='synthetic only; preflight PASS before counts'),
 dict(stage='Gate plot preparation',problem='Unused scipy import absent',repair='Removed unused import; actual histogram code uses numpy/matplotlib',science_effect='no scientific rerun'),
 dict(stage='RNA launch input SHA',problem='digest(file=...) Windows Unicode path failure; locale change alone did not resolve',repair='Read bytes through R file connection then digest(...,serialize=FALSE); SHA agrees with Python and frozen value',science_effect='Both failed launches occurred before RNA_started receipt/count read; final successful run readRDS once, four models each once'),
 dict(stage='Arithmetic QA',problem='Python read_text default locale misdecoded UTF-8 manifest paths',repair='Explicit UTF-8 reading; no manifest changes',science_effect='no scientific rerun'),
 dict(stage='Visualization QA',problem='Unavailable labels overflow and full41 title clipping',repair='Shortened unavailable labels, widened heatmap and added grey unavailable cells; direct-view recheck PASS',science_effect='display only')]
put(W/'logs/technical_repairs.json',issues)
(W/'reports/TECHNICAL_LOG.md').write_text('# 技术问题与同任务修复\n\n'+'\n\n'.join(f"- **{i['stage']}**：{i['problem']}。修复：{i['repair']}。科学影响：{i['science_effect']}。" for i in issues)+'\n\n访问限制：Cai PMC与GEO页面人机验证后停止，未重试或绕行；使用既有来源缓存和可访问的作者Zenodo记录。ThresholdR固定提交网页返回restricted URL，未重试；校验既有官方Git blob缓存。没有读取或记录凭据正文。所有服务器stdout/stderr与尝试回执见ssh*目录。\n',encoding='utf8')
if (W/'reports/PROGRESS.md').exists():shutil.copy2(W/'reports/PROGRESS.md',W/'logs/PROGRESS_before_completion.md')
(W/'reports/PROGRESS.md').write_text('# 已完成\n\n'+(W/'reports/BRIEF.md').read_text(encoding='utf8')+'\n具体结果与限制见 RESULTS.md；本页不再表示计算运行中。\n',encoding='utf8')
stage='''## 当前完成：2026-10-17 HUMAN-CD8-PROTEIN-BACKGROUND-01

- 已验证：新的蛋白背景验证已实施。279ADT/9同型、270分母，13330CD8/26患者条码一致；CD45RA/CD45RO/CCR7真实蛋白先锁门，未用RNA cluster或HLA/IFN效果筛选。
- 主TR_Tcm（CCR7+RA−RO+）8对AB98/非AB345，780全非定义基因；IFNγ固定集合28/200覆盖，NES−1.664908、P0.012162、BH q0.036487，单一深度后NES−1.730990/q0.030921。HLA-DRB1 log2FC−0.945529、P0.002284、全基因q0.126191；深度后−0.467321/q0.674683，单基因未获BH支持。
- 并列：TR_naive6对186/67、808基因；宽CCR7背景13对411/599、938基因。Vallejo_Tcm仅4对70/249、df3，不拟合，未降门槛。共4个新模型、完整41集合与所有基因/过滤/患者表。GSE253902现成缓存95RNA且无冻结A/B层，未硬接外验。
- 环境合成预检PASS，431项算术/来源核验及静态图QA通过，同一执行者另一计算路径而非外部审计。原冻结输入SHA保持，服务器仅复用文件/上传代码，下载后本地执行；技术失败与修复保留，无重复成功模型、无未解决执行阻碍。
- 待验证：蛋白门无FMO/已验证阴性群，阈值跨方法稳健性、外队列和功能意义未建立；A/B仍源RNA，不是独立外部验证，不声明Tpex/干性/疾病保护。计划仅保留下一步门有效性和可桥接独立队列建议，未启动。
- [新实验INDEX](results/HUMAN_CD8_PROTEIN_BACKGROUND_01_v1/INDEX.html) · [完整结果](results/HUMAN_CD8_PROTEIN_BACKGROUND_01_v1/reports/RESULTS.md) · [方法复用](results/HUMAN_CD8_PROTEIN_BACKGROUND_01_v1/reports/METHODS.md)。EXECUTION COMPLETE / ARITHMETIC QC PASS / COVERAGE AND GATE-VALIDITY LIMITATIONS / AWAITING CONTROLLER REVIEW / STOPPED。

'''
for n in ['PROJECT_CURRENT.md','STATUS.md']:
 p=ROOT/n;dest=W/'administrative_before'/(n+'.before_completion');shutil.copy2(p,dest)
 old=p.read_text(encoding='utf8')
 assert '## 当前完成：2026-10-17 HUMAN-CD8-PROTEIN-BACKGROUND-01' not in old
 p.write_text(stage+old if n=='PROJECT_CURRENT.md' else old+'\n\n'+stage,encoding='utf8')
put(W/'receipts/administrative_changes.json',[dict(file=n,before_sha256=sha(W/'administrative_before'/(n+'.before_completion')),after_sha256=sha(ROOT/n),scientific_input=False) for n in ['PROJECT_CURRENT.md','STATUS.md']])
for p in (ROOT/'scripts').glob('protein_background01*'):
 if p.is_file():shutil.copy2(p,W/'code'/p.name)
put(W/'FINAL_COMPLETION.json',dict(task='HUMAN-CD8-PROTEIN-BACKGROUND-01',status='EXECUTION COMPLETE / ARITHMETIC QC PASS / AWAITING CONTROLLER REVIEW',utc=now,new_scientific_models=4,protein_patients=26,checks=431,source_raw_counts_sha256=sha(W/'inputs/raw_RNA_counts.rds'),unresolved_execution_blockers=[],coverage_limitations=['Vallejo_Tcm 4 pairs df3: not fit','GSE253902 cached RNA95 and missing frozen AB layer: no forced external analysis'],scientific_limitations=['Model-derived protein gates without validated negatives','A/B derived from RNA','Single cohort, not functional evidence'],main_result='IFNg response gene set lower within protein-defined Tcm-like background, including depth sensitivity; HLA-DRB1 did not pass full-gene BH',entry='INDEX.html',completed_processes=['26 local protein jobs exit0','4 models one successful RNA run exit0','remote export02 exit0'],browser_file_attempts=0))
manifest=[dict(path=str(p.relative_to(W)),bytes=p.stat().st_size,sha256=sha(p)) for p in sorted(W.rglob('*')) if p.is_file() and p.name!='DELIVERY_MANIFEST.json']
put(W/'DELIVERY_MANIFEST.json',dict(utc=now,files=manifest,count=len(manifest)))
print('SEALED',len(manifest),'FILES')
